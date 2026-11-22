"""Lambda Red Recombineering as a native screen.

The design itself is held by tests/test_recombineering.py. These hold what
the screen adds: which controls belong to which operation, what it refuses
to run, and that what reaches the service is what the person set.
"""

from __future__ import annotations

import random

import pytest

from cloneone.desktop.tools.lambda_red import LambdaRedScreen

LOCUS = "".join(random.Random(11).choice("ACGT") for _ in range(3000))
CASSETTE = "".join(random.Random(23).choice("ACGT") for _ in range(900))


@pytest.fixture
def item(library):
    project = library.create_project("Strains")
    folder = library.create_folder(project, "Loci")
    return library.new_sequence(folder, "locus", LOCUS)


@pytest.fixture
def screen(qtbot, library, item):
    widget = LambdaRedScreen(library, item_id=item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=60000):
        screen.run_bar.button.click()


def _set(screen, *, operation, start, end=None, cassette=""):
    screen.operation_box.setCurrentIndex(screen.operation_box.findData(operation))
    screen.start_spin.setValue(start)
    if end is not None:
        screen.end_spin.setValue(end)
    screen.cassette_box.setPlainText(cassette)


def test_the_region_is_bounded_by_the_record(screen):
    assert screen.start_spin.maximum() == len(LOCUS)
    assert screen.end_spin.maximum() == len(LOCUS)
    assert screen.gene_spin.maximum() == len(LOCUS)
    assert screen.gene_spin.specialValueText() == "not given"


def test_a_replacement_cannot_run_without_a_cassette(screen):
    _set(screen, operation="Replace the target region", start=1101, end=1400)
    assert not screen.run_bar.button.isEnabled()
    screen.cassette_box.setPlainText(CASSETTE)
    assert screen.run_bar.button.isEnabled()


def test_a_deletion_puts_the_cassette_away_and_runs_without_one(screen):
    _set(screen, operation="Delete the target region", start=1101, end=1400)
    assert not screen.cassette_group.isVisibleTo(screen)
    assert not screen.anneal_spin.isVisibleTo(screen)
    assert screen.run_bar.button.isEnabled()


def test_an_insertion_asks_for_one_position_not_two(screen):
    _set(screen, operation="Insert at a point", start=1101, cassette=CASSETTE)
    assert screen.region_caption.text() == "Insert before base"
    assert not screen.end_spin.isVisibleTo(screen)
    assert not screen.to_label.isVisibleTo(screen)
    # Going back restores the second half of the row.
    _set(screen, operation="Replace the target region", start=1101, end=1400)
    assert screen.region_caption.text() == "Target region"
    assert screen.end_spin.isVisibleTo(screen)


def test_a_region_that_ends_before_it_begins_is_refused(screen, qtbot):
    _set(screen, operation="Replace the target region", start=1400, end=1101, cassette=CASSETTE)
    _run(screen, qtbot)
    assert screen.result is None
    assert "ends before it begins" in screen.notice.text()


def test_a_replacement_comes_back_whole(screen, qtbot):
    _set(screen, operation="Replace the target region", start=1101, end=1400, cassette=CASSETTE)
    screen.arm_spin.setValue(50)
    screen.gene_spin.setValue(1001)
    _run(screen, qtbot)
    design = screen.result["design"]
    assert design.left_arm == LOCUS[1050:1100]
    assert design.fragment_length == 50 + 900 + 50
    assert [oligo.name for oligo in design.oligos][:2] == [
        "Cassette forward (arm tail)",
        "Cassette reverse (arm tail)",
    ]
    assert len(design.products) == 2
    # The frame check only runs when the gene's start was given.
    assert any(row["Check"].startswith("Reading frame") for row in design.findings)


def test_the_flank_chosen_is_the_flank_used(screen, qtbot):
    _set(screen, operation="Replace the target region", start=1101, end=1400, cassette=CASSETTE)
    screen.flank_box.setCurrentIndex(screen.flank_box.findData("loxP (34 nt, Cre)"))
    _run(screen, qtbot)
    design = screen.result["design"]
    assert design.fragment_length == 50 + 34 + 900 + 34 + 50
    assert "ATAACTTCGTATAATGTATGCTATACGAAGTTAT" in design.fragment


def test_an_arm_the_record_cannot_supply_is_refused_in_words(screen, qtbot):
    _set(screen, operation="Replace the target region", start=20, end=80, cassette=CASSETTE)
    _run(screen, qtbot)
    assert screen.result is None
    assert "Load more of the locus" in screen.notice.text()


def test_the_fragment_and_the_oligos_are_saved(screen, qtbot):
    _set(screen, operation="Replace the target region", start=1101, end=1400, cassette=CASSETTE)
    _run(screen, qtbot)
    with qtbot.waitSignal(screen.resultProduced, timeout=5000) as blocker:
        screen.save_buttons()[0].click()
    fasta = blocker.args[0]
    assert fasta.file_name.endswith("_recombineering_fragment.fasta")
    assert fasta.data.decode().startswith(">locus replace the target region")
    with qtbot.waitSignal(screen.resultProduced, timeout=5000) as blocker:
        screen.save_buttons()[1].click()
    csv = blocker.args[0]
    assert csv.file_name.endswith("_recombineering_oligos.csv")
    assert csv.mime == "text/csv"
    assert csv.data.decode().count("\n") == len(screen.result["design"].oligos) + 1


def test_a_protein_record_is_refused_by_name(qtbot, library):
    project = library.create_project("Proteins")
    record = library.new_sequence(project, "FimH protein", "MSHIQRETSCSRPRLNSNMDADLYG")
    widget = LambdaRedScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "DNA record" in widget.notice.text()
