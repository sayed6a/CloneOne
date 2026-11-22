"""RNA Analysis as a native screen.

The classifier, the composition and the folding engine have their own
tests. These hold what the screen adds: the three answers together, in the
record's own alphabet, and what it refuses.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.tools.rna_analysis import RnaAnalysisScreen

# Yeast tRNA-Phe, written as DNA the way a library record holds it.
TRNA = "GCGGATTTAGCTCAGTTGGGAGAGCGCCAGACTGAAGATCTGGAGGTCCTGTGTTCGATCCACAGAATTCGCACCA"
CLOVERLEAF = "(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))...."


@pytest.fixture
def item(library):
    project = library.create_project("RNA work")
    folder = library.create_folder(project, "Transcripts")
    return library.new_sequence(folder, "tRNA-Phe", TRNA)


@pytest.fixture
def screen(qtbot, library, item):
    widget = RnaAnalysisScreen(library, item_id=item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=120000):
        screen.run_bar.button.click()


def test_it_calls_the_rna_counts_it_and_folds_it(screen, qtbot):
    _run(screen, qtbot)
    result = screen.result
    assert result["classification"]["rna_class"]
    assert result["classification"]["basis"]  # never a call without its basis
    assert result["composition"].length == len(TRNA)
    assert result["structure"].dot_bracket == CLOVERLEAF
    assert result["structure"].free_energy < -20


def test_an_rna_record_is_counted_in_rna_letters(screen, qtbot):
    _run(screen, qtbot)
    bases = [row["Base"] for row in screen.result["rows"]]
    assert "U" in bases and "T" not in bases


def test_a_complementary_partner_is_paired_and_a_wrong_one_refused(screen, qtbot, library):
    from cloneone.services.nucleic_thermodynamics import reverse_complement

    screen.partner.setPlainText(reverse_complement(TRNA.replace("T", "U"), "rna"))
    _run(screen, qtbot)
    pairing = screen.result["duplex"]
    assert pairing is not None
    assert pairing.free_energy < 0
    assert pairing.melting_c > 50

    screen.partner.setPlainText("ACGUACGUACGU")  # neither the right length nor pairing
    _run(screen, qtbot)
    assert screen.result["duplex"] is None
    assert screen.result["duplex_refused"]


def test_the_analysis_and_the_structure_can_be_saved(screen, qtbot):
    _run(screen, qtbot)
    buttons = screen.save_buttons()
    assert len(buttons) == 2
    with qtbot.waitSignal(screen.resultProduced, timeout=5000) as blocker:
        buttons[1].click()
    saved = blocker.args[0].data.decode()
    assert CLOVERLEAF in saved
    assert blocker.args[0].file_name.endswith("_structure.txt")


def test_a_protein_record_is_refused_by_name(qtbot, library):
    project = library.create_project("Proteins")
    record = library.new_sequence(project, "FimH protein", "MSHIQRETSCSRPRLNSNMDADLYG")
    widget = RnaAnalysisScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "nucleotide" in widget.notice.text()
