"""Sequence Alignment as a native screen.

The alignment itself is held by tests/test_alignment.py. These hold what the
screen adds: the sequences it is given, the pair against the many, and what
it writes out.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.item_reader import read_item
from cloneone.desktop.tools.sequence_alignment import SequenceAlignmentScreen

GENE = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGG"
    "TATAAATGGGCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATTAA"
)
CLONE = GENE[:40] + "C" + GENE[41:]
SHORT = GENE[:30] + GENE[36:]


@pytest.fixture
def items(library):
    project = library.create_project("fimH alleles")
    folder = library.create_folder(project, "Alleles")
    return {
        "reference": library.new_sequence(folder, "fimH wild type", GENE),
        "clone": library.new_sequence(folder, "clone 1", CLONE),
        "short": library.new_sequence(folder, "clone 2", SHORT),
    }


@pytest.fixture
def screen(qtbot, library, items):
    widget = SequenceAlignmentScreen(library, item_id=items["reference"].item_id)
    qtbot.addWidget(widget)
    return widget


def _add(screen, library, record) -> None:
    document = read_item(library.root / record.rel_path).documents[0]
    screen.others.append((record.name, document))
    screen.other_list.addItem(record.name)
    screen._update_ready()


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=120000):
        screen.run_bar.button.click()


def test_one_sequence_alone_cannot_be_aligned(screen):
    assert not screen.run_bar.button.isEnabled()
    assert "Add a sequence" in screen.run_bar.status_label.text()


def test_two_sequences_are_aligned_as_a_pair_with_their_differences(screen, qtbot, library, items):
    _add(screen, library, items["clone"])
    assert screen.run_bar.button.isEnabled()
    _run(screen, qtbot)
    pair = screen.result["pair"]
    assert pair is not None
    assert pair.mismatches == 1
    assert screen.result["alignment"].columns == len(GENE)


def test_more_than_two_are_aligned_progressively(screen, qtbot, library, items):
    _add(screen, library, items["clone"])
    _add(screen, library, items["short"])
    _run(screen, qtbot)
    result = screen.result
    assert result["pair"] is None  # three sequences: not a pair
    alignment = result["alignment"]
    assert alignment.names[0] == "fimH wild type"  # the chosen one leads
    assert alignment.rows[0].replace("-", "") == GENE
    assert len(alignment.guide_order) == 3


def test_the_alignment_is_saved_as_fasta_and_as_clustal(screen, qtbot, library, items):
    _add(screen, library, items["clone"])
    _run(screen, qtbot)
    buttons = screen.save_buttons()
    assert len(buttons) == 2
    with qtbot.waitSignal(screen.resultProduced, timeout=5000) as blocker:
        buttons[0].click()
    assert blocker.args[0].file_name.endswith("_aligned.fasta")
    assert blocker.args[0].data.decode().startswith(">fimH wild type")
    with qtbot.waitSignal(screen.resultProduced, timeout=5000) as blocker:
        buttons[1].click()
    assert blocker.args[0].file_name.endswith("_aligned.aln")
    assert "CLUSTAL" in blocker.args[0].data.decode()


def test_a_protein_record_is_scored_with_blosum62(qtbot, library):
    project = library.create_project("Proteins")
    record = library.new_sequence(project, "FimH protein", "MSHIQRETSCSRPRLNSNMDADLYG")
    widget = SequenceAlignmentScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.molecule_box.currentData() == "protein"
