"""Prokaryotic Expression Analysis as a native screen.

The services it calls have their own tests. These hold what the screen
adds: a gene read as a protein, the bacterial contexts kept and the rest
dropped, the two solubility rules reported even when they disagree, and
the ribosome-binding check when a 5′ end is supplied.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.tools.prokaryotic_expression import ProkaryoticExpressionScreen

# An ompA signal peptide followed by a β-barrel fragment, as DNA.
GENE = (
    "ATGAAAAAGACAGCTATCGCGATTGCAGTGGCACTGGCTGGTTTCGCTACCGTAGCGCAGGCC"
    "GCTCCGAAAGATAACACCTGGTATACTGGTGCGAAACTGGGCTGGTCTCAGTATCACGATACC"
    "GGTTTCATTAACAACAACGGTCCGACCCATGAAAACCAGCTGGGTGCAGGTGCGTTTGGTGGT"
    "TATCAGGTTAACCCGTATGTTGGCTTTGAAATGGGTTATGACTGGCTGGGTCGTATGCCGTAC"
    "AAAGGTAGCGTTGAAAACGGTGCGTATAAAGCGCAGGGCGTTCAGCTGACCGCTAAACTGGGTTAA"
)
PROTEIN = "MKKTAIAIAVALAGFATVAQAAPKDNTWYTGAKLGWSQYHDTGFINNNGPTHENQLGAGAFGG"


@pytest.fixture
def gene_item(library):
    project = library.create_project("Expression")
    folder = library.create_folder(project, "Genes")
    return library.new_sequence(folder, "ompA fragment", GENE)


@pytest.fixture
def screen(qtbot, library, gene_item):
    widget = ProkaryoticExpressionScreen(library, item_id=gene_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=120000):
        screen.run_bar.button.click()


def test_a_gene_is_translated_with_the_bacterial_code(screen):
    assert screen.code_box.value() == 11
    assert screen.protein.startswith("MKKTAIAIAVALAGFATVAQA")
    assert screen.coding_dna == GENE
    assert screen.run_bar.button.isEnabled()


def test_the_screen_keeps_the_bacterial_contexts_and_drops_the_rest(screen, qtbot):
    _run(screen, qtbot)
    contexts = [row["Host"] for row in screen.result["bacterial"]]
    assert set(contexts) == {"E. coli cytoplasm", "E. coli periplasm", "Bacillus secretion"}
    assert not any("CHO" in name or "Sf9" in name for name in contexts)


def test_a_signal_peptide_points_at_the_periplasm(screen, qtbot):
    _run(screen, qtbot)
    candidates = [row["Candidate"] for row in screen.result["hosts"]["localization_candidates"]]
    assert any("Periplasmic" in candidate for candidate in candidates)
    # And the evidence for it is named, never just the conclusion.
    for row in screen.result["hosts"]["localization_candidates"]:
        assert row["Evidence"] and row["Reason"]


def test_both_solubility_rules_are_reported(screen, qtbot):
    _run(screen, qtbot)
    solubility = screen.result["solubility"]
    assert solubility["rule"].prediction
    assert 0.0 <= solubility["index"].probability <= 1.0
    # The saved table carries both, whichever way they fall.
    from cloneone.desktop.tools.prokaryotic_expression import _csv

    text = _csv(screen.result)
    assert "Wilkinson–Harrison" in text
    assert "Solubility-Weighted Index" in text


def test_the_ribosome_binding_site_is_found_and_its_spacing_reported(screen, qtbot):
    screen.upstream.setPlainText("TTTAAGAAGGAGATATACAT")
    _run(screen, qtbot)
    binding = screen.result["coding"]["binding"]
    assert binding["found"]
    assert binding["sequence"].startswith("AAGGAG")
    assert 4 <= binding["spacing"] <= 14


def test_without_a_five_prime_end_there_is_no_binding_claim(screen, qtbot):
    _run(screen, qtbot)
    assert screen.result["coding"]["binding"] is None
    assert screen.result["coding"]["status"] != "not_run"  # the codons are still screened


def test_a_protein_record_needs_no_genetic_code(qtbot, library):
    project = library.create_project("Proteins")
    record = library.new_sequence(project, "fragment", PROTEIN)
    widget = ProkaryoticExpressionScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.protein == PROTEIN
    assert widget.coding_dna == ""
    assert not widget.code_row.isVisibleTo(widget)
    assert widget.run_bar.button.isEnabled()
