"""The tools beside the workbench: what cuts the construct, and what it says.

The panel answers in bases. Every test here checks that the answer is the
right stretch of this construct and that choosing it selects those bases in
the views, because a tool that reports a site the reader cannot then find is
of no use to them.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.workbench import PlasmidWorkbench
from cloneone.desktop.workbench_tools import WorkbenchTools
from cloneone.services.sequence_model import reverse_complement

from .test_workbench import GENE, GENE_AT, SEQUENCE, plasmid

ECORI_AT = SEQUENCE.index("GAATTC")
BAMHI_AT = SEQUENCE.index("GGATCC")
# ATG + (AAA CCC GGG ACT) × 24 + TAA
GENE_PROTEIN = "M" + "KPGT" * 24 + "*"


@pytest.fixture
def bench(qtbot) -> PlasmidWorkbench:
    widget = PlasmidWorkbench(plasmid())
    qtbot.addWidget(widget)
    widget.resize(1300, 760)
    widget.show()
    qtbot.wait(2)
    return widget


def _site(bench, enzyme: str) -> dict:
    return next(row for row in bench.tools.sites() if row["enzyme"] == enzyme)


# -- where the panel is ----------------------------------------------------


def test_the_tools_are_on_the_left_of_the_workbench(bench):
    """The tools, the record, then the annotation: three columns, in that order."""

    assert isinstance(bench.tools, WorkbenchTools)
    middle = bench.tools_scroll.parentWidget()
    order = [middle.widget(index) for index in range(middle.count())]
    assert order == [bench.tools_scroll, bench.split, bench.panel]


def test_the_numbered_lines_below_the_editor_are_gone(bench):
    """The editor's pane is the editor: the bases are not printed twice."""

    assert not hasattr(bench, "lines")
    assert bench.split.count() == 2


# -- the restriction enzymes -----------------------------------------------


def test_scanning_finds_the_enzymes_that_cut_this_construct(bench):
    bench.tools.scan()
    found = {row["enzyme"] for row in bench.tools.sites()}
    assert {"EcoRI", "BamHI"} <= found
    assert _site(bench, "EcoRI")["recognition_start_0b"] == ECORI_AT
    assert _site(bench, "BamHI")["recognition_start_0b"] == BAMHI_AT


def test_the_table_reads_the_sites_in_one_based_numbering(bench):
    bench.tools.scan()
    rows = [
        bench.tools.site_table.row_at(index) for index in range(bench.tools.site_table.row_count())
    ]
    ecori = next(row for row in rows if row["Enzyme"] == "EcoRI")
    assert ecori["Site"] == f"{ECORI_AT + 1:,}"
    assert bench.tools.site_table.column_names() == ["Enzyme", "Site", "Cut at"]


def test_the_summary_counts_what_cuts_and_what_does_not(bench):
    bench.tools.scan()
    text = bench.tools.enzyme_summary.text()
    assert "sites" in text
    assert "cut once" in text
    assert "do not cut" in text


def test_unique_cutters_only_drops_the_enzymes_that_cut_more_than_once(bench):
    bench.tools.scan()
    everything = bench.tools.sites()
    bench.tools.unique_only.setChecked(True)
    unique = bench.tools.sites()
    assert len(unique) <= len(everything)
    counts = {row["enzyme"]: 0 for row in everything}
    for row in everything:
        counts[row["enzyme"]] += 1
    assert all(counts[row["enzyme"]] == 1 for row in unique)


def test_choosing_a_site_selects_those_bases_in_the_editor_and_the_map(bench):
    bench.tools.scan()
    site = _site(bench, "EcoRI")
    position = next(
        index for index, row in enumerate(bench.tools.sites()) if row["enzyme"] == "EcoRI"
    )
    bench.tools.site_table.select_row(position)
    assert bench.editor.selection() == (ECORI_AT, ECORI_AT + 6)
    assert bench.map_view.selection() == (ECORI_AT, ECORI_AT + 6)
    assert bench.model.region(*bench.editor.selection()) == "GAATTC"
    assert site["recognition_end_0b"] == ECORI_AT + 6


def test_every_site_found_is_marked_in_the_editor(bench):
    bench.tools.scan()
    bench.tools.unique_only.setChecked(True)
    marked = bench.editor.highlights()
    assert (ECORI_AT, ECORI_AT + 6) in marked
    assert len(marked) == len(bench.tools.sites())


def test_choosing_no_enzymes_says_so_rather_than_scanning_nothing(bench):
    bench.tools.enzyme_box.set_selected([])
    bench.tools.scan()
    assert bench.tools.sites() == []
    assert "at least one" in bench.tools.enzyme_summary.text()


def test_an_edit_drops_the_sites_found_in_the_sequence_as_it_was(bench):
    """A site is a position. Change the sequence and the positions are stale."""

    bench.tools.scan()
    assert bench.tools.sites()
    bench.apply_edit({"action": "insert", "start": 10, "text": "AAAA"})
    assert bench.tools.sites() == []
    assert bench.tools.site_table.row_count() == 0
    assert bench.tools.enzyme_summary.text() == "Not scanned yet."


def test_scanning_again_after_an_edit_finds_the_moved_site(bench):
    bench.apply_edit({"action": "insert", "start": 10, "text": "AAAA"})
    bench.tools.scan()
    assert _site(bench, "EcoRI")["recognition_start_0b"] == ECORI_AT + 4


# -- translating the selection ---------------------------------------------


def test_the_protein_box_stays_away_until_there_is_a_protein(bench):
    """An empty box beside an empty summary says nothing and takes the room."""

    assert bench.tools.protein_box.isHidden()
    bench.select_region(*GENE_AT)
    bench.tools.translate_selection()
    assert not bench.tools.protein_box.isHidden()
    bench.tools.set_selection(None)
    assert bench.tools.protein_box.isHidden()


def test_nothing_selected_means_nothing_to_translate(bench):
    assert not bench.tools.translate_button.isEnabled()
    bench.tools.translate_selection()
    assert bench.tools.protein() == ""


def test_the_selected_gene_translates_to_its_protein(bench):
    bench.select_feature(
        next(
            index
            for index, feature in enumerate(bench.model.features)
            if feature["label"] == "test gene"
        )
    )
    assert bench.tools.translate_button.isEnabled()
    bench.tools.translate_selection()
    assert bench.tools.protein() == GENE_PROTEIN
    assert bench.model.region(*GENE_AT) == GENE


def test_the_summary_counts_the_residues_and_the_stops(bench):
    bench.select_region(*GENE_AT)
    bench.tools.translate_selection()
    text = bench.tools.protein_summary.text()
    assert f"{len(GENE_PROTEIN):,} residues" in text
    assert "1 stop" in text


def test_bases_left_over_at_the_end_are_reported(bench):
    """A selection is a stretch of DNA, not a gene: it need not be whole codons."""

    bench.select_region(GENE_AT[0], GENE_AT[0] + 10)
    bench.tools.translate_selection()
    assert bench.tools.protein() == "MKP"
    assert "1 base left over" in bench.tools.protein_summary.text()


def test_the_minus_strand_reads_the_other_way(bench):
    from cloneone.services.sequence_model import translate

    bench.select_region(*GENE_AT)
    bench.tools.strand_box.setCurrentIndex(1)
    bench.tools.translate_selection()
    assert bench.tools.protein() == translate(reverse_complement(GENE), 1)
    assert bench.tools.protein() != GENE_PROTEIN


def test_the_frame_offset_starts_the_reading_later(bench):
    bench.select_region(*GENE_AT)
    bench.tools.offset_box.setCurrentIndex(1)
    bench.tools.translate_selection()
    # ATG AAA CCC … read from the second base is TGA AAC CCG …
    assert bench.tools.protein().startswith("*NP")


def test_changing_the_strand_re_reads_what_is_already_shown(bench):
    bench.select_region(*GENE_AT)
    bench.tools.translate_selection()
    before = bench.tools.protein()
    bench.tools.strand_box.setCurrentIndex(1)
    assert bench.tools.protein() != before


def test_the_workbench_genetic_code_is_the_one_the_tools_read_with(bench):
    """One code for the frames and the panel: two pickers could disagree.

    Read from the second base the gene opens TGA AAC CCG, and TGA is the
    codon the vertebrate mitochondrial code reads as tryptophan where the
    standard code stops. The protein in the panel has to follow the box.
    """

    bench.select_region(*GENE_AT)
    bench.tools.offset_box.setCurrentIndex(1)
    bench.tools.translate_selection()
    assert bench.tools.protein().startswith("*NP")
    index = bench.code_box.findData(2)  # vertebrate mitochondrial
    assert index >= 0
    bench.code_box.setCurrentIndex(index)
    assert bench.tools._code == 2
    assert bench.tools.protein().startswith("WNP")


def test_a_new_selection_clears_the_protein_of_the_old_one(bench):
    bench.select_region(*GENE_AT)
    bench.tools.translate_selection()
    assert bench.tools.protein()
    bench.editor.clear_selection()
    bench.tools.set_selection(None)
    assert bench.tools.protein() == ""
    assert not bench.tools.translate_button.isEnabled()
