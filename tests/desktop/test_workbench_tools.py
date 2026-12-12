"""The tools beside the workbench: what cuts the construct, and where.

The panel answers in bases. Every test here checks that the answer is the
right stretch of this construct, that it is marked in every view that draws
the construct, and that choosing it selects those bases, because a tool that
reports a site the reader cannot then find is of no use to them.
"""

from __future__ import annotations

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.map_layout import site_pieces
from cloneone.desktop.map_view import _site_middle
from cloneone.desktop.workbench import PlasmidWorkbench
from cloneone.desktop.workbench_tools import WorkbenchTools

from .test_workbench import SEQUENCE, plasmid

ECORI_AT = SEQUENCE.index("GAATTC")
BAMHI_AT = SEQUENCE.index("GGATCC")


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


def test_the_annotation_panel_can_be_left_off(qtbot):
    """Reading a plasmid is not correcting it, so the column is not forced on.

    Without the panel the construct has the rest of the window, and nothing
    that drew it or answered about it is lost: the tools, the three views and
    the editor all work the same.
    """

    widget = PlasmidWorkbench(plasmid(), show_feature_panel=False)
    qtbot.addWidget(widget)
    widget.resize(1300, 760)
    widget.show()
    qtbot.wait(2)
    assert widget.panel is None
    middle = widget.tools_scroll.parentWidget()
    order = [middle.widget(index) for index in range(middle.count())]
    assert order == [widget.tools_scroll, widget.split]
    # Choosing a feature still picks it out everywhere it is drawn.
    index = next(
        i for i, feature in enumerate(widget.model.features) if feature["label"] == "test gene"
    )
    widget.select_feature(index)
    assert widget.selected_feature() == index
    assert widget.map_view.selected() == index
    # And the enzymes still answer, and still mark their sites.
    widget.tools.scan()
    assert widget.tools.sites()
    assert widget.editor.sites() == widget.map_view.sites()


def test_the_panel_no_longer_translates(bench):
    """Translation lives in the frames under the bases and in Translate.

    Three ways to read the same codons is three answers to keep in step, so
    the panel beside the enzymes does not offer a fourth.
    """

    assert not hasattr(bench.tools, "translate_button")
    assert not hasattr(bench.tools, "protein_box")
    assert not hasattr(bench.tools, "strand_box")
    assert bench.frame_box.choices()  # the frames are still there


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
    marked = bench.editor.sites()
    assert {"enzyme": "EcoRI", "start": ECORI_AT, "end": ECORI_AT + 6} in marked
    assert len(marked) == len(bench.tools.sites())


def test_every_site_found_is_marked_on_the_map(bench):
    """The sequence is one of three views, and the sites belong in all of them."""

    bench.tools.scan()
    assert bench.map_view.sites() == bench.editor.sites()
    assert {"enzyme": "BamHI", "start": BAMHI_AT, "end": BAMHI_AT + 6} in bench.map_view.sites()


def test_the_marks_carry_the_name_of_the_enzyme(bench):
    """A blue block says a site is there; the name says whose it is."""

    bench.tools.scan()
    named = {site["enzyme"] for site in bench.tools.marks()}
    assert {"EcoRI", "BamHI"} <= named
    assert all(site["end"] > site["start"] for site in bench.tools.marks())


def test_the_search_highlight_is_not_the_site_marking(bench):
    """Two answers at once, so the reader has to be able to tell them apart."""

    bench.tools.scan()
    sites = bench.editor.sites()
    assert len(sites) > 1
    bench.find_field.setText("GAATTC")
    bench.find_next()
    # The search marked one place; the scan's own marks are untouched beside it.
    assert bench.editor.highlights() == [(ECORI_AT, ECORI_AT + 6)]
    assert bench.editor.sites() == sites


def test_an_edit_takes_the_marks_off_every_view(bench):
    bench.tools.scan()
    assert bench.editor.sites()
    bench.apply_edit({"action": "insert", "start": 10, "text": "AAAA"})
    assert bench.editor.sites() == []
    assert bench.map_view.sites() == []


def test_the_marks_survive_a_reload_that_leaves_the_bases_alone(bench):
    """Annotating does not change a base, so the sites found still hold."""

    bench.tools.scan()
    before = bench.editor.sites()
    bench.select_region(ECORI_AT, ECORI_AT + 6)
    bench._annotate_selection({"label": "EcoRI site", "type": "restriction_site", "strand": 1})
    assert bench.editor.sites() == before
    assert bench.map_view.sites() == before


def test_every_enzyme_is_ticked_to_begin_with_and_the_tick_says_so(bench):
    from PySide6.QtCore import Qt

    assert bench.tools.enzyme_box.selected() == bench.tools.enzyme_box.choices()
    assert bench.tools.all_enzymes.checkState() == Qt.CheckState.Checked


def test_the_tick_clears_the_whole_list_and_fills_it_again(bench):
    """Forty enzymes unticked one at a time is nobody's idea of a morning."""

    from PySide6.QtCore import Qt

    bench.tools.all_enzymes.click()
    assert bench.tools.enzyme_box.selected() == []
    assert bench.tools.all_enzymes.checkState() == Qt.CheckState.Unchecked
    bench.tools.all_enzymes.click()
    assert bench.tools.enzyme_box.selected() == bench.tools.enzyme_box.choices()
    assert bench.tools.all_enzymes.checkState() == Qt.CheckState.Checked


def test_the_tick_shows_part_ticked_when_only_some_are_taken(bench):
    """It reports the list rather than overruling it."""

    from PySide6.QtCore import Qt

    bench.tools.enzyme_box.set_selected(["EcoRI", "BamHI"])
    # Ticking a row in the drop-down is what announces the change; the setter
    # is the same change made from code, so it is announced here too.
    bench.tools.enzyme_box.selectionChanged.emit()
    assert bench.tools.all_enzymes.checkState() == Qt.CheckState.PartiallyChecked
    # Clicking from part-ticked takes the rest rather than clearing the two.
    bench.tools.all_enzymes.click()
    assert bench.tools.enzyme_box.selected() == bench.tools.enzyme_box.choices()


def test_clearing_the_list_with_the_tick_leaves_nothing_to_scan(bench):
    bench.tools.all_enzymes.click()
    bench.tools.scan()
    assert bench.tools.sites() == []
    assert "at least one" in bench.tools.enzyme_summary.text()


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


# -- a site that crosses the origin ----------------------------------------

WRAPPED = "GAG" + "ACGT" * 60 + "AAGCTT" + "ACGT" * 60 + "CTC"
WRAPPED_LENGTH = len(WRAPPED)


def _wrapped_plasmid() -> SequenceDocument:
    """A plasmid whose XhoI site begins near its last base and ends after its first."""

    return SequenceDocument(
        name="pWRAP",
        sequence=WRAPPED,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        features=[],
    )


@pytest.fixture
def wrapped(qtbot) -> PlasmidWorkbench:
    widget = PlasmidWorkbench(_wrapped_plasmid(), show_feature_panel=False)
    qtbot.addWidget(widget)
    widget.resize(1300, 760)
    widget.show()
    qtbot.wait(2)
    return widget


def test_a_site_across_the_origin_is_found_and_kept_whole(wrapped):
    """CTC at the end and GAG at the start is one XhoI site, not none.

    A circular molecule has no real end, so a recognition sequence can begin
    near the last base and finish after the first. The views are given its
    end unwrapped, which is what keeps it one site rather than a stub.
    """

    wrapped.tools.enzyme_box.set_selected(["XhoI", "HindIII"])
    wrapped.tools.scan()
    site = _site(wrapped, "XhoI")
    assert site["recognition_start_0b"] == WRAPPED_LENGTH - 3
    mark = next(row for row in wrapped.map_view.sites() if row["enzyme"] == "XhoI")
    assert mark["start"] == WRAPPED_LENGTH - 3
    assert mark["end"] == WRAPPED_LENGTH + 3, "the site's end was clipped to the last base"
    assert wrapped.editor.sites() == wrapped.map_view.sites()


def test_both_stretches_of_a_wrapped_site_are_marked(wrapped):
    """The three bases before the origin and the three after it are all its own."""

    wrapped.tools.enzyme_box.set_selected(["XhoI"])
    wrapped.tools.scan()
    mark = next(row for row in wrapped.editor.sites() if row["enzyme"] == "XhoI")
    assert site_pieces(mark["start"], mark["end"], WRAPPED_LENGTH) == [
        (WRAPPED_LENGTH - 3, WRAPPED_LENGTH),
        (0, 3),
    ]
    # Drawing it is where a clipped end used to show: the view must paint both
    # stretches without reaching for bases the molecule does not have.
    wrapped.editor.band.grab()
    wrapped.map_view.grab()
    wrapped.map_view.set_mode("linear")
    wrapped.map_view.grab()
    assert wrapped.map_view.named_sites() == ["XhoI"]


def test_the_mark_for_a_wrapped_site_sits_inside_the_molecule(wrapped):
    """Its middle is round the origin, so the mark lands there and not past the end."""

    wrapped.tools.enzyme_box.set_selected(["XhoI"])
    wrapped.tools.scan()
    mark = next(row for row in wrapped.map_view.sites() if row["enzyme"] == "XhoI")
    middle = _site_middle(mark, WRAPPED_LENGTH)
    assert middle == 0.0
    assert 0 <= middle < WRAPPED_LENGTH
