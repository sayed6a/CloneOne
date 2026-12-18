"""The plasmid workbench: one record behind three views, and the edits to it.

The acceptance scenarios for the viewer are written out here, in the order the
specification lists them: load a plasmid, switch views, select a gene and see
its bases, insert and delete and watch the length follow, show six frames,
annotate a selection, delete an annotation, and undo the lot.
"""

from __future__ import annotations

from dataclasses import replace

import pytest
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QKeyEvent

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.map_view import RING
from cloneone.desktop.tools.sequence_track import FRAMES
from cloneone.desktop.workbench import VIEWS, PlasmidWorkbench

MARKER = "ATG" + "GTGCAACGT" * 10 + "TAA"  # 96 bp
GENE = "ATG" + "AAACCCGGGACT" * 24 + "TAA"  # 294 bp
PROMOTER = "TTGACAATTAATCATCGGCTCGTATAATGTGTGGA"  # 35 bp
FILLER = "ACGT" * 150 + "GAATTCGGATCC" + "ACGT" * 150  # 1,212 bp
SEQUENCE = MARKER[60:] + PROMOTER + GENE + FILLER + MARKER[:60]
LENGTH = len(SEQUENCE)
GENE_AT = (71, 71 + len(GENE))


def plasmid(topology: str = "circular") -> SequenceDocument:
    return SequenceDocument(
        name="pBENCH",
        sequence=SEQUENCE,
        molecule_type=MoleculeType.DNA,
        topology=topology,
        features=[
            {"type": "promoter", "label": "lac promoter", "start": 36, "end": 71, "strand": 1},
            {
                "type": "CDS",
                "label": "test gene",
                "start": GENE_AT[0],
                "end": GENE_AT[1],
                "strand": 1,
            },
            {
                "type": "CDS",
                "label": "AmpR",
                "start": LENGTH - 60,
                "end": 36,
                "strand": 1,
                "parts": [{"start": LENGTH - 60, "end": LENGTH}, {"start": 0, "end": 36}],
            },
        ],
    )


@pytest.fixture
def bench(qtbot) -> PlasmidWorkbench:
    widget = PlasmidWorkbench(plasmid())
    qtbot.addWidget(widget)
    widget.resize(1200, 760)
    widget.show()
    qtbot.wait(2)
    return widget


def _press(bench, key, text="", modifier=Qt.KeyboardModifier.NoModifier):
    bench.editor.band.keyPressEvent(QKeyEvent(QKeyEvent.Type.KeyPress, key, modifier, text))


def _index(bench, label: str) -> int:
    for index, feature in enumerate(bench.model.features):
        if feature.get("label") == label:
            return index
    raise AssertionError(f"{label} is not annotated here")


# -- 1. load a plasmid and display its circular map -------------------------


def test_a_plasmid_opens_on_its_circular_map(bench):
    assert bench.view() == "Circular"
    assert bench.map_view.mode == "circular"
    assert bench.model.length == LENGTH
    assert f"{LENGTH:,} bp" in bench.status.text()
    assert "pBENCH" in bench.status.text()
    assert not bench.map_view.grab().isNull()


def test_a_linear_record_opens_as_a_line(qtbot):
    widget = PlasmidWorkbench(plasmid("linear"))
    qtbot.addWidget(widget)
    widget.resize(1000, 700)
    assert widget.view() == "Linear"
    assert widget.origin_button.isEnabled() is False


def test_the_bases_are_loaded_into_the_editor_too(bench):
    assert bench.editor.sequence() == SEQUENCE


def test_nothing_is_tinted_as_a_region_being_worked_on(bench):
    assert bench.editor._focus == (0, 0)


# -- 2. switch between circular, linear and sequence views ------------------


def test_every_view_is_offered_and_can_be_chosen(bench):
    assert [str(b.property("view")) for b in bench.view_buttons.buttons()] == list(VIEWS)
    bench.set_view("Linear")
    assert bench.map_view.mode == "linear"
    assert bench.map_scroll.isVisible()
    bench.set_view("Sequence")
    assert not bench.map_scroll.isVisible()
    assert bench.zoom_in_button.isEnabled() is False
    bench.set_view("Circular")
    assert bench.map_view.mode == "circular"
    assert bench.map_scroll.isVisible()


def test_a_view_that_does_not_exist_changes_nothing(bench):
    bench.set_view("Spherical")
    assert bench.view() == "Circular"


def test_the_bases_stay_available_in_every_view(bench):
    for name in VIEWS:
        bench.set_view(name)
        assert bench.editor.isVisible()


# -- 3 and 4. zoom in, select a gene, see its sequence ---------------------


def test_the_map_zooms_in_and_back_out(bench):
    bench.zoom_in_button.click()
    assert bench.map_view.zoom() > 1.0
    bench.fit_button.click()
    assert bench.map_view.zoom() == 1.0


def test_choosing_a_gene_selects_its_bases_everywhere(bench):
    bench.select_feature(_index(bench, "test gene"))
    assert bench.editor.selection() == GENE_AT
    assert bench.editor.selected_text() == GENE
    assert bench.map_view.selected() == _index(bench, "test gene")
    assert bench.map_view.selection() == GENE_AT


def test_the_panel_says_what_the_chosen_feature_is(bench):
    bench.select_feature(_index(bench, "test gene"))
    assert bench.panel.title.text() == "test gene"
    assert "294 bp" in bench.panel.coordinates.text()
    assert "forward" in bench.panel.coordinates.text()
    assert bench.panel.sequence_box.text().startswith("ATGAAACCC")
    assert bench.panel.start_field.text() == "72", "the panel counts from one"


def test_a_feature_that_crosses_the_origin_says_so(bench):
    bench.select_feature(_index(bench, "AmpR"))
    assert "crosses the origin" in bench.panel.coordinates.text()
    # The panel groups bases in tens so a long one wraps inside it.
    assert bench.panel.sequence_box.text().replace(" ", "") == MARKER


def test_clicking_the_map_chooses_the_feature_under_it(bench, qtbot):
    bench.map_view.grab()
    import math

    angle = (GENE_AT[0] + 100) / LENGTH * 2 * math.pi
    point = bench.map_view._transform.map(QPointF(RING * math.sin(angle), -RING * math.cos(angle)))
    qtbot.mouseClick(bench.map_view, Qt.MouseButton.LeftButton, pos=point.toPoint())
    assert bench.selected_feature() == _index(bench, "test gene")
    assert bench.editor.selection() == GENE_AT


def test_selecting_bases_shades_the_region_on_the_map(bench):
    bench.editor.set_selection(500, 560)
    assert bench.map_view.selection() == (500, 560)


def test_choosing_nothing_empties_the_panel(bench):
    bench.select_feature(_index(bench, "test gene"))
    bench.select_feature(-1)
    assert bench.panel.title.text() == "No annotation chosen"
    assert bench.panel.delete_button.isEnabled() is False


# -- 5. scroll through the sequence ----------------------------------------


def test_the_reader_can_go_to_a_base_by_number(bench):
    bench.goto_field.setText("1,000")
    bench.goto_field.returnPressed.emit()
    assert bench.editor.caret() == 999
    assert bench.map_view.selection() == (999, 1000)


def test_a_base_number_that_is_not_a_number_is_refused_kindly(bench):
    bench.goto_field.setText("the middle")
    bench.goto_field.returnPressed.emit()
    assert "number of the base" in bench.notice.text()


def test_a_base_number_past_the_end_lands_on_the_last_base(bench):
    bench.goto_field.setText("99999")
    bench.goto_field.returnPressed.emit()
    assert bench.editor.caret() == LENGTH - 1


# -- 6, 7 and 8. insert, delete and replace -------------------------------


def test_inserting_ten_bases_makes_the_plasmid_ten_longer(bench):
    bench.editor.set_caret(500)
    bench.editor.insert_text("ACGTACGTAC")
    assert bench.model.length == LENGTH + 10
    assert bench.editor.sequence() == bench.model.sequence
    assert f"{LENGTH + 10:,} bp" in bench.status.text()


def test_deleting_five_bases_makes_it_five_shorter(bench):
    bench.editor.set_selection(500, 505)
    assert bench.editor.delete_selection() is True
    assert bench.model.length == LENGTH - 5
    assert bench.editor.sequence() == bench.model.sequence


def test_a_base_typed_into_the_editor_reaches_the_record(bench):
    bench.editor.set_caret(500)
    _press(bench, Qt.Key.Key_G, "g")
    assert bench.model.sequence[500] == "G"
    assert bench.model.length == LENGTH + 1


def test_replacing_bases_changes_the_translation_and_warns(bench):
    start = GENE_AT[0] + 30
    bench.editor.set_selection(start, start + 3)
    bench.editor.insert_text("TAA")
    row = next(r for r in bench.model.cds_checks() if r["label"] == "test gene")
    assert row["internal_stops"] == 1
    assert "stop codon before its end" in bench.notice.text()
    assert bench.notice.level() == "warning"


def test_a_frameshift_is_called_what_it_is(bench):
    bench.editor.set_caret(GENE_AT[0] + 30)
    bench.editor.insert_text("A")
    assert "reading frame has shifted" in bench.notice.text()


def test_an_edit_moves_the_annotations_with_it(bench):
    bench.editor.set_caret(0)
    bench.editor.insert_text("ACGTACGTAC")
    gene = bench.model.features[_index(bench, "test gene")]
    assert (gene["start"], gene["end"]) == (GENE_AT[0] + 10, GENE_AT[1] + 10)


def test_an_edit_is_announced_so_a_host_can_react(bench, qtbot):
    with qtbot.waitSignal(bench.documentChanged):
        bench.editor.set_caret(10)
        bench.editor.insert_text("AAAA")


# -- 9. all six reading frames --------------------------------------------


def test_all_six_frames_can_be_shown(bench):
    bench.frame_box.set_selected(list(FRAMES))
    bench.frame_box.selectionChanged.emit()
    assert bench.editor.frames_shown() == FRAMES
    assert not bench.editor.grab().isNull()


def test_a_frame_reads_the_bases_it_is_drawn_from(bench):
    assert bench.editor.residue_at(GENE_AT[0], 1) == "M"


def test_the_genetic_code_can_be_changed(bench):
    bench.code_box.setCurrentIndex(bench.code_box.findData(11))
    assert bench.model.genetic_code == 11
    assert bench.editor.genetic_code() == 11


def test_the_complement_strand_can_be_shown(bench):
    bench.complement_check.setChecked(True)
    assert bench.editor.complement_shown() is True


def test_the_annotation_lanes_can_be_put_away(bench):
    bench.annotation_check.setChecked(False)
    assert bench.editor.features_shown() is False


# -- 10 and 11. add and delete an annotation ------------------------------


def test_a_selection_becomes_an_annotation_on_every_view(bench):
    bench.editor.set_selection(600, 660)
    bench.panel.name_field.setText("my insert")
    bench.panel.type_box.setCurrentText("misc_feature")
    bench.panel.annotate_button.click()
    index = _index(bench, "my insert")
    assert bench.model.features[index]["start"] == 600
    assert index in bench.map_view.mapped_features()
    assert bench.editor.feature_index_at(620) == index
    assert bench.panel.title.text() == "my insert"


def test_annotating_nothing_asks_for_a_selection_first(bench):
    bench.editor.clear_selection()
    bench.panel.annotate_button.click()
    assert "Select the bases to annotate" in bench.notice.text()


def test_a_deleted_annotation_leaves_every_view(bench):
    index = _index(bench, "lac promoter")
    bench.select_feature(index)
    bench.panel.delete_button.click()
    assert "lac promoter" not in [f.get("label") for f in bench.model.features]
    assert bench.panel.title.text() == "No annotation chosen"
    assert bench.editor.feature_index_at(40) == -1


def test_an_annotation_can_be_renamed_and_moved(bench):
    index = _index(bench, "lac promoter")
    bench.select_feature(index)
    bench.panel.name_field.setText("T7 promoter")
    bench.panel.start_field.setText("11")
    bench.panel.end_field.setText("50")
    bench.panel.apply_button.click()
    feature = bench.model.features[index]
    assert feature["label"] == "T7 promoter"
    assert (feature["start"], feature["end"]) == (10, 50)


def test_an_annotation_of_no_bases_is_refused(bench):
    index = _index(bench, "lac promoter")
    bench.select_feature(index)
    bench.panel.start_field.setText("40")
    bench.panel.end_field.setText("39")
    bench.panel.apply_button.click()
    assert bench.notice.level() == "error"
    assert "one base" in bench.notice.text()


def test_a_colour_of_its_own_can_be_given(bench):
    index = _index(bench, "lac promoter")
    bench.select_feature(index)
    bench.panel.colour_field.setText("#123456")
    bench.panel.apply_button.click()
    assert bench.model.features[index]["colour"] == "#123456"


# -- 12 and 13. the origin and features that cross it ---------------------


def test_the_origin_can_be_moved_to_the_cursor(bench):
    bench.editor.set_caret(LENGTH - 60)
    bench.origin_button.click()
    marker = bench.model.features[_index(bench, "AmpR")]
    assert marker["parts"] == [{"start": 0, "end": 96}]
    assert "origin moved" in bench.status.text()
    assert bench.model.length == LENGTH, "turning a circle changes no DNA"


def test_the_bases_of_a_wrapped_feature_survive_the_origin_moving(bench):
    before = bench.model.feature_sequence(_index(bench, "AmpR"))
    bench.editor.set_caret(777)
    bench.origin_button.click()
    assert bench.model.feature_sequence(_index(bench, "AmpR")) == before


def test_a_linear_construct_is_told_it_has_no_origin(qtbot):
    widget = PlasmidWorkbench(plasmid("linear"))
    qtbot.addWidget(widget)
    widget.set_origin_at_cursor()
    assert "circular construct has an origin" in widget.notice.text()


# -- 14. undo and redo ----------------------------------------------------


def test_an_edit_can_be_undone_and_redone(bench):
    bench.editor.set_caret(500)
    bench.editor.insert_text("ACGTACGTAC")
    assert bench.model.length == LENGTH + 10
    bench.undo_button.click()
    assert bench.model.length == LENGTH
    assert bench.editor.sequence() == SEQUENCE
    bench.redo_button.click()
    assert bench.model.length == LENGTH + 10


def test_undo_is_offered_only_when_there_is_something_to_undo(bench):
    assert bench.undo_button.isEnabled() is False
    assert bench.redo_button.isEnabled() is False
    bench.editor.set_caret(10)
    bench.editor.insert_text("A")
    assert bench.undo_button.isEnabled() is True


def test_what_was_last_done_is_named(bench):
    bench.editor.set_caret(10)
    bench.editor.insert_text("ACGT")
    assert bench.history_label.text() == "Inserted 4 bp at 11"


def test_undoing_a_deleted_annotation_brings_it_back(bench):
    bench.select_feature(_index(bench, "lac promoter"))
    bench.panel.delete_button.click()
    bench.undo_button.click()
    assert "lac promoter" in [f.get("label") for f in bench.model.features]


# -- finding a motif ------------------------------------------------------


def test_a_motif_is_found_and_marked(bench):
    bench.find_field.setText("GAATTCGGATCC")
    bench.find_button.click()
    assert bench.matches()
    assert bench.editor.highlights() == bench.matches()
    assert bench.editor.selection() == bench.matches()[0]
    assert "match 1 of" in bench.notice.text()


def test_finding_again_moves_to_the_next_match(bench):
    bench.find_field.setText("GGGACT")
    bench.find_button.click()
    first = bench.editor.selection()
    bench.find_button.click()
    assert bench.editor.selection() != first
    assert "match 2 of" in bench.notice.text()


def test_a_motif_that_is_not_there_says_so(bench):
    bench.find_field.setText("GGGGGGGGGGGGGGGGGGGG")
    bench.find_button.click()
    assert bench.matches() == []
    assert "is not in this construct" in bench.notice.text()


def test_an_empty_search_does_nothing(bench):
    bench.find_field.setText("")
    bench.find_button.click()
    assert bench.matches() == []


# -- keeping the work -----------------------------------------------------


def test_saving_is_offered_only_once_something_has_changed(bench):
    assert bench.save_button.isEnabled() is False
    bench.editor.set_caret(10)
    bench.editor.insert_text("A")
    assert bench.save_button.isEnabled() is True


def test_saving_hands_out_the_edited_record(bench, qtbot):
    bench.editor.set_caret(10)
    bench.editor.insert_text("ACGTACGTAC")
    with qtbot.waitSignal(bench.saveRequested) as caught:
        bench.save_button.click()
    document = caught.args[0]
    assert document.length == LENGTH + 10
    assert document.name == "pBENCH"
    assert document.topology == "circular"


def test_the_record_on_disk_is_not_touched_until_then(bench):
    original = plasmid()
    bench.editor.set_caret(10)
    bench.editor.insert_text("ACGTACGTAC")
    assert original.sequence == SEQUENCE
    assert bench.model.original_sequence == SEQUENCE


# -- categories -----------------------------------------------------------


def test_the_categories_present_are_offered_and_all_start_shown(bench):
    assert bench.category_box.choices() == bench.map_view.categories()
    assert bench.map_view.hidden_categories() == set()


def test_unticking_a_category_takes_it_off_the_map(bench):
    categories = bench.category_box.choices()
    bench.category_box.set_selected(categories[1:])
    bench.category_box.selectionChanged.emit()
    assert categories[0] in bench.map_view.hidden_categories()


def test_the_legend_names_the_colours_in_use(bench):
    legend = bench.legend()
    assert [key for key, _ in legend] == bench.map_view.categories()
    assert all(not pixmap.isNull() for _, pixmap in legend)


def test_which_category_a_feature_belongs_to_can_be_asked(bench):
    assert bench.category_of(_index(bench, "lac promoter")) == "promoter"
    assert bench.category_of(999) == ""


# -- the name the map is titled with ---------------------------------------


def test_the_map_is_titled_with_the_record_name_by_default(qtbot):
    """With nothing said, the map shows the name the document carries."""

    bench = PlasmidWorkbench(plasmid())
    qtbot.addWidget(bench)
    assert bench.map_view.title() == "pBENCH"


def test_a_given_name_titles_the_map_instead(qtbot):
    """What a construct was saved under beats the name inside its file.

    A record written by another program — or by an older CloneOne, which put
    its own name in the GenBank LOCUS line — carries a name that has nothing
    to do with the construct, so the caller can say what it is really called.
    """

    document = replace(plasmid(), name="CloneOne")
    bench = PlasmidWorkbench(document, name="pET26b-fimH")
    qtbot.addWidget(bench)
    assert bench.map_view.title() == "pET26b-fimH"
