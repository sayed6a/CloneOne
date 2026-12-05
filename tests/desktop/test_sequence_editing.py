"""The nucleotide editor: selecting, editing, the other strand and the frames.

What is tested here is the view's own behaviour. Where a view is driven by an
editable record it makes no edit of its own but asks for one, and that asking
is tested too: it is the join between the editor and the record.
"""

from __future__ import annotations

from PySide6.QtCore import QPoint, Qt
from PySide6.QtGui import QGuiApplication, QKeyEvent

from cloneone.desktop.tools.sequence_track import (
    DRAG_SELECT,
    EDIT_REQUEST,
    FRAMES,
    SequenceTrackView,
)

GENE = "ATG" + "AAACCCGGGACT" * 8 + "TAA"  # 102 bp of whole codons
CONSTRUCT = ("GACT" * 25) + GENE + ("TTAG" * 25)
START = CONSTRUCT.find(GENE)
FEATURES = (
    {"type": "CDS", "label": "GOI", "start": START, "end": START + len(GENE), "strand": 1},
    {"type": "misc_feature", "label": "tag", "start": START, "end": START + 18, "strand": 1},
)


def _view(qtbot, *, width: int = 1000) -> SequenceTrackView:
    view = SequenceTrackView()
    qtbot.addWidget(view)
    view.resize(width, 260)
    view.show()
    qtbot.wait(1)
    view.show_construct(
        CONSTRUCT, FEATURES, focus_start=START, focus_end=START + len(GENE), frame_anchor=START
    )
    return view


def _press(view, key, text="", modifier=Qt.KeyboardModifier.NoModifier):
    view.band.keyPressEvent(QKeyEvent(QKeyEvent.Type.KeyPress, key, modifier, text))


COMMAND = Qt.KeyboardModifier.ControlModifier


# -- selecting --------------------------------------------------------------


def test_nothing_is_selected_to_begin_with(qtbot):
    view = _view(qtbot)
    assert view.selection() is None
    assert view.selected_text() == ""


def test_a_region_can_be_selected_and_read_back(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START + 9)
    assert view.selection() == (START, START + 9)
    assert view.selected_text() == "ATGAAACCC"


def test_a_region_given_backwards_is_read_the_right_way_round(qtbot):
    view = _view(qtbot)
    view.set_selection(START + 9, START)
    assert view.selection() == (START, START + 9)


def test_an_empty_region_is_no_selection(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START)
    assert view.selection() is None


def test_selecting_says_what_was_selected(qtbot):
    view = _view(qtbot)
    with qtbot.waitSignal(view.selectionChanged) as caught:
        view.set_selection(10, 20)
    assert caught.args == [10, 20]


def test_the_whole_construct_can_be_selected(qtbot):
    view = _view(qtbot)
    view.select_all()
    assert view.selection() == (0, len(CONSTRUCT))


def test_escape_lets_the_selection_go(qtbot):
    view = _view(qtbot)
    view.set_selection(10, 20)
    _press(view, Qt.Key.Key_Escape)
    assert view.selection() is None


def test_the_selection_is_named_in_the_status_line(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START + 9)
    assert f"selected {START + 1:,}" in view.position_label.text()
    assert "(9 bp)" in view.position_label.text()


def test_shift_and_an_arrow_extend_the_selection(qtbot):
    view = _view(qtbot)
    view.set_caret(START)
    view._anchor = START
    _press(view, Qt.Key.Key_Right, modifier=Qt.KeyboardModifier.ShiftModifier)
    assert view.selection() == (START, START + 1)


def test_an_arrow_on_its_own_lets_the_selection_go(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START + 9)
    _press(view, Qt.Key.Key_Right)
    assert view.selection() is None


# -- selecting with the mouse ----------------------------------------------


def test_dragging_pans_in_the_reading_view(qtbot):
    view = _view(qtbot)
    assert view.drag_action() != DRAG_SELECT
    view.zoom.setValue(view.zoom.maximum())  # zoomed in, so there is room to move
    view.set_offset(100)
    qtbot.mousePress(view.band, Qt.MouseButton.LeftButton, pos=QPoint(400, 60))
    qtbot.mouseMove(view.band, QPoint(200, 60))
    assert view.selection() is None, "dragging reads the construct here, it does not select"
    assert view.first_visible_base() > 100


def test_dragging_selects_in_an_editing_view(qtbot):
    view = _view(qtbot)
    view.set_drag_action(DRAG_SELECT)
    qtbot.mousePress(view.band, Qt.MouseButton.LeftButton, pos=QPoint(200, 60))
    qtbot.mouseMove(view.band, QPoint(400, 60))
    selection = view.selection()
    assert selection is not None
    assert selection[1] > selection[0]


def test_double_clicking_an_annotation_selects_all_of_it(qtbot):
    view = _view(qtbot)
    view.go_to(START + 40)
    qtbot.wait(1)
    base = START + 40
    x = (base - view.first_visible_base()) * view._base_width + 10
    with qtbot.waitSignal(view.featureChosen) as caught:
        qtbot.mouseDClick(view.band, Qt.MouseButton.LeftButton, pos=QPoint(int(x), 60))
    assert caught.args == [0]  # the gene, not the tag, covers base 40 of it
    assert view.selection() == (START, START + len(GENE))


def test_which_annotation_covers_a_base_prefers_the_smaller(qtbot):
    view = _view(qtbot)
    assert view.feature_index_at(START + 3) == 1  # the tag, inside the gene
    assert view.feature_index_at(START + 40) == 0
    assert view.feature_index_at(0) == -1


# -- editing ---------------------------------------------------------------


def test_typing_over_a_selection_replaces_it(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START + 3)
    _press(view, Qt.Key.Key_T, "t")
    assert view.sequence() == CONSTRUCT[:START] + "T" + CONSTRUCT[START + 3 :]
    assert view.selection() is None


def test_deleting_a_selection_takes_all_of_it_out(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START + 10)
    _press(view, Qt.Key.Key_Backspace)
    assert view.sequence() == CONSTRUCT[:START] + CONSTRUCT[START + 10 :]
    assert len(view.sequence()) == len(CONSTRUCT) - 10


def test_the_delete_key_takes_the_base_after_the_cursor(qtbot):
    view = _view(qtbot)
    view.set_caret(START)
    _press(view, Qt.Key.Key_Delete)
    assert view.sequence() == CONSTRUCT[:START] + CONSTRUCT[START + 1 :]


def test_a_selection_can_be_copied_and_pasted(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START + 3)
    assert view.copy() == "ATG"
    assert QGuiApplication.clipboard().text() == "ATG"
    view.clear_selection()
    view.set_caret(0)
    view.paste()
    assert view.sequence().startswith("ATG" + CONSTRUCT)


def test_cutting_copies_and_then_deletes(qtbot):
    view = _view(qtbot)
    view.set_selection(START, START + 3)
    assert view.cut() == "ATG"
    assert view.sequence() == CONSTRUCT[:START] + CONSTRUCT[START + 3 :]


def test_pasting_keeps_only_bases(qtbot):
    view = _view(qtbot)
    QGuiApplication.clipboard().setText("acg t\n123\nTTT")
    view.set_caret(0)
    view.paste()
    assert view.sequence().startswith("ACGTTTT")


def test_the_command_keys_do_their_work(qtbot):
    view = _view(qtbot)
    _press(view, Qt.Key.Key_A, modifier=COMMAND)
    assert view.selection() == (0, len(CONSTRUCT))
    _press(view, Qt.Key.Key_C, modifier=COMMAND)
    assert QGuiApplication.clipboard().text() == CONSTRUCT


# -- asking rather than editing --------------------------------------------


def test_a_view_bound_to_a_record_asks_instead_of_editing(qtbot):
    view = _view(qtbot)
    view.set_edit_mode(EDIT_REQUEST)
    asked = []
    view.editRequested.connect(asked.append)
    view.set_caret(START)
    _press(view, Qt.Key.Key_G, "g")
    assert asked == [{"action": "insert", "start": START, "end": START, "text": "G"}]
    assert view.sequence() == CONSTRUCT, "the record is changed by its owner, not here"


def test_a_deletion_is_asked_for_in_the_same_way(qtbot):
    view = _view(qtbot)
    view.set_edit_mode(EDIT_REQUEST)
    asked = []
    view.editRequested.connect(asked.append)
    view.set_selection(START, START + 10)
    _press(view, Qt.Key.Key_Backspace)
    assert asked == [{"action": "delete", "start": START, "end": START + 10, "text": ""}]


def test_a_replacement_is_asked_for_as_one_edit(qtbot):
    view = _view(qtbot)
    view.set_edit_mode(EDIT_REQUEST)
    asked = []
    view.editRequested.connect(asked.append)
    view.set_selection(START, START + 3)
    view.insert_text("TTTT")
    assert asked == [{"action": "replace", "start": START, "end": START + 3, "text": "TTTT"}]


def test_an_editing_view_still_takes_a_new_sequence_from_its_owner(qtbot):
    view = _view(qtbot)
    view.set_edit_mode(EDIT_REQUEST)
    view.replace_sequence("ACGT" * 10)
    assert view.sequence() == "ACGT" * 10
    assert view.caret() <= 40


# -- the other strand and the frames ---------------------------------------


def test_the_complement_can_be_shown_and_takes_room(qtbot):
    view = _view(qtbot)
    before = view.band.height()
    view.set_complement_shown(True)
    assert view.complement_shown() is True
    assert view.band.height() > before
    assert not view.grab().isNull()
    view.set_complement_shown(False)
    assert view.band.height() == before


def test_all_six_frames_can_be_shown_at_once(qtbot):
    view = _view(qtbot)
    before = view.band.height()
    view.set_frames_shown(FRAMES)
    assert view.frames_shown() == FRAMES
    assert view.band.height() > before
    assert not view.grab().isNull()


def test_the_frames_are_listed_in_their_usual_order(qtbot):
    view = _view(qtbot)
    view.set_frames_shown(["-2", "+3", "+1"])
    assert view.frames_shown() == ("+1", "+3", "-2")


def test_a_frame_says_where_its_codons_begin_and_which_strand_it_reads(qtbot):
    view = _view(qtbot)
    assert view.frame_reading("+1") == (0, 1)
    assert view.frame_reading("+2") == (1, 1)
    assert view.frame_reading("+3") == (2, 1)
    anchor, strand = view.frame_reading("-1")
    assert strand == -1
    assert anchor == len(CONSTRUCT) % 3


def test_a_minus_sign_typed_as_a_dash_is_understood(qtbot):
    view = _view(qtbot)
    view.set_frames_shown(["−2"])
    assert view.frames_shown() == ("-2",)


def test_a_residue_can_be_read_on_either_strand(qtbot):
    view = _view(qtbot)
    assert view.residue_at(START, 1) == "M"
    assert view.residue_at(START, -1) == "H"  # CAT on the other strand


def test_no_frame_chosen_still_reads_the_one_it_was_anchored_to(qtbot):
    view = _view(qtbot)
    assert view.frames_shown() == ()
    assert view.translation_at(START) == "M"
    assert not view.grab().isNull()


# -- going to a base and marking what was found ----------------------------


def test_going_to_a_base_centres_the_window_on_it(qtbot):
    view = _view(qtbot)
    view.go_to(len(CONSTRUCT) - 20)
    assert view.caret() == len(CONSTRUCT) - 20
    assert view.first_visible_base() <= view.caret()


def test_what_a_search_found_is_marked(qtbot):
    view = _view(qtbot)
    view.set_highlights([(START, START + 6), (0, 4)])
    assert view.highlights() == [(0, 4), (START, START + 6)]
    assert not view.grab().isNull()


def test_marks_outside_the_construct_are_dropped(qtbot):
    view = _view(qtbot)
    view.set_highlights([(10, 10), (-5, 3), (0, 99_999)])
    assert view.highlights() == [(0, 3), (0, len(CONSTRUCT))]


def test_choosing_a_region_brings_it_into_view(qtbot):
    view = _view(qtbot)
    view.select_region(len(CONSTRUCT) - 30, len(CONSTRUCT) - 10)
    assert view.selection() == (len(CONSTRUCT) - 30, len(CONSTRUCT) - 10)
    assert view.first_visible_base() <= len(CONSTRUCT) - 30


def test_two_annotations_of_the_same_stretch_both_draw(qtbot):
    """A gene and the CDS inside it share coordinates, as real records do."""

    view = SequenceTrackView()
    qtbot.addWidget(view)
    view.resize(900, 260)
    view.show()
    qtbot.wait(1)
    same = (
        {"type": "gene", "label": "bla", "start": 10, "end": 100, "strand": 1},
        {"type": "CDS", "label": "AmpR", "start": 10, "end": 100, "strand": 1},
    )
    view.show_construct(CONSTRUCT, same, focus_start=0, focus_end=0)
    assert not view.grab().isNull()
    assert view.feature_index_at(50) in (0, 1)
