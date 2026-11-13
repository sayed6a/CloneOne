"""The construct reading view: one window on bases, translation and features."""

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeyEvent

from cloneone.desktop.tools.sequence_track import MARGIN, SequenceTrackView

LEADER = "AGGAGGTT" + "ATGAAATACCTGCTGCCGACCGCTGCTGCTGGTCTGCTGCTCCTCGCTGCCCAGCCGGCGATGGCC"
GENE = "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATT"
CONSTRUCT = ("GACT" * 40) + LEADER + "CATGG" + GENE + "AAGCTT" + ("TTAG" * 40)
START = CONSTRUCT.find(GENE)
FEATURES = (
    {
        "type": "CDS",
        "label": "pelB leader",
        "start": CONSTRUCT.find(LEADER) + 8,
        "end": CONSTRUCT.find(LEADER) + len(LEADER),
        "strand": 1,
    },
    {
        "type": "CDS",
        "label": "GOI",
        "start": START,
        "end": START + len(GENE),
        "strand": 1,
        "cloneone_goi": True,
    },
)


def _view(qtbot, *, width: int = 1000) -> SequenceTrackView:
    view = SequenceTrackView()
    qtbot.addWidget(view)
    view.resize(width, 200)
    view.show()
    qtbot.wait(1)  # the band needs its real width before the zoom is fitted
    view.show_construct(
        CONSTRUCT, FEATURES, focus_start=START, focus_end=START + len(GENE), frame_anchor=START
    )
    return view


def test_the_view_opens_on_the_gene_with_its_margin(qtbot):
    view = _view(qtbot)
    assert view.sequence() == CONSTRUCT
    assert view.first_visible_base() == START - MARGIN
    assert view.caret() == START
    assert f"gene {START + 1:,}" in view.position_label.text()


def test_the_translation_follows_the_frame_it_was_given(qtbot):
    view = _view(qtbot)
    assert view.translation_at(START) == "M"
    assert view.translation_at(START + 1) == "M"  # the same codon, not the next
    assert view.translation_at(START + 3) == "S"
    assert view.translation_at(START + 6) == "H"
    # One base out, nothing reads as the gene's own start.
    view.show_construct(CONSTRUCT, FEATURES, focus_start=START, frame_anchor=START + 1)
    assert view.translation_at(START) != "M"


def test_the_zoom_is_fitted_to_the_first_real_width(qtbot):
    """The view is built before Qt lays it out, so the fit waits for a width."""

    view = SequenceTrackView()
    qtbot.addWidget(view)
    view.show_construct(CONSTRUCT, FEATURES, focus_start=START, focus_end=START + len(GENE))
    assert view.band.width() <= 100  # nothing has been laid out yet
    view.resize(1000, 200)
    view.show()
    qtbot.wait(1)
    assert view.first_visible_base() == START - MARGIN
    # The window shows the gene's start and its margin, not the whole construct.
    assert MARGIN < view.visible_bases() < len(CONSTRUCT)


def test_moving_and_zooming_leave_the_sequence_alone(qtbot):
    view = _view(qtbot)
    view.set_offset(0)
    assert view.first_visible_base() == 0
    view.set_offset(len(CONSTRUCT))  # past the end: clamped to the last window
    assert view.first_visible_base() == len(CONSTRUCT) - view.visible_bases()
    close = view.visible_bases()
    view.zoom.setValue(view.zoom.minimum())
    assert view.visible_bases() > close
    assert view.sequence() == CONSTRUCT


def _press(view, key, text=""):
    view.band.keyPressEvent(
        QKeyEvent(QKeyEvent.Type.KeyPress, key, Qt.KeyboardModifier.NoModifier, text)
    )


def test_a_typed_base_is_inserted_where_the_cursor_is(qtbot):
    edits = []
    view = _view(qtbot)
    view.sequenceEdited.connect(edits.append)
    view.set_caret(START)
    _press(view, Qt.Key.Key_G, "g")
    assert view.sequence() == CONSTRUCT[:START] + "G" + CONSTRUCT[START:]
    assert view.caret() == START + 1
    assert edits[-1] == view.sequence()
    _press(view, Qt.Key.Key_Backspace)
    assert view.sequence() == CONSTRUCT
    assert len(edits) == 2


def test_a_letter_that_is_not_a_base_changes_nothing(qtbot):
    view = _view(qtbot)
    view.set_caret(START)
    _press(view, Qt.Key.Key_Z, "z")
    assert view.sequence() == CONSTRUCT


def test_the_cursor_can_be_walked_along_the_sequence(qtbot):
    view = _view(qtbot)
    view.set_caret(START)
    _press(view, Qt.Key.Key_Right)
    assert view.caret() == START + 1
    _press(view, Qt.Key.Key_Left)
    _press(view, Qt.Key.Key_Left)
    assert view.caret() == START - 1


def test_remapped_annotations_do_not_move_the_window(qtbot):
    """A refresh brings new feature coordinates, not a new view."""

    view = _view(qtbot)
    view.set_offset(12)
    before = (view.first_visible_base(), view.visible_bases(), view.caret())
    renamed = [dict(feature, label="renamed") for feature in FEATURES]
    view.update_annotations(renamed, focus_start=START, focus_end=START + len(GENE))
    assert (view.first_visible_base(), view.visible_bases(), view.caret()) == before
    assert [f["label"] for f in view.band.view._features] == ["renamed", "renamed"]
