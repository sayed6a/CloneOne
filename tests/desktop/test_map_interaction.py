"""Reading the map: what a click lands on, what is picked out, and zooming.

The map is painted offscreen here, which is enough: hit testing uses the same
transform the painting does, so a point that the test says is over a feature is
the point the reader would have clicked.
"""

from __future__ import annotations

import math

import pytest
from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtWidgets import QScrollArea

from cloneone.core.contracts import SequenceDocument
from cloneone.desktop.map_view import MIN_ZOOM, RING, MapView

LENGTH = 2400


def plasmid(topology: str = "circular") -> SequenceDocument:
    return SequenceDocument(
        name="pMAP",
        sequence="ACGT" * (LENGTH // 4),
        topology=topology,
        features=[
            {"type": "CDS", "label": "AmpR", "start": 0, "end": 600, "strand": 1},
            {"type": "promoter", "label": "lac", "start": 900, "end": 1000, "strand": 1},
            {"type": "rep_origin", "label": "ori", "start": 1500, "end": 2100, "strand": -1},
            {"type": "primer_bind", "label": "M13F", "start": 1200, "end": 1224, "strand": 1},
        ],
    )


@pytest.fixture
def view(qtbot):
    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(700, 480)
    widget.set_document(plasmid())
    widget.grab()  # one paint, so the transform is the real one
    return widget


def _on_ring(view: MapView, base: int) -> QPointF:
    """The point on the ring band where this base is drawn."""

    angle = base / LENGTH * 2 * math.pi
    return view._transform.map(QPointF(RING * math.sin(angle), -RING * math.cos(angle)))


# -- clicking ---------------------------------------------------------------


def test_a_click_on_an_arrow_finds_that_feature(view):
    assert view.feature_at(_on_ring(view, 300)) == 0
    assert view.feature_at(_on_ring(view, 950)) == 1
    assert view.feature_at(_on_ring(view, 1800)) == 2


def test_a_click_away_from_the_ring_finds_nothing(view):
    centre = view._transform.map(QPointF(0, 0))
    assert view.feature_at(centre) == -1


def test_the_smaller_of_two_overlapping_features_wins(qtbot):
    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(700, 480)
    widget.set_document(
        SequenceDocument(
            name="p",
            sequence="A" * LENGTH,
            topology="circular",
            features=[
                {"type": "CDS", "label": "big", "start": 0, "end": 1200, "strand": 1},
                {"type": "misc_feature", "label": "tag", "start": 300, "end": 360, "strand": 1},
            ],
        )
    )
    widget.grab()
    assert widget.feature_at(_on_ring(widget, 330)) == 1


def test_a_click_reports_the_base_under_it(view):
    base = view.base_at(_on_ring(view, 600))
    assert abs(base - 600) <= 2


def test_clicking_selects_the_feature_and_says_so(view, qtbot):
    with qtbot.waitSignal(view.featureSelected) as caught:
        qtbot.mouseClick(view, Qt.MouseButton.LeftButton, pos=_on_ring(view, 300).toPoint())
    assert caught.args == [0]
    assert view.selected() == 0


def test_clicking_empty_space_clears_the_selection(view, qtbot):
    view.set_selected(0)
    with qtbot.waitSignal(view.featureSelected) as caught:
        qtbot.mouseClick(view, Qt.MouseButton.LeftButton, pos=QPoint(2, 2))
    assert caught.args == [-1]
    assert view.selected() == -1


def test_the_base_clicked_is_reported_as_well(view, qtbot):
    with qtbot.waitSignal(view.positionClicked) as caught:
        qtbot.mouseClick(view, Qt.MouseButton.LeftButton, pos=_on_ring(view, 1200).toPoint())
    assert abs(caught.args[0] - 1200) <= 4


# -- the linear map ---------------------------------------------------------


def test_a_linear_bar_can_be_clicked_too(qtbot):
    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(800, 400)
    widget.set_document(plasmid("linear"))
    widget.grab()
    margin, usable = 24.0, 800 - 48
    # AmpR runs from base 0 and takes the first lane, the longest bar first.
    middle = margin + (300 / LENGTH) * usable
    assert widget.feature_at(QPointF(middle, 58)) == 0


def test_a_linear_click_reports_its_base(qtbot):
    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(800, 400)
    widget.set_document(plasmid("linear"))
    widget.grab()
    margin, usable = 24.0, 800 - 48
    base = widget.base_at(QPointF(margin + 0.5 * usable, 30))
    assert abs(base - LENGTH // 2) <= 4


def test_outside_the_backbone_is_not_a_base(qtbot):
    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(800, 400)
    widget.set_document(plasmid("linear"))
    widget.grab()
    assert widget.base_at(QPointF(2, 30)) == -1


# -- what is picked out -----------------------------------------------------


def test_a_selected_region_is_shaded_and_kept(view):
    view.set_selection(100, 400)
    assert view.selection() == (100, 400)
    assert not view.grab().isNull()


def test_a_region_given_backwards_is_read_the_right_way_round(view):
    view.set_selection(400, 100)
    assert view.selection() == (100, 400)


def test_an_empty_region_is_no_selection(view):
    view.set_selection(100, 100)
    assert view.selection() is None


def test_a_region_beyond_the_record_is_clamped_to_it(view):
    view.set_selection(-50, 99_999)
    assert view.selection() == (0, LENGTH)


def test_a_new_record_starts_with_nothing_picked_out(view):
    view.set_selection(100, 400)
    view.set_selected(1)
    view.set_document(plasmid())
    assert view.selected() == -1
    assert view.selection() is None


# -- categories -------------------------------------------------------------


def test_the_categories_the_record_has_are_offered(view):
    # AmpR is a resistance marker, whatever GenBank type it was given, so the
    # map groups it with the markers rather than with the coding sequences.
    assert view.categories() == ["promoter", "origin", "marker", "primer"]


def test_a_hidden_category_leaves_the_map(view):
    view.set_hidden_categories({"primer"})
    assert 3 not in view.mapped_features()
    assert view.hidden_categories() == {"primer"}
    assert not view.grab().isNull()


def test_showing_a_category_again_brings_it_back(view):
    view.set_hidden_categories({"primer", "marker"})
    view.set_hidden_categories(set())
    assert sorted(view.mapped_features()) == [0, 1, 2, 3]


def test_a_hidden_feature_cannot_be_clicked(view):
    view.set_hidden_categories({"marker"})
    view.grab()
    assert view.feature_at(_on_ring(view, 300)) == -1


# -- zooming ----------------------------------------------------------------


def test_the_map_starts_fitted(view):
    assert view.zoom() == MIN_ZOOM


def test_zooming_in_and_out_comes_back_to_the_fit(view):
    view.zoom_in()
    assert view.zoom() > MIN_ZOOM
    view.zoom_out()
    assert view.zoom() == pytest.approx(MIN_ZOOM)


def test_zoom_does_not_go_below_the_fit(view):
    view.zoom_out()
    view.zoom_out()
    assert view.zoom() == MIN_ZOOM


def test_fit_returns_from_any_zoom(view):
    view.set_zoom(8.0)
    assert view.zoom() == 8.0
    view.fit()
    assert view.zoom() == MIN_ZOOM


def test_zoom_is_capped(view):
    view.set_zoom(10_000.0)
    assert view.zoom() <= 16.0


def test_a_zoomed_map_asks_for_more_room(qtbot):
    area = QScrollArea()
    widget = MapView()
    area.setWidget(widget)
    area.setWidgetResizable(True)
    qtbot.addWidget(area)
    area.resize(700, 480)
    widget.set_document(plasmid())
    area.show()
    qtbot.waitExposed(area)
    before = widget.minimumWidth()
    widget.set_zoom(4.0)
    assert widget.minimumWidth() > before
    assert widget.required_width() > area.viewport().width()


def test_zooming_keeps_the_point_under_the_cursor(qtbot):
    area = QScrollArea()
    widget = MapView()
    area.setWidget(widget)
    area.setWidgetResizable(True)
    qtbot.addWidget(area)
    area.resize(700, 480)
    widget.set_document(plasmid())
    area.show()
    qtbot.waitExposed(area)
    widget.grab()
    cursor = QPointF(600, 300)
    widget._zoom_about(4.0, cursor)
    # The scroll bars moved so that what was under the cursor still is: a map
    # that simply grew from its middle would have left it behind.
    assert area.horizontalScrollBar().value() > 0
    assert area.verticalScrollBar().value() > 0


def test_a_map_outside_a_scroll_area_still_zooms(view):
    view.set_zoom(3.0)
    assert view.zoom() == 3.0
    assert not view.grab().isNull()


def test_the_wheel_alone_is_left_for_the_page(view):
    before = view.zoom()
    from PySide6.QtCore import QEvent
    from PySide6.QtGui import QWheelEvent

    event = QWheelEvent(
        QPointF(100, 100),
        view.mapToGlobal(QPointF(100, 100)),
        QPoint(0, 0),
        QPoint(0, 120),
        Qt.MouseButton.NoButton,
        Qt.KeyboardModifier.NoModifier,
        Qt.ScrollPhase.NoScrollPhase,
        False,
    )
    view.wheelEvent(event)
    assert view.zoom() == before
    assert event.type() == QEvent.Type.Wheel


def test_the_wheel_with_the_zoom_key_zooms(view):
    from PySide6.QtGui import QWheelEvent

    before = view.zoom()
    event = QWheelEvent(
        QPointF(100, 100),
        view.mapToGlobal(QPointF(100, 100)),
        QPoint(0, 0),
        QPoint(0, 120),
        Qt.MouseButton.NoButton,
        Qt.KeyboardModifier.ControlModifier,
        Qt.ScrollPhase.NoScrollPhase,
        False,
    )
    view.wheelEvent(event)
    assert view.zoom() > before


# -- the drawing itself -----------------------------------------------------


def test_both_shapes_paint_with_a_feature_picked_out(view):
    view.set_selected(2)
    view.set_selection(1500, 2100)
    assert not view.grab().isNull()
    view.set_mode("linear")
    assert not view.grab().isNull()


def test_an_empty_record_paints_nothing_and_does_not_fail(qtbot):
    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(400, 300)
    widget.set_document(SequenceDocument(name="empty", sequence=""))
    assert not widget.grab().isNull()
    assert widget.feature_at(QPointF(10, 10)) == -1
    assert widget.base_at(QPointF(10, 10)) == -1


def test_double_clicking_a_feature_fills_the_map_with_it(view, qtbot):
    with qtbot.waitSignal(view.featureSelected):
        qtbot.mouseDClick(view, Qt.MouseButton.LeftButton, pos=_on_ring(view, 950).toPoint())
    assert view.selected() == 1
    # The promoter is 100 bp of 2,400, so the map goes a long way in.
    assert view.zoom() > 4.0


def test_double_clicking_empty_space_changes_nothing(view, qtbot):
    before = view.zoom()
    qtbot.mouseDClick(view, Qt.MouseButton.LeftButton, pos=QPoint(2, 2))
    assert view.zoom() == before


def test_zooming_to_a_region_works_without_a_scroll_area(view):
    view.zoom_to_region(100, 400, zoom=3.0)
    assert view.zoom() == 3.0


# -- a crowded ring --------------------------------------------------------


def crowded(count: int = 48) -> SequenceDocument:
    """A record with more annotations than a ring has room to name."""

    step = LENGTH // count
    return SequenceDocument(
        name="pCROWD",
        sequence="ACGT" * (LENGTH // 4),
        topology="circular",
        features=[
            {
                "type": "misc_feature",
                # The big one is first so that size, not order, decides.
                "label": "whole backbone" if index == 0 else f"site {index}",
                "start": index * step,
                "end": index * step + (900 if index == 0 else 12),
                "strand": 1,
            }
            for index in range(count)
        ],
    )


@pytest.fixture
def packed(qtbot) -> MapView:
    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(700, 480)
    widget.set_document(crowded())
    widget.grab()
    return widget


def test_a_crowded_ring_writes_only_the_names_it_has_room_for(packed):
    assert packed.label_limit() == 32
    assert packed.unlabelled_count() == 16


def test_the_largest_features_are_the_ones_named(packed):
    from cloneone.desktop.map_layout import circular_layout

    features = circular_layout(packed._spans, LENGTH, label_limit=packed.label_limit())
    named = [f.span.label for f in features if f.labelled]
    assert "whole backbone" in named
    assert len(named) == 32


def test_an_unnamed_feature_is_still_on_the_map_and_still_clickable(packed):
    # Every feature is drawn and every one answers a click; only the writing
    # is left out, which is the whole of what the limit does.
    assert len(packed.mapped_features()) == 48
    smallest = packed._spans[-1]
    assert packed.feature_at(_on_ring(packed, smallest.start + 5)) == smallest.index


def test_zooming_in_writes_more_of_the_names(packed):
    before = packed.unlabelled_count()
    packed.set_zoom(4.0)
    assert packed.label_limit() > 32
    assert packed.unlabelled_count() < before
    assert packed.unlabelled_count() == 0


def test_an_uncrowded_ring_names_everything(view):
    assert view.unlabelled_count() == 0


def test_pointing_at_a_feature_names_it_whatever_the_map_drew(packed):
    packed._describe_under(_on_ring(packed, packed._spans[-1].start + 5))
    tip = packed.toolTip()
    assert "site " in tip
    assert "12 bp" in tip
    assert "forward" in tip


def test_the_tip_carries_the_record_s_own_name_not_the_drawn_one(qtbot):
    """A long note is shortened for drawing; pointing at it reads it in full."""

    widget = MapView()
    qtbot.addWidget(widget)
    widget.resize(700, 480)
    widget.set_document(
        SequenceDocument(
            name="p",
            sequence="A" * LENGTH,
            topology="circular",
            features=[
                {
                    "type": "repeat_region",
                    "label": "corresponds to one of the 38bp repeats found in Tn3",
                    "start": 0,
                    "end": 600,
                    "strand": 1,
                }
            ],
        )
    )
    widget.grab()
    assert widget._spans[0].label == "repeat_region"
    widget._describe_under(_on_ring(widget, 300))
    assert widget.toolTip().startswith("corresponds to one of the 38bp repeats")


def test_pointing_at_nothing_clears_the_tip(packed):
    packed.setToolTip("something")
    packed._describe_under(QPointF(2, 2))
    assert packed.toolTip() == ""


# -- the restriction sites the panel found ---------------------------------


def _many_sites(count: int = 40) -> list[dict]:
    """Sites spread evenly round the construct, named so each is its own."""

    step = LENGTH // count
    return [
        {"enzyme": f"Enz{index}", "start": index * step, "end": index * step + 6}
        for index in range(count)
    ]


def test_sites_are_marked_and_named_on_the_ring(view):
    view.set_sites(_many_sites(6))
    view.grab()
    assert len(view.sites()) == 6
    assert view.named_sites() == [f"Enz{index}" for index in range(6)]


# A small map to start from, so that enlarging it four times over in these
# tests still paints a pixmap of a sane size.
SMALL = (320, 240)


def _zoom_in(view: MapView, zoom: float) -> None:
    """Zoom the map and grow it, which is what the scroll area round it does."""

    view.set_zoom(zoom)
    view.resize(int(SMALL[0] * zoom), int(SMALL[1] * zoom))
    view.grab()


def test_a_crowded_ring_names_what_fits_and_zooming_names_more(view):
    """Forty sites cannot all be named at once; the map does not pretend.

    What is written is what there is room for, and the rest arrive as the
    ring is enlarged under names that grow more slowly than it does. The
    tick for every site is drawn at every zoom: none of them is hidden.
    """

    view.resize(*SMALL)
    view.set_sites(_many_sites(40))
    view.grab()
    close = len(view.named_sites())
    assert 0 < close < 40, "a ring this size cannot carry forty names"
    _zoom_in(view, 4.0)
    assert len(view.named_sites()) > close
    assert set(view.named_sites()) <= {site["enzyme"] for site in view.sites()}


def test_the_line_names_more_of_them_when_it_is_stretched(view):
    """The same bargain on the linear map, where zoom lengthens the axis."""

    view.set_mode("linear")
    view.resize(*SMALL)
    view.set_sites(_many_sites(40))
    view.grab()
    close = len(view.named_sites())
    _zoom_in(view, 4.0)
    assert len(view.named_sites()) > close


def test_an_annotation_lets_the_one_underneath_show_through(view):
    """A gene and the CDS inside it are drawn at the one radius.

    Painted solid, whichever went down second would rub the other out, and a
    record full of nested features would read as the smallest ones only.
    """

    from cloneone.desktop.map_view import FEATURE_ALPHA, _feature_colour

    assert _feature_colour("cds").alpha() == FEATURE_ALPHA
    assert FEATURE_ALPHA < 255
    # The one being looked at is drawn solid; it is the subject, and it
    # carries an outline of its own as well.
    assert _feature_colour("cds", chosen=True).alpha() == 255
