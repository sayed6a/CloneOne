"""Circular and linear maps painted from CloneOne's feature coordinates.

The map is read as well as drawn: a feature can be clicked, the selection is
shown, categories of annotation can be put away, and the drawing can be zoomed
into and moved about. What it never does is change the record; the view reports
what was clicked and leaves the decision to whatever is holding it.

Restriction sites are drawn too, in blue and named, but they are not features:
they are what a scan found in the sequence a moment ago, not something the
record says. They are given with ``set_sites`` and go when the sequence
changes, which is why they are kept apart from the annotations.
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from PySide6.QtCore import QEvent, QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainter, QPen, QPolygonF, QTransform
from PySide6.QtWidgets import QAbstractScrollArea, QSizePolicy, QWidget

from cloneone.core.contracts import SequenceDocument
from cloneone.desktop.map_layout import (
    TYPE_COLOURS,
    FeatureSpan,
    circular_layout,
    feature_spans,
    linear_layout,
    normalised_site,
)
from cloneone.desktop.theme import COLOURS

MAX_MAPPED_FEATURES = 60
RING = 110.0
BAND = 7.0
HEAD = 9.0
MIN_ZOOM = 1.0
MAX_ZOOM = 16.0
ZOOM_STEP = 1.3
# How far from a band or a bar a click still counts as hitting it.
GRAB = 4.0
# Labels are stacked 17 units apart down each side of the ring, and the ring's
# own drawing is about 274 units tall. Sixteen a side is therefore as many as
# can be written without the column of names growing taller than the map and
# scaling the ring down to fit it. Zooming in buys room for proportionately
# more, which is how the rest are read.
LABELS_PER_SIDE = 16
# How solid a feature's colour is. Two annotations of the same stretch — a
# gene and the CDS inside it, which real records are full of — are drawn at
# the same radius, so an opaque arc would hide whichever is under it. At this
# much alpha the one beneath reads through the one on top, and where they
# overlap the colour deepens, which is itself the sign that two are there.
FEATURE_ALPHA = 165
# How far inside the ring a restriction-site tick reaches.
SITE_TICK = 11.0
# The enzyme names are drawn at this size in real pixels whatever the map is
# scaled to, which is what lets zooming in make room for more of them.
SITE_NAME_PX = 10
#: As large as an enzyme name is allowed to grow when the map is zoomed into.
SITE_NAME_MAX_PX = 22
# How much further in the base numbers sit once the sites are marked. The
# numbers are written flat, so near the sides of the ring they reach outwards
# into the band the enzyme names run round; this clears it.
COORDINATE_INSET = 26.0
# On a line, the sites are marked on the axis and named under it, and the
# annotation lanes move down by this much to leave the names their room.
SITE_LANE = 18.0


def _feature_colour(key: str, *, chosen: bool = False) -> QColor:
    """A feature's colour, see-through enough for what it covers to show.

    The one picked out is drawn solid: it is the one being looked at, and it
    has an outline round it as well.
    """

    colour = QColor(TYPE_COLOURS[key])
    if not chosen:
        colour.setAlpha(FEATURE_ALPHA)
    return colour


def _site_middle(site: Mapping, length: int) -> float:
    """Where a site's mark belongs, measured round the origin where it wraps."""

    if length <= 0:
        return 0.0
    return ((site["start"] + site["end"]) / 2) % length


def _point(radius: float, angle: float) -> QPointF:
    return QPointF(radius * math.sin(angle), -radius * math.cos(angle))


def _band(a0: float, a1: float, strand: int, head_here: bool) -> QPolygonF:
    """An arc band from a0 to a1 (clockwise radians), with an arrow head if asked."""
    outer, inner = RING + BAND, RING - BAND
    head = min(HEAD / RING, (a1 - a0) * 0.45) if head_here and strand else 0.0
    start = a0 + head if strand < 0 else a0
    end = a1 - head if strand > 0 else a1
    steps = max(2, int(abs(end - start) / math.radians(1.5)) + 1)
    outer_points = [_point(outer, start + (end - start) * i / (steps - 1)) for i in range(steps)]
    inner_points = [_point(inner, end - (end - start) * i / (steps - 1)) for i in range(steps)]
    points = []
    if strand < 0 and head:
        points.append(_point(RING, a0))
    points.extend(outer_points)
    if strand > 0 and head:
        points.append(_point(RING, a1))
    points.extend(inner_points)
    return QPolygonF(points)


def _bar(x0: float, x1: float, y: float, height: float, strand: int) -> QPolygonF:
    """A bar with a pointed tip at its leading end, so the strand can be seen."""

    width = max(1.0, x1 - x0)
    tip = min(7.0, width * 0.4) if strand else 0.0
    middle = y + height / 2
    if strand > 0:
        points = [
            (x0, y),
            (x1 - tip, y),
            (x1, middle),
            (x1 - tip, y + height),
            (x0, y + height),
        ]
    elif strand < 0:
        points = [
            (x1, y),
            (x0 + tip, y),
            (x0, middle),
            (x0 + tip, y + height),
            (x1, y + height),
        ]
    else:
        points = [(x0, y), (x1, y), (x1, y + height), (x0, y + height)]
    return QPolygonF([QPointF(*pair) for pair in points])


def _tick_step(length: int) -> int:
    """A round interval that puts roughly eight coordinates round the map."""

    if length <= 0:
        return 1
    rough = length / 8
    power = 10 ** max(0, int(math.log10(rough)))
    for multiple in (1, 2, 5, 10):
        if multiple * power >= rough:
            return int(multiple * power)
    return int(10 * power)


class MapView(QWidget):
    """A feature map drawn as a ring or as a line.

    ``set_document`` starts from the record's own topology, which is the
    honest default. It is not the only useful drawing, though: a region of a
    plasmid reads better as a line, and a linear construct meant for
    circularisation reads better as a ring, so ``set_mode`` lets the reader
    choose. The shape drawn is a way of looking, not a claim about the
    molecule; the topology in the record never changes here.
    """

    #: The feature that was clicked, by its position in the record; -1 for none.
    featureSelected = Signal(int)
    #: The base that was clicked, counted from zero.
    positionClicked = Signal(int)

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.mode = "empty"
        self._chosen = ""
        self._document: SequenceDocument | None = None
        self._spans: list[FeatureSpan] = []
        self._all_spans: list[FeatureSpan] = []
        self._hidden: set[str] = set()
        self._selected = -1
        self._selection: tuple[int, int] | None = None
        self._sites: list[dict] = []
        # The enzyme names the last paint had room for, so what the map says
        # can be asked of it rather than read off the screen.
        self._named_sites: list[str] = []
        # What the map is titled. The record's own name unless a host tells
        # the view what the record is called where it was opened from: a file
        # can hold any name its writer put in it, and the person knows the
        # construct by the name it was saved under.
        self._title = ""
        self._zoom = 1.0
        self._pan_from: tuple[QPointF, int, int] | None = None
        self._transform = QTransform()
        self._laying_out = False
        self.setMinimumSize(320, 240)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.setMouseTracking(True)

    # -- what is drawn -----------------------------------------------------

    def set_title(self, name: str) -> None:
        """Title the map with this name instead of the record's own."""

        self._title = str(name or "")
        self.update()

    def title(self) -> str:
        """The name the map is drawn with."""

        if self._title:
            return self._title
        return str(getattr(self._document, "name", "") or "")

    def set_document(self, document: SequenceDocument) -> None:
        self._document = document
        self._all_spans = sorted(
            feature_spans(document), key=lambda s: s.end - s.start, reverse=True
        )
        self._selected = -1
        self._selection = None
        # A site is a position in the sequence that was scanned. This may be
        # a different sequence, so the old answers are dropped rather than
        # redrawn against bases they were not found in.
        self._sites = []
        self.mode = self._chosen or self.topology_mode(document)
        self._apply_filter()

    def _apply_filter(self) -> None:
        shown = [span for span in self._all_spans if span.colour_key not in self._hidden]
        self._spans = shown[:MAX_MAPPED_FEATURES]
        self._update_geometry()
        self.update()

    @staticmethod
    def topology_mode(document: SequenceDocument) -> str:
        """The shape the record itself implies."""

        return "circular" if str(document.topology).lower() == "circular" else "linear"

    def set_mode(self, mode: str) -> None:
        """Draw it as a ring or as a line, whatever the record says it is.

        An empty ``mode`` gives the choice back to the record.
        """

        wanted = str(mode or "").lower()
        self._chosen = wanted if wanted in ("circular", "linear") else ""
        if self._document is None:
            return
        self.mode = self._chosen or self.topology_mode(self._document)
        self._update_geometry()
        self.update()

    def categories(self) -> list[str]:
        """The annotation categories this record actually has, in map order."""

        seen = {span.colour_key for span in self._all_spans}
        return [key for key in TYPE_COLOURS if key in seen]

    def set_hidden_categories(self, keys) -> None:
        """Put these categories of annotation away; the rest stay drawn."""

        self._hidden = {str(key) for key in keys}
        self._apply_filter()

    def hidden_categories(self) -> set[str]:
        return set(self._hidden)

    def mapped_features(self) -> list[int]:
        """Which features of the record are on the map as it stands."""

        return [span.index for span in self._spans]

    # -- what is picked out ------------------------------------------------

    def selected(self) -> int:
        return self._selected

    def set_selected(self, index: int) -> None:
        """Pick out one feature of the record, or -1 for none."""

        wanted = int(index)
        if wanted == self._selected:
            return
        self._selected = wanted
        self.update()

    def selection(self) -> tuple[int, int] | None:
        return self._selection

    def set_selection(self, start: int, end: int) -> None:
        """Shade the bases from ``start`` to ``end`` on the map."""

        if self._document is None:
            return
        length = len(self._document.sequence)
        low, high = sorted((max(0, min(int(start), length)), max(0, min(int(end), length))))
        self._selection = None if high <= low else (low, high)
        self.update()

    def clear_selection(self) -> None:
        self._selection = None
        self.update()

    def set_sites(self, sites) -> None:
        """Mark the restriction sites a scan found, each named by its enzyme.

        Each is ``{"enzyme", "start", "end"}`` in base coordinates, or a bare
        ``(start, end)`` pair. An empty list takes the marks away.

        ``end`` runs past the last base where the site crosses the origin, which
        is how the mark is placed at the site's real middle rather than at the
        middle of the part before the origin.
        """

        if self._document is None:
            self._sites = []
            return
        length = len(self._document.sequence)
        kept = []
        for site in sites or ():
            if isinstance(site, Mapping):
                start, end = int(site.get("start", 0)), int(site.get("end", 0))
                enzyme = str(site.get("enzyme") or "")
            else:
                start, end = (int(value) for value in site)
                enzyme = ""
            bounds = normalised_site(start, end, length)
            if bounds is not None:
                kept.append({"enzyme": enzyme, "start": bounds[0], "end": bounds[1]})
        self._sites = sorted(kept, key=lambda site: (site["start"], site["end"]))
        self._update_geometry()
        self.update()

    def sites(self) -> list[dict]:
        return [dict(site) for site in self._sites]

    def named_sites(self) -> list[str]:
        """Which enzymes the last drawing had room to name."""

        return list(self._named_sites)

    # -- zooming and moving ------------------------------------------------

    def zoom(self) -> float:
        return self._zoom

    def set_zoom(self, zoom: float) -> None:
        self._zoom_about(float(zoom), QPointF(self.width() / 2, self.height() / 2))

    def zoom_in(self) -> None:
        self._zoom_about(self._zoom * ZOOM_STEP, QPointF(self.width() / 2, self.height() / 2))

    def zoom_out(self) -> None:
        self._zoom_about(self._zoom / ZOOM_STEP, QPointF(self.width() / 2, self.height() / 2))

    def fit(self) -> None:
        """Back to the whole map in the space there is."""

        self._zoom_about(MIN_ZOOM, QPointF(self.width() / 2, self.height() / 2))

    def zoom_to_region(self, start: int, end: int, *, zoom: float = 4.0) -> None:
        """Enlarge the map and bring this stretch of sequence into view."""

        if self._document is None:
            return
        length = max(1, len(self._document.sequence))
        middle = (max(0, int(start)) + max(0, int(end))) / 2 / length
        self._zoom_about(float(zoom), QPointF(self.width() / 2, self.height() / 2))
        area = self._scroll_area()
        if area is None:
            return
        if self.mode == "linear":
            bar = area.horizontalScrollBar()
            bar.setValue(int(middle * self.width() - area.viewport().width() / 2))
        else:
            angle = middle * 2 * math.pi
            centre = self._transform.map(_point(RING, angle))
            area.horizontalScrollBar().setValue(int(centre.x() - area.viewport().width() / 2))
            area.verticalScrollBar().setValue(int(centre.y() - area.viewport().height() / 2))

    def _scroll_area(self) -> QAbstractScrollArea | None:
        """The scroll area this map is inside, where there is one."""

        parent = self.parentWidget()
        area = parent.parentWidget() if parent is not None else None
        return area if isinstance(area, QAbstractScrollArea) else None

    def _available_width(self) -> int:
        area = self._scroll_area()
        if area is not None:
            return max(1, area.viewport().width())
        return max(1, self.width())

    def _available_height(self) -> int:
        area = self._scroll_area()
        if area is not None:
            return max(1, area.viewport().height())
        return max(1, self.height())

    def _zoom_about(self, zoom: float, point: QPointF) -> None:
        """Zoom with the point under the cursor kept where it is.

        Enlarging a map about its middle loses whatever the reader was looking
        at. Keeping the point under the cursor still is what every map does.
        """

        wanted = max(MIN_ZOOM, min(float(zoom), MAX_ZOOM))
        if abs(wanted - self._zoom) < 1e-6:
            return
        old_width, old_height = max(1, self.width()), max(1, self.height())
        fraction_x = point.x() / old_width
        fraction_y = point.y() / old_height
        area = self._scroll_area()
        offsets = None
        if area is not None:
            offsets = (
                point.x() - area.horizontalScrollBar().value(),
                point.y() - area.verticalScrollBar().value(),
            )
        self._zoom = wanted
        self._update_geometry()
        self.update()
        if area is not None and offsets is not None:
            width, height = max(1, self.required_width()), max(1, self.required_height())
            area.horizontalScrollBar().setValue(int(fraction_x * width - offsets[0]))
            area.verticalScrollBar().setValue(int(fraction_y * height - offsets[1]))

    def required_width(self) -> int:
        return int(self._available_width() * self._zoom)

    def _linear_lane_top(self) -> float:
        """Where the first annotation lane starts, below the site names."""

        return 52.0 + (SITE_LANE if self._sites else 0.0)

    def required_height(self) -> int:
        """Linear maps grow one 40 px lane at a time; the viewer scrolls them."""
        if self.mode != "linear" or self._document is None:
            return max(240, int(self._available_height() * self._zoom))
        usable = max(1.0, self.width() - 48)
        layout = linear_layout(self._spans, len(self._document.sequence), width_px=usable)
        lanes = 1 + max((feature.lane for feature in layout), default=-1)
        return max(240, int(20 + self._linear_lane_top() + lanes * 40))

    def _update_geometry(self) -> None:
        if self._laying_out:
            return
        self._laying_out = True
        try:
            self.setMinimumHeight(self.required_height())
            self.setMinimumWidth(self.required_width() if self._zoom > MIN_ZOOM else 320)
        finally:
            self._laying_out = False

    def resizeEvent(self, event) -> None:  # Qt's own name
        super().resizeEvent(event)
        self._update_geometry()

    # -- what is under the cursor ------------------------------------------

    def _scene(self, point: QPointF) -> QPointF:
        inverted, ok = self._transform.inverted()
        return inverted.map(QPointF(point)) if ok else QPointF(point)

    def base_at(self, point: QPointF) -> int:
        """Which base of the record this point is over, or -1."""

        if self._document is None:
            return -1
        length = len(self._document.sequence)
        if not length:
            return -1
        here = self._scene(point)
        if self.mode == "circular":
            angle = math.atan2(here.x(), -here.y()) % (2 * math.pi)
            return min(length - 1, int(angle / (2 * math.pi) * length))
        margin = 24.0
        usable = max(1.0, self.width() - 2 * margin)
        fraction = (here.x() - margin) / usable
        if not 0.0 <= fraction <= 1.0:
            return -1
        return min(length - 1, int(fraction * length))

    def feature_at(self, point: QPointF) -> int:
        """Which feature's arrow this point is over, or -1; smallest first."""

        if self._document is None or not self._spans:
            return -1
        length = max(1, len(self._document.sequence))
        here = self._scene(point)
        if self.mode == "circular":
            radius = math.hypot(here.x(), here.y())
            if not RING - BAND - GRAB <= radius <= RING + BAND + GRAB:
                return -1
            angle = math.atan2(here.x(), -here.y()) % (2 * math.pi)
            hits = [
                span
                for span in self._spans
                if any(
                    start / length * 2 * math.pi <= angle <= end / length * 2 * math.pi
                    for start, end in span.parts
                )
            ]
        else:
            margin = 24.0
            usable = max(1.0, self.width() - 2 * margin)
            hits = []
            lane_top = self._linear_lane_top()
            for feature in linear_layout(self._spans, length, width_px=usable):
                top = lane_top + feature.lane * 40
                x0 = margin + feature.x0 * usable
                x1 = margin + feature.x1 * usable
                if x0 - GRAB <= here.x() <= x1 + GRAB and top - GRAB <= here.y() <= top + 12 + GRAB:
                    hits.append(feature.span)
        if not hits:
            return -1
        return min(hits, key=lambda span: span.end - span.start).index

    # -- the mouse ---------------------------------------------------------

    def mousePressEvent(self, event) -> None:  # Qt's own name
        if event.button() != Qt.MouseButton.LeftButton:
            super().mousePressEvent(event)
            return
        index = self.feature_at(event.position())
        base = self.base_at(event.position())
        self.set_selected(index)
        self.featureSelected.emit(index)
        if base >= 0:
            self.positionClicked.emit(base)
        area = self._scroll_area()
        if area is not None and self._zoom > MIN_ZOOM:
            self._pan_from = (
                event.position(),
                area.horizontalScrollBar().value(),
                area.verticalScrollBar().value(),
            )

    def mouseMoveEvent(self, event) -> None:  # Qt's own name
        start = self._pan_from
        area = self._scroll_area()
        if start is None or area is None:
            self._describe_under(event.position())
            super().mouseMoveEvent(event)
            return
        moved = event.position() - start[0]
        area.horizontalScrollBar().setValue(int(start[1] - moved.x()))
        area.verticalScrollBar().setValue(int(start[2] - moved.y()))

    def mouseReleaseEvent(self, event) -> None:  # Qt's own name
        self._pan_from = None
        super().mouseReleaseEvent(event)

    def mouseDoubleClickEvent(self, event) -> None:  # Qt's own name
        """Double-click a feature to fill the map with it.

        Reading a 60 bp site on a 5 kb ring means enlarging the map and then
        finding the site again. Asking the map to go there is one movement.
        """

        index = self.feature_at(event.position())
        if index < 0 or self._document is None:
            return
        span = next((item for item in self._spans if item.index == index), None)
        if span is None:
            return
        length = max(1, len(self._document.sequence))
        covered = max(1, sum(end - start for start, end in span.parts))
        # Enough to fill about half the map with the feature, within the
        # zoom the map allows at all.
        wanted = max(2.0, min(MAX_ZOOM, length / (2 * covered)))
        self.set_selected(index)
        self.featureSelected.emit(index)
        self.zoom_to_region(span.start, span.end, zoom=wanted)

    def _describe_under(self, point: QPointF) -> None:
        """Name whatever the cursor is over, whether or not it is written on.

        A crowded map leaves the smallest features unlabelled; pointing at one
        is how its name is read, so the tip carries the record's own name even
        where the drawing had to fall back to a shorter one.
        """

        index = self.feature_at(point)
        span = next((item for item in self._spans if item.index == index), None)
        if span is None:
            self.setToolTip("")
            return
        name = span.full_label or span.label
        strand = {1: "forward", -1: "reverse"}.get(span.strand, "strand not stated")
        covered = sum(max(0, end - start) for start, end in span.parts)
        self.setToolTip(f"{name}\n{span.start + 1:,}\u2013{span.end:,} · {covered:,} bp · {strand}")

    def wheelEvent(self, event) -> None:  # Qt's own name
        """Zoom when asked to; otherwise let the page scroll as it would.

        A map that swallowed the wheel would trap the reader: scrolling past it
        is what the wheel is for until the zoom key is held.
        """

        modifiers = event.modifiers()
        zooming = bool(
            modifiers & Qt.KeyboardModifier.ControlModifier
            or modifiers & Qt.KeyboardModifier.MetaModifier
        )
        if not zooming:
            event.ignore()
            super().wheelEvent(event)
            return
        steps = event.angleDelta().y() / 120 or event.angleDelta().x() / 120
        if steps:
            self._zoom_about(self._zoom * (ZOOM_STEP**steps), event.position())
        event.accept()

    def event(self, event) -> bool:
        """Pinch on a trackpad zooms, which is what the gesture is for here."""

        if event.type() == QEvent.Type.NativeGesture:
            try:
                is_zoom = event.gestureType() == Qt.NativeGestureType.ZoomNativeGesture
            except AttributeError:  # a platform without native gestures
                is_zoom = False
            if is_zoom:
                self._zoom_about(self._zoom * (1.0 + event.value()), event.position())
                return True
        return super().event(event)

    # -- painting ----------------------------------------------------------

    def paintEvent(self, _event) -> None:  # Qt's own name
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), QColor(COLOURS["window"]))
        if self._document is None:
            return
        if self.mode == "circular":
            self._paint_circular(painter)
        else:
            self._paint_linear(painter)
        painter.end()

    def _site_font(self) -> QFont:
        """The enzyme names, grown with the zoom but not as fast as the map.

        Held at one size they look shrunken beside names that scale with the
        drawing; scaled with it they would cover the same slice of the ring
        at every zoom and no more of them would ever fit. Growing as the
        square root splits the difference: the writing follows the map, and
        the arc behind each name still opens up as it is enlarged.
        """

        font = QFont()
        font.setPixelSize(
            max(SITE_NAME_PX, min(round(SITE_NAME_PX * math.sqrt(self._zoom)), SITE_NAME_MAX_PX))
        )
        font.setBold(True)
        return font

    def _paint_site_marks(self, painter: QPainter, length: int) -> None:
        """Tick every site found inside the ring, and name as many as fit.

        The names run round with the ring rather than in towards the middle,
        which is what keeps them clear of the base numbers and leaves the
        centre to the construct. They are drawn in real pixels, not in the
        ring's own units, so they keep their size as the map is scaled: the
        ring grows under a name that does not, the gap between neighbours
        opens, and the names that had to be left out appear. A name is
        dropped only where it would be written over one already there, so
        what is on the map is readable and never a guess.
        """

        self._named_sites = []
        if not self._sites:
            return
        transform = painter.transform()
        wanted: list[tuple[float, float, float, str]] = []
        painter.setPen(QPen(QColor(COLOURS["site"]), 1.2))
        for site in self._sites:
            middle = _site_middle(site, length)
            angle = (middle / max(1, length)) * 2 * math.pi
            # Inside the ring: the annotation bands sit on the ring itself
            # and their names outside it, so a mark drawn out there lands
            # among them.
            painter.drawLine(_point(RING - 1, angle), _point(RING - SITE_TICK, angle))
            if not site["enzyme"]:
                continue
            at = transform.map(_point(RING - SITE_TICK - 5, angle))
            centre = transform.map(QPointF(0, 0))
            radius = math.hypot(at.x() - centre.x(), at.y() - centre.y())
            wanted.append((angle, radius, 0.0, site["enzyme"]))
        if not wanted:
            return
        font = self._site_font()
        metrics = QFontMetricsF(font)
        painter.save()
        painter.setFont(font)
        painter.setPen(QColor(COLOURS["site"]))
        # Crowding on a ring is crowding in angle, and a name of a given
        # width covers less angle the larger the ring is drawn. That one
        # fact is what makes zooming reveal the rest.
        taken: list[tuple[float, float]] = []
        for angle, radius, _unused, text in wanted:
            half = (metrics.horizontalAdvance(text) / 2 + 3) / max(radius, 1.0)
            low, high = angle - half, angle + half
            if any(low < other_high and high > other_low for other_low, other_high in taken):
                continue
            taken.append((low, high))
            self._named_sites.append(text)
            degrees = math.degrees(angle) % 360
            # Below the middle the tangent runs right to left, and a name
            # laid along it would be upside down.
            flipped = 90 < degrees < 270
            painter.resetTransform()
            painter.translate(transform.map(_point(RING - SITE_TICK - 5, angle)))
            painter.rotate(degrees + (180 if flipped else 0))
            height = metrics.height()
            width = metrics.horizontalAdvance(text) + 4
            painter.drawText(
                QRectF(-width / 2, -height if flipped else 0, width, height),
                int(Qt.AlignmentFlag.AlignCenter),
                text,
            )
        painter.restore()

    @staticmethod
    def _circular_extent(features, metrics) -> tuple[float, float, float, float]:
        """The drawing's real bounds, labels and leader lines included.

        The ring is a fixed size, but the labels around it are as wide as the
        feature names, so a map scaled to the ring alone has its labels cut
        off in a narrow pane.
        """

        edge = RING + HEAD + 18
        left, right, top, bottom = -edge, edge, -edge, edge
        for feature in features:
            if not feature.labelled:
                continue
            width = metrics.horizontalAdvance(feature.span.label)
            start = feature.label_x if feature.anchor == "start" else feature.label_x - width
            left = min(left, start, feature.leader[0], feature.leader[2])
            right = max(right, start + width, feature.leader[0], feature.leader[2])
            top = min(top, feature.label_y - 12, feature.leader[1], feature.leader[3])
            bottom = max(bottom, feature.label_y + 4, feature.leader[1], feature.leader[3])
        return right - left, bottom - top, (left + right) / 2, (top + bottom) / 2

    def label_limit(self) -> int:
        """How many feature names the ring has room for at this zoom."""

        return max(4, int(2 * LABELS_PER_SIDE * self._zoom))

    def unlabelled_count(self) -> int:
        """How many features are on the map without their names written."""

        return max(0, len(self._spans) - self.label_limit())

    def _paint_coordinates(self, painter: QPainter, length: int, *, inset: float = 0.0) -> None:
        """Base numbers round the inside of the ring, at a round interval."""

        step = _tick_step(length)
        font = QFont()
        font.setPixelSize(9)
        painter.setFont(font)
        metrics = QFontMetricsF(font)
        for base in range(step, length, step):
            angle = base / length * 2 * math.pi
            painter.setPen(QPen(QColor(COLOURS["ring"]), 1))
            painter.drawLine(
                _point(RING - BAND - 1 - inset, angle), _point(RING - BAND - 6 - inset, angle)
            )
            text = f"{base:,}"
            at = _point(RING - BAND - 10 - inset, angle)
            width = metrics.horizontalAdvance(text)
            painter.setPen(QColor(COLOURS["muted"]))
            painter.drawText(
                QRectF(at.x() - width / 2, at.y() - 6, width, 12),
                int(Qt.AlignmentFlag.AlignCenter),
                text,
            )

    def _paint_circular(self, painter: QPainter) -> None:
        document = self._document
        length = max(1, len(document.sequence))
        label_font = QFont()
        label_font.setPixelSize(12)
        features = circular_layout(self._spans, length, label_limit=self.label_limit())
        content_w, content_h, centre_x, centre_y = self._circular_extent(
            features, QFontMetricsF(label_font)
        )
        scale = min(self.width() / content_w, self.height() / content_h)
        painter.translate(self.width() / 2, self.height() / 2)
        painter.scale(scale, scale)
        painter.translate(-centre_x, -centre_y)
        self._transform = painter.transform()
        if self._selection is not None:
            start, end = self._selection
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(COLOURS["selection_soft"]))
            painter.drawPolygon(
                _band(
                    start / length * 2 * math.pi,
                    max(end, start + 1) / length * 2 * math.pi,
                    0,
                    False,
                )
            )
        painter.setPen(QPen(QColor(COLOURS["ring"]), 2))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawEllipse(QPointF(0, 0), RING, RING)
        # The base numbers move in when the sites are marked, which is the
        # band just inside the ring they would otherwise share.
        self._paint_coordinates(painter, length, inset=COORDINATE_INSET if self._sites else 0.0)
        painter.setPen(QPen(QColor(COLOURS["muted"]), 1.5))
        painter.drawLine(QPointF(0, -RING - 16), QPointF(0, -RING - 8))
        small = QFont()
        small.setPixelSize(10)
        painter.setFont(small)
        painter.drawText(QPointF(5, -RING - 18), "1")
        painter.setPen(QPen(QColor(COLOURS["leader"]), 1))
        for feature in features:
            if feature.labelled:
                painter.drawLine(QPointF(*feature.leader[:2]), QPointF(*feature.leader[2:]))
        for feature in features:
            chosen = feature.span.index == self._selected
            painter.setPen(QPen(QColor(COLOURS["ink"]), 1.6) if chosen else Qt.PenStyle.NoPen)
            painter.setBrush(_feature_colour(feature.span.colour_key, chosen=chosen))
            segments = feature.segments
            for index, (a0, a1) in enumerate(segments):
                head_here = (feature.span.strand > 0 and index == len(segments) - 1) or (
                    feature.span.strand < 0 and index == 0
                )
                painter.drawPolygon(_band(a0, a1, feature.span.strand, head_here))
        self._paint_site_marks(painter, length)
        for feature in features:
            if not feature.labelled:
                continue
            chosen = feature.span.index == self._selected
            font = QFont(label_font)
            font.setBold(chosen)
            painter.setFont(font)
            painter.setPen(QColor(COLOURS["selection"] if chosen else COLOURS["ink"]))
            width = QFontMetricsF(font).horizontalAdvance(feature.span.label)
            x = feature.label_x if feature.anchor == "start" else feature.label_x - width
            painter.drawText(QPointF(x, feature.label_y), feature.span.label)
        title = QFont()
        title.setPixelSize(16)
        title.setBold(True)
        painter.setFont(title)
        name = QFontMetricsF(title).elidedText(self.title(), Qt.TextElideMode.ElideRight, 180)
        painter.setPen(QColor(COLOURS["ink"]))
        painter.drawText(QRectF(-100, -22, 200, 22), Qt.AlignmentFlag.AlignCenter, name)
        sub = QFont()
        sub.setPixelSize(13)
        painter.setFont(sub)
        painter.setPen(QColor(COLOURS["ink2"]))
        painter.drawText(
            QRectF(-100, 2, 200, 20), Qt.AlignmentFlag.AlignCenter, f"{length:,} bp · circular"
        )

    def _paint_linear(self, painter: QPainter) -> None:
        document = self._document
        length = max(1, len(document.sequence))
        margin = 24.0
        usable = max(1.0, self.width() - 2 * margin)
        self._transform = painter.transform()
        if self._selection is not None:
            start, end = self._selection
            left = margin + start / length * usable
            right = margin + max(end, start + 1) / length * usable
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(COLOURS["selection_soft"]))
            painter.drawRect(QRectF(left, 22, max(2.0, right - left), self.height() - 22))
        small = QFont()
        small.setPixelSize(11)
        painter.setFont(small)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QColor(COLOURS["ring"]))
        painter.drawRoundedRect(QRectF(margin, 28, usable, 4), 2, 2)
        painter.setPen(QColor(COLOURS["muted"]))
        metrics = QFontMetricsF(small)
        step = _tick_step(length)
        marks = sorted({1, *range(step, length, step), length})
        for mark in marks:
            fraction = (mark - 1) / max(1, length - 1)
            x = margin + fraction * usable
            text = f"{mark:,}"
            width = metrics.horizontalAdvance(text)
            text_x = min(max(margin, x - width / 2), margin + usable - width)
            painter.drawText(QPointF(text_x, 16), text)
            painter.drawLine(QPointF(x, 22), QPointF(x, 38))
        self._named_sites = []
        if self._sites:
            site_font = self._site_font()
            painter.setFont(site_font)
            site_metrics = QFontMetricsF(site_font)
            written_to = -1.0
            for site in self._sites:
                middle = _site_middle(site, length)
                x = margin + middle / length * usable
                painter.setPen(QPen(QColor(COLOURS["site"]), 1.4))
                painter.drawLine(QPointF(x, 24), QPointF(x, 44))
                if not site["enzyme"]:
                    continue
                text = site["enzyme"]
                width = site_metrics.horizontalAdvance(text)
                # Names are written left to right and one is skipped rather
                # than printed over its neighbour. The line stretches as the
                # map is zoomed while the names do not, so the ones left out
                # here appear as soon as there is room for them.
                if x < written_to:
                    continue
                painter.drawText(QPointF(x + 2, 56), text)
                self._named_sites.append(text)
                written_to = x + 2 + width + 4
        label_font = QFont()
        label_font.setPixelSize(12)
        label_metrics = QFontMetricsF(label_font)
        lane_top = self._linear_lane_top()
        for feature in linear_layout(self._spans, length, width_px=usable):
            chosen = feature.span.index == self._selected
            y = lane_top + feature.lane * 40
            x0 = margin + feature.x0 * usable
            x1 = margin + feature.x1 * usable
            painter.setPen(QPen(QColor(COLOURS["ink"]), 1.4) if chosen else Qt.PenStyle.NoPen)
            painter.setBrush(_feature_colour(feature.span.colour_key, chosen=chosen))
            painter.drawPolygon(_bar(x0, x1, y, 12.0, feature.span.strand))
            if not feature.labelled:
                continue
            label = feature.span.label
            font = QFont(label_font)
            font.setBold(chosen)
            painter.setFont(font)
            painter.setPen(QColor(COLOURS["selection"] if chosen else COLOURS["ink"]))
            width = (
                QFontMetricsF(font).horizontalAdvance(label)
                if chosen
                else label_metrics.horizontalAdvance(label)
            )
            x = x1 - width if feature.label_right_aligned else x0
            painter.drawText(QPointF(x, y + 28), label)
