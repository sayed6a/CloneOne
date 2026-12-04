"""Circular and linear maps painted from CloneOne's feature coordinates."""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import QSizePolicy, QWidget

from cloneone.core.contracts import SequenceDocument
from cloneone.desktop.map_layout import (
    TYPE_COLOURS,
    FeatureSpan,
    circular_layout,
    feature_spans,
    linear_layout,
)
from cloneone.desktop.theme import COLOURS

MAX_MAPPED_FEATURES = 60
RING = 110.0
BAND = 7.0
HEAD = 9.0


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


class MapView(QWidget):
    """A feature map drawn as a ring or as a line.

    ``set_document`` starts from the record's own topology, which is the
    honest default. It is not the only useful drawing, though: a region of a
    plasmid reads better as a line, and a linear construct meant for
    circularisation reads better as a ring, so ``set_mode`` lets the reader
    choose. The shape drawn is a way of looking, not a claim about the
    molecule; the topology in the record never changes here.
    """

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.mode = "empty"
        self._chosen = ""
        self._document: SequenceDocument | None = None
        self._spans: list[FeatureSpan] = []
        self.setMinimumSize(320, 240)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)

    def set_document(self, document: SequenceDocument) -> None:
        self._document = document
        spans = sorted(feature_spans(document), key=lambda s: s.end - s.start, reverse=True)
        self._spans = spans[:MAX_MAPPED_FEATURES]
        self.mode = self._chosen or self.topology_mode(document)
        self._update_height()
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
        self._update_height()
        self.update()

    def required_height(self) -> int:
        """Linear maps grow one 40 px lane at a time; the viewer scrolls them."""
        if self.mode != "linear" or self._document is None:
            return 240
        usable = max(1.0, self.width() - 48)
        layout = linear_layout(self._spans, len(self._document.sequence), width_px=usable)
        lanes = 1 + max((feature.lane for feature in layout), default=-1)
        return max(240, 72 + lanes * 40)

    def _update_height(self) -> None:
        self.setMinimumHeight(self.required_height())

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._update_height()

    def paintEvent(self, _event) -> None:  # noqa: N802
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
            width = metrics.horizontalAdvance(feature.span.label)
            start = feature.label_x if feature.anchor == "start" else feature.label_x - width
            left = min(left, start, feature.leader[0], feature.leader[2])
            right = max(right, start + width, feature.leader[0], feature.leader[2])
            top = min(top, feature.label_y - 12, feature.leader[1], feature.leader[3])
            bottom = max(bottom, feature.label_y + 4, feature.leader[1], feature.leader[3])
        return right - left, bottom - top, (left + right) / 2, (top + bottom) / 2

    def _paint_circular(self, painter: QPainter) -> None:
        document = self._document
        length = len(document.sequence)
        label_font = QFont()
        label_font.setPixelSize(12)
        features = circular_layout(self._spans, length)
        content_w, content_h, centre_x, centre_y = self._circular_extent(
            features, QFontMetricsF(label_font)
        )
        scale = min(self.width() / content_w, self.height() / content_h)
        painter.translate(self.width() / 2, self.height() / 2)
        painter.scale(scale, scale)
        painter.translate(-centre_x, -centre_y)
        painter.setPen(QPen(QColor(COLOURS["ring"]), 2))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawEllipse(QPointF(0, 0), RING, RING)
        painter.setPen(QPen(QColor(COLOURS["muted"]), 1.5))
        painter.drawLine(QPointF(0, -RING - 16), QPointF(0, -RING - 8))
        small = QFont()
        small.setPixelSize(10)
        painter.setFont(small)
        painter.drawText(QPointF(5, -RING - 18), "1")
        painter.setPen(QPen(QColor(COLOURS["leader"]), 1))
        for feature in features:
            painter.drawLine(QPointF(*feature.leader[:2]), QPointF(*feature.leader[2:]))
        painter.setPen(Qt.PenStyle.NoPen)
        for feature in features:
            painter.setBrush(QColor(TYPE_COLOURS[feature.span.colour_key]))
            segments = feature.segments
            for index, (a0, a1) in enumerate(segments):
                head_here = (feature.span.strand > 0 and index == len(segments) - 1) or (
                    feature.span.strand < 0 and index == 0
                )
                painter.drawPolygon(_band(a0, a1, feature.span.strand, head_here))
        painter.setFont(label_font)
        metrics = QFontMetricsF(label_font)
        painter.setPen(QColor(COLOURS["ink"]))
        for feature in features:
            width = metrics.horizontalAdvance(feature.span.label)
            x = feature.label_x if feature.anchor == "start" else feature.label_x - width
            painter.drawText(QPointF(x, feature.label_y), feature.span.label)
        title = QFont()
        title.setPixelSize(16)
        title.setBold(True)
        painter.setFont(title)
        name = QFontMetricsF(title).elidedText(document.name, Qt.TextElideMode.ElideRight, 180)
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
        length = len(document.sequence)
        margin = 24.0
        usable = max(1.0, self.width() - 2 * margin)
        small = QFont()
        small.setPixelSize(11)
        painter.setFont(small)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QColor(COLOURS["ring"]))
        painter.drawRoundedRect(QRectF(margin, 28, usable, 4), 2, 2)
        painter.setPen(QColor(COLOURS["muted"]))
        metrics = QFontMetricsF(small)
        marks = sorted({1, round(length / 4), round(length / 2), round(3 * length / 4), length})
        for mark in marks:
            fraction = (mark - 1) / max(1, length - 1)
            x = margin + fraction * usable
            text = f"{mark:,}"
            width = metrics.horizontalAdvance(text)
            text_x = min(max(margin, x - width / 2), margin + usable - width)
            painter.drawText(QPointF(text_x, 16), text)
            painter.drawLine(QPointF(x, 22), QPointF(x, 38))
        label_font = QFont()
        label_font.setPixelSize(12)
        label_metrics = QFontMetricsF(label_font)
        for feature in linear_layout(self._spans, length, width_px=usable):
            y = 52 + feature.lane * 40
            x0 = margin + feature.x0 * usable
            x1 = margin + feature.x1 * usable
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(TYPE_COLOURS[feature.span.colour_key]))
            painter.drawRoundedRect(QRectF(x0, y, max(2.0, x1 - x0), 12), 3, 3)
            arrow = {1: " →", -1: " ←"}.get(feature.span.strand, "")
            label = feature.span.label + arrow
            painter.setFont(label_font)
            painter.setPen(QColor(COLOURS["ink"]))
            width = label_metrics.horizontalAdvance(label)
            x = x1 - width if feature.label_right_aligned else x0
            painter.drawText(QPointF(x, y + 28), label)
