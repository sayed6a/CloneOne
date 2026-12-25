"""Sanger chromatogram: the four channels with their base calls."""

from __future__ import annotations

from PySide6.QtCore import QPointF
from PySide6.QtGui import QColor, QFont, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import QWidget

from cloneone.desktop import host
from cloneone.desktop.theme import COLOURS
from cloneone.legacy.ab1_tools import AB1Record

CHANNEL_COLOURS = {"A": "#1B7A34", "C": "#1F5FBF", "G": "#1D1D1F", "T": "#C62828"}
HEIGHT = 230


class TraceView(QWidget):
    """One pixel per trace sample; the viewer puts it in a horizontal scroll area."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._record: AB1Record | None = None
        self.setMinimumSize(400, HEIGHT)

    def set_trace(self, record: AB1Record) -> None:
        self._record = record
        samples = max((len(record.traces.get(base) or []) for base in "ACGT"), default=0)
        self.setFixedSize(max(400, samples + 24), HEIGHT)
        self.update()

    def paintEvent(self, _event) -> None:  # noqa: N802
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), QColor(COLOURS["window"]))
        record = self._record
        if record is None:
            return
        peak = max((max(record.traces.get(base) or [0]) for base in "ACGT"), default=0) or 1
        base_line = self.height() - 12
        scale = (self.height() - 56) / peak
        for base in "ACGT":
            values = record.traces.get(base) or []
            if not values:
                continue
            painter.setPen(QPen(QColor(CHANNEL_COLOURS[base]), 1.3))
            painter.drawPolyline(
                QPolygonF([QPointF(12 + x, base_line - v * scale) for x, v in enumerate(values)])
            )
        font = QFont(host.MONOSPACE_FONT)
        font.setPixelSize(12)
        font.setBold(True)
        painter.setFont(font)
        for base, x in zip(record.sequence, record.peak_locations, strict=False):
            painter.setPen(QColor(CHANNEL_COLOURS.get(base, COLOURS["muted"])))
            painter.drawText(QPointF(12 + x - 4, 20), base)
        painter.end()
