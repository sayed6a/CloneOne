"""The Sequence tab: numbered lines of 60 in blocks of 10, painted only where visible."""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainter
from PySide6.QtWidgets import QAbstractScrollArea, QWidget

from cloneone.desktop import host
from cloneone.desktop.sequence_format import format_sequence_lines, line_count
from cloneone.desktop.theme import COLOURS

POSITION_WIDTH = 9


class SequenceView(QAbstractScrollArea):
    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._sequence = ""
        font = QFont(host.MONOSPACE_FONT)
        font.setStyleHint(QFont.StyleHint.Monospace)
        font.setFixedPitch(True)
        font.setPixelSize(13)
        self.viewport().setFont(font)
        self._metrics = QFontMetricsF(font)
        self._line_height = self._metrics.height() + 6

    def set_sequence(self, sequence: str) -> None:
        self._sequence = sequence or ""
        self.verticalScrollBar().setValue(0)
        self._update_range()
        self.viewport().update()

    def _visible_count(self) -> int:
        return max(1, int(self.viewport().height() // self._line_height) + 1)

    def _update_range(self) -> None:
        total = line_count(len(self._sequence))
        bar = self.verticalScrollBar()
        bar.setRange(0, max(0, total - self._visible_count() + 1))
        bar.setPageStep(self._visible_count())

    def visible_lines(self) -> list[str]:
        first = self.verticalScrollBar().value()
        return format_sequence_lines(self._sequence, first, self._visible_count())

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._update_range()

    def paintEvent(self, _event) -> None:  # noqa: N802
        painter = QPainter(self.viewport())
        painter.fillRect(self.viewport().rect(), QColor(COLOURS["window"]))
        # Positions are right-aligned in their own column, so they line up whatever
        # font the Mac supplies.
        number_width = self._metrics.horizontalAdvance("9" * POSITION_WIDTH)
        top = 12.0
        for line in self.visible_lines():
            painter.setPen(QColor(COLOURS["muted"]))
            painter.drawText(
                QRectF(12, top, number_width, self._line_height),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                line[:POSITION_WIDTH].strip(),
            )
            painter.setPen(QColor(COLOURS["ink"]))
            painter.drawText(
                QRectF(12 + number_width + 14, top, 10_000, self._line_height),
                Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                line[POSITION_WIDTH + 2 :],
            )
            top += self._line_height
        painter.end()
