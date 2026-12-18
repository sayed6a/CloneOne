"""The Sequence tab: numbered lines of 60 in blocks of 10, painted only where visible.

The painted view draws a sequence of any length without building the text for
all of it, which is what makes a chromosome readable here at all. Painted
letters cannot be selected, so the panel around it offers the sequence as text
as well: a key copies the bases to the clipboard, and a second key swaps in a
selectable copy of the same numbered lines for taking a piece out by hand.
"""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QGuiApplication, QPainter
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop import host
from cloneone.desktop.sequence_format import format_sequence_lines, line_count
from cloneone.desktop.theme import COLOURS

POSITION_WIDTH = 9
#: Above this many letters the selectable text is not built: laying out a
#: chromosome as one editable document would stop the window for seconds.
#: The Copy key still copies the whole sequence, however long it is.
MAX_SELECTABLE_BASES = 2_000_000
TOO_LONG_TO_SELECT = (
    "This sequence is too long to lay out as selectable text. Copy sequence still copies all of "
    "it, and the tools read it from the library in full."
)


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


class SequencePanel(QWidget):
    """The painted sequence with the keys that make it copyable.

    Stands in for ``SequenceView`` wherever a tab shows a sequence, and passes
    ``set_sequence`` and ``visible_lines`` through to the view inside it, so
    the drawing is the same drawing.
    """

    def __init__(self, *, unit: str = "bases", parent: QWidget | None = None):
        super().__init__(parent)
        self._sequence = ""
        self._too_long = False
        self._unit = unit
        self.view = SequenceView()
        self.text = QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        font = QFont(host.MONOSPACE_FONT)
        font.setStyleHint(QFont.StyleHint.Monospace)
        font.setFixedPitch(True)
        font.setPixelSize(13)
        self.text.setFont(font)
        self.text.setFrameShape(QPlainTextEdit.Shape.NoFrame)

        self.copy_button = QPushButton("Copy sequence")
        self.copy_button.setToolTip(
            f"Put the {unit} on the clipboard, with nothing else in them"
        )
        self.copy_button.clicked.connect(self.copy_sequence)
        self.select_button = QPushButton("Selectable text")
        self.select_button.setCheckable(True)
        self.select_button.setToolTip(
            "Show the same numbered lines as text, to select a piece of the sequence by hand"
        )
        self.select_button.toggled.connect(self._show_text)
        self.message = QLabel("")
        self.message.setObjectName("muted")
        self.message.setWordWrap(True)

        keys = QWidget()
        row = QHBoxLayout(keys)
        row.setContentsMargins(12, 8, 12, 0)
        row.setSpacing(8)
        row.addWidget(self.copy_button)
        row.addWidget(self.select_button)
        row.addWidget(self.message, 1)

        self.stack = QStackedWidget()
        self.stack.addWidget(self.view)
        self.stack.addWidget(self.text)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(keys)
        layout.addWidget(self.stack, 1)

    # -- the sequence ------------------------------------------------------

    def set_sequence(self, sequence: str) -> None:
        self._sequence = sequence or ""
        self.view.set_sequence(self._sequence)
        # The text is laid out only when it is asked for: a sequence looked at
        # and never selected costs nothing.
        self.text.clear()
        self._too_long = len(self._sequence) > MAX_SELECTABLE_BASES
        self.select_button.setEnabled(not self._too_long and bool(self._sequence))
        self.copy_button.setEnabled(bool(self._sequence))
        self.message.setText(TOO_LONG_TO_SELECT if self._too_long else "")
        if self.select_button.isChecked():
            self.select_button.setChecked(False)

    def sequence(self) -> str:
        return self._sequence

    def visible_lines(self) -> list[str]:
        return self.view.visible_lines()

    # -- the keys ----------------------------------------------------------

    def copy_sequence(self) -> None:
        """The letters alone: no positions, no spaces, nothing to strip out."""

        QGuiApplication.clipboard().setText(self._sequence)
        self.message.setText(
            f"{len(self._sequence):,} {self._unit} copied." if self._sequence else ""
        )

    def _show_text(self, on: bool) -> None:
        if on and not self.text.toPlainText():
            self.text.setPlainText("\n".join(self.numbered_lines()))
        self.stack.setCurrentWidget(self.text if on else self.view)
        self.select_button.setText("Painted view" if on else "Selectable text")

    def numbered_lines(self) -> list[str]:
        """Every line of the sequence, numbered as the painted view numbers it."""

        return format_sequence_lines(self._sequence, 0, line_count(len(self._sequence)))

    def showing_text(self) -> bool:
        return self.stack.currentWidget() is self.text
