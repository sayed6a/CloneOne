"""The parts every native tool screen is built from.

None of these knows anything about a particular tool: they take rows, text,
labels and metrics, so the tool screens stay about the science.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from html import escape

from PySide6.QtCore import (
    QAbstractTableModel,
    QEvent,
    QModelIndex,
    QPoint,
    QRect,
    QSize,
    Qt,
    Signal,
)
from PySide6.QtGui import QStandardItem, QStandardItemModel, QTextOption
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QComboBox,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLayout,
    QLineEdit,
    QProgressBar,
    QPushButton,
    QSizePolicy,
    QStackedWidget,
    QTableView,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop import host
from cloneone.desktop.theme import COLOURS

SORT_ROLE = Qt.ItemDataRole.UserRole + 11
# Every heading inside a tool is set in this: the group titles, the result
# sections, the things that can be ticked open. One size, one weight.
SECTION_HEADING_STYLE = "font-size: 13px; font-weight: 700; border: 0;"
# A figure takes at most this much of a tool page, and at least this much of
# it, whatever the figure's own proportions are. Neither is a size the layout
# can be forced past: a drawing that wanted its own height used to push the
# panes apart and squeeze everything else.
# A map or an illustration is the thing being looked at, so it is given the
# room to be looked at: enlarged, a figure that fits in 620 px shows a
# quarter of itself at a time and the rest has to be scrolled to.
MAX_FIGURE_HEIGHT = 1000
FIGURE_MIN_HEIGHT = 300
ZOOM_STEP = 25  # percentage points per press of + or −
# Every box a DNA, RNA or protein sequence is typed or pasted into is this
# tall, in every tool, and stays this tall when the window is made wider.
SEQUENCE_INPUT_HEIGHT = 64
_NOTICE_COLOURS = {
    "info": ("#EAF1F9", "#0E4A85"),
    "warning": (COLOURS["banner"], COLOURS["banner_ink"]),
    "error": ("#FDECEA", "#B3261E"),
}


class _RowsModel(QAbstractTableModel):
    """A table of ``{column: value}`` rows, in the order the columns arrive."""

    def __init__(self) -> None:
        super().__init__()
        self._rows: list[dict] = []
        self._columns: list[str] = []

    def set_rows(self, rows: Sequence[dict]) -> None:
        self.beginResetModel()
        self._rows = [dict(row) for row in rows]
        self._columns = list(self._rows[0]) if self._rows else []
        self.endResetModel()

    def rows(self) -> list[dict]:
        return list(self._rows)

    def columns(self) -> list[str]:
        return list(self._columns)

    def row_at(self, row: int) -> dict:
        return dict(self._rows[row])

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._rows)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._columns)

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self._columns[section]
        return None

    def data(self, index: QModelIndex, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid():
            return None
        value = self._rows[index.row()].get(self._columns[index.column()])
        if role == Qt.ItemDataRole.DisplayRole:
            return "" if value is None else str(value)
        if role == SORT_ROLE:
            # Numbers sort as numbers, everything else as text.
            return value if isinstance(value, (int, float)) else str(value or "").casefold()
        if role == Qt.ItemDataRole.TextAlignmentRole and isinstance(value, (int, float)):
            return int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        return None


class ResultTable(QWidget):
    """A sortable table of result rows, with the columns in the order given."""

    rowSelected = Signal(object)

    def __init__(self, empty_text: str = "No results yet.", parent: QWidget | None = None):
        super().__init__(parent)
        self.model = _RowsModel()
        from PySide6.QtCore import QSortFilterProxyModel

        self.proxy = QSortFilterProxyModel(self)
        self.proxy.setSourceModel(self.model)
        self.proxy.setSortRole(SORT_ROLE)
        self.table = QTableView()
        self.table.setModel(self.proxy)
        self.table.setSortingEnabled(True)
        # Until a column heading is clicked the rows stay in the order the tool
        # produced them, which is the order the web table shows (rank first).
        self._user_sorted = False
        self.table.horizontalHeader().sectionClicked.connect(self._on_header_clicked)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        # Ruled, not bare: without lines between the columns a value in a wide
        # cell reads as if it belonged to the column beside it.
        self.table.setShowGrid(True)
        self.table.setGridStyle(Qt.PenStyle.SolidLine)
        self.table.setWordWrap(False)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(26)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.selectionModel().selectionChanged.connect(self._on_selection)
        # As tall as the rows it holds, up to this many. A table that keeps
        # Qt's default height ends in a field of empty ruled space under two
        # rows of findings; a tool that wants a different cap says so with
        # fit_to_rows.
        self._fit_rows = 12
        self.empty_label = QLabel(empty_text)
        self.empty_label.setObjectName("muted")
        self.empty_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.empty_label.setWordWrap(True)
        self.stack = QStackedWidget()
        self.stack.addWidget(self.empty_label)
        self.stack.addWidget(self.table)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.stack)

    def show_rows(self, rows: Sequence[dict]) -> None:
        self.model.set_rows(rows)
        if not self._user_sorted:
            self.proxy.sort(-1)
            self.table.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        self.stack.setCurrentWidget(self.table if rows else self.empty_label)
        self._apply_fit()

    def fit_to_rows(self, maximum: int = 8) -> None:
        """Be only as tall as the rows held, up to this many.

        A table inside a settings panel otherwise keeps Qt's default height
        and leaves a field of empty rows under two lines of findings.
        """

        self._fit_rows = int(maximum)
        self._apply_fit()

    def _fitted_height(self) -> int:
        rows = min(self.proxy.rowCount(), self._fit_rows)
        return (
            self.table.horizontalHeader().sizeHint().height()
            + rows * self.table.verticalHeader().defaultSectionSize()
            + 2 * self.table.frameWidth()
            + self.table.horizontalScrollBar().sizeHint().height()
        )

    def _apply_fit(self) -> None:
        if self._fit_rows <= 0:
            return
        # A size policy and a size hint, not a maximum height: a maximum makes
        # the panel above it unable to grow to the height its own text needs.
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        if not self.empty_label.text().strip():
            # Nothing to draw and nothing to say: take up no room at all.
            self.setVisible(self.proxy.rowCount() > 0)
        self.updateGeometry()

    def sizeHint(self) -> QSize:
        hint = super().sizeHint()
        if self._fit_rows > 0:
            hint.setHeight(self._fitted_height())
        return hint

    def minimumSizeHint(self) -> QSize:
        hint = super().minimumSizeHint()
        if self._fit_rows > 0:
            hint.setHeight(min(self._fitted_height(), hint.height()))
        return hint

    def column_names(self) -> list[str]:
        return self.model.columns()

    def row_count(self) -> int:
        return self.proxy.rowCount()

    def row_at(self, row: int) -> dict:
        return self.model.row_at(self.proxy.mapToSource(self.proxy.index(row, 0)).row())

    def cell_text(self, row: int, column: int) -> str:
        return str(self.proxy.data(self.proxy.index(row, column)) or "")

    def sort_by(self, column_name: str, order: Qt.SortOrder) -> None:
        self._user_sorted = True
        self.proxy.sort(self.model.columns().index(column_name), order)

    def _on_header_clicked(self, _section: int) -> None:
        self._user_sorted = True

    def select_row(self, row: int) -> None:
        self.table.selectRow(row)

    def selected_row(self) -> dict | None:
        rows = self.table.selectionModel().selectedRows()
        return self.row_at(rows[0].row()) if rows else None

    def _on_selection(self, *_args) -> None:
        row = self.selected_row()
        if row is not None:
            self.rowSelected.emit(row)


class SequenceBox(QWidget):
    """A sequence across the full width of the box, selectable and copyable.

    The bases run unbroken: no position numbers down the left, no spaces
    every ten, and the line wraps at the edge of the box rather than at a
    fixed sixty. A wide window then holds the sequence in a few long lines
    instead of a narrow column with the page empty beside it, and what is
    selected and copied is the sequence itself.

    ``block`` and ``per_line`` are accepted so the tools that pass them keep
    working; they no longer change what is drawn.
    """

    MAX_LINES = 14

    def __init__(self, block: int = 10, per_line: int = 60, parent: QWidget | None = None):
        super().__init__(parent)
        self._block = block
        self._per_line = per_line
        self._sequence = ""
        self.view = QTextEdit()
        self.view.setReadOnly(True)
        self.view.setLineWrapMode(QTextEdit.LineWrapMode.WidgetWidth)
        # A sequence is one long word: it has to break wherever the edge is.
        self.view.setWordWrapMode(QTextOption.WrapMode.WrapAnywhere)
        self.view.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.view.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
            | Qt.TextInteractionFlag.TextSelectableByKeyboard
        )
        self.view.setStyleSheet(
            f"QTextEdit {{ font-family: {host.MONOSPACE_FONT}; font-size: 11px; color: {COLOURS['ink']};"
            f" background: {COLOURS['toolbar']}; border: 1px solid {COLOURS['line_soft']};"
            " border-radius: 6px; }"
        )
        # The sequence keeps the height its own length asks for, however wide
        # the window is made: a sequence box never stretches.
        self.view.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self._set_view_height(1)
        self.copy_button = QPushButton("Copy")
        self.copy_button.clicked.connect(self.copy_to_clipboard)
        buttons = QHBoxLayout()
        buttons.addStretch(1)
        buttons.addWidget(self.copy_button)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        layout.addWidget(self.view)
        layout.addLayout(buttons)

    def set_sequence(self, sequence: str) -> None:
        self._sequence = str(sequence or "")
        self.view.setPlainText(self.display_text())
        self._fit_height()

    def resizeEvent(self, event) -> None:
        """Widened, the sequence needs fewer lines; narrowed, more."""

        super().resizeEvent(event)
        self._fit_height()

    def showEvent(self, event) -> None:
        """A box filled while its pane was hidden is measured when it appears."""

        super().showEvent(event)
        self._fit_height()

    def _fit_height(self) -> None:
        self._set_view_height(self._wrapped_lines())

    def _wrapped_lines(self) -> int:
        """How many lines the sequence takes at the width the box has now."""

        text = self.display_text()
        if not text:
            return 1
        metrics = self.view.fontMetrics()
        # The font is monospaced, so one character's width measures them all.
        character = max(1, metrics.horizontalAdvance("A"))
        per_line = max(1, self._available_width() // character)
        return max(1, -(-len(text) // per_line))

    def _available_width(self) -> int:
        """The width the bases have across the box.

        The box's own width, not the text area's: a resize reaches the box
        before its layout has given the new width to the view inside it, and
        asking the view then would measure the width it is about to lose.
        Room is left for the frame and for the scroll bar a long sequence
        brings with it; one line too many is better than a line cut off.
        """

        chrome = 2 * self.view.frameWidth() + 24
        return max(1, self.width() - chrome)

    def _set_view_height(self, lines: int) -> None:
        """As tall as the sequence needs, up to MAX_LINES, and no taller."""

        line_height = self.view.fontMetrics().lineSpacing()
        self.view.setFixedHeight(min(self.MAX_LINES, max(1, lines)) * line_height + 14)

    def text(self) -> str:
        return self._sequence

    def display_text(self) -> str:
        """The bases as they are: no numbering, no gaps, nothing inserted."""

        return self._sequence

    def copy_to_clipboard(self) -> None:
        QApplication.clipboard().setText(self._sequence)


class MetricRow(QWidget):
    """A row of label-and-value pairs, as the web pages show counts and lengths."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._pairs: list[tuple[str, str]] = []
        self._layout = QHBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(24)

    def show_metrics(self, pairs: Sequence[tuple[str, str]]) -> None:
        while self._layout.count():
            item = self._layout.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()
        self._pairs = [(str(label), str(value)) for label, value in pairs]
        for label, value in self._pairs:
            cell = QWidget()
            column = QVBoxLayout(cell)
            column.setContentsMargins(0, 0, 0, 0)
            column.setSpacing(1)
            caption = QLabel(label)
            caption.setObjectName("muted")
            number = QLabel(value)
            number.setStyleSheet("font-size: 17px; font-weight: 700;")
            column.addWidget(caption)
            column.addWidget(number)
            self._layout.addWidget(cell)
        self._layout.addStretch(1)

    def pairs(self) -> list[tuple[str, str]]:
        return list(self._pairs)


class NoticeBar(QLabel):
    """The scientific info, warning and error messages, in CloneOne's colours."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__("", parent)
        self.setWordWrap(True)
        self._level = ""
        self.clear()

    def level(self) -> str:
        return self._level

    def inform(self, text: str) -> None:
        self._show("info", text)

    def warn(self, text: str) -> None:
        self._show("warning", text)

    def fail(self, text: str) -> None:
        self._show("error", text)

    def clear(self) -> None:
        self._level = ""
        self.setText("")
        self.setVisible(False)

    def _show(self, level: str, text: str) -> None:
        background, ink = _NOTICE_COLOURS[level]
        self._level = level
        self.setText(str(text))
        self.setStyleSheet(
            f"QLabel {{ background: {background}; color: {ink}; padding: 7px 10px;"
            " border-radius: 6px; font-size: 12px; }"
        )
        self.setVisible(True)


class FormGroup(QFrame):
    """A titled, bordered group of labelled controls, like the web page's sections."""

    def __init__(self, title: str, parent: QWidget | None = None):
        super().__init__(parent)
        self.setObjectName("toolFormGroup")
        self.setStyleSheet(
            f"QFrame#toolFormGroup {{ border: 1px solid {COLOURS['line']}; border-radius: 8px;"
            f" background: {COLOURS['window']}; }}"
        )
        self.title_label = QLabel(title)
        self.title_label.setStyleSheet(SECTION_HEADING_STYLE)
        # A group can be folded away once the step it holds is behind the
        # person: the title stays, the controls go.
        self.fold_button = QPushButton("Hide")
        self.fold_button.setFlat(True)
        self.fold_button.setStyleSheet("border: 0; font-size: 12px;")
        self.fold_button.clicked.connect(lambda: self.set_folded(not self.is_folded()))
        self.fold_button.hide()
        self._folded = False
        self.body = QWidget()
        self.form = QFormLayout(self.body)
        self.form.setContentsMargins(0, 0, 0, 0)
        self.form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft)
        self.form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.ExpandingFieldsGrow)
        self.form.setHorizontalSpacing(16)
        self.form.setVerticalSpacing(8)
        # What the step is about waits behind a "?" beside its heading,
        # rather than standing as a paragraph under the controls.
        self.help_note = HelpNote("", title=title)
        header = QHBoxLayout()
        header.setContentsMargins(0, 0, 0, 0)
        header.addWidget(self.title_label)
        header.addWidget(self.help_note)
        header.addStretch(1)
        header.addWidget(self.fold_button)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 12, 14, 12)
        layout.setSpacing(10)
        layout.addLayout(header)
        layout.addWidget(self.body)
        self._labels: dict[int, QLabel] = {}

    # A control that holds a short, chosen value is as wide as it needs to
    # be. Stretching a drop-down or a number across the page left a long
    # empty run beside every one of them.
    COMPACT_WIDTH = 260
    CHOICE_WIDTH = 420

    def set_help(self, text: str) -> None:
        """What this group is about, behind the "?" beside its heading."""

        self.help_note.setText(text)

    def add_row(self, label: str, field: QWidget) -> QWidget:
        caption = QLabel(label)
        caption.setStyleSheet("border: 0; font-size: 12px;")
        self._keep_compact(field)
        self.form.addRow(caption, field)
        self._labels[id(field)] = caption
        return field

    @classmethod
    def _keep_compact(cls, field: QWidget) -> None:
        from PySide6.QtWidgets import QAbstractSpinBox, QComboBox

        if isinstance(field, (QComboBox, QAbstractSpinBox)) and field.maximumWidth() > 10_000:
            # A drop-down may hold a sentence, and a cut-off choice cannot be
            # read at all; it still only takes the width its own items need.
            field.setMaximumWidth(
                cls.CHOICE_WIDTH if isinstance(field, QComboBox) else cls.COMPACT_WIDTH
            )
        if isinstance(field, QComboBox):
            # A combo filled after the screen is built kept the width it had
            # when it was empty, which showed "Whole r" for "Whole record".
            field.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)

    def add_stacked(self, label: str, *fields: QWidget, gap: str = "") -> QWidget:
        """The label on its own line, the control beneath it at the left.

        A control that would otherwise be pushed across the page by a long
        label beside it, or indented past the rows above, reads better under
        its own name at the left margin.
        """

        caption = QLabel(label)
        caption.setStyleSheet("border: 0; font-size: 12px;")
        holder = QWidget()
        column = QVBoxLayout(holder)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(3)
        column.addWidget(caption)
        line = QHBoxLayout()
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(8)
        for index, field in enumerate(fields):
            if index and gap:
                line.addWidget(QLabel(gap))
            self._keep_compact(field)
            line.addWidget(field)
            self._labels[id(field)] = caption
        line.addStretch(1)
        column.addLayout(line)
        self.form.addRow(holder)
        return holder

    def add_pair(self, first: tuple[str, QWidget], second: tuple[str, QWidget]) -> QWidget:
        """Two short controls on one line, instead of two lines with gaps."""

        row = QWidget()
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(16)
        for text, field in (first, second):
            caption = QLabel(text)
            caption.setStyleSheet("border: 0; font-size: 12px;")
            self._keep_compact(field)
            line.addWidget(caption)
            line.addWidget(field)
            self._labels[id(field)] = caption
        line.addStretch(1)
        self.form.addRow(row)
        return row

    def add_widget(self, widget: QWidget) -> QWidget:
        self.form.addRow(widget)
        return widget

    def label_for(self, field: QWidget) -> QLabel:
        return self._labels[id(field)]

    def set_row_visible(self, field: QWidget, shown: bool) -> None:
        """Show or hide a whole row: the control, its label and its spacing.

        Hiding the control alone left its label standing over nothing, and a
        row hidden widget by widget still kept the gap between rows.
        """

        shown = bool(shown)
        self.form.setRowVisible(field, shown)
        field.setVisible(shown)
        caption = self._labels.get(id(field))
        if caption is not None:
            caption.setVisible(shown)

    def set_folded(self, folded: bool) -> None:
        """Fold the group's controls away, leaving its title to open again."""

        self._folded = bool(folded)
        self.body.setVisible(not self._folded)
        self.fold_button.show()
        self.fold_button.setText("Show" if self._folded else "Hide")

    def is_folded(self) -> bool:
        return self._folded


class RunBar(QWidget):
    """The primary Run button, which becomes Cancel while the calculation works."""

    runRequested = Signal()
    cancelRequested = Signal()

    def __init__(self, run_text: str, parent: QWidget | None = None):
        super().__init__(parent)
        self._run_text = run_text
        self._running = False
        self.button = QPushButton(run_text)
        self.button.setObjectName("primary")
        self.button.setMinimumHeight(34)
        self.button.clicked.connect(self._on_click)
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)  # the work has no measurable steps
        self.progress.setTextVisible(False)
        self.progress.setFixedHeight(10)
        self.progress.setVisible(False)
        self.progress.setStyleSheet(
            f"QProgressBar {{ background: {COLOURS['line_soft']}; border: 0; border-radius: 5px; }}"
            f"QProgressBar::chunk {{ background: {COLOURS['selection']}; border-radius: 5px; }}"
        )
        self.status_label = QLabel("")
        self.status_label.setObjectName("muted")
        self.status_label.setWordWrap(True)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(12)
        row.addWidget(self.button)
        row.addWidget(self.status_label, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        layout.addLayout(row)
        layout.addWidget(self.progress)
        self._style_status(False)

    def set_running(self, running: bool, status: str = "") -> None:
        self._running = running
        self.button.setText("Cancel" if running else self._run_text)
        self.button.setEnabled(True)
        self.progress.setVisible(running)
        self.status_label.setText(status)
        self._style_status(running)

    def set_ready(self, ready: bool, reason: str = "") -> None:
        self.button.setEnabled(ready)
        self.status_label.setText(reason)
        self._style_status(self._running)

    def _style_status(self, running: bool) -> None:
        """While a tool works, its message must stand out from the bar, not fade into it."""
        if running:
            self.status_label.setStyleSheet(
                f"QLabel {{ color: {COLOURS['navy']}; font-size: 12px; font-weight: 700; }}"
            )
        else:
            self.status_label.setStyleSheet(
                f"QLabel {{ color: {COLOURS['muted']}; font-size: 12px; font-weight: 400; }}"
            )

    def status_colour(self) -> str:
        """The colour the message is drawn in now, for tests and for contrast checks."""
        from PySide6.QtGui import QColor

        for part in self.status_label.styleSheet().split(";"):
            if "color:" in part and "background" not in part:
                return QColor(part.split("color:")[1].strip()).name()
        return QColor(self.status_label.palette().windowText().color()).name()

    def _on_click(self) -> None:
        if self._running:
            self.cancelRequested.emit()
        else:
            self.runRequested.emit()


class LineChart(QWidget):
    """A small painted line chart, for profiles such as hydropathy along a sequence."""

    def __init__(self, *, height: int = 150, parent: QWidget | None = None):
        super().__init__(parent)
        self._points: list[tuple[float, float]] = []
        self._x_label = ""
        self._y_label = ""
        self.setMinimumHeight(height)

    def show_series(self, points: Sequence[tuple[float, float]], *, x_label="", y_label="") -> None:
        self._points = [(float(x), float(y)) for x, y in points]
        self._x_label = x_label
        self._y_label = y_label
        self.update()

    def points(self) -> list[tuple[float, float]]:
        return list(self._points)

    def paintEvent(self, _event) -> None:
        from PySide6.QtGui import QColor, QPainter, QPen

        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), QColor(COLOURS["window"]))
        if len(self._points) < 2:
            return
        left, right, top, bottom = 46, 10, 12, 24
        width = max(1, self.width() - left - right)
        height = max(1, self.height() - top - bottom)
        xs = [point[0] for point in self._points]
        ys = [point[1] for point in self._points]
        x_min, x_max = min(xs), max(xs)
        y_min, y_max = min(ys), max(ys)
        x_span = (x_max - x_min) or 1.0
        y_span = (y_max - y_min) or 1.0

        painter.setPen(QPen(QColor(COLOURS["line"]), 1))
        painter.drawLine(left, top, left, top + height)
        painter.drawLine(left, top + height, left + width, top + height)
        if y_min < 0 < y_max:  # the zero line matters for hydropathy
            zero = top + height - int((0 - y_min) / y_span * height)
            painter.setPen(QPen(QColor(COLOURS["line_soft"]), 1))
            painter.drawLine(left, zero, left + width, zero)

        painter.setPen(QPen(QColor(COLOURS["selection"]), 1.6))
        previous = None
        for x_value, y_value in self._points:
            x = left + int((x_value - x_min) / x_span * width)
            y = top + height - int((y_value - y_min) / y_span * height)
            if previous is not None:
                painter.drawLine(previous[0], previous[1], x, y)
            previous = (x, y)

        painter.setPen(QPen(QColor(COLOURS["muted"]), 1))
        font = painter.font()
        font.setPointSizeF(9.0)
        painter.setFont(font)
        painter.drawText(left, top + height + 16, f"{x_min:g}")
        painter.drawText(left + width - 30, top + height + 16, f"{x_max:g}")
        painter.drawText(2, top + 10, f"{y_max:.2f}")
        painter.drawText(2, top + height, f"{y_min:.2f}")
        if self._y_label:
            painter.drawText(left + 4, top + 10, self._y_label)
        if self._x_label:
            painter.drawText(left + width // 2 - 20, top + height + 16, self._x_label)


class _Figure(QWidget):
    """What every figure in CloneOne has: a viewport, a fit, and a zoom.

    A drawing is shown whole at the size its pane allows, and the pane is
    never made to grow for it. A circular plasmid map is as tall as it is
    wide, and a figure that insisted on its own height forced the window's
    layout open: the panes were pushed apart, labels were squeezed and the
    drawing was still cut in half. The figure now fits inside the room it is
    given and the slider enlarges it, with the scrollbars that follow.
    """

    saveRequested = Signal()  # Qt's own naming for a signal

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        from PySide6.QtWidgets import QScrollArea, QSlider

        self._zoom = 1.0
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(False)
        self.scroll.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.scroll.setMinimumHeight(FIGURE_MIN_HEIGHT)
        self.scroll.setMaximumHeight(MAX_FIGURE_HEIGHT)
        self.scroll.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.zoom_slider = QSlider(Qt.Orientation.Horizontal)
        self.zoom_slider.setRange(25, 400)  # per cent of the fitted size
        self.zoom_slider.setValue(100)
        self.zoom_slider.setToolTip("Enlarge the figure; the view scrolls when it is larger")
        self.zoom_slider.valueChanged.connect(self._on_zoom)
        self.zoom_label = QLabel("Fit")
        self.zoom_label.setObjectName("muted")
        self.fit_button = QPushButton("Fit")
        self.fit_button.setToolTip("Show the whole figure in the space available")
        self.fit_button.clicked.connect(lambda: self.zoom_slider.setValue(100))
        self.zoom_out = QPushButton("−")
        self.zoom_out.setToolTip(f"Smaller by {ZOOM_STEP}%")
        self.zoom_in = QPushButton("+")
        self.zoom_in.setToolTip(f"Larger by {ZOOM_STEP}%")
        for button, step in ((self.zoom_out, -ZOOM_STEP), (self.zoom_in, ZOOM_STEP)):
            button.setFixedWidth(34)
            button.setAutoRepeat(True)
            button.clicked.connect(lambda _checked=False, step=step: self.step_zoom(step))
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        row.addWidget(self.zoom_label)
        row.addWidget(self.zoom_out)
        row.addWidget(self.zoom_slider, 1)
        row.addWidget(self.zoom_in)
        row.addWidget(self.fit_button)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        layout.addWidget(self.scroll, 1)
        layout.addLayout(row)
        self.scroll.viewport().installEventFilter(self)

    # -- what the subclass provides ----------------------------------------

    def natural_size(self) -> QSize:
        """The figure's own size, from which the fit is worked out."""

        raise NotImplementedError

    def draw_at(self, size: QSize) -> None:
        """Draw the figure at this size."""

        raise NotImplementedError

    # -- fitting -----------------------------------------------------------

    def zoom(self) -> float:
        return self._zoom

    def fitted_size(self) -> QSize:
        """The size that shows the whole figure in the viewport, times the zoom."""

        natural = self.natural_size()
        if natural.width() <= 0 or natural.height() <= 0:
            return QSize(0, 0)
        room = self.scroll.viewport().size()
        width = max(120, room.width() - 4)
        height = max(120, room.height() - 4)
        scale = min(width / natural.width(), height / natural.height())
        return QSize(
            max(60, round(natural.width() * scale * self._zoom)),
            max(60, round(natural.height() * scale * self._zoom)),
        )

    def refit(self) -> None:
        size = self.fitted_size()
        if size.width() > 0:
            self.draw_at(size)

    def step_zoom(self, step: int) -> None:
        """One press of + or −, stopping at the ends of the slider's range."""

        value = self.zoom_slider.value() + int(step)
        self.zoom_slider.setValue(
            max(self.zoom_slider.minimum(), min(self.zoom_slider.maximum(), value))
        )

    def eventFilter(self, watched, event) -> bool:  # Qt's own name
        """A double-click on the figure asks for it to be saved.

        The button that saves it stays where it is; this is the shortcut for
        someone who has just zoomed into the part they wanted.
        """

        if watched is self.scroll.viewport() and event.type() == QEvent.Type.MouseButtonDblClick:
            self.saveRequested.emit()
            return True
        return super().eventFilter(watched, event)

    def _on_zoom(self, value: int) -> None:
        self._zoom = value / 100
        self.zoom_label.setText("Fit" if value == 100 else f"{value}%")
        self.refit()

    def resizeEvent(self, event) -> None:  # Qt's own name
        super().resizeEvent(event)
        self.refit()


class ImageView(_Figure):
    """A picture a tool produced (PNG bytes), fitted to its pane, with zoom."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._data = b""
        self._pixmap = None
        self.label = QLabel("")
        self.label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.scroll.setWidget(self.label)

    def show_png(self, data: bytes) -> None:
        from PySide6.QtGui import QPixmap

        self._data = bytes(data or b"")
        pixmap = QPixmap()
        if self._data:
            pixmap.loadFromData(self._data)
        if pixmap.isNull():
            self._pixmap = None
            self.label.setText("This picture could not be read." if self._data else "")
            self.label.adjustSize()
            return
        self._pixmap = pixmap
        self.refit()

    def data(self) -> bytes:
        return self._data

    def natural_size(self) -> QSize:
        return self._pixmap.size() if self._pixmap is not None else QSize(0, 0)

    def draw_at(self, size: QSize) -> None:
        if self._pixmap is None:
            return
        self.label.setPixmap(
            self._pixmap.scaled(
                size,
                Qt.AspectRatioMode.KeepAspectRatio,
                Qt.TransformationMode.SmoothTransformation,
            )
        )
        self.label.resize(size)


class SvgFigure(_Figure):
    """A figure a tool produced as SVG text, fitted to its pane, with zoom.

    Some figures arrive wrapped in the HTML a web page embeds them with. The
    drawing is taken out of the wrapper; a wrapper that carries only a message
    is shown as that message, not as an empty frame.
    """

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        from PySide6.QtSvgWidgets import QSvgWidget
        from PySide6.QtWidgets import QStackedWidget

        self._svg = ""
        self.view = QSvgWidget()
        self.message = QLabel("")
        self.message.setObjectName("muted")
        self.message.setWordWrap(True)
        self.stack = QStackedWidget()
        self.stack.addWidget(self.view)
        self.stack.addWidget(self.message)
        self.scroll.setWidget(self.stack)

    @staticmethod
    def drawing(markup: str) -> str:
        """The <svg> element inside this markup, or "" when there is none."""

        text = str(markup or "")
        start = text.find("<svg")
        end = text.rfind("</svg>")
        if start < 0 or end < 0:
            return ""
        return text[start : end + len("</svg>")]

    def show_svg(self, svg: str) -> None:
        self._svg = str(svg or "")
        drawing = self.drawing(self._svg)
        if drawing:
            self.view.load(drawing.encode("utf-8"))
            self.stack.setCurrentWidget(self.view)
            self.refit()
            return
        import re

        self.message.setText(re.sub(r"<[^>]+>", " ", self._svg).strip())
        self.stack.setCurrentWidget(self.message)
        self.stack.resize(max(200, self.scroll.viewport().width() - 4), 80)

    def natural_size(self) -> QSize:
        if self.stack.currentWidget() is not self.view:
            return QSize(0, 0)
        return self.view.renderer().defaultSize()

    def draw_at(self, size: QSize) -> None:
        self.view.setFixedSize(size)
        self.stack.resize(size)

    def svg(self) -> str:
        return self._svg


class EditableTable(QWidget):
    """A table of rows the person may change, with choices where the tool has them."""

    def __init__(
        self,
        *,
        editable: Sequence[str] = (),
        choices: dict[str, Sequence] | None = None,
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        from PySide6.QtWidgets import QTableWidget

        self._editable = set(editable)
        self._choices = {name: list(values) for name, values in (choices or {}).items()}
        self._columns: list[str] = []
        self._originals: list[dict] = []
        self.table = QTableWidget()
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setMinimumHeight(180)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.table)

    def show_rows(self, rows: Sequence[dict]) -> None:
        from PySide6.QtWidgets import QComboBox, QTableWidgetItem

        rows = [dict(row) for row in rows]
        # An empty grid held 180 px of nothing while the tool waited for files.
        self.table.setVisible(bool(rows))
        self._columns = list(rows[0]) if rows else []
        self._originals = rows
        self.table.clear()
        self.table.setRowCount(len(rows))
        self.table.setColumnCount(len(self._columns))
        self.table.setHorizontalHeaderLabels(self._columns)
        for row_index, row in enumerate(rows):
            for column_index, name in enumerate(self._columns):
                value = row[name]
                if name in self._choices:
                    box = QComboBox()
                    for choice in self._choices[name]:
                        box.addItem(str(choice), choice)
                    index = box.findData(value)
                    if index < 0:
                        box.addItem(str(value), value)
                        index = box.count() - 1
                    box.setCurrentIndex(index)
                    self.table.setCellWidget(row_index, column_index, box)
                    continue
                item = QTableWidgetItem("" if value is None else str(value))
                if name not in self._editable:
                    item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(row_index, column_index, item)
        self.table.resizeColumnsToContents()

    def rows(self) -> list[dict]:
        """The rows as they stand now, with the person's changes in them."""
        from PySide6.QtWidgets import QComboBox

        rows = []
        for row_index in range(self.table.rowCount()):
            row = {}
            for column_index, name in enumerate(self._columns):
                widget = self.table.cellWidget(row_index, column_index)
                if isinstance(widget, QComboBox):
                    row[name] = widget.currentData()
                    continue
                item = self.table.item(row_index, column_index)
                text = item.text() if item is not None else ""
                row[name] = self._restore_type(row_index, name, text)
            rows.append(row)
        return rows

    def _restore_type(self, row: int, name: str, text: str):
        """Give a cell back the kind of value the tool put in it."""
        if row >= len(self._originals):
            return text
        original = self._originals[row].get(name)
        if isinstance(original, bool):
            return text.strip().casefold() in {"true", "yes", "1"}
        for kind in (int, float):
            if isinstance(original, kind):
                try:
                    return kind(text)
                except ValueError:
                    return original
        return text

    def row_count(self) -> int:
        return self.table.rowCount()

    def set_cell(self, row: int, column_name: str, value) -> None:
        """Change one cell, as typing in it would."""
        from PySide6.QtWidgets import QComboBox, QTableWidgetItem

        column = self._columns.index(column_name)
        widget = self.table.cellWidget(row, column)
        if isinstance(widget, QComboBox):
            index = widget.findData(value)
            widget.setCurrentIndex(index if index >= 0 else widget.currentIndex())
            return
        self.table.setItem(row, column, QTableWidgetItem(str(value)))


class FlowLayout(QLayout):
    """A left-to-right layout that wraps onto the next line when it runs out of width.

    Qt has no such layout of its own. The "Also show" bar needs one: a tool
    with seven sections would otherwise push the whole page sideways.
    """

    def __init__(self, parent: QWidget | None = None, spacing: int = 14):
        super().__init__(parent)
        self._items: list = []
        self._spacing = spacing
        self.setContentsMargins(0, 0, 0, 0)

    def addItem(self, item) -> None:  # Qt's own name
        self._items.append(item)
        # Qt's own layouts show a widget added to a parent that is already on
        # screen; a custom layout has to do it itself, or only the first tick
        # of a finished run would appear.
        widget = item.widget()
        parent = self.parentWidget()
        if widget is not None and parent is not None and parent.isVisible():
            widget.show()
        self.invalidate()

    def count(self) -> int:
        return len(self._items)

    def itemAt(self, index: int):  # Qt's own name
        return self._items[index] if 0 <= index < len(self._items) else None

    def takeAt(self, index: int):  # Qt's own name
        if 0 <= index < len(self._items):
            return self._items.pop(index)
        return None

    def expandingDirections(self):  # Qt's own name
        return Qt.Orientation(0)

    def hasHeightForWidth(self) -> bool:  # Qt's own name
        return True

    def heightForWidth(self, width: int) -> int:  # Qt's own name
        return self._lay_out(QRect(0, 0, width, 0), apply=False)

    def setGeometry(self, rect: QRect) -> None:  # Qt's own name
        super().setGeometry(rect)
        self._lay_out(rect, apply=True)

    def sizeHint(self) -> QSize:  # Qt's own name
        return self.minimumSize()

    def minimumSize(self) -> QSize:  # Qt's own name
        size = QSize(0, 0)
        for item in self._items:
            size = size.expandedTo(item.minimumSize())
        return size

    def _lay_out(self, rect: QRect, *, apply: bool) -> int:
        x, y, line_height = rect.x(), rect.y(), 0
        for item in self._items:
            hint = item.sizeHint()
            next_x = x + hint.width() + self._spacing
            if next_x - self._spacing > rect.right() and line_height > 0:
                x = rect.x()
                y = y + line_height + self._spacing // 2
                next_x = x + hint.width() + self._spacing
                line_height = 0
            if apply:
                item.setGeometry(QRect(QPoint(x, y), hint))
            x = next_x
            line_height = max(line_height, hint.height())
        return y + line_height - rect.y()


class BulletList(QLabel):
    """A bulleted list, as the guide pages write ``- value`` in markdown.

    Qt's rich text gives each bullet a hanging indent, so a long line wraps
    under its own text instead of under the bullet.
    """

    def __init__(self, parent: QWidget | None = None):
        super().__init__("", parent)
        self._items: list[str] = []
        self.setWordWrap(True)
        self.setTextFormat(Qt.TextFormat.RichText)
        self.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        self.setOpenExternalLinks(True)

    def show_items(self, values: Sequence[str]) -> None:
        self._items = [str(value) for value in values]
        points = "".join(f"<li>{escape(value)}</li>" for value in self._items)
        self.setText(f"<ul style='margin: 0 0 0 14px; -qt-list-indent: 1;'>{points}</ul>")

    def items(self) -> list[str]:
        return list(self._items)


class ReadingBlock(QLabel):
    """A paragraph of a reading screen: plain text, or a line of simple rich text."""

    def __init__(
        self,
        text: str = "",
        *,
        rich: bool = False,
        muted: bool = False,
        weight: int = 400,
        size: int = 12,
        parent: QWidget | None = None,
    ):
        super().__init__(text, parent)
        self.setWordWrap(True)
        if muted:
            self.setObjectName("muted")
        self.setTextFormat(Qt.TextFormat.RichText if rich else Qt.TextFormat.PlainText)
        if rich:
            self.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
            self.setOpenExternalLinks(True)
        if not muted:
            self.setStyleSheet(f"font-size: {int(size)}px; font-weight: {int(weight)};")


class Disclosure(QWidget):
    """A section that opens when its box is ticked.

    It is ticked rather than twirled open: the same control the "Also show"
    bar uses, so one gesture opens everything that can be opened, and its
    title is set in the same type as every other heading on the page.
    """

    def __init__(self, title: str, *, parent: QWidget | None = None):
        super().__init__(parent)
        from PySide6.QtWidgets import QCheckBox

        self.button = QCheckBox(title)
        self.button.setChecked(False)
        self.button.setStyleSheet(SECTION_HEADING_STYLE)
        self.button.toggled.connect(self._on_toggled)

        self.body = QWidget()
        self._body_layout = QVBoxLayout(self.body)
        self._body_layout.setContentsMargins(14, 2, 0, 2)
        self._body_layout.setSpacing(6)
        self.body.hide()

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        layout.addWidget(self.button)
        layout.addWidget(self.body)

    def add_widget(self, widget: QWidget) -> QWidget:
        self._body_layout.addWidget(widget)
        return widget

    def is_open(self) -> bool:
        return self.button.isChecked()

    def set_open(self, opened: bool) -> None:
        self.button.setChecked(bool(opened))

    def _on_toggled(self, opened: bool) -> None:
        self.body.setVisible(opened)


class CheckCombo(QComboBox):
    """Several choices from one drop-down, the way one choice is made.

    A tool that offers a list of things to pick — restriction sites to avoid,
    the tags on each end of a fusion — offers them here in the same drop-down
    a single choice is made in, with a tick beside each one taken. The line
    says what has been taken, so nothing has to be scrolled to be seen.
    """

    selectionChanged = Signal()

    def __init__(self, placeholder: str = "None", parent: QWidget | None = None):
        super().__init__(parent)
        self._placeholder = placeholder
        self._model = QStandardItemModel(self)
        self.setModel(self._model)
        self.setEditable(True)
        self.lineEdit().setReadOnly(True)
        self.lineEdit().setPlaceholderText(placeholder)
        # A click inside the list ticks what it lands on and goes no further,
        # so the list stays open for the next tick. Everything else about the
        # drop-down is Qt's: it closes on Escape, or on a click outside it.
        self.view().viewport().installEventFilter(self)
        self._model.dataChanged.connect(lambda *_a: self._describe())

    def add_choices(self, labels: Sequence[str], chosen: Sequence[str] = ()) -> None:
        taken = set(chosen)
        for label in labels:
            item = QStandardItem(str(label))
            item.setFlags(Qt.ItemFlag.ItemIsUserCheckable | Qt.ItemFlag.ItemIsEnabled)
            state = Qt.CheckState.Checked if label in taken else Qt.CheckState.Unchecked
            item.setData(state, Qt.ItemDataRole.CheckStateRole)
            self._model.appendRow(item)
        self._describe()

    def choices(self) -> list[str]:
        return [item.text() for item in self._items()]

    def selected(self) -> list[str]:
        return [
            item.text()
            for item in self._items()
            if item.data(Qt.ItemDataRole.CheckStateRole) == Qt.CheckState.Checked
        ]

    def set_selected(self, labels: Sequence[str]) -> None:
        wanted = set(labels)
        for item in self._items():
            item.setData(
                Qt.CheckState.Checked if item.text() in wanted else Qt.CheckState.Unchecked,
                Qt.ItemDataRole.CheckStateRole,
            )
        self._describe()

    def _items(self) -> list[QStandardItem]:
        return [self._model.item(row) for row in range(self._model.rowCount())]

    def eventFilter(self, watched, event) -> bool:  # Qt's own name
        if watched is self.view().viewport() and event.type() in (
            QEvent.Type.MouseButtonRelease,
            QEvent.Type.MouseButtonDblClick,
        ):
            index = self.view().indexAt(event.position().toPoint())
            if index.isValid():
                self._toggle(index)
                return True
        return super().eventFilter(watched, event)

    def set_filter(self, text: str) -> None:
        """Show only the choices whose name contains this text."""

        wanted = str(text or "").strip().casefold()
        for row in range(self._model.rowCount()):
            item = self._model.item(row)
            hidden = bool(wanted) and wanted not in item.text().casefold()
            self.view().setRowHidden(row, hidden)

    def _toggle(self, index) -> None:
        item = self._model.itemFromIndex(index)
        if item is None:
            return
        checked = item.data(Qt.ItemDataRole.CheckStateRole) == Qt.CheckState.Checked
        item.setData(
            Qt.CheckState.Unchecked if checked else Qt.CheckState.Checked,
            Qt.ItemDataRole.CheckStateRole,
        )
        self._describe()
        self.selectionChanged.emit()

    def _describe(self) -> None:
        taken = self.selected()
        self.lineEdit().setText(", ".join(taken) if taken else self._placeholder)
        # Setting text leaves the cursor at the end, which scrolls a long list
        # so that it reads ", origin, marker" — the tail of it, beginning with
        # a comma. What is wanted is the beginning.
        self.lineEdit().setCursorPosition(0)
        self.setToolTip("\n".join(taken))


class CheckList(QWidget):
    """A long list of choices: a find field above the ticked drop-down.

    Hundreds of enzymes cannot be scrolled through sensibly, so the field
    narrows the list to what is typed and the drop-down keeps the ticks.
    """

    selectionChanged = Signal()

    def __init__(
        self,
        placeholder: str = "None",
        find_text: str = "Find…",
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        self.find = QLineEdit()
        self.find.setPlaceholderText(find_text)
        self.find.setClearButtonEnabled(True)
        self.combo = CheckCombo(placeholder)
        self.find.textChanged.connect(self.combo.set_filter)
        self.combo.selectionChanged.connect(self.selectionChanged)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addWidget(self.find)
        layout.addWidget(self.combo)

    def add_choices(self, labels: Sequence[str], chosen: Sequence[str] = ()) -> None:
        self.combo.add_choices(labels, chosen)

    def choices(self) -> list[str]:
        return self.combo.choices()

    def selected(self) -> list[str]:
        return self.combo.selected()

    def set_selected(self, labels: Sequence[str]) -> None:
        self.combo.set_selected(labels)

    def text(self) -> str:
        return self.combo.lineEdit().text()

    def clear(self) -> None:
        self.find.clear()
        self.combo.clear()


class MissingExtra(QWidget):
    """Software CloneOne uses but does not carry: what, why, and how to add it.

    The command is there to be copied rather than typed, and it names the
    folder CloneOne looks in and the Python it is built for, so the install
    lands where the app will find it.
    """

    def __init__(self, explanation: str, command: str, parent: QWidget | None = None):
        super().__init__(parent)
        self.notice = NoticeBar()
        self.notice.warn(explanation)
        self.command = QLineEdit(command)
        self.command.setReadOnly(True)
        self.command.setCursorPosition(0)  # show the line from its start
        self.command.setStyleSheet(
            f"font-family: {host.MONOSPACE_FONT}; font-size: 11px; background: {COLOURS['toolbar']};"
            f" border: 1px solid {COLOURS['line']}; border-radius: 6px; padding: 5px 8px;"
        )
        self.copy_button = QPushButton("Copy")
        self.copy_button.clicked.connect(self._copy)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        row.addWidget(self.command, 1)
        row.addWidget(self.copy_button)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        layout.addWidget(self.notice)
        layout.addLayout(row)

    def _copy(self) -> None:
        QApplication.clipboard().setText(self.command.text())
        self.copy_button.setText("Copied")


class ModeStack(QStackedWidget):
    """Pages of settings, one per mode, as tall as the page on show.

    A plain stack reserves the height of its tallest page, so a mode with
    three settings left most of its box empty because another mode has
    twelve. This one reports the size of the page in use, so the group is
    as tall as the mode chosen and no taller.
    """

    def addWidget(self, widget: QWidget) -> int:  # Qt's own name
        # A hidden page must not claim room: its own policy is ignored, and
        # the stack speaks for whichever page is on show.
        widget.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Ignored)
        index = super().addWidget(widget)
        if self.count() == 1:
            self.currentChanged.connect(lambda _index: self.updateGeometry())
        return index

    def sizeHint(self) -> QSize:  # Qt's own name
        current = self.currentWidget()
        return current.sizeHint() if current is not None else super().sizeHint()

    def minimumSizeHint(self) -> QSize:  # Qt's own name
        current = self.currentWidget()
        return current.minimumSizeHint() if current is not None else super().minimumSizeHint()


class HelpNote(QWidget):
    """A question mark that holds an explanation until it is asked for.

    Every tool carries sentences about what it does and what it does not
    establish. They belong beside the control they explain, not spread down
    the page, so they sit behind a small round-cornered square marked "?".
    """

    def __init__(self, text: str = "", title: str = "", parent: QWidget | None = None):
        super().__init__(parent)
        self._text = ""
        self._title = title or "About this tool"
        self.button = QPushButton("?")
        self.button.setFixedSize(22, 22)
        self.button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.button.setStyleSheet(
            f"QPushButton {{ border: 1px solid {COLOURS['line']}; border-radius: 6px;"
            f" background: {COLOURS['toolbar']}; color: {COLOURS['muted']};"
            " font-size: 12px; font-weight: 700; padding: 0; }"
            f"QPushButton:hover {{ border-color: {COLOURS['ring']}; color: {COLOURS['ink']}; }}"
        )
        self.button.clicked.connect(self.show_note)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.button)
        self.setText(text)

    def setText(self, text: str) -> None:
        self._text = str(text or "")
        self.button.setToolTip(self._plain()[:600])
        self.setVisible(bool(self._text.strip()))

    def text(self) -> str:
        return self._text

    def _plain(self) -> str:
        import re
        from html import unescape

        return unescape(re.sub(r"<[^>]+>", " ", self._text.replace("<br>", "\n"))).strip()

    def show_note(self) -> None:
        """Open the explanation in a sheet over the window."""

        from PySide6.QtWidgets import QMessageBox

        box = QMessageBox(self)
        box.setWindowTitle(self._title)
        box.setTextFormat(Qt.TextFormat.RichText)
        box.setText(f"<b>{self._title}</b>")
        box.setInformativeText(self._text)
        box.setWindowModality(Qt.WindowModality.WindowModal)
        self._box = box
        box.open()


class NotesSection(Disclosure):
    """A tool's evidence, coordinate and reference notes, closed by default.

    The notes carry their own heading in bold; that heading becomes the
    section's title, so each tool says what its notes are about without
    anything being written twice. The section takes a QLabel's ``setText``
    and ``text`` so a tool can fill it exactly as it filled the label.
    """

    DEFAULT_TITLE = "Evidence, coordinates and references"

    def __init__(self, text: str = "", parent: QWidget | None = None):
        super().__init__(self.DEFAULT_TITLE, parent=parent)
        self.label = QLabel("")
        self.label.setWordWrap(True)
        self.label.setObjectName("muted")
        self.label.setTextFormat(Qt.TextFormat.RichText)
        self.label.setOpenExternalLinks(True)
        self.add_widget(self.label)
        self.setText(text)

    def setText(self, text: str) -> None:
        title, body = self._split(str(text or ""))
        self.button.setText(title)
        self.label.setText(body)
        self.setVisible(bool(body.strip()))

    def text(self) -> str:
        return self.label.text()

    @staticmethod
    def _split(text: str) -> tuple[str, str]:
        """The notes' own heading, and the notes with that heading removed."""

        match = re.match(r"\s*<b>(.*?)</b>\s*(?:<br\s*/?>)?", text, re.IGNORECASE | re.DOTALL)
        if match is None:
            return NotesSection.DEFAULT_TITLE, text
        return match.group(1).strip() or NotesSection.DEFAULT_TITLE, text[match.end() :]


def plain_button(label: str) -> QPushButton:
    """A push button whose text is shown exactly as written.

    Qt reads "&" in a button's text as a keyboard mnemonic, so a tool named
    "Find Restriction Sites & Map" would otherwise lose its ampersand and
    gain an underlined letter.
    """

    return QPushButton(str(label).replace("&", "&&"))
