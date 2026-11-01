"""The parts every native tool screen is built from.

None of these knows anything about a particular tool: they take rows, text,
labels and metrics, so the tool screens stay about the science.
"""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QProgressBar,
    QPushButton,
    QStackedWidget,
    QTableView,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.theme import COLOURS

SORT_ROLE = Qt.ItemDataRole.UserRole + 11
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

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008, N802
        return 0 if parent.isValid() else len(self._rows)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008, N802
        return 0 if parent.isValid() else len(self._columns)

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):  # noqa: N802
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
        self.table.setShowGrid(False)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(26)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.selectionModel().selectionChanged.connect(self._on_selection)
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
    """A sequence in blocks with positions, which can be selected and copied."""

    def __init__(self, block: int = 10, per_line: int = 60, parent: QWidget | None = None):
        super().__init__(parent)
        self._block = block
        self._per_line = per_line
        self._sequence = ""
        self.view = QTextEdit()
        self.view.setReadOnly(True)
        self.view.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self.view.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
            | Qt.TextInteractionFlag.TextSelectableByKeyboard
        )
        self.view.setStyleSheet(
            f"QTextEdit {{ font-family: Menlo; font-size: 11px; color: {COLOURS['ink']};"
            f" background: {COLOURS['toolbar']}; border: 1px solid {COLOURS['line_soft']};"
            " border-radius: 6px; }"
        )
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

    def text(self) -> str:
        return self._sequence

    def display_text(self) -> str:
        lines = []
        for start in range(0, len(self._sequence), self._per_line):
            chunk = self._sequence[start : start + self._per_line]
            blocks = " ".join(
                chunk[index : index + self._block] for index in range(0, len(chunk), self._block)
            )
            lines.append(f"{start + 1} {blocks}")
        return "\n".join(lines)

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
        self.title_label.setStyleSheet("font-size: 13px; font-weight: 700; border: 0;")
        self.form = QFormLayout()
        self.form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft)
        self.form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.ExpandingFieldsGrow)
        self.form.setHorizontalSpacing(16)
        self.form.setVerticalSpacing(8)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 12, 14, 12)
        layout.setSpacing(10)
        layout.addWidget(self.title_label)
        layout.addLayout(self.form)
        self._labels: dict[int, QLabel] = {}

    def add_row(self, label: str, field: QWidget) -> QWidget:
        caption = QLabel(label)
        caption.setStyleSheet("border: 0; font-size: 12px;")
        self.form.addRow(caption, field)
        self._labels[id(field)] = caption
        return field

    def add_widget(self, widget: QWidget) -> QWidget:
        self.form.addRow(widget)
        return widget

    def label_for(self, field: QWidget) -> QLabel:
        return self._labels[id(field)]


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
        self.progress.setFixedHeight(6)
        self.progress.setVisible(False)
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

    def set_running(self, running: bool, status: str = "") -> None:
        self._running = running
        self.button.setText("Cancel" if running else self._run_text)
        self.button.setEnabled(True)
        self.progress.setVisible(running)
        self.status_label.setText(status)

    def set_ready(self, ready: bool, reason: str = "") -> None:
        self.button.setEnabled(ready)
        self.status_label.setText(reason)

    def _on_click(self) -> None:
        if self._running:
            self.cancelRequested.emit()
        else:
            self.runRequested.emit()
