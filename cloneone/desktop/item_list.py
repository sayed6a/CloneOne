"""The list of items in the selected folder."""

from __future__ import annotations

from collections.abc import Sequence
from datetime import UTC, datetime

from PySide6.QtCore import (
    QAbstractTableModel,
    QMimeData,
    QModelIndex,
    QPoint,
    QSortFilterProxyModel,
    Qt,
    Signal,
)
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMenu,
    QPushButton,
    QStackedWidget,
    QTableView,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.icons import icon
from cloneone.desktop.library_index import ItemRecord
from cloneone.desktop.theme import COLOURS

COLUMNS = ("", "Name", "Type", "Length", "Modified", "Description")
SORT_ROLE = Qt.ItemDataRole.UserRole + 2
ID_ROLE = Qt.ItemDataRole.UserRole + 3
# Items dragged from the list onto a sidebar folder; carries item IDs, never files.
ITEM_MIME = "application/x-cloneone-item-ids"


def item_ids_from_mime(mime: QMimeData) -> list[str]:
    if not mime.hasFormat(ITEM_MIME):
        return []
    return [line for line in bytes(mime.data(ITEM_MIME)).decode().splitlines() if line]


def kind_icon_name(record: ItemRecord) -> str:
    if record.kind == "trace":
        return "trace"
    if record.kind == "attachment":
        return "attachment"
    return {
        "Circular DNA": "circular",
        "Oligo": "oligo",
        "Protein": "protein",
    }.get(record.type_label, "linear")


def length_text(record: ItemRecord) -> str:
    return f"{record.length:,} {record.unit}" if record.length is not None else ""


def day_month_year(moment: datetime, *, with_time: bool = False) -> str:
    """ "7 Dec 2026" (and ", 14:05"): the day without a leading zero, on any system.

    ``%-d`` drops the zero on macOS and Linux but is an invalid format on
    Windows, so the day is written in by hand.
    """
    text = f"{moment.day} {moment.strftime('%b %Y')}"
    return f"{text}, {moment.strftime('%H:%M')}" if with_time else text


def modified_text(record: ItemRecord) -> str:
    if not record.mtime:
        return ""
    # Local time, said explicitly. A file's modification time is shown in
    # the viewer's own zone, as every file browser shows it; the bare
    # fromtimestamp() this replaces did the same thing without saying so.
    return day_month_year(datetime.fromtimestamp(record.mtime, tz=UTC).astimezone())


class ItemTableModel(QAbstractTableModel):
    def __init__(self):
        super().__init__()
        self._records: list[ItemRecord] = []

    def set_records(self, records: Sequence[ItemRecord]) -> None:
        self.beginResetModel()
        self._records = list(records)
        self.endResetModel()

    def record_at(self, row: int) -> ItemRecord:
        return self._records[row]

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._records)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(COLUMNS)

    def flags(self, index: QModelIndex) -> Qt.ItemFlag:
        flags = super().flags(index)
        return flags | Qt.ItemFlag.ItemIsDragEnabled if index.isValid() else flags

    def mimeTypes(self) -> list[str]:
        return [ITEM_MIME]

    def mimeData(self, indexes) -> QMimeData:
        ids = dict.fromkeys(self._records[index.row()].item_id for index in indexes)
        mime = QMimeData()
        mime.setData(ITEM_MIME, "\n".join(ids).encode())
        return mime

    def supportedDragActions(self) -> Qt.DropAction:
        return Qt.DropAction.MoveAction

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return COLUMNS[section]
        return None

    def data(self, index: QModelIndex, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid():
            return None
        record = self._records[index.row()]
        column = index.column()
        if role == ID_ROLE:
            return record.item_id
        if role == Qt.ItemDataRole.DisplayRole:
            return (
                "",
                record.name,
                record.type_label,
                length_text(record),
                modified_text(record),
                record.description if record.status == "ok" else record.error,
            )[column]
        if role == SORT_ROLE:
            return (
                int(record.starred),
                record.name.casefold(),
                record.type_label,
                record.length or 0,
                record.mtime,
                record.description,
            )[column]
        if role == Qt.ItemDataRole.DecorationRole:
            if column == 0 and record.starred:
                return icon("star_filled", "#C98A00", 14)
            if column == 1:
                return icon(kind_icon_name(record), COLOURS["teal"], 16)
        if role == Qt.ItemDataRole.ForegroundRole and record.status != "ok" and column in (1, 5):
            return Qt.GlobalColor.darkRed if column == 5 else None
        if role == Qt.ItemDataRole.TextAlignmentRole and column == 3:
            return int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        if role == Qt.ItemDataRole.ToolTipRole and column == 0:
            return "Unstar" if record.starred else "Star"
        return None


class ItemListView(QWidget):
    itemSelected = Signal(str)
    starToggled = Signal(str, bool)
    renameRequested = Signal(str)
    duplicateRequested = Signal(str)
    trashRequested = Signal(list)
    putBackRequested = Signal(list)
    emptyTrashRequested = Signal()
    filesDropped = Signal(list)

    DROP_TEXT = "Drag GenBank, FASTA, SnapGene (.dna), EMBL or AB1 files here, or choose Import."

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.title_label = QLabel("")
        self.title_label.setObjectName("folderTitle")
        self.path_label = QLabel("")
        self.path_label.setObjectName("folderPath")
        self.put_back_button = QPushButton("Put back")
        self.empty_trash_button = QPushButton("Empty Trash")
        self.put_back_button.clicked.connect(
            lambda: self.putBackRequested.emit(self.selected_ids())
        )
        self.empty_trash_button.clicked.connect(self.emptyTrashRequested.emit)
        header = QWidget()
        header_layout = QHBoxLayout(header)
        header_layout.setContentsMargins(16, 12, 16, 10)
        titles = QVBoxLayout()
        titles.setSpacing(0)
        titles.addWidget(self.title_label)
        titles.addWidget(self.path_label)
        header_layout.addLayout(titles, 1)
        header_layout.addWidget(self.put_back_button)
        header_layout.addWidget(self.empty_trash_button)

        self.model = ItemTableModel()
        self.proxy = QSortFilterProxyModel()
        self.proxy.setSourceModel(self.model)
        self.proxy.setSortRole(SORT_ROLE)
        self.table = QTableView()
        self.table.setModel(self.proxy)
        self.table.setSortingEnabled(True)
        self.table.sortByColumn(1, Qt.SortOrder.AscendingOrder)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        # Items are moved by dragging them onto a folder in the sidebar.
        self.table.setDragDropMode(QAbstractItemView.DragDropMode.DragOnly)
        self.table.setShowGrid(False)
        self.table.setAlternatingRowColors(False)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(30)
        self.table.setStyleSheet(
            f"QTableView {{ selection-background-color: {COLOURS['selection']}; }}"
        )
        header_view = self.table.horizontalHeader()
        header_view.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        header_view.setStretchLastSection(True)
        for column, width in enumerate((28, 220, 110, 96, 104)):
            self.table.setColumnWidth(column, width)
        self.table.clicked.connect(self._on_clicked)
        self.table.selectionModel().selectionChanged.connect(self._on_selection_changed)
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._show_context_menu)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(header)
        self.empty_label = QLabel(self.DROP_TEXT)
        self.empty_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.empty_label.setWordWrap(True)
        self.empty_label.setStyleSheet(
            "QLabel { border: 1.5px dashed #AEB4BD; border-radius: 10px; color: #4A4F57;"
            " margin: 16px; padding: 24px; font-size: 13px; }"
        )
        self.list_stack = QStackedWidget()
        self.list_stack.addWidget(self.table)
        self.list_stack.addWidget(self.empty_label)
        layout.addWidget(self.list_stack, 1)
        self.setAcceptDrops(True)
        self.table.setAcceptDrops(False)
        self.table.viewport().setAcceptDrops(False)
        self._trash_mode = False
        self._read_only = False
        self._restoring_selection = False
        self._actions = self._build_actions()
        self._set_trash_mode(False)

    # -- dropping files from Finder ----------------------------------------

    @staticmethod
    def _local_paths(event) -> list[str]:
        urls = event.mimeData().urls() if event.mimeData().hasUrls() else []
        return [url.toLocalFile() for url in urls if url.isLocalFile()]

    def dragEnterEvent(self, event) -> None:
        if self._local_paths(event) and not self._trash_mode:
            event.acceptProposedAction()

    def dragMoveEvent(self, event) -> None:
        if self._local_paths(event) and not self._trash_mode:
            event.acceptProposedAction()

    def dropEvent(self, event) -> None:
        paths = self._local_paths(event)
        if paths and not self._trash_mode:
            event.acceptProposedAction()
            self.filesDropped.emit(paths)

    def _build_actions(self) -> list[QAction]:
        rename = QAction("Rename…", self)
        rename.triggered.connect(lambda: self._emit_single(self.renameRequested))
        duplicate = QAction("Duplicate", self)
        duplicate.triggered.connect(lambda: self._emit_single(self.duplicateRequested))
        trash = QAction("Move to Trash", self)
        trash.triggered.connect(lambda: self.trashRequested.emit(self.selected_ids()))
        return [rename, duplicate, trash]

    def set_read_only(self, read_only: bool) -> None:
        self._read_only = read_only
        self._set_trash_mode(self._trash_mode)

    def drag_mime(self) -> QMimeData:
        """What dragging the selected items carries (their IDs)."""
        return self.proxy.mimeData(self.table.selectionModel().selectedRows())

    def context_actions(self) -> list[QAction]:
        return [] if self._trash_mode else list(self._actions)

    def _emit_single(self, signal) -> None:
        ids = self.selected_ids()
        if ids:
            signal.emit(ids[0])

    def _set_trash_mode(self, trash_mode: bool) -> None:
        self._trash_mode = trash_mode
        self.table.setDragEnabled(not trash_mode and not self._read_only)
        self.put_back_button.setVisible(trash_mode)
        self.empty_trash_button.setVisible(trash_mode)

    def show_records(
        self,
        records: Sequence[ItemRecord],
        *,
        title: str,
        path: str,
        trash_mode: bool = False,
        empty_text: str | None = None,
    ) -> None:
        kept = set(self.selected_ids())
        self._restoring_selection = True
        try:
            self.model.set_records(records)
            self._select_ids(kept)  # a refresh of the same list keeps what was selected
        finally:
            self._restoring_selection = False
        self.title_label.setText(title)
        self.path_label.setText(path)
        self._set_trash_mode(trash_mode)
        if trash_mode:
            empty_text = "Trash is empty"
        self.empty_label.setText(empty_text or self.DROP_TEXT)
        self.list_stack.setCurrentWidget(self.empty_label if not records else self.table)

    def _select_ids(self, item_ids: set[str]) -> None:
        if not item_ids:
            return
        selection = self.table.selectionModel()
        flags = selection.SelectionFlag.Select | selection.SelectionFlag.Rows
        for row in range(self.proxy.rowCount()):
            index = self.proxy.index(row, 0)
            if self.proxy.data(index, ID_ROLE) in item_ids:
                selection.select(index, flags)

    def selected_ids(self) -> list[str]:
        rows = self.table.selectionModel().selectedRows()
        return [self.proxy.data(row, ID_ROLE) for row in rows]

    def _on_selection_changed(self, *_args) -> None:
        if self._restoring_selection:
            return
        ids = self.selected_ids()
        if len(ids) == 1:
            self.itemSelected.emit(ids[0])

    def _on_clicked(self, index: QModelIndex) -> None:
        if index.column() != 0:
            return
        source = self.proxy.mapToSource(index)
        record = self.model.record_at(source.row())
        self.starToggled.emit(record.item_id, not record.starred)

    def _show_context_menu(self, position: QPoint) -> None:
        actions = self.context_actions()
        if not actions or not self.selected_ids():
            return
        menu = QMenu(self)
        menu.addActions(actions)
        menu.exec(self.table.viewport().mapToGlobal(position))
