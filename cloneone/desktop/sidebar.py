"""The sidebar: the library's projects and folders, smart folders, and unsaved results."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QHBoxLayout,
    QHeaderView,
    QMenu,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.icons import icon
from cloneone.desktop.item_list import item_ids_from_mime
from cloneone.desktop.library_store import FolderNode
from cloneone.desktop.theme import COLOURS

KEY_ROLE = Qt.ItemDataRole.UserRole + 1
ITEM_ICONS = {"sequence": "sequence", "trace": "trace", "attachment": "attachment"}


def _item_icon(record) -> str:
    return ITEM_ICONS.get(str(getattr(record, "kind", "")), "sequence")


SMART_FOLDERS = (
    ("smart:recent", "Recent", "recent"),
    ("smart:starred", "Starred", "star"),
    ("smart:trash", "Trash", "trash"),
)


class _DropTree(QTreeWidget):
    """Accepts files dragged from Finder, and items dragged from the item list,
    onto a project or folder."""

    filesDropped = Signal(list, str)
    itemsDropped = Signal(list, str)

    def __init__(self):
        super().__init__()
        self.setAcceptDrops(True)
        self.setDragDropMode(QTreeWidget.DragDropMode.DropOnly)

    def _folder_key(self, event) -> str | None:
        item = self.itemAt(event.position().toPoint())
        key = item.data(0, KEY_ROLE) if item is not None else None
        return key if key and not key.startswith(("smart:", "pending:")) else None

    @staticmethod
    def _paths(event) -> list[str]:
        urls = event.mimeData().urls() if event.mimeData().hasUrls() else []
        return [url.toLocalFile() for url in urls if url.isLocalFile()]

    def _accept(self, event) -> None:
        if item_ids_from_mime(event.mimeData()):
            event.setDropAction(Qt.DropAction.MoveAction)
            event.accept()
        else:
            event.acceptProposedAction()

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if self._paths(event) or item_ids_from_mime(event.mimeData()):
            self._accept(event)

    def dragMoveEvent(self, event) -> None:  # noqa: N802
        wanted = self._paths(event) or item_ids_from_mime(event.mimeData())
        if wanted and self._folder_key(event):
            self._accept(event)
        else:
            event.ignore()

    def dropEvent(self, event) -> None:  # noqa: N802
        key = self._folder_key(event)
        if not key:
            return
        item_ids = item_ids_from_mime(event.mimeData())
        paths = self._paths(event)
        if item_ids:
            self._accept(event)
            self.itemsDropped.emit(item_ids, key)
        elif paths:
            event.acceptProposedAction()
            self.filesDropped.emit(paths, key)


class SidebarView(QWidget):
    """Emits ``selectionChanged(key)``: a folder's relative path, ``smart:recent``,
    ``smart:starred``, ``smart:trash`` or ``pending:<result id>``."""

    selectionChanged = Signal(str)
    # The repository holds the sequences and files themselves, not only the
    # folders they are in: one is selected here, and opened in its own tab.
    itemSelected = Signal(str)
    itemActivated = Signal(str)
    filesDropped = Signal(list, str)
    itemsDropped = Signal(list, str)

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.setObjectName("sidebarPanel")
        self.tree = _DropTree()
        self.tree.filesDropped.connect(self.filesDropped)
        self.tree.itemsDropped.connect(self.itemsDropped)
        self.tree.setObjectName("sidebarTree")
        self.tree.setHeaderHidden(True)
        self.tree.setColumnCount(2)
        self.tree.setIndentation(14)
        self.tree.header().setStretchLastSection(False)
        self.tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.tree.header().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.tree.currentItemChanged.connect(self._on_current_changed)
        self.tree.itemDoubleClicked.connect(self._on_double_clicked)
        self.tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._on_menu)
        self.new_project_button = QPushButton("New project")
        footer = QWidget()
        footer.setObjectName("sidebarFooter")
        footer_layout = QHBoxLayout(footer)
        footer_layout.setContentsMargins(8, 8, 8, 8)
        footer_layout.addWidget(self.new_project_button)
        footer_layout.addStretch(1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 8, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self.tree, 1)
        layout.addWidget(footer)
        self._items: dict[str, QTreeWidgetItem] = {}

    # -- building ----------------------------------------------------------

    def _heading(self, text: str) -> QTreeWidgetItem:
        item = QTreeWidgetItem([text.upper(), ""])
        item.setFlags(Qt.ItemFlag.ItemIsEnabled)
        font = QFont()
        font.setPointSizeF(10.5)
        font.setBold(True)
        item.setFont(0, font)
        item.setForeground(0, Qt.GlobalColor.darkGray)
        self.tree.addTopLevelItem(item)
        return item

    def _entry(self, parent, key: str, label: str, icon_name: str, count: int | str = ""):
        item = QTreeWidgetItem([label, str(count) if count not in ("", 0) else ""])
        item.setData(0, KEY_ROLE, key)
        item.setIcon(0, icon(icon_name, COLOURS["selection"], 16))
        item.setTextAlignment(1, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        item.setForeground(1, Qt.GlobalColor.darkGray)
        if parent is None:
            self.tree.addTopLevelItem(item)
        else:
            parent.addChild(item)
        self._items[key] = item
        return item

    def _add_folder(self, parent, node: FolderNode, items=None) -> None:
        item = self._entry(
            parent,
            node.rel_path,
            node.name,
            "project" if node.is_project else "folder",
            node.item_count,
        )
        if node.is_project:
            font = item.font(0)
            font.setBold(True)
            item.setFont(0, font)
        for child in node.children:
            self._add_folder(item, child, items)
        for record in (items or {}).get(node.rel_path, ()):
            self._add_item(item, record)

    def _add_item(self, parent, record) -> None:
        """One sequence or file, under the folder that holds it."""

        entry = QTreeWidgetItem([record.name, ""])
        entry.setData(0, KEY_ROLE, f"item:{record.item_id}")
        entry.setIcon(0, icon(_item_icon(record), COLOURS["ink2"], 14))
        entry.setToolTip(0, record.rel_path)
        parent.addChild(entry)
        self._items[f"item:{record.item_id}"] = entry

    def refresh(
        self,
        tree: FolderNode,
        *,
        recent: int = 0,
        starred: int = 0,
        trash: int = 0,
        pending: Sequence[tuple[str, str]] = (),
        items: Mapping[str, Sequence[object]] | None = None,
    ) -> None:
        """Rebuild the tree.

        ``pending`` holds ``(result id, label)`` pairs, and ``items`` the
        records in each folder, so the repository shows what it holds and not
        only where it holds it.
        """
        current = self.current_key()
        self.tree.blockSignals(True)
        self.tree.clear()
        self._items = {}
        self._heading("On this Mac")
        library = QTreeWidgetItem([tree.name, ""])
        library.setFlags(Qt.ItemFlag.ItemIsEnabled)
        library.setIcon(0, icon("mac", COLOURS["ink2"], 16))
        font = library.font(0)
        font.setBold(True)
        library.setFont(0, font)
        self.tree.addTopLevelItem(library)
        for child in tree.children:
            self._add_folder(library, child, items)
        self._heading("Smart folders")
        counts = {"smart:recent": recent, "smart:starred": starred, "smart:trash": trash}
        for key, label, icon_name in SMART_FOLDERS:
            self._entry(None, key, label, icon_name, counts[key])
        if pending:
            self._heading("Unsaved results")
            for result_id, label in pending:
                self._entry(None, f"pending:{result_id}", label, "pending")
        self.tree.expandAll()
        if current in self._items:
            self.tree.setCurrentItem(self._items[current])
        self.tree.blockSignals(False)

    # -- selection ---------------------------------------------------------

    def keys(self) -> list[str]:
        return list(self._items)

    def count_text(self, key: str) -> str:
        return self._items[key].text(1)

    def current_key(self) -> str | None:
        item = self.tree.currentItem()
        return item.data(0, KEY_ROLE) if item is not None else None

    def select_key(self, key: str) -> bool:
        item = self._items.get(key)
        if item is None:
            return False
        if self.tree.currentItem() is item:
            self.selectionChanged.emit(key)
        else:
            self.tree.setCurrentItem(item)
        return True

    def _on_current_changed(self, current, _previous) -> None:
        key = current.data(0, KEY_ROLE) if current is not None else None
        if not key:
            return
        if str(key).startswith("item:"):
            self.itemSelected.emit(str(key)[5:])
            return
        self.selectionChanged.emit(key)

    def _on_double_clicked(self, item, _column) -> None:
        key = item.data(0, KEY_ROLE) if item is not None else None
        if key and str(key).startswith("item:"):
            self.itemActivated.emit(str(key)[5:])

    def _on_menu(self, point) -> None:
        """The repository's own menu: View opens the sequence in its own tab."""

        item = self.tree.itemAt(point)
        key = item.data(0, KEY_ROLE) if item is not None else None
        if not key or not str(key).startswith("item:"):
            return
        menu = QMenu(self)
        view = menu.addAction("View")
        chosen = menu.exec(self.tree.viewport().mapToGlobal(point))
        if chosen is view:
            self.itemActivated.emit(str(key)[5:])
