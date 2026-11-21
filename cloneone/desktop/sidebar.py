"""The sidebar: the library's projects and folders, smart folders, and unsaved results."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from PySide6.QtCore import QMimeData, Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QHBoxLayout,
    QHeaderView,
    QMenu,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.icons import icon
from cloneone.desktop.item_list import ITEM_MIME, item_ids_from_mime
from cloneone.desktop.library_store import FolderNode
from cloneone.desktop.theme import COLOURS

FOLDER_MIME = "application/x-cloneone-folder"
KEY_ROLE = Qt.ItemDataRole.UserRole + 1
TRASH_ROLE = Qt.ItemDataRole.UserRole + 2
ITEM_ICONS = {"sequence": "sequence", "trace": "trace", "attachment": "attachment"}


def _item_icon(record) -> str:
    return ITEM_ICONS.get(str(getattr(record, "kind", "")), "sequence")


SMART_FOLDERS = (
    ("smart:recent", "Recent", "recent"),
    ("smart:starred", "Starred", "star"),
    ("smart:trash", "Trash", "trash"),
)


class _DropTree(QTreeWidget):
    """The repository's tree: files can be dragged in from Finder, and the
    sequences it holds can be dragged from one folder to another."""

    filesDropped = Signal(list, str)
    itemsDropped = Signal(list, str)
    foldersDropped = Signal(str, str)

    def __init__(self):
        super().__init__()
        self.setAcceptDrops(True)
        self.setDragEnabled(True)
        self.setDragDropMode(QTreeWidget.DragDropMode.DragDrop)
        self._read_only = False

    def set_read_only(self, read_only: bool) -> None:
        self._read_only = bool(read_only)
        self.setDragEnabled(not self._read_only)
        self.setAcceptDrops(not self._read_only)

    def mimeTypes(self) -> list[str]:  # Qt's own name
        return [ITEM_MIME, FOLDER_MIME]

    @staticmethod
    def _folder_of(item) -> str:
        """The folder an item in the tree stands for, or an empty string."""

        key = str(item.data(0, KEY_ROLE) or "")
        return "" if key.startswith(("item:", "smart:", "pending:")) else key

    def mimeData(self, items) -> QMimeData:  # Qt's own name
        """What the library holds travels, and so does a folder itself."""

        mime = QMimeData()
        if self._read_only:
            return mime
        ids = [
            str(item.data(0, KEY_ROLE))[5:]
            for item in items
            if str(item.data(0, KEY_ROLE) or "").startswith("item:")
            and not item.data(0, TRASH_ROLE)
        ]
        if ids:
            mime.setData(ITEM_MIME, "\n".join(dict.fromkeys(ids)).encode())
            return mime
        folders = [key for key in (self._folder_of(item) for item in items) if key]
        if folders:
            mime.setData(FOLDER_MIME, folders[0].encode())
        return mime

    def _folder_key(self, event) -> str | None:
        item = self.itemAt(event.position().toPoint())
        key = item.data(0, KEY_ROLE) if item is not None else None
        return key if key and not key.startswith(("smart:", "pending:")) else None

    @staticmethod
    def _paths(event) -> list[str]:
        urls = event.mimeData().urls() if event.mimeData().hasUrls() else []
        return [url.toLocalFile() for url in urls if url.isLocalFile()]

    @staticmethod
    def _dragged_folder(mime) -> str:
        data = mime.data(FOLDER_MIME) if mime.hasFormat(FOLDER_MIME) else b""
        return bytes(data).decode(errors="ignore")

    def _can_take_folder(self, event) -> bool:
        """A folder may move into another folder, but not into itself."""

        moved = self._dragged_folder(event.mimeData())
        target = self._folder_key(event)
        if not moved or target is None:
            return False
        if target == moved or target.startswith(f"{moved}/"):
            return False
        return target != moved.rsplit("/", 1)[0]

    def _accept(self, event) -> None:
        if item_ids_from_mime(event.mimeData()) or self._dragged_folder(event.mimeData()):
            event.setDropAction(Qt.DropAction.MoveAction)
            event.accept()
        else:
            event.acceptProposedAction()

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if (
            self._paths(event)
            or item_ids_from_mime(event.mimeData())
            or self._dragged_folder(event.mimeData())
        ):
            self._accept(event)

    def dragMoveEvent(self, event) -> None:  # noqa: N802
        if self._dragged_folder(event.mimeData()):
            if self._can_take_folder(event):
                self._accept(event)
            else:
                event.ignore()
            return
        wanted = self._paths(event) or item_ids_from_mime(event.mimeData())
        if wanted and self._folder_key(event):
            self._accept(event)
        else:
            event.ignore()

    def dropEvent(self, event) -> None:  # noqa: N802
        key = self._folder_key(event)
        if not key:
            return
        moved = self._dragged_folder(event.mimeData())
        if moved:
            if self._can_take_folder(event):
                self._accept(event)
                self.foldersDropped.emit(moved, key)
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
    # folders they are in: one is selected here, opened in its own tab, and
    # everything that can be done to it is done from here.
    itemSelected = Signal(str)
    itemActivated = Signal(str)
    itemAction = Signal(str, str)  # (what, item id)
    folderAction = Signal(str, str)  # (what, folder key)
    filesDropped = Signal(list, str)
    itemsDropped = Signal(list, str)
    foldersDropped = Signal(str, str)  # (the folder moved, the folder it goes into)
    hideRequested = Signal()

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.setObjectName("sidebarPanel")
        self.tree = _DropTree()
        self.tree.filesDropped.connect(self.filesDropped)
        self.tree.itemsDropped.connect(self.itemsDropped)
        self.tree.foldersDropped.connect(self.foldersDropped)
        self.tree.setObjectName("sidebarTree")
        self.tree.setHeaderHidden(True)
        self.tree.setColumnCount(2)
        self.tree.setIndentation(14)
        self.tree.header().setStretchLastSection(False)
        self.tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        # A long plasmid name is shortened in the middle rather than pushing
        # the count off the end of the row.
        self.tree.setTextElideMode(Qt.TextElideMode.ElideRight)
        self.tree.setWordWrap(False)
        self.tree.header().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.tree.currentItemChanged.connect(self._on_current_changed)
        self.tree.itemDoubleClicked.connect(self._on_double_clicked)
        self.tree.itemClicked.connect(self._on_clicked)
        self.tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._on_menu)
        # A project is made from File ▸ New project now, with everything
        # else that is done to the project itself.
        self.hide_button = QToolButton()
        self.hide_button.setObjectName("hideLibrary")
        self.hide_button.setText("«")
        self.hide_button.setToolTip("Hide the repository")
        self.hide_button.setAccessibleName("Hide the repository")
        self.hide_button.clicked.connect(self.hideRequested)
        header = QWidget()
        header.setObjectName("sidebarHeader")
        header_layout = QHBoxLayout(header)
        header_layout.setContentsMargins(8, 4, 6, 2)
        header_layout.addStretch(1)
        header_layout.addWidget(self.hide_button)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 2, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(header)
        layout.addWidget(self.tree, 1)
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

    def _add_item(self, parent, record, *, trashed: bool = False) -> None:
        """One sequence or file, under the folder that holds it."""

        entry = QTreeWidgetItem([record.name, "★" if getattr(record, "starred", False) else ""])
        entry.setData(0, KEY_ROLE, f"item:{record.item_id}")
        entry.setData(0, TRASH_ROLE, trashed)
        entry.setIcon(0, icon(_item_icon(record), COLOURS["ink2"], 14))
        entry.setToolTip(0, record.rel_path)
        entry.setTextAlignment(1, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        if parent is None:
            self.tree.addTopLevelItem(entry)
        else:
            parent.addChild(entry)
        # An item can appear twice — in its folder and under a smart folder.
        # The folder it lives in is the one selecting it goes to.
        self._items.setdefault(f"item:{record.item_id}", entry)

    def refresh(
        self,
        tree: FolderNode,
        *,
        recent: int = 0,
        starred: int = 0,
        trash: int = 0,
        pending: Sequence[tuple[str, str]] = (),
        items: Mapping[str, Sequence[object]] | None = None,
        search: Sequence[object] = (),
    ) -> None:
        """Rebuild the tree.

        ``pending`` holds ``(result id, label)`` pairs, and ``items`` the
        records in each folder, so the repository shows what it holds and not
        only where it holds it.
        """
        # The library is rescanned while the person is reading, so a rebuild
        # must leave the tree where they left it: same place in the list, same
        # folders open, same row selected.
        current = self.current_key()
        scrolled = self.tree.verticalScrollBar().value()
        closed = {key for key, item in self._items.items() if not item.isExpanded()}
        self.tree.blockSignals(True)
        self.tree.setUpdatesEnabled(False)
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
            entry = self._entry(None, key, label, icon_name, counts[key])
            for record in (items or {}).get(key, ()):
                self._add_item(entry, record, trashed=key == "smart:trash")
        if search:
            self._heading("Search results")
            for record in search:
                self._add_item(None, record)
        if pending:
            self._heading("Unsaved results")
            for result_id, label in pending:
                self._entry(None, f"pending:{result_id}", label, "pending")
        self.tree.expandAll()
        for key in closed:
            item = self._items.get(key)
            if item is not None:
                item.setExpanded(False)
        if current in self._items:
            self.tree.setCurrentItem(self._items[current])
        self.tree.setUpdatesEnabled(True)
        bar = self.tree.verticalScrollBar()
        bar.setValue(min(scrolled, bar.maximum()))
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

    def _on_clicked(self, item, _column) -> None:
        """A folder opens and closes when it is clicked, wherever it is clicked.

        The arrow beside the name did that already; the name itself did not,
        so the same click opened a folder or did nothing depending on which
        pixel it landed on.
        """

        key = str(item.data(0, KEY_ROLE) or "")
        if key.startswith("item:") or item.childCount() == 0:
            return
        item.setExpanded(not item.isExpanded())

    def _on_double_clicked(self, item, _column) -> None:
        key = item.data(0, KEY_ROLE) if item is not None else None
        if key and str(key).startswith("item:"):
            self.itemActivated.emit(str(key)[5:])

    def _on_menu(self, point) -> None:
        """Everything that can be done to what the repository holds."""

        item = self.tree.itemAt(point)
        key = str(item.data(0, KEY_ROLE) or "") if item is not None else ""
        if key.startswith("item:"):
            self._item_menu(point, key[5:], trashed=bool(item.data(0, TRASH_ROLE)))
        elif key and not key.startswith("pending:"):
            self._folder_menu(point, key)

    @staticmethod
    def item_menu_actions(*, trashed: bool) -> tuple[tuple[str | None, str | None], ...]:
        """What the repository offers for one of its sequences or files."""

        if trashed:
            return (
                ("put_back", "Restore to its folder"),
                ("delete", "Delete forever"),
            )
        return (
            ("view", "View"),
            ("download", "Download…"),
            (None, None),
            ("rename", "Rename…"),
            ("duplicate", "Duplicate"),
            ("star", "Star or unstar"),
            (None, None),
            ("delete", "Move to Trash"),
        )

    def _item_menu(self, point, item_id: str, *, trashed: bool) -> None:
        menu = QMenu(self)
        wanted = {}
        for what, label in self.item_menu_actions(trashed=trashed):
            if what is None:
                menu.addSeparator()
                continue
            wanted[menu.addAction(label)] = what
        chosen = menu.exec(self.tree.viewport().mapToGlobal(point))
        if chosen in wanted:
            self.itemAction.emit(wanted[chosen], item_id)

    def set_read_only(self, read_only: bool) -> None:
        self.tree.set_read_only(read_only)

    @staticmethod
    def folder_menu_actions(key: str) -> tuple[tuple[str | None, str | None], ...]:
        """What the repository offers for a folder or a smart folder.

        Recent and Starred are ways of looking at the library, not places
        that hold anything, so they are cleared rather than thrown away:
        clearing deletes no file and moves nothing out of its folder.
        """

        if key == "smart:recent":
            return (("clear_recent", "Clear Recent"),)
        if key == "smart:starred":
            return (("clear_starred", "Clear Starred"),)
        if key == "smart:trash":
            return (("finder", "Show in Finder"), ("empty_trash", "Empty Trash"))
        return (
            ("finder", "Show in Finder"),
            ("new_folder", "New folder inside…"),
            (None, None),
            ("rename", "Rename…"),
            ("duplicate", "Duplicate"),
            (None, None),
            ("trash", "Move to Trash"),
        )

    def _folder_menu(self, point, key: str) -> None:
        menu = QMenu(self)
        wanted = {}
        for what, label in self.folder_menu_actions(key):
            if what is None:
                menu.addSeparator()
                continue
            wanted[menu.addAction(label)] = what
        chosen = menu.exec(self.tree.viewport().mapToGlobal(point))
        if chosen in wanted:
            self.folderAction.emit(wanted[chosen], key)
