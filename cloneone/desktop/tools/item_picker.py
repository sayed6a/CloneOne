"""Choosing a library item for a tool, without leaving the screen.

The repository is folders first and files second, and so is this: the left
pane is the folder tree as the sidebar shows it, the right pane the sequence
files inside the folder that is selected. Only files a tool can read are
listed — a CSV, a PNG or a report never appears — so what is offered is
always something the tool can work on.
"""

from __future__ import annotations

from PySide6.QtCore import QRect, Qt
from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QDialogButtonBox,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QSplitter,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS, TRACE_EXTENSIONS
from cloneone.desktop.library_store import FolderNode, LibraryStore, folder_label
from cloneone.desktop.theme import COLOURS

ID_ROLE = Qt.ItemDataRole.UserRole + 21
FOLDER_ROLE = Qt.ItemDataRole.UserRole + 22
# A row shows its name alone, but a search still reaches the folder it is in.
SEARCH_ROLE = Qt.ItemDataRole.UserRole + 23
# Set only in the All folders view, where two files may share a name and the
# tree on the left no longer says which folder a row came from.
FOLDER_TEXT_ROLE = Qt.ItemDataRole.UserRole + 24
# The tree's first row: every folder at once, which is what a search wants.
ALL_FOLDERS = "\x00all"


class _RowDelegate(QStyledItemDelegate):
    """The file's name, and where it sits in grey at the other end.

    Only in the All folders view: inside a folder the tree already says
    where everything is, and the path on every row is noise. Here it is
    the one thing telling two files of the same name apart.
    """

    GAP = 18

    def paint(self, painter, option, index) -> None:
        folder = str(index.data(FOLDER_TEXT_ROLE) or "")
        if not folder:
            super().paint(painter, option, index)
            return
        painted = QStyleOptionViewItem(option)
        self.initStyleOption(painted, index)
        name = painted.text
        # The row's background and selection are the style's to draw; the two
        # texts are drawn here, so each can have its own colour.
        painted.text = ""
        widget = painted.widget
        style = widget.style() if widget is not None else QApplication.style()
        style.drawControl(QStyle.ControlElement.CE_ItemViewItem, painted, painter, widget)

        metrics = painted.fontMetrics
        area = painted.rect.adjusted(6, 0, -6, 0)
        # The folder gets the room it needs up to two thirds of the row, and
        # what will not fit is cut from the middle: the project it is in and
        # the folder it is in are both worth more than the words between.
        folder_width = min(metrics.horizontalAdvance(folder) + 2, max(0, area.width() * 2 // 3))
        name_width = max(0, area.width() - folder_width - self.GAP)
        selected = bool(painted.state & QStyle.StateFlag.State_Selected)
        painter.save()
        painter.setPen(
            painted.palette.color(QPalette.ColorRole.HighlightedText)
            if selected
            else painted.palette.color(QPalette.ColorRole.Text)
        )
        painter.drawText(
            QRect(area.left(), area.top(), name_width, area.height()),
            int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter),
            metrics.elidedText(name, Qt.TextElideMode.ElideRight, name_width),
        )
        painter.setPen(
            painted.palette.color(QPalette.ColorRole.HighlightedText)
            if selected
            else QColor(COLOURS["muted"])
        )
        painter.drawText(
            QRect(area.right() - folder_width + 1, area.top(), folder_width, area.height()),
            int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter),
            metrics.elidedText(folder, Qt.TextElideMode.ElideMiddle, folder_width),
        )
        painter.restore()


def choosable_entries(
    store: LibraryStore, extensions=SEQUENCE_EXTENSIONS
) -> list[tuple[str, str, str]]:
    """Readable items of these file types, as ``(item id, name, folder)``."""

    allowed = {"." + str(extension).lstrip(".").lower() for extension in extensions}
    entries = []
    for record in store.index.all_items():
        if record.status != "ok" or record.kind == "attachment":
            continue
        if "." + record.rel_path.rsplit(".", 1)[-1].lower() not in allowed:
            continue
        parent = record.rel_path.rsplit("/", 1)[0] if "/" in record.rel_path else ""
        entries.append((record.item_id, record.name, parent))
    return sorted(entries, key=lambda entry: (entry[1].casefold(), folder_label(entry[2])))


def choosable_items(store: LibraryStore, extensions=SEQUENCE_EXTENSIONS) -> list[tuple[str, str]]:
    """Readable library items of these file types, as ``(item id, name)``."""

    return [(item_id, name) for item_id, name, _folder in choosable_entries(store, extensions)]


def _subtree_counts(entries) -> dict[str, int]:
    """How many choosable items each folder holds, its subfolders included."""

    counts: dict[str, int] = {}
    for _item_id, _label, folder in entries:
        parts = [part for part in folder.split("/") if part]
        for depth in range(len(parts) + 1):
            key = "/".join(parts[:depth])
            counts[key] = counts.get(key, 0) + 1
    return counts


class FolderPickerDialog(QDialog):
    """Which folder something goes into, chosen from the repository itself.

    Import used to take whatever the sidebar happened to be pointing at,
    without saying so, which put files at the top of the library as often
    as in the project they were meant for. The destination is chosen here,
    every time, in the same tree the repository shows. A library itself
    cannot be chosen: a file belongs in a project.
    """

    def __init__(
        self,
        store: LibraryStore,
        *,
        title: str = "Choose a folder",
        prompt: str = "",
        ok_text: str = "Continue",
        default: str | None = None,
        library: str | None = None,
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        self.store = store
        self.setWindowTitle(title)
        # Never a Qt sheet: a sheet window cannot be typed into on macOS.
        self.setWindowModality(Qt.WindowModality.WindowModal)
        self.setMinimumSize(520, 420)
        self.chosen_folder: str | None = None
        self._library = library

        heading = QLabel(title)
        heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.prompt = QLabel(prompt)
        self.prompt.setObjectName("muted")
        self.prompt.setWordWrap(True)
        self.prompt.setVisible(bool(prompt))
        self.folders = QTreeWidget()
        self.folders.setHeaderHidden(True)
        self.folders.currentItemChanged.connect(lambda _now, _before: self._follow_choice())
        self.folders.itemDoubleClicked.connect(lambda _item, _column: self._accept_if_ready())
        self.destination = QLabel("")
        self.destination.setObjectName("muted")
        self.destination.setWordWrap(True)
        self.empty_label = QLabel(
            "There is no project to import into yet. Make one with File ▸ New project."
        )
        self.empty_label.setObjectName("muted")
        self.empty_label.setWordWrap(True)
        self.empty_label.hide()

        self.buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Cancel | QDialogButtonBox.StandardButton.Ok
        )
        self.ok_button = self.buttons.button(QDialogButtonBox.StandardButton.Ok)
        self.ok_button.setText(ok_text)
        self.buttons.accepted.connect(self._accept_if_ready)
        self.buttons.rejected.connect(self.reject)

        layout = QVBoxLayout(self)
        layout.addWidget(heading)
        layout.addWidget(self.prompt)
        layout.addWidget(self.folders, 1)
        layout.addWidget(self.destination)
        layout.addWidget(self.empty_label)
        layout.addWidget(self.buttons)

        self._offered = 0
        self._build_tree()
        if not self._offered:
            self.folders.hide()
            self.destination.hide()
            self.empty_label.show()
        elif default:
            self.select_folder(default)
        self._follow_choice()

    # -- the tree ----------------------------------------------------------

    def _build_tree(self) -> None:
        for child in self.store.folder_tree().children:
            # With a library named, the other one is left out: a sequence
            # belongs on the sequence side and would be moved there anyway.
            if (
                self._library
                and child.rel_path in LibraryStore.LIBRARIES
                and child.name != self._library
            ):
                continue
            self._add_folder(None, child)
        self.folders.expandAll()

    def _add_folder(self, parent: QTreeWidgetItem | None, node: FolderNode) -> None:
        entry = QTreeWidgetItem([node.name])
        entry.setData(0, FOLDER_ROLE, node.rel_path)
        if node.rel_path in LibraryStore.LIBRARIES:
            # The library is shown so the tree reads as the repository does,
            # but it is not somewhere a file can be put.
            entry.setFlags(entry.flags() & ~Qt.ItemFlag.ItemIsSelectable)
            entry.setForeground(0, QColor(COLOURS["muted"]))
        else:
            self._offered += 1
        if parent is None:
            self.folders.addTopLevelItem(entry)
        else:
            parent.addChild(entry)
        for child in node.children:
            self._add_folder(entry, child)

    def select_folder(self, rel_path: str) -> bool:
        for index in range(self.folders.topLevelItemCount()):
            found = self._find(self.folders.topLevelItem(index), rel_path)
            if found is not None and found.flags() & Qt.ItemFlag.ItemIsSelectable:
                self.folders.setCurrentItem(found)
                return True
        return False

    def _find(self, entry: QTreeWidgetItem, rel_path: str) -> QTreeWidgetItem | None:
        if entry.data(0, FOLDER_ROLE) == rel_path:
            return entry
        for index in range(entry.childCount()):
            found = self._find(entry.child(index), rel_path)
            if found is not None:
                return found
        return None

    # -- what was chosen ---------------------------------------------------

    def current_folder(self) -> str | None:
        entry = self.folders.currentItem()
        if entry is None or not entry.flags() & Qt.ItemFlag.ItemIsSelectable:
            return None
        return str(entry.data(0, FOLDER_ROLE) or "") or None

    def _follow_choice(self) -> None:
        folder = self.current_folder()
        self.ok_button.setEnabled(folder is not None)
        self.destination.setText(f"Into {folder_label(folder)}" if folder else "")

    def _accept_if_ready(self) -> None:
        folder = self.current_folder()
        if folder is None:
            return
        self.chosen_folder = folder
        self.accept()


class ItemPickerDialog(QDialog):
    """A window-modal folder tree and the library items a tool can work on."""

    def __init__(
        self,
        store: LibraryStore,
        *,
        extensions=SEQUENCE_EXTENSIONS,
        title: str = "Choose a sequence",
        parent: QWidget | None = None,
    ):
        super().__init__(parent)
        self.store = store
        self.setWindowTitle(title)
        # Never a Qt sheet: a sheet window cannot be typed into on macOS.
        self.setWindowModality(Qt.WindowModality.WindowModal)
        self.setMinimumWidth(720)
        self.chosen_id: str | None = None

        heading = QLabel(title)
        heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.search_field = QLineEdit()
        self.search_field.setPlaceholderText("Search the folder that is selected")
        self.search_field.setClearButtonEnabled(True)
        self.search_field.textChanged.connect(self._filter)

        self.folders = QTreeWidget()
        self.folders.setHeaderHidden(True)
        self.folders.setMinimumWidth(230)
        self.folders.currentItemChanged.connect(lambda _now, _before: self._follow_folder())

        self.list = QListWidget()
        self.list.itemDoubleClicked.connect(lambda _item: self.accept())
        self.row_delegate = _RowDelegate(self.list)
        self.list.setItemDelegate(self.row_delegate)

        self.folder_note = QLabel("")
        self.folder_note.setObjectName("muted")
        self.folder_note.setWordWrap(True)
        self.empty_label = QLabel(
            "No matching files in your CloneOne library yet. Add them with Import."
        )
        self.empty_label.setObjectName("muted")
        self.empty_label.setWordWrap(True)
        self.empty_label.hide()
        self.buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Cancel | QDialogButtonBox.StandardButton.Open
        )
        self.open_button = self.buttons.button(QDialogButtonBox.StandardButton.Open)
        self.open_button.setText("Use this item")
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)

        panes = QSplitter(Qt.Orientation.Horizontal)
        panes.addWidget(self.folders)
        panes.addWidget(self.list)
        panes.setStretchFactor(0, 0)
        panes.setStretchFactor(1, 1)
        panes.setSizes([240, 460])
        self.panes = panes

        layout = QVBoxLayout(self)
        layout.addWidget(heading)
        layout.addWidget(self.search_field)
        layout.addWidget(panes, 1)
        layout.addWidget(self.folder_note)
        layout.addWidget(self.empty_label)
        layout.addWidget(self.buttons)

        self._entries = choosable_entries(store, extensions)
        self._counts = _subtree_counts(self._entries)
        self._build_tree()
        if not self._entries:
            panes.hide()
            self.folder_note.hide()
            self.search_field.hide()
            self.empty_label.show()
            self.open_button.setEnabled(False)
            return
        self._show_folder(ALL_FOLDERS)

    # -- the folder pane ---------------------------------------------------

    def _build_tree(self) -> None:
        total = self._counts.get("", 0)
        root = QTreeWidgetItem([f"All folders ({total})"])
        root.setData(0, FOLDER_ROLE, ALL_FOLDERS)
        self.folders.addTopLevelItem(root)
        for child in self.store.folder_tree().children:
            self._add_folder(root, child)
        # A repository small enough to take in at a glance is opened whole;
        # a large one opens as far as its projects and no further.
        if len(self._counts) <= 40:
            self.folders.expandAll()
        else:
            self.folders.expandToDepth(2)
        self.folders.setCurrentItem(root)

    def _add_folder(self, parent: QTreeWidgetItem, node: FolderNode) -> None:
        """A folder is offered only where it, or something under it, holds a
        file this tool can read: an empty branch is a dead end to click into."""

        count = self._counts.get(node.rel_path, 0)
        if not count:
            return
        entry = QTreeWidgetItem([f"{node.name} ({count})"])
        entry.setData(0, FOLDER_ROLE, node.rel_path)
        parent.addChild(entry)
        for child in node.children:
            self._add_folder(entry, child)

    def current_folder(self) -> str:
        entry = self.folders.currentItem()
        folder = entry.data(0, FOLDER_ROLE) if entry is not None else None
        return folder if folder is not None else ALL_FOLDERS

    def _follow_folder(self) -> None:
        self._show_folder(self.current_folder())

    # -- the item pane -----------------------------------------------------

    def _in_folder(self, folder: str) -> list[tuple[str, str, str]]:
        if folder == ALL_FOLDERS:
            return list(self._entries)
        prefix = f"{folder}/"
        return [
            entry for entry in self._entries if entry[2] == folder or entry[2].startswith(prefix)
        ]

    def _show_folder(self, folder: str) -> None:
        """The files of this folder, by name.

        The name alone: where the file sits is what the tree on the left
        already says, and a path repeated on every row only makes the names
        harder to read. In the All folders view the tree says nothing of the
        kind, so there the folder is drawn in grey at the other end of the
        row. Either way it is on the row's tooltip and a search matches it.
        """

        everywhere = folder == ALL_FOLDERS
        self.list.clear()
        for item_id, name, parent in self._in_folder(folder):
            where = folder_label(parent)
            entry = QListWidgetItem(name)
            entry.setData(ID_ROLE, item_id)
            entry.setData(SEARCH_ROLE, f"{name} {where}".casefold())
            entry.setData(FOLDER_TEXT_ROLE, where if everywhere else None)
            entry.setToolTip(where)
            self.list.addItem(entry)
        if self.list.count():
            self.list.setCurrentRow(0)
        self._filter(self.search_field.text())

    def _filter(self, text: str) -> None:
        needle = str(text or "").strip().casefold()
        for row in range(self.list.count()):
            entry = self.list.item(row)
            haystack = entry.data(SEARCH_ROLE) or entry.text().casefold()
            entry.setHidden(bool(needle) and needle not in haystack)
        self._follow_matches(needle)

    def _follow_matches(self, needle: str) -> None:
        """Keep a usable row selected, and say when the match is elsewhere."""

        visible = [row for row in range(self.list.count()) if not self.list.item(row).isHidden()]
        current = self.list.currentRow()
        if visible and (current not in visible):
            self.list.setCurrentRow(visible[0])
        self.open_button.setEnabled(bool(visible))
        if visible:
            self.folder_note.setText("")
            return
        if not needle:
            self.folder_note.setText("This folder holds no file this tool can read.")
            return
        elsewhere = sum(
            1
            for _id, name, parent in self._entries
            if needle in f"{name} {folder_label(parent)}".casefold()
        )
        if elsewhere and self.current_folder() != ALL_FOLDERS:
            self.folder_note.setText(
                f"No match in this folder. {elsewhere} elsewhere — choose All folders to see them."
            )
        else:
            self.folder_note.setText("No match.")

    # -- what was chosen ---------------------------------------------------

    def labels(self) -> list[str]:
        return [self.list.item(row).text() for row in range(self.list.count())]

    def visible_labels(self) -> list[str]:
        return [
            self.list.item(row).text()
            for row in range(self.list.count())
            if not self.list.item(row).isHidden()
        ]

    def select_folder(self, rel_path: str) -> bool:
        """Open the dialog on a folder: used by tests and by callers that
        know where the person was working."""

        for index in range(self.folders.topLevelItemCount()):
            found = self._find_folder(self.folders.topLevelItem(index), rel_path)
            if found is not None:
                self.folders.setCurrentItem(found)
                return True
        return False

    def _find_folder(self, entry: QTreeWidgetItem, rel_path: str) -> QTreeWidgetItem | None:
        if entry.data(0, FOLDER_ROLE) == rel_path:
            return entry
        for index in range(entry.childCount()):
            found = self._find_folder(entry.child(index), rel_path)
            if found is not None:
                return found
        return None

    def accept(self) -> None:
        entry = self.list.currentItem()
        if entry is not None and not entry.isHidden():
            self.chosen_id = entry.data(ID_ROLE)
        super().accept()


TRACE_AND_SEQUENCE = SEQUENCE_EXTENSIONS + TRACE_EXTENSIONS
