"""The CloneOne for Mac main window. Every action has exactly one place (spec §6)."""

from __future__ import annotations

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QSizePolicy,
    QSplitter,
    QStackedWidget,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from cloneone import __version__
from cloneone.desktop.icons import icon
from cloneone.desktop.item_list import ItemListView
from cloneone.desktop.library_store import LibraryStore, folder_label
from cloneone.desktop.lock import LockState
from cloneone.desktop.sidebar import SidebarView
from cloneone.desktop.theme import COLOURS, stylesheet
from cloneone.desktop.tool_catalog import TOOL_GROUPS
from cloneone.desktop.viewer import ViewerTabs

SMART_TITLES = {
    "smart:recent": ("Recent", "Smart folder · items opened or changed in the last 7 days"),
    "smart:starred": ("Starred", "Smart folder · items you marked with a star"),
    "smart:trash": ("Trash", "Deleted items wait here until you empty the Trash"),
}


class MainWindow(QMainWindow):
    toolRequested = Signal(object)
    settingsRequested = Signal()

    def __init__(self, store: LibraryStore, *, lock_state: LockState, engine=None):
        super().__init__()
        self.store = store
        self.lock_state = lock_state
        self.engine = engine
        self.toolbar_actions: dict[str, QAction] = {}
        self._current_key: str | None = None
        self._current_title = ""
        self.setWindowTitle("CloneOne")
        self.resize(1400, 880)
        self.setStyleSheet(stylesheet())
        self._build_toolbar()
        self._build_menus()
        self._build_central()
        self._build_status_bar()
        self._connect()
        self._apply_read_only()
        self.refresh_library()
        self._select_first_folder()

    # -- building ----------------------------------------------------------

    def _build_toolbar(self) -> None:
        toolbar = QToolBar("CloneOne")
        toolbar.setObjectName("mainToolbar")
        toolbar.setMovable(False)
        toolbar.setIconSize(QSize(20, 20))
        toolbar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
        self.addToolBar(toolbar)
        self.toolbar = toolbar
        for key, label in (
            ("import", "Import"),
            ("new_sequence", "New sequence"),
            ("new_folder", "New folder"),
        ):
            action = QAction(icon(key), label, self)
            toolbar.addAction(action)
            self.toolbar_actions[key] = action
        toolbar.addSeparator()
        for group in TOOL_GROUPS:
            action = QAction(icon(group.key), group.label, self)
            if len(group.entries) > 1:
                menu = QMenu(group.label, self)
                for entry in group.entries:
                    item = menu.addAction(entry.label)
                    item.triggered.connect(
                        lambda _checked=False, e=entry: self.toolRequested.emit(e)
                    )
                action.setMenu(menu)
                toolbar.addAction(action)
                button = toolbar.widgetForAction(action)
                if isinstance(button, QToolButton):
                    button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
            else:
                entry = group.entries[0]
                action.setToolTip(entry.label)
                action.triggered.connect(lambda _checked=False, e=entry: self.toolRequested.emit(e))
                toolbar.addAction(action)
            self.toolbar_actions[group.key] = action
        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        toolbar.addWidget(spacer)
        self.search_field = QLineEdit()
        self.search_field.setObjectName("searchField")
        self.search_field.setPlaceholderText("Search names, features, notes")
        self.search_field.setClearButtonEnabled(True)
        self.search_field.addAction(
            icon("search", COLOURS["muted"], 15), QLineEdit.ActionPosition.LeadingPosition
        )
        toolbar.addWidget(self.search_field)

    def _build_menus(self) -> None:
        bar = self.menuBar()
        edit = bar.addMenu("Edit")
        for label, shortcut, method in (
            ("Undo", QKeySequence.StandardKey.Undo, "undo"),
            ("Redo", QKeySequence.StandardKey.Redo, "redo"),
            (None, None, None),
            ("Cut", QKeySequence.StandardKey.Cut, "cut"),
            ("Copy", QKeySequence.StandardKey.Copy, "copy"),
            ("Paste", QKeySequence.StandardKey.Paste, "paste"),
            ("Select All", QKeySequence.StandardKey.SelectAll, "selectAll"),
        ):
            if label is None:
                edit.addSeparator()
                continue
            action = edit.addAction(label)
            action.setShortcut(shortcut)
            action.triggered.connect(lambda _checked=False, m=method: self._edit_focused(m))
        window = bar.addMenu("Window")
        minimize = window.addAction("Minimize")
        minimize.setShortcut(QKeySequence("Ctrl+M"))
        minimize.triggered.connect(self.showMinimized)
        zoom = window.addAction("Zoom")
        zoom.triggered.connect(
            lambda: self.showNormal() if self.isMaximized() else self.showMaximized()
        )
        help_menu = bar.addMenu("Help")
        about = help_menu.addAction("About CloneOne")
        about.setMenuRole(QAction.MenuRole.AboutRole)
        about.triggered.connect(self._show_about)
        settings = help_menu.addAction("Settings…")
        settings.setMenuRole(QAction.MenuRole.PreferencesRole)
        settings.setShortcut(QKeySequence.StandardKey.Preferences)
        settings.triggered.connect(self.settingsRequested.emit)
        self.settings_action = settings

    def _build_central(self) -> None:
        central = QWidget()
        central.setObjectName("centralArea")
        layout = QVBoxLayout(central)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.read_only_banner = QLabel("")
        self.read_only_banner.setObjectName("readOnlyBanner")
        self.read_only_banner.setWordWrap(True)
        self.read_only_banner.hide()
        layout.addWidget(self.read_only_banner)

        self.sidebar = SidebarView()
        self.sidebar.setMinimumWidth(200)
        self.item_list = ItemListView()
        self.viewer_area = QStackedWidget()
        self.viewer_placeholder = QLabel(
            "Select an item to see its map, sequence, features and history here."
        )
        self.viewer_placeholder.setObjectName("muted")
        self.viewer_placeholder.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.viewer_area.addWidget(self.viewer_placeholder)
        self.viewer = ViewerTabs(self.store)
        self.viewer_area.addWidget(self.viewer)
        self.center_splitter = QSplitter(Qt.Orientation.Vertical)
        self.center_splitter.addWidget(self.item_list)
        self.center_splitter.addWidget(self.viewer_area)
        self.center_splitter.setSizes([280, 440])
        self.side_panel = QStackedWidget()
        self.side_panel.setMinimumWidth(260)
        self.side_panel.addWidget(QWidget())
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        self.splitter.addWidget(self.sidebar)
        self.splitter.addWidget(self.center_splitter)
        self.splitter.addWidget(self.side_panel)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setSizes([240, 860, 300])
        layout.addWidget(self.splitter, 1)
        self.setCentralWidget(central)

    def _build_status_bar(self) -> None:
        bar = self.statusBar()
        bar.setSizeGripEnabled(False)
        self._count_label = QLabel("")
        bar.addWidget(self._count_label)
        bar.addWidget(QLabel("Every change is saved to disk automatically"))
        self._path_label = QLabel(str(self.store.root).replace(str(_home()), "~", 1))
        bar.addPermanentWidget(self._path_label)

    def _connect(self) -> None:
        self.sidebar.selectionChanged.connect(self.show_key)
        self.search_field.textChanged.connect(self._on_search)
        self.item_list.starToggled.connect(self._toggle_star)
        self.item_list.trashRequested.connect(self._trash)
        self.item_list.putBackRequested.connect(self._put_back)
        self.item_list.duplicateRequested.connect(self._duplicate)
        self.item_list.itemSelected.connect(self.show_item)

    def show_item(self, item_id: str) -> None:
        self.viewer_area.setCurrentWidget(self.viewer)
        self.viewer.show_item(item_id)

    def _apply_read_only(self) -> None:
        if not self.lock_state.read_only:
            return
        self.read_only_banner.setText(
            f"This library is open read-only because {self.lock_state.holder} has it open. "
            "Changes are switched off until they close it."
        )
        self.read_only_banner.show()
        for key in ("import", "new_sequence", "new_folder"):
            self.toolbar_actions[key].setEnabled(False)
        self.sidebar.new_project_button.setEnabled(False)
        for action in self.item_list.context_actions():
            action.setEnabled(False)
        self.item_list.put_back_button.setEnabled(False)
        self.item_list.empty_trash_button.setEnabled(False)

    # -- showing folders ---------------------------------------------------

    def refresh_library(self) -> None:
        self.sidebar.refresh(
            self.store.folder_tree(),
            recent=len(self.store.recent()),
            starred=len(self.store.starred()),
            trash=len(self.store.trashed()),
            pending=self.pending_entries(),
        )
        if self._current_key and self._current_key in self.sidebar.keys():
            self.show_key(self._current_key)

    def pending_entries(self) -> list[tuple[str, str]]:
        """Unsaved tool results as (id, label); filled in once tools run in the window."""
        return []

    def _select_first_folder(self) -> None:
        for key in self.sidebar.keys():
            if not key.startswith(("smart:", "pending:")):
                self.sidebar.select_key(key)
                return

    def show_key(self, key: str) -> None:
        self._current_key = key
        if self.search_field.text():
            self.search_field.blockSignals(True)
            self.search_field.clear()
            self.search_field.blockSignals(False)
        trash = key == "smart:trash"
        if key == "smart:recent":
            records = self.store.recent()
        elif key == "smart:starred":
            records = self.store.starred()
        elif trash:
            records = self.store.trashed()
        elif key.startswith("pending:"):
            return
        else:
            records = self.store.items_in(key)
        if key in SMART_TITLES:
            title, path = SMART_TITLES[key]
        else:
            title, path = key.rsplit("/", 1)[-1], folder_label(key)
        self.item_list.show_records(records, title=title, path=path, trash_mode=trash)
        self._update_status(len(records), title)

    def _on_search(self, text: str) -> None:
        if text.strip():
            records = self.store.search(text)
            self.item_list.show_records(
                records,
                title="Search results",
                path=f"Matches for “{text.strip()}” in the whole library",
            )
            self._update_status(len(records), "search results")
        elif self._current_key:
            self.show_key(self._current_key)

    def _update_status(self, count: int, title: str) -> None:
        self._current_title = title
        self._count_label.setText(f"{count} item{'' if count == 1 else 's'} in {title}")

    def status_text(self) -> str:
        return self._count_label.text()

    # -- item actions ------------------------------------------------------

    def _toggle_star(self, item_id: str, starred: bool) -> None:
        if self.lock_state.read_only:
            return
        self.store.index.set_star(item_id, starred)
        self.refresh_library()

    def _trash(self, item_ids: list) -> None:
        if item_ids and not self.lock_state.read_only:
            self.store.trash_items(item_ids)
            self.refresh_library()

    def _put_back(self, item_ids: list) -> None:
        if item_ids and not self.lock_state.read_only:
            self.store.put_back(item_ids)
            self.refresh_library()

    def _duplicate(self, item_id: str) -> None:
        if not self.lock_state.read_only:
            self.store.duplicate_item(item_id)
            self.refresh_library()

    # -- menus -------------------------------------------------------------

    def _edit_focused(self, method: str) -> None:
        widget = QApplication.focusWidget()
        if widget is not None and hasattr(widget, method):
            getattr(widget, method)()

    def _show_about(self) -> None:
        QMessageBox.about(
            self,
            "About CloneOne",
            f"<b>CloneOne {__version__}</b><br>Molecular sequence design, cloning and "
            "verification for this Mac.",
        )


def _home():
    from pathlib import Path

    return Path.home()
