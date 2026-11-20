"""The CloneOne for Mac main window. Every action has exactly one place (spec §6)."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QSizePolicy,
    QSplitter,
    QStackedWidget,
    QTabBar,
    QTabWidget,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from cloneone import __version__
from cloneone.desktop.dialogs import (
    NewFolderDialog,
    NewProjectDialog,
    NewSequenceDialog,
    RenameDialog,
)
from cloneone.desktop.icons import icon
from cloneone.desktop.inspector import Inspector
from cloneone.desktop.item_list import ID_ROLE, ItemListView
from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS, TRACE_EXTENSIONS
from cloneone.desktop.library_store import FolderNode, LibraryStore, folder_label
from cloneone.desktop.library_watcher import LibraryWatcher
from cloneone.desktop.lock import LockState
from cloneone.desktop.old_projects import copy_old_projects
from cloneone.desktop.paths import DesktopSettings, load_settings, save_settings
from cloneone.desktop.pending_watcher import PendingWatcher
from cloneone.desktop.save_sheet import SaveResultSheet
from cloneone.desktop.settings_dialog import SettingsDialog
from cloneone.desktop.sidebar import SidebarView
from cloneone.desktop.theme import COLOURS, stylesheet
from cloneone.desktop.tool_catalog import TOOL_GROUPS
from cloneone.desktop.tool_pane import ToolPane
from cloneone.desktop.viewer import ViewerTabs
from cloneone.desktop_bridge import list_pending

TOOL_PANE_WIDTH = 480
# What each of the three panes may be shrunk to. They are kept small enough
# that the three of them always fit a window, rather than forcing one wider
# than the screen.
MIN_SIDEBAR_WIDTH = 180
MIN_CENTRE_WIDTH = 320
MIN_SIDE_PANEL_WIDTH = 300
# The bars between the panes, wide enough to take hold of.
HANDLE_WIDTH = 6

SMART_TITLES = {
    "smart:recent": ("Recent", "Smart folder · items opened or changed in the last 7 days"),
    "smart:starred": ("Starred", "Smart folder · items you marked with a star"),
    "smart:trash": ("Trash", "Deleted items wait here until you empty the Trash"),
}


class MainWindow(QMainWindow):
    toolRequested = Signal(object)
    settingsRequested = Signal()

    def __init__(self, store: LibraryStore, *, lock_state: LockState):
        self._quit_confirmed = False
        super().__init__()
        self.store = store
        self.lock_state = lock_state
        self.toolbar_actions: dict[str, QAction] = {}
        self._current_key: str | None = None
        self._current_title = ""
        self.setWindowTitle("CloneOne")
        self.resize(*self._opening_size())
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
                    if entry.methods:
                        # A cloning tool is opened on a strategy, never without
                        # one: the strategies are all the submenu offers.
                        submenu = menu.addMenu(entry.label)
                        for method in entry.methods:
                            choice = submenu.addAction(method)
                            choice.triggered.connect(
                                lambda _checked=False, e=entry, m=method: self.open_tool(e, m)
                            )
                        continue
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
        self.problem_banner = QLabel("")
        self.problem_banner.setObjectName("readOnlyBanner")
        self.problem_banner.setWordWrap(True)
        self.problem_banner.hide()
        layout.addWidget(self.problem_banner)

        self.sidebar = SidebarView()
        self.sidebar.setMinimumWidth(MIN_SIDEBAR_WIDTH)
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
        self.center_splitter.setHandleWidth(HANDLE_WIDTH)
        self.center_splitter.setChildrenCollapsible(False)

        # The middle of the window is where work is done: the library and its
        # viewer, the open tool with its parameters above and its results
        # below, and a tab for each sequence opened from the repository.
        self.tool_pane = ToolPane(library_root=self.store.root, store=self.store)
        self.centre_tabs = QTabWidget()
        self.centre_tabs.setDocumentMode(True)
        self.centre_tabs.setTabsClosable(True)
        self.centre_tabs.tabCloseRequested.connect(self._close_centre_tab)
        self.centre_tabs.addTab(self.center_splitter, "Library")
        self.centre_tabs.tabBar().setTabButton(0, QTabBar.ButtonPosition.RightSide, None)
        self.centre_tabs.setMinimumWidth(MIN_CENTRE_WIDTH)
        self._sequence_tabs: dict[str, QWidget] = {}

        self.side_panel = QStackedWidget()
        self.side_panel.setMinimumWidth(MIN_SIDE_PANEL_WIDTH)
        self.inspector = Inspector(self.store)
        self.side_panel.addWidget(self.inspector)
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        self.splitter.addWidget(self.sidebar)
        self.splitter.addWidget(self.centre_tabs)
        self.splitter.addWidget(self.side_panel)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setHandleWidth(HANDLE_WIDTH)
        # A pane may be made narrow, but never closed by dragging: the bar
        # between two panes is always there to take hold of again.
        self.splitter.setChildrenCollapsible(False)
        self.splitter.setSizes([270, 830, 300])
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
        self.item_list.renameRequested.connect(self.rename_item)
        self.item_list.emptyTrashRequested.connect(self.empty_trash)
        self.item_list.filesDropped.connect(self._drop_on_current_folder)
        self.sidebar.filesDropped.connect(self.import_paths)
        self.sidebar.itemsDropped.connect(self.move_items)
        self.sidebar.new_project_button.clicked.connect(self.new_project)
        self.toolbar_actions["import"].triggered.connect(self.import_files)
        self.toolbar_actions["new_sequence"].triggered.connect(self.new_sequence)
        self.toolbar_actions["new_folder"].triggered.connect(self.new_folder)
        self.inspector.itemLinkActivated.connect(self.open_item)
        self.watcher = LibraryWatcher(self.store, self)
        self.watcher.changed.connect(self._on_library_checked)
        self.watcher.failed.connect(self._on_library_check_failed)
        self.settingsRequested.connect(self.open_settings)
        self.toolRequested.connect(self.open_tool)
        self.sidebar.itemSelected.connect(self.show_item)
        self.sidebar.itemActivated.connect(self.open_sequence_tab)
        self.tool_pane.closed.connect(self.close_tool)
        self.tool_pane.fullWidthToggled.connect(self._set_full_width)
        self.tool_pane.resultSaved.connect(self._on_native_result)
        self.tool_pane.handoffRequested.connect(self._on_tool_handoff)
        self.pending_watcher = PendingWatcher(self.store.root, self)
        self.pending_watcher.changed.connect(self.refresh_library)
        self.pending_watcher.resultAdded.connect(self._on_result_added)
        application = QApplication.instance()
        if application is not None:
            application.applicationStateChanged.connect(self._on_application_state)

    def _on_library_checked(self) -> None:
        self.problem_banner.hide()
        self.refresh_library()

    def _on_library_check_failed(self, text: str) -> None:
        self.problem_banner.setText(text)
        self.problem_banner.show()

    def _on_application_state(self, state) -> None:
        if state == Qt.ApplicationState.ApplicationActive:
            self.watcher.rescan()

    def shutdown(self) -> None:
        """Stop watching the library; called when the window closes."""
        self.watcher.stop()
        self.pending_watcher.stop()
        application = QApplication.instance()
        if application is not None:
            try:
                application.applicationStateChanged.disconnect(self._on_application_state)
            except (RuntimeError, TypeError):
                pass

    def closeEvent(self, event) -> None:  # noqa: N802
        pending = list_pending(self.store.root)
        if pending and not self._quit_confirmed:
            event.ignore()
            self._ask_before_quitting(len(pending))
            return
        self.inspector.save_notes()
        self.shutdown()
        super().closeEvent(event)

    def _ask_before_quitting(self, count: int) -> None:
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Information)
        plural = count != 1
        box.setText(
            f"{count} tool result{'s' if plural else ''} {'are' if plural else 'is'} not saved yet."
        )
        box.setInformativeText(
            "They wait under Unsaved results and will be there next time you open CloneOne."
        )
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.quit_button = box.addButton("Quit", QMessageBox.ButtonRole.AcceptRole)
        box.setWindowModality(Qt.WindowModality.WindowModal)

        def finished(_code) -> None:
            if box.clickedButton() is box.quit_button:
                self._quit_confirmed = True
                self.close()

        box.finished.connect(finished)
        self._open_sheet(box)

    # -- tools -------------------------------------------------------------

    def open_tool(self, entry, method: str = "") -> None:
        """Open a tool in the middle of the window, on the selected item."""
        item_id, item_name = None, ""
        record = self.store.index.get(self.viewer.current_item_id or "")
        if record is not None and record.status == "ok" and record.kind != "attachment":
            item_id, item_name = record.item_id, record.name
        if self.centre_tabs.indexOf(self.tool_pane) < 0:
            self._sizes_before_tool = self.splitter.sizes()
            self.centre_tabs.addTab(self.tool_pane, "Analysis")
            self.splitter.setSizes(self._widths_with_tool())
        self.centre_tabs.setCurrentWidget(self.tool_pane)
        self.tool_pane.open_tool(entry, item_id, item_name)
        screen = self.tool_pane.native_screen()
        if method and screen is not None and hasattr(screen, "set_cloning_method"):
            screen.set_cloning_method(method)

    def _widths_with_tool(self) -> list[int]:
        """Three widths that fit the window the person actually has.

        The tool pane takes the width it wants only where there is width to
        take: the three panes together always come to what the window holds,
        so none of them is pushed off the screen.
        """

        sidebar, centre, side = self.splitter.sizes()
        room = self.splitter.width() or (sidebar + centre + side)
        sidebar = min(sidebar, max(MIN_SIDEBAR_WIDTH, room // 4))
        wanted = max(side, TOOL_PANE_WIDTH)
        wanted = min(wanted, max(MIN_SIDE_PANEL_WIDTH, room - sidebar - MIN_CENTRE_WIDTH))
        return [sidebar, max(MIN_CENTRE_WIDTH, room - sidebar - wanted), wanted]

    @staticmethod
    def _opening_size() -> tuple[int, int]:
        """A window that fits on the screen it opens on."""

        screen = QApplication.primaryScreen()
        if screen is None:
            return 1400, 880
        available = screen.availableGeometry()
        return min(1400, available.width() - 40), min(880, available.height() - 60)

    def _on_native_result(self) -> None:
        """A native tool produced a file: offer the Save sheet at once."""
        self.pending_watcher.check_now()

    def _on_tool_handoff(self, route: str, payload) -> None:
        """One tool sending its selection to another."""
        from cloneone.desktop.tool_catalog import entry_for_route

        self.open_tool(entry_for_route(route))
        document = payload.get("document") if isinstance(payload, dict) else None
        if document is None:
            return
        # A drafted construct has no library item yet, so it travels itself.
        screen = self.tool_pane.native_screen()
        if screen is None or screen.route != route:
            return
        screen.set_document(
            document,
            label=str(payload.get("label") or ""),
            input_ids=payload.get("input_ids") or [],
        )

    def close_tool(self) -> None:
        self._set_full_width(False)
        index = self.centre_tabs.indexOf(self.tool_pane)
        if index >= 0:
            self.centre_tabs.removeTab(index)
            self.tool_pane.setParent(None)
        self.centre_tabs.setCurrentIndex(0)
        sizes = getattr(self, "_sizes_before_tool", None)
        if sizes:
            self.splitter.setSizes(sizes)

    # -- a sequence in its own tab -----------------------------------------

    def open_sequence_tab(self, item_id: str) -> None:
        """Open a sequence in its own tab: what it is, and what it looks like."""

        from cloneone.desktop import item_reader
        from cloneone.desktop.sequence_window import SequenceWindow

        record = self.store.index.get(item_id)
        if record is None or record.status != "ok" or record.kind == "attachment":
            return
        existing = self._sequence_tabs.get(item_id)
        if existing is not None:
            self.centre_tabs.setCurrentWidget(existing)
            return
        content = item_reader.read_item(self.store.root / record.rel_path)
        if not content.documents:
            self.show_problem(content.error or "CloneOne found no sequence in that file.")
            return
        window = SequenceWindow(content.documents[0], record.name)
        window.saveRequested.connect(
            lambda output, ids=[item_id]: self._keep_sequence_output(output, ids)
        )
        self._sequence_tabs[item_id] = window
        index = self.centre_tabs.addTab(window, record.name)
        self.centre_tabs.setCurrentIndex(index)

    def _keep_sequence_output(self, output, input_ids: list[str]) -> None:
        """A drawing from a sequence tab becomes a result, ready to be saved."""

        from cloneone.desktop_bridge import ENV_ROOT, write_pending_result

        write_pending_result(
            data=output.data,
            file_name=output.file_name,
            mime=output.mime,
            tool_route="sequence-window",
            tool_title="Sequence window",
            input_ids=list(input_ids),
            environ={ENV_ROOT: str(self.store.root)},
        )
        self.pending_watcher.check_now()

    def _close_centre_tab(self, index: int) -> None:
        widget = self.centre_tabs.widget(index)
        if widget is self.center_splitter:
            return
        if widget is self.tool_pane:
            self.close_tool()
            return
        for item_id, window in list(self._sequence_tabs.items()):
            if window is widget:
                del self._sequence_tabs[item_id]
        self.centre_tabs.removeTab(index)
        widget.deleteLater()

    def _set_full_width(self, on: bool) -> None:
        self.sidebar.setVisible(not on)
        self.side_panel.setVisible(not on)
        # With the library hidden, the open tool offers a picker of its own.
        self.tool_pane.set_picker_visible(on)
        button = self.tool_pane.full_width_button
        if button.isChecked() != on:
            button.blockSignals(True)
            button.setChecked(on)
            button.blockSignals(False)

    # -- tool results ------------------------------------------------------

    def _on_result_added(self, result) -> None:
        self.refresh_library()
        dialog = getattr(self, "active_dialog", None)
        if dialog is None or not dialog.isVisible():
            self.open_save_sheet(result)

    def open_save_sheet(self, result) -> None:
        default = self.current_folder()
        for item_id in result.input_ids:
            record = self.store.index.get(item_id)
            if record is not None and "/" in record.rel_path and record.status == "ok":
                default = record.rel_path.rsplit("/", 1)[0]
                break
        sheet = SaveResultSheet(self.store, result, self.folder_choices(), default, self)
        sheet.saved.connect(self._after_save)
        sheet.discarded.connect(self.pending_watcher.check_now)
        self._open_sheet(sheet)

    def _after_save(self, record) -> None:
        self.pending_watcher.check_now()
        self.refresh_library()
        self.open_item(record.item_id)

    def show_item(self, item_id: str) -> None:
        self.viewer_area.setCurrentWidget(self.viewer)
        self.viewer.show_item(item_id)
        self.inspector.show_item(item_id)
        self._hand_item_to_open_tool(item_id)

    def _hand_item_to_open_tool(self, item_id: str) -> None:
        """An open tool follows the library selection, instead of showing a stale item."""

        if self.centre_tabs.indexOf(self.tool_pane) < 0:
            return
        screen = self.tool_pane.native_screen()
        if screen is None or not getattr(screen, "needs_item", True):
            return
        record = self.store.index.get(item_id)
        if record is None or record.status != "ok" or record.kind == "attachment":
            return
        if screen.item_id == item_id:
            return
        screen.set_item(item_id)

    def open_item(self, item_id: str) -> None:
        """Go to an item's folder, select it and show it."""
        record = self.store.index.get(item_id)
        if record is None:
            return
        if record.status == "trashed":
            folder = "smart:trash"
        else:
            folder = record.rel_path.rsplit("/", 1)[0] if "/" in record.rel_path else ""
        if folder:
            self.sidebar.select_key(folder)
        for row in range(self.item_list.proxy.rowCount()):
            index = self.item_list.proxy.index(row, 0)
            if self.item_list.proxy.data(index, ID_ROLE) == item_id:
                self.item_list.table.selectRow(row)
                break
        self.show_item(item_id)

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
        self.item_list.set_read_only(True)

    # -- showing folders ---------------------------------------------------

    def refresh_library(self) -> None:
        self.sidebar.refresh(
            self.store.folder_tree(),
            recent=len(self.store.recent()),
            starred=len(self.store.starred()),
            trash=len(self.store.trashed()),
            pending=self.pending_entries(),
            items=self.folder_items(),
        )
        if self.search_field.text().strip():
            self._on_search(self.search_field.text())  # a refresh keeps the search
        elif self._current_key and self._current_key in self.sidebar.keys():
            self.show_key(self._current_key)
        shown = self.viewer.current_item_id
        record = self.store.index.get(shown) if shown else None
        if record is not None and record.status != "missing":
            self.inspector.show_item(shown)

    def folder_items(self) -> dict[str, list]:
        """What each folder holds, so the repository can show it."""

        found: dict[str, list] = {}
        for key, _label in self.folder_choices():
            records = [record for record in self.store.items_in(key) if record.status != "missing"]
            if records:
                found[key] = records
        return found

    def pending_entries(self) -> list[tuple[str, str]]:
        """Unsaved tool results as (id, label) for the sidebar."""
        return [
            (result.result_id, f"{result.tool_title} · {result.file_name}")
            for result in list_pending(self.store.root)
        ]

    def _select_first_folder(self) -> None:
        for key in self.sidebar.keys():
            if not key.startswith(("smart:", "pending:")):
                self.sidebar.select_key(key)
                return
        # An empty library points to the one place that creates a project.
        self.item_list.show_records(
            [],
            title="Welcome to CloneOne",
            path=folder_label(""),
            empty_text="Create your first project with New project at the bottom of the sidebar.",
        )

    # -- settings and old projects -----------------------------------------

    def open_settings(self) -> None:
        dialog = SettingsDialog(load_settings(), parent=self)
        self._open_sheet(dialog, lambda: self.apply_settings(dialog.settings()))

    def apply_settings(self, settings: DesktopSettings, settings_path: Path | None = None) -> None:
        save_settings(settings, settings_path)
        if Path(settings.library_root) == self.store.root:
            return
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Information)
        box.setText(f"CloneOne will open the library at {settings.library_root}.")
        box.setInformativeText("Restart now? The current library stays where it is.")
        box.addButton("Later", QMessageBox.ButtonRole.RejectRole)
        box.restart_button = box.addButton("Restart now", QMessageBox.ButtonRole.AcceptRole)
        box.setWindowModality(Qt.WindowModality.WindowModal)
        box.finished.connect(
            lambda _code: self.restart_app() if box.clickedButton() is box.restart_button else None
        )
        self._open_sheet(box)

    def restart_app(self) -> None:
        from PySide6.QtCore import QProcess

        from cloneone.desktop.app import relaunch_command

        program, arguments = relaunch_command()
        application = QApplication.instance()
        application.aboutToQuit.connect(lambda: QProcess.startDetached(program, arguments))
        if self.close():
            application.quit()

    def offer_old_projects(
        self, projects: list, settings: DesktopSettings, settings_path: Path | None = None
    ) -> None:
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Question)
        box.setText("Copy your earlier CloneOne projects into this library?")
        folder = str(projects[0].parent).replace(str(Path.home()), "~", 1)
        box.setInformativeText(
            f"CloneOne found {len(projects)} project{'' if len(projects) == 1 else 's'} in "
            f"{folder}. They are copied; the originals stay where they are."
        )
        box.addButton("Not now", QMessageBox.ButtonRole.RejectRole)
        box.copy_button = box.addButton("Copy", QMessageBox.ButtonRole.AcceptRole)
        box.setWindowModality(Qt.WindowModality.WindowModal)

        def finished(_code) -> None:
            save_settings(replace(settings, offered_old_projects=True), settings_path)
            if box.clickedButton() is box.copy_button:
                copy_old_projects(self.store, projects)
                self.refresh_library()

        box.finished.connect(finished)
        self._open_sheet(box)

    def show_key(self, key: str) -> None:
        if key.startswith("pending:"):
            result = next(
                (r for r in list_pending(self.store.root) if f"pending:{r.result_id}" == key),
                None,
            )
            if result is not None:
                self.open_save_sheet(result)
            return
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
            empty_text = "Nothing here yet."
            disk = self.store.root / self.store.TRASH_DIR if trash else self.store.root
        else:
            title, path = key.rsplit("/", 1)[-1], folder_label(key)
            empty_text = None
            disk = self.store.root / key
        self.item_list.show_records(
            records, title=title, path=path, trash_mode=trash, empty_text=empty_text
        )
        self.inspector.show_folder(title, disk)
        self._update_status(len(records), title)

    def _on_search(self, text: str) -> None:
        if text.strip():
            records = self.store.search(text)
            self.item_list.show_records(
                records,
                title="Search results",
                path=f"Matches for “{text.strip()}” in the whole library",
                empty_text="No items match your search.",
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

    # -- sheets ------------------------------------------------------------

    def _open_sheet(self, dialog, on_accepted=None) -> None:
        self.active_dialog = dialog
        if on_accepted is not None:
            dialog.accepted.connect(on_accepted)
        dialog.open()

    def _tell(self, text: str) -> None:
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Information)
        box.setText(text)
        box.setWindowModality(Qt.WindowModality.WindowModal)
        self._open_sheet(box)

    def current_folder(self) -> str | None:
        key = self._current_key
        if key and not key.startswith(("smart:", "pending:")):
            return key
        return None

    def folder_choices(self) -> list[tuple[str, str]]:
        choices: list[tuple[str, str]] = []

        def walk(node: FolderNode) -> None:
            for child in node.children:
                choices.append((child.rel_path, folder_label(child.rel_path)))
                walk(child)

        walk(self.store.folder_tree())
        return choices

    def new_project(self) -> None:
        dialog = NewProjectDialog(self, lambda values: self.store.create_project(values.name))
        self._open_sheet(dialog, lambda: self._after_create(dialog.result_value))

    def new_folder(self) -> None:
        choices = self.folder_choices()
        if not choices:
            self._tell("Create a project first with New project at the bottom of the sidebar.")
            return
        dialog = NewFolderDialog(
            self,
            choices,
            self.current_folder(),
            lambda values: self.store.create_folder(values.folder, values.name),
        )
        self._open_sheet(dialog, lambda: self._after_create(dialog.result_value))

    def _after_create(self, rel_path: str | None) -> None:
        self.refresh_library()
        if rel_path:
            self.sidebar.select_key(rel_path)

    def new_sequence(self) -> None:
        choices = self.folder_choices()
        if not choices:
            self._tell("Create a project first with New project at the bottom of the sidebar.")
            return
        dialog = NewSequenceDialog(
            self,
            choices,
            self.current_folder(),
            lambda values: self.store.new_sequence(
                values.folder, values.name, values.text, topology=values.topology
            ),
        )
        self._open_sheet(dialog, lambda: self._after_new_item(dialog.result_value))

    def _after_new_item(self, record) -> None:
        self.refresh_library()
        if record is not None:
            self.open_item(record.item_id)

    def rename_item(self, item_id: str) -> None:
        record = self.store.index.get(item_id)
        if record is None or self.lock_state.read_only:
            return
        dialog = RenameDialog(
            self, record.name, lambda values: self.store.rename_item(item_id, values.name)
        )
        self._open_sheet(dialog, self.refresh_library)

    def import_files(self) -> None:
        folder = self.current_folder()
        if folder is None:
            self._tell("Select a project folder in the sidebar first, then choose Import.")
            return
        patterns = " ".join(f"*{ext}" for ext in SEQUENCE_EXTENSIONS + TRACE_EXTENSIONS)
        paths, _ = QFileDialog.getOpenFileNames(
            self,
            f"Import into {folder_label(folder)}",
            str(Path.home()),
            f"Sequence and trace files ({patterns});;All files (*)",
        )
        if paths:
            self.import_paths(paths, folder)

    def import_paths(self, paths: list, folder: str) -> None:
        if self.lock_state.read_only:
            return
        try:
            self.store.import_files([Path(path) for path in paths], folder)
        except (ValueError, FileNotFoundError, PermissionError) as exc:
            self._tell(f"CloneOne could not import those files: {exc}")
        self.refresh_library()

    def move_items(self, item_ids: list, folder: str) -> None:
        """Items dragged from the list onto a sidebar folder."""
        if not item_ids or self.lock_state.read_only:
            return
        try:
            self.store.move_items(item_ids, folder)
        except (KeyError, ValueError, OSError) as exc:
            self._tell(f"CloneOne could not move those items: {exc}")
        self.refresh_library()

    def _drop_on_current_folder(self, paths: list) -> None:
        folder = self.current_folder()
        if folder is None:
            self._tell("Select a project folder in the sidebar first, then drop the files there.")
            return
        self.import_paths(paths, folder)

    def empty_trash(self) -> None:
        count = len(self.store.trashed())
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setText("Delete everything in Trash permanently?")
        box.setInformativeText(
            f"{count} item{'' if count == 1 else 's'} will be deleted. This cannot be undone."
        )
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.button_for_empty = box.addButton("Empty Trash", QMessageBox.ButtonRole.DestructiveRole)
        box.setWindowModality(Qt.WindowModality.WindowModal)

        def finished(_result) -> None:
            if box.clickedButton() is box.button_for_empty:
                self.store.empty_trash()
                self.refresh_library()

        box.finished.connect(finished)
        self._open_sheet(box)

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
