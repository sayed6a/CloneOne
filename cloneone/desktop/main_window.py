"""The CloneOne for Mac main window. Every action has exactly one place (spec §6)."""

from __future__ import annotations

import shutil
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

from PySide6.QtCore import QPoint, QSize, Qt, QTimer, Signal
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
    QTabWidget,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from cloneone import __version__
from cloneone.desktop import host
from cloneone.desktop.dialogs import (
    NewFolderDialog,
    NewProjectDialog,
    NewSequenceDialog,
    RenameDialog,
)
from cloneone.desktop.icons import icon
from cloneone.desktop.inspector import Inspector
from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS, TRACE_EXTENSIONS
from cloneone.desktop.library_store import FolderNode, LibraryStore, folder_label
from cloneone.desktop.library_watcher import LibraryWatcher
from cloneone.desktop.lock import LockState
from cloneone.desktop.old_projects import copy_old_projects
from cloneone.desktop.paths import DesktopSettings, load_settings, save_settings
from cloneone.desktop.pending_watcher import PendingWatcher
from cloneone.desktop.save_sheet import SaveResultSheet
from cloneone.desktop.search_results import SearchResults
from cloneone.desktop.settings_dialog import SettingsDialog
from cloneone.desktop.sidebar import SidebarView
from cloneone.desktop.theme import COLOURS, stylesheet
from cloneone.desktop.tool_catalog import TOOL_SECTIONS
from cloneone.desktop.tool_menu import ToolMenu
from cloneone.desktop.tool_pane import ToolPane
from cloneone.desktop.trial_view import TrialButton, TrialKeyDialog
from cloneone.desktop.viewer import ViewerTabs
from cloneone.desktop_bridge import list_pending

# Primer3 travels with both apps. It was left out of the Mac app from the time
# CloneOne was not GPL-licensed; CloneOne is GPL-3.0-or-later now and Primer3
# grants version 2 or later, so both bundles carry it. This is stated flatly
# rather than asked of `extras` at import time because both build scripts
# refuse to build without Primer3 (check_primer3), so there is no build in
# which the sentence could be wrong -- and asking at import time would depend
# on whether `extras.enable()` had run yet.
PRIMER3_SENTENCE = "Primer3 is included, under the GNU GPL v2 or later."

# What the app says about itself: who holds the rights, what it may be used
# for, and the software it is built on. A tool that designs experiments has to
# be plain that its output is a calculation, not a result.
ABOUT_TEXT = (
    f"Molecular sequence design, cloning and verification for {host.THIS_COMPUTER}.<br><br>"
    "Copyright © 2026 Sayed Abdullah. CloneOne is free software under the GNU General "
    "Public License, version 3 or later, and comes with no warranty.<br><br>"
    "<b>For research use.</b> CloneOne's output is calculated from the sequence you give it. "
    "It is not a diagnostic, clinical or medical device, it establishes neither expression nor "
    "function, and every design it produces is to be confirmed at the bench before it is "
    "relied on.<br><br>"
    "<b>Built on other people's work.</b> Qt for Python (PySide6) under the GNU LGPL v3, "
    "Biopython, NumPy, Pillow, ReportLab, XlsxWriter and others; restriction-enzyme data comes "
    "from Biopython's REBASE-derived registry. "
    + PRIMER3_SENTENCE
    + " Each component keeps its own licence. The texts CloneOne passes on, and the full "
    "list of components, are in Help ▸ Licences.<br><br>"
    f"Your sequences stay in your library folder on {host.THIS_COMPUTER}. "
    "CloneOne sends nothing anywhere "
    "unless you ask it to look up an organism name."
)

TOOL_PANE_WIDTH = 480
# A tool asking for its construct to be opened in the plasmid workbench. It is
# not a tool of its own, so it is not in the catalogue: the construct travels
# here as the record itself, which is what a drafted construct has.
WORKBENCH_ROUTE = "plasmid-workbench"
# What each of the three panes may be shrunk to. They are kept small enough
# that the three of them always fit a window, rather than forcing one wider
# than the screen.
MIN_SIDEBAR_WIDTH = 180
# The repository's own width, which does not change. It is set again once
# the toolbar is laid out, to end where the toolbar's first dotted line does.
SIDEBAR_WIDTH = 280
MAX_SIDEBAR_WIDTH = 460
MIN_CENTRE_WIDTH = 320
MIN_SIDE_PANEL_WIDTH = 300
# The bars between the panes, wide enough to take hold of.
HANDLE_WIDTH = 10

SMART_TITLES = {
    "smart:trash": ("Trash", "Deleted items wait here until you empty the Trash"),
}


class MainWindow(QMainWindow):
    toolRequested = Signal(object)
    settingsRequested = Signal()

    def __init__(self, store: LibraryStore, *, lock_state: LockState, trial=None):
        self._quit_confirmed = False
        super().__init__()
        self.store = store
        self.lock_state = lock_state
        # The trial (cloneone.licensing.trial.Trial), or None for no trial at all.
        self.trial = trial
        self.trial_status = None
        self.toolbar_actions: dict[str, QAction] = {}
        self.group_menus: dict[str, ToolMenu] = {}
        self._current_key: str | None = None
        self._current_title = ""
        self._selected_item_id: str | None = None
        self._read_only_actions = False
        self.setWindowTitle("CloneOne")
        self.resize(*self._opening_size())
        self.setStyleSheet(stylesheet())
        self._build_toolbar()
        self._build_menus()
        self._build_central()
        self._build_status_bar()
        self._connect()
        self._apply_read_only()
        self._start_trial()
        self.refresh_library()
        self._select_first_folder()
        QTimer.singleShot(0, self.align_library_to_toolbar)

    # -- building ----------------------------------------------------------

    def _build_toolbar(self) -> None:
        toolbar = QToolBar("CloneOne")
        toolbar.setObjectName("mainToolbar")
        toolbar.setMovable(False)
        # The toolbar is the way into every tool, so it is not something to
        # put away. Qt offers its own right-click menu with one entry — the
        # toolbar's name — that hides it, and once it is hidden there is
        # nothing left to right-click to bring it back. Both the menu and
        # the action behind it are refused here; createPopupMenu below
        # refuses the window's copy of the same menu.
        toolbar.setContextMenuPolicy(Qt.ContextMenuPolicy.PreventContextMenu)
        toolbar.toggleViewAction().setEnabled(False)
        toolbar.toggleViewAction().setVisible(False)
        toolbar.setIconSize(QSize(20, 20))
        toolbar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
        self.addToolBar(toolbar)
        self.toolbar = toolbar
        # Six sections, each a run of buttons, parted by a dotted line: the
        # file actions, sequence work, cloning, analysis, advanced methods,
        # and what explains them.
        self._build_file_button(toolbar)
        for key, label in (("new_sequence", "Paste sequence"), ("new_folder", "New folder")):
            action = QAction(icon(key), label, self)
            toolbar.addAction(action)
            self.toolbar_actions[key] = action
        # The repository ends where this line is, so the two agree.
        self.library_edge = self._dotted_separator(toolbar)
        for index, section in enumerate(TOOL_SECTIONS):
            for group in section.groups:
                self._build_group_button(toolbar, group)
            if section.key == "help":
                self._build_help_button(toolbar)
            if index < len(TOOL_SECTIONS) - 1:
                self._dotted_separator(toolbar)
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

    def _dotted_separator(self, toolbar: QToolBar) -> QWidget:
        line = QWidget()
        line.setObjectName("toolbarDivider")
        line.setFixedWidth(13)
        line.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Expanding)
        toolbar.addWidget(line)
        return line

    def _build_file_button(self, toolbar: QToolBar) -> None:
        """Everything that is done to the project itself, under one button."""

        action = QAction(icon("file"), "File", self)
        menu = QMenu("File", self)
        for key, label in (
            ("new_project", "New project…"),
            ("import", "Import sequence files…"),
            ("save_project", "Save project"),
            ("export", "Export…"),
            (None, None),
            ("quit", "Quit CloneOne"),
        ):
            if key is None:
                menu.addSeparator()
                continue
            item = menu.addAction(label)
            self.toolbar_actions[key] = item
        action.setMenu(menu)
        toolbar.addAction(action)
        button = toolbar.widgetForAction(action)
        if isinstance(button, QToolButton):
            button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.toolbar_actions["file"] = action
        self.file_menu = menu

    def _build_help_button(self, toolbar: QToolBar) -> None:
        """What the window's Help menu offers, on the toolbar beside Guides."""

        action = QAction(icon("help"), "Help", self)
        menu = QMenu("Help", self)
        menu.addAction("About CloneOne").triggered.connect(self._show_about)
        menu.addAction("Licences…").triggered.connect(self.show_licences)
        menu.addAction("Settings…").triggered.connect(self.settingsRequested.emit)
        action.setMenu(menu)
        toolbar.addAction(action)
        button = toolbar.widgetForAction(action)
        if isinstance(button, QToolButton):
            button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.toolbar_actions["help"] = action

    def _build_group_button(self, toolbar: QToolBar, group) -> None:
        """One button. A group of one tool opens it; a group of several
        opens the panel that lists them, which expands where it stands
        rather than sideways into further menus."""

        action = QAction(icon(group.key), group.label, self)
        single = len(group.entries) == 1 and not group.entries[0].is_menu
        if single:
            entry = group.entries[0]
            action.setToolTip(entry.label)
            action.triggered.connect(lambda _checked=False, e=entry: self.toolRequested.emit(e))
        else:
            panel = ToolMenu(group, self)
            panel.toolChosen.connect(self._tool_chosen)
            self.group_menus[group.key] = panel
            action.triggered.connect(lambda _checked=False, k=group.key: self.open_group(k))
        toolbar.addAction(action)
        self.toolbar_actions[group.key] = action

    def group_menu(self, key: str):
        """The expanding panel a toolbar group opens, or None for a single tool."""

        return self.group_menus.get(key)

    def open_group(self, key: str) -> None:
        """Show a group's panel under its button."""

        panel = self.group_menus.get(key)
        if panel is None:
            return
        button = self.toolbar.widgetForAction(self.toolbar_actions[key])
        panel.open_under(button if button is not None else self.toolbar)

    def _tool_chosen(self, entry, method: str) -> None:
        if method:
            # A cloning tool is opened on a strategy, never without one.
            self.open_tool(entry, method)
            return
        self.toolRequested.emit(entry)

    def createPopupMenu(self):
        """No menu. Qt offers one here that hides the toolbar for good."""

        return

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
        licences = help_menu.addAction("Licences…")
        licences.triggered.connect(self.show_licences)
        self.licences_action = licences
        settings = help_menu.addAction("Settings…")
        settings.setMenuRole(QAction.MenuRole.PreferencesRole)
        settings.setShortcut(QKeySequence.StandardKey.Preferences)
        settings.triggered.connect(self.settingsRequested.emit)
        self.settings_action = settings
        if self.trial is not None:
            trial_key = help_menu.addAction("Trial Key…")
            trial_key.triggered.connect(self.show_trial_dialog)
            self.trial_key_action = trial_key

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

        # Two panes: the repository on the left, and the work on the right.
        # Nothing is open in the middle until something is opened — a sequence
        # from the repository, or a tool — and each one is its own tab, which
        # stays until it is closed.
        self.centre_tabs = QTabWidget()
        self.centre_tabs.setDocumentMode(True)
        self.centre_tabs.setTabsClosable(True)
        self.centre_tabs.setMovable(True)
        # With several tools open the tabs must stay readable and reachable.
        # Each keeps its own width and the bar scrolls; the macOS style
        # prefers to hide the arrows and squeeze instead, so both are asked
        # for here rather than left to the style. Eliding is deliberately not
        # set: it makes the names fit by cutting them down to "Des…", and
        # then there is nothing to scroll and nothing to read.
        self.centre_tabs.tabBar().setUsesScrollButtons(True)
        self.centre_tabs.tabBar().setExpanding(False)
        self.centre_tabs.tabCloseRequested.connect(self._close_centre_tab)
        self.centre_tabs.setMinimumWidth(MIN_CENTRE_WIDTH)
        self.empty_centre = QLabel(
            "Nothing is open.\n\nChoose a sequence in the repository to view it, "
            "or a tool from the toolbar to work on one."
        )
        self.empty_centre.setObjectName("muted")
        self.empty_centre.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.centre_area = QStackedWidget()
        self.centre_area.addWidget(self.empty_centre)
        self.centre_area.addWidget(self.centre_tabs)
        self._item_tabs: dict[str, QWidget] = {}
        self._tool_panes: dict[str, ToolPane] = {}

        # The repository keeps its width. It is a fixed list of names, not a
        # pane to be dragged about, and a bar that could be dragged was one
        # more thing that could be left in a state nobody wanted.
        self.sidebar.setFixedWidth(SIDEBAR_WIDTH)
        # Hidden, the repository leaves a narrow strip to bring it back with.
        self.show_library_button = QToolButton()
        self.show_library_button.setObjectName("showLibrary")
        self.show_library_button.setText("»")
        self.show_library_button.setToolTip("Show the repository")
        self.show_library_button.setAccessibleName("Show the repository")
        self.show_library_button.clicked.connect(self.show_library)
        self.library_strip = QWidget()
        self.library_strip.setObjectName("libraryStrip")
        self.library_strip.setFixedWidth(22)
        strip_layout = QVBoxLayout(self.library_strip)
        strip_layout.setContentsMargins(2, 6, 2, 6)
        strip_layout.addWidget(self.show_library_button)
        strip_layout.addStretch(1)
        self.library_strip.hide()
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        self.splitter.addWidget(self.sidebar)
        self.splitter.addWidget(self.library_strip)
        self.splitter.addWidget(self.centre_area)
        self.splitter.setStretchFactor(2, 1)
        self.splitter.setHandleWidth(1)
        self.splitter.setChildrenCollapsible(False)
        for index in (1, 2):
            self.splitter.handle(index).setEnabled(False)
        self.splitter.setSizes([SIDEBAR_WIDTH, 0, 1120])
        layout.addWidget(self.splitter, 1)
        self.setCentralWidget(central)

    def _show_centre(self) -> None:
        """The tabs when something is open, the hint when nothing is."""

        has_tabs = self.centre_tabs.count() > 0
        self.centre_area.setCurrentWidget(self.centre_tabs if has_tabs else self.empty_centre)

    def _build_status_bar(self) -> None:
        bar = self.statusBar()
        bar.setSizeGripEnabled(False)
        self._count_label = QLabel("")
        bar.addWidget(self._count_label)
        bar.addWidget(QLabel("Every change is saved to disk automatically"))
        self._path_label = QLabel(str(self.store.root).replace(str(_home()), "~", 1))
        bar.addPermanentWidget(self._path_label)
        if self.trial is not None:
            self.trial_button = TrialButton()
            self.trial_button.clicked.connect(self.show_trial_dialog)
            bar.addPermanentWidget(self.trial_button)

    def _connect(self) -> None:
        self.sidebar.selectionChanged.connect(self.show_key)
        self.search_field.textChanged.connect(self._on_search)
        # The matches drop down from the box they were typed into, so the
        # arrow keys and Return have to reach the list without the typing
        # leaving the box.
        self.search_results = SearchResults(self)
        self.search_results.chosen.connect(self._open_search_result)
        self.search_field.installEventFilter(self)
        self.sidebar.filesDropped.connect(self.import_paths)
        self.sidebar.itemsDropped.connect(self.move_items)
        self.sidebar.hideRequested.connect(self.hide_library)
        self.toolbar_actions["new_project"].triggered.connect(self.new_project)
        self.toolbar_actions["save_project"].triggered.connect(self.save_project)
        self.toolbar_actions["export"].triggered.connect(self.export_selection)
        self.toolbar_actions["quit"].triggered.connect(self.close)
        self.toolbar_actions["import"].triggered.connect(self.import_files)
        self.toolbar_actions["new_sequence"].triggered.connect(self.new_sequence)
        self.toolbar_actions["new_folder"].triggered.connect(self.new_folder)
        self.watcher = LibraryWatcher(self.store, self)
        self.watcher.changed.connect(self._on_library_checked)
        self.watcher.failed.connect(self._on_library_check_failed)
        self.settingsRequested.connect(self.open_settings)
        self.toolRequested.connect(self.open_tool)
        self.sidebar.itemSelected.connect(self.show_item)
        self.sidebar.itemActivated.connect(self.open_item_tab)
        self.sidebar.itemAction.connect(self._on_item_action)
        self.sidebar.folderAction.connect(self._on_folder_action)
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
            # A Mac can sleep for weeks; the countdown is brought up to date on waking.
            self.refresh_trial_display()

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
        for details in self.findChildren(Inspector):
            details.save_notes()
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
        """Open a tool in its own tab, on the item the repository has selected.

        Every tool keeps its own tab: opening a second one does not take the
        first one's place, and an analysis stays until it is closed.
        """

        if not self.tools_allowed():
            self._explain_tools_locked()
            return
        # A tool opens empty: the sequence it works on is loaded in the tool,
        # so what the repository has selected never decides what it runs on.
        pane = self._tool_panes.get(entry.route)
        if pane is None:
            pane = ToolPane(library_root=self.store.root, store=self.store)
            pane.closed.connect(lambda route=entry.route: self.close_tool(route))
            pane.fullWidthToggled.connect(self._set_full_width)
            pane.resultSaved.connect(self._on_native_result)
            pane.handoffRequested.connect(self._on_tool_handoff)
            self._tool_panes[entry.route] = pane
            # The newest goes on the left, where it is looked for.
            self.centre_tabs.insertTab(0, pane, entry.label)
            self._show_centre()
        self.centre_tabs.setCurrentWidget(pane)
        pane.open_tool(entry, None)
        screen = pane.native_screen()
        if method and screen is not None and hasattr(screen, "set_cloning_method"):
            screen.set_cloning_method(method)

    def current_tool_pane(self):
        """The tool pane on show, or None when the tab in front is not a tool."""

        widget = self.centre_tabs.currentWidget()
        return widget if widget in self._tool_panes.values() else None

    @property
    def tool_pane(self):
        """The tool in front, or the last one opened: what the window acts on."""

        pane = self.current_tool_pane()
        if pane is not None:
            return pane
        return next(reversed(list(self._tool_panes.values())), None)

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

        if route == WORKBENCH_ROUTE:
            document = payload.get("document") if isinstance(payload, dict) else None
            if document is not None:
                self.open_workbench(document, str(payload.get("label") or ""))
            return
        self.open_tool(entry_for_route(route))
        document = payload.get("document") if isinstance(payload, dict) else None
        if document is None:
            return
        # A drafted construct has no library item yet, so it travels itself.
        pane = self._tool_panes.get(route)
        screen = pane.native_screen() if pane is not None else None
        if screen is None or screen.route != route:
            return
        screen.set_document(
            document,
            label=str(payload.get("label") or ""),
            input_ids=payload.get("input_ids") or [],
        )

    def close_tool(self, route: str = "") -> None:
        """Close one tool's tab, or the one in front when none is named."""

        self._set_full_width(False)
        pane = self._tool_panes.get(route) if route else self.current_tool_pane()
        if pane is None:
            return
        for key, open_pane in list(self._tool_panes.items()):
            if open_pane is pane:
                del self._tool_panes[key]
        index = self.centre_tabs.indexOf(pane)
        if index >= 0:
            self.centre_tabs.removeTab(index)
        pane.setParent(None)
        pane.deleteLater()
        self._show_centre()

    # -- an item in its own tab --------------------------------------------

    def open_item_tab(self, item_id: str) -> None:
        """Open what the repository holds in its own tab.

        A sequence opens in the two-view sequence window; a trace or an
        attachment opens in the viewer that can show it. Either way the tab
        also carries the item's own details, where its tags and notes are.
        """

        from cloneone.desktop import item_reader
        from cloneone.desktop.sequence_window import SequenceWindow

        record = self.store.index.get(item_id)
        if record is None or record.status != "ok":
            return
        existing = self._item_tabs.get(item_id)
        if existing is not None:
            self.centre_tabs.setCurrentWidget(existing)
            return
        document = None
        if record.kind == "sequence":
            content = item_reader.read_item(self.store.item_path(record.rel_path))
            document = content.documents[0] if content.documents else None
            if document is None:
                self.show_problem(content.error or "CloneOne found no sequence in that file.")
                return
        if document is not None:
            window = SequenceWindow(document, record.name)
            window.saveRequested.connect(
                lambda output, ids=[item_id]: self._keep_sequence_output(output, ids)
            )
            tabs = window.tabs
        else:
            window = ViewerTabs(self.store)
            window.show_item(item_id)
            tabs = window.tabs
        details = Inspector(self.store)
        details.itemLinkActivated.connect(self.open_item)
        details.show_item(item_id)
        tabs.addTab(details, "Details")
        self._item_tabs[item_id] = window
        self.centre_tabs.insertTab(0, window, record.name)
        self.centre_tabs.setCurrentIndex(0)
        self._show_centre()

    def open_workbench(self, document, name: str = "") -> None:
        """Open a construct in the plasmid workbench, in its own tab.

        A construct that has no library item yet — one a cloning tool has just
        drafted — travels here as the record itself, so the same editor serves
        a saved plasmid and a drafted one. Saving it writes a new record, which
        is the Save sheet's own business, not this window's.
        """

        from cloneone.desktop.workbench import PlasmidWorkbench

        label = name or getattr(document, "name", "") or "Construct"
        workbench = PlasmidWorkbench(document, show_feature_panel=False, name=label)
        workbench.saveRequested.connect(
            lambda edited, title=label: self._keep_edited_construct(edited, title)
        )
        self.centre_tabs.insertTab(0, workbench, f"{label} \u2014 workbench")
        self.centre_tabs.setCurrentIndex(0)
        self._show_centre()

    def _keep_edited_construct(self, document, title: str) -> None:
        """An edited construct from the workbench, on its way to the Save sheet."""

        from cloneone.desktop.tools.screen import ToolOutput
        from cloneone.services.export_branding import safe_export_stem
        from cloneone.services.plasmid_mapping import genbank_export

        stem = safe_export_stem(title or document.name, fallback="construct")
        try:
            text = genbank_export(document, document.features, topology=document.topology)
            suffix = "gb"
        except (TypeError, ValueError):
            text = f">{document.name} edited in CloneOne\n{document.sequence}\n"
            suffix = "fasta"
        self._keep_sequence_output(
            ToolOutput(
                data=text.encode("utf-8"),
                file_name=f"{stem}_edited.{suffix}",
                mime="text/plain",
            ),
            [],
        )

    def item_details(self, item_id: str):
        """The Details view of an open item tab, or None when it is not open."""

        window = self._item_tabs.get(item_id)
        if window is None:
            return None
        tabs = window.tabs
        for index in range(tabs.count()):
            if tabs.tabText(index) == "Details":
                return tabs.widget(index)
        return None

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
        if widget in self._tool_panes.values():
            self.close_tool(next(k for k, v in self._tool_panes.items() if v is widget))
            return
        for item_id, window in list(self._item_tabs.items()):
            if window is widget:
                del self._item_tabs[item_id]
        self.centre_tabs.removeTab(index)
        widget.deleteLater()
        self._show_centre()

    def _set_full_width(self, on: bool) -> None:
        self.sidebar.setVisible(not on)
        pane = self.tool_pane
        if pane is None:
            return
        button = pane.full_width_button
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
        # A sequence is offered the sequence side, a map or a table the
        # annotation side; the folder it came from decides which project.
        wanted = self.store.library_for_file(result.file_name)
        folders = [
            (key, label)
            for key, label in self.folder_choices()
            if self.store.library_of(key) == wanted
        ]
        if default and self.store.library_of(default) != wanted:
            default = self.store.other_side(default)
        sheet = SaveResultSheet(self.store, result, folders or self.folder_choices(), default, self)
        sheet.saved.connect(self._after_save)
        sheet.discarded.connect(self.pending_watcher.check_now)
        self._open_sheet(sheet)

    def _after_save(self, record) -> None:
        """Saved, selected and found — but not opened over what is in front.

        Opening the file took the window away from the tool that had just
        made it, which is rarely where someone wants to be next: the usual
        next step is to run the tool again, or save another of its results.
        The file is selected in the repository, and the status bar says
        where it went, so opening it is one click when it is wanted.
        """

        self.pending_watcher.check_now()
        self.refresh_library()
        self.sidebar.select_key(f"item:{record.item_id}")
        self.show_item(record.item_id)
        folder = record.rel_path.rsplit("/", 1)[0] if "/" in record.rel_path else ""
        where = f" in {folder}" if folder else ""
        self.statusBar().showMessage(f"Saved {record.name}{where}", 6000)

    def show_item(self, item_id: str) -> None:
        """Remember what is selected, and hand it to the tool on show."""

        self._selected_item_id = item_id

    def open_item(self, item_id: str) -> None:
        """Select an item in the repository and open it in its own tab."""

        record = self.store.index.get(item_id)
        if record is None:
            return
        self.sidebar.select_key(f"item:{item_id}")
        self.show_item(item_id)
        if record.status == "ok":
            self.open_item_tab(item_id)

    def _apply_read_only(self) -> None:
        if not self.lock_state.read_only:
            return
        self.read_only_banner.setText(
            f"This library is open read-only because {self.lock_state.holder} has it open. "
            "Changes are switched off until they close it."
        )
        self.read_only_banner.show()
        for key in ("import", "new_sequence", "new_folder", "new_project", "save_project"):
            self.toolbar_actions[key].setEnabled(False)
        self._read_only_actions = True
        self.sidebar.set_read_only(True)

    # -- the trial ---------------------------------------------------------

    # How often the trial is checked against its records while the app is open,
    # and the time it has reached written down.
    TRIAL_CHECK_MS = 10 * 60 * 1000

    def _start_trial(self) -> None:
        if self.trial is None:
            return
        self.check_trial()
        self._trial_timer = QTimer(self)
        self._trial_timer.setInterval(self.TRIAL_CHECK_MS)
        self._trial_timer.timeout.connect(self.check_trial)
        self._trial_timer.start()

    def check_trial(self) -> None:
        """Ask the trial where it stands, note the time reached, and show the answer."""
        if self.trial is None:
            return
        self._show_trial(self.trial.status())
        self.trial.touch()

    def refresh_trial_display(self) -> None:
        """Bring the countdown up to date from what is known, checking again once it ends."""
        if self.trial is None or self.trial_status is None:
            return
        later = self.trial_status.as_of(self.trial.now())
        if later is None:
            self.check_trial()
        else:
            self._show_trial(later)

    def _show_trial(self, status) -> None:
        self.trial_status = status
        self.trial_button.show_status(status)

    def tools_allowed(self) -> bool:
        if self.trial is None:
            return True
        self.refresh_trial_display()
        return self.trial_status is not None and self.trial_status.tools_allowed

    def show_trial_dialog(self, key_text: str = "") -> TrialKeyDialog | None:
        """The key dialog; given ``key_text``, it is filled in and tried at once."""
        if self.trial is None:
            return None
        dialog = getattr(self, "active_dialog", None)
        # A key file can arrive while the dialog is already open: it fills that one in.
        if not (isinstance(dialog, TrialKeyDialog) and dialog.isVisible()):
            dialog = TrialKeyDialog(self.trial, parent=self)
            dialog.setWindowModality(Qt.WindowModality.WindowModal)
            self._open_sheet(dialog, self._key_accepted)
        if key_text:
            dialog.key_field.setPlainText(key_text)
            dialog.use_key()
        return dialog

    def _key_accepted(self) -> None:
        self.check_trial()
        message = self.trial_status.message if self.trial_status is not None else ""
        self._tell(f"Trial key accepted. {message}".strip())

    def open_key_file(self, path) -> None:
        """A trial key file double-clicked in the file manager."""
        if self.trial is None:
            return
        self.raise_()
        self.activateWindow()
        try:
            text = Path(path).read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            self._tell(f"The trial key file could not be read: {exc.strerror or exc}.")
            return
        self.show_trial_dialog(text)

    def _explain_tools_locked(self) -> None:
        status = self.trial_status
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Information)
        box.setText("The tools need an active CloneOne trial key.")
        box.setInformativeText(
            (status.message if status is not None and status.message else "")
            + "\n\nYour library is untouched: you can still open, view and export everything."
        )
        box.key_button = box.addButton("Enter Trial Key…", QMessageBox.ButtonRole.AcceptRole)
        box.addButton(QMessageBox.StandardButton.Close)
        box.setWindowModality(Qt.WindowModality.WindowModal)

        def finished(_code) -> None:
            if box.clickedButton() is box.key_button:
                self.show_trial_dialog()

        box.finished.connect(finished)
        self._open_sheet(box)

    # -- showing folders ---------------------------------------------------

    def refresh_library(self) -> None:
        self.sidebar.refresh(
            self.store.folder_tree(),
            trash=len(self.store.trashed()),
            pending=self.pending_entries(),
            items=self.folder_items(),
        )
        if self.search_field.text().strip():
            self._on_search(self.search_field.text())  # a refresh keeps the search
        elif self._current_key and self._current_key in list(self.sidebar.keys()):
            self.show_key(self._current_key)

    def folder_items(self) -> dict[str, list]:
        """What each folder and each smart folder holds, for the repository."""

        found: dict[str, list] = {}
        for key, _label in self.folder_choices():
            records = [record for record in self.store.items_in(key) if record.status != "missing"]
            if records:
                found[key] = records
        for key, records in (("smart:trash", self.store.trashed()),):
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
            # A library itself holds nothing: the first project in it does.
            if key.startswith(("smart:", "pending:")) or self.store.is_library(key):
                continue
            self.sidebar.select_key(key)
            return
        # An empty library points to the one place that creates a project.
        self._update_status(0, "Welcome to CloneOne")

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
            # Choosing a folder is the end of a search: the box empties and
            # the matches that dropped out of it close with it.
            self.search_field.blockSignals(True)
            self.search_field.clear()
            self.search_field.blockSignals(False)
            self.search_results.hide()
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
        title = SMART_TITLES[key][0] if key in SMART_TITLES else key.rsplit("/", 1)[-1]
        self._update_status(len(records), title)

    def _on_search(self, text: str) -> None:
        """What matches drops down from the search box.

        The matches used to be added to the end of the repository tree,
        under the Trash, which the tree did not scroll to: a search could
        find something and leave it out of sight. The repository is left
        as it is and the results are shown where they were asked for.
        """

        if not text.strip():
            self.search_results.hide()
            if self._current_key:
                self._update_status(len(self.store.items_in(self._current_key)), self._current_key)
            return
        records = self.store.search(text)
        self.search_results.show_for(records, self.search_field)
        self._update_status(len(records), "search results")

    def _open_search_result(self, item_id: str) -> None:
        """A match that was clicked or chosen with Return."""

        self.search_field.clear()
        self.open_item(item_id)

    def eventFilter(self, watched, event):
        """Drive the results list from the search box's own keystrokes."""

        from PySide6.QtCore import QEvent

        if (
            watched is self.search_field
            and event.type() == QEvent.Type.KeyPress
            and self.search_results.is_open()
        ):
            key = event.key()
            if key == Qt.Key.Key_Down:
                self.search_results.step(1)
                return True
            if key == Qt.Key.Key_Up:
                self.search_results.step(-1)
                return True
            if key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                return self.search_results.activate()
            if key == Qt.Key.Key_Escape:
                self.search_results.hide()
                return True
        return super().eventFilter(watched, event)

    def _update_status(self, count: int, title: str) -> None:
        self._current_title = title
        self._count_label.setText(f"{count} item{'' if count == 1 else 's'} in {title}")

    def status_text(self) -> str:
        return self._count_label.text()

    # -- item actions ------------------------------------------------------

    def _on_item_action(self, what: str, item_id: str) -> None:
        """Carry out what the repository's menu asked for."""

        record = self.store.index.get(item_id)
        if record is None:
            return
        if self._read_only_actions and what not in {"view", "download"}:
            return
        if what == "view":
            self.open_item_tab(item_id)
        elif what == "download":
            self.download_item(item_id)
        elif what == "rename":
            self.rename_item(item_id)
        elif what == "duplicate":
            self._duplicate(item_id)
        elif what == "put_back":
            self._put_back([item_id])
        elif what == "delete":
            self._delete_item(record)

    def _on_folder_action(self, what: str, key: str) -> None:
        if what == "finder":
            folder = self.store.root / ("" if key.startswith("smart:") else key)
            host.open_folder(folder, run=subprocess.run)
            return
        if self._read_only_actions:
            return
        if what == "empty_trash":
            self.empty_trash()
        elif what == "new_folder":
            self.sidebar.select_key(key)
            self.new_folder()
        elif what == "rename":
            self.rename_folder(key)
        elif what == "duplicate":
            self._duplicate_folder(key)
        elif what == "trash":
            self._trash_folder(key)

    def rename_folder(self, key: str) -> None:
        """Rename a project or folder, keeping everything inside it."""

        current = key.rsplit("/", 1)[-1]
        renamed: list[str] = []
        dialog = RenameDialog(
            self,
            current,
            lambda values: renamed.append(self.store.rename_folder(key, values.name)),
        )
        self._open_sheet(
            dialog,
            lambda: self.sidebar.select_key(renamed[0]) if renamed else None,
        )

    def _duplicate_folder(self, key: str) -> None:
        try:
            copy = self.store.duplicate_folder(key)
        except (ValueError, OSError) as exc:
            self.show_problem(str(exc))
            return
        self.refresh_library()
        self.sidebar.select_key(copy)

    def _trash_folder(self, key: str) -> None:
        """Move a folder's contents to Trash, after saying how much that is."""

        name = key.rsplit("/", 1)[-1]
        count = len(self.store.items_under(key))
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setText(f"Move {name} to Trash?")
        box.setInformativeText(
            f"{count} item{'' if count == 1 else 's'} go to Trash, where each can be restored "
            "to this folder. The folder itself is removed."
            if count
            else "The folder is empty, and is removed."
        )
        box.addButton("Keep", QMessageBox.ButtonRole.RejectRole)
        box.trash_button = box.addButton("Move to Trash", QMessageBox.ButtonRole.DestructiveRole)
        box.setWindowModality(Qt.WindowModality.WindowModal)

        def finished(_code) -> None:
            if box.clickedButton() is not box.trash_button:
                return
            try:
                self.store.trash_folder(key)
            except (ValueError, OSError) as exc:
                self.show_problem(str(exc))
                return
            self.refresh_library()

        box.finished.connect(finished)
        self._open_sheet(box)

    def _delete_item(self, record) -> None:
        """Trash an item, or — if it is already in the trash — delete the file."""

        if record.status == "trashed":
            box = QMessageBox(self)
            box.setIcon(QMessageBox.Icon.Warning)
            box.setText(f"Delete {record.name} for good?")
            box.setInformativeText(
                f"The file is removed from {host.THIS_COMPUTER}. This cannot be undone."
            )
            box.addButton("Keep", QMessageBox.ButtonRole.RejectRole)
            box.delete_button = box.addButton("Delete", QMessageBox.ButtonRole.DestructiveRole)
            box.setWindowModality(Qt.WindowModality.WindowModal)

            def finished(_code) -> None:
                if box.clickedButton() is box.delete_button:
                    self.store.item_path(record.rel_path).unlink(missing_ok=True)
                    self.store.scan()
                    self.refresh_library()

            box.finished.connect(finished)
            self._open_sheet(box)
            return
        self._trash([record.item_id])

    def download_item(self, item_id: str) -> None:
        """Save a copy outside the library: the sequence itself, or the file.

        A sequence is written as FASTA, which is what another program will
        read; anything else — a drawing, a trace, an attachment — is copied
        as it stands.
        """

        record = self.store.index.get(item_id)
        if record is None or record.status == "missing":
            return
        source = self.store.item_path(record.rel_path)
        suggested = record.name
        if record.kind == "sequence":
            suggested = f"{record.name}.fasta"
        elif source.suffix:
            suggested = f"{record.name}{source.suffix}"
        target, _filter = QFileDialog.getSaveFileName(
            self, "Download", str(Path.home() / suggested)
        )
        if not target:
            return
        written = Path(target)
        if record.kind == "sequence" and written.suffix.lower() in {".fasta", ".fa", ".fna", ""}:
            from cloneone.desktop import item_reader

            content = item_reader.read_item(source)
            if content.documents:
                document = content.documents[0]
                written.write_text(f">{record.name}\n{document.sequence}\n", encoding="utf-8")
                return
        shutil.copy2(source, written)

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

    def save_project(self) -> None:
        """Make sure everything is on disk, and say so.

        CloneOne writes every change as it is made; this re-reads the library
        from disk so that what the window shows is what the disk holds.
        """

        self.store.scan()
        self.refresh_library()
        self._tell(
            "Everything is saved. CloneOne writes every change straight to the library "
            f"folder on {host.THIS_COMPUTER}, so there is nothing left to save."
        )

    def export_selection(self) -> None:
        """Save a copy of what is selected outside the library."""

        if self._selected_item_id:
            self.download_item(self._selected_item_id)
            return
        folder = self.current_folder()
        if folder is None:
            self._tell("Choose a sequence or a folder in the repository first, then Export.")
            return
        self._on_folder_action("finder", folder)

    def new_folder(self) -> None:
        choices = self.folder_choices()
        if not choices:
            self._tell("Create a project first with File ▸ New project.")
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
            self._tell("Create a project first with File ▸ New project.")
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

    def import_folder_choices(self) -> list[tuple[str, str]]:
        """The folders a sequence can be imported into.

        A project, or a folder inside one — never a library itself. A file
        copied to the top of the Sequence Library sits outside every
        project, which is not somewhere anyone means to put it. The
        annotation side is not offered either: a sequence belongs on the
        sequence side and would be moved there anyway.
        """

        choices = []
        for rel_path, label in self.folder_choices():
            if rel_path in LibraryStore.LIBRARIES:
                continue
            if rel_path.split("/", 1)[0] == LibraryStore.ANNOTATION_LIBRARY:
                continue
            choices.append((rel_path, label))
        return choices

    def import_files(self) -> None:
        """Choose the folder to import into, then the files.

        The destination is always asked for, in the repository's own tree.
        Taking the sidebar's selection silently put files wherever the
        window happened to be pointing — at the top of the library as often
        as in the project they were meant for — and never said where they
        had gone. The folder the sidebar is on is pre-selected, so the
        common case is still one keystroke.
        """

        from cloneone.desktop.tools.item_picker import FolderPickerDialog

        dialog = FolderPickerDialog(
            self.store,
            title="Import sequence files",
            prompt="Choose the folder to import into. The files are copied; the originals stay "
            "where they are.",
            ok_text="Choose files…",
            default=self.current_folder(),
            library=LibraryStore.SEQUENCE_LIBRARY,
            parent=self,
        )
        self._open_sheet(dialog, lambda: self._choose_files_to_import(dialog.chosen_folder))

    def _choose_files_to_import(self, folder: str | None) -> None:
        if not folder:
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

    # -- the repository pane -----------------------------------------------

    def hide_library(self) -> None:
        """Put the repository away to the left, leaving a strip to open it."""

        if self.sidebar.isHidden():
            return
        self.sidebar.hide()
        self.library_strip.show()
        self.splitter.setSizes([0, self.library_strip.width(), max(1, self.width())])

    def show_library(self) -> None:
        self.library_strip.hide()
        self.sidebar.show()
        width = self.sidebar.width()
        self.splitter.setSizes([width, 0, max(1, self.width() - width)])

    def library_is_visible(self) -> bool:
        return not self.sidebar.isHidden()

    def align_library_to_toolbar(self) -> None:
        """End the repository where the toolbar's first dotted line is.

        The repository holds the project, and so do the file actions left of
        that line; the eye reads them as one column when they end together.
        """

        if self.sidebar.isHidden():
            return
        edge = self.library_edge.mapTo(self, QPoint(0, 0)).x() + self.library_edge.width()
        width = max(MIN_SIDEBAR_WIDTH, min(int(edge), MAX_SIDEBAR_WIDTH))
        self.sidebar.setFixedWidth(width)
        self.splitter.setSizes([width, 0, max(1, self.width() - width)])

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

    def licences_dir(self) -> Path:
        """Where the licence texts the app must pass on are kept.

        Inside the built application they travel in its Resources; running
        from the source tree they are the repository's own folder.
        """

        inside_app = getattr(sys, "_MEIPASS", "")
        if inside_app:
            bundled = Path(inside_app) / "licenses"
            if bundled.is_dir():
                return bundled
        return Path(__file__).resolve().parents[2] / "licenses"

    def show_licences(self) -> None:
        """Open the folder holding the licences CloneOne is passing on."""

        folder = self.licences_dir()
        if not folder.is_dir():
            self.show_problem(
                "CloneOne could not find its licence texts. They are listed in "
                "THIRD_PARTY_NOTICES.md with the source."
            )
            return
        host.open_folder(folder, run=subprocess.run)

    def _show_about(self) -> None:
        """Who made it, what it may be used for, and what it is built on."""

        box = QMessageBox(self)
        box.setWindowTitle("About CloneOne")
        box.setTextFormat(Qt.TextFormat.RichText)
        box.setText(f"<b>CloneOne {__version__}</b>")
        box.setInformativeText(ABOUT_TEXT)
        box.setWindowModality(Qt.WindowModality.WindowModal)
        self._open_sheet(box)


def _home():
    from pathlib import Path

    return Path.home()
