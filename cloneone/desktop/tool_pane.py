"""The tool pane: one CloneOne tool screen at a time, in place of the inspector.

Every tool is a native screen now. The pane starts no process, loads no web
page and has no browser in it.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QStackedWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.tool_catalog import ToolEntry, entry_for_route
from cloneone.desktop.tools.registry import native_screen_for
from cloneone.desktop_bridge import ENV_ROOT, write_pending_result


class ToolPane(QWidget):
    closed = Signal()
    fullWidthToggled = Signal(bool)
    resultSaved = Signal()
    handoffRequested = Signal(str, object)

    def __init__(self, *, library_root: Path, store=None, parent=None):
        super().__init__(parent)
        self.library_root = Path(library_root)
        self.store = store
        self._native: dict[str, QWidget] = {}
        # Every tool loads its own sequence from the library.
        self._picker_visible = True
        self.entry: ToolEntry | None = None
        self.item_id: str | None = None

        self.title_label = QLabel("")
        self.title_label.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.full_width_button = QToolButton()
        self.full_width_button.setText("Full width")
        self.full_width_button.setCheckable(True)
        self.full_width_button.toggled.connect(self.fullWidthToggled.emit)
        self.close_button = QToolButton()
        self.close_button.setText("Close")
        self.close_button.setAccessibleName("Close tool")
        self.close_button.clicked.connect(self.closed.emit)
        header = QWidget()
        header_layout = QHBoxLayout(header)
        header_layout.setContentsMargins(14, 10, 10, 8)
        titles = QVBoxLayout()
        titles.setSpacing(0)
        titles.addWidget(self.title_label)
        header_layout.addLayout(titles, 1)
        header_layout.addWidget(self.full_width_button)
        header_layout.addWidget(self.close_button)

        self.error_label = QLabel("")
        self.error_label.setWordWrap(True)
        self.error_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        error_page = QWidget()
        error_layout = QVBoxLayout(error_page)
        error_layout.addStretch(1)
        error_layout.addWidget(self.error_label)
        error_layout.addStretch(1)
        self._error_page = error_page
        self.stack = QStackedWidget()
        self.stack.addWidget(error_page)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(header)
        layout.addWidget(self.stack, 1)

    # -- opening tools -----------------------------------------------------

    def open_tool(self, entry: ToolEntry, item_id: str | None, item_name: str = "") -> None:
        self.entry = entry
        self.item_id = item_id
        # The header is the tool's name and nothing else: the item it is
        # working on is named in the tool's own input row.
        self.title_label.setText(entry.label)
        if not getattr(entry, "ready", True):
            self._show_error(
                f"{entry.label} has its place in CloneOne, but the tool itself is not "
                "built yet. Nothing is calculated here and nothing is saved."
            )
            return
        if self._open_native(entry, item_id):
            return
        self._show_error("CloneOne's tools are not available in this window.")

    def _show_error(self, message: str) -> None:
        self.error_label.setText(message)
        self.stack.setCurrentWidget(self._error_page)

    # -- native tool screens -----------------------------------------------

    def _open_native(self, entry: ToolEntry, item_id: str | None) -> bool:
        """Show the tool's own Mac screen. Every tool has one."""
        screen_class = native_screen_for(entry.route)
        if screen_class is None or self.store is None:
            return False
        screen = self._native.get(entry.route)
        fresh = screen is None
        if screen is None:
            screen = screen_class(self.store)
            screen.resultProduced.connect(
                lambda output, input_ids, route=entry.route: self._keep_result(
                    route, output, input_ids
                )
            )
            screen.handoffRequested.connect(self.handoffRequested)
            screen.itemChangeRequested.connect(
                lambda route=entry.route: self._choose_item_for(route)
            )
            self._native[entry.route] = screen
            self.stack.addWidget(screen)
        # Reopening a tool leaves what is loaded in it alone; only a new
        # screen, or a sequence handed to it, changes what it holds.
        if screen.item_id != item_id and (item_id or fresh):
            screen.set_item(item_id)
        screen.set_picker_visible(self._picker_visible)
        self.stack.setCurrentWidget(screen)
        return True

    def set_picker_visible(self, on: bool) -> None:
        """Let the open tools offer an item picker, or take it away again.

        The library is where an item is chosen, and an open tool follows that
        choice. Only when the library panes are hidden, in full width, does a
        tool need a picker of its own.
        """

        self._picker_visible = bool(on)
        for screen in self._native.values():
            screen.set_picker_visible(self._picker_visible)

    def _choose_item_for(self, route: str) -> None:
        """The screen's "Choose another…" button: pick another library item."""
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        screen = self._native.get(route)
        if screen is None or self.store is None:
            return
        dialog = ItemPickerDialog(self.store, parent=self)
        self._item_dialog = dialog

        def chosen(_result) -> None:
            if dialog.chosen_id:
                screen.set_item(dialog.chosen_id)

        dialog.finished.connect(chosen)
        dialog.open()

    def native_screen(self) -> QWidget | None:
        """The tool screen on show, or None when none is open."""
        current = self.stack.currentWidget()
        return current if current in self._native.values() else None

    def _keep_result(self, route: str, output, input_ids: list) -> None:
        """A tool's file becomes a pending result, ready for the Save sheet."""
        entry = entry_for_route(route)
        write_pending_result(
            data=output.data,
            file_name=output.file_name,
            mime=output.mime,
            tool_route=route,
            tool_title=entry.label,
            input_ids=list(input_ids),
            environ={ENV_ROOT: str(self.library_root)},
        )
        self.resultSaved.emit()
