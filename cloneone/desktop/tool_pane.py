"""The tool pane: one CloneOne tool screen at a time, in place of the inspector."""

from __future__ import annotations

import tempfile
from collections import OrderedDict
from pathlib import Path

from PySide6.QtCore import Qt, QTimer, QUrl, Signal
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QPushButton,
    QStackedWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.tool_catalog import ToolEntry, entry_for_route
from cloneone.desktop.tools.registry import native_screen_for
from cloneone.desktop.worker import run_in_background
from cloneone.desktop_bridge import ENV_ROOT, write_pending_result


class ToolPane(QWidget):
    closed = Signal()
    fullWidthToggled = Signal(bool)
    resultSaved = Signal()
    handoffRequested = Signal(str, object)
    MAX_LIVE_VIEWS = 2

    def __init__(self, engine, *, library_root: Path, view_factory=None, store=None, parent=None):
        super().__init__(parent)
        self.engine = engine
        self.library_root = Path(library_root)
        self.store = store
        self._native: dict[str, QWidget] = {}
        self._view_factory = view_factory or self._default_view
        self._download_hooked = False
        self.entry: ToolEntry | None = None
        self.item_id: str | None = None
        self._views: OrderedDict[str, QWidget] = OrderedDict()
        self._urls: dict[str, str] = {}
        # While a tool is shown, notice an engine that stopped instead of showing a dead page.
        self._engine_watch = QTimer(self)
        self._engine_watch.setInterval(2000)
        self._engine_watch.timeout.connect(self.check_engine)

        self.title_label = QLabel("")
        self.title_label.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.item_label = QLabel("")
        self.item_label.setObjectName("muted")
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
        titles.addWidget(self.item_label)
        header_layout.addLayout(titles, 1)
        header_layout.addWidget(self.full_width_button)
        header_layout.addWidget(self.close_button)

        self.loading_label = QLabel("Starting CloneOne's tools…")
        self.loading_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.loading_label.setObjectName("muted")
        self.error_label = QLabel("")
        self.error_label.setWordWrap(True)
        self.error_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.retry_button = QPushButton("Retry")
        self.retry_button.clicked.connect(self.retry)
        error_page = QWidget()
        error_layout = QVBoxLayout(error_page)
        error_layout.addStretch(1)
        error_layout.addWidget(self.error_label)
        error_layout.addWidget(self.retry_button, 0, Qt.AlignmentFlag.AlignHCenter)
        error_layout.addStretch(1)
        self._error_page = error_page
        self.stack = QStackedWidget()
        self.stack.addWidget(self.loading_label)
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
        self.title_label.setText(entry.label)
        # A reading screen, such as a Scientific Guide, works on no library
        # item: naming the selected sequence under its title would mislead.
        screen_class = native_screen_for(entry.route)
        reads_only = screen_class is not None and not screen_class.needs_item
        self.item_label.setText("" if reads_only else item_name)
        self.item_label.setVisible(bool(item_name) and not reads_only)
        if self._open_native(entry, item_id):
            return
        if self.engine is None:
            self._show_error("CloneOne's tools are not available in this window.")
            return
        if self.engine.ready and self.engine.is_running():
            self._load()
            return
        self.stack.setCurrentWidget(self.loading_label)
        run_in_background(self._prepare_engine, lambda _result: self._load(), self._show_error)

    def _prepare_engine(self) -> None:
        if self.engine.is_running():
            self.engine.wait_ready()
        else:
            self.engine.ensure_running()

    def retry(self) -> None:
        self.stack.setCurrentWidget(self.loading_label)
        run_in_background(self.engine.restart, lambda _result: self._load(), self._show_error)

    def check_engine(self) -> None:
        if self.engine is None or self.current_view() is None or self.engine.is_running():
            return
        # The views point at the stopped engine's port; Retry loads fresh ones.
        while self._views:
            _route, view = self._views.popitem()
            self.stack.removeWidget(view)
            view.deleteLater()
        self._urls.clear()
        self._show_error(
            "CloneOne's tool engine stopped. Choose Retry to start it again. "
            f"Details are in {self.engine.config.log_path}."
        )

    # -- native tool screens -----------------------------------------------

    def _open_native(self, entry: ToolEntry, item_id: str | None) -> bool:
        """Show the tool's own Mac screen, if it has one. No engine is involved."""
        screen_class = native_screen_for(entry.route)
        if screen_class is None or self.store is None:
            return False
        self._engine_watch.stop()
        screen = self._native.get(entry.route)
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
        if screen.item_id != item_id:
            screen.set_item(item_id)
        self.stack.setCurrentWidget(screen)
        return True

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
                self.item_label.setText(screen.item_label.text())
                self.item_label.setVisible(True)

        dialog.finished.connect(chosen)
        dialog.open()

    def native_screen(self) -> QWidget | None:
        """The native screen on show, or None while a web page is shown."""
        current = self.stack.currentWidget()
        return current if current in self._native.values() else None

    def _keep_result(self, route: str, output, input_ids: list) -> None:
        """A native tool's file becomes a pending result, like a tool page's download."""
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

    def _show_error(self, message: str) -> None:
        self._engine_watch.stop()
        self.error_label.setText(message)
        self.retry_button.setVisible(self.engine is not None)
        self.stack.setCurrentWidget(self._error_page)

    def _load(self) -> None:
        if self.entry is None:
            return
        route = self.entry.route
        url = self.engine.url_for(route, self.item_id)
        view = self._views.get(route)
        if view is None:
            view = self._view_factory()
            self.stack.addWidget(view)
            self._views[route] = view
        if self._urls.get(route) != url:
            view.load(QUrl(url))
            self._urls[route] = url
        self._views.move_to_end(route)
        while len(self._views) > self.MAX_LIVE_VIEWS:
            old_route, old_view = self._views.popitem(last=False)
            self._urls.pop(old_route, None)
            self.stack.removeWidget(old_view)
            old_view.deleteLater()
        self.stack.setCurrentWidget(view)
        self._engine_watch.start()

    def current_view(self) -> QWidget | None:
        widget = self.stack.currentWidget()
        return widget if widget in self._views.values() else None

    def live_routes(self) -> list[str]:
        return list(self._views)

    # -- downloads the tool page starts itself -----------------------------

    def _default_view(self) -> QWidget:
        from PySide6.QtWebEngineCore import QWebEngineProfile
        from PySide6.QtWebEngineWidgets import QWebEngineView

        if not self._download_hooked:
            QWebEngineProfile.defaultProfile().downloadRequested.connect(self._on_download)
            self._download_hooked = True
        return QWebEngineView()

    def _on_download(self, request) -> None:
        request.setDownloadDirectory(tempfile.mkdtemp(prefix="cloneone-download-"))
        request.isFinishedChanged.connect(lambda: self._download_finished(request))
        request.accept()

    def _download_finished(self, request) -> None:
        from PySide6.QtWebEngineCore import QWebEngineDownloadRequest

        if request.state() == QWebEngineDownloadRequest.DownloadState.DownloadCompleted:
            path = Path(request.downloadDirectory()) / request.downloadFileName()
            self.store_download(path, request.mimeType())

    def store_download(self, path: Path, mime: str) -> None:
        """Safety net: a file the tool page downloaded becomes a pending library result."""
        if self.entry is None:
            return
        write_pending_result(
            data=Path(path).read_bytes(),
            file_name=Path(path).name,
            mime=mime,
            tool_route=self.entry.route,
            tool_title=self.entry.label,
            input_ids=[self.item_id] if self.item_id else [],
            environ={ENV_ROOT: str(self.library_root)},
        )
