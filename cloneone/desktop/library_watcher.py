"""Notice files added, renamed, moved or deleted in Finder while CloneOne is open."""

from __future__ import annotations

import os
import sqlite3

from PySide6.QtCore import QFileSystemWatcher, QObject, QTimer, Signal

from cloneone.desktop.library_store import LibraryStore


class LibraryWatcher(QObject):
    changed = Signal()
    failed = Signal(str)

    def __init__(self, store: LibraryStore, parent: QObject | None = None):
        super().__init__(parent)
        self.store = store
        self._stopped = False
        self._watcher = QFileSystemWatcher(self)
        self._watcher.directoryChanged.connect(self._schedule)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(400)
        self._timer.timeout.connect(self.rescan)
        self.watch_all()

    def _directories(self) -> list[str]:
        folders = [str(self.store.root)]
        for directory, dirnames, _files in os.walk(self.store.root):
            dirnames[:] = [name for name in dirnames if not name.startswith(".")]
            folders.extend(os.path.join(directory, name) for name in dirnames)
        return folders

    def watch_all(self) -> None:
        current = self._watcher.directories()
        if current:
            self._watcher.removePaths(current)
        self._watcher.addPaths(self._directories())

    def _schedule(self, _path: str) -> None:
        self._timer.start()

    def rescan(self) -> None:
        if self._stopped:
            return
        if not self.store.read_only:
            try:
                self.store.scan()
            except (OSError, sqlite3.Error) as exc:
                self.failed.emit(f"CloneOne could not check the library for changes. {exc}")
                return
        self.watch_all()
        self.changed.emit()

    def stop(self) -> None:
        self._stopped = True
        self._timer.stop()
        paths = self._watcher.directories()
        if paths:
            self._watcher.removePaths(paths)
