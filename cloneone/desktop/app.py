"""Start CloneOne for Mac."""

from __future__ import annotations

import sys
from datetime import date


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)

    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QApplication

    from cloneone.desktop import theme
    from cloneone.desktop.backups import backup_index, restore_user_data
    from cloneone.desktop.library_index import index_path
    from cloneone.desktop.library_store import LibraryStore
    from cloneone.desktop.lock import LibraryLock
    from cloneone.desktop.main_window import MainWindow
    from cloneone.desktop.paths import load_settings

    app = QApplication.instance() or QApplication([sys.argv[0], *args])
    app.setApplicationName("CloneOne")
    app.setOrganizationName("CloneOne")
    theme.apply(app)

    root = load_settings().library_root
    index_was_missing = root.exists() and not index_path(root).exists()
    lock = LibraryLock(root)
    state = lock.acquire()
    store = LibraryStore.open(root, read_only=state.read_only and index_path(root).exists())
    if not store.read_only:
        store.scan()
        if index_was_missing:
            restore_user_data(root)
        backup_index(root, date.today())

    window = MainWindow(store, lock_state=state)
    window.show()
    heartbeat = QTimer(window)
    heartbeat.setInterval(60_000)
    heartbeat.timeout.connect(lock.heartbeat)
    heartbeat.start()
    app.aboutToQuit.connect(lock.release)
    app.aboutToQuit.connect(store.index.close)
    return app.exec()
