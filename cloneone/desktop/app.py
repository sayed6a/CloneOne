"""Start CloneOne for Mac."""

from __future__ import annotations

import secrets
import sys
from datetime import date
from pathlib import Path


def relaunch_command() -> tuple[str, list[str]]:
    """How to start CloneOne again: the app bundle itself, or the Python module."""
    if getattr(sys, "frozen", False):
        return sys.executable, []
    return sys.executable, ["-m", "cloneone.desktop"]


def collect_garbage_on_main_thread(parent):
    """Collect reference cycles only on the window's thread.

    Background threads read files; if Python's cycle collector ran there it could
    destroy Qt objects off the main thread, which crashes. Objects without cycles
    are still freed at once; cycles wait at most two seconds.
    """
    import gc

    from PySide6.QtCore import QTimer

    gc.disable()
    timer = QTimer(parent)
    timer.setInterval(2000)
    timer.timeout.connect(gc.collect)
    timer.start()
    return timer


def start_engine(root: Path):
    """Start CloneOne's tool engine now, so the first tool opens quickly."""
    from cloneone.desktop.engine import EngineConfig, EngineProcess
    from cloneone.desktop.paths import logs_dir

    engine = EngineProcess(
        EngineConfig(
            library_root=root,
            token=secrets.token_urlsafe(32),
            log_path=logs_dir() / "engine.log",
            python=sys.executable,
            frozen=bool(getattr(sys, "frozen", False)),
        )
    )
    try:
        engine.start()
    except OSError:
        return None
    return engine


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if args[:1] == ["--engine"]:
        # Inside CloneOne.app the same executable also runs the tool engine.
        from cloneone.desktop import engine_entry

        return engine_entry.run_engine(args[1:])

    # The web engine must be loaded before the application object exists.
    from PySide6 import QtWebEngineWidgets  # noqa: F401
    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QApplication

    from cloneone.desktop import theme
    from cloneone.desktop.backups import backup_index, restore_user_data
    from cloneone.desktop.library_index import index_path
    from cloneone.desktop.library_store import LibraryStore
    from cloneone.desktop.lock import LibraryLock
    from cloneone.desktop.main_window import MainWindow
    from cloneone.desktop.old_projects import find_old_projects, should_offer_old_projects
    from cloneone.desktop.paths import load_settings, save_settings, support_dir

    app = QApplication.instance() or QApplication([sys.argv[0], *args])
    app.setApplicationName("CloneOne")
    app.setOrganizationName("CloneOne")
    theme.apply(app)
    collect_garbage_on_main_thread(app)

    settings = load_settings()
    if not (support_dir() / "settings.json").exists():
        save_settings(settings)  # first launch: remember the default library location
    root = settings.library_root
    index_was_missing = root.exists() and not index_path(root).exists()
    lock = LibraryLock(root)
    state = lock.acquire()
    store = LibraryStore.open(root, read_only=state.read_only and index_path(root).exists())
    if not store.read_only:
        store.scan()
        if index_was_missing:
            restore_user_data(root)
        backup_index(root, date.today())

    engine = start_engine(root)
    window = MainWindow(store, lock_state=state, engine=engine)
    window.show()
    if engine is not None:
        app.aboutToQuit.connect(engine.stop)
    if not store.read_only and should_offer_old_projects(settings, Path.home()):
        window.offer_old_projects(find_old_projects(Path.home()), settings)
    heartbeat = QTimer(window)
    heartbeat.setInterval(60_000)
    heartbeat.timeout.connect(lock.heartbeat)
    heartbeat.start()
    app.aboutToQuit.connect(lock.release)
    app.aboutToQuit.connect(store.index.close)
    return app.exec()
