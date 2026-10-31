"""Start CloneOne for Mac."""

from __future__ import annotations

import secrets
import sqlite3
import sys
from dataclasses import replace
from datetime import date
from pathlib import Path


class LibraryUnavailable(Exception):
    """The library could not be opened; the message says why in plain words."""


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


def describe_problem(root: Path, exc: BaseException) -> str:
    """Why the library at ``root`` cannot be opened, in words for the person at the Mac."""
    parts = Path(root).parts
    if len(parts) > 2 and parts[1] == "Volumes" and not Path("/Volumes", parts[2]).exists():
        return f"The drive “{parts[2]}” is not connected."
    if isinstance(exc, PermissionError):
        return "macOS did not let CloneOne use this folder. Choose another location."
    if isinstance(exc, OSError):
        return f"{exc.strerror or exc}."
    return str(exc)


def open_library(root: Path):
    """Lock and open the library, rebuilding a damaged index, and bring it up to date.

    Returns ``(lock, lock_state, store)``. Raises LibraryUnavailable with a plain reason.
    """
    from cloneone.desktop.backups import backup_index, restore_user_data, set_aside_damaged_index
    from cloneone.desktop.library_index import IndexVersionError, index_path
    from cloneone.desktop.library_store import LibraryStore
    from cloneone.desktop.lock import LibraryLock

    root = Path(root).expanduser()
    lock = LibraryLock(root)
    try:
        index_was_missing = root.exists() and not index_path(root).exists()
        state = lock.acquire()
        read_only = state.read_only and index_path(root).exists()
        try:
            store = LibraryStore.open(root, read_only=read_only)
        except sqlite3.DatabaseError:
            if read_only:
                raise LibraryUnavailable(
                    "Its index is damaged. Open CloneOne on the Mac that is using the library "
                    "first; it repairs the index."
                ) from None
            set_aside_damaged_index(root)
            store = LibraryStore.open(root)
            index_was_missing = True
        if not store.read_only:
            try:
                store.scan()
            except (OSError, sqlite3.Error):
                store.index.close()
                raise
            try:
                if index_was_missing:
                    restore_user_data(root)
                backup_index(root, date.today())
            except (OSError, sqlite3.Error):
                pass  # the library works without them; the next launch tries again
    except LibraryUnavailable:
        lock.release()
        raise
    except IndexVersionError as exc:
        lock.release()
        raise LibraryUnavailable(str(exc)) from exc
    except (OSError, sqlite3.Error) as exc:
        lock.release()
        raise LibraryUnavailable(describe_problem(root, exc)) from exc
    return lock, state, store


def open_library_with_help(settings, ask, *, settings_path: Path | None = None):
    """Open the library, asking what to do while it cannot be opened.

    ``ask(root, reason)`` returns "retry", "quit" or a folder to use instead.
    Returns ``(lock, lock_state, store, settings)``, or None when the person quits.
    """
    from cloneone.desktop.paths import save_settings

    while True:
        try:
            return (*open_library(settings.library_root), settings)
        except LibraryUnavailable as problem:
            answer = ask(settings.library_root, str(problem))
        if answer == "quit":
            return None
        if isinstance(answer, Path):
            settings = replace(settings, library_root=answer)
            save_settings(settings, settings_path)


def ask_about_library(root: Path, reason: str):
    """The startup dialog shown when the library cannot be opened."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    box = QMessageBox()
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle("CloneOne")
    box.setText(f"CloneOne cannot open the library at {root}.")
    box.setInformativeText(reason)
    choose = box.addButton("Choose Another Location…", QMessageBox.ButtonRole.ActionRole)
    retry = box.addButton("Try Again", QMessageBox.ButtonRole.AcceptRole)
    box.addButton("Quit", QMessageBox.ButtonRole.RejectRole)
    box.setDefaultButton(retry)
    box.exec()
    if box.clickedButton() is retry:
        return "retry"
    if box.clickedButton() is choose:
        chosen = QFileDialog.getExistingDirectory(
            None, "Choose a folder for the CloneOne library", str(Path.home())
        )
        return Path(chosen) if chosen else "retry"
    return "quit"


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
    opened = open_library_with_help(settings, ask_about_library)
    if opened is None:
        return 0
    lock, state, store, settings = opened
    root = store.root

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
