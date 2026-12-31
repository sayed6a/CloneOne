"""Start CloneOne for Mac and Windows."""

from __future__ import annotations

import sqlite3
import sys
from dataclasses import replace
from datetime import datetime
from pathlib import Path

from cloneone.desktop import host

#: The memory budget this application declares to `cloneone.security`, which
#: sizes the input ceilings from it. Chosen so that a complete bacterial
#: genome fits with margin: 4 GB gives an ORF ceiling of 4.50 Mbp, which lands
#: just under E. coli K-12 at 4.64 Mbp and would refuse it by 3%. 6 GB gives
#: 6.84 Mbp, needing about 2 GB at the ceiling -- a quarter of the 8 GB that
#: is the practical floor for a machine running a Qt application, for a
#: whole-genome scan the person asked for explicitly.
DESKTOP_MEMORY_BUDGET_MB = 6144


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


def describe_problem(root: Path, exc: BaseException) -> str:
    """Why the library at ``root`` cannot be opened, in words for the person at the Mac."""
    parts = Path(root).parts
    if len(parts) > 2 and parts[1] == "Volumes" and not Path("/Volumes", parts[2]).exists():
        return f"The drive “{parts[2]}” is not connected."
    if isinstance(exc, PermissionError):
        system = "Windows" if host.IS_WINDOWS else "macOS"
        return f"{system} did not let CloneOne use this folder. Choose another location."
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
                    f"Its index is damaged. Open CloneOne on the {host.COMPUTER} that is using the library "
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
                # The local date, said explicitly: a backup is named for the
                # day the person made it, not for the day in UTC.
                backup_index(root, datetime.now().astimezone().date())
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
    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QApplication

    from cloneone import extras
    from cloneone.desktop import theme
    from cloneone.desktop.main_window import MainWindow
    from cloneone.desktop.old_projects import find_old_projects, should_offer_old_projects
    from cloneone.desktop.paths import load_settings, save_settings, support_dir

    # Software CloneOne uses but does not carry lives in a folder of the
    # person's own; it has to be reachable before any tool asks for it.
    extras.enable()

    # The size ceilings in `cloneone.security` are sized for the hosted app,
    # where one 1 GB process serves every session and one large request takes
    # all of them down. This is one person's own machine, so the ceilings are
    # scaled to a budget a machine running a Qt application certainly has.
    # Deliberately a fixed, modest figure rather than the installed RAM: the
    # ceilings should not differ between two of the person's own computers,
    # and reading total memory portably is more trouble than it is worth here.
    from cloneone.security import set_memory_budget_mb

    set_memory_budget_mb(DESKTOP_MEMORY_BUDGET_MB)

    app = QApplication.instance() or QApplication([sys.argv[0], *args])
    # A trial key file double-clicked in the file manager may arrive before the window.
    from cloneone.desktop.trial_view import KeyFileOpener

    key_files = KeyFileOpener(app)
    key_files.add_from_arguments(args)  # how Windows passes a double-clicked file
    app.installEventFilter(key_files)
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

    from cloneone.desktop.trial_view import default_trial
    from cloneone.licensing.trial import State

    trial = default_trial(store.root)
    window = MainWindow(store, lock_state=state, trial=trial)
    window.show()
    opened_key_files = key_files.deliver_to(window.open_key_file)
    # Launched by double-clicking a key file: that file's dialog is already open.
    needs_key = (State.NO_KEY, State.INVALID)
    status = window.trial_status
    if not opened_key_files and status is not None and status.state in needs_key:
        QTimer.singleShot(0, window.show_trial_dialog)
    if not store.read_only and should_offer_old_projects(settings, Path.home()):
        window.offer_old_projects(find_old_projects(Path.home()), settings)
    heartbeat = QTimer(window)
    heartbeat.setInterval(60_000)
    heartbeat.timeout.connect(lock.heartbeat)
    heartbeat.start()
    app.aboutToQuit.connect(lock.release)
    app.aboutToQuit.connect(store.index.close)
    return app.exec()
