"""What differs between the Mac and Windows: words, folders and the file manager.

Everything else in the desktop app is Qt and runs the same on both. The few
things that are not live here, so that the rest of the app asks one place
instead of testing the platform itself.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

IS_WINDOWS = sys.platform == "win32"
IS_MAC = sys.platform == "darwin"

#: How the app names the computer it runs on, in sentences such as
#: "Your sequences stay in your library folder on this Mac."
COMPUTER = "PC" if IS_WINDOWS else "Mac"
THIS_COMPUTER = f"this {COMPUTER}"
ANOTHER_COMPUTER = f"another {COMPUTER}"

#: The program that shows files and folders.
FILE_MANAGER = "File Explorer" if IS_WINDOWS else "Finder"
SHOW_IN_FILE_MANAGER = f"Show in {FILE_MANAGER}"

#: Where the date and time are set.
DATE_TIME_SETTINGS = "Settings (Time & language)" if IS_WINDOWS else "System Settings"

#: Where a person types a command.
COMMAND_LINE = "Command Prompt" if IS_WINDOWS else "Terminal"

#: A fixed-width font the system carries. Qt falls back to another
#: fixed-width font when the family is missing.
MONOSPACE_FONT = "Consolas" if IS_WINDOWS else "Menlo"


def support_dir() -> Path:
    """The folder for CloneOne's settings, trial records and extras."""

    if IS_WINDOWS:
        appdata = os.environ.get("APPDATA")
        base = Path(appdata) if appdata else Path.home() / "AppData" / "Roaming"
        return base / "CloneOne"
    return Path.home() / "Library" / "Application Support" / "CloneOne"


def open_folder(folder: Path, *, run=subprocess.run, startfile=None) -> None:
    """Open ``folder`` in the file manager."""

    if IS_WINDOWS:
        (startfile or os.startfile)(str(folder))  # type: ignore[attr-defined]
        return
    run(["open", str(folder)], check=False)


def reveal(path: Path, *, run=subprocess.run) -> None:
    """Show ``path`` selected in its folder in the file manager."""

    if IS_WINDOWS:
        run(["explorer", f"/select,{path}"], check=False)
        return
    run(["open", "-R", str(path)], check=False)


def process_alive(pid: int) -> bool:
    """True while a process with this id is running.

    On Windows ``os.kill(pid, 0)`` does not test the process: it ends it. So
    Windows asks the kernel whether the process is still running instead.
    """

    if pid <= 0:
        return False
    if IS_WINDOWS:
        return _windows_process_alive(pid)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False
    return True


def _windows_process_alive(pid: int) -> bool:
    import ctypes
    from ctypes import wintypes

    process_query_limited_information = 0x1000
    still_active = 259
    error_access_denied = 5
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.OpenProcess.restype = wintypes.HANDLE
    kernel32.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    kernel32.GetExitCodeProcess.argtypes = (wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD))
    kernel32.CloseHandle.argtypes = (wintypes.HANDLE,)
    handle = kernel32.OpenProcess(process_query_limited_information, False, pid)
    if not handle:
        # A process we may not look at is still a process.
        return ctypes.get_last_error() == error_access_denied
    try:
        code = wintypes.DWORD()
        if not kernel32.GetExitCodeProcess(handle, ctypes.byref(code)):
            return True
        return code.value == still_active
    finally:
        kernel32.CloseHandle(handle)
