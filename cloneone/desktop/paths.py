"""Where CloneOne for Mac and Windows keeps its library and its settings.

It keeps no log: there is no logs folder, because nothing is written to one.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path

from cloneone.desktop import host


def default_library_root() -> Path:
    return Path.home() / "Documents" / "CloneOne Library"


def support_dir() -> Path:
    return host.support_dir()


def _is_within(path: Path, folder: Path) -> bool:
    try:
        path.relative_to(folder)
    except ValueError:
        return False
    return True


def is_icloud_synced(path: Path, home: Path | None = None) -> bool:
    """True when ``path`` lies in iCloud Drive or in a Desktop/Documents folder iCloud syncs."""
    home = Path(home) if home is not None else Path.home()
    path = Path(path).expanduser()
    mobile_documents = home / "Library" / "Mobile Documents"
    if _is_within(path, mobile_documents):
        return True
    cloud_docs = mobile_documents / "com~apple~CloudDocs"
    for synced in ("Documents", "Desktop"):
        if (cloud_docs / synced).exists() and _is_within(path, home / synced):
            return True
    return False


#: Environment variables in which Windows names the OneDrive folders it syncs.
ONEDRIVE_VARIABLES = ("OneDrive", "OneDriveConsumer", "OneDriveCommercial")


def is_onedrive_synced(path: Path, environ: dict | None = None) -> bool:
    """True when ``path`` lies in a folder OneDrive syncs (including a Documents moved there)."""
    environ = os.environ if environ is None else environ
    path = Path(path).expanduser()
    for name in ONEDRIVE_VARIABLES:
        folder = environ.get(name)
        if folder and _is_within(path, Path(folder)):
            return True
    return False


def cloud_sync_service(
    path: Path, home: Path | None = None, environ: dict | None = None
) -> str | None:
    """The name of the service that syncs ``path``, or None when nothing does."""
    if is_icloud_synced(path, home=home):
        return "iCloud Drive"
    if is_onedrive_synced(path, environ=environ):
        return "OneDrive"
    return None


@dataclass(frozen=True)
class DesktopSettings:
    library_root: Path
    offered_old_projects: bool = False


def _settings_file(path: Path | None) -> Path:
    return Path(path) if path is not None else support_dir() / "settings.json"


def load_settings(path: Path | None = None) -> DesktopSettings:
    """Read settings; a missing or unreadable file gives the defaults."""
    try:
        data = json.loads(_settings_file(path).read_text(encoding="utf-8"))
        return DesktopSettings(
            library_root=Path(data["library_root"]),
            offered_old_projects=bool(data.get("offered_old_projects", False)),
        )
    except (OSError, ValueError, KeyError, TypeError):
        return DesktopSettings(library_root=default_library_root())


def save_settings(settings: DesktopSettings, path: Path | None = None) -> None:
    target = _settings_file(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    data = {
        "library_root": str(settings.library_root),
        "offered_old_projects": settings.offered_old_projects,
    }
    temporary = target.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2), encoding="utf-8")
    temporary.replace(target)
