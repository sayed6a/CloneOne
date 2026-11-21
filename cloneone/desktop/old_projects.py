"""Copy projects from the older ~/CloneOne_projects folder into the library."""

from __future__ import annotations

import shutil
from collections.abc import Sequence
from pathlib import Path

from cloneone.desktop.library_store import LibraryStore
from cloneone.desktop.names import unique_path
from cloneone.desktop.paths import DesktopSettings

OLD_PROJECTS_DIR = "CloneOne_projects"


def find_old_projects(home: Path) -> list[Path]:
    folder = Path(home) / OLD_PROJECTS_DIR
    if not folder.is_dir():
        return []
    return sorted(
        (path for path in folder.iterdir() if path.is_dir() and not path.name.startswith(".")),
        key=lambda path: path.name.casefold(),
    )


def should_offer_old_projects(settings: DesktopSettings, home: Path) -> bool:
    return not settings.offered_old_projects and bool(find_old_projects(home))


def copy_old_projects(store: LibraryStore, projects: Sequence[Path]) -> list[str]:
    """Copy each old project into a library project of the same name. The originals
    are never moved or changed; hidden bookkeeping files are not copied."""
    copied = []
    sequences = store.root / store.SEQUENCE_LIBRARY
    sequences.mkdir(parents=True, exist_ok=True)
    for source in projects:
        target = unique_path(sequences / source.name.strip())
        shutil.copytree(source, target, ignore=shutil.ignore_patterns(".*"))
        # A project copied in is sorted like any other: sequences stay, the
        # rest goes to the same project in the Annotation Library.
        store.sort_project_files(target.relative_to(store.root).as_posix())
        copied.append(target.name)
    store.scan()
    return copied
