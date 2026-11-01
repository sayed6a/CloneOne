"""Names for projects, folders and items in the CloneOne library."""

from __future__ import annotations

import re
from pathlib import Path

MAX_NAME_LENGTH = 100
_RESERVED = '<>:"/\\|?*'


def clean_name(value: str) -> str:
    """Return a name that is safe as a file or folder name, or raise ValueError."""
    name = str(value or "").strip()
    if not name:
        raise ValueError("Enter a name.")
    if len(name) > MAX_NAME_LENGTH:
        raise ValueError(f"Names are limited to {MAX_NAME_LENGTH} characters.")
    if any(character in _RESERVED for character in name):
        raise ValueError('Names cannot contain < > : " / \\ | ? or *.')
    if re.search(r"[\x00-\x1f\x7f]", name):
        raise ValueError("Names cannot contain tabs, line breaks or other control characters.")
    if name.startswith("."):
        raise ValueError("Names cannot start with a period, because the file would be hidden.")
    if name.endswith("."):
        raise ValueError("Names cannot end with a period.")
    return name


def suggested_name(value: str) -> str:
    """Turn a tool's own name for a file into one a Mac file can carry.

    Sequence names often come from a FASTA header ("ref|NC_000913.3|:c2003606"),
    which holds characters no file name may hold. They become "-" so the Save
    sheet opens with a name that can be used, not one it must refuse.
    """
    name = str(value or "").strip()
    for character in _RESERVED:
        name = name.replace(character, "-")
    name = re.sub(r"[\x00-\x1f\x7f]", "", name)
    name = re.sub(r"-{2,}", "-", name).strip(" .-")
    return name[:MAX_NAME_LENGTH].strip() or "result"


def unique_path(path: Path) -> Path:
    """Return ``path`` if it is free, otherwise ``<stem> 2<suffix>``, ``<stem> 3<suffix>``, ..."""
    path = Path(path)
    if not path.exists():
        return path
    suffix = "" if path.is_dir() else path.suffix
    stem = path.name[: len(path.name) - len(suffix)] if suffix else path.name
    number = 2
    while True:
        candidate = path.with_name(f"{stem} {number}{suffix}")
        if not candidate.exists():
            return candidate
        number += 1
