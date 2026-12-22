"""Files a tool has made, on their way into the library.

A tool writes what it produced into ``.cloneone/pending`` inside the library,
and the Save sheet turns a pending file into a library item with its links and
history. The Mac app uses this for every result its native screens save.

The environment flag and token here date from the version that ran CloneOne's
Streamlit screens inside the Mac window. That engine is gone — every tool is a
native screen now — but the web application still reads them, so they stay.
This module never imports Qt.
"""

from __future__ import annotations

import hmac
import json
import os
import shutil
import uuid
from collections.abc import Iterable, Mapping, MutableMapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from cloneone import __version__
from cloneone.desktop.library_index import LibraryIndex, utc_now
from cloneone.desktop.library_store import folder_label

ENV_DESKTOP = "CLONEONE_DESKTOP"
ENV_TOKEN = "CLONEONE_DESKTOP_TOKEN"  # nosec B105
ENV_ROOT = "CLONEONE_LIBRARY_ROOT"
SESSION_TOKEN_KEY = "cloneone_desktop_token_ok"  # nosec B105
SESSION_ROUTE_KEY = "cloneone_desktop_route"
SESSION_INPUTS_KEY = "cloneone_desktop_inputs"
PENDING_DIR = Path(".cloneone") / "pending"
MANIFEST = "manifest.json"


def desktop_mode(environ: Mapping[str, str] = os.environ) -> bool:
    return environ.get(ENV_DESKTOP) == "1"


def check_token(
    query_token: str | None,
    session_state: MutableMapping,
    environ: Mapping[str, str] = os.environ,
) -> bool:
    """True when this browser session was opened by the Mac app with its secret."""
    if session_state.get(SESSION_TOKEN_KEY):
        return True
    expected = environ.get(ENV_TOKEN, "")
    if not expected or not query_token:
        return False
    if hmac.compare_digest(str(query_token).encode(), expected.encode()):
        session_state[SESSION_TOKEN_KEY] = True
        return True
    return False


def library_root(environ: Mapping[str, str] = os.environ) -> Path:
    value = environ.get(ENV_ROOT)
    if not value:
        raise RuntimeError(f"{ENV_ROOT} is not set; open this page from the CloneOne app.")
    return Path(value)


@dataclass(frozen=True)
class PickerItem:
    item_id: str
    label: str
    extension: str


def _extensions(extensions: Sequence[str] | None) -> set[str] | None:
    if extensions is None:
        return None
    return {"." + str(extension).lstrip(".").lower() for extension in extensions}


def picker_items(
    extensions: Sequence[str] | None, environ: Mapping[str, str] = os.environ
) -> list[PickerItem]:
    """Readable library items, optionally only those with the given extensions."""
    allowed = _extensions(extensions)
    index = LibraryIndex(library_root(environ), read_only=True)
    try:
        records = [record for record in index.all_items() if record.status == "ok"]
    finally:
        index.close()
    items = []
    for record in records:
        extension = Path(record.rel_path).suffix.lower()
        if allowed is not None and extension not in allowed:
            continue
        parent = record.rel_path.rsplit("/", 1)[0] if "/" in record.rel_path else ""
        items.append(
            PickerItem(record.item_id, f"{record.name} — {folder_label(parent)}", extension)
        )
    return sorted(items, key=lambda item: item.label.casefold())


def open_library_item(item_id: str, environ: Mapping[str, str] = os.environ):
    """The item as an upload-like file, refusing anything outside the library."""
    from cloneone.legacy.project_repository import LocalProjectFile

    root = library_root(environ)
    index = LibraryIndex(root, read_only=True)
    try:
        record = index.get(item_id)
    finally:
        index.close()
    if record is None or record.status in ("trashed", "missing"):
        raise FileNotFoundError("That library item is no longer available.")
    path = (root / record.rel_path).resolve()
    resolved_root = root.resolve()
    if resolved_root not in path.parents:
        raise PermissionError("That file is outside the CloneOne library.")
    if not path.is_file():
        raise FileNotFoundError(f"{record.name} is no longer in the library folder.")
    return LocalProjectFile(path)


def set_current_route(session_state: MutableMapping, route: str) -> None:
    session_state[SESSION_ROUTE_KEY] = route


def current_route(session_state: Mapping) -> str:
    return str(session_state.get(SESSION_ROUTE_KEY, ""))


def note_inputs(session_state: MutableMapping, item_ids: Iterable[str], *, slot: str) -> None:
    """Remember which library items one input of the current tool holds now.

    Each input (a picker, the shared sequence) keeps only its latest items, so a
    result is linked to what the tool used, not to everything once picked.
    """
    inputs = session_state.setdefault(SESSION_INPUTS_KEY, {})
    slots = inputs.setdefault(current_route(session_state), {})
    slots[slot] = list(dict.fromkeys(item_id for item_id in item_ids if item_id))


def inputs_for(session_state: Mapping) -> list[str]:
    slots = session_state.get(SESSION_INPUTS_KEY, {}).get(current_route(session_state), {})
    return list(dict.fromkeys(item_id for item_ids in slots.values() for item_id in item_ids))


@dataclass(frozen=True)
class PendingResult:
    result_id: str
    directory: Path
    file_name: str
    mime: str
    tool_route: str
    tool_title: str
    input_ids: tuple[str, ...]
    created_at: str
    cloneone_version: str

    @property
    def path(self) -> Path:
        return self.directory / self.file_name


def _safe_file_name(file_name: str) -> str:
    """The last part of ``file_name``, made a name every system's files can carry.

    A tool may name its file after a FASTA header ("ref|NC_000913.3|:c2003606"),
    and Windows refuses | : and the like in a file name. They become "-", which
    is also what the Save sheet would offer for the name.
    """
    from cloneone.desktop.names import suggested_name

    name = Path(str(file_name or "").replace("\\", "/")).name.lstrip(".")
    return suggested_name(name) if name else "result"


def write_pending_result(
    *,
    data: bytes,
    file_name: str,
    mime: str,
    tool_route: str,
    tool_title: str,
    input_ids: Sequence[str],
    environ: Mapping[str, str] = os.environ,
    now: str | None = None,
) -> PendingResult:
    """Keep a tool's file until the user saves or discards it. The manifest is written
    last, so a half-written result is never listed."""
    result_id = uuid.uuid4().hex
    directory = library_root(environ) / PENDING_DIR / result_id
    directory.mkdir(parents=True)
    result = PendingResult(
        result_id=result_id,
        directory=directory,
        file_name=_safe_file_name(file_name),
        mime=str(mime or "application/octet-stream"),
        tool_route=tool_route,
        tool_title=tool_title,
        input_ids=tuple(dict.fromkeys(input_ids)),
        created_at=now or utc_now(),
        cloneone_version=__version__,
    )
    result.path.write_bytes(data)
    manifest = {
        "result_id": result.result_id,
        "file_name": result.file_name,
        "mime": result.mime,
        "tool_route": result.tool_route,
        "tool_title": result.tool_title,
        "input_ids": list(result.input_ids),
        "created_at": result.created_at,
        "cloneone_version": result.cloneone_version,
    }
    temporary = directory / (MANIFEST + ".tmp")
    temporary.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    temporary.replace(directory / MANIFEST)
    return result


def list_pending(root: Path) -> list[PendingResult]:
    folder = Path(root) / PENDING_DIR
    results = []
    for directory in sorted(folder.iterdir()) if folder.is_dir() else ():
        try:
            data = json.loads((directory / MANIFEST).read_text(encoding="utf-8"))
            results.append(
                PendingResult(
                    result_id=data["result_id"],
                    directory=directory,
                    file_name=data["file_name"],
                    mime=data["mime"],
                    tool_route=data["tool_route"],
                    tool_title=data["tool_title"],
                    input_ids=tuple(data["input_ids"]),
                    created_at=data["created_at"],
                    cloneone_version=data["cloneone_version"],
                )
            )
        except (OSError, ValueError, KeyError):
            continue
    return sorted(results, key=lambda result: (result.created_at, result.result_id))


def discard_pending(result: PendingResult) -> None:
    shutil.rmtree(result.directory, ignore_errors=True)
