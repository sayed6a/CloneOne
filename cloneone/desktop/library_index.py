"""The library index: what plain sequence files cannot hold.

Files are the source of truth for sequences. The index keeps item identity
across renames and moves, display fields for fast listing, stars, tags,
notes, links between items and each item's history.
"""

from __future__ import annotations

import json
import sqlite3
import threading
from collections.abc import Sequence
from dataclasses import dataclass, fields
from datetime import UTC, datetime
from pathlib import Path

SCHEMA_VERSION = 2
INDEX_DIR = ".cloneone"
INDEX_FILE = "library.sqlite"
ACTIVE_STATUSES = ("ok", "error", "too_large")


class IndexVersionError(RuntimeError):
    """The index was written by a newer CloneOne than this one."""


def utc_now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


def index_path(root: Path) -> Path:
    return Path(root) / INDEX_DIR / INDEX_FILE


@dataclass(frozen=True)
class ItemRecord:
    item_id: str
    rel_path: str
    name: str
    kind: str = "sequence"
    size: int = 0
    mtime: float = 0.0
    sha256: str = ""
    type_label: str = ""
    length: int | None = None
    unit: str = ""
    topology: str = ""
    description: str = ""
    search_text: str = ""
    created_at: str = ""
    created_by: str = ""
    starred: bool = False
    tags: tuple[str, ...] = ()
    notes: str = ""
    status: str = "ok"
    error: str = ""
    original_rel_path: str = ""


@dataclass(frozen=True)
class Link:
    from_id: str
    to_id: str
    relation: str


@dataclass(frozen=True)
class HistoryEntry:
    at: str
    text: str


_COLUMNS = tuple(field.name for field in fields(ItemRecord))

# A missing item keeps its last path for its history, but no longer holds it:
# only live items (and trashed ones, inside Trash) must have a path of their own.
_ITEMS_TABLE = """
CREATE TABLE IF NOT EXISTS items (
    item_id TEXT PRIMARY KEY,
    rel_path TEXT NOT NULL,
    name TEXT NOT NULL,
    kind TEXT NOT NULL,
    size INTEGER NOT NULL,
    mtime REAL NOT NULL,
    sha256 TEXT NOT NULL,
    type_label TEXT NOT NULL,
    length INTEGER,
    unit TEXT NOT NULL,
    topology TEXT NOT NULL,
    description TEXT NOT NULL,
    search_text TEXT NOT NULL,
    created_at TEXT NOT NULL,
    created_by TEXT NOT NULL,
    starred INTEGER NOT NULL,
    tags TEXT NOT NULL,
    notes TEXT NOT NULL,
    status TEXT NOT NULL,
    error TEXT NOT NULL,
    original_rel_path TEXT NOT NULL
);
"""

_SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
"""
    + _ITEMS_TABLE
    + """
CREATE UNIQUE INDEX IF NOT EXISTS items_live_path ON items (rel_path) WHERE status != 'missing';
CREATE INDEX IF NOT EXISTS items_sha256 ON items (sha256);
CREATE TABLE IF NOT EXISTS links (
    from_id TEXT NOT NULL,
    to_id TEXT NOT NULL,
    relation TEXT NOT NULL,
    UNIQUE (from_id, to_id, relation)
);
CREATE TABLE IF NOT EXISTS history (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    item_id TEXT NOT NULL,
    at TEXT NOT NULL,
    text TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS opened (item_id TEXT PRIMARY KEY, at TEXT NOT NULL);
"""
)


def _escape_like(value: str) -> str:
    return value.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_")


class LibraryIndex:
    """SQLite index at ``<root>/.cloneone/library.sqlite``."""

    def __init__(self, root: Path, *, read_only: bool = False):
        self.root = Path(root)
        self.read_only = read_only
        self.path = index_path(self.root)
        self._lock = threading.RLock()
        if read_only:
            self._connection = sqlite3.connect(
                f"file:{self.path}?mode=ro", uri=True, check_same_thread=False
            )
            self._refuse_newer_index()
        else:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self._connection = sqlite3.connect(self.path, check_same_thread=False)
            try:
                self._prepare()
            except sqlite3.Error:
                self._connection.close()
                raise

    def _prepare(self) -> None:
        self._connection.execute("PRAGMA journal_mode=WAL")
        if self._refuse_newer_index() == 1:
            self._upgrade_from_v1()
        self._connection.executescript(_SCHEMA)
        self._connection.execute(
            "INSERT OR IGNORE INTO meta (key, value) VALUES ('schema_version', ?)",
            (str(SCHEMA_VERSION),),
        )
        self._connection.commit()

    def _stored_version(self) -> int | None:
        """The schema version written in the index, or None for a new index."""
        has_meta = self._connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'meta'"
        ).fetchone()
        if not has_meta:
            return None
        row = self._connection.execute(
            "SELECT value FROM meta WHERE key = 'schema_version'"
        ).fetchone()
        return int(row[0]) if row else None

    def _refuse_newer_index(self) -> int | None:
        version = self._stored_version()
        if version is not None and version > SCHEMA_VERSION:
            self._connection.close()
            raise IndexVersionError(
                "This library was last opened by a newer CloneOne. Update CloneOne to open it."
            )
        return version

    def _upgrade_from_v1(self) -> None:
        """Schema 1 kept every path unique, so a missing item blocked its name forever."""
        columns = ", ".join(_COLUMNS)
        self._connection.executescript(
            "BEGIN;"
            "ALTER TABLE items RENAME TO items_v1;"
            "DROP INDEX IF EXISTS items_sha256;"
            + _ITEMS_TABLE
            # Only _COLUMNS, the dataclass field names, is interpolated.
            + f"INSERT INTO items ({columns}) SELECT {columns} FROM items_v1;"  # nosec B608
            "DROP TABLE items_v1;"
            "UPDATE meta SET value = '2' WHERE key = 'schema_version';"
            "COMMIT;"
        )

    # -- helpers -----------------------------------------------------------

    def _writable(self) -> None:
        if self.read_only:
            raise PermissionError("This library is open read-only.")

    def _query(self, sql: str, parameters: Sequence = ()) -> list[tuple]:
        with self._lock:
            return self._connection.execute(sql, tuple(parameters)).fetchall()

    def _write(self, sql: str, parameters: Sequence = ()) -> None:
        self._writable()
        with self._lock:
            self._connection.execute(sql, tuple(parameters))
            self._connection.commit()

    @staticmethod
    def _record(row: tuple) -> ItemRecord:
        values = dict(zip(_COLUMNS, row))
        values["starred"] = bool(values["starred"])
        values["tags"] = tuple(json.loads(values["tags"] or "[]"))
        return ItemRecord(**values)

    def _records(self, where: str, parameters: Sequence = ()) -> list[ItemRecord]:
        rows = self._query(
            # _COLUMNS is the dataclass field names and every caller passes a
            # literal `where`; the values themselves are bound to ?.
            f"SELECT {', '.join(_COLUMNS)} FROM items WHERE {where} "  # nosec B608
            "ORDER BY name COLLATE NOCASE, rel_path",
            parameters,
        )
        return [self._record(row) for row in rows]

    def _active_clause(self) -> str:
        return "status IN (" + ", ".join(f"'{status}'" for status in ACTIVE_STATUSES) + ")"

    # -- items -------------------------------------------------------------

    def schema_version(self) -> int:
        rows = self._query("SELECT value FROM meta WHERE key = 'schema_version'")
        return int(rows[0][0]) if rows else 0

    def upsert_item(self, record: ItemRecord) -> None:
        values = [getattr(record, column) for column in _COLUMNS]
        values[_COLUMNS.index("starred")] = int(record.starred)
        values[_COLUMNS.index("tags")] = json.dumps(list(record.tags))
        placeholders = ", ".join("?" for _ in _COLUMNS)
        updates = ", ".join(
            f"{column} = excluded.{column}" for column in _COLUMNS if column != "item_id"
        )
        self._write(
            # _COLUMNS, ? placeholders counted from it, and column names in
            # the update clause: no caller value reaches the statement text.
            f"INSERT INTO items ({', '.join(_COLUMNS)}) VALUES ({placeholders}) "  # nosec B608
            f"ON CONFLICT(item_id) DO UPDATE SET {updates}",
            values,
        )

    def get(self, item_id: str) -> ItemRecord | None:
        found = self._records("item_id = ?", (item_id,))
        return found[0] if found else None

    def by_path(self, rel_path: str) -> ItemRecord | None:
        """The item that holds this path now; missing items hold none."""
        found = self._records("rel_path = ? AND status != 'missing'", (rel_path,))
        return found[0] if found else None

    def by_hash(self, sha256: str) -> list[ItemRecord]:
        return self._records("sha256 = ? AND sha256 != ''", (sha256,))

    def in_folder(self, rel_folder: str) -> list[ItemRecord]:
        folder = rel_folder.strip("/")
        if folder:
            candidates = self._records(
                f"rel_path LIKE ? ESCAPE '\\' AND {self._active_clause()}",
                (_escape_like(folder) + "/%",),
            )
            prefix = folder + "/"
            return [record for record in candidates if "/" not in record.rel_path[len(prefix) :]]
        return [
            record for record in self._records(self._active_clause()) if "/" not in record.rel_path
        ]

    def all_items(self) -> list[ItemRecord]:
        return self._records("1 = 1")

    def delete(self, item_id: str) -> None:
        self._writable()
        with self._lock:
            for sql in (
                "DELETE FROM items WHERE item_id = ?",
                "DELETE FROM links WHERE from_id = ? OR to_id = ?",
                "DELETE FROM history WHERE item_id = ?",
                "DELETE FROM opened WHERE item_id = ?",
            ):
                self._connection.execute(sql, (item_id,) * sql.count("?"))
            self._connection.commit()

    # -- user data ---------------------------------------------------------

    def set_star(self, item_id: str, starred: bool) -> None:
        self._write("UPDATE items SET starred = ? WHERE item_id = ?", (int(bool(starred)), item_id))

    def set_tags(self, item_id: str, tags: Sequence[str]) -> None:
        cleaned = [str(tag).strip() for tag in tags if str(tag).strip()]
        self._write("UPDATE items SET tags = ? WHERE item_id = ?", (json.dumps(cleaned), item_id))

    def set_notes(self, item_id: str, notes: str) -> None:
        self._write("UPDATE items SET notes = ? WHERE item_id = ?", (str(notes or ""), item_id))

    def starred(self) -> list[ItemRecord]:
        return self._records(f"starred = 1 AND {self._active_clause()}")

    # -- links and history -------------------------------------------------

    def add_link(self, from_id: str, to_id: str, relation: str) -> None:
        self._write(
            "INSERT OR IGNORE INTO links (from_id, to_id, relation) VALUES (?, ?, ?)",
            (from_id, to_id, relation),
        )

    def links_for(self, item_id: str) -> list[Link]:
        rows = self._query(
            "SELECT from_id, to_id, relation FROM links WHERE from_id = ? OR to_id = ? "
            "ORDER BY rowid",
            (item_id, item_id),
        )
        return [Link(*row) for row in rows]

    def add_history(self, item_id: str, text: str, at: str | None = None) -> None:
        self._write(
            "INSERT INTO history (item_id, at, text) VALUES (?, ?, ?)",
            (item_id, at or utc_now(), text),
        )

    def history_for(self, item_id: str) -> list[HistoryEntry]:
        rows = self._query(
            "SELECT at, text FROM history WHERE item_id = ? ORDER BY at, id", (item_id,)
        )
        return [HistoryEntry(*row) for row in rows]

    # -- smart folders and search ------------------------------------------

    def record_opened(self, item_id: str, at: str | None = None) -> None:
        self._write(
            "INSERT INTO opened (item_id, at) VALUES (?, ?) "
            "ON CONFLICT(item_id) DO UPDATE SET at = excluded.at",
            (item_id, at or utc_now()),
        )

    def recent(self, since_iso: str) -> list[ItemRecord]:
        """What was made, changed or opened since then, and since it was cleared.

        Clearing Recent moves the line forward; it touches no file and deletes
        nothing, so an item clearing hides is still in its folder and comes
        back to this list the next time it is opened.
        """

        since_epoch = datetime.fromisoformat(since_iso).timestamp()
        where = (
            # _active_clause quotes the ACTIVE_STATUSES constant; the dates
            # are bound to ?.
            f"{self._active_clause()} AND (mtime >= ? OR created_at >= ? OR item_id IN "  # nosec B608
            "(SELECT item_id FROM opened WHERE at >= ?))"
        )
        parameters: list = [since_epoch, since_iso, since_iso]
        cleared = self.get_meta("recent_cleared_at")
        if cleared:
            # Since the list was cleared, and not at the moment it was: an
            # item has to be touched again to come back.
            where += (
                " AND (mtime > ? OR created_at > ? OR item_id IN "
                "(SELECT item_id FROM opened WHERE at > ?))"
            )
            parameters += [datetime.fromisoformat(cleared).timestamp(), cleared, cleared]
        return self._records(where, parameters)

    def get_meta(self, key: str, default: str = "") -> str:
        row = self._query("SELECT value FROM meta WHERE key = ?", (key,))
        return row[0][0] if row else default

    def set_meta(self, key: str, value: str) -> None:
        self._write(
            "INSERT INTO meta (key, value) VALUES (?, ?) "
            "ON CONFLICT(key) DO UPDATE SET value = excluded.value",
            (key, value),
        )

    def clear_recent(self, when: str | None = None) -> None:
        """Forget what has been opened, and start the list again from now.

        The mark is kept to the microsecond: a file written in the same
        second as the clear must not survive it on a rounding.
        """

        self._write("DELETE FROM opened", ())
        moment = when or datetime.now(UTC).isoformat()
        self.set_meta("recent_cleared_at", moment)

    def clear_stars(self) -> int:
        """Unstar everything. Returns how many were starred."""

        starred = len(self.starred())
        self._write("UPDATE items SET starred = 0 WHERE starred = 1", ())
        return starred

    def search(self, text: str) -> list[ItemRecord]:
        needle = str(text or "").strip().casefold()
        if not needle:
            return []
        return [
            record
            for record in self._records(self._active_clause())
            if needle
            in " ".join(
                (
                    record.name,
                    record.description,
                    record.search_text,
                    " ".join(record.tags),
                    record.notes,
                )
            ).casefold()
        ]

    def close(self) -> None:
        with self._lock:
            self._connection.close()
