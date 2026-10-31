"""Daily copies of the library index, and recovery of user data from them."""

from __future__ import annotations

import json
import sqlite3
from contextlib import closing
from datetime import date, datetime
from pathlib import Path

from cloneone.desktop.library_index import INDEX_DIR, LibraryIndex, index_path

KEEP_BACKUPS = 14
BACKUP_DIR = "backups"


def backup_dir(root: Path) -> Path:
    return Path(root) / INDEX_DIR / BACKUP_DIR


def backup_index(root: Path, today: date) -> Path | None:
    """Copy the index once per day and keep the newest 14 copies."""
    source = index_path(root)
    if not source.is_file():
        return None
    folder = backup_dir(root)
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / f"library-{today.isoformat()}.sqlite"
    if target.exists():
        return None
    with closing(sqlite3.connect(source)) as live, closing(sqlite3.connect(target)) as copy:
        live.backup(copy)
    backups = sorted(folder.glob("library-*.sqlite"))
    for old in backups[:-KEEP_BACKUPS]:
        old.unlink()
    return target


def set_aside_damaged_index(root: Path, now: datetime | None = None) -> Path:
    """Move a damaged index out of the way so a scan can rebuild it. Nothing is deleted."""
    source = index_path(root)
    stamp = (now or datetime.now().astimezone()).strftime("%Y-%m-%d-%H%M%S")
    target = source.with_name(f"library-damaged-{stamp}.sqlite")
    for suffix in ("", "-wal", "-shm"):
        part = Path(f"{source}{suffix}")
        if part.exists():
            part.rename(Path(f"{target}{suffix}"))
    return target


def restore_user_data(root: Path) -> bool:
    """After the index was lost and rebuilt by a scan, bring back stars, tags, notes,
    links and history from the newest backup. Items match by path, then by content."""
    backups = sorted(backup_dir(root).glob("library-*.sqlite"))
    if not backups:
        return False
    with closing(sqlite3.connect(f"file:{backups[-1]}?mode=ro", uri=True)) as old:
        items = old.execute(
            "SELECT item_id, rel_path, sha256, starred, tags, notes FROM items"
        ).fetchall()
        links = old.execute("SELECT from_id, to_id, relation FROM links ORDER BY rowid").fetchall()
        history = old.execute("SELECT item_id, at, text FROM history ORDER BY at, id").fetchall()

    index = LibraryIndex(root)
    try:
        id_map: dict[str, str] = {}
        taken: set[str] = set()
        for old_id, rel_path, sha256, starred, tags, notes in items:
            match = index.by_path(rel_path)
            if match is None or match.item_id in taken:
                match = next(
                    (record for record in index.by_hash(sha256) if record.item_id not in taken),
                    None,
                )
            if match is None:
                continue
            taken.add(match.item_id)
            id_map[old_id] = match.item_id
            index.set_star(match.item_id, bool(starred))
            index.set_tags(match.item_id, json.loads(tags or "[]"))
            index.set_notes(match.item_id, notes or "")
        for from_id, to_id, relation in links:
            if from_id in id_map and to_id in id_map:
                index.add_link(id_map[from_id], id_map[to_id], relation)
        for old_id, at, text in history:
            new_id = id_map.get(old_id)
            if new_id is None:
                continue
            existing = {(entry.at, entry.text) for entry in index.history_for(new_id)}
            if (at, text) not in existing:
                index.add_history(new_id, text, at)
    finally:
        index.close()
    return True
