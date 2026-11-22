import sqlite3
from contextlib import closing
from datetime import UTC

import pytest

from cloneone.desktop.library_index import (
    SCHEMA_VERSION,
    IndexVersionError,
    ItemRecord,
    LibraryIndex,
    index_path,
)


def _item(item_id, rel_path, **fields):
    return ItemRecord(
        item_id=item_id,
        rel_path=rel_path,
        name=rel_path.rsplit("/", 1)[-1].rsplit(".", 1)[0],
        **fields,
    )


@pytest.fixture
def index(tmp_path):
    idx = LibraryIndex(tmp_path)
    yield idx
    idx.close()


def test_new_index_creates_schema_v2(tmp_path, index):
    assert (tmp_path / ".cloneone" / "library.sqlite").is_file()
    assert SCHEMA_VERSION == 2
    assert index.schema_version() == 2


def test_missing_items_do_not_hold_their_path(index):
    index.upsert_item(_item("a", "P/x.gb", status="missing"))
    index.upsert_item(_item("b", "P/x.gb"))
    index.upsert_item(_item("c", "P/x.gb", status="missing"))
    assert index.by_path("P/x.gb").item_id == "b"
    with pytest.raises(sqlite3.IntegrityError):
        index.upsert_item(_item("d", "P/x.gb"))


# The items table as CloneOne for Mac first wrote it (schema 1).
_V1_SCHEMA = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE items (
    item_id TEXT PRIMARY KEY, rel_path TEXT NOT NULL UNIQUE, name TEXT NOT NULL,
    kind TEXT NOT NULL, size INTEGER NOT NULL, mtime REAL NOT NULL, sha256 TEXT NOT NULL,
    type_label TEXT NOT NULL, length INTEGER, unit TEXT NOT NULL, topology TEXT NOT NULL,
    description TEXT NOT NULL, search_text TEXT NOT NULL, created_at TEXT NOT NULL,
    created_by TEXT NOT NULL, starred INTEGER NOT NULL, tags TEXT NOT NULL, notes TEXT NOT NULL,
    status TEXT NOT NULL, error TEXT NOT NULL, original_rel_path TEXT NOT NULL
);
CREATE INDEX items_sha256 ON items (sha256);
CREATE TABLE links (from_id TEXT NOT NULL, to_id TEXT NOT NULL, relation TEXT NOT NULL,
    UNIQUE (from_id, to_id, relation));
CREATE TABLE history (id INTEGER PRIMARY KEY AUTOINCREMENT, item_id TEXT NOT NULL,
    at TEXT NOT NULL, text TEXT NOT NULL);
CREATE TABLE opened (item_id TEXT PRIMARY KEY, at TEXT NOT NULL);
INSERT INTO meta VALUES ('schema_version', '1');
INSERT INTO items VALUES ('a', 'P/x.gb', 'x', 'sequence', 10, 1.0, 'abc', 'Linear DNA', 100,
    'bp', 'linear', '', '', '2026-10-30T10:00:00+00:00', 'Imported', 1, '["vector"]',
    'box 12', 'missing', '', '');
INSERT INTO history (item_id, at, text) VALUES ('a', '2026-10-30T10:00:00+00:00', 'Imported');
"""


def test_version_1_index_is_upgraded_and_keeps_its_data(tmp_path):
    path = index_path(tmp_path)
    path.parent.mkdir(parents=True)
    with closing(sqlite3.connect(path)) as connection:
        connection.executescript(_V1_SCHEMA)
    upgraded = LibraryIndex(tmp_path)
    try:
        assert upgraded.schema_version() == 2
        record = upgraded.get("a")
        assert (record.notes, record.tags, record.starred) == ("box 12", ("vector",), True)
        assert [h.text for h in upgraded.history_for("a")] == ["Imported"]
        assert upgraded.by_hash("abc") == [record]
        upgraded.upsert_item(_item("b", "P/x.gb"))
        assert upgraded.by_path("P/x.gb").item_id == "b"
    finally:
        upgraded.close()


def test_index_from_a_newer_cloneone_is_refused(tmp_path, index):
    index._write("UPDATE meta SET value = '99' WHERE key = 'schema_version'")
    with pytest.raises(IndexVersionError, match="newer CloneOne"):
        LibraryIndex(tmp_path)
    with pytest.raises(IndexVersionError, match="newer CloneOne"):
        LibraryIndex(tmp_path, read_only=True)


def test_upsert_and_lookup_by_path_and_hash(index):
    record = _item(
        "a", "P/Vectors/pUC19.gb", sha256="abc", length=2686, unit="bp", tags=("vector",)
    )
    index.upsert_item(record)
    assert index.get("a") == record
    assert index.by_path("P/Vectors/pUC19.gb") == record
    assert index.by_hash("abc") == [record]
    index.upsert_item(record.__class__(**{**record.__dict__, "name": "pUC19 copy"}))
    assert index.get("a").name == "pUC19 copy"
    assert len(index.all_items()) == 1


def test_in_folder_lists_direct_children_only(index):
    index.upsert_item(_item("a", "P/Vectors/x.gb"))
    index.upsert_item(_item("b", "P/Vectors/Old/y.gb"))
    index.upsert_item(_item("c", "P/Vectors_2/z.gb"))
    index.upsert_item(_item("d", "P/Vectors/gone.gb", status="missing"))
    index.upsert_item(_item("e", "top.gb"))
    assert [r.item_id for r in index.in_folder("P/Vectors")] == ["a"]
    assert [r.item_id for r in index.in_folder("")] == ["e"]


def test_links_are_visible_from_both_ends(index):
    index.upsert_item(_item("a", "a.gb"))
    index.upsert_item(_item("b", "b.gb"))
    index.add_link("b", "a", "made from")
    index.add_link("b", "a", "made from")
    assert [(link.from_id, link.to_id, link.relation) for link in index.links_for("a")] == [
        ("b", "a", "made from")
    ]
    assert index.links_for("b") == index.links_for("a")


def test_history_is_oldest_first(index):
    index.upsert_item(_item("a", "a.gb"))
    index.add_history("a", "Imported from a.gb", at="2026-10-30T10:00:00+00:00")
    index.add_history("a", "Renamed from b", at="2026-10-30T11:00:00+00:00")
    index.add_history("a", "Moved to Trash")
    assert [h.text for h in index.history_for("a")] == [
        "Imported from a.gb",
        "Renamed from b",
        "Moved to Trash",
    ]


def test_search_matches_tags_notes_and_feature_labels(index):
    index.upsert_item(_item("a", "a.gb", search_text="KanR lacI T7 promoter"))
    index.upsert_item(_item("b", "b.gb"))
    index.upsert_item(_item("c", "c.gb"))
    index.upsert_item(_item("t", "Trash/t.gb", search_text="kanr", status="trashed"))
    index.set_tags("b", ["Expression"])
    index.set_notes("c", "Glycerol stock box 4")
    assert [r.item_id for r in index.search("kanr")] == ["a"]
    assert [r.item_id for r in index.search("expression")] == ["b"]
    assert [r.item_id for r in index.search("BOX 4")] == ["c"]


def test_star_tags_and_notes_round_trip(index):
    index.upsert_item(_item("a", "a.gb"))
    index.set_star("a", True)
    index.set_tags("a", ["vector", "E. coli"])
    index.set_notes("a", "Kanamycin 50 µg/mL")
    record = index.get("a")
    assert (record.starred, record.tags, record.notes) == (
        True,
        ("vector", "E. coli"),
        "Kanamycin 50 µg/mL",
    )
    assert [r.item_id for r in index.starred()] == ["a"]


def test_recent_includes_opened_and_modified(index):
    """Every time here is relative to now: a fixed date would age badly.

    The cutoff was once written as a date, and the item meant to be too
    old to list drifted onto it as the calendar moved.
    """

    from datetime import datetime, timedelta

    now = datetime.now(UTC)
    old = (now - timedelta(days=30)).timestamp()
    born = (now - timedelta(days=300)).isoformat()
    index.upsert_item(_item("old", "old.gb", mtime=old, created_at=born))
    index.upsert_item(_item("opened", "opened.gb", mtime=old, created_at=born))
    index.upsert_item(_item("changed", "changed.gb", mtime=now.timestamp(), created_at=born))
    index.record_opened("opened", (now - timedelta(days=2)).isoformat())
    since = (now - timedelta(days=7)).isoformat()
    assert sorted(r.item_id for r in index.recent(since)) == ["changed", "opened"]


def test_delete_removes_links_and_history(index):
    index.upsert_item(_item("a", "a.gb"))
    index.upsert_item(_item("b", "b.gb"))
    index.add_link("a", "b", "made from")
    index.add_history("a", "Imported")
    index.delete("a")
    assert index.get("a") is None
    assert index.links_for("b") == []
    assert index.history_for("a") == []


def test_read_only_index_refuses_writes(tmp_path, index):
    index.upsert_item(_item("a", "a.gb"))
    reader = LibraryIndex(tmp_path, read_only=True)
    try:
        assert reader.get("a") is not None
        with pytest.raises(PermissionError):
            reader.set_star("a", True)
    finally:
        reader.close()
