import time

import pytest

from cloneone.desktop.library_index import SCHEMA_VERSION, ItemRecord, LibraryIndex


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


def test_new_index_creates_schema_v1(tmp_path, index):
    assert (tmp_path / ".cloneone" / "library.sqlite").is_file()
    assert SCHEMA_VERSION == 1
    assert index.schema_version() == 1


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
    old = time.time() - 30 * 86400
    index.upsert_item(_item("old", "old.gb", mtime=old, created_at="2026-01-01T00:00:00+00:00"))
    index.upsert_item(
        _item("opened", "opened.gb", mtime=old, created_at="2026-01-01T00:00:00+00:00")
    )
    index.upsert_item(
        _item("changed", "changed.gb", mtime=time.time(), created_at="2026-01-01T00:00:00+00:00")
    )
    index.record_opened("opened", "2026-10-30T09:00:00+00:00")
    since = "2026-10-23T00:00:00+00:00"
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
