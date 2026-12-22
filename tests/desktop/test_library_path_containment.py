"""The library index is a file on disk, so its paths are not trusted.

A record that carries ``..`` segments or an absolute path must not let any
library operation read, move or delete a file the library does not own. The
index can be edited in a SQLite browser, corrupted, or arrive in a library
folder shared over a network drive, so each of these is reachable without any
defect in CloneOne itself.

Finding 1 of docs/EXTERNAL_AUDIT_2026-12-22-PERPLEXITY.md.
"""

from __future__ import annotations

from dataclasses import replace

import pytest

ESCAPES = [
    "Trash/../../outside.gb",
    "Sequence Library/../../outside.gb",
    "../outside.gb",
]


def _item(library):
    """One real sequence item, saved the way the application saves it."""
    project = library.create_project("Containment")
    return library.new_sequence(project, "Insert", "ATGGTGAGCAAGGGCGAGGAG")


def _point_outside(library, record, rel_path, *, status="ok"):
    """Rewrite the record's path the way a tampered or corrupt index would."""
    tampered = replace(record, rel_path=rel_path, status=status)
    library.index.upsert_item(tampered)
    return tampered


@pytest.mark.parametrize("rel_path", ESCAPES)
def test_path_of_refuses_a_record_pointing_outside(library, record_sequence, rel_path):
    _point_outside(library, record_sequence, rel_path)
    with pytest.raises(PermissionError):
        library.path_of(record_sequence.item_id)


def test_path_of_refuses_an_absolute_record_path(library, record_sequence, tmp_path):
    # root / "/etc/passwd" is "/etc/passwd": an absolute segment replaces the root.
    outside = tmp_path / "outside.gb"
    outside.write_text("secret", encoding="utf-8")
    _point_outside(library, record_sequence, str(outside))
    with pytest.raises(PermissionError):
        library.path_of(record_sequence.item_id)
    assert outside.is_file()


def test_empty_trash_leaves_a_file_outside_the_library_alone(
    library, record_sequence, tmp_path
):
    """The clearest case in the finding: Trash/../.. passed the old check.

    The old guard only asked whether the first segment was "Trash", which a
    record escaping through Trash satisfies.
    """
    # tmp_path is the parent of the library root, so Trash/../.. leaves the library.
    victim = tmp_path / "victim.gb"
    victim.write_text("not the library's file", encoding="utf-8")
    _point_outside(
        library, record_sequence, f"Trash/../../{victim.name}", status="trashed"
    )
    with pytest.raises(PermissionError):
        library.empty_trash()
    assert victim.is_file(), "Empty Trash deleted a file outside the library"


def test_rename_refuses_a_record_pointing_outside(library, record_sequence, tmp_path):
    outside = tmp_path / "outside.gb"
    outside.write_text("secret", encoding="utf-8")
    _point_outside(library, record_sequence, f"Trash/../../{outside.name}")
    with pytest.raises(PermissionError):
        library.rename_item(record_sequence.item_id, "Renamed")
    assert outside.is_file()


def test_move_refuses_a_record_pointing_outside(library, record_sequence, tmp_path):
    outside = tmp_path / "outside.gb"
    outside.write_text("secret", encoding="utf-8")
    _point_outside(library, record_sequence, f"Trash/../../{outside.name}")
    destination = library.create_folder("Sequence Library", "Elsewhere")
    with pytest.raises(PermissionError):
        library.move_items([record_sequence.item_id], destination)
    assert outside.is_file()


def test_trash_refuses_a_record_pointing_outside(library, record_sequence, tmp_path):
    outside = tmp_path / "outside.gb"
    outside.write_text("secret", encoding="utf-8")
    _point_outside(library, record_sequence, f"Trash/../../{outside.name}")
    with pytest.raises(PermissionError):
        library.trash_items([record_sequence.item_id])
    assert outside.is_file()


def test_duplicate_refuses_a_record_pointing_outside(library, record_sequence, tmp_path):
    outside = tmp_path / "outside.gb"
    outside.write_text("secret", encoding="utf-8")
    _point_outside(library, record_sequence, f"Trash/../../{outside.name}")
    with pytest.raises(PermissionError):
        library.duplicate_item(record_sequence.item_id)


def test_put_back_refuses_an_original_path_outside(library, record_sequence, tmp_path):
    """put_back writes to original_rel_path, which is indexed and equally untrusted."""
    library.trash_items([record_sequence.item_id])
    trashed = library.index.get(record_sequence.item_id)
    library.index.upsert_item(
        replace(trashed, original_rel_path=f"Trash/../../{tmp_path.name}/restored.gb")
    )
    with pytest.raises(PermissionError):
        library.put_back([record_sequence.item_id])


def test_a_real_item_is_unaffected(library, record_sequence):
    """The guard must not change anything about an ordinary library item."""
    path = library.path_of(record_sequence.item_id)
    assert path.is_file()
    assert path == library.root / record_sequence.rel_path
    renamed = library.rename_item(record_sequence.item_id, "Renamed insert")
    assert (library.root / renamed.rel_path).is_file()


def test_empty_trash_still_deletes_real_trashed_items(library, record_sequence):
    library.trash_items([record_sequence.item_id])
    trashed = library.index.get(record_sequence.item_id)
    assert (library.root / trashed.rel_path).is_file()
    assert library.empty_trash() == 1
    assert not (library.root / trashed.rel_path).exists()
    assert library.index.get(record_sequence.item_id) is None


@pytest.fixture
def record_sequence(library):
    return _item(library)
