"""Opening the library at launch, and what happens when it cannot be opened."""

import sqlite3
from contextlib import closing
from datetime import datetime
from pathlib import Path

import pytest

from cloneone.desktop.app import (
    LibraryUnavailable,
    describe_problem,
    open_library,
    open_library_with_help,
)
from cloneone.desktop.backups import backup_index
from cloneone.desktop.library_index import index_path
from cloneone.desktop.library_store import LibraryStore
from cloneone.desktop.paths import DesktopSettings, load_settings


def _close(opened):
    lock, _state, store = opened[:3]
    store.index.close()
    lock.release()


def test_open_library_creates_and_locks_a_new_library(tmp_path):
    opened = open_library(tmp_path / "Lib")
    try:
        _lock, state, store = opened
        assert not state.read_only and not store.read_only
        assert index_path(tmp_path / "Lib").is_file()
    finally:
        _close(opened)


def test_an_unreachable_location_is_explained(tmp_path):
    blocker = tmp_path / "not a folder"
    blocker.write_text("x", encoding="utf-8")
    with pytest.raises(LibraryUnavailable) as problem:
        open_library(blocker / "Lib")
    assert str(problem.value)


def test_a_drive_that_is_not_connected_is_named():
    root = Path("/Volumes/No Such Drive 7f3a/CloneOne Library")
    reason = describe_problem(root, PermissionError(13, "Permission denied"))
    assert reason == "The drive “No Such Drive 7f3a” is not connected."


def test_a_damaged_index_is_set_aside_and_rebuilt_with_user_data(tmp_path):
    root = tmp_path / "Lib"
    store = LibraryStore.open(root)
    project = store.create_project("P")
    record = store.new_sequence(project, "EGFP", "ATGGTGAGCAAGGGCGAGGAG" * 5)
    store.index.set_star(record.item_id, True)
    store.index.set_notes(record.item_id, "box 12")
    backup_index(root, datetime.now().astimezone().date())
    store.index.close()
    for leftover in index_path(root).parent.glob("library.sqlite-*"):
        leftover.unlink()
    index_path(root).write_bytes(b"this is not a database " * 200)

    opened = open_library(root)
    try:
        rebuilt = opened[2].index.by_path(record.rel_path)
        assert (rebuilt.starred, rebuilt.notes) == (True, "box 12")
        assert list(index_path(root).parent.glob("library-damaged-*.sqlite"))
    finally:
        _close(opened)


def test_an_index_from_a_newer_cloneone_is_explained_and_the_lock_released(tmp_path):
    root = tmp_path / "Lib"
    LibraryStore.open(root).index.close()
    with closing(sqlite3.connect(index_path(root))) as connection:
        connection.execute("UPDATE meta SET value = '99' WHERE key = 'schema_version'")
        connection.commit()
    with pytest.raises(LibraryUnavailable, match="newer CloneOne"):
        open_library(root)
    assert not (root / ".cloneone" / "lock").exists()


def test_startup_asks_until_the_library_opens(tmp_path):
    blocker = tmp_path / "not a folder"
    blocker.write_text("x", encoding="utf-8")
    settings_path = tmp_path / "settings.json"
    answers = iter(["retry", tmp_path / "Other"])
    asked = []

    def ask(root, reason):
        asked.append((root, reason))
        return next(answers)

    opened = open_library_with_help(
        DesktopSettings(library_root=blocker / "Lib"), ask, settings_path=settings_path
    )
    try:
        settings = opened[3]
        assert settings.library_root == tmp_path / "Other"
        assert load_settings(settings_path).library_root == tmp_path / "Other"
        assert [root for root, _reason in asked] == [blocker / "Lib", blocker / "Lib"]
    finally:
        _close(opened)


def test_startup_quit_opens_nothing(tmp_path):
    blocker = tmp_path / "not a folder"
    blocker.write_text("x", encoding="utf-8")
    opened = open_library_with_help(
        DesktopSettings(library_root=blocker / "Lib"),
        lambda _root, _reason: "quit",
        settings_path=tmp_path / "settings.json",
    )
    assert opened is None
