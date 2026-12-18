import json
import shutil
import time
from datetime import date, timedelta

from cloneone.desktop import host
from cloneone.desktop.backups import KEEP_BACKUPS, backup_index, restore_user_data
from cloneone.desktop.library_store import LibraryStore
from cloneone.desktop.lock import STALE_AFTER_SECONDS, LibraryLock

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


def _dead_pid():
    # Never os.kill(pid, 0) here: on Windows that ends the process it names.
    pid = 999_999
    while host.process_alive(pid):
        pid -= 1
    return pid


def test_first_acquire_is_writable(tmp_path):
    state = LibraryLock(tmp_path, user="sayed", host="mac-a").acquire()
    assert state.read_only is False
    assert (tmp_path / ".cloneone" / "lock").is_file()


def test_second_acquire_is_read_only_and_names_holder(tmp_path):
    first = LibraryLock(tmp_path, user="sayed", host="mac-a")
    first.acquire()
    state = LibraryLock(tmp_path, user="lab", host="mac-a").acquire()
    assert state.read_only is True
    assert state.holder == "sayed on mac-a"


def test_stale_lock_is_taken_over(tmp_path):
    now = time.time()
    LibraryLock(tmp_path, user="sayed", host="mac-b").acquire(now=now - STALE_AFTER_SECONDS - 1)
    state = LibraryLock(tmp_path, user="lab", host="mac-a").acquire(now=now)
    assert state.read_only is False
    assert json.loads((tmp_path / ".cloneone" / "lock").read_text(encoding="utf-8"))["user"] == "lab"


def test_fresh_lock_from_other_mac_is_respected(tmp_path):
    now = time.time()
    LibraryLock(tmp_path, user="sayed", host="mac-b").acquire(now=now - 30)
    assert LibraryLock(tmp_path, user="lab", host="mac-a").acquire(now=now).read_only is True


def test_lock_of_dead_local_process_is_taken_over(tmp_path):
    LibraryLock(tmp_path, user="sayed", host="mac-a", pid=_dead_pid()).acquire()
    assert LibraryLock(tmp_path, user="sayed", host="mac-a").acquire().read_only is False


def test_heartbeat_updates_time(tmp_path):
    lock = LibraryLock(tmp_path, user="sayed", host="mac-a")
    lock.acquire(now=100.0)
    lock.heartbeat(now=200.0)
    assert json.loads((tmp_path / ".cloneone" / "lock").read_text(encoding="utf-8"))["heartbeat"] == 200.0


def test_release_removes_lock_only_when_ours(tmp_path):
    ours = LibraryLock(tmp_path, user="sayed", host="mac-a")
    ours.acquire()
    other = LibraryLock(tmp_path, user="lab", host="mac-a")
    other.acquire()
    other.release()
    assert (tmp_path / ".cloneone" / "lock").exists()
    ours.release()
    assert not (tmp_path / ".cloneone" / "lock").exists()


def test_backup_once_per_day(tmp_path):
    store = LibraryStore.open(tmp_path)
    today = date(2026, 10, 30)
    first = backup_index(tmp_path, today)
    assert first == tmp_path / ".cloneone" / "backups" / "library-2026-10-30.sqlite"
    assert first.is_file()
    assert backup_index(tmp_path, today) is None
    store.index.close()


def test_backups_pruned_to_14(tmp_path):
    store = LibraryStore.open(tmp_path)
    start = date(2026, 10, 1)
    for day in range(20):
        backup_index(tmp_path, start + timedelta(days=day))
    backups = sorted((tmp_path / ".cloneone" / "backups").iterdir())
    assert KEEP_BACKUPS == 14
    assert len(backups) == 14
    assert backups[0].name == "library-2026-10-07.sqlite"
    store.index.close()


def test_restore_user_data_after_index_loss(tmp_path):
    store = LibraryStore.open(tmp_path)
    project = store.create_project("P")
    vector = store.new_sequence(project, "vector", EGFP, topology="circular")
    construct = store.new_sequence(project, "construct", EGFP + "AAA")
    store.index.set_star(vector.item_id, True)
    store.index.set_tags(vector.item_id, ["vector", "E. coli"])
    store.index.set_notes(vector.item_id, "Kanamycin 50 µg/mL")
    store.index.add_link(construct.item_id, vector.item_id, "made from")
    backup_index(tmp_path, date(2026, 10, 30))
    store.index.close()
    for suffix in ("", "-wal", "-shm"):
        (tmp_path / ".cloneone" / f"library.sqlite{suffix}").unlink(missing_ok=True)

    rebuilt = LibraryStore.open(tmp_path)
    rebuilt.scan()
    assert restore_user_data(tmp_path) is True
    new_vector = rebuilt.index.by_path("Sequence Library/P/vector.gb")
    new_construct = rebuilt.index.by_path("Sequence Library/P/construct.gb")
    assert (new_vector.starred, new_vector.tags, new_vector.notes) == (
        True,
        ("vector", "E. coli"),
        "Kanamycin 50 µg/mL",
    )
    assert [(link.from_id, link.to_id) for link in rebuilt.index.links_for(new_vector.item_id)] == [
        (new_construct.item_id, new_vector.item_id)
    ]
    assert "Created as a new sequence" in [
        h.text for h in rebuilt.index.history_for(new_vector.item_id)
    ]
    rebuilt.index.close()


def test_restore_without_backup_returns_false(tmp_path):
    store = LibraryStore.open(tmp_path)
    assert restore_user_data(tmp_path) is False
    store.index.close()


def test_heartbeat_survives_an_unreachable_library(tmp_path):
    lock = LibraryLock(tmp_path / "Lib")
    lock.acquire()
    shutil.rmtree(tmp_path / "Lib")
    (tmp_path / "Lib").write_text("the drive went away", encoding="utf-8")
    lock.heartbeat()
