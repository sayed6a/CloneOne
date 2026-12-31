"""What differs between the Mac and Windows, checked for both on either."""

import os
import subprocess
import sys
from pathlib import Path

import pytest

from cloneone.desktop import host


def test_words_name_the_computer_and_its_file_manager():
    if sys.platform == "win32":
        assert host.THIS_COMPUTER == "this PC"
        assert host.SHOW_IN_FILE_MANAGER == "Show in File Explorer"
        assert host.MONOSPACE_FONT == "Consolas"
    else:
        assert host.THIS_COMPUTER == "this Mac"
        assert host.SHOW_IN_FILE_MANAGER == "Show in Finder"
        assert host.MONOSPACE_FONT == "Menlo"


def test_the_mac_opens_and_reveals_with_open(monkeypatch, tmp_path):
    monkeypatch.setattr(host, "IS_WINDOWS", False)
    calls = []
    run = lambda args, **kwargs: calls.append(args)
    host.open_folder(tmp_path, run=run)
    host.reveal(tmp_path / "a.gb", run=run)
    assert calls == [["open", str(tmp_path)], ["open", "-R", str(tmp_path / "a.gb")]]


def test_windows_opens_with_startfile_and_reveals_in_explorer(monkeypatch, tmp_path):
    monkeypatch.setattr(host, "IS_WINDOWS", True)
    started, calls = [], []
    host.open_folder(tmp_path, run=lambda *a, **k: calls.append(a), startfile=started.append)
    assert started == [str(tmp_path)] and calls == []
    host.reveal(tmp_path / "a.gb", run=lambda args, **kwargs: calls.append(args))
    assert calls == [["explorer", f"/select,{tmp_path / 'a.gb'}"]]


def test_this_process_is_alive_and_a_finished_one_is_not():
    assert host.process_alive(os.getpid())
    finished = subprocess.Popen([sys.executable, "-c", "pass"])
    finished.wait()
    assert not host.process_alive(finished.pid)
    assert not host.process_alive(0)
    assert not host.process_alive(-1)


def test_checking_a_process_does_not_end_it():
    """On Windows os.kill(pid, 0) ends the process; the check must not."""

    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    try:
        assert host.process_alive(child.pid)
        assert child.poll() is None, "checking the process ended it"
    finally:
        child.kill()
        child.wait()


@pytest.mark.skipif(sys.platform != "win32", reason="the Windows kernel check")
def test_the_windows_check_is_the_one_used_on_windows(monkeypatch):
    assert host._windows_process_alive(os.getpid())


def test_support_dir_follows_the_platform(monkeypatch, tmp_path):
    monkeypatch.setenv("APPDATA", str(tmp_path / "Roaming"))
    monkeypatch.setattr(host, "IS_WINDOWS", True)
    assert host.support_dir() == tmp_path / "Roaming" / "CloneOne"
    monkeypatch.setattr(host, "IS_WINDOWS", False)
    assert host.support_dir() == Path.home() / "Library" / "Application Support" / "CloneOne"


def test_dates_drop_the_leading_zero_without_a_unix_only_format():
    from datetime import datetime

    from cloneone.desktop.item_list import day_month_year

    # Naive on purpose: day_month_year formats whatever it is handed, and
    # this asserts the formatting, not a conversion.
    moment = datetime(2026, 12, 7, 9, 5)  # noqa: DTZ001
    assert day_month_year(moment) == "7 Dec 2026"
    assert day_month_year(moment, with_time=True) == "7 Dec 2026, 09:05"
    source = (Path(__file__).resolve().parents[2] / "cloneone" / "desktop").rglob("*.py")
    for path in source:
        code = path.read_text(encoding="utf-8")
        assert 'strftime("%-' not in code and "strftime('%-" not in code, path


def test_a_pending_result_is_kept_under_a_name_windows_accepts(tmp_path):
    from cloneone.desktop_bridge import write_pending_result

    result = write_pending_result(
        data=b"x",
        file_name="ref|NC_000913.3|:c2003606-2002110_orf_candidates.csv",
        mime="text/csv",
        tool_route="orf-finder",
        tool_title="ORF Finder",
        input_ids=[],
        environ={"CLONEONE_LIBRARY_ROOT": str(tmp_path)},
    )
    assert result.file_name == "ref-NC_000913.3-c2003606-2002110_orf_candidates.csv"
    assert not set('<>:"|?*') & set(result.file_name)
    assert result.path.read_bytes() == b"x"
