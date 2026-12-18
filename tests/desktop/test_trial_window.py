"""The trial in the window: the countdown in the status bar, the key dialog, locked tools."""

from __future__ import annotations

from datetime import UTC, date, datetime, timedelta

import pytest
from PySide6.QtWidgets import QMessageBox

from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.tool_catalog import entry_for_route
from cloneone.desktop.trial_view import TrialKeyDialog
from cloneone.licensing import ed25519
from cloneone.licensing.keys import TrialTerms, make_key
from cloneone.licensing.records import JsonFileStore, RecordBook
from cloneone.licensing.trial import Trial

SEED = bytes(range(32))
PUBLIC = ed25519.public_key(SEED)
ISSUED = date(2027, 1, 10)
KEY = make_key(
    SEED,
    TrialTerms(
        key_id="0011223344556677",
        issued=ISSUED,
        activate_by=ISSUED + timedelta(days=30),
        hard_end=ISSUED + timedelta(days=395),
        days=365,
        name="Dr. Jane Doe",
    ),
)


class Clock:
    def __init__(self):
        self.moment = datetime(2027, 1, 12, 9, 0, tzinfo=UTC)

    def __call__(self):
        return self.moment


@pytest.fixture
def clock():
    return Clock()


@pytest.fixture
def trial(tmp_path, clock):
    return Trial(
        public_key=PUBLIC,
        key_path=tmp_path / "support" / "Trial Key.cloneonekey",
        book=RecordBook([JsonFileStore(tmp_path / "a.json"), JsonFileStore(tmp_path / "b.json")]),
        now=clock,
    )


def _window(qtbot, library, trial=None):
    w = MainWindow(library, lock_state=LockState(False, ""), trial=trial)
    qtbot.addWidget(w)
    return w


def _help_actions(w):
    for menu_action in w.menuBar().actions():
        if menu_action.text() == "Help":
            return [action.text() for action in menu_action.menu().actions()]
    return []


def test_without_a_trial_the_window_is_as_it_was(qtbot, library):
    w = _window(qtbot, library)
    assert not hasattr(w, "trial_button")
    assert "Trial Key…" not in _help_actions(w)
    w.open_tool(entry_for_route("orf-finder"))
    assert w.centre_tabs.count() == 1


def test_without_a_key_the_status_bar_asks_for_one_and_tools_wait(qtbot, library, trial):
    w = _window(qtbot, library, trial)
    assert w.trial_button.parent() is w.statusBar()
    assert not w.trial_button.isHidden()
    assert w.trial_button.text() == "Enter trial key"
    assert w.trial_button.property("level") == "stopped"
    assert "Trial Key…" in _help_actions(w)
    w.open_tool(entry_for_route("orf-finder"))
    assert w.centre_tabs.count() == 0
    assert isinstance(w.active_dialog, QMessageBox)
    assert "untouched" in w.active_dialog.informativeText()


def test_a_key_pasted_in_the_dialog_starts_the_countdown_and_opens_the_tools(qtbot, library, trial):
    w = _window(qtbot, library, trial)
    w.show_trial_dialog()
    dialog = w.active_dialog
    assert isinstance(dialog, TrialKeyDialog)
    dialog.key_field.setPlainText("Your key:\n" + KEY + "\nThanks")
    dialog.use_key()
    assert w.trial_button.text() == "Trial · Dr. Jane Doe · 365 days left"
    assert w.trial_button.property("level") == "quiet"
    w.open_tool(entry_for_route("orf-finder"))
    assert w.centre_tabs.count() == 1


def test_a_wrong_key_is_explained_in_the_dialog(qtbot, library, trial):
    w = _window(qtbot, library, trial)
    w.show_trial_dialog()
    dialog = w.active_dialog
    dialog.key_field.setPlainText(KEY[:-10])
    dialog.use_key()
    assert not dialog.problem_label.isHidden()
    assert "not recognised" in dialog.problem_label.text()
    assert w.trial_button.text() == "Enter trial key"


def test_the_countdown_follows_the_clock_and_the_tools_stop_at_the_end(
    qtbot, library, trial, clock
):
    trial.activate(KEY)
    w = _window(qtbot, library, trial)
    assert w.trial_button.text().endswith("365 days left")
    clock.moment += timedelta(days=345)
    w.refresh_trial_display()
    assert w.trial_button.text().endswith("20 days left")
    assert w.trial_button.property("level") == "warn"
    clock.moment += timedelta(days=20)
    w.refresh_trial_display()
    assert w.trial_button.text() == "Trial ended"
    assert w.trial_button.property("level") == "stopped"
    w.open_tool(entry_for_route("orf-finder"))
    assert w.centre_tabs.count() == 0
    assert "ended on" in w.active_dialog.informativeText()


def test_a_short_code_typed_in_the_dialog_starts_the_trial(qtbot, library, tmp_path, clock):
    from cloneone.licensing.keys import code_hash

    trial = Trial(
        public_key=PUBLIC,
        key_path=tmp_path / "support" / "Trial Key.cloneonekey",
        book=RecordBook([JsonFileStore(tmp_path / "a.json")]),
        codes={code_hash("TEST1234ABCD5678"): KEY},
        now=clock,
    )
    w = _window(qtbot, library, trial)
    w.show_trial_dialog()
    w.active_dialog.key_field.setPlainText("TEST-1234-ABCD-5678")
    w.active_dialog.use_key()
    assert w.trial_button.text() == "Trial · Dr. Jane Doe · 365 days left"


# -- a key file double-clicked in the Finder ------------------------------------


def test_a_key_file_from_the_finder_waits_for_the_window(qtbot, tmp_path):
    from PySide6.QtCore import QObject
    from PySide6.QtGui import QFileOpenEvent

    from cloneone.desktop.trial_view import KeyFileOpener

    opener = KeyFileOpener()
    target = QObject()
    key_file = tmp_path / "Jane.cloneonekey"
    assert opener.eventFilter(target, QFileOpenEvent(str(key_file)))
    assert not opener.eventFilter(target, QFileOpenEvent(str(tmp_path / "plasmid.gb")))
    received = []
    assert opener.deliver_to(received.append) == 1
    assert received == [key_file]
    opener.eventFilter(target, QFileOpenEvent(str(tmp_path / "Second.CLONEONEKEY")))
    assert received[-1].name == "Second.CLONEONEKEY"
    assert opener.pending == []


def test_a_key_file_named_on_the_command_line_waits_for_the_window(tmp_path):
    """Windows starts CloneOne with a double-clicked file's path as an argument."""

    from cloneone.desktop.trial_view import KeyFileOpener

    opener = KeyFileOpener()
    key_file = tmp_path / "Jane.CloneOneKey"
    assert opener.add_from_arguments([str(tmp_path / "plasmid.gb"), str(key_file)]) == 1
    received = []
    assert opener.deliver_to(received.append) == 1
    assert received == [key_file]


def test_windows_keeps_the_trial_in_its_two_files(tmp_path, monkeypatch):
    from cloneone.desktop import host
    from cloneone.desktop.trial_view import default_trial

    monkeypatch.setattr(host, "IS_WINDOWS", True)
    stores = default_trial(tmp_path).book.stores
    assert [type(store) for store in stores] == [JsonFileStore, JsonFileStore]
    monkeypatch.setattr(host, "IS_WINDOWS", False)
    assert len(default_trial(tmp_path).book.stores) == 4


def test_opening_a_key_file_starts_the_trial_and_says_so(qtbot, library, trial, tmp_path):
    w = _window(qtbot, library, trial)
    key_file = tmp_path / "Jane Doe.cloneonekey"
    key_file.write_text("CloneOne trial key for Dr. Jane Doe\n\n" + KEY + "\n", encoding="utf-8")
    w.open_key_file(key_file)
    assert w.trial_button.text() == "Trial · Dr. Jane Doe · 365 days left"
    assert isinstance(w.active_dialog, QMessageBox)
    assert w.active_dialog.text().startswith("Trial key accepted.")


def test_a_bad_or_missing_key_file_is_explained(qtbot, library, trial, tmp_path):
    w = _window(qtbot, library, trial)
    bad = tmp_path / "bad.cloneonekey"
    bad.write_text("nothing here", encoding="utf-8")
    w.open_key_file(bad)
    assert isinstance(w.active_dialog, TrialKeyDialog)
    assert "not recognised" in w.active_dialog.problem_label.text()
    w.open_key_file(tmp_path / "gone.cloneonekey")
    assert "could not be read" in w.active_dialog.text()
    assert w.trial_button.text() == "Enter trial key"


def test_a_key_file_fills_in_the_dialog_already_open(qtbot, library, trial, tmp_path):
    w = _window(qtbot, library, trial)
    first = w.show_trial_dialog()
    assert first.isVisible()
    key_file = tmp_path / "k.cloneonekey"
    key_file.write_text(KEY, encoding="utf-8")
    assert w.show_trial_dialog(key_file.read_text(encoding="utf-8")) is first
    assert w.trial_button.text().endswith("365 days left")


def test_the_privacy_notice_names_every_place_the_trial_is_kept(tmp_path):
    from pathlib import Path

    from cloneone.desktop.trial_view import default_trial
    from cloneone.licensing.records import DefaultsStore, KeychainStore

    root = Path(__file__).resolve().parents[2]
    privacy = " ".join((root / "PRIVACY.md").read_text(encoding="utf-8").split())
    terms = (root / "TERMS.md").read_text(encoding="utf-8")
    assert "no licence check" not in privacy
    assert "CloneOne for Mac: the trial key" in terms

    for store in default_trial(tmp_path).book.stores:
        if isinstance(store, JsonFileStore):
            assert store.path.name in privacy
        elif isinstance(store, KeychainStore | DefaultsStore):
            name = getattr(store, "service", None) or store.domain
            assert f"`{name}`" in privacy
