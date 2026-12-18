"""First launch, Settings and copying old CloneOne projects."""

from pathlib import Path

import pytest
from PySide6.QtWidgets import QMessageBox

from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.old_projects import (
    copy_old_projects,
    find_old_projects,
    should_offer_old_projects,
)
from cloneone.desktop.paths import DesktopSettings, load_settings
from cloneone.desktop.settings_dialog import SettingsDialog


@pytest.fixture
def old_home(tmp_path):
    home = tmp_path / "home"
    projects = home / "CloneOne_projects"
    (projects / "GFP project").mkdir(parents=True)
    (projects / "GFP project" / "EGFP.fasta").write_text(">EGFP\nATGGTGAGCAAGGGCGAGGAG\n", encoding="utf-8")
    (projects / "GFP project" / ".cloneone_project.json").write_text("{}", encoding="utf-8")
    (projects / "Old vectors").mkdir()
    (projects / ".hidden").mkdir()
    return home


def test_find_old_projects_skips_hidden(old_home):
    assert [p.name for p in find_old_projects(old_home)] == ["GFP project", "Old vectors"]
    assert find_old_projects(old_home / "nobody") == []


def test_copy_old_projects_never_moves(old_home, library):
    library.create_project("GFP project")
    copied = copy_old_projects(library, find_old_projects(old_home))
    assert copied == ["GFP project 2", "Old vectors"]
    assert (old_home / "CloneOne_projects" / "GFP project" / "EGFP.fasta").exists()
    assert [r.name for r in library.items_in("Sequence Library/GFP project 2")] == ["EGFP"]
    assert not (library.root / "GFP project 2" / ".cloneone_project.json").exists()


def test_old_projects_offered_once(old_home, tmp_path):
    settings = DesktopSettings(library_root=tmp_path / "Lib")
    assert should_offer_old_projects(settings, old_home) is True
    assert (
        should_offer_old_projects(
            DesktopSettings(library_root=tmp_path / "Lib", offered_old_projects=True), old_home
        )
        is False
    )
    assert should_offer_old_projects(settings, tmp_path / "empty-home") is False


def test_offer_copies_on_yes_and_remembers(qtbot, library, old_home, tmp_path):
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    settings_file = tmp_path / "settings.json"
    w.offer_old_projects(
        find_old_projects(old_home), DesktopSettings(library_root=library.root), settings_file
    )
    box = w.active_dialog
    assert "CloneOne_projects" in box.informativeText()
    box.copy_button.click()
    assert "Sequence Library/GFP project" in list(w.sidebar.keys())
    assert load_settings(settings_file).offered_old_projects is True


def test_settings_show_location_and_icloud_warning(qtbot, tmp_path):
    home = tmp_path / "home"
    (home / "Library/Mobile Documents/com~apple~CloudDocs/Documents").mkdir(parents=True)
    dialog = SettingsDialog(DesktopSettings(library_root=home / "Documents" / "Lib"), home=home)
    qtbot.addWidget(dialog)
    dialog.show()
    assert dialog.location_label.text().endswith(str(Path("Documents") / "Lib"))
    assert dialog.icloud_warning.isVisible()
    dialog.set_location(tmp_path / "Lab drive" / "Lib")
    assert not dialog.icloud_warning.isVisible()
    assert dialog.settings().library_root == tmp_path / "Lab drive" / "Lib"


def test_changing_location_saves_and_offers_restart(qtbot, library, tmp_path, monkeypatch):
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    settings_file = tmp_path / "settings.json"
    restarted = []
    monkeypatch.setattr(w, "restart_app", lambda: restarted.append(True))
    old_file = library.root / "keep.txt"
    old_file.write_text("x", encoding="utf-8")
    w.apply_settings(DesktopSettings(library_root=tmp_path / "New Lib"), settings_file)
    assert load_settings(settings_file).library_root == tmp_path / "New Lib"
    box = w.active_dialog
    assert isinstance(box, QMessageBox)
    box.restart_button.click()
    assert restarted == [True]
    assert old_file.exists()


def test_empty_library_opens_on_nothing_and_offers_a_first_project(qtbot, library):
    w = MainWindow(library, lock_state=LockState(False, ""))
    qtbot.addWidget(w)
    w.show()
    assert w.centre_tabs.count() == 0
    assert w.centre_area.currentWidget() is w.empty_centre
    assert "Nothing is open" in w.empty_centre.text()
    assert w.toolbar_actions["new_project"].isEnabled()
    assert w.status_text() == "0 items in Welcome to CloneOne"
