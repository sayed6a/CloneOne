from cloneone.desktop import host
from cloneone.desktop.paths import (
    DesktopSettings,
    cloud_sync_service,
    default_library_root,
    is_icloud_synced,
    is_onedrive_synced,
    load_settings,
    save_settings,
    support_dir,
)


def _home(monkeypatch, folder):
    monkeypatch.setenv("HOME", str(folder))
    monkeypatch.setenv("USERPROFILE", str(folder))
    monkeypatch.setenv("APPDATA", str(folder / "AppData" / "Roaming"))


def test_default_root_is_documents(monkeypatch, tmp_path):
    _home(monkeypatch, tmp_path)
    assert default_library_root() == tmp_path / "Documents" / "CloneOne Library"


def test_the_support_dir_is_where_settings_live(monkeypatch, tmp_path):
    _home(monkeypatch, tmp_path)
    monkeypatch.setattr(host, "IS_WINDOWS", False)
    assert support_dir() == tmp_path / "Library" / "Application Support" / "CloneOne"


def test_on_windows_settings_live_in_appdata(monkeypatch, tmp_path):
    _home(monkeypatch, tmp_path)
    monkeypatch.setattr(host, "IS_WINDOWS", True)
    assert support_dir() == tmp_path / "AppData" / "Roaming" / "CloneOne"
    monkeypatch.delenv("APPDATA")
    assert support_dir() == tmp_path / "AppData" / "Roaming" / "CloneOne"


def test_onedrive_detection(tmp_path):
    onedrive = tmp_path / "OneDrive - Lab"
    environ = {"OneDriveCommercial": str(onedrive)}
    assert is_onedrive_synced(onedrive / "Documents" / "Lib", environ=environ)
    assert not is_onedrive_synced(tmp_path / "Lab" / "Lib", environ=environ)
    assert not is_onedrive_synced(onedrive / "Lib", environ={})
    assert cloud_sync_service(onedrive / "Lib", home=tmp_path, environ=environ) == "OneDrive"
    assert cloud_sync_service(tmp_path / "Lab", home=tmp_path, environ=environ) is None


def test_cloneone_keeps_no_log_folder():
    """The privacy statement says no log is written; there is no folder for one."""

    from cloneone.desktop import paths

    assert not hasattr(paths, "logs_dir")


def test_icloud_detection(tmp_path):
    (tmp_path / "Library/Mobile Documents/com~apple~CloudDocs/Documents").mkdir(parents=True)
    assert is_icloud_synced(tmp_path / "Documents" / "Lib", home=tmp_path)
    assert is_icloud_synced(
        tmp_path / "Library/Mobile Documents/com~apple~CloudDocs/Lib", home=tmp_path
    )
    assert not is_icloud_synced(tmp_path / "Lab" / "Lib", home=tmp_path)


def test_documents_not_synced_without_icloud_documents(tmp_path):
    assert not is_icloud_synced(tmp_path / "Documents" / "Lib", home=tmp_path)


def test_settings_round_trip(tmp_path):
    settings = DesktopSettings(library_root=tmp_path / "L", offered_old_projects=True)
    save_settings(settings, tmp_path / "settings.json")
    assert load_settings(tmp_path / "settings.json") == settings


def test_missing_or_broken_settings_give_defaults(monkeypatch, tmp_path):
    _home(monkeypatch, tmp_path)
    assert load_settings(tmp_path / "absent.json") == DesktopSettings(
        library_root=default_library_root()
    )
    broken = tmp_path / "broken.json"
    broken.write_text("{not json", encoding="utf-8")
    assert load_settings(broken).library_root == default_library_root()
