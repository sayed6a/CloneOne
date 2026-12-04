"""The CloneOne.app build script and what the bundle leaves out."""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = ROOT / "packaging" / "CloneOne.spec"


def _build_module():
    spec = importlib.util.spec_from_file_location(
        "build_macos_app", ROOT / "tools" / "build_macos_app.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_pyinstaller_command_uses_spec_and_clean_build(tmp_path):
    build = _build_module()
    command = build.pyinstaller_command(SPEC, tmp_path / "dist", tmp_path / "work")
    assert command[1:3] == ["-m", "PyInstaller"]
    assert str(SPEC) in command
    assert "--clean" in command and "--noconfirm" in command
    assert command[command.index("--distpath") + 1] == str(tmp_path / "dist")
    assert command[command.index("--workpath") + 1] == str(tmp_path / "work")


def test_the_bundle_ships_no_web_server_and_no_browser():
    """Every tool is native, so Streamlit and QtWebEngine stay out of the app."""

    text = SPEC.read_text()
    for needle in ("org.cloneone.desktop", "LSMinimumSystemVersion", "arm64"):
        assert needle in text, needle
    for excluded in (
        '"streamlit"',
        '"cloneone.ui"',
        '"PySide6.QtWebEngineCore"',
        '"PySide6.QtWebEngineWidgets"',
    ):
        assert excluded in text, excluded
    # Nothing the app imports may reach Streamlit or the web pages.
    assert 'collect_data_files("streamlit")' not in text
    assert "copy_metadata" not in text


def test_no_desktop_module_imports_streamlit_or_a_web_page():
    desktop = ROOT / "cloneone" / "desktop"
    for path in desktop.rglob("*.py"):
        source = path.read_text(encoding="utf-8")
        assert "import streamlit" not in source, path
        assert "cloneone.ui" not in source, path


def test_codesign_is_ad_hoc(tmp_path):
    build = _build_module()
    assert build.codesign_command(tmp_path / "CloneOne.app") == [
        "codesign", "--force", "--deep", "--sign", "-", str(tmp_path / "CloneOne.app"),
    ]  # fmt: skip


def test_make_icns_from_the_logo(tmp_path):
    build = _build_module()
    icns = build.make_icns(ROOT / "cloneone" / "assets" / "cloneone_logo.png", tmp_path)
    assert icns.suffix == ".icns" and icns.stat().st_size > 10_000


def test_install_moves_existing_app_to_trash_not_delete(tmp_path):
    build = _build_module()
    new_app = tmp_path / "dist" / "CloneOne.app"
    (new_app / "Contents").mkdir(parents=True)
    (new_app / "Contents" / "new.txt").write_text("new")
    home = tmp_path / "home"
    old_app = home / "Applications" / "CloneOne.app"
    (old_app / "Contents").mkdir(parents=True)
    (old_app / "Contents" / "old.txt").write_text("old")
    installed = build.install(new_app, home=home)
    assert installed == old_app
    assert (installed / "Contents" / "new.txt").read_text() == "new"
    trashed = list((home / ".Trash").iterdir())
    assert len(trashed) == 1 and (trashed[0] / "Contents" / "old.txt").read_text() == "old"


def test_install_refuses_missing_build(tmp_path):
    build = _build_module()
    with pytest.raises(FileNotFoundError):
        build.install(tmp_path / "nothing.app", home=tmp_path)


def test_the_build_stops_without_the_trial_public_key(tmp_path):
    """A built app must be able to check trial keys, so it never ships without the key."""

    build = _build_module()
    with pytest.raises(SystemExit, match="trial_keys.py init"):
        build.check_trial_public_key(tmp_path / "missing.json")
    present = tmp_path / "trial_public_key.json"
    present.write_text('{"ed25519": "' + "ab" * 32 + '"}')
    build.check_trial_public_key(present, tmp_path / "no-codes.json")


def test_the_build_stops_when_a_code_was_signed_with_another_key(tmp_path):
    from datetime import date

    from cloneone.licensing import ed25519
    from cloneone.licensing.keys import TrialTerms, make_key

    build = _build_module()
    public = tmp_path / "trial_public_key.json"
    public.write_text('{"ed25519": "' + ed25519.public_key(bytes(32)).hex() + '"}')
    terms = TrialTerms("id", date(2027, 1, 1), date(2027, 1, 31), date(2028, 1, 31), 365)
    codes = tmp_path / "trial_codes.json"
    codes.write_text('{"codes": {"h": "' + make_key(bytes(32), terms) + '"}}')
    build.check_trial_public_key(public, codes)
    codes.write_text('{"codes": {"h": "' + make_key(bytes([1]) * 32, terms) + '"}}')
    with pytest.raises(SystemExit, match="not valid"):
        build.check_trial_public_key(public, codes)


def test_the_app_opens_trial_key_files():
    text = SPEC.read_text()
    for needle in (
        "CFBundleDocumentTypes",
        "UTExportedTypeDeclarations",
        '"org.cloneone.trial-key"',
        '["cloneonekey"]',
    ):
        assert needle in text, needle
