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
