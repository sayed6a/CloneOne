"""The CloneOne.app build script and the bundle's engine entry point."""

import importlib.util
from pathlib import Path

import pytest

from cloneone.desktop import app as desktop_app
from cloneone.desktop import engine_entry

ROOT = Path(__file__).resolve().parents[2]
SPEC = ROOT / "packaging" / "CloneOne.spec"


def _build_module():
    spec = importlib.util.spec_from_file_location(
        "build_macos_app", ROOT / "tools" / "build_macos_app.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_engine_flag_dispatches_to_streamlit(monkeypatch):
    calls = []
    monkeypatch.setattr(engine_entry, "run_engine", lambda args: calls.append(args) or 0)
    assert desktop_app.main(["--engine", "--server.port", "1"]) == 0
    assert calls == [["--server.port", "1"]]


def test_pyinstaller_command_uses_spec_and_clean_build(tmp_path):
    build = _build_module()
    command = build.pyinstaller_command(SPEC, tmp_path / "dist", tmp_path / "work")
    assert command[1:3] == ["-m", "PyInstaller"]
    assert str(SPEC) in command
    assert "--clean" in command and "--noconfirm" in command
    assert command[command.index("--distpath") + 1] == str(tmp_path / "dist")
    assert command[command.index("--workpath") + 1] == str(tmp_path / "work")


def test_spec_bundles_engine_scripts_and_metadata():
    text = SPEC.read_text()
    for needle in (
        "cloneone/ui/application.py",
        "cloneone/ui/workbench.py",
        'collect_data_files("streamlit")',
        'copy_metadata("streamlit")',
        "org.cloneone.desktop",
        "LSMinimumSystemVersion",
        "arm64",
    ):
        assert needle in text, needle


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
