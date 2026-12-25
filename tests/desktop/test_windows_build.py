"""The Windows build script, spec and installer script, checked on any system."""

import importlib.util
import sys
import types
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = ROOT / "packaging" / "CloneOne-windows.spec"
ISS = ROOT / "packaging" / "windows" / "CloneOne.iss"
WORKFLOW = ROOT / ".github" / "workflows" / "windows-app.yml"


def _build():
    spec = importlib.util.spec_from_file_location(
        "build_windows_app", ROOT / "tools" / "build_windows_app.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_artifact_names_carry_version_and_platform():
    build = _build()
    assert build.artifact_name("2.20.0", "zip") == "CloneOne-2.20.0-windows-x64.zip"
    assert build.artifact_name("2.20.0", "setup") == "CloneOne-2.20.0-windows-x64-setup"


def test_the_version_file_is_valid_pyinstaller_syntax():
    build = _build()
    text = build.version_file_text("2.20.0")
    seen = {}

    def record(name):
        def make(*args, **kwargs):
            seen.setdefault(name, []).append((args, kwargs))
            return name

        return make

    names = ("VSVersionInfo", "FixedFileInfo", "StringFileInfo", "StringTable")
    names += ("StringStruct", "VarFileInfo", "VarStruct")
    eval(text, {name: record(name) for name in names})
    assert seen["FixedFileInfo"][0][1]["filevers"] == (2, 20, 0, 0)
    strings = {args[0]: args[1] for args, _ in seen["StringStruct"]}
    assert strings["ProductVersion"] == "2.20.0"
    assert "GPL-3.0-or-later" in strings["LegalCopyright"]
    assert build.version_tuple("2.20") == (2, 20, 0, 0)


def test_the_icon_is_a_multi_size_ico(tmp_path):
    build = _build()
    ico = build.make_ico(build.LOGO, tmp_path)
    from PIL import Image

    with Image.open(ico) as image:
        assert image.format == "ICO"
        sizes = image.info.get("sizes") or set()
    assert (256, 256) in sizes and (16, 16) in sizes


def test_the_source_note_points_at_the_exact_commit():
    build = _build()
    note = build.source_note_text("2.20.0", "abc123")
    assert "https://github.com/sayed6a/CloneOne/tree/abc123" in note
    assert "GPL-3.0.txt" in note and "GPL-2.0.txt" in note and "LGPL-3.0.txt" in note
    assert "tree/" not in build.source_note_text("2.20.0", "")


def test_the_zip_unpacks_as_one_folder(tmp_path):
    build = _build()
    app = tmp_path / "CloneOne"
    (app / "_internal").mkdir(parents=True)
    (app / "CloneOne.exe").write_bytes(b"MZ")
    (app / "_internal" / "a.dll").write_bytes(b"x")
    archive = build.zip_folder(app, tmp_path / "out" / "c.zip")
    with zipfile.ZipFile(archive) as handle:
        names = sorted(handle.namelist())
    assert names == ["CloneOne/CloneOne.exe", "CloneOne/_internal/a.dll"]


def test_inno_setup_is_found_from_the_environment_or_path(tmp_path):
    build = _build()
    compiler = tmp_path / "ISCC.exe"
    compiler.write_text("", encoding="utf-8")
    environ = {"INNO_SETUP_COMPILER": str(compiler)}
    assert build.find_inno_compiler(environ, which=lambda name: None) == compiler
    found = build.find_inno_compiler({}, which=lambda name: str(compiler))
    assert found == compiler


def test_the_installer_command_passes_every_value(tmp_path):
    build = _build()
    command = build.installer_command(
        Path("ISCC.exe"), ISS, version="2.20.0", source=tmp_path / "app",
        output=tmp_path, icon=tmp_path / "i.ico",
    )  # fmt: skip
    assert command[0] == "ISCC.exe" and command[-1] == str(ISS)
    assert "/DAppVersion=2.20.0" in command
    assert f"/DSourceDir={tmp_path / 'app'}" in command
    assert "/DOutputBase=CloneOne-2.20.0-windows-x64-setup" in command


def test_the_build_refuses_to_run_off_windows(monkeypatch):
    build = _build()
    monkeypatch.setattr(build.sys, "platform", "darwin")
    with pytest.raises(SystemExit, match="on Windows"):
        build.main([])


def test_the_windows_spec_carries_primer3_and_no_web_server():
    text = SPEC.read_text(encoding="utf-8")
    assert 'collect_data_files("primer3", include_py_files=True)' in text
    assert 'collect_submodules("primer3")' in text
    excluded = text[text.index("EXCLUDED = [") : text.index("]", text.index("EXCLUDED = ["))]
    assert '"primer3"' not in excluded
    for name in ('"streamlit"', '"pandas"', '"pyarrow"', '"PySide6.QtWebEngineCore"'):
        assert name in excluded, name
    assert "GPL-2.0.txt" in text and "LGPL-3.0.txt" in text
    assert "BUNDLE(" not in text and "target_arch" not in text
    assert (ROOT / "licenses" / "GPL-2.0.txt").read_text(encoding="utf-8").startswith("GNU GENERAL PUBLIC LICENSE")


def test_the_mac_spec_now_carries_primer3_as_windows_does():
    """Both apps bundle Primer3, and both must carry its source and licence.

    The Mac app excluded it for years because CloneOne was not GPL-licensed and
    could not carry Primer3's GPL v2 code. CloneOne is now GPL-3.0-or-later and
    Primer3 grants version 2 or later in its own source headers, so the reason
    ended. include_py_files is what ships the C and Cython source, which is the
    obligation that comes with the permission -- a bundle carrying the compiled
    modules alone would be a licence breach rather than a packaging choice.
    """
    text = (ROOT / "packaging" / "CloneOne.spec").read_text(encoding="utf-8")
    excluded = text[text.index("EXCLUDED = [") : text.index("]", text.index("EXCLUDED = ["))]
    assert '"primer3"' not in excluded
    assert 'collect_data_files("primer3", include_py_files=True)' in text
    assert 'collect_submodules("primer3")' in text
    assert "GPL-2.0.txt" in text, "the GPL v2 text must travel with the GPL v2 code"
    assert "CLONEONE_SOURCE_NOTE" in text, (
        "a binary carrying GPL code has to say where its source is"
    )


def test_the_installer_keeps_one_app_id_and_opens_key_files():
    text = ISS.read_text(encoding="utf-8")
    assert "AppId={{CADC1285-1C4B-4F87-BA9A-3B097EA5DC23}" in text
    assert "PrivilegesRequired=lowest" in text
    assert 'Subkey: "Software\\Classes\\.cloneonekey"' in text
    assert '""{app}\\CloneOne.exe"" ""%1""' in text
    # The library and settings are never inside the program folder.
    assert "{userdocs}" not in text and "{userappdata}" not in text


def test_the_workflow_self_tests_the_build_and_keeps_both_files():
    text = WORKFLOW.read_text(encoding="utf-8")
    assert "runs-on: windows-latest" in text
    assert "tools/build_windows_app.py" in text
    assert '-ArgumentList "--self-test"' in text
    assert "dist/windows/*-setup.exe" in text and "dist/windows/*.zip" in text
    assert "contents: read" in text
    assert "secrets." not in text


def _stub_pyinstaller(monkeypatch):
    """Put a recording stand-in for PyInstaller's hooks in sys.modules.

    The spec files import from PyInstaller.utils.hooks at module level, so
    running one needs that import to resolve. Stubbing it rather than using the
    real thing keeps this test off the machine's PyInstaller install, which the
    test job does not need for anything else, and keeps it from walking the
    package tree on every run.
    """
    hooks = types.ModuleType("PyInstaller.utils.hooks")
    hooks.collect_data_files = lambda package, **kwargs: [(f"<{package}>", package)]
    hooks.collect_submodules = lambda package, **kwargs: [package, f"{package}.stub"]
    utils = types.ModuleType("PyInstaller.utils")
    utils.hooks = hooks
    root = types.ModuleType("PyInstaller")
    root.utils = utils
    for name, module in (
        ("PyInstaller", root),
        ("PyInstaller.utils", utils),
        ("PyInstaller.utils.hooks", hooks),
    ):
        monkeypatch.setitem(sys.modules, name, module)


def _run_spec(path, monkeypatch):
    """Execute a spec the way PyInstaller does, and return what it built.

    A spec is plain Python that PyInstaller execs with SPECPATH and its build
    classes already in scope. Nothing ran one until a build did, which is how
    the Windows spec went on reading a pyproject key that had been deleted
    months earlier: every test passed and every Windows build died on a
    KeyError before PyInstaller reached a bundle.
    """
    _stub_pyinstaller(monkeypatch)
    calls = {}

    def record(name):
        def make(*args, **kwargs):
            calls.setdefault(name, []).append((args, kwargs))
            return types.SimpleNamespace(pure=[], scripts=[], binaries=[], datas=[])

        return make

    namespace = {
        "__file__": str(path),
        "SPECPATH": str(path.parent),
        **{name: record(name) for name in ("Analysis", "PYZ", "EXE", "COLLECT", "BUNDLE")},
    }
    # S102: exec is the point. PyInstaller runs a spec by exec'ing it, so a test
    # that does anything else is not testing the spec.
    exec(compile(path.read_text(encoding="utf-8"), str(path), "exec"), namespace)  # noqa: S102
    return namespace, calls


@pytest.mark.parametrize("spec", ["CloneOne-windows.spec", "CloneOne.spec"])
def test_a_spec_runs_as_written(spec, monkeypatch):
    namespace, calls = _run_spec(ROOT / "packaging" / spec, monkeypatch)
    assert len(calls["Analysis"]) == 1
    analysis = calls["Analysis"][0][1]
    assert "cloneone" in analysis["hiddenimports"]
    assert "primer3" in analysis["hiddenimports"]
    assert analysis["datas"], "the licences and data files have to travel with the program"
    assert namespace["version"].count(".") == 2, namespace["version"]


@pytest.mark.parametrize("spec", ["CloneOne-windows.spec", "CloneOne.spec"])
def test_a_spec_reads_no_pyproject_key_at_all(spec):
    """py-modules is gone from pyproject, and no spec may reach for it again.

    The 26 modules that once sat at the repository root moved into
    cloneone/legacy/, and [tool.setuptools] py-modules went with them.
    collect_submodules("cloneone") reaches them where they are now, so the
    list was not replaced -- it was not needed.
    """
    import tomllib

    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert "py-modules" not in config["tool"]["setuptools"]
    text = (ROOT / "packaging" / spec).read_text(encoding="utf-8")
    # The mechanism, not the mention: a comment may say what the key was, but a
    # spec that opens pyproject.toml can read a key that is no longer in it.
    assert "tomllib" not in text
    assert "pyproject.toml" not in text


def test_the_legacy_modules_are_reachable_through_the_cloneone_package():
    """What makes dropping the py-modules list safe, stated as a fact.

    collect_submodules("cloneone") only covers these because they are inside
    the package. If one were moved back to the root, the Windows bundle would
    lose it silently -- the build would succeed and the import would fail in
    the user's hands.
    """
    legacy = ROOT / "cloneone" / "legacy"
    modules = sorted(path.stem for path in legacy.glob("*.py") if path.stem != "__init__")
    assert len(modules) == 26, modules
    for name in modules:
        assert importlib.util.find_spec(f"cloneone.legacy.{name}") is not None, name
        assert not (ROOT / f"{name}.py").exists(), f"{name} is back at the repository root"
