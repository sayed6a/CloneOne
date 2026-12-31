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

    text = SPEC.read_text(encoding="utf-8")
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


@pytest.mark.skipif(
    __import__("sys").platform != "darwin", reason="sips and iconutil are macOS tools"
)
def test_make_icns_from_the_logo(tmp_path):
    build = _build_module()
    icns = build.make_icns(ROOT / "cloneone" / "assets" / "cloneone_logo.png", tmp_path)
    assert icns.suffix == ".icns" and icns.stat().st_size > 10_000


def test_install_moves_existing_app_to_trash_not_delete(tmp_path):
    build = _build_module()
    new_app = tmp_path / "dist" / "CloneOne.app"
    (new_app / "Contents").mkdir(parents=True)
    (new_app / "Contents" / "new.txt").write_text("new", encoding="utf-8")
    home = tmp_path / "home"
    old_app = home / "Applications" / "CloneOne.app"
    (old_app / "Contents").mkdir(parents=True)
    (old_app / "Contents" / "old.txt").write_text("old", encoding="utf-8")
    installed = build.install(new_app, home=home)
    assert installed == old_app
    assert (installed / "Contents" / "new.txt").read_text(encoding="utf-8") == "new"
    trashed = list((home / ".Trash").iterdir())
    assert (
        len(trashed) == 1
        and (trashed[0] / "Contents" / "old.txt").read_text(encoding="utf-8") == "old"
    )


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
    present.write_text('{"ed25519": "' + "ab" * 32 + '"}', encoding="utf-8")
    build.check_trial_public_key(present, tmp_path / "no-codes.json")


def test_the_build_stops_when_a_code_was_signed_with_another_key(tmp_path):
    from datetime import date

    from cloneone.licensing import ed25519
    from cloneone.licensing.keys import TrialTerms, make_key

    build = _build_module()
    public = tmp_path / "trial_public_key.json"
    public.write_text(
        '{"ed25519": "' + ed25519.public_key(bytes(32)).hex() + '"}', encoding="utf-8"
    )
    terms = TrialTerms("id", date(2027, 1, 1), date(2027, 1, 31), date(2028, 1, 31), 365)
    codes = tmp_path / "trial_codes.json"
    codes.write_text('{"codes": {"h": "' + make_key(bytes(32), terms) + '"}}', encoding="utf-8")
    build.check_trial_public_key(public, codes)
    codes.write_text(
        '{"codes": {"h": "' + make_key(bytes([1]) * 32, terms) + '"}}', encoding="utf-8"
    )
    with pytest.raises(SystemExit, match="not valid"):
        build.check_trial_public_key(public, codes)


def test_the_app_opens_trial_key_files():
    text = SPEC.read_text(encoding="utf-8")
    for needle in (
        "CFBundleDocumentTypes",
        "UTExportedTypeDeclarations",
        '"org.cloneone.trial-key"',
        '["cloneonekey"]',
    ):
        assert needle in text, needle


def test_a_real_identity_brings_the_hardened_runtime_and_entitlements(tmp_path):
    """Notarising refuses a signature without the runtime, a timestamp or entitlements."""

    build = _build_module()
    app = tmp_path / "CloneOne.app"
    command = build.codesign_command(
        app, "Developer ID Application: X (TEAM1)", entitlements=build.ENTITLEMENTS
    )
    assert command[command.index("--sign") + 1] == "Developer ID Application: X (TEAM1)"
    assert command[command.index("--options") + 1] == "runtime"
    assert "--timestamp" in command
    assert command[command.index("--entitlements") + 1] == str(build.ENTITLEMENTS)
    # Apple keeps --deep for testing; it does not sign nested code properly.
    assert "--deep" not in command
    assert command[-1] == str(app)


def test_the_entitlements_ask_for_no_more_than_primer3_and_ctypes_need():
    """Each entitlement gives up a protection, so the file stays short."""

    import plistlib

    build = _build_module()
    asked = plistlib.loads(build.ENTITLEMENTS.read_bytes())
    assert asked == {
        # Primer3 is installed by the user and signed by someone else.
        "com.apple.security.cs.disable-library-validation": True,
        # CPython writes and runs libffi closures for ctypes.
        "com.apple.security.cs.allow-unsigned-executable-memory": True,
    }


def _fake_bundle(tmp_path):
    """An app laid out like the real one: loose dylibs and a Qt framework."""

    app = tmp_path / "CloneOne.app"
    frameworks = app / "Contents" / "Frameworks"
    (frameworks / "shiboken6").mkdir(parents=True)
    (app / "Contents" / "MacOS").mkdir(parents=True)
    framework = frameworks / "PySide6" / "Qt" / "lib" / "QtCore.framework"
    (framework / "Versions" / "A" / "_CodeSignature").mkdir(parents=True)
    paths = {
        "deep": frameworks / "shiboken6" / "libshiboken6.dylib",
        "shallow": frameworks / "libssl.3.dylib",
        "executable": app / "Contents" / "MacOS" / "CloneOne",
        "framework_binary": framework / "Versions" / "A" / "QtCore",
    }
    for binary in paths.values():
        binary.write_bytes(b"\xcf\xfa\xed\xfe" + b"\0" * 32)
    (frameworks / "qt.conf").write_text("[Paths]", encoding="utf-8")
    (frameworks / "link.dylib").symlink_to(paths["shallow"])
    (framework / "QtCore").symlink_to(paths["framework_binary"])
    return app, framework, paths


def test_nested_code_is_signed_deepest_first(tmp_path):
    build = _build_module()
    app, _framework, paths = _fake_bundle(tmp_path)

    found = build.signing_targets(app)
    assert paths["deep"] in found and paths["shallow"] in found
    assert paths["executable"] in found
    assert found.index(paths["deep"]) < found.index(paths["shallow"])
    # The data file is not code, and the symlink's target is in the list already.
    assert not any(path.name in {"qt.conf", "link.dylib"} for path in found)


def test_a_framework_is_signed_as_a_bundle_not_as_the_binary_inside_it(tmp_path):
    """Signing the bare binary would leave the framework's own seal stale."""

    build = _build_module()
    app, framework, paths = _fake_bundle(tmp_path)

    found = build.signing_targets(app)
    assert framework in found
    assert paths["framework_binary"] not in found
    # Still deepest first: the framework sits below the loose dylib beside it.
    assert found.index(framework) < found.index(paths["shallow"])


def test_an_ad_hoc_build_signs_the_bundle_only(tmp_path):
    build = _build_module()
    (tmp_path / "CloneOne.app" / "Contents" / "MacOS").mkdir(parents=True)
    (tmp_path / "CloneOne.app" / "Contents" / "MacOS" / "CloneOne").write_bytes(
        b"\xcf\xfa\xed\xfe" + b"\0" * 32
    )
    calls = []
    build.sign_app(tmp_path / "CloneOne.app", run=lambda command, **kw: calls.append(command))
    assert len(calls) == 2, "nested code is not walked for an ad-hoc signature"
    assert calls[0] == build.codesign_command(tmp_path / "CloneOne.app")
    assert calls[1][:2] == ["codesign", "--verify"]


def test_signing_stops_early_when_the_identity_is_not_on_this_mac():
    build = _build_module()
    build.check_signing_identity("-", identities=[])
    build.check_signing_identity("a" * 40, identities=[])
    build.check_signing_identity("TEAM1", identities=["Developer ID Application: X (TEAM1)"])
    with pytest.raises(SystemExit, match="Apple Developer"):
        build.check_signing_identity(
            "Developer ID Application: Y (TEAM2)",
            identities=["Developer ID Application: X (TEAM1)"],
        )


def test_the_identity_list_is_read_from_the_keychain_by_name():
    build = _build_module()

    class Found:
        stdout = (
            '  1) ABC "Apple Development: someone@example.com (AAAA)"\n'
            '  2) DEF "Developer ID Application: Someone (TEAM1)"\n'
            "     2 valid identities found\n"
        )

    identities = build.signing_identities(run=lambda command, **kw: Found())
    assert identities == [
        "Apple Development: someone@example.com (AAAA)",
        "Developer ID Application: Someone (TEAM1)",
    ]


def test_notarizing_zips_the_app_waits_for_apple_and_staples(tmp_path):
    build = _build_module()
    app = tmp_path / "CloneOne.app"
    commands = build.notarize_commands(app, tmp_path / "app.zip", "cloneone-notary")
    assert commands[0][:2] == ["ditto", "-c"]
    assert commands[0][-2:] == [str(app), str(tmp_path / "app.zip")]
    submit = commands[1]
    assert submit[:3] == ["xcrun", "notarytool", "submit"]
    assert submit[submit.index("--keychain-profile") + 1] == "cloneone-notary"
    # Without --wait the build would carry on before Apple has answered.
    assert "--wait" in submit
    # Stapling is what lets the app open on a Mac that is offline.
    assert commands[2] == ["xcrun", "stapler", "staple", str(app)]
    assert commands[3][:2] == ["spctl", "--assess"]
    # No password, Apple ID or team may appear in a command this script runs.
    assert not any("--password" in part or "--apple-id" in part for c in commands for part in c)


def test_notarizing_refuses_an_ad_hoc_signature_before_the_build_runs():
    build = _build_module()
    with pytest.raises(SystemExit, match="ad-hoc signature has no identity"):
        build.main(["--notarize"])
    with pytest.raises(SystemExit, match="store-credentials"):
        build.main(["--notarize", "--sign-identity", "a" * 40])


def test_the_bundle_ships_no_pandas_and_no_pyarrow():
    """pandas 3 requires pyarrow, which is 111 MB the app has no use for."""

    text = SPEC.read_text(encoding="utf-8")
    for excluded in ('"pandas"', '"pyarrow"'):
        assert excluded in text, excluded


def test_nothing_the_bundle_collects_imports_pandas():
    """The exclusion above only holds while no bundled module reaches for it.

    An import here would not fail the build; it would fail the app, on
    someone else's Mac, the first time they opened the tool that needed it.
    """

    import re

    # One sweep of the package covers everything the bundle collects, the
    # legacy modules included: they moved into `cloneone/legacy/`, so there is
    # no separate list of top-level modules to append from pyproject.
    collected = [
        path
        for path in (ROOT / "cloneone").rglob("*.py")
        # The Streamlit pages use pandas and are excluded from the bundle.
        if "ui" not in path.relative_to(ROOT / "cloneone").parts
    ]
    modules = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"][
        "setuptools"
    ]
    collected += [ROOT / f"{name}.py" for name in modules["py-modules"]]
    importing = [
        str(path.relative_to(ROOT))
        for path in collected
        if re.search(
            r"^\s*(?:import pandas|from pandas)", path.read_text(encoding="utf-8"), re.MULTILINE
        )
    ]
    assert importing == [], f"these are bundled and import pandas: {importing}"


def test_the_exports_still_work_where_pandas_cannot_be_imported():
    """The tests run with pandas installed; the built app has none.

    So this runs the two export functions that used to need it in a process
    where importing pandas or pyarrow fails, the way it would fail inside the
    bundle. Without this, the exclusion in the spec would only be proved by
    someone else's Mac refusing to save a file.
    """

    import subprocess
    import sys

    program = """
import sys

class Refuse:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] in {"pandas", "pyarrow"}:
            raise ImportError(f"{name} is not in the bundle")
        return None

sys.meta_path.insert(0, Refuse())

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.services.crispr_design import build_crispr_workbook, find_guides
from cloneone.services.orf_analysis import analyze_orfs
from cloneone.services.orf_exports import candidate_csv

source = SourceProvenance(method="test", filename="t.fasta", format="FASTA")
target = SequenceDocument(
    name="target", sequence="AAAAAACGTACGTACGTACGTACGTAGGAAAAA",
    molecule_type=MoleculeType.DNA, source=source, features=[],
)
guides = find_guides(target, rule_id="spcas9-native-ngg", start_1b=1, end_1b=target.length)
workbook = build_crispr_workbook(guides, target)
assert workbook.startswith(b"PK"), "no workbook"

orf = SequenceDocument(
    name="orf", sequence="ATG" + "AAA" * 20 + "TAA",
    molecule_type=MoleculeType.DNA, source=source, features=[],
)
csv_text = candidate_csv(analyze_orfs(orf))
assert csv_text.startswith("rank,candidate_id"), "no csv"
assert "pandas" not in sys.modules
print("ok", len(workbook), len(csv_text))
"""
    finished = subprocess.run(
        [sys.executable, "-c", program],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert finished.returncode == 0, finished.stderr
    assert finished.stdout.startswith("ok ")


# --- making the download ----------------------------------------------------
#
# The zip was made by hand, with the README asking for `ditto`. Plain `zip -r`
# stores what a symlink points at instead of the link, and PySide6 ships Qt as
# real frameworks held together by symlinks, so an app zipped that way loses its
# framework structure and no longer verifies.
# `--package` makes the artifact, so it can no longer be assembled the wrong way,
# and checks the copy that comes out of the zip rather than the one that went in.
# test_release_archive.py measures that difference against real `codesign`.


def test_the_download_is_named_for_the_version_and_the_architecture():
    build = _build_module()
    assert build.artifact_name("2.21.0") == "CloneOne-2.21.0-macos-arm64.zip"


def test_the_version_is_read_from_the_package():
    build = _build_module()
    import cloneone

    assert build.app_version() == cloneone.__version__


def test_packaging_checks_what_comes_out_of_the_zip_not_what_went_in(tmp_path):
    build = _build_module()
    app = tmp_path / "CloneOne.app"
    archive = tmp_path / "CloneOne-2.21.0-macos-arm64.zip"
    unpacked = tmp_path / "packaged"
    commands = build.package_commands(app, archive, unpacked, notarized=True)

    made, extracted, verified, assessed = commands
    assert made == ["ditto", "-c", "-k", "--keepParent", str(app), str(archive)]
    assert extracted == ["ditto", "-x", "-k", str(archive), str(unpacked)]
    # The copy out of the zip is the one a person will open.
    checked = str(unpacked / "CloneOne.app")
    assert verified == ["codesign", "--verify", "--deep", "--strict", checked]
    assert assessed[:2] == ["spctl", "--assess"]
    assert assessed[-1] == checked


def test_packaging_asks_gatekeeper_only_about_an_app_apple_has_seen(tmp_path):
    """`spctl` can only pass for a notarised app, so it is not run otherwise.

    An ad-hoc build is still worth packaging - it is what ships today - and its
    signature must still survive the zip, which `codesign --verify` is what
    checks.
    """

    build = _build_module()
    commands = build.package_commands(
        tmp_path / "CloneOne.app", tmp_path / "a.zip", tmp_path / "out", notarized=False
    )
    assert [command[0] for command in commands] == ["ditto", "ditto", "codesign"]
    assert not any(command[0] == "spctl" for command in commands)


def test_packaging_writes_the_checksum_list_beside_the_download(tmp_path):
    build = _build_module()
    app = tmp_path / "CloneOne.app"
    app.mkdir()
    dist = tmp_path / "dist"
    calls = []

    def run(command, **kwargs):
        calls.append(command)
        if command[:2] == ["ditto", "-c"]:  # stand in for the zip ditto would write
            Path(command[-1]).write_bytes(b"zip")

    archive, sums = build.package_app(app, dist, tmp_path / "work", notarized=False, run=run)
    assert archive == dist / f"CloneOne-{build.app_version()}-macos-arm64.zip"
    assert sums.name == "SHA256SUMS.txt"
    assert sums.parent == dist
    assert archive.name in sums.read_text(encoding="utf-8")
    assert [command[0] for command in calls] == ["ditto", "ditto", "codesign"]


def test_packaging_does_not_check_a_stale_copy_from_an_earlier_run(tmp_path):
    """A leftover unpacked app would be verified in place of the new one."""

    build = _build_module()
    app = tmp_path / "CloneOne.app"
    app.mkdir()
    work = tmp_path / "work"
    stale = work / "packaged" / "CloneOne.app"
    stale.mkdir(parents=True)
    (stale / "older").write_text("from the run before", encoding="utf-8")

    def run(command, **kwargs):
        if command[:2] == ["ditto", "-c"]:
            Path(command[-1]).write_bytes(b"zip")

    build.package_app(app, tmp_path / "dist", work, notarized=False, run=run)
    assert not stale.exists(), "the previous run's unpacked app was left to be checked again"
