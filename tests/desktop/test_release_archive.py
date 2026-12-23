"""The release zip has to come out holding a valid signature.

CloneOne ships Qt as real frameworks, and a framework is held together by
symlinks: ``Versions/Current``, and the binary and ``Resources`` links beside it.
Plain ``zip -r`` stores what a symlink points at instead of the link, which
flattens that structure; ``codesign`` then calls the bundle format ambiguous and
refuses the whole app.

These tests measure that against the real ``codesign``, on a small bundle with
one framework, so the reason `--package` uses ``ditto`` is recorded as something
checked rather than something believed.
"""

from __future__ import annotations

import importlib.util
import plistlib
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]

pytestmark = pytest.mark.skipif(
    sys.platform != "darwin" or not shutil.which("codesign") or not shutil.which("zip"),
    reason="needs macOS with codesign and zip",
)


def _build_module():
    spec = importlib.util.spec_from_file_location(
        "build_macos_app", ROOT / "tools" / "build_macos_app.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _plist(path: Path, **entries: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(plistlib.dumps(entries))


@pytest.fixture
def signed_app(tmp_path: Path) -> Path:
    """A small .app holding one framework, signed ad-hoc, verifying clean."""

    app = tmp_path / "Probe.app"
    (app / "Contents" / "MacOS").mkdir(parents=True)
    shutil.copy("/bin/echo", app / "Contents" / "MacOS" / "Probe")
    _plist(
        app / "Contents" / "Info.plist",
        CFBundleExecutable="Probe",
        CFBundleIdentifier="org.cloneone.probe",
        CFBundlePackageType="APPL",
        CFBundleShortVersionString="1.0",
    )

    framework = app / "Contents" / "Frameworks" / "Inner.framework"
    versioned = framework / "Versions" / "A"
    (versioned / "Resources").mkdir(parents=True)
    shutil.copy("/bin/echo", versioned / "Inner")
    _plist(
        versioned / "Resources" / "Info.plist",
        CFBundleExecutable="Inner",
        CFBundleIdentifier="org.cloneone.probe.inner",
        CFBundlePackageType="FMWK",
        CFBundleVersion="1.0",
    )
    # The three links that make this a framework rather than a folder.
    (framework / "Versions" / "Current").symlink_to("A")
    (framework / "Inner").symlink_to(Path("Versions") / "Current" / "Inner")
    (framework / "Resources").symlink_to(Path("Versions") / "Current" / "Resources")

    for target in (framework, app):  # deepest first, as the build script does
        subprocess.run(["codesign", "--force", "--sign", "-", str(target)], check=True)
    subprocess.run(["codesign", "--verify", "--deep", "--strict", str(app)], check=True)
    return app


def _verifies(app: Path) -> bool:
    done = subprocess.run(
        ["codesign", "--verify", "--deep", "--strict", str(app)],
        capture_output=True,
        check=False,
    )
    return done.returncode == 0


def test_the_packaged_zip_comes_out_verifying(signed_app: Path, tmp_path: Path):
    build = _build_module()
    archive, sums = build.package_app(
        signed_app, tmp_path / "dist", tmp_path / "work", notarized=False
    )
    assert archive.is_file() and archive.stat().st_size > 0
    assert archive.name in sums.read_text(encoding="utf-8")

    unpacked = tmp_path / "work" / "packaged" / signed_app.name
    assert unpacked.is_dir(), "the step checks the copy out of the zip, so it must be there"
    assert _verifies(unpacked)
    links = sorted(path.name for path in unpacked.rglob("*") if path.is_symlink())
    assert links == ["Current", "Inner", "Resources"], (
        "the framework's symlinks must survive the archive, or it stops being a framework"
    )


def test_a_hand_made_zip_is_what_this_step_exists_to_prevent(signed_app: Path, tmp_path: Path):
    """Without this, nothing would show that `ditto` is doing any work."""

    archive = tmp_path / "by-hand.zip"
    subprocess.run(
        ["zip", "--quiet", "--recurse-paths", str(archive), signed_app.name],
        cwd=signed_app.parent,
        check=True,
    )
    out = tmp_path / "out"
    subprocess.run(["ditto", "-x", "-k", str(archive), str(out)], check=True)

    unpacked = out / signed_app.name
    assert not any(path.is_symlink() for path in unpacked.rglob("*")), (
        "plain zip is expected to have stored the link targets, not the links"
    )
    assert not _verifies(unpacked), (
        "a plain-zip copy verified, so the signature survives it after all and the "
        "reason given for ditto in tools/build_macos_app.py is wrong"
    )
