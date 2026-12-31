"""requirements.txt is what the deployment installs, so it must be exact.

Streamlit Community Cloud installs from ``requirements.txt`` and reads neither
``uv.lock`` nor ``pyproject.toml``. While this file carried floors, two deploys
of the same commit could install different library versions, and the libraries
doing the arithmetic under a validated result were free to move between them.
``docs/validation/*_tested_code_sha256.json`` pins the CloneOne code that was
tested; this file is what pins everything underneath it.
"""

import re
import shutil
import subprocess  # nosec B404 - fixed argv, no shell
import sys
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REQUIREMENTS = ROOT / "requirements.txt"

# A line may carry an environment marker: uv.lock resolves numpy per Python
# version and excludes watchdog on macOS, and dropping the markers would
# install the wrong wheel rather than none.
PIN = re.compile(r"^(?P<name>[A-Za-z0-9._-]+)==(?P<version>[^\s;]+)\s*(?:;.*)?$")


def _requirement_lines() -> list[str]:
    return [
        line.strip()
        for line in REQUIREMENTS.read_text("utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]


def _normalise(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).casefold()


def test_every_requirement_is_pinned_to_an_exact_version():
    unpinned = [line for line in _requirement_lines() if not PIN.match(line)]
    assert unpinned == [], f"requirements.txt must pin with ==, found: {unpinned}"


def test_the_manifest_is_not_empty():
    """A generator bug that writes nothing would otherwise pass every check."""
    assert len(_requirement_lines()) > 10


def test_every_direct_dependency_appears_in_the_manifest():
    declared = tomllib.loads((ROOT / "pyproject.toml").read_text("utf-8"))["project"][
        "dependencies"
    ]
    direct = {_normalise(re.split(r"[<>=!~;\[]", item, maxsplit=1)[0].strip()) for item in declared}
    pinned = {_normalise(PIN.match(line)["name"]) for line in _requirement_lines()}
    assert direct <= pinned, f"missing from requirements.txt: {sorted(direct - pinned)}"


def test_the_pinned_streamlit_matches_the_declared_one():
    """streamlit is the one dependency pyproject.toml pins itself."""
    declared = tomllib.loads((ROOT / "pyproject.toml").read_text("utf-8"))["project"][
        "dependencies"
    ]
    expected = next(item for item in declared if item.casefold().startswith("streamlit"))
    assert expected.replace(" ", "") in _requirement_lines()


def test_transitive_dependencies_are_pinned_too():
    """Pinning only the direct dependencies leaves the rest free to move."""
    declared = tomllib.loads((ROOT / "pyproject.toml").read_text("utf-8"))["project"][
        "dependencies"
    ]
    direct = {_normalise(re.split(r"[<>=!~;\[]", item, maxsplit=1)[0].strip()) for item in declared}
    pinned = {_normalise(PIN.match(line)["name"]) for line in _requirement_lines()}
    assert pinned - direct, "requirements.txt should carry the full resolved closure"


@pytest.mark.skipif(shutil.which("uv") is None, reason="uv is required to re-derive the manifest")
def test_the_manifest_matches_the_committed_lock_file():
    """The same gate CI runs, so a stale manifest fails here first."""
    completed = subprocess.run(  # nosec B603 - fixed argv list, shell=False
        [sys.executable, str(ROOT / "scripts" / "sync_requirements.py"), "--check"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
