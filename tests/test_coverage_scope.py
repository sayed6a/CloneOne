"""Is everything CloneOne ships actually being measured?

CloneOne used to install 26 legacy modules as top-level names alongside the
``cloneone`` package (``[tool.setuptools] py-modules``). Coverage had to be
told about each of them *by name*, because they were modules rather than a
package, and that made them easy to forget: add a shipped module, forget the
coverage entry, and it was measured by nobody while the overall figure went
*up*, because a file nobody tests is also a file nobody counts.

Those modules now live in ``cloneone/legacy/``. The bookkeeping that created
the gap is gone with them -- ``source = ["cloneone"]`` measures the package and
everything inside it, so a new module is counted the moment it is written.
What these tests hold is the property that replaced the bookkeeping: that
nothing is shipped from outside the package, and that the package is measured.

They are about measurement scope, not about any coverage threshold -- there is
deliberately no ``fail_under`` in the configuration, and nothing here asserts a
percentage.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
PYPROJECT = REPOSITORY_ROOT / "pyproject.toml"

# The four modules that are entry points rather than library code: each is run
# as a script, none is imported by the package, and none is installed.
ENTRY_POINTS = {"app", "admin_app", "verify_cloneone", "sitecustomize"}


def _config() -> dict:
    return tomllib.loads(PYPROJECT.read_text(encoding="utf-8"))


def test_nothing_is_shipped_from_outside_the_package():
    """The guard that replaced the two-list bookkeeping.

    `[tool.setuptools.packages.find] include = ["cloneone*"]` installs the
    package and nothing else. Re-introducing `py-modules` would ship a
    top-level module again, and that module would be outside
    `[tool.coverage.run] source` -- the exact gap this file was written for.
    """

    setuptools_config = _config()["tool"].get("setuptools", {})
    assert "py-modules" not in setuptools_config, (
        "pyproject ships top-level modules again. Either put them in "
        "`cloneone/` (see `cloneone/legacy/__init__.py` for why) or add them "
        "to `[tool.coverage.run] source`, because nothing else will."
    )
    assert setuptools_config["packages"]["find"]["include"] == ["cloneone*"]


def test_no_library_module_is_left_at_the_repository_root():
    """A root module would be importable in a checkout but absent once
    installed, so it would work in the test suite and fail for a user."""

    stray = {
        path.stem
        for path in REPOSITORY_ROOT.glob("*.py")
        if path.stem not in ENTRY_POINTS
    }
    assert not stray, (
        f"{sorted(stray)} sit at the repository root but are not entry "
        "points. They would import in a checkout and vanish when installed."
    )


def test_the_coverage_scope_is_the_package():
    """One entry, so there is no list to fall out of step with anything."""

    assert _config()["tool"]["coverage"]["run"]["source"] == ["cloneone"]


def test_the_legacy_modules_are_inside_the_measured_package():
    """They carry real science -- `sequence_utils` parses every upload the
    program reads -- so being measured is not a formality."""

    legacy = REPOSITORY_ROOT / "cloneone" / "legacy"
    modules = {path.stem for path in legacy.glob("*.py")} - {"__init__"}
    assert len(modules) == 26, f"expected the 26 moved modules, found {len(modules)}"
    for expected in ("sequence_utils", "primer_tools", "cloning_workflow_tools"):
        assert expected in modules


def test_coverage_is_not_wired_into_every_run():
    """Measuring on every run would slow the suite and answer another question.

    Coverage is opt-in (`pytest --cov`). If it ends up in `addopts`, the
    ordinary `pytest` that everyone runs gets a third slower for a number
    nobody reads at that moment.
    """

    addopts = _config()["tool"]["pytest"]["ini_options"]["addopts"]
    assert "--cov" not in addopts


def test_there_is_no_coverage_percentage_gate():
    """A threshold invites tests written to move a number.

    `VALIDATION_STATUS.md` grades evidence per output rather than counting
    lines, and the project's own rule is that scientific correctness is not
    replaced by a coverage percentage. A `fail_under` would quietly reverse
    that: the cheapest way past a failing gate is a test that executes code
    without checking what it computes.
    """

    report = _config()["tool"]["coverage"].get("report", {})
    assert "fail_under" not in report, (
        "a coverage gate was added; if that is wanted it should be a decision "
        "recorded in the audit register, not a line in a config file"
    )
