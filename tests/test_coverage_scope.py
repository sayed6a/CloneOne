"""Is everything CloneOne ships actually being measured?

CloneOne installs 26 legacy modules as top-level names alongside the
``cloneone`` package (``[tool.setuptools] py-modules``). They are not an
appendix: ``cloneone.services`` and both interfaces import from them, so
``sequence_utils``, ``primer_tools`` and ``cloning_workflow_tools`` carry real
science.

Coverage has to be told about each of them by name, because they are modules
rather than a package. That makes them easy to forget: add a shipped module,
forget the coverage entry, and it is measured by nobody while the overall
figure goes *up*, because a file nobody tests is also a file nobody counts.

This test holds the two lists in ``pyproject.toml`` together so that cannot
happen quietly. It is about measurement scope, not about any coverage
threshold -- there is deliberately no ``fail_under`` in the configuration, and
nothing here asserts a percentage.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

PYPROJECT = Path(__file__).resolve().parents[1] / "pyproject.toml"


def _config() -> dict:
    return tomllib.loads(PYPROJECT.read_text(encoding="utf-8"))


def test_every_shipped_module_is_in_the_coverage_scope():
    """A module that ships but is not measured would be invisible."""

    config = _config()
    shipped = set(config["tool"]["setuptools"]["py-modules"])
    measured = set(config["tool"]["coverage"]["run"]["source"])

    missing = sorted(shipped - measured)
    assert not missing, (
        f"{len(missing)} shipped modules are outside the coverage scope: "
        f"{missing}. Add them to [tool.coverage.run] source."
    )


def test_the_coverage_scope_names_nothing_that_is_not_shipped():
    """A stale entry makes coverage fail to start, which is a confusing error."""

    config = _config()
    shipped = set(config["tool"]["setuptools"]["py-modules"])
    measured = set(config["tool"]["coverage"]["run"]["source"])

    unexpected = sorted(measured - shipped - {"cloneone"})
    assert not unexpected, (
        f"the coverage scope names {unexpected}, which pyproject does not ship"
    )


def test_the_package_itself_is_measured():
    """The obvious one, asserted so a rewrite of the list cannot drop it."""

    assert "cloneone" in _config()["tool"]["coverage"]["run"]["source"]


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
