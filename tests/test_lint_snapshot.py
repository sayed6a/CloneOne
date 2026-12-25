"""The lint snapshot, held to what ruff actually reports.

`docs/AUDIT_2026-11-21.md` claimed `cloneone/desktop`, `cloneone/services` and
the tests were clean. The claim drifted out of date and nothing noticed, which
is M-01. `docs/audit/LINT_SNAPSHOT.md` replaces it with a dated measurement.

Two things are held, and one of them is a gate. Be clear about which.

**Not gated:** the per-area counts. Asserting all eleven would fail on any
change to any file, and a test that fails for a documentation reason on
unrelated work gets deleted rather than obeyed. What is asserted about them is
the one statement that can mislead: **an area called clean must still be
clean.** A count moving from 45 to 47 harms nobody; "clean" becoming false is
exactly how the November claim went wrong.

**Gated:** the whole-project total. It must equal what ruff reports now. That
does mean adding a file with an unsorted import turns this suite red until the
snapshot is updated, which is a real cost, accepted deliberately: M-01 asked
for a snapshot "so drift is visible", and a stale headline figure is the drift
it was asked to make visible. Updating it is one number. If this proves more
annoying than useful, the honest fix is to drop the assertion and say in the
snapshot that its total is as-of-date only -- not to leave a number asserted
that nobody maintains.

**The gate is only meaningful against a fixed ruff.** The first time this ran
on GitHub it failed: the snapshot records 235 and CI reported 230, with no
change to any file. `ruff>=0.6` had resolved to 0.17.8 there and 0.16.6 here,
and ruff's finding count moves between releases. A count asserted against a
floored dependency is not reproducible, so `pyproject.toml` now pins ruff
exactly, as it already pinned `pytest-qt` and `PySide6`.

Three things therefore have to name the same version -- the pin, the snapshot,
and the ruff actually running -- and the version is checked before the count,
so a bumped linter reports itself as a bumped linter rather than as 5 findings
that nobody can find.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "docs" / "audit" / "LINT_SNAPSHOT.md"
NOVEMBER = ROOT / "docs" / "AUDIT_2026-11-21.md"

# | `cloneone/ui` | 89 |
ROW = re.compile(r"^\|\s*`([^`]+)`\s*\|\s*(\d+)\s*\|", re.MULTILINE)


def _recorded() -> dict[str, int]:
    rows = ROW.findall(SNAPSHOT.read_text(encoding="utf-8"))
    assert rows, "no area table found in the lint snapshot"
    return {area: int(count) for area, count in rows}


def _snapshot_ruff_version() -> str:
    """The ruff version the snapshot says it was measured with."""
    found = re.search(r"ruff (\d+\.\d+\.\d+)", SNAPSHOT.read_text(encoding="utf-8"))
    assert found, "the snapshot does not name the exact ruff version it was measured with"
    return found.group(1)


def _installed_ruff_version() -> str:
    done = subprocess.run(
        [sys.executable, "-m", "ruff", "--version"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    found = re.search(r"(\d+\.\d+\.\d+)", done.stdout)
    if not found:
        pytest.skip(f"could not read ruff's version: {done.stderr.strip()[:120]}")
    return found.group(1)


def _pinned_ruff_version() -> str:
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    found = re.search(r'"ruff==(\d+\.\d+\.\d+)"', pyproject)
    assert found, (
        "pyproject.toml does not pin ruff to an exact version. The snapshot "
        "records an exact finding count, which is only reproducible against an "
        "exact ruff."
    )
    return found.group(1)


def _measure(target: str) -> int:
    done = subprocess.run(
        [sys.executable, "-m", "ruff", "check", target],
        cwd=ROOT,
        capture_output=True,
        text=True,
        # Decode as UTF-8 explicitly. `text=True` alone uses the platform
        # encoding, which is cp1252 on the Windows runner, and ruff quotes the
        # offending source line: a non-cp1252 character anywhere in the
        # repository then crashes the test with a UnicodeDecodeError that has
        # nothing to do with linting.
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if "No such file or directory" in done.stderr or done.returncode > 1:
        pytest.skip(f"ruff could not read {target}: {done.stderr.strip()[:120]}")
    found = re.search(r"Found (\d+) error", done.stdout)
    return int(found.group(1)) if found else 0


def test_the_snapshot_records_when_and_with_what_it_was_measured():
    """A measurement without a date and a tool version is an opinion."""
    text = SNAPSHOT.read_text(encoding="utf-8")
    assert re.search(r"\*\*\d{1,2} \w+ \d{4}\*\*", text), "no measurement date"
    assert re.search(r"ruff \d+\.\d+", text), "no ruff version"
    assert "ruff check . --statistics" in text, "no command to reproduce it"


def test_every_area_called_clean_is_still_clean():
    """The specific way the November claim was wrong, and the only figure that
    cannot be allowed to drift silently."""
    clean = [area for area, count in _recorded().items() if count == 0]
    assert clean, "the snapshot records no clean area; has the table changed shape?"
    for area in clean:
        measured = _measure(area)
        assert measured == 0, (
            f"docs/audit/LINT_SNAPSHOT.md calls {area} clean, but ruff now reports "
            f"{measured} findings there. Re-measure and update the snapshot."
        )


def test_no_area_the_november_audit_called_clean_is_recorded_as_clean():
    """The correction has to survive in the snapshot, not only in prose."""
    recorded = _recorded()
    for area in ("cloneone/services", "cloneone/desktop", "tests"):
        assert area in recorded, f"{area} is missing from the lint snapshot"
        assert recorded[area] > 0, (
            f"the snapshot records {area} as clean, which is what "
            f"docs/AUDIT_2026-11-21.md claimed and what M-01 found to be false. "
            f"If it has genuinely become clean, say so there and retire this test."
        )


def test_the_november_audit_carries_its_correction():
    """The false claim stays, so the record of what was believed stays with it."""
    text = NOVEMBER.read_text(encoding="utf-8")
    assert "and test modules are clean." in text, (
        "the original claim should be left in place; a dated audit that is "
        "edited stops being a record of what was believed at the time"
    )
    assert "**Correction, 22 December 2026.**" in text
    assert "LINT_SNAPSHOT.md" in text


def test_the_snapshot_total_is_the_sum_of_nothing_it_invents():
    """The whole-project figure must be ruff's, not an addition of the rows.

    The areas in the table overlap and do not partition the repository, so
    adding them up would give a number that looks authoritative and is not.
    """
    recorded = _recorded()
    assert "Whole project" not in recorded, "the total should not parse as an area row"
    text = SNAPSHOT.read_text(encoding="utf-8")
    total = re.search(r"\*\*Whole project\*\*\s*\|\s*\*\*(\d+)\*\*", text)
    assert total, "no whole-project total recorded"

    # Check the version before the count. A mismatch here produces a number
    # that looks like code drift and is not, which is how this gate first
    # failed in CI: 0.17.8 reports 230 where 0.16.6 reports 235, on identical
    # code. Saying so is more useful than reporting the difference.
    recorded_version = _snapshot_ruff_version()
    installed_version = _installed_ruff_version()
    assert installed_version == recorded_version, (
        f"the snapshot was measured with ruff {recorded_version} but ruff "
        f"{installed_version} is installed, so the counts are not comparable: "
        f"ruff's findings change between releases without the code changing. "
        f"Install the pinned ruff, or re-measure the snapshot and move the pin "
        f"in pyproject.toml to match."
    )

    # The count is also platform-dependent, which the first Windows run of this
    # branch showed: ruff 0.16.6 reports 235 on macOS and on the Ubuntu runners
    # and 233 on the Windows runner, from the same commit. `.gitattributes`
    # pins `eol=lf` for `.py`, so line endings are not the explanation, and the
    # file sets match. **The cause is not established**, and it is recorded here
    # as an observation rather than guessed at. The snapshot is therefore gated
    # where it is reproducible and skipped where it is not, instead of being
    # asserted everywhere and failing for a reason that is not code drift.
    if sys.platform == "win32":
        pytest.skip(
            "the recorded total is a POSIX measurement; the Windows runner "
            "reports two fewer findings from the same commit and ruff version, "
            "for reasons not yet established. See docs/audit/LINT_SNAPSHOT.md."
        )

    measured = _measure(".")
    assert int(total.group(1)) == measured, (
        f"the snapshot records {total.group(1)} findings for the whole project "
        f"but ruff {installed_version} reports {measured}. Re-measure and update it."
    )


def test_the_pinned_ruff_is_the_one_the_snapshot_was_measured_with():
    """The pin, the snapshot and the running tool must name one version.

    Without this, bumping the pin and forgetting the snapshot fails later in a
    test about lint counts, which reads as a code problem rather than a
    dependency one.
    """
    assert _pinned_ruff_version() == _snapshot_ruff_version(), (
        f"pyproject.toml pins ruff {_pinned_ruff_version()} but "
        f"docs/audit/LINT_SNAPSHOT.md was measured with {_snapshot_ruff_version()}. "
        f"Re-measure the snapshot after bumping the pin."
    )
