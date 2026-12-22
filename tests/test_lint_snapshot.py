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


def _measure(target: str) -> int:
    done = subprocess.run(
        [sys.executable, "-m", "ruff", "check", target],
        cwd=ROOT,
        capture_output=True,
        text=True,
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
    measured = _measure(".")
    assert int(total.group(1)) == measured, (
        f"the snapshot records {total.group(1)} findings for the whole project "
        f"but ruff reports {measured}. Re-measure and update it."
    )
