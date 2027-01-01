"""The changelog carries one title, at the top.

Separate changelogs were brought into this file over time and each left its own
title behind. `# CloneOne Changelog` sat at line 1387, between two 1.3.0
sections, and `# Changelog` at line 1415, just above 1.0.0, while the file began
with a release heading and had no title of its own. A reader scrolling the
history met a document title twice, in the middle, as though a new document had
started there.
"""

from __future__ import annotations

from pathlib import Path

CHANGELOG = Path(__file__).resolve().parents[1] / "CHANGELOG.md"


def _lines() -> list[str]:
    return CHANGELOG.read_text(encoding="utf-8").splitlines()


def _top_level_headings() -> list[tuple[int, str]]:
    """Every `# ` heading, as (line number counted from 1, text).

    A fenced code block could in principle hold a `#` comment at the start of a
    line, so fences are tracked rather than assumed absent.
    """
    out = []
    fenced = False
    for number, line in enumerate(_lines(), start=1):
        if line.startswith("```"):
            fenced = not fenced
            continue
        if not fenced and line.startswith("# "):
            out.append((number, line))
    return out


def test_the_changelog_has_exactly_one_title():
    headings = _top_level_headings()
    assert len(headings) == 1, "The changelog should carry one title. Found: " + "; ".join(
        f"line {n}: {text}" for n, text in headings
    )


def test_the_title_is_the_first_line():
    (number, text) = _top_level_headings()[0]
    assert number == 1, f"the title is at line {number}, not the first line"
    assert text == "# CloneOne Changelog"


def test_the_newest_release_comes_first():
    """Nothing but the title and the ordering note precedes the newest entry.

    The note explaining the order has to be read before the first release, so it
    sits above it; no third thing should accumulate there. Work that has not
    been released yet may sit under `## Unreleased`, but only as the first
    section, directly above the newest release.
    """
    lines = _lines()
    assert lines[1] == ""
    sections = [i for i, line in enumerate(lines) if line.startswith("## ")]
    first = sections[0]
    newest = sections[1] if lines[first] == "## Unreleased" else first
    assert lines[newest].startswith("## 2."), lines[newest]
    assert lines.count("## Unreleased") <= 1, "there should be one Unreleased section"
    preamble = [line for line in lines[1:first] if line.strip()]
    assert preamble, "the ordering note has gone missing"
    assert not any(line.startswith("#") for line in preamble), (
        "only prose belongs between the title and the newest release: " + repr(preamble)
    )


# --- release ordering -------------------------------------------------------
#
# The file reads newest first by date, which is *not* version order. CloneOne's
# version numbers went backwards once: the pre-release series reached 2.13.x by
# 26 August 2026 and this file carried entries up to 2.19.1 by 4 September, then
# `pyproject.toml` was renumbered to 1.1.0 on 6 September for the first public
# release, ran to 1.3.1 on 10 September, and jumped to 2.20.0 on 21 November.
# Every date here is the first appearance of that heading, or that version
# string, in git history.
#
# So the 1.x block sitting between 2.20.0 and 2.19.1 is correct, and sorting the
# file by version number would be a regression, not a tidy-up. These tests exist
# to stop that sort.

import re
from itertools import pairwise

_VERSION = re.compile(r"^## (?:CloneOne )?(\d+)\.(\d+)\.(\d+)")
_MONTHS = {
    name: number
    for number, name in enumerate(
        [
            "January",
            "February",
            "March",
            "April",
            "May",
            "June",
            "July",
            "August",
            "September",
            "October",
            "November",
            "December",
        ],
        start=1,
    )
}


def _release_headings() -> list[tuple[int, str, tuple[int, int, int]]]:
    """Every release section, as (line number, heading text, version tuple)."""
    out = []
    fenced = False
    for number, line in enumerate(_lines(), start=1):
        if line.startswith("```"):
            fenced = not fenced
            continue
        if fenced:
            continue
        match = _VERSION.match(line)
        if match:
            out.append((number, line, tuple(int(part) for part in match.groups())))
    return out


def _heading_date(text: str) -> tuple[int, int, int] | None:
    """The release date a heading states, if it states one."""
    iso = re.search(r"\((\d{4})-(\d{2})-(\d{2})", text)
    if iso:
        return tuple(int(part) for part in iso.groups())
    spelled = re.search(r"\((\d{1,2}) ([A-Z][a-z]+) (\d{4})\)", text)
    if spelled and spelled.group(2) in _MONTHS:
        day, month, year = spelled.groups()
        return (int(year), _MONTHS[month], int(day))
    return None


def test_dated_releases_run_newest_first():
    dated = [
        (number, text, date)
        for number, text, _ in _release_headings()
        if (date := _heading_date(text)) is not None
    ]
    assert len(dated) >= 5, f"expected at least five dated sections, found {len(dated)}"
    for (_, earlier_text, earlier), (number, later_text, later) in pairwise(dated):
        assert later <= earlier, (
            f"line {number} breaks newest-first order: {later_text!r} is dated after "
            f"the section above it, {earlier_text!r}"
        )


def test_the_september_renumbering_keeps_its_place():
    """1.0.0 is newer than 2.19.1 and must stay above it."""
    order = [text for _, text, _ in _release_headings()]
    first_public = next(i for i, text in enumerate(order) if text.startswith("## 1.0.0"))
    resumed = next(i for i, text in enumerate(order) if text.startswith("## 2.19.1"))
    assert first_public < resumed, (
        "the 1.x releases (5-10 September 2026) have been sorted below 2.19.1 "
        "(4 September 2026), which reverses their real order"
    )
    assert order[order.index(next(t for t in order if t.startswith("## 2.20.0"))) + 1].startswith(
        "## 1.3.1"
    ), "2.20.0 should be followed by 1.3.1, the release it was numbered up from"


def test_the_renumbering_is_the_only_break_in_version_order():
    """Versions descend everywhere except the one real seam, 1.0.0 to 2.19.1."""
    headings = _release_headings()
    rises = [
        (number, previous_text, text)
        for (_, previous_text, previous), (number, text, version) in pairwise(headings)
        if version > previous
    ]
    assert len(rises) == 1, (
        "version order should rise exactly once, where the September 2026 "
        "renumbering ended. Rises found: "
        + "; ".join(f"line {n}: {a!r} then {b!r}" for n, a, b in rises)
    )
    (_, above, below) = rises[0]
    assert above.startswith("## 1.0.0") and below.startswith("## 2.19.1"), (
        f"the one rise is in the wrong place: {above!r} followed by {below!r}"
    )


def test_the_ordering_rule_is_written_down():
    """A reader meeting 1.3.1 under 2.20.0 needs to be told why."""
    head = "\n".join(_lines()[:20])
    assert "newest first" in head
    assert "not by version number" in head
    assert "2.19.1" in head and "1.0.0" in head
