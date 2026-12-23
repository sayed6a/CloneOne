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
    assert len(headings) == 1, (
        "The changelog should carry one title. Found: "
        + "; ".join(f"line {n}: {text}" for n, text in headings)
    )


def test_the_title_is_the_first_line():
    (number, text) = _top_level_headings()[0]
    assert number == 1, f"the title is at line {number}, not the first line"
    assert text == "# CloneOne Changelog"


def test_the_newest_release_follows_the_title():
    """The title must not have pushed the newest entry out of its place."""
    lines = _lines()
    assert lines[1] == ""
    assert lines[2].startswith("## "), lines[2]
