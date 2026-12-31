"""Does docs/audit/TOOL_EXPOSURE.md still describe the tools that actually exist?

M-04 asked for a record of why each desktop tool is or is not public, and for a
test holding that record to the registry, as `tests/test_validation_status.py`
does for the fifteen public tools. This is that test.

The record is held to two registries at once -- `NATIVE_SCREENS` and
`public_tools()` -- because the claim it makes is about the relationship
between them, and a claim about a relationship can go stale from either side.
That is how the figure it corrects went wrong: the register counted desktop
screens by listing a directory and matched the two registries by tool id, when
the id differs between them for one tool and the directory holds nine modules
that are not screens.
"""

from __future__ import annotations

import pytest

# The desktop build is an optional extra. Without it these modules used to
# fail at import rather than skip, so anyone working on the Streamlit app saw
# red tests that were not failures -- the most expensive kind, because they
# teach everyone to ignore the colour.
pytest.importorskip("PySide6", reason="install the desktop extra to run the desktop tests")

import re
from pathlib import Path

import pytest

from cloneone.desktop.tool_catalog import DESKTOP_ONLY_ROUTES
from cloneone.public_tools import public_tools

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT / "docs" / "audit" / "TOOL_EXPOSURE.md"

# | `route` | `slug` or — | reason |
ROW = re.compile(r"^\|\s*`([a-z0-9-]+)`\s*\|\s*(`[a-z0-9-]+`|—)\s*\|\s*(.+?)\s*\|\s*$", re.MULTILINE)
VOCABULARY = re.compile(r"^\|\s*`([a-z-]+)`\s*\|\s*[A-Z*]", re.MULTILINE)


def _native_routes() -> set[str]:
    from cloneone.desktop.tools.registry import NATIVE_SCREENS

    return set(NATIVE_SCREENS)


def _rows() -> dict[str, tuple[str, str]]:
    """Each route in the table, with its public slug (or "") and its reason."""
    text = RECORD.read_text(encoding="utf-8")
    rows: dict[str, tuple[str, str]] = {}
    for route, slug, reason in ROW.findall(text):
        if reason.startswith("What it means") or route in rows:
            continue
        rows[route] = ("" if slug == "—" else slug.strip("`"), reason)
    assert rows, "no tool rows found in the exposure record"
    return rows


def _public_by_handler() -> dict[str, object]:
    return {tool.handler_id.replace("-", "_"): tool for tool in public_tools()}


def test_every_native_screen_has_a_row_and_nothing_else_does():
    """A screen a person can open has to be accounted for, in either direction."""
    rows = set(_rows())
    native = _native_routes()
    assert not native - rows, f"native screens with no row: {sorted(native - rows)}"
    assert not rows - native, f"rows for screens that do not exist: {sorted(rows - native)}"


def test_every_row_marked_public_is_public_at_the_slug_it_names():
    by_handler = _public_by_handler()
    for route, (slug, reason) in _rows().items():
        if not reason.startswith("public"):
            continue
        tool = by_handler.get(route.replace("-", "_"))
        assert tool is not None, (
            f"{route} is recorded as public but no public tool uses that handler"
        )
        assert tool.slug == slug, (
            f"{route} is recorded as public at {slug!r} but the registry serves it "
            f"at {tool.slug!r}"
        )


def test_every_row_not_marked_public_really_is_not():
    by_handler = _public_by_handler()
    for route, (slug, reason) in _rows().items():
        if reason.startswith("public"):
            continue
        assert slug == "", f"{route} is not recorded as public but names a slug"
        assert route.replace("-", "_") not in by_handler, (
            f"{route} is recorded as not public, but the public registry serves it. "
            f"The record is out of date."
        )


def test_the_renamed_tool_is_still_named_in_both_registries():
    """The one tool whose id differs between the two registries.

    If this ever stops being true -- because the slug was aligned with the
    route, or the tool was withdrawn -- the warning the record gives about
    matching by id becomes stale and should be removed rather than left.
    """
    by_handler = _public_by_handler()
    tool = by_handler.get("goi_optimization")
    assert tool is not None, "goi_optimization is no longer a public handler"
    assert tool.slug == "codon-optimization"
    assert tool.tool_id == "codon_optimization"
    assert "goi-optimization" in _native_routes()
    assert "under a different name" in _rows()["goi-optimization"][1]


def test_the_web_only_tool_is_recorded_as_having_no_screen():
    """The gap runs both ways, which the record states and this holds."""
    native = {route.replace("-", "_") for route in _native_routes()}
    web_only = sorted(
        tool.tool_id
        for tool in public_tools()
        if tool.handler_id.replace("-", "_") not in native
    )
    assert web_only == ["rna_final_construct_validation"], (
        f"the record names rna_final_construct_validation as the only public tool "
        f"without a native screen; the registries now say {web_only}"
    )
    assert "rna_final_construct_validation" in RECORD.read_text(encoding="utf-8")


def test_every_reason_uses_the_vocabulary_the_record_defines():
    text = RECORD.read_text(encoding="utf-8")
    defined = set(VOCABULARY.findall(text))
    assert defined, "the record defines no reason vocabulary"
    used = set()
    for _slug, reason in _rows().values():
        if reason.startswith("public"):
            used.add("public")
            continue
        found = re.findall(r"`([a-z-]+)`", reason)
        assert len(found) == 1, f"a reason should name exactly one term, got {reason!r}"
        used.add(found[0])
    assert used <= defined, f"reasons not in the vocabulary: {sorted(used - defined)}"
    assert defined <= used, (
        f"vocabulary defined and never used: {sorted(defined - used)}. A vocabulary "
        f"that outgrows the table is a sign the table went stale."
    )


@pytest.mark.parametrize(
    "route",
    [
        "final-construct-annotation",
        "gc-calculator",
        "lambda-red",
        "prokaryotic-expression-analysis",
        "rna-analysis",
        "sequence-alignment",
    ],
)
def test_the_no_web_counterpart_group_is_the_group_the_code_comments(route: str):
    """The record quotes a comment in tool_catalog.py; the quote has to still apply."""
    assert route in DESKTOP_ONLY_ROUTES, (
        f"{route} is recorded as having no web counterpart but is no longer in "
        f"DESKTOP_ONLY_ROUTES"
    )
    assert _rows()[route][1] == "`no-web-counterpart`"
    catalog = (ROOT / "cloneone" / "desktop" / "tool_catalog.py").read_text(encoding="utf-8")
    assert "no counterpart in the web pages" in catalog, (
        "the record quotes this comment as its evidence; it has been removed"
    )


def test_nothing_is_recorded_as_held_back_for_validation():
    """The README implies validation gates exposure. For these twelve it did not.

    If a tool is ever genuinely withheld pending validation, this test should
    fail and the record and the README should both be revisited -- which is the
    point of asserting it rather than only writing it down.
    """
    reasons = {reason for _slug, reason in _rows().values()}
    assert not any("validation" in reason for reason in reasons), (
        "a tool is now recorded as withheld for validation; update "
        "docs/audit/TOOL_EXPOSURE.md's closing section, which states that none is"
    )
