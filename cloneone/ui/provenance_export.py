"""The download that makes a result re-checkable a year later (M-09).

Every other export on a tool page carries the answer. This one carries how the
answer was reached: the CloneOne version, the checksum of the input that was
read, the settings, the coordinate convention, the units, and what the tool's
own evidence says it does not establish.

**Why the caption matters as much as the button.** Some of what these records
export is `null`, which the schema defines as *not recorded* -- distinct from
*declared, and there are none*. That distinction is worthless if the interface
hides it, so the caption names what the record leaves undeclared at the moment
of download. A user who opens the file and finds a null should have been told
to expect it.

What is actually null, measured rather than assumed: **limitations are fine**
on every tool wired here -- each one writes a specific limitations string onto
its evidence, so none of these pages exports a null for it. The nulls are
`units`, for numeric fields whose names carry no unit, and `coordinates`, for
results that name no convention or name two. The five tools stuck on
`compatibility.py`'s boilerplate limitation are its handoff wrappers, not these
pages.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from cloneone.core.contracts import ResultEnvelope, SequenceDocument
from cloneone.services.export_branding import branded_download_button, safe_export_stem
from cloneone.services.reproducibility import (
    declared_record,
    missing_declarations,
    to_json,
    undeclared_units,
)

LABEL = "Download provenance record (JSON)"

HELP = (
    "How this result was produced: CloneOne version, the checksum of the input "
    "that was read, the settings, the coordinate convention, the units, and the "
    "limitations the tool declares. Intended for a methods section or a "
    "re-check, not for re-importing into CloneOne."
)


def as_documents(*candidates: Any) -> list[SequenceDocument]:
    """Keep only the real documents among what a page has to hand.

    Several pages hold their input in a variable that may legitimately be
    `None` before a result exists, and guard it with `isinstance` wherever they
    use it. This is that guard, named once, so a call site can pass what it has
    without the record silently acquiring an input it cannot describe.
    """
    return [item for item in candidates if isinstance(item, SequenceDocument)]


def undeclared_summary(built: dict[str, Any]) -> str:
    """One sentence naming what this record does not declare, or an empty one.

    Read from the record itself rather than from a per-tool table, so it cannot
    drift away from the file the user is about to download.
    """
    notes: list[str] = []
    absent = missing_declarations(built)
    if absent:
        notes.append(
            "declares no " + ", ".join(absent) + " (exported as null, meaning not recorded "
            "rather than none)"
        )
    unitless = undeclared_units(built)
    if unitless:
        shown = ", ".join(unitless[:4])
        if len(unitless) > 4:
            shown += f", and {len(unitless) - 4} more"
        notes.append(f"carries no unit for {shown}")
    if not notes:
        return ""
    return "This record " + "; and ".join(notes) + "."


def provenance_download_button(
    container: Any,
    envelope: ResultEnvelope,
    *,
    documents: Sequence[SequenceDocument] = (),
    tool: str = "",
    key: str,
    stem: str = "",
    caption_container: Any = None,
) -> Any:
    """Render the provenance download, and state what it leaves undeclared.

    `caption_container` is where the honesty note goes; it defaults to the
    button's own container. Pass the page's main column when the button sits
    in a narrow one, so the sentence is readable.
    """
    built = declared_record(envelope, documents=documents)
    name = safe_export_stem(stem or envelope.tool_id, fallback="CloneOne_result")
    rendered = branded_download_button(
        container,
        LABEL,
        to_json(built),
        file_name=f"{name}_provenance.json",
        mime="application/json",
        tool=tool or envelope.tool_id,
        help=HELP,
        width="stretch",
        key=key,
    )
    summary = undeclared_summary(built)
    if summary:
        (caption_container or container).caption(summary)
    return rendered


__all__ = ["HELP", "LABEL", "as_documents", "provenance_download_button", "undeclared_summary"]
