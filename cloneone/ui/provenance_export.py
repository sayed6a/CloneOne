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


#: The two sentences the caption is built from. Each is a whole sentence with a
#: single `{p0}`, which is the shape `cloneone/ui/i18n.py` can translate: its
#: `_templates` turns a catalogue key containing `{p0}` into a pattern and
#: substitutes the matched text back into the translated target.
#:
#: The field names and JSON keys inside `{p0}` are deliberately **not**
#: translated. `coordinates`, `units` and `limitations` are the literal keys the
#: user will read in the downloaded file, and `six_frames[].frame_offset` is a
#: path into it. Translating either would describe a file that does not exist.
MISSING_SENTENCE = (
    "This record does not declare {p0}, which is exported as null and means "
    "not recorded rather than declared as none."
)
UNITLESS_SENTENCE = "This record carries no unit for {p0}."

#: How many field paths to name before counting the rest.
SHOWN_FIELDS = 4


def undeclared_notes(built: dict[str, Any]) -> tuple[str, ...]:
    """The sentences naming what this record does not declare.

    Read from the record itself rather than from a per-tool table, so they
    cannot drift away from the file the user is about to download.

    Returned as separate sentences, and rendered as separate captions, because
    that is what makes them translatable: `translate` matches a whole string
    against a catalogue template, so two sentences joined into one string match
    nothing and fall back to English.
    """
    notes: list[str] = []
    absent = missing_declarations(built)
    if absent:
        notes.append(MISSING_SENTENCE.replace("{p0}", ", ".join(absent)))
    unitless = undeclared_units(built)
    if unitless:
        shown = ", ".join(unitless[:SHOWN_FIELDS])
        if len(unitless) > SHOWN_FIELDS:
            shown += f", and {len(unitless) - SHOWN_FIELDS} more"
        notes.append(UNITLESS_SENTENCE.replace("{p0}", shown))
    return tuple(notes)


def undeclared_summary(built: dict[str, Any]) -> str:
    """The notes as one string, for callers that want a single line.

    Not what the button renders -- it renders one caption per note, so each can
    be translated. Kept because reading the whole caption as one string is the
    natural thing to assert about.
    """
    return " ".join(undeclared_notes(built))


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
    where = caption_container or container
    for note in undeclared_notes(built):
        where.caption(note)
    return rendered


__all__ = [
    "HELP",
    "LABEL",
    "MISSING_SENTENCE",
    "UNITLESS_SENTENCE",
    "as_documents",
    "provenance_download_button",
    "undeclared_notes",
    "undeclared_summary",
]
