"""A machine-readable record of how a result was produced.

`ResultEnvelope.to_dict()` already serialises a result: the tool, the method
version, the settings, the evidence and the references. What it does not carry
is what somebody re-running the work a year later needs — which version of
CloneOne produced it, the checksum of the input it read, which coordinate
convention its numbers are in, what units they are in, and what the method is
known not to do. Those live in `SourceProvenance`, in `cloneone.__version__`,
in `cloneone/core/coordinates.py` and in `docs/SCIENTIFIC_LIMITS.md`, and
nothing assembled them (M-09).

This module assembles them. It computes nothing and changes no result.

**The distinction this schema is built around is declared-as-none versus
not-recorded.** An exported record that simply omits its units is indis-
tinguishable from one whose numbers are dimensionless, and an omitted
coordinate convention is how an off-by-one becomes permanent. So every field is
always present, and `null` means "nobody declared this" while an empty object
or list means "declared, and there are none". A reader can tell those apart;
`strict_record` refuses to produce the first kind at all, for an export that
has to stand on its own.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from typing import Any

from cloneone import __version__
from cloneone.core.contracts import ResultEnvelope, SequenceDocument

#: Bump when a field changes meaning or is removed, never for an addition.
SCHEMA = "cloneone.result-provenance/1"

REPOSITORY = "https://github.com/sayed6a/CloneOne"

#: The two conventions in this codebase. `cloneone/core/coordinates.py`
#: converts between them: internally 0-based half-open, 1-based inclusive at
#: the interface. A record must say which its numbers are in, because the two
#: differ by one at the start and agree at the end, which is the hardest kind
#: of discrepancy to notice in an export.
INTERNAL_COORDINATES = "0-based half-open [start, end)"
UI_COORDINATES = "1-based inclusive [start, end]"

#: Where a reader should go for what a method does not do. Named rather than
#: copied: transcribing limitations into every export is how they drift.
LIMITS_DOCUMENT = "docs/SCIENTIFIC_LIMITS.md"
VALIDATION_DOCUMENT = "VALIDATION_STATUS.md"


def _input_record(document: SequenceDocument) -> dict[str, Any]:
    """One input, identified by content rather than by name.

    The checksum is the point of this. A filename says nothing about whether
    the file still holds what it held; `SourceProvenance.sha256` does, and it
    was already being recorded and never exported.
    """
    source = document.source
    return {
        "record_id": document.record_id,
        "name": document.name,
        "molecule_type": str(getattr(document.molecule_type, "value", document.molecule_type)),
        "topology": document.topology,
        "length": len(document.sequence),
        "sha256": source.sha256 or None,
        "source_method": source.method or None,
        "filename": source.filename or None,
        "format": source.format or None,
        "parser": source.parser or None,
        "parser_version": source.parser_version or None,
        "size_bytes": source.size_bytes or None,
    }


def record(
    envelope: ResultEnvelope,
    *,
    documents: Sequence[SequenceDocument] = (),
    coordinates: str | None = None,
    units: Mapping[str, str] | None = None,
    limitations: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Everything known about how this result was produced.

    `coordinates`, `units` and `limitations` default to `None`, which the
    record reports as `null`: not recorded. Pass `{}` or `[]` to say that a
    tool genuinely has none. Nothing here is inferred — a unit this module
    guessed would be worse than a unit it admitted it did not know.
    """
    serialised = envelope.to_dict()
    return {
        "schema": SCHEMA,
        "software": {
            "name": "CloneOne",
            "version": __version__,
            "repository": REPOSITORY,
        },
        "method": {
            "tool_id": envelope.tool_id,
            "method_version": envelope.method_version,
        },
        "result_id": envelope.result_id,
        "created_at": envelope.created_at,
        "inputs": [_input_record(document) for document in documents],
        "input_ids": list(envelope.input_ids),
        "parameters": serialised["settings"],
        "coordinates": coordinates,
        "units": dict(units) if units is not None else None,
        "results": serialised["results"],
        "warnings": list(envelope.warnings),
        "evidence": serialised["evidence"],
        "references": serialised["references"],
        "limitations": list(limitations) if limitations is not None else None,
        "limitations_document": LIMITS_DOCUMENT,
        "validation_document": VALIDATION_DOCUMENT,
    }


#: The fields that make a record reproducible rather than merely complete.
DECLARATIONS = ("coordinates", "units", "limitations")


def missing_declarations(built: Mapping[str, Any]) -> list[str]:
    """Which of the declared-by-hand fields nobody filled in."""

    return [name for name in DECLARATIONS if built.get(name) is None]


def strict_record(
    envelope: ResultEnvelope,
    *,
    documents: Sequence[SequenceDocument] = (),
    coordinates: str,
    units: Mapping[str, str],
    limitations: Sequence[str],
) -> dict[str, Any]:
    """A record with every declaration filled in, or an error saying which is not.

    For an export that leaves CloneOne and has to stand without the person who
    made it. The arguments have no defaults on purpose: a default would be a
    guess, and this is the function whose whole job is not to guess.
    """
    built = record(
        envelope,
        documents=documents,
        coordinates=coordinates,
        units=units,
        limitations=limitations,
    )
    absent = missing_declarations(built)
    if absent:
        raise ValueError(
            "A record for export must declare " + ", ".join(absent) + ". "
            "Pass an empty mapping or list to state that there are none."
        )
    unchecksummed = [item["name"] for item in built["inputs"] if not item["sha256"]]
    if unchecksummed:
        raise ValueError(
            "These inputs carry no checksum, so the record cannot identify what was "
            "read: " + ", ".join(unchecksummed)
        )
    return built


def to_json(built: Mapping[str, Any], *, indent: int = 2) -> str:
    """The record as JSON, byte-for-byte reproducible for the same input.

    Keys are sorted and the text ends in a newline so two exports of the same
    result compare equal, and so a checksum of the file means something.
    """
    return json.dumps(built, indent=indent, sort_keys=True, ensure_ascii=False) + "\n"
