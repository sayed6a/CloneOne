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


# ---------------------------------------------------------------------------
# Deriving the declarations instead of hand-writing them
#
# The first version of this module left `units` and `limitations` to the
# caller, on the grounds that naming either is a scientific statement. That was
# half right. Both turn out to be recorded in this repository already, and the
# honest move is to read them out rather than to ask for them again:
#
#   * `EvidenceRecord.limitations` is set in 28 service modules, by whoever
#     wrote the science. Nothing was exporting it as the result's limitations.
#   * Units are carried in the field names themselves -- `molecular_weight_kDa`,
#     `length_aa`, `tm_c` -- and in the export headers users already see
#     ("Tm (°C)", "GC (%)").
#
# What is *not* derived is anything that would require deciding what a number
# means. A field whose name carries no unit from the closed table below is
# reported as undeclared, never assigned a plausible one.
# ---------------------------------------------------------------------------

#: `compatibility.py`'s `_direct_evidence` helper attaches this to every tool it
#: wraps. It is true of all software and says nothing about any tool, so it is
#: not counted as a limitations declaration. Recognising it is the point: a
#: record that reported this string as its limitations would look declared and
#: be empty.
BOILERPLATE_LIMITATIONS = frozenset({
    "Interpret results in the context of the selected input and settings.",
})

#: Field-name suffix to unit. A closed table, longest suffix first, matched
#: exactly at the end of the final path segment. This is transcription of this
#: codebase's own naming convention, not an inference about meaning: `_kDa`
#: means kilodaltons because the author wrote kDa, and a field that ends in
#: nothing on this list gets no unit at all.
UNIT_SUFFIXES: tuple[tuple[str, str], ...] = (
    ("_kcal_mol", "kcal/mol"),
    ("_percent", "%"),
    ("_bits", "bits"),
    ("_kda", "kDa"),
    ("_bp", "bp"),
    ("_nt", "nt"),
    ("_aa", "aa"),
    ("_da", "Da"),
    ("_c", "°C"),
)


#: Coordinate-convention suffixes, read the same way as the unit table above.
#: `restriction_mapper` emits `recognition_starts_0b` and
#: `recognition_positions_1b` in one result, so a record that declares a single
#: convention for the whole result misdescribes half of them. These put the
#: convention on the field that carries it, which is where this codebase
#: already wrote it.
COORDINATE_SUFFIXES: tuple[tuple[str, str], ...] = (
    ("_0b", INTERNAL_COORDINATES),
    ("_1b", UI_COORDINATES),
)


#: Fields whose unit is stated by name rather than by suffix, transcribed from
#: where this project already states it. Most are *dimensionless*, and saying so
#: is the point: the previous version left them undeclared, which reads as
#: "nobody knows", when in fact `protein_analysis.py` documents each one.
#:
#: The source for each is its own entry. Keys are matched against the lowercased
#: final path segment, so one entry covers both spellings where a field is
#: renamed between modules -- `theoretical_pi` in `protein_analysis.py` and
#: `theoretical_pI` in `expression_tools.py` are the same number.
#:
#: What is **not** here: anything this project does not document. A number whose
#: meaning is not written down anywhere stays undeclared.
NAMED_FIELD_UNITS: dict[str, str] = {
    # protein_analysis.py:388 reports pI as "Sequence-derived" rather than in a
    # unit, but the quantity is a pH by definition: VALIDATION_STATUS.md records
    # that the test asserts net charge within 1e-4 of zero *at the reported pI*.
    "theoretical_pi": "pH",
    # protein_analysis.py:235 -- "GRAVY is an average on the Kyte-Doolittle
    # scale (-4.5 to +4.5)".
    "gravy": "dimensionless (mean Kyte-Doolittle hydropathy, -4.5 to +4.5)",
    # protein_analysis.py:241 -- "Dipeptide-composition estimate; threshold 40
    # is predictive, not an experimental measurement."
    "instability_index": "dimensionless (dipeptide-composition index, threshold 40)",
    # protein_analysis.py:394 -- "Ikai composition formula".
    "aliphatic_index": "dimensionless (Ikai composition formula)",
    # expression_tools.py:428 -- Biopython's ProteinAnalysis.aromaticity(), the
    # relative frequency of F, W and Y. A fraction of the residues.
    "aromaticity": "dimensionless (fraction of residues)",
    # expression_tools.py:425-430 -- the three values of Biopython's
    # secondary_structure_fraction(). Fractions of the residues.
    "fraction_helix": "dimensionless (fraction of residues)",
    "fraction_turn": "dimensionless (fraction of residues)",
    "fraction_sheet": "dimensionless (fraction of residues)",
    # protein_analysis.py:390-391 -- "M^-1 cm^-1 at 280 nm".
    "extinction_coefficient_reduced_molar": "M^-1 cm^-1 at 280 nm",
    "extinction_coefficient_disulfide_molar": "M^-1 cm^-1 at 280 nm",
    # protein_analysis.py _absorbance_0_1_percent -- ProtParam's "Abs 0.1%".
    # An absorbance is dimensionless, but it means nothing without the
    # concentration and path length it was computed for, so both are named.
    "absorbance_0_1_percent_reduced": "dimensionless (A280 of 1 g/L, 1 cm path)",
    "absorbance_0_1_percent_disulfide": "dimensionless (A280 of 1 g/L, 1 cm path)",
    # protein_analysis.py _net_charge_curve. The charge is a sum of fractional
    # residue charges, so it is a formal charge in units of e and not an
    # integer: 3.4983 at pH 7 is the expected shape of the number.
    "net_charge": "e (elementary charge, sum of fractional residue charges)",
    "net_charge_at_ph_7": "e (elementary charge, sum of fractional residue charges)",
    # The abscissa of that curve. A pH, by construction of the grid.
    "ph": "pH",
}


def numeric_fields(results: Any, prefix: str = "") -> dict[str, Any]:
    """Every number in a result tree, by dotted path.

    Booleans are skipped: `True` is an `int` in Python and a flag has no unit.
    A list contributes one path ending in `[]`, because its elements share a
    schema and a unit declared per index would be unreadable.
    """
    found: dict[str, Any] = {}
    if isinstance(results, Mapping):
        for key, value in results.items():
            found.update(numeric_fields(value, f"{prefix}.{key}" if prefix else str(key)))
    elif isinstance(results, (list, tuple)):
        if results:
            found.update(numeric_fields(results[0], f"{prefix}[]"))
    elif isinstance(results, bool):
        pass
    elif isinstance(results, (int, float)):
        found[prefix] = results
    return found


def units_from_field_names(results: Any) -> dict[str, str] | None:
    """The units this result's own field names declare.

    Returns only what the names say; the remainder is reported by
    `undeclared_units` rather than filled in here.

    The three return values are distinct on purpose, for the same reason
    `limitations_from_evidence` returns `None` rather than `[]`:

    * `{}` -- the result holds no numbers at all, so there are genuinely no
      units to declare. A plasmid map returning two SVG strings is this case.
    * `None` -- the result holds numbers and not one field name carries a unit,
      so nobody has declared them. Saying `{}` here would assert that a set of
      undeclared numbers is dimensionless.
    * a partial mapping -- some fields declare a unit and some do not, which is
      the usual case and what `undeclared_units` exists to report.
    """
    numbers = numeric_fields(results)
    if not numbers:
        return {}
    units: dict[str, str] = {}
    for path in numbers:
        leaf = path.rsplit(".", 1)[-1].removesuffix("[]").lower()
        # A name this project documents outright beats a suffix read off it.
        if leaf in NAMED_FIELD_UNITS:
            units[path] = NAMED_FIELD_UNITS[leaf]
            continue
        for suffix, unit in (*COORDINATE_SUFFIXES, *UNIT_SUFFIXES):
            if leaf.endswith(suffix) and len(leaf) > len(suffix):
                units[path] = unit
                break
    return units or None


def coordinates_from_field_names(results: Any) -> str | None:
    """The one coordinate convention this result uses, if it uses only one.

    Returns `None` when the result names no convention *and* when it names two.
    The second case is the one worth having: a result that reports both
    `recognition_starts_0b` and `recognition_positions_1b` has no single
    convention, and asserting one at the top of the record would misdescribe
    half its coordinates. The per-field entries in `units` carry the truth
    there, so nothing is lost by declining to summarise it.
    """
    conventions = {
        unit
        for unit in (units_from_field_names(results) or {}).values()
        if unit in {convention for _suffix, convention in COORDINATE_SUFFIXES}
    }
    if len(conventions) == 1:
        return conventions.pop()
    return None


def limitations_from_evidence(envelope: ResultEnvelope) -> list[str] | None:
    """What the tool's own evidence records say the result does not establish.

    Deduplicated, order preserved, boilerplate dropped.

    **Returns `None`, not `[]`, when nothing specific was found**, and the
    difference is the whole point of this function. `[]` means "declared, and
    there are none"; a tool whose only limitations string was the boilerplate
    has not declared that. Reporting it as `[]` would state, in a file that
    reads as machine-verifiable fact, that a tool with known uncovered outputs
    has no limitations -- which is how `protein_properties` would have exported
    silence about its instability index. Only a person can say there are
    genuinely none, by passing `[]` to `record` themselves.
    """
    seen: list[str] = []
    for item in envelope.evidence:
        text = (item.limitations or "").strip()
        if text and text not in BOILERPLATE_LIMITATIONS and text not in seen:
            seen.append(text)
    return seen or None


def undeclared_units(built: Mapping[str, Any]) -> list[str]:
    """Numeric fields in the record that no unit covers.

    This is the counterpart to `missing_declarations`. That one catches a
    record with no units at all; this one catches the subtler failure -- a
    units mapping that is present, looks like a declaration, and silently
    omits half the numbers.
    """
    declared = built.get("units") or {}
    return [path for path in numeric_fields(built.get("results")) if path not in declared]


def declared_record(
    envelope: ResultEnvelope,
    *,
    documents: Sequence[SequenceDocument] = (),
    coordinates: str | None = None,
) -> dict[str, Any]:
    """A record whose declarations come from the tool, not from the caller.

    Units are read from the result's field names and limitations from its
    evidence records, so a tool is wired by calling this and saving `to_json`
    of what comes back -- no per-tool table to write and keep true.

    `coordinates` is derived from the field names too, and is left unrecorded
    rather than assumed. An earlier version defaulted it to the UI convention,
    which was a guess this module had no business making: `restriction_mapper`
    reports both conventions in one result, so the default was wrong for every
    `_0b` field it emits. Pass a value only when the tool's convention is known
    from outside its field names.

    This does **not** refuse a partial units mapping, and the choice is
    deliberate. Refusing would leave a tool with one unsuffixed field
    unexportable, and the pressure would be to give that field a plausible
    unit, which is the exact failure this module exists to prevent. The gap is
    reported by `undeclared_units` instead, where it can be read and fixed at
    the source: rename the field, or say in the open that the number is an
    index with no unit.
    """
    return record(
        envelope,
        documents=documents,
        coordinates=coordinates or coordinates_from_field_names(envelope.results),
        units=units_from_field_names(envelope.results),
        limitations=limitations_from_evidence(envelope),
    )
