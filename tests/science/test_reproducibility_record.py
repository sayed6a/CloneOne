"""The machine-readable provenance record, built from real results.

M-09: the envelope already serialised a result, but nothing assembled the
things somebody re-running the work needs -- the CloneOne version, the
checksum of what was read, the coordinate convention, the units, and what the
method does not do.

These tests drive real services rather than a synthetic envelope, because the
whole value of the record is that the fields come from data the project was
already carrying. A fixture-built envelope would prove the function copies
dictionaries, which was never in doubt.
"""

from __future__ import annotations

import json

import pytest

from cloneone import __version__
from cloneone.services import six_frame_translation_result
from cloneone.services.reproducibility import (
    DECLARATIONS,
    SCHEMA,
    UI_COORDINATES,
    missing_declarations,
    record,
    strict_record,
    to_json,
)
from cloneone.services.sequence_io import document_from_sequence, parse_pasted_sequences

SEQUENCE = "ATGAAAGGGTGTTAA"


def _pasted(sequence: str, name: str = "kanr-fragment"):
    """A document from the paste path, which records a checksum of what it read.

    `document_from_sequence` is not used here: it takes a bare string with no
    original bytes and records no checksum, which
    `test_a_derived_document_carries_no_checksum_to_export` holds as the known
    gap it is.
    """
    documents = parse_pasted_sequences(f">{name}\n{sequence}\n")
    document = documents[0] if isinstance(documents, list) else documents
    assert document.source.sha256, "the paste path stopped recording a checksum"
    return document


@pytest.fixture
def document():
    return _pasted(SEQUENCE)


@pytest.fixture
def envelope(document):
    return six_frame_translation_result(document)


def test_the_record_identifies_the_software_that_made_it(envelope, document):
    built = record(envelope, documents=[document])
    assert built["schema"] == SCHEMA
    assert built["software"]["name"] == "CloneOne"
    assert built["software"]["version"] == __version__
    assert built["method"]["tool_id"] == envelope.tool_id
    assert built["method"]["method_version"] == envelope.method_version


def test_the_record_identifies_the_input_by_content_not_by_name(envelope, document):
    """A filename says nothing about whether the file still holds what it held."""
    built = record(envelope, documents=[document])
    assert len(built["inputs"]) == 1
    entry = built["inputs"][0]
    assert entry["sha256"] == document.source.sha256
    assert entry["sha256"], "the document carried no checksum to export"
    assert entry["length"] == len(SEQUENCE)
    assert entry["name"] == "kanr-fragment"
    assert entry["topology"] == document.topology


def test_a_different_input_gives_a_different_checksum(envelope, document):
    """Non-vacuous: the checksum must follow the content, not the shape."""
    other = _pasted(SEQUENCE + "G")
    mine = record(envelope, documents=[document])["inputs"][0]["sha256"]
    theirs = record(envelope, documents=[other])["inputs"][0]["sha256"]
    assert mine != theirs


def test_an_undeclared_field_is_null_and_never_absent(envelope, document):
    """The distinction the schema exists for.

    A record that omits its units cannot be told apart from one whose numbers
    are dimensionless, and an omitted coordinate convention is how an
    off-by-one becomes permanent.
    """
    built = record(envelope, documents=[document])
    for name in DECLARATIONS:
        assert name in built, f"{name} is absent rather than null"
        assert built[name] is None
    assert missing_declarations(built) == list(DECLARATIONS)


def test_declared_as_none_is_not_the_same_as_not_recorded(envelope, document):
    built = record(envelope, documents=[document], units={}, limitations=[])
    assert built["units"] == {}
    assert built["limitations"] == []
    assert built["units"] is not None and built["limitations"] is not None
    # Only the one still undeclared is reported.
    assert missing_declarations(built) == ["coordinates"]


@pytest.mark.parametrize("absent", DECLARATIONS)
def test_a_strict_record_refuses_each_missing_declaration_by_name(envelope, document, absent):
    """And says which one is missing, rather than failing generically."""
    complete = {
        "coordinates": UI_COORDINATES,
        "units": {},
        "limitations": [],
    }
    complete[absent] = None
    with pytest.raises(ValueError, match=f"must declare.*{absent}"):
        strict_record(envelope, documents=[document], **complete)


def test_a_derived_document_carries_no_checksum_to_export(envelope):
    """A known gap, recorded rather than papered over.

    `document_from_sequence` builds a document from a bare string -- a
    translation handed from one tool to another, a sequence typed in -- and
    records no checksum, because there were no original bytes to hash. The
    sequence itself could be hashed, and `cloneone/services/primer_design.py`
    does exactly that elsewhere, so this is unevenness rather than
    impossibility. It is M-09's "exports are uneven" in one line.

    `strict_record` refuses such a document instead of exporting a record whose
    input cannot be identified, which is the behaviour this test pins.
    """
    derived = document_from_sequence(SEQUENCE, name="handed-over")
    assert derived.source.sha256 == ""
    built = record(envelope, documents=[derived])
    assert built["inputs"][0]["sha256"] is None, (
        "an absent checksum must serialise as null, not as an empty string that "
        "reads like a value"
    )
    with pytest.raises(ValueError, match="no checksum"):
        strict_record(
            envelope,
            documents=[derived],
            coordinates=UI_COORDINATES,
            units={},
            limitations=[],
        )


def test_a_complete_strict_record_is_accepted(envelope, document):
    built = strict_record(
        envelope,
        documents=[document],
        coordinates=UI_COORDINATES,
        units={"frame": "frame number, -3..+3"},
        limitations=["Reports residues only; does not evaluate initiation context."],
    )
    assert missing_declarations(built) == []
    assert built["coordinates"] == UI_COORDINATES
    assert built["units"]["frame"].startswith("frame number")


def test_the_record_carries_every_field_the_plan_asks_for(envelope, document):
    built = record(envelope, documents=[document], coordinates=UI_COORDINATES)
    expected = {
        "version": built["software"]["version"],
        "algorithm": built["method"]["tool_id"],
        "input checksum": built["inputs"][0]["sha256"],
        "parameters": built["parameters"],
        "units": "units" in built,
        "coordinate convention": built["coordinates"],
        "references": built["references"],
        "limitations": "limitations" in built,
    }
    for field, value in expected.items():
        assert value is not None and value is not False, f"{field} is missing"
    assert built["limitations_document"].endswith("SCIENTIFIC_LIMITS.md")
    assert built["validation_document"].endswith("VALIDATION_STATUS.md")


def test_the_record_round_trips_through_json_unchanged(envelope, document):
    built = record(envelope, documents=[document], coordinates=UI_COORDINATES, units={})
    assert json.loads(to_json(built)) == built


def test_the_same_result_serialises_to_the_same_bytes(envelope, document):
    """Otherwise a checksum of the exported file would mean nothing."""
    first = to_json(record(envelope, documents=[document], coordinates=UI_COORDINATES))
    second = to_json(record(envelope, documents=[document], coordinates=UI_COORDINATES))
    assert first == second
    assert first.endswith("\n")


def test_the_keys_are_written_in_sorted_order(envelope, document):
    """Comparing two exports of the same object proves nothing about ordering.

    Python preserves insertion order, so the test above passes whether or not
    the keys are sorted -- it caught nothing when `sort_keys` was removed in a
    mutation sweep. What sorting actually buys is that two records holding the
    same data compare equal whatever order they were assembled in, so the
    ordering has to be asserted directly.
    """
    text = to_json(record(envelope, documents=[document], coordinates=UI_COORDINATES))
    top_level = [
        line.split('"')[1]
        for line in text.splitlines()
        if line.startswith("  \"") and '":' in line
    ]
    assert top_level == sorted(top_level), f"top-level keys are not sorted: {top_level}"
    assert "schema" in top_level and "software" in top_level

    # And the same data assembled in a different order gives the same bytes.
    built = record(envelope, documents=[document], coordinates=UI_COORDINATES)
    shuffled = dict(reversed(list(built.items())))
    assert to_json(shuffled) == text


def test_the_results_and_references_are_the_envelope_s_own(envelope, document):
    """The record reuses the provenance that exists; it does not rebuild it."""
    built = record(envelope, documents=[document])
    assert built["results"] == envelope.to_dict()["results"]
    assert built["references"] == envelope.to_dict()["references"]
    assert built["evidence"] == envelope.to_dict()["evidence"]
    assert built["warnings"] == list(envelope.warnings)
