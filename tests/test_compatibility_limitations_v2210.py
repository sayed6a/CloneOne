"""The five handoff wrappers say what their results do not establish.

Until 22 December 2026 every envelope built by `cloneone/services/
compatibility.py` carried one limitations string: "Interpret results in the
context of the selected input and settings." That is true of all software and
says nothing about any tool, and M-09 found it by exporting it --- the
provenance record of `protein_properties` declared no limitations at all, for
the tool whose instability index `VALIDATION_STATUS.md` sets out in full.

**None of the replacements is newly written.** Each is the string already
written for the same operation on the page that performs it, reused verbatim.
This file holds each to that source, so the two cannot drift apart, and so a
future edit to one is noticed rather than silently leaving the other behind.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from cloneone.services import compatibility as compat
from cloneone.services import reproducibility as repro
from cloneone.services.protein_analysis import calculate_protein_properties
from cloneone.services.sequence_io import parse_pasted_sequences

ROOT = Path(__file__).resolve().parents[1]
SERVICES = ROOT / "cloneone" / "services"

SEQUENCE = (
    "ATGGCTGGTAAAGAATTCTCTAGAGGATCCAAACGTGACCTGTTCGAAGCTAAAGGTCTGGAA"
    "CTGCTGAACCTGGAAAAAGCTTAA"
)
PROTEIN = "MAGKEFSRGSKRDLFEAKGLELLNLEKA"

#: Each wrapper's limitation, and the module that already carried it.
SOURCES = {
    "six_frame_translation": "translation.py",
    "primer_metrics": "primer_design.py",
    "commercial_restriction_scan": "restriction_mapping.py",
    "sequence_map": "plasmid_mapping.py",
}


@pytest.fixture(scope="module")
def document():
    return parse_pasted_sequences(">demo\n" + SEQUENCE)[0]


@pytest.fixture(scope="module")
def envelopes(document):
    """Every envelope this module builds, by tool id."""
    return {
        env.tool_id: env
        for env in (
            compat.six_frame_translation_result(document),
            compat.protein_properties_result(PROTEIN),
            compat.primer_metrics_result(SEQUENCE[:30], SEQUENCE[:22]),
            compat.restriction_scan_result(document),
            compat.sequence_map_result(document),
        )
    }


def test_every_wrapper_in_this_module_is_covered(envelopes):
    """Five envelopes, five tool ids. A sixth added later fails here until it
    is given a limitation, which is the point."""
    assert len(envelopes) == 5
    assert set(envelopes) == {
        "six_frame_translation",
        "protein_properties",
        "primer_metrics",
        "commercial_restriction_scan",
        "sequence_map",
    }


@pytest.mark.parametrize("tool_id", sorted(SOURCES))
def test_the_limitation_is_the_one_its_own_page_already_carried(tool_id, envelopes):
    """Transcription, not composition: the string must appear verbatim in the
    service that performs the same operation."""
    declared = compat.LIMITATIONS[tool_id]
    source = (SERVICES / SOURCES[tool_id]).read_text()
    unwrapped = " ".join(source.split())
    assert " ".join(declared.split()) in unwrapped, (
        f"{tool_id}: the limitation no longer matches {SOURCES[tool_id]}"
    )


def test_protein_properties_reads_its_limitations_from_the_service(envelopes):
    """Not copied at all: `calculate_protein_properties` returns its own list,
    which `expression_tools.protein_properties` drops on the way through."""
    from_service = calculate_protein_properties(PROTEIN)["limitations"]
    assert from_service
    declared = envelopes["protein_properties"].evidence[0].limitations
    for sentence in from_service:
        assert sentence in declared


@pytest.mark.parametrize(
    "tool_id",
    [
        "six_frame_translation",
        "protein_properties",
        "primer_metrics",
        "commercial_restriction_scan",
        "sequence_map",
    ],
)
def test_the_provenance_record_now_declares_limitations(tool_id, envelopes):
    """The end the whole exercise was for. Every one of these exported
    `"limitations": null` this morning."""
    built = repro.declared_record(envelopes[tool_id])
    assert built["limitations"], f"{tool_id} still declares no limitations"
    assert "limitations" not in repro.missing_declarations(built)


def test_the_boilerplate_is_gone_from_this_module():
    """The string itself, not just its effect. `reproducibility.py` still
    recognises it, because recognising it is what stops it being exported as a
    real limitation if it ever comes back."""
    source = (SERVICES / "compatibility.py").read_text()
    for text in repro.BOILERPLATE_LIMITATIONS:
        assert text not in source, f"the boilerplate returned: {text}"


def test_no_wrapper_declares_the_boilerplate(envelopes):
    for tool_id, envelope in envelopes.items():
        for item in envelope.evidence:
            assert item.limitations not in repro.BOILERPLATE_LIMITATIONS, tool_id
            assert item.limitations.strip(), f"{tool_id} has an empty limitations string"
