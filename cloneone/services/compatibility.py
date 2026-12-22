"""Result-envelope adapters around CloneOne's current scientific engines.

The adapters intentionally delegate every calculation to the existing modules.
They add stable result, evidence and hand-off metadata without altering results.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict

from cloneone import __version__
from cloneone.core.contracts import EvidenceKind, EvidenceRecord, ResultEnvelope, SequenceDocument
from cloneone.legacy.expression_tools import protein_properties
from cloneone.legacy.final_review_tools import six_frame_translations
from cloneone.legacy.primer_tools import primer_metrics
from cloneone.legacy.restriction_tools import commercial_site_scan
from cloneone.legacy.visualization import linear_map_svg, plasmid_svg
from cloneone.services.protein_analysis import calculate_protein_properties

#: What each wrapper's operation is known not to establish.
#:
#: Until 22 December 2026 every wrapper here carried one string --- "Interpret
#: results in the context of the selected input and settings." --- which is true
#: of all software and says nothing about any tool. M-09 found it by exporting
#: it: the provenance record of `protein_properties` declared no limitations at
#: all, for the tool whose instability index `VALIDATION_STATUS.md` sets out in
#: full.
#:
#: **These strings are not new.** Each is the one already written for the same
#: operation on the page that performs it, reused verbatim so the two cannot
#: drift apart; `test_compatibility_limitations.py` holds each to its source.
#: The pair for `protein_properties` is read from the service at call time
#: rather than copied, because that service returns its own list.
LIMITATIONS: dict[str, str] = {
    # cloneone/services/translation.py:172
    "six_frame_translation": (
        "A translated frame is not evidence of an expressed protein or a "
        "biologically validated CDS."
    ),
    # cloneone/services/primer_design.py:427
    "primer_metrics": "Experimental PCR optimization and validation remain required.",
    # cloneone/services/restriction_mapping.py:227
    "commercial_restriction_scan": (
        "Commercial availability and reaction conditions can change; verify "
        "current vendor documentation."
    ),
    # cloneone/services/plasmid_mapping.py:419
    "sequence_map": "Annotations are only as reliable and current as the uploaded source record.",
}


def _direct_evidence(
    statement: str, method: str, limitations: str | Sequence[str] = ()
) -> list[EvidenceRecord]:
    """One evidence record. `limitations` is required in practice: a wrapper
    that passes none produces a record declaring none, which for these tools
    would be false."""
    if not isinstance(limitations, str):
        limitations = " ".join(limitations)
    return [
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=statement,
            method=method,
            limitations=limitations,
        )
    ]


def six_frame_translation_result(document: SequenceDocument) -> ResultEnvelope:
    translations = six_frame_translations(document.sequence)
    return ResultEnvelope(
        tool_id="six_frame_translation",
        method_version=__version__,
        input_ids=[document.record_id],
        results={"translations": translations},
        evidence=_direct_evidence(
            "Translations were calculated directly from the nucleotide sequence.",
            "cloneone.legacy.final_review_tools.six_frame_translations",
            LIMITATIONS["six_frame_translation"],
        ),
        export_targets=["json"],
        handoff_targets=["protein_analysis", "construct_review"],
    )


def protein_properties_result(protein: str, *, input_id: str = "protein") -> ResultEnvelope:
    properties = protein_properties(protein)
    return ResultEnvelope(
        tool_id="protein_properties",
        method_version=__version__,
        input_ids=[input_id],
        results={"properties": properties},
        evidence=_direct_evidence(
            "Protein properties were calculated from the supplied amino-acid sequence.",
            "cloneone.legacy.expression_tools.protein_properties",
            # Read from the service rather than copied: calculate_protein_properties
            # returns its own list, and expression_tools.protein_properties drops it.
            calculate_protein_properties(protein)["limitations"],
        ),
        export_targets=["json", "csv"],
        handoff_targets=["expression_review"],
    )


def primer_metrics_result(
    full_sequence: str,
    annealing_sequence: str,
    overlap_sequence: str = "",
    *,
    input_id: str = "primer",
) -> ResultEnvelope:
    metrics = primer_metrics(full_sequence, annealing_sequence, overlap_sequence)
    return ResultEnvelope(
        tool_id="primer_metrics",
        method_version=__version__,
        input_ids=[input_id],
        results={"metrics": asdict(metrics)},
        settings={"overlap_supplied": bool(overlap_sequence)},
        evidence=_direct_evidence(
            "Primer metrics were calculated directly from the supplied sequences.",
            "cloneone.legacy.primer_tools.primer_metrics",
            LIMITATIONS["primer_metrics"],
        ),
        export_targets=["json", "csv"],
        handoff_targets=["primer_review", "pcr_setup"],
    )


def restriction_scan_result(
    document: SequenceDocument,
    *,
    circular: bool | None = None,
) -> ResultEnvelope:
    circular_input = document.topology == "circular" if circular is None else bool(circular)
    rows = commercial_site_scan(document.sequence, circular=circular_input)
    return ResultEnvelope(
        tool_id="commercial_restriction_scan",
        method_version=__version__,
        input_ids=[document.record_id],
        results={"sites": rows},
        settings={"circular": circular_input},
        evidence=_direct_evidence(
            "Restriction sites were found by direct sequence matching.",
            "cloneone.legacy.restriction_tools.commercial_site_scan",
            LIMITATIONS["commercial_restriction_scan"],
        ),
        export_targets=["json", "csv"],
        handoff_targets=["restriction_cloning", "construct_review"],
    )


def sequence_map_result(document: SequenceDocument, *, title: str | None = None) -> ResultEnvelope:
    map_title = title or document.name
    circular_svg = plasmid_svg(
        document.length,
        features=document.features,
        title=map_title,
    )
    linear_svg = linear_map_svg(document.length, features=document.features)
    return ResultEnvelope(
        tool_id="sequence_map",
        method_version=__version__,
        input_ids=[document.record_id],
        results={"circular_svg": circular_svg, "linear_svg": linear_svg},
        settings={"title": map_title, "topology": document.topology},
        evidence=_direct_evidence(
            "Map geometry was rendered directly from sequence length and feature coordinates.",
            "visualization.plasmid_svg and visualization.linear_map_svg",
            LIMITATIONS["sequence_map"],
        ),
        export_targets=["svg", "json"],
        handoff_targets=["construct_review"],
    )
