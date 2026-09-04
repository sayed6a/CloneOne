"""Result-envelope adapters around CloneOne's current scientific engines.

The adapters intentionally delegate every calculation to the existing modules.
They add stable result, evidence and hand-off metadata without altering results.
"""

from __future__ import annotations

from dataclasses import asdict

from cloneone import __version__
from cloneone.core.contracts import EvidenceKind, EvidenceRecord, ResultEnvelope, SequenceDocument
from expression_tools import protein_properties
from final_review_tools import six_frame_translations
from primer_tools import primer_metrics
from restriction_tools import commercial_site_scan
from visualization import linear_map_svg, plasmid_svg


def _direct_evidence(statement: str, method: str) -> list[EvidenceRecord]:
    return [
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=statement,
            method=method,
            limitations="Interpret results in the context of the selected input and settings.",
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
            "final_review_tools.six_frame_translations",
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
            "expression_tools.protein_properties",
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
            "primer_tools.primer_metrics",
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
            "restriction_tools.commercial_site_scan",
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
        ),
        export_targets=["svg", "json"],
        handoff_targets=["construct_review"],
    )
