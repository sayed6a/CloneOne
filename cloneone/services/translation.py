"""Translate selected ORFs using the same Stage 4 ORF-analysis result."""

from __future__ import annotations

from cloneone import __version__
from cloneone.core.contracts import EvidenceKind, EvidenceRecord, ResultEnvelope, SequenceDocument
from cloneone.services.orf_analysis import (
    OrfSettings,
    analyze_orfs,
    candidate_by_id,
    codon_alignment_rows,
)
from cloneone.services.protein_analysis import (
    calculate_protein_properties,
    protein_property_references,
)


def translation_from_orf_analysis(
    document: SequenceDocument,
    orf_analysis: ResultEnvelope,
    *,
    candidate_id: str | None = None,
    half_life_context: str = "E. coli (in vivo)",
) -> ResultEnvelope:
    """Build a translation result without rerunning or replacing ORF selection logic."""
    if orf_analysis.tool_id != "shared_six_frame_orf_analysis":
        raise ValueError("Translate requires a shared six-frame ORF-analysis result.")
    selected_id = candidate_id or str(orf_analysis.results.get("best_candidate_id") or "")
    if not selected_id:
        raise ValueError("No ORF candidate is available for translation.")
    candidate = candidate_by_id(orf_analysis, selected_id)
    genetic_code = int(orf_analysis.results["genetic_code"]["table_id"])
    properties = calculate_protein_properties(
        candidate["protein_sequence"],
        half_life_context=half_life_context,
    )
    return ResultEnvelope(
        tool_id="translate_selected_orf",
        method_version=__version__,
        input_ids=list(orf_analysis.input_ids),
        settings={
            **orf_analysis.settings,
            "selected_candidate_id": selected_id,
            "half_life_context": half_life_context,
        },
        results={
            "orf_analysis": orf_analysis.results,
            "selected_candidate": candidate,
            "codon_alignment": codon_alignment_rows(document, candidate, genetic_code),
            "protein_properties": properties,
        },
        warnings=list(orf_analysis.warnings) + list(properties.get("limitations", [])),
        evidence=list(orf_analysis.evidence)
        + [
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Protein physicochemical properties were calculated from the selected translated sequence.",
                method="Biopython ProteinAnalysis with explicitly reported ProtParam-style assumptions",
                source_id="expasy_protparam_2003",
                limitations=(
                    "Properties are sequence-derived estimates and do not include post-translational modifications, cofactors or oligomerization."
                ),
            )
        ],
        references=list(orf_analysis.references) + protein_property_references(),
        export_targets=["protein_FASTA", "translation_report", "properties_CSV", "project"],
        handoff_targets=["Design Primers", "Complement and Reverse", "project"],
    )


def run_translation(
    document: SequenceDocument,
    settings: OrfSettings | None = None,
    *,
    candidate_id: str | None = None,
    half_life_context: str = "E. coli (in vivo)",
) -> ResultEnvelope:
    analysis = analyze_orfs(document, settings)
    return translation_from_orf_analysis(
        document,
        analysis,
        candidate_id=candidate_id,
        half_life_context=half_life_context,
    )
