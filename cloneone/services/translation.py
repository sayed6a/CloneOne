"""Translate DNA directly in six reading frames, with legacy ORF adapters."""

from __future__ import annotations

import csv
import io

from Bio.Data import CodonTable
from Bio.Seq import Seq

from cloneone import __version__
from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)
from cloneone.services.codon_translation import translate_codon
from cloneone.services.orf_analysis import (
    OrfSettings,
    analyze_orfs,
    candidate_by_id,
    codon_alignment_rows,
)
from cloneone.services.project_results import fasta_record_text
from cloneone.services.protein_analysis import (
    calculate_protein_properties,
    protein_property_references,
)


def _translate_frame_codons(codons: list[str], genetic_code: int) -> str:
    """Translate a frame's codons, reusing the answer for a repeated codon.

    The codons handed in are always exactly three bases: the caller's slice
    stops two short of the end, so there is no partial codon to consider here.
    """

    return "".join(translate_codon(codon, genetic_code) for codon in codons)


def methionine_to_stop_segments(protein_sequence: str) -> list[tuple[int, int]]:
    """Return non-overlapping M-to-first-stop intervals for visual highlighting.

    Coordinates are zero-based and end-exclusive. This is deliberately a
    display helper, not an ORF predictor: an internal methionine does not open a
    nested interval while an earlier methionine is awaiting its first stop.
    """
    intervals: list[tuple[int, int]] = []
    start: int | None = None
    for index, symbol in enumerate(str(protein_sequence or "").upper()):
        if start is None:
            if symbol == "M":
                start = index
        elif symbol == "*":
            intervals.append((start, index + 1))
            start = None
    return intervals


def six_frame_translation_csv(
    document: SequenceDocument,
    envelope: ResultEnvelope,
) -> str:
    """Export one unchanged protein-sequence row for each reading frame."""
    output = io.StringIO(newline="")
    fields = (
        "Sequence name",
        "Frame",
        "Strand",
        "Frame offset (nt)",
        "Complete codons",
        "Protein sequence (one-letter; *=stop)",
    )
    writer = csv.DictWriter(output, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for frame in envelope.results.get("six_frames", []):
        writer.writerow(
            {
                "Sequence name": document.name,
                "Frame": frame.get("frame", ""),
                "Strand": "+" if int(frame.get("strand", 0) or 0) == 1 else "−",
                "Frame offset (nt)": int(frame.get("frame_offset", 0) or 0),
                "Complete codons": int(frame.get("codon_count", 0) or 0),
                "Protein sequence (one-letter; *=stop)": str(
                    frame.get("protein_sequence") or ""
                ),
            }
        )
    return output.getvalue()


def six_frame_translation_result(
    document: SequenceDocument,
    *,
    genetic_code: int = 11,
) -> ResultEnvelope:
    """Translate the supplied DNA directly in +1/+2/+3/-1/-2/-3 frames.

    This result intentionally contains no ORF candidates, ranking, suggested
    coding regions, or protein-analysis payload. Those are separate tools.
    """
    if (
        not isinstance(document, SequenceDocument)
        or document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}
    ):
        raise ValueError("Translate accepts DNA or RNA input.")

    if not document.is_valid or not document.sequence:
        raise ValueError(
            "Resolve the DNA or RNA input validation errors before translation."
        )

    try:
        table = CodonTable.unambiguous_dna_by_id[int(genetic_code)]
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(
            f"Unknown NCBI genetic code table: {genetic_code}"
        ) from exc

    sequence = document.sequence.upper().replace("U", "T")
    reverse = str(Seq(sequence).reverse_complement())
    six_frames: list[dict[str, object]] = []
    for strand, oriented in ((1, sequence), (-1, reverse)):
        for frame_offset in range(3):
            frame = f"{'+' if strand == 1 else '-'}{frame_offset + 1}"
            codons = [
                oriented[position : position + 3]
                for position in range(frame_offset, len(oriented) - 2, 3)
            ]
            six_frames.append(
                {
                    "frame": frame,
                    "strand": strand,
                    "frame_offset": frame_offset,
                    "coding_dna": oriented[
                        frame_offset:frame_offset + len(codons) * 3
                    ],
                    "genetic_code": int(genetic_code),

                    "codon_count": len(codons),
                    "protein_sequence": _translate_frame_codons(codons, int(genetic_code)),
                    "translation_label": (
                        f"Frame {frame} translated 5′→3′; ATG is M and stop codons are *"
                    ),
                }
            )

    return ResultEnvelope(
        tool_id="six_frame_translation",
        method_version=__version__,
        input_ids=[document.record_id],
        settings={"genetic_code": int(genetic_code)},
        results={
            "input_name": document.name,
            "genetic_code": {"table_id": int(genetic_code), "name": table.names[0]},
            "six_frames": six_frames,
        },
        warnings=(
            ["Ambiguous DNA codons are translated as X where the selected genetic-code table cannot resolve them."]
            if any("X" in str(row["protein_sequence"]) for row in six_frames)
            else []
        ),
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="The supplied DNA was translated directly in all six reading frames.",
                method="Codon translation using the selected NCBI genetic-code table",
                source_id="ncbi_genetic_codes",
                limitations=(
                    "A translated frame is not evidence of an expressed protein or a biologically validated CDS."
                ),
            )
        ],
        references=[
            ReferenceRecord(
                source_id="ncbi_genetic_codes",
                title="The Genetic Codes",
                citation="NCBI Taxonomy genetic-code tables",
                url="https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi",
            )
        ],
        export_targets=["protein_FASTA"],
        handoff_targets=["Protein Sequence Analysis"],
    )


def translation_from_orf_analysis(
    document: SequenceDocument,
    orf_analysis: ResultEnvelope,
    *,
    candidate_id: str | None = None,
    half_life_context: str = "E. coli (in vivo)",
    include_protein_properties: bool = True,
    include_codon_alignment: bool = True,
) -> ResultEnvelope:
    """Build a translation result without rerunning or replacing ORF selection logic."""
    if orf_analysis.tool_id != "shared_six_frame_orf_analysis":
        raise ValueError("Translate requires a shared six-frame ORF-analysis result.")
    selected_id = candidate_id or str(orf_analysis.results.get("best_candidate_id") or "")
    if not selected_id:
        raise ValueError("No ORF candidate is available for translation.")
    candidate = candidate_by_id(orf_analysis, selected_id)
    genetic_code = int(orf_analysis.results["genetic_code"]["table_id"])
    properties = (
        calculate_protein_properties(
            candidate["protein_sequence"],
            half_life_context=half_life_context,
        )
        if include_protein_properties
        else None
    )
    codon_alignment = (
        codon_alignment_rows(document, candidate, genetic_code)
        if include_codon_alignment
        else None
    )
    return ResultEnvelope(
        tool_id="translate_selected_orf",
        method_version=__version__,
        input_ids=list(orf_analysis.input_ids),
        settings={
            **orf_analysis.settings,
            "selected_candidate_id": selected_id,
            "half_life_context": half_life_context if include_protein_properties else "",
            "protein_properties_included": include_protein_properties,
            "codon_alignment_included": include_codon_alignment,
        },
        results={
            "orf_analysis": orf_analysis.results,
            "selected_candidate": candidate,
            **({"codon_alignment": codon_alignment} if include_codon_alignment else {}),
            "protein_properties": properties,
        },
        warnings=(
            list(orf_analysis.warnings)
            + (list(properties.get("limitations", [])) if properties else [])
        ),
        evidence=list(orf_analysis.evidence)
        + ([
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Protein physicochemical properties were calculated from the selected translated sequence.",
                method="Biopython ProteinAnalysis with explicitly reported ProtParam-style assumptions",
                source_id="expasy_protparam_2003",
                limitations=(
                    "Properties are sequence-derived estimates and do not include post-translational modifications, cofactors or oligomerization."
                ),
            )
        ] if include_protein_properties else []),
        references=(
            list(orf_analysis.references)
            + (protein_property_references() if include_protein_properties else [])
        ),
        export_targets=["protein_FASTA"] if not include_protein_properties else ["protein_FASTA", "translation_report", "properties_CSV", "project"],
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


def frame_protein_fasta(document: SequenceDocument, frame: dict) -> str:
    """One reading frame's protein as FASTA, for the web page and the app alike."""
    return fasta_record_text(
        str(frame.get("protein_sequence") or ""),
        record_name=f"{document.name}_{frame['frame']}_protein",
        molecule_type=MoleculeType.PROTEIN,
        description="direct six-frame translation; * denotes stop codon",
    )
