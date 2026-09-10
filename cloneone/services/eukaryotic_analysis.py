"""Deterministic, annotation-aware eukaryotic analysis services.

The module deliberately avoids bundled biological-part or vector sequences.
Imported annotations are kept distinct from short motif screens, and motif
matches are never presented as experimentally verified features.
"""

from __future__ import annotations

import csv
import hashlib
import io
import re
from collections.abc import Iterable
from typing import Any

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
    SourceProvenance,
)
from cloneone.services.plasmid_design import detect_plasmid_modules

EUKARYOTIC_INPUT_TYPES = (
    "Coding sequence (CDS/cDNA)",
    "Transcript or mRNA",
    "Annotated genomic DNA",
    "Unannotated genomic DNA",
)

EUKARYOTIC_HOST_PROFILES: dict[str, dict[str, str]] = {
    "General mammalian cell": {
        "group": "Mammalian cell line",
        "description": "General mammalian nuclear-expression context",
    },
    "HEK293": {
        "group": "Mammalian cell line",
        "description": "Human embryonic kidney-derived expression context",
    },
    "CHO": {
        "group": "Mammalian cell line",
        "description": "Chinese hamster ovary-derived expression context",
    },
    "Sf9 / Sf21": {
        "group": "Insect cell line",
        "description": "Spodoptera frugiperda insect-cell expression context",
    },
    "High Five": {
        "group": "Insect cell line",
        "description": "Trichoplusia ni insect-cell expression context",
    },
    "Saccharomyces cerevisiae": {
        "group": "Yeast",
        "description": "Budding-yeast nuclear-expression context",
    },
    "Komagataella phaffii (Pichia pastoris)": {
        "group": "Yeast",
        "description": "Komagataella/Pichia nuclear-expression context",
    },
    "Other eukaryotic host": {
        "group": "Other eukaryotic expression host",
        "description": "User-defined eukaryotic expression context",
    },
}

EUKARYOTIC_EXPRESSION_MODES = (
    "Transient expression plasmid",
    "Stable/integrating construct",
    "Episomal/shuttle vector",
    "Baculovirus transfer vector",
)

EUKARYOTIC_SEQUENCE_REFERENCES = (
    ReferenceRecord(
        source_id="kozak_1987_context",
        title="An analysis of 5'-noncoding sequences from 699 vertebrate messenger RNAs",
        citation="Kozak M. Nucleic Acids Research 15(20):8125-8148 (1987)",
        doi="10.1093/nar/15.20.8125",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC306349/",
    ),
    ReferenceRecord(
        source_id="ncbi_genetic_codes",
        title="NCBI genetic codes",
        citation="National Center for Biotechnology Information",
        url="https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi",
    ),
)

PROTEIN_TARGETING_REFERENCES = (
    ReferenceRecord(
        source_id="signalp_6",
        title="SignalP 6.0 predicts all five types of signal peptides using protein language models",
        citation="Teufel F et al. Nature Biotechnology 40:1023-1025 (2022)",
        doi="10.1038/s41587-021-01156-3",
        url="https://www.nature.com/articles/s41587-021-01156-3",
    ),
    ReferenceRecord(
        source_id="deeploc_2",
        title="DeepLoc 2.0: multi-label subcellular localization prediction using protein language models",
        citation="Thumuluri V et al. Nucleic Acids Research 50:W228-W234 (2022)",
        doi="10.1093/nar/gkac278",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC9252801/",
    ),
)

EUKARYOTIC_VECTOR_REFERENCES = (
    ReferenceRecord(
        source_id="sikorski_hieter_1989",
        title="A system of shuttle vectors and yeast host strains designed for efficient manipulation of DNA",
        citation="Sikorski RS, Hieter P. Genetics 122(1):19-27 (1989)",
        doi="10.1093/genetics/122.1.19",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC1203683/",
    ),
    ReferenceRecord(
        source_id="tschopp_1987_aox",
        title="Expression of the lacZ gene from two methanol-regulated promoters in Pichia pastoris",
        citation="Tschopp JF et al. Nucleic Acids Research 15(9):3859-3876 (1987)",
        doi="10.1093/nar/15.9.3859",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC340787/",
    ),
    ReferenceRecord(
        source_id="smith_summers_fraser_1983",
        title="Production of human beta interferon in insect cells infected with a baculovirus expression vector",
        citation="Smith GE, Summers MD, Fraser MJ. Molecular and Cellular Biology 3(12):2156-2165 (1983)",
        doi="10.1128/mcb.3.12.2156-2165.1983",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC370086/",
    ),
)

_COORDINATE_FEATURE_TYPES = frozenset(
    {
        "cds",
        "exon",
        "intron",
        "mrna",
        "transcript",
        "five_prime_utr",
        "5'utr",
        "5' utr",
        "three_prime_utr",
        "3'utr",
        "3' utr",
        "promoter",
        "enhancer",
        "poly_a_signal",
        "polya_signal",
        "terminator",
    }
)
_HYDROPHOBIC = frozenset("AILMFWVY")
_CHARGED = frozenset("DEKR")


def _require_profile(host_profile: str) -> dict[str, str]:
    try:
        return EUKARYOTIC_HOST_PROFILES[host_profile]
    except KeyError as exc:
        raise ValueError(f"Unknown eukaryotic host profile: {host_profile}") from exc


def _nucleic_sequence(document: SequenceDocument) -> str:
    if not isinstance(document, SequenceDocument):
        raise TypeError("Eukaryotic sequence analysis requires a SequenceDocument.")
    if document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}:
        raise ValueError("Eukaryotic sequence analysis accepts DNA or RNA input.")
    if not document.is_valid:
        raise ValueError("The supplied sequence did not pass input validation.")
    return document.sequence.replace("U", "T")


def _feature_bounds(feature: dict[str, Any], sequence_length: int) -> tuple[int, int] | None:
    try:
        start = max(0, min(sequence_length, int(feature.get("start", 0))))
        end = max(0, min(sequence_length, int(feature.get("end", sequence_length))))
    except (TypeError, ValueError):
        return None
    return (start, end) if end > start else None


def _feature_label(feature: dict[str, Any], index: int) -> str:
    qualifiers = feature.get("qualifiers") or {}
    for key in ("gene", "label", "product", "locus_tag", "transcript_id"):
        values = qualifiers.get(key)
        if values and not isinstance(values, (list, tuple)):
            values = [values]
        if values and str(values[0]).strip():
            return str(values[0]).strip()
    return str(feature.get("label") or feature.get("type") or f"feature {index}")


def _feature_identifier(feature: dict[str, Any], index: int) -> str:
    return str(feature.get("feature_id") or f"source-feature-{index}")


def _feature_sequence(document: SequenceDocument, feature: dict[str, Any]) -> str:
    parts = feature.get("parts") or [
        {
            "start": feature.get("start", 0),
            "end": feature.get("end", document.length),
            "strand": feature.get("strand"),
        }
    ]
    chunks: list[str] = []
    for part in parts:
        bounds = _feature_bounds(part, document.length)
        if bounds is None:
            continue
        start, end = bounds
        chunk = document.sequence[start:end].replace("U", "T")
        strand = part.get("strand", feature.get("strand"))
        if strand in {-1, "-1"}:
            chunk = str(Seq(chunk).reverse_complement())
        chunks.append(chunk)
    return "".join(chunks)


def _kozak_context(sequence: str, start: int) -> tuple[str, str, str, str]:
    """Return context, -3 base, +4 base and a transparent two-position class."""
    if start < 3 or start + 3 >= len(sequence):
        context = sequence[max(0, start - 6) : min(len(sequence), start + 7)]
        return context, "", "", "Not assessable at sequence boundary"
    minus_three = sequence[start - 3]
    plus_four = sequence[start + 3]
    strong_positions = int(minus_three in {"A", "G"}) + int(plus_four == "G")
    strength = {2: "Strong core context", 1: "Intermediate core context", 0: "Weak core context"}[
        strong_positions
    ]
    return (
        sequence[max(0, start - 6) : min(len(sequence), start + 7)],
        minus_three,
        plus_four,
        strength,
    )


def _feature_kozak_context(
    document: SequenceDocument,
    feature: dict[str, Any],
    cds_sequence: str,
) -> tuple[str, str, str, str]:
    if not cds_sequence.startswith("ATG"):
        return "", "", "", "No annotated ATG start"
    bounds = _feature_bounds(feature, document.length)
    if bounds is None:
        return "", "", "", "Not assessable"
    start, end = bounds
    strand = feature.get("strand")
    if strand in {-1, "-1"}:
        left = max(0, end - 7)
        right = min(document.length, end + 6)
        oriented = str(Seq(document.sequence[left:right].replace("U", "T")).reverse_complement())
        expected_start = right - end
        return _kozak_context(oriented, expected_start)
    return _kozak_context(document.sequence.replace("U", "T"), start)


def _candidate(
    *,
    candidate_id: str,
    label: str,
    source: str,
    sequence: str,
    start: int,
    end: int,
    strand: int,
    context: tuple[str, str, str, str],
    stop_codons: set[str],
    upstream_aug_count: int = 0,
    candidate_class: str = "",
) -> dict[str, Any]:
    usable_length = len(sequence) - (len(sequence) % 3)
    terminal_codon = sequence[usable_length - 3 : usable_length] if usable_length >= 3 else ""
    return {
        "candidate_id": candidate_id,
        "label": label,
        "source": source,
        "start": start,
        "end": end,
        "ui_start": start + 1,
        "ui_end": end,
        "strand": strand,
        "length_nt": len(sequence),
        "complete_start": sequence.startswith("ATG"),
        "complete_stop": terminal_codon in stop_codons,
        "in_frame_length": len(sequence) % 3 == 0,
        "kozak_context": context[0],
        "minus_3_base": context[1],
        "plus_4_base": context[2],
        "kozak_class": context[3],
        "upstream_aug_count": upstream_aug_count,
        "candidate_class": candidate_class,
        "sequence": sequence,
    }


def _annotated_cds_candidates(
    document: SequenceDocument,
    stop_codons: set[str],
) -> list[dict[str, Any]]:
    output: list[dict[str, Any]] = []
    for index, feature in enumerate(document.features, start=1):
        if str(feature.get("type") or "").casefold() not in {"cds", "coding_sequence"}:
            continue
        bounds = _feature_bounds(feature, document.length)
        sequence = _feature_sequence(document, feature)
        if bounds is None or not sequence:
            continue
        start, end = bounds
        output.append(
            _candidate(
                candidate_id=f"annotation:{_feature_identifier(feature, index)}",
                label=_feature_label(feature, index),
                source="Imported CDS annotation",
                sequence=sequence,
                start=start,
                end=end,
                strand=-1 if feature.get("strand") in {-1, "-1"} else 1,
                context=_feature_kozak_context(document, feature, sequence),
                stop_codons=stop_codons,
                candidate_class="Annotated CDS",
            )
        )
    return output


def _transcript_candidates(
    sequence: str,
    stop_codons: set[str],
    *,
    maximum: int = 500,
) -> tuple[list[dict[str, Any]], bool]:
    output: list[dict[str, Any]] = []
    truncated = False
    for frame in range(3):
        open_starts: list[int] = []
        for position in range(frame, len(sequence) - 2, 3):
            codon = sequence[position : position + 3]
            if codon == "ATG":
                open_starts.append(position)
            if codon not in stop_codons:
                continue
            for start in open_starts:
                end = position + 3
                context = _kozak_context(sequence, start)
                output.append(
                    _candidate(
                        candidate_id=f"transcript:{frame + 1}:{start}:{end}",
                        label=f"Transcript ORF {len(output) + 1}",
                        source="AUG-to-stop transcript scan",
                        sequence=sequence[start:end],
                        start=start,
                        end=end,
                        strand=1,
                        context=context,
                        stop_codons=stop_codons,
                        upstream_aug_count=sum(
                            sequence[index : index + 3] == "ATG" for index in range(frame, start, 3)
                        ),
                        candidate_class="Complete transcript ORF candidate",
                    )
                )
                if len(output) >= maximum:
                    truncated = True
                    break
            open_starts = []
            if truncated:
                break
        if truncated:
            break
    output.sort(key=lambda item: (item["start"], -item["length_nt"], item["candidate_id"]))
    if output:
        main = max(output, key=lambda item: item["length_nt"])
        for item in output:
            if item["end"] <= main["start"] and item["length_nt"] < main["length_nt"]:
                item["candidate_class"] = "Upstream ORF candidate"
    return output, truncated


def _annotation_rows(document: SequenceDocument) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for index, feature in enumerate(document.features, start=1):
        feature_type = str(feature.get("type") or "").casefold()
        if feature_type not in _COORDINATE_FEATURE_TYPES:
            continue
        bounds = _feature_bounds(feature, document.length)
        if bounds is None:
            continue
        start, end = bounds
        rows.append(
            {
                "feature_id": _feature_identifier(feature, index),
                "feature": _feature_label(feature, index),
                "type": str(feature.get("type") or "feature"),
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
                "strand": feature.get("strand"),
                "evidence": "Imported source annotation",
            }
        )
    return rows


def _polyadenylation_candidates(
    sequence: str,
    *,
    include_reverse: bool,
    maximum: int = 500,
) -> tuple[list[dict[str, Any]], bool]:
    rows: list[dict[str, Any]] = []
    strands = ((1, sequence),)
    if include_reverse:
        strands += ((-1, str(Seq(sequence).reverse_complement())),)
    for strand, oriented in strands:
        for match in re.finditer(r"(?=(AATAAA|ATTAAA))", oriented):
            motif = match.group(1)
            if strand == 1:
                start = match.start()
                end = start + len(motif)
            else:
                end = len(sequence) - match.start()
                start = end - len(motif)
            rows.append(
                {
                    "motif": motif,
                    "start": start,
                    "end": end,
                    "ui_start": start + 1,
                    "ui_end": end,
                    "strand": strand,
                    "evidence": "Short motif candidate; not a confirmed cleavage/polyadenylation site",
                }
            )
            if len(rows) >= maximum:
                return rows, True
    return rows, False


def inspect_eukaryotic_sequence(
    document: SequenceDocument,
    *,
    input_type: str,
    host_profile: str,
    genetic_code: int = 1,
) -> ResultEnvelope:
    """Inspect a eukaryotic CDS, transcript or annotated genomic record."""
    sequence = _nucleic_sequence(document)
    profile = _require_profile(host_profile)
    if input_type not in EUKARYOTIC_INPUT_TYPES:
        raise ValueError(f"Unknown eukaryotic input interpretation: {input_type}")
    try:
        table = CodonTable.unambiguous_dna_by_id[int(genetic_code)]
    except KeyError as exc:
        raise ValueError(f"Unknown NCBI genetic code: {genetic_code}") from exc
    stop_codons = set(table.stop_codons)
    warnings: list[str] = []
    candidates: list[dict[str, Any]] = []

    if input_type == "Coding sequence (CDS/cDNA)":
        candidates = [
            _candidate(
                candidate_id="input:complete-cds",
                label=f"{document.name} coding sequence",
                source="User-declared CDS/cDNA",
                sequence=sequence,
                start=0,
                end=len(sequence),
                strand=1,
                context=_kozak_context(sequence, 0),
                stop_codons=stop_codons,
                candidate_class="User-declared coding sequence",
            )
        ]
        if len(sequence) % 3:
            warnings.append(
                "The declared CDS length is not divisible by three; translation will omit the incomplete trailing bases."
            )
    elif input_type == "Transcript or mRNA":
        candidates, truncated = _transcript_candidates(sequence, stop_codons)
        if truncated:
            warnings.append(
                "The transcript candidate list was limited to the first 500 complete AUG-to-stop intervals."
            )
        if not candidates:
            warnings.append(
                "No complete AUG-to-stop transcript ORF candidate was found in the three sense frames."
            )
    elif input_type == "Annotated genomic DNA":
        candidates = _annotated_cds_candidates(document, stop_codons)
        if not candidates:
            warnings.append(
                "No coordinate-assigned CDS annotation was supplied. CloneOne will not infer exon structure from raw genomic DNA."
            )
    else:
        warnings.append(
            "Unannotated eukaryotic genomic DNA is not translated automatically because introns and transcript isoforms are unresolved."
        )

    annotations = _annotation_rows(document)
    polyadenylation, polyadenylation_truncated = _polyadenylation_candidates(
        sequence,
        include_reverse=input_type in {"Annotated genomic DNA", "Unannotated genomic DNA"},
    )
    if polyadenylation_truncated:
        warnings.append("The polyadenylation-motif candidate list was limited to 500 matches.")
    if document.molecule_type is MoleculeType.RNA:
        warnings.append(
            "RNA uracil symbols were converted to thymine only for codon and coordinate calculations."
        )
    if candidates:
        kozak_scope = (
            "Vertebrate-style -3/+4 initiation-context screen"
            if profile["group"] == "Mammalian cell line"
            else "Vertebrate-style -3/+4 screen; not a host-specific initiation model"
        )
        for candidate in candidates:
            candidate["kozak_scope"] = kozak_scope
        if profile["group"] != "Mammalian cell line":
            warnings.append(
                "The displayed -3/+4 Kozak class is a vertebrate-style core screen, not a "
                "host-specific initiation model for insect, yeast or other eukaryotic systems."
            )
    if polyadenylation and profile["group"] != "Mammalian cell line":
        warnings.append(
            "AATAAA/ATTAAA matches are short polyadenylation-motif candidates and are not a "
            "host-specific RNA-processing model for insect, yeast or other eukaryotic systems."
        )

    return ResultEnvelope(
        tool_id="eukaryotic_sequence_analysis",
        method_version=__version__,
        input_ids=[document.record_id],
        settings={
            "input_type": input_type,
            "host_profile": host_profile,
            "host_group": profile["group"],
            "genetic_code": int(genetic_code),
            "coordinate_system": "internal 0-based half-open; displayed/exported 1-based inclusive",
        },
        results={
            "summary": {
                "sequence_name": document.name,
                "molecule": document.molecule_type.value,
                "length_nt": document.length,
                "host_profile": host_profile,
                "input_type": input_type,
                "annotation_count": len(annotations),
                "cds_candidate_count": len(candidates),
                "polyadenylation_motif_count": len(polyadenylation),
            },
            "annotations": annotations,
            "cds_candidates": candidates,
            "polyadenylation_candidates": polyadenylation,
        },
        warnings=warnings,
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DATABASE_ANNOTATION,
                statement="Coordinate-assigned exon, CDS, transcript and UTR features are retained only when supplied by the input record.",
                method="Imported feature-type and coordinate filtering",
                limitations="CloneOne does not independently verify imported annotation identity or function.",
            ),
            EvidenceRecord(
                kind=EvidenceKind.MOTIF_PREDICTION,
                statement="Kozak core positions and short polyadenylation motifs are reported as sequence candidates.",
                method="Transparent exact-position and exact-motif screen",
                limitations="A motif match does not establish translation initiation, RNA processing or expression.",
            ),
        ],
        references=list(EUKARYOTIC_SEQUENCE_REFERENCES),
        export_targets=["CSV", "protein FASTA after manual translation"],
        handoff_targets=["Protein Sequence Analysis", "Protein Targeting & Secretion Analysis"],
    )


def candidate_by_id(envelope: ResultEnvelope, candidate_id: str) -> dict[str, Any]:
    for candidate in envelope.results.get("cds_candidates", []):
        if candidate.get("candidate_id") == candidate_id:
            return candidate
    raise KeyError(f"Unknown CDS candidate: {candidate_id}")


def translate_eukaryotic_candidate(
    document: SequenceDocument,
    candidate: dict[str, Any],
    *,
    genetic_code: int = 1,
) -> SequenceDocument:
    """Translate one explicitly selected CDS candidate into a new protein document."""
    sequence = str(candidate.get("sequence") or "").replace("U", "T")
    usable = sequence[: len(sequence) - (len(sequence) % 3)]
    if not usable:
        raise ValueError("The selected CDS candidate has no complete codon to translate.")
    try:
        protein = str(Seq(usable).translate(table=int(genetic_code)))
    except (KeyError, ValueError) as exc:
        raise ValueError(
            f"The selected CDS could not be translated with genetic code {genetic_code}."
        ) from exc
    name_token = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(candidate.get("label") or "translated_CDS"))
    name = f"{document.name}_{name_token}_protein"[:160]
    return SequenceDocument(
        name=name,
        sequence=protein,
        molecule_type=MoleculeType.PROTEIN,
        topology="linear",
        source=SourceProvenance(
            method="manual_eukaryotic_cds_translation",
            format="in-memory translated protein",
            parser="CloneOne eukaryotic sequence analysis",
            parser_version=__version__,
            sha256=hashlib.sha256(protein.encode("ascii", errors="ignore")).hexdigest(),
            size_bytes=len(protein),
            metadata={
                "source_record_id": document.record_id,
                "candidate_id": str(candidate.get("candidate_id") or ""),
                "genetic_code": int(genetic_code),
            },
        ),
        description=f"Protein translated manually from {candidate.get('label', 'selected CDS')}",
        annotations={
            "molecule_type": "protein",
            "source_candidate": str(candidate.get("candidate_id") or ""),
        },
    )


def protein_fasta(document: SequenceDocument) -> str:
    if document.molecule_type is not MoleculeType.PROTEIN:
        raise ValueError("Protein FASTA export requires a translated protein document.")
    sequence = "\n".join(
        document.sequence[index : index + 80] for index in range(0, document.length, 80)
    )
    return f">{document.name}\n{sequence}\n"


def _write_csv(fieldnames: Iterable[str], rows: Iterable[dict[str, Any]]) -> str:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(fieldnames), extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def eukaryotic_sequence_csv(envelope: ResultEnvelope) -> str:
    """Export inspection properties without embedding full DNA/protein sequences."""
    rows: list[dict[str, Any]] = []
    summary = envelope.results.get("summary", {})
    for key, value in summary.items():
        rows.append(
            {
                "Result type": "Summary",
                "Name": str(key).replace("_", " ").title(),
                "Value": value,
                "Evidence": "Direct input/annotation summary",
            }
        )
    for feature in envelope.results.get("annotations", []):
        rows.append(
            {
                "Result type": "Imported annotation",
                "Name": feature.get("feature"),
                "Type": feature.get("type"),
                "Start (1-based)": feature.get("ui_start"),
                "End (1-based)": feature.get("ui_end"),
                "Strand": feature.get("strand"),
                "Evidence": feature.get("evidence"),
            }
        )
    for candidate in envelope.results.get("cds_candidates", []):
        rows.append(
            {
                "Result type": "CDS candidate",
                "Name": candidate.get("label"),
                "Type": candidate.get("candidate_class"),
                "Start (1-based)": candidate.get("ui_start"),
                "End (1-based)": candidate.get("ui_end"),
                "Strand": candidate.get("strand"),
                "Length": candidate.get("length_nt"),
                "Value": candidate.get("kozak_class"),
                "Interpretation": (
                    f"start={candidate.get('complete_start')}; stop={candidate.get('complete_stop')}; "
                    f"in-frame length={candidate.get('in_frame_length')}; upstream AUGs={candidate.get('upstream_aug_count')}"
                ),
                "Evidence": f"{candidate.get('source')}; {candidate.get('kozak_scope', '')}",
            }
        )
    for motif in envelope.results.get("polyadenylation_candidates", []):
        rows.append(
            {
                "Result type": "Polyadenylation motif candidate",
                "Name": motif.get("motif"),
                "Start (1-based)": motif.get("ui_start"),
                "End (1-based)": motif.get("ui_end"),
                "Strand": motif.get("strand"),
                "Evidence": motif.get("evidence"),
            }
        )
    for warning in envelope.warnings:
        rows.append(
            {
                "Result type": "Warning",
                "Name": "Interpretation limitation",
                "Interpretation": warning,
                "Evidence": "CloneOne method limitation",
            }
        )
    return _write_csv(
        (
            "Result type",
            "Name",
            "Type",
            "Start (1-based)",
            "End (1-based)",
            "Strand",
            "Length",
            "Value",
            "Interpretation",
            "Evidence",
        ),
        rows,
    )


def _merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1] + 2:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def _hydrophobic_regions(sequence: str, *, window: int = 19) -> list[tuple[int, int]]:
    intervals: list[tuple[int, int]] = []
    for start in range(max(0, len(sequence) - window + 1)):
        segment = sequence[start : start + window]
        hydrophobic_fraction = sum(residue in _HYDROPHOBIC for residue in segment) / window
        charged_count = sum(residue in _CHARGED for residue in segment)
        if hydrophobic_fraction >= 0.68 and charged_count <= 2:
            intervals.append((start, start + window))
    return _merge_intervals(intervals)


def analyze_protein_targeting(
    document: SequenceDocument,
    *,
    host_profile: str,
) -> ResultEnvelope:
    """Run transparent motif screens without claiming model-level localization."""
    profile = _require_profile(host_profile)
    if (
        not isinstance(document, SequenceDocument)
        or document.molecule_type is not MoleculeType.PROTEIN
    ):
        raise ValueError("Protein targeting analysis accepts protein input only.")
    if not document.is_valid:
        raise ValueError("The supplied protein did not pass input validation.")
    sequence = document.sequence.rstrip("*")
    if not sequence:
        raise ValueError("Protein sequence is empty after removal of a terminal stop marker.")
    findings: list[dict[str, Any]] = []

    for match in re.finditer(r"N[^P][ST]", sequence):
        findings.append(
            {
                "type": "N-linked glycosylation sequon",
                "label": match.group(0),
                "start": match.start(),
                "end": match.end(),
                "ui_start": match.start() + 1,
                "ui_end": match.end(),
                "interpretation": "N-X-S/T motif candidate; occupancy is not predicted",
                "evidence": "Exact motif screen",
            }
        )

    for start, end in _hydrophobic_regions(sequence):
        finding_type = (
            "N-terminal hydrophobic region" if start < 35 else "Hydrophobic/TM-like region"
        )
        findings.append(
            {
                "type": finding_type,
                "label": sequence[start:end],
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
                "interpretation": (
                    "Compatible with a signal-peptide or membrane segment; cleavage and topology are not predicted"
                    if start < 35
                    else "Compatible with a membrane-spanning hydrophobic segment; topology is not predicted"
                ),
                "evidence": "Transparent hydrophobic-window heuristic",
            }
        )

    nls_intervals: list[tuple[int, int]] = []
    for start in range(max(0, len(sequence) - 5)):
        segment = sequence[start : start + 6]
        if len(segment) == 6 and sum(residue in {"K", "R"} for residue in segment) >= 4:
            nls_intervals.append((start, start + 6))
    for start, end in _merge_intervals(nls_intervals):
        findings.append(
            {
                "type": "Basic-cluster/NLS-like motif",
                "label": sequence[start:end],
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
                "interpretation": "Basic cluster candidate; nuclear localization is not established",
                "evidence": "Amino-acid composition motif screen",
            }
        )

    if sequence[-4:] in {"KDEL", "HDEL", "RDEL"}:
        findings.append(
            {
                "type": "ER-retention-like motif",
                "label": sequence[-4:],
                "start": len(sequence) - 4,
                "end": len(sequence),
                "ui_start": len(sequence) - 3,
                "ui_end": len(sequence),
                "interpretation": "C-terminal ER-retention candidate; host and protein context must be verified",
                "evidence": "Exact C-terminal motif screen",
            }
        )
    if re.fullmatch(r"[SA][KRH][LMI]", sequence[-3:]):
        findings.append(
            {
                "type": "PTS1-like motif",
                "label": sequence[-3:],
                "start": len(sequence) - 3,
                "end": len(sequence),
                "ui_start": len(sequence) - 2,
                "ui_end": len(sequence),
                "interpretation": "C-terminal peroxisomal-targeting candidate; localization is not established",
                "evidence": "Restricted C-terminal motif screen",
            }
        )
    findings.sort(key=lambda item: (item["start"], item["end"], item["type"]))
    warnings = [
        "This tool is a transparent motif screen, not SignalP, DeepLoc or an experimental localization assay.",
        "Signal-peptide cleavage, transmembrane topology, glycan occupancy and compartment localization are not calculated.",
    ]
    if "*" in sequence:
        warnings.append(
            "Internal stop markers are present and may indicate a partial or incorrectly selected translation."
        )
    return ResultEnvelope(
        tool_id="protein_targeting",
        method_version=__version__,
        input_ids=[document.record_id],
        settings={"host_profile": host_profile, "host_group": profile["group"]},
        results={
            "summary": {
                "sequence_name": document.name,
                "protein_length_aa": len(sequence),
                "host_profile": host_profile,
                "finding_count": len(findings),
            },
            "findings": findings,
        },
        warnings=warnings,
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.MOTIF_PREDICTION,
                statement="Short motifs and hydrophobic windows were screened directly from the supplied protein.",
                method="Exact regular-expression matching and an explicit 19-residue hydrophobic-window rule",
                limitations="Motif presence alone does not establish processing, targeting, membrane topology or localization.",
            )
        ],
        references=list(PROTEIN_TARGETING_REFERENCES),
        export_targets=["CSV"],
        handoff_targets=["Protein Sequence Analysis"],
    )


def protein_targeting_csv(envelope: ResultEnvelope) -> str:
    rows = [
        {
            "Finding": finding.get("type"),
            "Motif/region": finding.get("label"),
            "Start (1-based)": finding.get("ui_start"),
            "End (1-based)": finding.get("ui_end"),
            "Interpretation": finding.get("interpretation"),
            "Evidence": finding.get("evidence"),
        }
        for finding in envelope.results.get("findings", [])
    ]
    if not rows:
        rows.append(
            {
                "Finding": "No screened motif detected",
                "Interpretation": "Absence of these simple motifs does not establish cytosolic localization or lack of processing.",
                "Evidence": "CloneOne transparent motif screen",
            }
        )
    for warning in envelope.warnings:
        rows.append(
            {
                "Finding": "Method limitation",
                "Interpretation": warning,
                "Evidence": "CloneOne method limitation",
            }
        )
    return _write_csv(
        (
            "Finding",
            "Motif/region",
            "Start (1-based)",
            "End (1-based)",
            "Interpretation",
            "Evidence",
        ),
        rows,
    )


def _module_text(module: dict[str, Any]) -> str:
    return " ".join(
        str(module.get(key) or "") for key in ("label", "type", "category", "source_name")
    ).casefold()


def _profile_module_match(module: dict[str, Any], host_profile: str) -> bool:
    group = _require_profile(host_profile)["group"]
    text = _module_text(module)
    profile_tokens = {
        "Mammalian cell line": ("cmv", "ef1", "cag", "bgh", "sv40", "orip", "mammalian"),
        "Insect cell line": ("baculovirus", "acmnpv", "polyhedrin", "polh", "p10", "ie1", "insect"),
        "Yeast": (
            "2µ",
            "2u",
            "2-micron",
            "ars",
            "cen",
            "gal1",
            "cyc1",
            "aox1",
            "gap",
            "his4",
            "yeast",
            "pichia",
            "komagataella",
        ),
        "Other eukaryotic expression host": (),
    }
    if any(token in text for token in profile_tokens.get(group, ())):
        return True
    hints = set(module.get("host_hints") or ())
    if group == "Other eukaryotic expression host":
        return "Other supported host" in hints
    # Generic control annotations can receive every host category as a fallback
    # hint. Treat only a narrow, explicit imported hint as host-associated.
    return group in hints and len(hints) <= 2


def _is_bacterial_module(module: dict[str, Any]) -> bool:
    return "Bacterium" in set(module.get("host_hints") or ())


def _check_row(
    check: str,
    status: str,
    message: str,
    *,
    evidence: str = "Annotation and rule-based validation",
) -> dict[str, str]:
    return {"check": check, "status": status, "message": message, "evidence": evidence}


def _expression_order_checks(
    modules: list[dict[str, Any]],
    *,
    topology: str,
) -> list[dict[str, str]]:
    promoters = [item for item in modules if item.get("category") == "promoter"]
    coding = [item for item in modules if item.get("category") == "CDS"]
    endings = [item for item in modules if item.get("category") in {"terminator", "polyA"}]
    checks: list[dict[str, str]] = []
    for cds in coding:
        strand = cds.get("strand")
        compatible_promoters = [
            item for item in promoters if item.get("strand") in {None, 0, strand}
        ]
        compatible_endings = [item for item in endings if item.get("strand") in {None, 0, strand}]
        label = str(cds.get("label") or "annotated CDS")
        if topology == "circular":
            if compatible_promoters and compatible_endings:
                checks.append(
                    _check_row(
                        f"Expression order for {label}",
                        "Review",
                        "Same-orientation promoter and termination candidates exist on a circular record; inspect their displayed coordinates and intended transcription path.",
                    )
                )
            else:
                checks.append(
                    _check_row(
                        f"Expression order for {label}",
                        "Missing",
                        "A same-orientation promoter and termination/polyadenylation annotation were not both found.",
                    )
                )
            continue
        if strand in {-1, "-1"}:
            upstream = [
                item
                for item in compatible_promoters
                if int(item.get("start", 0)) >= int(cds.get("end", 0))
            ]
            downstream = [
                item
                for item in compatible_endings
                if int(item.get("end", 0)) <= int(cds.get("start", 0))
            ]
        else:
            upstream = [
                item
                for item in compatible_promoters
                if int(item.get("end", 0)) <= int(cds.get("start", 0))
            ]
            downstream = [
                item
                for item in compatible_endings
                if int(item.get("start", 0)) >= int(cds.get("end", 0))
            ]
        if upstream and downstream:
            checks.append(
                _check_row(
                    f"Expression order for {label}",
                    "Pass",
                    "An upstream promoter and downstream termination/polyadenylation annotation occur in a compatible orientation.",
                )
            )
        else:
            checks.append(
                _check_row(
                    f"Expression order for {label}",
                    "Missing",
                    "The linear annotation order does not show both an upstream promoter and downstream termination/polyadenylation feature.",
                )
            )
    return checks


def validate_eukaryotic_cassette(
    document: SequenceDocument,
    *,
    host_profile: str,
    expression_mode: str,
    require_bacterial_propagation: bool,
    require_target_selection: bool,
) -> ResultEnvelope:
    """Validate annotated vector modules according to host and design intent."""
    _nucleic_sequence(document)
    profile = _require_profile(host_profile)
    if expression_mode not in EUKARYOTIC_EXPRESSION_MODES:
        raise ValueError(f"Unknown eukaryotic expression mode: {expression_mode}")
    modules = detect_plasmid_modules(document)
    checks: list[dict[str, str]] = []
    categories = {str(item.get("category") or "") for item in modules}

    if not modules:
        checks.append(
            _check_row(
                "Coordinate-assigned annotations",
                "Missing",
                "No supported coordinate-assigned vector module was identified. Upload an annotated record or add and confirm features in the vector-design tool.",
            )
        )
    for category, label in (("promoter", "Expression promoter"), ("CDS", "Coding sequence")):
        matching = [item for item in modules if item.get("category") == category]
        checks.append(
            _check_row(
                label,
                "Pass" if matching else "Missing",
                (
                    f"{len(matching)} coordinate-assigned {category} annotation(s) identified."
                    if matching
                    else f"No coordinate-assigned {category} annotation was identified."
                ),
            )
        )
    ending = [item for item in modules if item.get("category") in {"terminator", "polyA"}]
    checks.append(
        _check_row(
            "Termination/polyadenylation boundary",
            "Pass" if ending else "Missing",
            (
                f"{len(ending)} coordinate-assigned termination/polyadenylation annotation(s) identified."
                if ending
                else "No coordinate-assigned termination or polyadenylation annotation was identified."
            ),
        )
    )

    if require_bacterial_propagation:
        bacterial_origins = [
            item
            for item in modules
            if item.get("category") == "origin" and _is_bacterial_module(item)
        ]
        bacterial_markers = [
            item
            for item in modules
            if item.get("category") == "marker" and _is_bacterial_module(item)
        ]
        checks.append(
            _check_row(
                "Bacterial propagation origin",
                "Pass" if bacterial_origins else "Missing",
                "A bacterial origin annotation was identified."
                if bacterial_origins
                else "No bacterial origin annotation was identified for the requested propagation step.",
            )
        )
        checks.append(
            _check_row(
                "Bacterial propagation marker",
                "Pass" if bacterial_markers else "Missing",
                "A bacterial selection-marker annotation was identified."
                if bacterial_markers
                else "No bacterial selection-marker annotation was identified for the requested propagation step.",
            )
        )

    if expression_mode == "Episomal/shuttle vector":
        maintenance = [
            item
            for item in modules
            if item.get("category") in {"origin", "copy-number control"}
            and not _is_bacterial_module(item)
            and _profile_module_match(item, host_profile)
        ]
        checks.append(
            _check_row(
                "Final-host episomal maintenance module",
                "Pass" if maintenance else "Missing",
                "A host-associated maintenance annotation was identified. Its trans-acting requirements still require review."
                if maintenance
                else "No host-associated episomal maintenance annotation was identified.",
            )
        )
    elif expression_mode == "Stable/integrating construct":
        checks.append(
            _check_row(
                "Final-host replication origin",
                "Not required",
                "A eukaryotic replication origin is not required solely because the selected design is intended to integrate.",
            )
        )
    elif expression_mode == "Baculovirus transfer vector":
        if profile["group"] != "Insect cell line":
            checks.append(
                _check_row(
                    "Baculovirus host context",
                    "Missing",
                    "Baculovirus transfer-vector mode requires an insect-cell host profile.",
                )
            )
        viral = [
            item
            for item in modules
            if item.get("category") in {"viral-specific", "packaging signal"}
            or any(
                token in _module_text(item)
                for token in ("baculovirus", "acmnpv", "bacmid", "polyhedrin", "polh", "p10")
            )
        ]
        checks.append(
            _check_row(
                "Baculovirus transfer-system annotation",
                "Pass" if viral else "Missing",
                "A baculovirus-associated annotation was identified."
                if viral
                else "No baculovirus-associated transfer/system annotation was identified.",
            )
        )

    if require_target_selection:
        target_markers = [
            item
            for item in modules
            if item.get("category") == "marker"
            and (not _is_bacterial_module(item) or _profile_module_match(item, host_profile))
        ]
        checks.append(
            _check_row(
                "Final-host selection marker",
                "Pass" if target_markers else "Missing",
                "A possible final-host marker annotation was identified; marker/host compatibility must be confirmed."
                if target_markers
                else "No possible final-host selection-marker annotation was identified.",
            )
        )
    else:
        checks.append(
            _check_row(
                "Final-host selection marker",
                "Optional",
                "Selection was not declared as required for this validation request.",
            )
        )

    initiation = [item for item in modules if item.get("category") == "RBS/Kozak"]
    checks.append(
        _check_row(
            "Translation-initiation context",
            "Pass" if initiation else "Review",
            "A coordinate-assigned Kozak/translation-initiation annotation was identified."
            if initiation
            else "No separate Kozak/translation-initiation annotation was identified; inspect the CDS start context before expression.",
        )
    )
    checks.append(
        _check_row(
            "Classical multiple-cloning site",
            "Optional",
            "An MCS is not universally required; seamless assembly or a pre-existing insertion junction may be used.",
        )
    )
    checks.extend(_expression_order_checks(modules, topology=document.topology))

    host_modules = [item for item in modules if _profile_module_match(item, host_profile)]
    incompatible_control = [
        item
        for item in modules
        if item.get("category") in {"promoter", "origin", "terminator", "polyA"}
        and not _is_bacterial_module(item)
        and not _profile_module_match(item, host_profile)
    ]
    if incompatible_control:
        checks.append(
            _check_row(
                "Host-profile consistency",
                "Review",
                f"{len(incompatible_control)} non-bacterial control annotation(s) did not match the selected host-profile keywords. This is a review flag, not proof of incompatibility.",
            )
        )
    elif host_modules:
        checks.append(
            _check_row(
                "Host-profile consistency",
                "Pass",
                f"{len(host_modules)} annotation(s) carry labels compatible with the selected host profile.",
            )
        )

    missing_count = sum(item["status"] == "Missing" for item in checks)
    review_count = sum(item["status"] == "Review" for item in checks)
    warnings = [
        "Validation uses user-supplied annotations and feature labels; it does not verify biological identity, expression, episomal maintenance or safety.",
        "Promoter performance and selectable-marker behavior remain cell-line/strain and context dependent.",
    ]
    if categories and len([item for item in modules if item.get("category") == "origin"]) > 1:
        warnings.append(
            "Multiple origin annotations were detected; review their distinct propagation and final-host roles."
        )
    return ResultEnvelope(
        tool_id="eukaryotic_cassette_validator",
        method_version=__version__,
        input_ids=[document.record_id],
        settings={
            "host_profile": host_profile,
            "host_group": profile["group"],
            "expression_mode": expression_mode,
            "require_bacterial_propagation": bool(require_bacterial_propagation),
            "require_target_selection": bool(require_target_selection),
        },
        results={
            "summary": {
                "sequence_name": document.name,
                "sequence_length_bp": document.length,
                "topology": document.topology,
                "host_profile": host_profile,
                "expression_mode": expression_mode,
                "identified_module_count": len(modules),
                "missing_check_count": missing_count,
                "review_check_count": review_count,
                "status": "Blocked" if missing_count else "Requires review",
            },
            "modules": modules,
            "checks": checks,
        },
        warnings=warnings,
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DATABASE_ANNOTATION,
                statement="Vector modules were identified only from coordinate-assigned annotations supplied with the input.",
                method="Feature type, label and qualifier classification",
                limitations="A familiar annotation label does not prove sequence identity, function or host compatibility.",
            )
        ],
        references=list(EUKARYOTIC_VECTOR_REFERENCES),
        export_targets=["CSV"],
        handoff_targets=[
            "Design and Generate Plasmid/Vector",
            "Illustrate Plasmid/Vector/Multiple CDS",
        ],
    )


def eukaryotic_cassette_csv(envelope: ResultEnvelope) -> str:
    rows: list[dict[str, Any]] = []
    for check in envelope.results.get("checks", []):
        rows.append(
            {
                "Record type": "Validation check",
                "Name": check.get("check"),
                "Category/status": check.get("status"),
                "Interpretation": check.get("message"),
                "Evidence": check.get("evidence"),
            }
        )
    for module in envelope.results.get("modules", []):
        rows.append(
            {
                "Record type": "Identified module",
                "Name": module.get("label"),
                "Category/status": module.get("category"),
                "Start (1-based)": module.get("ui_start"),
                "End (1-based)": module.get("ui_end"),
                "Strand": module.get("strand"),
                "Host hints": ", ".join(module.get("host_hints") or ()),
                "Interpretation": module.get("warning"),
                "Evidence": module.get("evidence"),
            }
        )
    for warning in envelope.warnings:
        rows.append(
            {
                "Record type": "Limitation",
                "Name": "Method limitation",
                "Interpretation": warning,
                "Evidence": "CloneOne method limitation",
            }
        )
    return _write_csv(
        (
            "Record type",
            "Name",
            "Category/status",
            "Start (1-based)",
            "End (1-based)",
            "Strand",
            "Host hints",
            "Interpretation",
            "Evidence",
        ),
        rows,
    )
