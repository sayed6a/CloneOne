"""Shared six-frame ORF analysis for CloneOne ORF Finder and Translate."""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any

from Bio.Data import CodonTable

from cloneone import __version__
from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)
from cloneone.core.coordinates import to_ui_interval
from cloneone.services.codon_translation import translate_codon
from cloneone.services.sequence_operations import reverse_complement_iupac


class SequenceClass(str, Enum):
    AUTO = "Auto-detect"
    PROKARYOTIC = "Prokaryotic"
    EUKARYOTIC = "Eukaryotic"
    VIRAL_PHAGE = "Viral/phage"
    UNRESOLVED = "Unresolved"


class StartCodonPolicy(str, Enum):
    ATG_ONLY = "ATG only"
    TABLE_STARTS = "ATG and NCBI table alternatives"


@dataclass(frozen=True)
class OrfSettings:
    sequence_class: SequenceClass = SequenceClass.AUTO
    genetic_code: int = 11
    start_codon_policy: StartCodonPolicy = StartCodonPolicy.TABLE_STARTS
    minimum_protein_length: int = 1
    include_partial_orfs: bool = True
    max_candidates: int = 5000

    def __post_init__(self) -> None:
        if not isinstance(self.sequence_class, SequenceClass):
            object.__setattr__(self, "sequence_class", SequenceClass(self.sequence_class))
        if not isinstance(self.start_codon_policy, StartCodonPolicy):
            object.__setattr__(
                self,
                "start_codon_policy",
                StartCodonPolicy(self.start_codon_policy),
            )
        if self.genetic_code not in CodonTable.unambiguous_dna_by_id:
            raise ValueError(f"Unknown NCBI genetic code table: {self.genetic_code}")
        if self.minimum_protein_length < 1:
            raise ValueError("Minimum protein length must be at least 1 amino acid.")
        if self.max_candidates < 1:
            raise ValueError("Maximum candidate count must be positive.")

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["sequence_class"] = self.sequence_class.value
        data["start_codon_policy"] = self.start_codon_policy.value
        return data


@dataclass
class OrfCandidate:
    candidate_id: str
    frame: str
    strand: int
    frame_offset: int
    start: int
    end: int
    oriented_start: int
    oriented_end: int
    start_codon: str
    stop_codon: str
    start_complete: bool
    stop_complete: bool
    status: str
    orf_span_nt: int
    cds_length_nt: int
    protein_length_aa: int
    dna_sequence: str
    coding_sequence: str
    protein_sequence: str
    ambiguous_codon_count: int
    score: float = 0.0
    rank: int = 0
    regulatory_features: list[dict[str, Any]] = field(default_factory=list)
    annotation_support: list[dict[str, Any]] = field(default_factory=list)
    evidence_summary: str = ""

    @property
    def ui_start(self) -> int:
        return to_ui_interval(self.start, self.end)[0]

    @property
    def ui_end(self) -> int:
        return to_ui_interval(self.start, self.end)[1]

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["ui_start"] = self.ui_start
        data["ui_end"] = self.ui_end
        data["internal_coordinate_system"] = "0-based half-open"
        data["ui_coordinate_system"] = "1-based inclusive"
        return data


@dataclass(frozen=True)
class OrfSelectionHandoff:
    source_tool: str
    target_tool: str
    document: SequenceDocument
    candidate: dict[str, Any]
    settings: OrfSettings
    parent_result_id: str
    coordinate_system: str = "0-based half-open"
    analysis: ResultEnvelope | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "source_tool": self.source_tool,
            "target_tool": self.target_tool,
            "document": self.document.to_dict(),
            "candidate": self.candidate,
            "settings": self.settings.to_dict(),
            "parent_result_id": self.parent_result_id,
            "analysis": self.analysis.to_dict() if self.analysis else None,
            "coordinate_system": self.coordinate_system,
        }


def genetic_code_choices() -> dict[int, str]:
    """Return installed NCBI genetic-code tables in stable numeric order."""
    return {
        table_id: f"{table_id} — {table.names[0]}"
        for table_id, table in sorted(CodonTable.unambiguous_dna_by_id.items())
    }


def _validate_document(document: SequenceDocument) -> str:
    if document.molecule_type is not MoleculeType.DNA:
        raise ValueError("ORF Finder and Translate currently accept DNA input only.")
    if not document.is_valid:
        raise ValueError("Resolve the input validation errors before ORF analysis.")
    sequence = document.sequence.upper()
    if not sequence:
        raise ValueError("Enter a non-empty DNA sequence.")
    return sequence


def _translate_codon(codon: str, genetic_code: int) -> str:
    """One codon, or the empty string for anything that is not three bases.

    The length guard is this module's own and is kept in front of the shared
    translator: ORF analysis treats a partial trailing codon as contributing
    no residue, where Biopython would translate the first three bases of an
    over-long codon and ignore the rest.
    """

    if len(codon) != 3:
        return ""
    return translate_codon(codon, genetic_code)


def _translate_codons(
    codons: list[str],
    *,
    genetic_code: int,
    force_initial_methionine: bool,
) -> str:
    amino_acids = [_translate_codon(codon, genetic_code) for codon in codons]
    if amino_acids and force_initial_methionine:
        amino_acids[0] = "M"
    return "".join(amino_acids)


def _original_interval(
    oriented_start: int,
    oriented_end: int,
    strand: int,
    sequence_length: int,
) -> tuple[int, int]:
    if strand == 1:
        return oriented_start, oriented_end
    return sequence_length - oriented_end, sequence_length - oriented_start


def _candidate_status(start_complete: bool, stop_complete: bool) -> str:
    if start_complete and stop_complete:
        return "Complete"
    if not start_complete and stop_complete:
        return "Partial 5′"
    if start_complete and not stop_complete:
        return "Partial 3′"
    return "Partial at both ends"


def _make_candidate(
    *,
    sequence: str,
    oriented: str,
    frame_label: str,
    strand: int,
    frame_offset: int,
    oriented_start: int,
    oriented_end: int,
    start_complete: bool,
    stop_complete: bool,
    genetic_code: int,
) -> OrfCandidate:
    dna_sequence = oriented[oriented_start:oriented_end]
    stop_codon = dna_sequence[-3:] if stop_complete else ""
    coding_sequence = dna_sequence[:-3] if stop_complete else dna_sequence
    coding_sequence = coding_sequence[: len(coding_sequence) - (len(coding_sequence) % 3)]
    codons = [coding_sequence[index:index + 3] for index in range(0, len(coding_sequence), 3)]
    protein = _translate_codons(
        codons,
        genetic_code=genetic_code,
        force_initial_methionine=start_complete,
    )
    start, end = _original_interval(
        oriented_start,
        oriented_end,
        strand,
        len(sequence),
    )
    frame_token = frame_label.replace("+", "p").replace("-", "m")
    return OrfCandidate(
        candidate_id=f"orf_{frame_token}_{start + 1}_{end}",
        frame=frame_label,
        strand=strand,
        frame_offset=frame_offset,
        start=start,
        end=end,
        oriented_start=oriented_start,
        oriented_end=oriented_end,
        start_codon=(dna_sequence[:3] if start_complete else ""),
        stop_codon=stop_codon,
        start_complete=start_complete,
        stop_complete=stop_complete,
        status=_candidate_status(start_complete, stop_complete),
        orf_span_nt=len(dna_sequence),
        cds_length_nt=len(coding_sequence),
        protein_length_aa=len(protein),
        dna_sequence=dna_sequence,
        coding_sequence=coding_sequence,
        protein_sequence=protein,
        ambiguous_codon_count=sum(bool(set(codon) - set("ACGT")) for codon in codons),
    )


def _frame_candidates(
    sequence: str,
    oriented: str,
    *,
    strand: int,
    frame_offset: int,
    start_codons: set[str],
    stop_codons: set[str],
    settings: OrfSettings,
) -> list[OrfCandidate]:
    frame_label = f"{'+' if strand == 1 else '-'}{frame_offset + 1}"
    codon_positions = list(range(frame_offset, len(oriented) - 2, 3))
    codons = [oriented[position:position + 3] for position in codon_positions]
    candidates: list[OrfCandidate] = []
    segment_start = 0

    def append_segment(segment_end: int, *, has_stop: bool) -> None:
        segment_codons = codons[segment_start:segment_end]
        start_indexes = [
            segment_start + index
            for index, codon in enumerate(segment_codons)
            if codon in start_codons
        ]
        if start_indexes:
            for start_index in start_indexes:
                if not has_stop and not settings.include_partial_orfs:
                    continue
                oriented_start = codon_positions[start_index]
                oriented_end = (
                    codon_positions[segment_end] + 3
                    if has_stop
                    else codon_positions[-1] + 3
                )
                candidate = _make_candidate(
                    sequence=sequence,
                    oriented=oriented,
                    frame_label=frame_label,
                    strand=strand,
                    frame_offset=frame_offset,
                    oriented_start=oriented_start,
                    oriented_end=oriented_end,
                    start_complete=True,
                    stop_complete=has_stop,
                    genetic_code=settings.genetic_code,
                )
                if candidate.protein_length_aa >= settings.minimum_protein_length:
                    candidates.append(candidate)
        elif settings.include_partial_orfs and segment_end > segment_start:
            oriented_start = codon_positions[segment_start]
            oriented_end = (
                codon_positions[segment_end] + 3
                if has_stop
                else codon_positions[-1] + 3
            )
            candidate = _make_candidate(
                sequence=sequence,
                oriented=oriented,
                frame_label=frame_label,
                strand=strand,
                frame_offset=frame_offset,
                oriented_start=oriented_start,
                oriented_end=oriented_end,
                start_complete=False,
                stop_complete=has_stop,
                genetic_code=settings.genetic_code,
            )
            if candidate.protein_length_aa >= settings.minimum_protein_length:
                candidates.append(candidate)

    for index, codon in enumerate(codons):
        if codon not in stop_codons:
            continue
        append_segment(index, has_stop=True)
        segment_start = index + 1
    if segment_start < len(codons):
        append_segment(len(codons), has_stop=False)
    return candidates


def _classification_blob(document: SequenceDocument) -> str:
    feature_text = []
    for feature in document.features:
        feature_text.extend(
            [
                str(feature.get("type") or ""),
                str(feature.get("label") or ""),
                str(feature.get("qualifiers") or ""),
            ]
        )
    return " ".join(
        [
            document.name,
            document.description,
            str(document.annotations),
            str(document.source.metadata),
            *feature_text,
        ]
    ).lower()


def resolve_sequence_class(
    document: SequenceDocument,
    requested: SequenceClass | str,
) -> dict[str, str]:
    requested = SequenceClass(requested)
    if requested is not SequenceClass.AUTO:
        return {
            "requested": requested.value,
            "resolved": requested.value,
            "basis": "Explicit user selection",
            "confidence": "User specified",
        }
    blob = _classification_blob(document)
    keyword_groups = (
        (SequenceClass.VIRAL_PHAGE, ("bacteriophage", " phage", " virus", "viral")),
        (
            SequenceClass.PROKARYOTIC,
            ("bacteria", "archaea", "escherichia", "bacillus", "prokary"),
        ),
        (
            SequenceClass.EUKARYOTIC,
            ("eukary", "mammal", "vertebr", "human", "fung", "yeast", "plant"),
        ),
    )
    for sequence_class, keywords in keyword_groups:
        matched = [keyword.strip() for keyword in keywords if keyword in blob]
        if matched:
            return {
                "requested": requested.value,
                "resolved": sequence_class.value,
                "basis": "Source annotation/metadata keyword: " + ", ".join(matched),
                "confidence": "Metadata-supported",
            }
    return {
        "requested": requested.value,
        "resolved": SequenceClass.UNRESOLVED.value,
        "basis": "Sequence letters alone are insufficient for reliable organism classification.",
        "confidence": "Unresolved — select a sequence type",
    }


def _feature_oriented_interval(
    feature: dict[str, Any],
    strand: int,
    sequence_length: int,
) -> tuple[int, int]:
    start = max(0, int(feature.get("start", 0)))
    end = min(sequence_length, int(feature.get("end", sequence_length)))
    if strand == 1:
        return start, end
    return sequence_length - end, sequence_length - start


def _annotation_support(
    document: SequenceDocument,
    candidate: OrfCandidate,
) -> list[dict[str, Any]]:
    support = []
    for feature in document.features:
        feature_type = str(feature.get("type") or "").lower()
        if feature_type not in {"cds", "gene", "orf"}:
            continue
        feature_start = int(feature.get("start", 0))
        feature_end = int(feature.get("end", 0))
        overlap = max(0, min(candidate.end, feature_end) - max(candidate.start, feature_start))
        denominator = max(1, min(candidate.end - candidate.start, feature_end - feature_start))
        feature_strand = feature.get("strand")
        strand_matches = feature_strand not in {-1, 1} or feature_strand == candidate.strand
        if overlap / denominator < 0.8 or not strand_matches:
            continue
        support.append(
            {
                "feature_type": feature.get("type", "CDS"),
                "label": feature.get("label") or "Annotated coding feature",
                "start": feature_start,
                "end": feature_end,
                "ui_start": feature_start + 1,
                "ui_end": feature_end,
                "evidence_label": "Annotated feature",
                "overlap_fraction": round(overlap / denominator, 3),
            }
        )
    return support


def _motif_feature(
    *,
    name: str,
    label: str,
    motif: str = "",
    note: str,
    oriented_start: int | None = None,
    oriented_end: int | None = None,
    strand: int,
    sequence_length: int,
    spacing: int | None = None,
) -> dict[str, Any]:
    result: dict[str, Any] = {
        "feature": name,
        "evidence_label": label,
        "motif": motif,
        "note": note,
        "strand": strand,
    }
    if oriented_start is not None and oriented_end is not None:
        start, end = _original_interval(oriented_start, oriented_end, strand, sequence_length)
        result.update(
            {
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
            }
        )
    if spacing is not None:
        result["spacing_nt"] = spacing
    return result


def _annotated_regulatory_features(
    document: SequenceDocument,
    candidate: OrfCandidate,
) -> list[dict[str, Any]]:
    regulatory_words = {
        "promoter": "Promoter",
        "ribosome_binding_site": "Ribosome-binding site",
        "rbs": "Ribosome-binding site",
        "terminator": "Transcription terminator",
        "polya_signal": "Polyadenylation-associated signal",
        "polyadenylation": "Polyadenylation-associated signal",
    }
    results = []
    for feature in document.features:
        raw_start = feature.get("start")
        raw_end = feature.get("end")
        feature_strand = feature.get("strand")
        if raw_start is None or raw_end is None or feature_strand not in {-1, 1}:
            continue
        try:
            feature_start = int(raw_start)
            feature_end = int(raw_end)
        except (TypeError, ValueError):
            continue
        if not (0 <= feature_start < feature_end <= document.length):
            continue
        text = " ".join(
            [
                str(feature.get("type") or ""),
                str(feature.get("label") or ""),
                str(feature.get("qualifiers") or ""),
            ]
        ).lower()
        if any(
            token in text
            for token in ("unidentified", "not identified", "unknown", "hypothetical")
        ):
            continue
        name = next((label for word, label in regulatory_words.items() if word in text), None)
        if not name:
            continue
        if feature_strand != candidate.strand:
            continue
        oriented_start, oriented_end = _feature_oriented_interval(
            feature,
            candidate.strand,
            document.length,
        )
        if oriented_end < candidate.oriented_start - 250:
            continue
        if oriented_start > candidate.oriented_end + 250:
            continue
        results.append(
            _motif_feature(
                name=name,
                label="Annotated feature",
                motif=str(feature.get("label") or feature.get("type") or ""),
                note="Imported from the source sequence annotation.",
                oriented_start=oriented_start,
                oriented_end=oriented_end,
                strand=feature_strand,
                sequence_length=document.length,
            )
        )
    return results


def _find_closest_upstream_motif(
    oriented: str,
    candidate_start: int,
    motifs: tuple[str, ...],
    window_size: int,
) -> tuple[str, int, int, int] | None:
    window_start = max(0, candidate_start - window_size)
    window = oriented[window_start:candidate_start]
    matches = []
    for motif in motifs:
        for match in re.finditer(motif, window):
            start = window_start + match.start()
            end = window_start + match.end()
            matches.append((motif, start, end, candidate_start - end))
    return min(matches, key=lambda item: item[3]) if matches else None


def _find_intrinsic_terminator(oriented: str, start: int) -> tuple[int, int] | None:
    downstream = oriented[start:min(len(oriented), start + 120)]
    for t_run in re.finditer(r"T{4,}", downstream):
        run_start = t_run.start()
        before = downstream[max(0, run_start - 35):run_start]
        for stem_length in range(8, 3, -1):
            for loop_length in range(3, 10):
                total = stem_length * 2 + loop_length
                if len(before) < total:
                    continue
                segment = before[-total:]
                left = segment[:stem_length]
                right = segment[-stem_length:]
                if left == reverse_complement_iupac(right) and (left.count("G") + left.count("C")) >= 4:
                    motif_start = start + run_start - total
                    return motif_start, start + t_run.end()
    return None


def _prokaryotic_regulatory_features(
    oriented: str,
    candidate: OrfCandidate,
    sequence_length: int,
    *,
    viral_note: bool = False,
) -> list[dict[str, Any]]:
    features = []
    rbs = _find_closest_upstream_motif(
        oriented,
        candidate.oriented_start,
        ("AGGAGG", "GGAGG", "AGGA"),
        25,
    )
    if rbs:
        motif, start, end, spacing = rbs
        features.append(
            _motif_feature(
                name="Shine–Dalgarno-like sequence",
                label="Motif match only",
                motif=motif,
                note=(
                    "Host-dependent sequence motif; it is not confirmation of ribosome binding."
                    if viral_note
                    else "Sequence motif only; it is not confirmation of ribosome binding."
                ),
                oriented_start=start,
                oriented_end=end,
                strand=candidate.strand,
                sequence_length=sequence_length,
                spacing=spacing,
            )
        )
    else:
        features.append(
            _motif_feature(
                name="Ribosome-binding site",
                label="Not assessable from the supplied sequence",
                note="No supported Shine–Dalgarno-like motif was identified; absence is not evidence of no RBS.",
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )

    promoter_window_start = max(0, candidate.oriented_start - 100)
    promoter_window = oriented[promoter_window_start:candidate.oriented_start]
    minus35 = [(m.start(), m.end()) for m in re.finditer("TTGACA", promoter_window)]
    minus10 = [(m.start(), m.end()) for m in re.finditer("TATAAT", promoter_window)]
    promoter_pair = next(
        (
            (left, right)
            for left in reversed(minus35)
            for right in minus10
            if 15 <= right[0] - left[1] <= 19
        ),
        None,
    )
    if promoter_pair and not viral_note:
        start = promoter_window_start + promoter_pair[0][0]
        end = promoter_window_start + promoter_pair[1][1]
        features.append(
            _motif_feature(
                name="σ70-like −35/−10 promoter pair",
                label="Motif match only",
                motif=oriented[start:end],
                note="Consensus motif pair only; promoter activity and sigma-factor usage are not confirmed.",
                oriented_start=start,
                oriented_end=end,
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )
    else:
        features.append(
            _motif_feature(
                name="Promoter",
                label="Not assessable from the supplied sequence",
                note=(
                    "Phage/viral promoter logic is host and family dependent."
                    if viral_note
                    else "A simple σ70 consensus scan cannot exclude or confirm a promoter."
                ),
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )

    terminator = _find_intrinsic_terminator(oriented, candidate.oriented_end)
    if terminator:
        features.append(
            _motif_feature(
                name="Intrinsic-terminator-like sequence",
                label="Motif match only",
                motif=oriented[terminator[0]:terminator[1]],
                note="GC-rich inverted repeat followed by a T run; transcription termination is not confirmed.",
                oriented_start=terminator[0],
                oriented_end=terminator[1],
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )
    else:
        features.append(
            _motif_feature(
                name="Transcription terminator",
                label="Not assessable from the supplied sequence",
                note="No supported intrinsic-terminator motif was identified; other terminator classes are not tested.",
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )
    return features


def _eukaryotic_regulatory_features(
    oriented: str,
    candidate: OrfCandidate,
    sequence_length: int,
) -> list[dict[str, Any]]:
    features = []
    if candidate.start_complete and candidate.oriented_start >= 3 and candidate.oriented_start + 3 < len(oriented):
        minus3 = oriented[candidate.oriented_start - 3]
        plus4 = oriented[candidate.oriented_start + 3]
        matches = int(minus3 in "AG") + int(plus4 == "G")
        label = "Strong prediction" if matches == 2 else "Weak prediction" if matches == 1 else "Motif match only"
        features.append(
            _motif_feature(
                name="Kozak initiation context",
                label=label,
                motif=oriented[candidate.oriented_start - 3:candidate.oriented_start + 4],
                note="Vertebrate-style −3/+4 context check; efficiency and organism applicability are not confirmed.",
                oriented_start=candidate.oriented_start - 3,
                oriented_end=candidate.oriented_start + 4,
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )
    else:
        features.append(
            _motif_feature(
                name="Kozak initiation context",
                label="Not assessable from the supplied sequence",
                note="Sufficient flanking sequence and a complete start codon are required.",
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )

    tata = _find_closest_upstream_motif(
        oriented,
        candidate.oriented_start,
        ("TATAAA", "TATAAT"),
        120,
    )
    if tata:
        motif, start, end, spacing = tata
        features.append(
            _motif_feature(
                name="TATA-like promoter-associated sequence",
                label="Motif match only",
                motif=motif,
                note="Sequence motif only; promoter activity and transcript start are not confirmed.",
                oriented_start=start,
                oriented_end=end,
                strand=candidate.strand,
                sequence_length=sequence_length,
                spacing=spacing,
            )
        )
    else:
        features.append(
            _motif_feature(
                name="Promoter-associated motif",
                label="Not assessable from the supplied sequence",
                note="A simple TATA scan cannot exclude or confirm a eukaryotic promoter.",
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )

    downstream = oriented[candidate.oriented_end:min(len(oriented), candidate.oriented_end + 120)]
    poly_a = re.search("AATAAA", downstream)
    if poly_a:
        start = candidate.oriented_end + poly_a.start()
        end = candidate.oriented_end + poly_a.end()
        features.append(
            _motif_feature(
                name="Polyadenylation-associated signal",
                label="Motif match only",
                motif="AATAAA",
                note="Sequence motif only; cleavage and polyadenylation are not confirmed.",
                oriented_start=start,
                oriented_end=end,
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )
    else:
        features.append(
            _motif_feature(
                name="Polyadenylation-associated signal",
                label="Not assessable from the supplied sequence",
                note="No canonical AATAAA motif was identified in the tested downstream window.",
                strand=candidate.strand,
                sequence_length=sequence_length,
            )
        )
    return features


def _regulatory_features(
    document: SequenceDocument,
    candidate: OrfCandidate,
    sequence_class: SequenceClass,
    oriented: str,
) -> list[dict[str, Any]]:
    features = _annotated_regulatory_features(document, candidate)
    if sequence_class is SequenceClass.PROKARYOTIC:
        features.extend(_prokaryotic_regulatory_features(oriented, candidate, document.length))
    elif sequence_class is SequenceClass.EUKARYOTIC:
        features.extend(_eukaryotic_regulatory_features(oriented, candidate, document.length))
    elif sequence_class is SequenceClass.VIRAL_PHAGE:
        features.extend(
            _prokaryotic_regulatory_features(
                oriented,
                candidate,
                document.length,
                viral_note=True,
            )
        )
    else:
        features.append(
            _motif_feature(
                name="Regulatory context",
                label="Not assessable from the supplied sequence",
                note="Select Prokaryotic, Eukaryotic or Viral/phage to run organism-scoped motif checks.",
                strand=candidate.strand,
                sequence_length=document.length,
            )
        )
    # The public ORF/Translate surfaces only show identified context.  A
    # negative scan or an unresolved sequence class is useful method metadata,
    # but it is not a feature with coordinates and must not be rendered as one.
    return [
        feature
        for feature in features
        if feature.get("feature")
        and feature.get("evidence_label")
        if feature.get("start") is not None
        and feature.get("end") is not None
        and feature.get("ui_start") is not None
        and feature.get("ui_end") is not None
        and feature.get("strand") in {-1, 1}
        and feature.get("evidence_label") != "Not assessable from the supplied sequence"
    ]


def _score_candidate(candidate: OrfCandidate) -> tuple[float, str]:
    score = min(candidate.protein_length_aa, 500) / 10
    if candidate.protein_length_aa >= 100:
        score += 10
    if candidate.start_complete:
        score += 25
        score += 10 if candidate.start_codon == "ATG" else 5
    if candidate.stop_complete:
        score += 20
    score -= candidate.ambiguous_codon_count * 2
    if candidate.annotation_support:
        score += 100
        summary = "Annotated coding-feature overlap plus direct ORF calculation"
    else:
        positive_labels = {
            item.get("evidence_label")
            for item in candidate.regulatory_features
            if item.get("evidence_label") in {"Strong prediction", "Weak prediction", "Motif match only"}
        }
        if "Strong prediction" in positive_labels:
            score += 10
        elif "Weak prediction" in positive_labels:
            score += 5
        elif "Motif match only" in positive_labels:
            score += 2
        summary = (
            "Complete sequence-defined ORF; regulatory evidence is predictive only"
            if candidate.start_complete and candidate.stop_complete
            else "Partial sequence-defined ORF; boundary evidence is incomplete"
        )
    return round(score, 3), summary


def _six_frame_rows(sequence: str, genetic_code: int) -> list[dict[str, Any]]:
    rows = []
    reverse = reverse_complement_iupac(sequence)
    for strand, oriented in ((1, sequence), (-1, reverse)):
        for frame_offset in range(3):
            frame_label = f"{'+' if strand == 1 else '-'}{frame_offset + 1}"
            codons = [
                oriented[position:position + 3]
                for position in range(frame_offset, len(oriented) - 2, 3)
            ]
            rows.append(
                {
                    "frame": frame_label,
                    "strand": strand,
                    "frame_offset": frame_offset,
                    "codon_count": len(codons),
                    "ambiguous_codon_count": sum(
                        bool(set(codon) - set("ACGT")) for codon in codons
                    ),
                    "protein_sequence": _translate_codons(
                        codons,
                        genetic_code=genetic_code,
                        force_initial_methionine=False,
                    ),
                }
            )
    return rows


def analyze_orfs(document: SequenceDocument, settings: OrfSettings | None = None) -> ResultEnvelope:
    """Enumerate and rank sequence-defined ORFs in all six reading frames."""
    settings = settings or OrfSettings()
    sequence = _validate_document(document)
    table = CodonTable.unambiguous_dna_by_id[settings.genetic_code]
    start_codons = (
        {"ATG"}
        if settings.start_codon_policy is StartCodonPolicy.ATG_ONLY
        else set(table.start_codons)
    )
    stop_codons = set(table.stop_codons)
    classification = resolve_sequence_class(document, settings.sequence_class)
    resolved_class = SequenceClass(classification["resolved"])
    reverse = reverse_complement_iupac(sequence)
    candidates = []
    for strand, oriented in ((1, sequence), (-1, reverse)):
        for frame_offset in range(3):
            frame_candidates = _frame_candidates(
                sequence,
                oriented,
                strand=strand,
                frame_offset=frame_offset,
                start_codons=start_codons,
                stop_codons=stop_codons,
                settings=settings,
            )
            for candidate in frame_candidates:
                candidate.annotation_support = _annotation_support(document, candidate)
                candidate.regulatory_features = _regulatory_features(
                    document,
                    candidate,
                    resolved_class,
                    oriented,
                )
                candidate.score, candidate.evidence_summary = _score_candidate(candidate)
            candidates.extend(frame_candidates)

    frame_order = {f"+{index}": index for index in range(1, 4)}
    frame_order.update({f"-{index}": index + 3 for index in range(1, 4)})
    candidates.sort(
        key=lambda candidate: (
            -candidate.score,
            -candidate.protein_length_aa,
            frame_order[candidate.frame],
            candidate.start,
        )
    )
    truncated = len(candidates) > settings.max_candidates
    candidates = candidates[: settings.max_candidates]
    for rank, candidate in enumerate(candidates, start=1):
        candidate.rank = rank

    warnings = []
    if resolved_class is SequenceClass.UNRESOLVED:
        warnings.append(
            "Auto-detect could not determine sequence type from reliable metadata. Select a sequence type to assess regulatory context."
        )
    if any(candidate.ambiguous_codon_count for candidate in candidates):
        warnings.append("Ambiguous codons are retained and translated as a resolved residue or X where necessary.")
    if truncated:
        warnings.append(
            f"Candidate output was limited to the top {settings.max_candidates:,} ranked ORFs."
        )
    if not candidates:
        warnings.append("No ORF candidate met the selected settings.")

    return ResultEnvelope(
        tool_id="shared_six_frame_orf_analysis",
        method_version=__version__,
        input_ids=[document.record_id],
        settings=settings.to_dict(),
        results={
            "input_name": document.name,
            "classification": classification,
            "genetic_code": {
                "table_id": settings.genetic_code,
                "name": table.names[0],
                "start_codons": sorted(start_codons),
                "stop_codons": sorted(stop_codons),
            },
            "candidate_count": len(candidates),
            "best_candidate_id": candidates[0].candidate_id if candidates else "",
            "candidates": [candidate.to_dict() for candidate in candidates],
            "six_frames": _six_frame_rows(sequence, settings.genetic_code),
        },
        warnings=warnings,
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="ORF boundaries and translations were calculated directly in all six frames.",
                method="Stop-delimited ORF enumeration using the selected NCBI genetic-code table",
                source_id="ncbi_genetic_codes",
                limitations=(
                    "An open reading frame is not by itself proof of a protein-coding gene. Ranking is a transparent heuristic, not a trained gene-prediction model."
                ),
            ),
            EvidenceRecord(
                kind=EvidenceKind.MOTIF_PREDICTION,
                statement="Regulatory context findings are annotation checks or sequence-motif assessments.",
                method="Organism-scoped exact motif/context checks",
                source_id="cloneone_stage4_regulatory_checks",
                limitations=(
                    "Motif matches do not confirm promoter, ribosome-binding, termination, or translation-initiation activity."
                ),
            ),
        ],
        references=[
            ReferenceRecord(
                source_id="ncbi_genetic_codes",
                title="The Genetic Codes",
                citation="NCBI Taxonomy genetic-code tables",
                url="https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi",
            ),
            ReferenceRecord(
                source_id="ncbi_orffinder",
                title="NCBI Open Reading Frame Finder",
                citation="NCBI ORFfinder documentation",
                url="https://www.ncbi.nlm.nih.gov/orffinder/",
            ),
            ReferenceRecord(
                source_id="kozak_1987",
                title="An analysis of 5′-noncoding sequences from 699 vertebrate messenger RNAs",
                citation="Kozak M. Nucleic Acids Research 15(20):8125–8148 (1987)",
                doi="10.1093/nar/15.20.8125",
                url="https://pubmed.ncbi.nlm.nih.gov/3313277/",
            ),
            ReferenceRecord(
                source_id="chen_bujard_1994",
                title=(
                    "Determination of the optimal aligned spacing between the Shine–Dalgarno "
                    "sequence and the translation initiation codon of Escherichia coli mRNAs"
                ),
                citation="Chen H et al. Nucleic Acids Research 22(23):4953–4957 (1994)",
                doi="10.1093/nar/22.23.4953",
                url="https://pubmed.ncbi.nlm.nih.gov/7528374/",
            ),
        ],
        export_targets=["JSON", "CSV", "DNA_FASTA", "protein_FASTA", "project"],
        handoff_targets=[
            "Translate",
            "Design Primers",
            "Find Restriction Sites & Map",
            "Illustrate Plasmid/Vector/Multiple CDS",
        ],
    )


def candidate_by_id(envelope: ResultEnvelope, candidate_id: str) -> dict[str, Any]:
    candidate = next(
        (
            item
            for item in envelope.results.get("candidates", [])
            if item.get("candidate_id") == candidate_id
        ),
        None,
    )
    if candidate is None:
        raise ValueError(f"Unknown ORF candidate: {candidate_id}")
    return candidate


def codon_alignment_rows(
    document: SequenceDocument,
    candidate: dict[str, Any],
    genetic_code: int,
) -> list[dict[str, Any]]:
    """Return every codon in the selected frame with candidate-region labels."""
    sequence = _validate_document(document)
    strand = int(candidate["strand"])
    oriented = sequence if strand == 1 else reverse_complement_iupac(sequence)
    frame_offset = int(candidate["frame_offset"])
    candidate_start = int(candidate["oriented_start"])
    candidate_end = int(candidate["oriented_end"])
    stop_start = candidate_end - 3 if candidate.get("stop_complete") else None
    rows = []
    for index, oriented_start in enumerate(range(frame_offset, len(oriented) - 2, 3), start=1):
        oriented_end = oriented_start + 3
        codon = oriented[oriented_start:oriented_end]
        start, end = _original_interval(oriented_start, oriented_end, strand, len(sequence))
        if oriented_start < candidate_start:
            region = "Upstream"
        elif candidate.get("start_complete") and oriented_start == candidate_start:
            region = "Start codon"
        elif stop_start is not None and oriented_start == stop_start:
            region = "Stop codon"
        elif oriented_start < candidate_end:
            region = "Predicted CDS"
        else:
            region = "Downstream"
        amino_acid = _translate_codon(codon, genetic_code)
        if region == "Start codon":
            amino_acid = "M"
        rows.append(
            {
                "codon_index": index,
                "frame": candidate["frame"],
                "codon": codon,
                "amino_acid": amino_acid,
                "region": region,
                "ambiguous": bool(set(codon) - set("ACGT")),
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
            }
        )
    return rows


def build_orf_selection_handoff(
    document: SequenceDocument,
    envelope: ResultEnvelope,
    candidate_id: str,
    *,
    target_tool: str,
) -> OrfSelectionHandoff:
    if target_tool not in envelope.handoff_targets:
        raise ValueError(f"Unsupported ORF hand-off target: {target_tool}")
    candidate = candidate_by_id(envelope, candidate_id)
    settings = OrfSettings(
        sequence_class=envelope.settings["sequence_class"],
        genetic_code=int(envelope.settings["genetic_code"]),
        start_codon_policy=envelope.settings["start_codon_policy"],
        minimum_protein_length=int(envelope.settings["minimum_protein_length"]),
        include_partial_orfs=bool(envelope.settings["include_partial_orfs"]),
        max_candidates=int(envelope.settings["max_candidates"]),
    )
    return OrfSelectionHandoff(
        source_tool="ORF Finder",
        target_tool=target_tool,
        document=document,
        candidate=candidate,
        settings=settings,
        parent_result_id=envelope.result_id,
        analysis=envelope,
    )
