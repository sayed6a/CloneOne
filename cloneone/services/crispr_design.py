"""Effector-specific CRISPR guide discovery and local off-target screening."""

from __future__ import annotations

import csv
import hashlib
import io
import itertools
import json
import re
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass
from typing import Any

import xlsxwriter
from Bio.Seq import Seq

from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)
from cloneone.services.crispr_rules import (
    RULE_CATALOG_RELEASE,
    CrisprEffectorRule,
    get_effector_rule,
)

MAX_TARGET_REGION_BP = 100_000
MAX_GUIDE_CANDIDATES = 10_000
MAX_OFFTARGET_GUIDES = 20
MAX_OFFTARGET_HITS_PER_GUIDE = 200

IUPAC_REGEX = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}
STRICT_DNA = frozenset("ACGT")


@dataclass(frozen=True)
class GuideCandidate:
    candidate_id: str
    rule_id: str
    effector: str
    guide_dna: str
    guide_rna: str
    target_sequence: str
    pam_sequence: str
    strand: str
    target_start_0b: int
    target_end_0b: int
    target_coordinates_1b: str
    pam_start_0b: int
    pam_end_0b: int
    pam_coordinates_1b: str
    cleavage_boundaries_0b: tuple[int, int]
    cleavage_labels: tuple[str, str]
    gc_percent: float
    quality_warnings: tuple[str, ...]
    homopolymer_warning: bool
    self_complementarity_warning: bool
    annotation_context: tuple[dict[str, Any], ...]
    on_target_score: float | None
    on_target_method: str
    compatibility: str
    rank: int = 0
    wraps_origin: bool = False
    target_parts_0b: tuple = ()
    pam_parts_0b: tuple = ()

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _validate_document(document: SequenceDocument) -> None:
    if not isinstance(document, SequenceDocument):
        raise TypeError("CRISPR guide discovery requires a SequenceDocument.")
    if document.molecule_type is not MoleculeType.DNA:
        raise ValueError("CRISPR Guide RNA and PAM Site Finder accepts DNA input only.")
    if not document.is_valid or not document.sequence:
        raise ValueError("The target must be a valid non-empty DNA sequence.")


def validate_target_region(
    document: SequenceDocument,
    start_1b: int,
    end_1b: int,
) -> tuple[int, int]:
    _validate_document(document)
    start = int(start_1b)
    end = int(end_1b)
    if not 1 <= start <= end <= document.length:
        raise ValueError(
            f"Target coordinates must satisfy 1 ≤ start ≤ end ≤ {document.length}."
        )
    if end - start + 1 > MAX_TARGET_REGION_BP:
        raise ValueError(
            f"One guide-discovery target region is limited to {MAX_TARGET_REGION_BP:,} bp. "
            "Narrow the region; a separate background FASTA can still be searched for off-targets."
        )
    return start - 1, end


def _pam_regex(pam_iupac: str) -> re.Pattern[str]:
    try:
        expression = "".join(IUPAC_REGEX[base] for base in pam_iupac.upper())
    except KeyError as exc:
        raise ValueError(f"Unsupported PAM IUPAC symbol: {exc.args[0]}") from exc
    return re.compile(f"(?=({expression}))")


def _annotation_context(
    document: SequenceDocument,
    start: int,
    end: int,
) -> tuple[dict[str, Any], ...]:
    context: list[dict[str, Any]] = []
    for feature in document.features:
        parts = feature.get("parts") or [feature]
        overlaps = False
        for part in parts:
            part_start = int(part.get("start", feature.get("start", 0)) or 0)
            part_end = int(part.get("end", feature.get("end", 0)) or 0)
            if max(start, part_start) < min(end, part_end):
                overlaps = True
                break
        if not overlaps:
            continue
        feature_type = str(feature.get("type") or "feature")
        label = str(feature.get("label") or feature_type)
        lowered = feature_type.lower()
        if lowered == "cds":
            functional_class = "coding"
        elif lowered == "exon":
            functional_class = "exonic"
        else:
            functional_class = "annotated functional region"
        context.append(
            {
                "label": label,
                "type": feature_type,
                "functional_class": functional_class,
                "source": str(feature.get("source") or "input annotation"),
            }
        )
    return tuple(context)


def _has_self_complementarity(sequence: str, *, minimum_run: int = 6) -> bool:
    length = len(sequence)
    for start in range(length - minimum_run + 1):
        segment = sequence[start : start + minimum_run]
        complement = str(Seq(segment).reverse_complement())
        for other in range(length - minimum_run + 1):
            if abs(other - start) < minimum_run:
                continue
            if sequence[other : other + minimum_run] == complement:
                return True
    return False


def _quality_warnings(
    sequence: str,
    *,
    minimum_gc: float,
    maximum_gc: float,
) -> tuple[tuple[str, ...], bool, bool]:
    gc = 100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence)
    warnings: list[str] = []
    if gc < minimum_gc:
        warnings.append(f"GC content is below the selected {minimum_gc:.0f}% screen.")
    if gc > maximum_gc:
        warnings.append(f"GC content is above the selected {maximum_gc:.0f}% screen.")
    homopolymer = bool(re.search(r"A{4,}|C{4,}|G{4,}|T{4,}", sequence))
    if homopolymer:
        warnings.append("A run of at least four identical bases was detected.")
    if "TTTT" in sequence:
        warnings.append(
            "The DNA spacer contains TTTT; verify transcription context because this can affect some U6-driven guide constructs."
        )
    low_complexity = len(set(sequence)) <= 2
    if low_complexity:
        warnings.append("Low sequence complexity was detected.")
    self_complementarity = _has_self_complementarity(sequence)
    if self_complementarity:
        warnings.append(
            "A non-overlapping six-base reverse-complement match was detected; this is a sequence heuristic, not an RNAfold prediction."
        )
    return tuple(warnings), homopolymer, self_complementarity


def _oriented_cleavage_boundaries(
    rule: CrisprEffectorRule,
    *,
    guide_length: int,
    target_start: int,
) -> tuple[int, int]:
    if rule.pam_side == "3prime" and "Cas9" in rule.system:
        offset = guide_length - 3
        return target_start + offset, target_start + offset
    return tuple(target_start + offset for offset in rule.cleavage_offsets)  # type: ignore[return-value]


def _site_from_oriented(
    document: SequenceDocument,
    rule: CrisprEffectorRule,
    *,
    oriented_sequence: str,
    oriented_target_start: int,
    oriented_target_end: int,
    oriented_pam_start: int,
    oriented_pam_end: int,
    strand: str,
    guide_length: int,
) -> dict[str, Any]:
    length = document.length
    target_sequence = oriented_sequence[oriented_target_start:oriented_target_end]
    pam_sequence = oriented_sequence[oriented_pam_start:oriented_pam_end]
    oriented_cuts = _oriented_cleavage_boundaries(
        rule,
        guide_length=guide_length,
        target_start=oriented_target_start,
    )
    if strand == "+":
        target_start, target_end = oriented_target_start, oriented_target_end
        pam_start, pam_end = oriented_pam_start, oriented_pam_end
        cuts = oriented_cuts
    else:
        target_start, target_end = length - oriented_target_end, length - oriented_target_start
        pam_start, pam_end = length - oriented_pam_end, length - oriented_pam_start
        cuts = tuple(length - boundary for boundary in oriented_cuts)
    if document.topology=='circular':
        target_start%=length;target_end=target_start+guide_length
        pam_start%=length;pam_end=pam_start+len(rule.pam_iupac)
        cuts=tuple(c%length for c in cuts)
    def parts(a,b):
        return ((a,length),(0,b-length)) if b>length else ((a,b),)
    return {
        "target_sequence": target_sequence,
        "pam_sequence": pam_sequence,
        "strand": strand,
        "target_start_0b": target_start,
        "target_end_0b": target_end,
        "pam_start_0b": pam_start,
        "pam_end_0b": pam_end,
        "cleavage_boundaries_0b": cuts,
        "target_parts_0b":parts(target_start,target_end),"pam_parts_0b":parts(pam_start,pam_end),
        "wraps_origin":target_end>length or pam_end>length,
    }


def _iter_sites(
    document: SequenceDocument,
    rule: CrisprEffectorRule,
    guide_length: int,
) -> Iterator[dict[str, Any]]:
    _validate_document(document)
    if guide_length not in rule.guide_lengths:
        raise ValueError(
            f"{rule.effector} supports guide lengths {rule.guide_lengths} in this catalog release."
        )
    pam_length = len(rule.pam_iupac)
    pam_pattern = _pam_regex(rule.pam_iupac)
    for strand, oriented in (
        ("+", document.sequence),
        ("-", str(Seq(document.sequence).reverse_complement())),
    ):
        if document.topology=="circular":
            if guide_length+pam_length>document.length: continue
            oriented=oriented*3
        for match in pam_pattern.finditer(oriented):
            pam_start = match.start()
            if document.topology=="circular" and not document.length<=pam_start<2*document.length: continue
            pam_end = pam_start + pam_length
            if rule.pam_side == "3prime":
                target_start = pam_start - guide_length
                target_end = pam_start
            else:
                target_start = pam_end
                target_end = pam_end + guide_length
            if target_start < 0 or target_end > len(oriented):
                continue
            target = oriented[target_start:target_end]
            if set(target) - STRICT_DNA:
                continue
            yield _site_from_oriented(
                document,
                rule,
                oriented_sequence=oriented,
                oriented_target_start=target_start,
                oriented_target_end=target_end,
                oriented_pam_start=pam_start,
                oriented_pam_end=pam_end,
                strand=strand,
                guide_length=guide_length,
            )


def find_guides(
    document: SequenceDocument,
    *,
    rule_id: str,
    start_1b: int,
    end_1b: int,
    guide_length: int | None = None,
    minimum_gc: float = 30.0,
    maximum_gc: float = 70.0,
) -> ResultEnvelope:
    """Enumerate strict native-PAM candidates on both DNA strands."""
    region_start, region_end = validate_target_region(document, start_1b, end_1b)
    if not 0 <= float(minimum_gc) <= float(maximum_gc) <= 100:
        raise ValueError("GC screening bounds must satisfy 0 ≤ minimum ≤ maximum ≤ 100.")
    rule = get_effector_rule(rule_id)
    resolved_length = int(guide_length or rule.default_guide_length)
    guides: list[GuideCandidate] = []
    for site in _iter_sites(document, rule, resolved_length):
        if not (
            all(region_start<=a and b<=region_end for a,b in site["target_parts_0b"])
        ):
            continue
        target_sequence = str(site["target_sequence"])
        gc = round(
            100.0 * (target_sequence.count("G") + target_sequence.count("C")) / resolved_length,
            2,
        )
        warnings, homopolymer, self_complementarity = _quality_warnings(
            target_sequence,
            minimum_gc=float(minimum_gc),
            maximum_gc=float(maximum_gc),
        )
        token = hashlib.sha1(
            (
                f"{document.record_id}|{rule.rule_id}|{site['strand']}|"
                f"{site['target_start_0b']}|{site['target_end_0b']}|{target_sequence}"
            ).encode(),
            usedforsecurity=False,
        ).hexdigest()[:14]
        guides.append(
            GuideCandidate(
                candidate_id=f"guide-{token}",
                rule_id=rule.rule_id,
                effector=rule.effector,
                guide_dna=target_sequence,
                guide_rna=target_sequence.replace("T", "U"),
                target_sequence=target_sequence,
                pam_sequence=str(site["pam_sequence"]),
                strand=str(site["strand"]),
                target_start_0b=int(site["target_start_0b"]),
                target_end_0b=int(site["target_end_0b"]),
                target_coordinates_1b=" / ".join(f"{a+1}..{b}" for a,b in site["target_parts_0b"]),
                pam_start_0b=int(site["pam_start_0b"]),
                pam_end_0b=int(site["pam_end_0b"]),
                pam_coordinates_1b=" / ".join(f"{a+1}..{b}" for a,b in site["pam_parts_0b"]),
                wraps_origin=site["wraps_origin"],target_parts_0b=site["target_parts_0b"],pam_parts_0b=site["pam_parts_0b"],
                cleavage_boundaries_0b=tuple(site["cleavage_boundaries_0b"]),
                cleavage_labels=rule.cleavage_labels,
                gc_percent=gc,
                quality_warnings=warnings,
                homopolymer_warning=homopolymer,
                self_complementarity_warning=self_complementarity,
                annotation_context=_annotation_context(
                    document,
                    int(site["target_start_0b"]),
                    int(site["target_end_0b"]),
                ),
                on_target_score=None,
                on_target_method=rule.on_target_method,
                compatibility=(
                    f"Matches strict {rule.effector} {rule.pam_iupac} PAM and "
                    f"{resolved_length}-nt spacer rule."
                ),
            )
        )
    guides.sort(
        key=lambda item: (
            len(item.quality_warnings),
            abs(item.gc_percent - 50.0),
            item.target_start_0b,
            item.strand,
        )
    )
    discovered_count = len(guides)
    truncated = discovered_count > MAX_GUIDE_CANDIDATES
    if truncated:
        guides = guides[:MAX_GUIDE_CANDIDATES]
    ranked = [GuideCandidate(**{**guide.to_dict(), "rank": rank}) for rank, guide in enumerate(guides, 1)]
    warnings = [
        "Candidate discovery verifies sequence compatibility only; it does not predict experimental activity, editing outcome or safety.",
        "No organism-agnostic on-target activity score is reported in this release.",
        "RNA secondary structure is not thermodynamically calculated; the displayed self-complementarity warning is a sequence heuristic.",
        "Circular origin-spanning PAM/guide candidates are included; coordinates are split at the origin.",
    ]
    if truncated:
        warnings.append(
            f"{discovered_count:,} candidates were found; only the best {MAX_GUIDE_CANDIDATES:,} by explicit quality flags are retained. Narrow the region for complete enumeration."
        )
    references = [
        ReferenceRecord(
            source_id=reference.source_id,
            title=reference.title,
            citation=reference.citation,
            doi=reference.doi,
            url=reference.url,
            accessed_on="2026-08-29",
        )
        for reference in rule.references
    ]
    return ResultEnvelope(
        tool_id="crispr_guide_rna_pam_finder",
        method_version="2.14.4",
        input_ids=[document.record_id],
        settings={
            "rule_id": rule.rule_id,
            "rule_catalog_release": RULE_CATALOG_RELEASE,
            "guide_length": resolved_length,
            "target_start_1b": int(start_1b),
            "target_end_1b_inclusive": int(end_1b),
            "minimum_gc": float(minimum_gc),
            "maximum_gc": float(maximum_gc),
        },
        results={
            "sequence_name": document.name,
            "sequence_length": document.length,
            "target_region_coordinates_1b": f"{start_1b}..{end_1b}",
            "candidate_count": len(ranked),
            "discovered_count": discovered_count,
            "truncated": truncated,
            "rule": rule.to_dict(),
            "guides": [guide.to_dict() for guide in ranked],
            "off_targets": [],
            "off_target_summary": {},
        },
        warnings=warnings + list(rule.limitations),
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="PAM matches, guide sequences, strand, coordinates, GC and cleavage boundaries are deterministic calculations from the submitted DNA and selected effector rule.",
                method=f"CloneOne CRISPR rule catalog {RULE_CATALOG_RELEASE}",
            ),
            EvidenceRecord(
                kind=EvidenceKind.MOTIF_PREDICTION,
                statement="Homopolymer and self-complementarity findings are sequence warnings, not experimental or thermodynamic measurements.",
                method="Exact homopolymer and non-overlapping reverse-complement substring screens",
                limitations="No RNAfold model, chromatin data or cellular context is used.",
            ),
        ],
        references=references,
        export_targets=["guide_CSV", "off_target_CSV"],
        handoff_targets=[
            "Illustrate Plasmid/Vector/Multiple CDS",
            "Find Restriction Sites & Map",
            "Design Primers",
            "AI Review",
        ],
    )


def _seed(sequence: str, rule: CrisprEffectorRule) -> str:
    if rule.seed_side != "pam-proximal":
        raise ValueError(f"Unsupported seed definition: {rule.seed_side}")
    if rule.pam_side == "3prime":
        return sequence[-rule.seed_length :]
    return sequence[: rule.seed_length]


def _seed_variants(seed: str, maximum_mismatches: int) -> set[str]:
    variants = {seed}
    positions = range(len(seed))
    for mismatch_count in range(1, maximum_mismatches + 1):
        for selected in itertools.combinations(positions, mismatch_count):
            alternatives = [[base for base in "ACGT" if base != seed[index]] for index in selected]
            for replacements in itertools.product(*alternatives):
                value = list(seed)
                for index, replacement in zip(selected, replacements, strict=True):
                    value[index] = replacement
                variants.add("".join(value))
    return variants


def _mismatch_positions(first: str, second: str) -> tuple[int, ...]:
    return tuple(index + 1 for index, (left, right) in enumerate(zip(first, second, strict=True)) if left != right)


def _risk_rank(total_mismatches: int, seed_mismatches: int) -> str:
    if total_mismatches == 0:
        return "critical"
    if seed_mismatches == 0 and total_mismatches <= 2:
        return "high"
    if seed_mismatches <= 1 and total_mismatches <= 3:
        return "moderate"
    return "low"


def analyze_crispr_off_targets(
    envelope: ResultEnvelope,
    target_document: SequenceDocument,
    background_documents: Iterable[SequenceDocument],
    *,
    guide_ids: Iterable[str],
    maximum_total_mismatches: int = 4,
    maximum_seed_mismatches: int = 2,
) -> ResultEnvelope:
    """Screen selected guides against strict-PAM sites without bulge inference."""
    if envelope.tool_id != "crispr_guide_rna_pam_finder":
        raise ValueError("The result is not a CloneOne CRISPR guide-discovery envelope.")
    _validate_document(target_document)
    guides_by_id = {str(row["candidate_id"]): row for row in envelope.results["guides"]}
    requested = list(dict.fromkeys(str(value) for value in guide_ids))
    if not requested:
        raise ValueError("Select at least one candidate guide for off-target screening.")
    if len(requested) > MAX_OFFTARGET_GUIDES:
        raise ValueError(f"Select no more than {MAX_OFFTARGET_GUIDES} guides per off-target run.")
    missing = [value for value in requested if value not in guides_by_id]
    if missing:
        raise ValueError("Unknown guide candidate(s): " + ", ".join(missing))
    if not 0 <= int(maximum_seed_mismatches) <= int(maximum_total_mismatches) <= 4:
        raise ValueError("Mismatch limits must satisfy 0 ≤ seed ≤ total ≤ 4.")
    rule = get_effector_rule(str(envelope.settings["rule_id"]))
    guide_length = int(envelope.settings["guide_length"])
    selected = {guide_id: guides_by_id[guide_id] for guide_id in requested}
    variant_index: dict[str, set[str]] = {}
    for guide_id, guide in selected.items():
        for variant in _seed_variants(_seed(str(guide["guide_dna"]), rule), int(maximum_seed_mismatches)):
            variant_index.setdefault(variant, set()).add(guide_id)

    documents = [target_document] + list(background_documents)
    for document in documents:
        _validate_document(document)
    hits: list[dict[str, Any]] = []
    hit_counts = {guide_id: 0 for guide_id in requested}
    truncated_guides: set[str] = set()
    target_id = target_document.record_id
    for document_index, document in enumerate(documents):
        scope = "target sequence" if document_index == 0 else "background FASTA"
        for site in _iter_sites(document, rule, guide_length):
            site_sequence = str(site["target_sequence"])
            candidate_ids = variant_index.get(_seed(site_sequence, rule))
            if not candidate_ids:
                continue
            for guide_id in candidate_ids:
                guide = selected[guide_id]
                mismatch_positions = _mismatch_positions(str(guide["guide_dna"]), site_sequence)
                total_mismatches = len(mismatch_positions)
                if total_mismatches > int(maximum_total_mismatches):
                    continue
                guide_seed = _seed(str(guide["guide_dna"]), rule)
                site_seed = _seed(site_sequence, rule)
                seed_mismatches = sum(a != b for a, b in zip(guide_seed, site_seed, strict=True))
                if seed_mismatches > int(maximum_seed_mismatches):
                    continue
                is_on_target = (
                    document.record_id == target_id
                    and int(site["target_start_0b"]) == int(guide["target_start_0b"])
                    and int(site["target_end_0b"]) == int(guide["target_end_0b"])
                    and str(site["strand"]) == str(guide["strand"])
                )
                if is_on_target:
                    continue
                if hit_counts[guide_id] >= MAX_OFFTARGET_HITS_PER_GUIDE:
                    truncated_guides.add(guide_id)
                    continue
                context = _annotation_context(
                    document,
                    int(site["target_start_0b"]),
                    int(site["target_end_0b"]),
                )
                hits.append(
                    {
                        "guide_id": guide_id,
                        "guide_rank": int(guide["rank"]),
                        "source_scope": scope,
                        "record_name": document.name,
                        "record_id": document.record_id,
                        "filename": document.source.filename,
                        "site_sequence": site_sequence,
                        "pam_sequence": str(site["pam_sequence"]),
                        "strand": str(site["strand"]),
                        "target_start_0b": int(site["target_start_0b"]),
                        "target_end_0b": int(site["target_end_0b"]),
                        "coordinates_1b": (
                            f"{int(site['target_start_0b']) + 1}..{int(site['target_end_0b'])}"
                        ),
                        "total_mismatches": total_mismatches,
                        "seed_mismatches": seed_mismatches,
                        "mismatch_positions_guide_1b": list(mismatch_positions),
                        "pam_compatible": True,
                        "bulges_checked": False,
                        "annotation_context": list(context),
                        "functional_context": (
                            ", ".join(sorted({item["functional_class"] for item in context}))
                            if context
                            else "unavailable"
                        ),
                        "risk_rank": _risk_rank(total_mismatches, seed_mismatches),
                    }
                )
                hit_counts[guide_id] += 1
    risk_order = {"critical": 0, "high": 1, "moderate": 2, "low": 3}
    hits.sort(
        key=lambda row: (
            int(row["guide_rank"]),
            risk_order[str(row["risk_rank"])],
            int(row["total_mismatches"]),
            int(row["seed_mismatches"]),
            str(row["record_name"]),
            int(row["target_start_0b"]),
        )
    )
    summary: dict[str, dict[str, Any]] = {}
    for guide_id in requested:
        guide_hits = [row for row in hits if row["guide_id"] == guide_id]
        counts = {
            risk: sum(row["risk_rank"] == risk for row in guide_hits)
            for risk in ("critical", "high", "moderate", "low")
        }
        summary[guide_id] = {
            "guide_rank": int(selected[guide_id]["rank"]),
            "guide_dna": str(selected[guide_id]["guide_dna"]),
            "hit_count": len(guide_hits),
            "risk_counts": counts,
            "highest_risk": next((risk for risk in ("critical", "high", "moderate", "low") if counts[risk]), "none detected"),
            "truncated": guide_id in truncated_guides,
        }
    envelope.results["off_targets"] = hits
    envelope.results["off_target_summary"] = summary
    envelope.settings["off_target"] = {
        "maximum_total_mismatches": int(maximum_total_mismatches),
        "maximum_seed_mismatches": int(maximum_seed_mismatches),
        "background_records": len(documents) - 1,
        "background_total_bp": sum(document.length for document in documents[1:]),
        "strict_pam_only": True,
        "bulges_checked": False,
        "maximum_hits_per_guide": MAX_OFFTARGET_HITS_PER_GUIDE,
    }
    off_target_warnings = [
        "Off-target results are sequence nominations, not evidence of cleavage.",
        "Chromatin, epigenetic state, expression, cell type and repair context are not assessed.",
        "Bulges and non-canonical PAMs are not searched in this release.",
        "Experimental genome-wide methods such as GUIDE-seq are required to validate specificity in the relevant biological system.",
    ]
    envelope.warnings.extend(
        warning for warning in off_target_warnings if warning not in envelope.warnings
    )
    if truncated_guides:
        envelope.warnings.append(
            "At least one guide reached the per-guide hit display limit; narrow the background or use a dedicated validated genome-scale search workflow."
        )
    off_target_method = "CloneOne CRISPR local mismatch screen 2.14.4"
    if not any(evidence.method == off_target_method for evidence in envelope.evidence):
        envelope.evidence.append(
            EvidenceRecord(
                kind=EvidenceKind.MODEL_PREDICTION,
                statement="Potential off-target sites were nominated by strict effector PAM compatibility, total mismatches and a conservative PAM-proximal seed screen.",
                method=off_target_method,
                limitations="Risk ranks are transparent screening categories, not probabilities or experimentally validated activity scores.",
            )
        )
    return envelope


def guide_rows(envelope: ResultEnvelope) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    summary = envelope.results.get("off_target_summary") or {}
    for guide in envelope.results["guides"]:
        cuts = list(guide["cleavage_boundaries_0b"])
        rows.append(
            {
                "rank": guide["rank"],
                "candidate_id": guide["candidate_id"],
                "effector": guide["effector"],
                "guide_DNA_5to3": guide["guide_dna"],
                "guide_RNA_5to3": guide["guide_rna"],
                "PAM_site": guide["pam_sequence"],
                "strand": guide["strand"],
                "target_coordinates_1b": guide["target_coordinates_1b"],
                "PAM_coordinates_1b": guide["pam_coordinates_1b"],
                "cleavage_boundaries": "; ".join(f"after base {value}" for value in cuts),
                "GC_percent": guide["gc_percent"],
                "quality_warnings": " | ".join(guide["quality_warnings"]) or "none",
                "annotation_context": " | ".join(
                    f"{item['label']} ({item['functional_class']})"
                    for item in guide["annotation_context"]
                )
                or "unavailable",
                "on_target_score": "not calculated",
                "off_target_hits": (summary.get(guide["candidate_id"]) or {}).get("hit_count", "not run"),
                "highest_off_target_risk": (summary.get(guide["candidate_id"]) or {}).get("highest_risk", "not run"),
                "compatibility": guide["compatibility"],
            }
        )
    return rows


def guide_csv(envelope: ResultEnvelope) -> str:
    rows = guide_rows(envelope)
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=list(rows[0]) if rows else ["candidate_id"])
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def off_target_csv(envelope: ResultEnvelope) -> str:
    rows = []
    for hit in envelope.results.get("off_targets") or []:
        row = dict(hit)
        row["mismatch_positions_guide_1b"] = ",".join(
            str(value) for value in row["mismatch_positions_guide_1b"]
        )
        row["annotation_context"] = json.dumps(row["annotation_context"], sort_keys=True)
        rows.append(row)
    output = io.StringIO()
    fields = list(rows[0]) if rows else ["guide_id"]
    writer = csv.DictWriter(output, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def guide_fasta(envelope: ResultEnvelope) -> str:
    lines: list[str] = []
    for guide in envelope.results["guides"]:
        label = (
            f"rank_{guide['rank']}|{guide['candidate_id']}|{guide['effector']}|"
            f"strand_{guide['strand']}|target_{guide['target_coordinates_1b']}|PAM_{guide['pam_sequence']}"
        )
        lines.extend((f">{label}|DNA_spacer", str(guide["guide_dna"])))
    return "\n".join(lines) + ("\n" if lines else "")


def envelope_json(envelope: ResultEnvelope) -> str:
    return json.dumps(envelope.to_dict(), indent=2, sort_keys=True) + "\n"


def guide_features(envelope: ResultEnvelope, *, selected_ids: Iterable[str] | None = None) -> list[dict[str, Any]]:
    selected = {str(value) for value in selected_ids} if selected_ids is not None else None
    features: list[dict[str, Any]] = []
    for guide in envelope.results["guides"]:
        if selected is not None and str(guide["candidate_id"]) not in selected:
            continue
        start = int(guide["target_start_0b"])
        end = int(guide["target_end_0b"])
        strand = 1 if guide["strand"] == "+" else -1
        features.append(
            {
                "feature_id": guide["candidate_id"],
                "label": f"{guide['effector']} guide {guide['rank']}",
                "type": "misc_feature",
                "category": "user-defined",
                "color": "#0065BD",
                "start": start,
                "end": end,
                "strand": strand,
                "parts": [{"start":a,"end":b,"strand":strand} for a,b in (list(guide.get("target_parts_0b") or [(start,end)]) if strand==1 else list(reversed(guide.get("target_parts_0b") or [(start,end)])))],
                "qualifiers": {
                    "label": [f"{guide['effector']} guide {guide['rank']}"],
                    "note": [
                        f"PAM site {guide['pam_sequence']} at {guide['pam_coordinates_1b']}; computational candidate only"
                    ],
                    "cloneone_candidate": [guide["candidate_id"]],
                },
                "source": "CloneOne CRISPR computational candidate",
            }
        )
    return features


def _cell_text(value: Any) -> str:
    """A value no cell can hold, as text a person and a parser can both read.

    Several of these sheets carry sequences of coordinates, labels or
    limitations. Python's own repr for them used to end up in the cells, which
    put ('non-target strand', 'target strand') next to ["NGG"] for the same
    kind of value, and quoted strings in a way no spreadsheet or script reads
    back. JSON gives both one form. Anything JSON has no form for keeps its
    repr, which is better than failing to export at all.
    """

    try:
        return json.dumps(value)
    except TypeError:
        return str(value)


def _write_sheet(workbook, name: str, rows: list[dict[str, Any]]) -> None:
    """One sheet of records: a header row, the values under it, nothing else.

    The columns are every key the records use, in the order they first appear,
    so a row that carries one extra field does not lose it and the common
    fields stay where a reader expects them. A record with no value for a
    column leaves that cell empty rather than writing the word None.
    """

    worksheet = workbook.add_worksheet(name)
    worksheet.freeze_panes(1, 0)
    columns = list(dict.fromkeys(key for row in rows for key in row))
    if not columns:
        # Nothing was found, so the sheet says so by being empty: a header of
        # invented column names would suggest the search returned a shape.
        return
    for index, column in enumerate(columns):
        worksheet.write(0, index, column)
    for offset, row in enumerate(rows, start=1):
        for index, column in enumerate(columns):
            value = row.get(column)
            if value is None:
                continue
            try:
                worksheet.write(offset, index, value)
            except TypeError:
                worksheet.write(offset, index, _cell_text(value))
    worksheet.autofilter(0, 0, max(1, len(rows)), len(columns) - 1)
    worksheet.set_column(0, len(columns) - 1, 22)


def build_crispr_workbook(envelope: ResultEnvelope, document: SequenceDocument) -> bytes:
    output = io.BytesIO()
    rule = envelope.results["rule"]
    input_rows = [
        {"Field": "Sequence name", "Value": document.name},
        {"Field": "Sequence length", "Value": document.length},
        {"Field": "Source filename", "Value": document.source.filename},
        {"Field": "Source format", "Value": document.source.format},
        {"Field": "Source SHA-256", "Value": document.source.sha256},
        {"Field": "Target coordinates", "Value": envelope.results["target_region_coordinates_1b"]},
        {"Field": "Internal coordinate system", "Value": "0-based half-open"},
        {"Field": "Displayed coordinate system", "Value": "1-based inclusive"},
    ]
    # Lists, tuples and dicts are left as they are: _write_sheet is the one
    # place that decides how a value no cell can hold is written.
    rule_rows = [
        {"Field": key, "Value": value} for key, value in rule.items() if key != "references"
    ]
    method_rows = [
        {
            "Evidence kind": evidence.kind.value,
            "Statement": evidence.statement,
            "Method": evidence.method,
            "Limitations": evidence.limitations,
        }
        for evidence in envelope.evidence
    ]
    reference_rows = [reference.to_dict() for reference in envelope.references]
    warning_rows = [{"Warning or limitation": warning} for warning in envelope.warnings]
    sheets = {
        "Input": input_rows,
        "Effector Rule": rule_rows,
        "Guides": guide_rows(envelope),
        "Off-targets": envelope.results.get("off_targets") or [],
        "Methods": method_rows,
        "References": reference_rows,
        "Warnings": warning_rows,
    }
    workbook = xlsxwriter.Workbook(output, {"in_memory": True})
    for sheet_name, rows in sheets.items():
        _write_sheet(workbook, sheet_name, rows)
    workbook.close()
    return output.getvalue()
