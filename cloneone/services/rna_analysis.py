"""Domain-aware RNA sequence analysis for CloneOne.

The service is deliberately conservative. It prioritizes imported sequence
annotations and uses only small transparent motif/length checks for a handful of
well-known RNA classes. It does not bundle Rfam, tRNA databases, reference
transcripts, or vector sequences. Optional ViennaRNA support is detected at
runtime and remains non-essential to the public application.
"""

from __future__ import annotations

import csv
import io
import math
from dataclasses import dataclass
from typing import Any

from cloneone import __version__
from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)

PROKARYOTIC_DOMAIN = "Prokaryotic Analysis"
EUKARYOTIC_DOMAIN = "Eukaryotic Analysis"
RNA_DOMAINS = (PROKARYOTIC_DOMAIN, EUKARYOTIC_DOMAIN)

RNA_REFERENCES = (
    ReferenceRecord(
        source_id="ncbi_pgap_rna",
        title="NCBI Prokaryotic Genome Annotation Process — non-coding RNA",
        citation="NCBI RefSeq Prokaryotic Genome Annotation Pipeline",
        url="https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/process/",
    ),
    ReferenceRecord(
        source_id="trnascan_se_2",
        title="tRNAscan-SE 2.0: improved detection and functional classification of transfer RNA genes",
        citation="Chan PP et al. Nucleic Acids Research 49:9077-9096 (2021)",
        doi="10.1093/nar/gkab688",
        url="https://academic.oup.com/nar/article/49/16/9077/6355886",
    ),
    ReferenceRecord(
        source_id="viennarna_rnafold",
        title="ViennaRNA RNAfold documentation",
        citation="ViennaRNA Package",
        url="https://www.tbi.univie.ac.at/RNA/ViennaRNA/doc/html/tutorial/RNAfold.html",
    ),
    ReferenceRecord(
        source_id="rfam",
        title="Rfam RNA family database",
        citation="Rfam consortium",
        url="https://rfam.org/",
    ),
)

EUKARYOTIC_RRNA_REFERENCE = ReferenceRecord(
    source_id="coria_2025_18s",
    title="The integrated stress response regulates 18S nonfunctional rRNA decay",
    citation="Coria AR et al. Molecular Cell 85 (2025)",
    url="https://www.cell.com/molecular-cell/fulltext/S1097-2765(25)00047-4",
)

# Short diagnostic motifs are algorithm rules, not bundled biological records.
# They are intentionally insufficient on their own for a high-confidence call.
_PROK_16S_HEAD = "AGAGTTTGATCCTGGCTCAG"
_EUK_18S_HEAD = "TACCTGGTTGATCCTGCCAG"


@dataclass(frozen=True)
class RnaCall:
    rna_class: str
    subtype: str
    confidence: str
    basis: str
    evidence_kind: EvidenceKind
    structural_rna_likely: bool = True


def _rna_string(sequence: str) -> str:
    return str(sequence or "").upper().replace("T", "U")


def _dna_string(sequence: str) -> str:
    return str(sequence or "").upper().replace("U", "T")


def _qualifier_values(feature: dict[str, Any], key: str) -> list[str]:
    values = (feature.get("qualifiers") or {}).get(key)
    if values is None:
        return []
    if not isinstance(values, (list, tuple)):
        values = [values]
    return [str(value).strip() for value in values if str(value).strip()]


def _feature_text(feature: dict[str, Any]) -> str:
    pieces = [str(feature.get("type") or ""), str(feature.get("label") or "")]
    qualifiers = feature.get("qualifiers") or {}
    for key in ("product", "gene", "note", "ncRNA_class", "standard_name", "label"):
        pieces.extend(_qualifier_values(feature, key))
    pieces.append(str(qualifiers))
    return " ".join(pieces).casefold()


def _document_text(document: SequenceDocument) -> str:
    return " ".join(
        [
            document.name,
            document.description,
            str(document.annotations),
            str(document.dbxrefs),
            *(str(_feature_text(feature)) for feature in document.features),
        ]
    ).casefold()


def _call_from_text(text: str, domain: str) -> RnaCall | None:
    """Resolve a family from explicit imported annotation/metadata text."""
    normalized = text.casefold()

    if "trna" in normalized or "transfer rna" in normalized:
        return RnaCall("tRNA", "tRNA", "High", "Imported annotation/metadata identifies tRNA", EvidenceKind.DATABASE_ANNOTATION)

    if "tmrna" in normalized or "transfer-messenger" in normalized:
        return RnaCall("tmRNA", "tmRNA", "High", "Imported annotation/metadata identifies tmRNA", EvidenceKind.DATABASE_ANNOTATION)

    if "riboswitch" in normalized:
        return RnaCall("Regulatory RNA", "riboswitch", "High", "Imported annotation/metadata identifies a riboswitch", EvidenceKind.DATABASE_ANNOTATION)
    if "ribozyme" in normalized:
        return RnaCall("Ribozyme", "ribozyme", "High", "Imported annotation/metadata identifies a ribozyme", EvidenceKind.DATABASE_ANNOTATION)

    if "snrna" in normalized or "small nuclear rna" in normalized:
        for subtype in ("u1", "u2", "u4atac", "u4", "u5", "u6atac", "u6", "u11", "u12"):
            if subtype in normalized:
                return RnaCall("snRNA", subtype.upper(), "High", f"Imported annotation/metadata identifies {subtype.upper()} snRNA", EvidenceKind.DATABASE_ANNOTATION)
        return RnaCall("snRNA", "snRNA", "High", "Imported annotation/metadata identifies snRNA", EvidenceKind.DATABASE_ANNOTATION)

    if "snorna" in normalized or "small nucleolar rna" in normalized:
        subtype = "snoRNA"
        if "h/aca" in normalized or "haca" in normalized:
            subtype = "H/ACA box snoRNA"
        elif "c/d" in normalized or "c-d" in normalized:
            subtype = "C/D box snoRNA"
        return RnaCall("snoRNA", subtype, "High", "Imported annotation/metadata identifies snoRNA", EvidenceKind.DATABASE_ANNOTATION)

    if "mirna" in normalized or "micro rna" in normalized or "microrna" in normalized:
        return RnaCall("miRNA", "miRNA / precursor", "High", "Imported annotation/metadata identifies miRNA", EvidenceKind.DATABASE_ANNOTATION)
    if "lncrna" in normalized or "long noncoding rna" in normalized or "long non-coding rna" in normalized:
        return RnaCall("lncRNA", "lncRNA", "High", "Imported annotation/metadata identifies lncRNA", EvidenceKind.DATABASE_ANNOTATION)

    rna_words = ("rrna", "ribosomal rna", "ribosomal_rna")
    if any(word in normalized for word in rna_words):
        if domain == PROKARYOTIC_DOMAIN:
            for token, subtype in (("16s", "16S / SSU rRNA"), ("23s", "23S / LSU rRNA"), ("5s", "5S rRNA")):
                if token in normalized:
                    return RnaCall("rRNA", subtype, "High", f"Imported annotation/metadata identifies {subtype}", EvidenceKind.DATABASE_ANNOTATION)
            return RnaCall("rRNA", "prokaryotic rRNA", "High", "Imported annotation/metadata identifies rRNA", EvidenceKind.DATABASE_ANNOTATION)
        for token, subtype in (
            ("18s", "18S / SSU rRNA"),
            ("5.8s", "5.8S rRNA"),
            ("28s", "28S / LSU rRNA"),
            ("5s", "5S rRNA"),
        ):
            if token in normalized:
                return RnaCall("rRNA", subtype, "High", f"Imported annotation/metadata identifies {subtype}", EvidenceKind.DATABASE_ANNOTATION)
        if "mitochond" in normalized:
            return RnaCall("rRNA", "mitochondrial rRNA", "High", "Imported annotation/metadata identifies mitochondrial rRNA", EvidenceKind.DATABASE_ANNOTATION)
        return RnaCall("rRNA", "eukaryotic rRNA", "High", "Imported annotation/metadata identifies rRNA", EvidenceKind.DATABASE_ANNOTATION)

    if "ncrna" in normalized or "non-coding rna" in normalized or "noncoding rna" in normalized or "misc_rna" in normalized:
        return RnaCall("Other ncRNA", "non-protein-coding RNA", "Moderate", "Imported annotation/metadata identifies non-coding RNA without a resolved family", EvidenceKind.DATABASE_ANNOTATION)
    return None


def _annotation_call(document: SequenceDocument, domain: str) -> tuple[RnaCall | None, list[dict[str, Any]]]:
    relevant: list[dict[str, Any]] = []
    for index, feature in enumerate(document.features):
        text = _feature_text(feature)
        call = _call_from_text(text, domain)
        if call is None:
            continue
        relevant.append(
            {
                "index": index + 1,
                "type": str(feature.get("type") or ""),
                "label": str(feature.get("label") or ""),
                "start": feature.get("start"),
                "end": feature.get("end"),
                "strand": feature.get("strand"),
                "classification": call.subtype,
            }
        )
    if relevant:
        # Prefer the first explicit feature because user-selected records often
        # contain one primary RNA feature plus nearby processing annotations.
        primary_text = _feature_text(document.features[relevant[0]["index"] - 1])
        return _call_from_text(primary_text, domain), relevant
    return _call_from_text(_document_text(document), domain), relevant


def _raw_sequence_call(document: SequenceDocument, domain: str) -> RnaCall | None:
    dna = _dna_string(document.sequence)
    length = len(dna)
    first_100 = dna[:100]

    if domain == PROKARYOTIC_DOMAIN:
        if 1200 <= length <= 1800 and _PROK_16S_HEAD in first_100:
            return RnaCall(
                "rRNA",
                "16S / SSU rRNA candidate",
                "Moderate",
                "Length plus a short bacterial-16S-compatible 5′ motif",
                EvidenceKind.MOTIF_PREDICTION,
            )
        if document.molecule_type is MoleculeType.RNA and 2500 <= length <= 3500:
            return RnaCall("rRNA", "23S / LSU rRNA candidate", "Low", "RNA molecule with LSU-rRNA-compatible length; family model validation recommended", EvidenceKind.MOTIF_PREDICTION)
        if document.molecule_type is MoleculeType.RNA and 90 <= length <= 150:
            return RnaCall("Small RNA", "5S/tRNA/small-RNA candidate", "Low", "Short RNA length is compatible with several prokaryotic RNA families; tRNAscan-SE/Rfam validation recommended", EvidenceKind.MOTIF_PREDICTION)
    else:
        if 1600 <= length <= 2300 and _EUK_18S_HEAD in first_100:
            return RnaCall(
                "rRNA",
                "18S / SSU rRNA candidate",
                "Moderate",
                "Length plus a short eukaryotic-18S-compatible 5′ motif",
                EvidenceKind.MOTIF_PREDICTION,
            )
        if document.molecule_type is MoleculeType.RNA and 3500 <= length <= 6000:
            return RnaCall("rRNA", "28S / LSU rRNA candidate", "Low", "RNA molecule with LSU-rRNA-compatible length; family model validation recommended", EvidenceKind.MOTIF_PREDICTION)
        if document.molecule_type is MoleculeType.RNA and 130 <= length <= 190:
            return RnaCall("Small RNA", "5.8S/small-RNA candidate", "Low", "Short RNA length overlaps 5.8S and other RNA families; family model validation recommended", EvidenceKind.MOTIF_PREDICTION)
        if document.molecule_type is MoleculeType.RNA and 90 <= length < 130:
            return RnaCall("Small RNA", "5S/tRNA/snRNA candidate", "Low", "Short RNA length overlaps several eukaryotic RNA families; specialized validation recommended", EvidenceKind.MOTIF_PREDICTION)
    return None


def _opposite_domain_signature(document: SequenceDocument, domain: str) -> str | None:
    dna = _dna_string(document.sequence)
    first_100 = dna[:100]
    if domain == PROKARYOTIC_DOMAIN and 1600 <= len(dna) <= 2300 and _EUK_18S_HEAD in first_100:
        return EUKARYOTIC_DOMAIN
    if domain == EUKARYOTIC_DOMAIN and 1200 <= len(dna) <= 1800 and _PROK_16S_HEAD in first_100:
        return PROKARYOTIC_DOMAIN
    return None


def _sequence_properties(document: SequenceDocument) -> dict[str, Any]:
    rna = _rna_string(document.sequence)
    canonical = [base for base in rna if base in "ACGU"]
    length = len(rna)
    canonical_length = len(canonical)
    gc = 0.0 if not canonical else 100.0 * (canonical.count("G") + canonical.count("C")) / canonical_length
    counts = {base: canonical.count(base) for base in "ACGU"}
    entropy = 0.0
    if canonical_length:
        for count in counts.values():
            if count:
                p = count / canonical_length
                entropy -= p * math.log2(p)
    return {
        "length_nt": length,
        "gc_percent": round(gc, 3),
        "canonical_fraction": round(canonical_length / length, 4) if length else 0.0,
        "composition": counts,
        "shannon_entropy_bits": round(entropy, 4),
        "input_molecule": document.molecule_type.value,
    }


def _expression_context(domain: str, call: RnaCall) -> dict[str, Any]:
    subtype = call.subtype.casefold()
    rna_class = call.rna_class.casefold()
    if domain == PROKARYOTIC_DOMAIN:
        if "16s" in subtype or "23s" in subtype or call.rna_class == "rRNA":
            return {
                "route": "RNA Expression Cloning",
                "transcription_context": "Bacterial RNAP/rrn context for native-like rRNA; T7 may be appropriate for transcript-production objectives",
                "processing_note": "Functional ribosome-related expression may require precursor processing, modification, folding and ribosomal assembly context.",
                "sequence_optimization": "Do not codon-optimize structural rRNA.",
            }
        if call.rna_class == "tRNA":
            return {
                "route": "RNA Expression Cloning",
                "transcription_context": "Native bacterial/archaeal tRNA transcription and processing context",
                "processing_note": "Preserve tRNA identity, processing and structural elements; specialized tRNA validation is recommended.",
                "sequence_optimization": "Do not codon-optimize tRNA.",
            }
        return {
            "route": "RNA Expression Cloning",
            "transcription_context": "Host- and RNA-class-specific bacterial transcription context",
            "processing_note": "Determine whether the objective is transcript production or functional cellular RNA.",
            "sequence_optimization": "Preserve functional RNA sequence by default.",
        }

    if any(token in subtype for token in ("18s", "5.8s", "28s")):
        system = "RNA polymerase I / pre-rRNA processing context"
    elif "5s" in subtype or call.rna_class == "tRNA" or subtype in {"u6", "u6atac"}:
        system = "RNA polymerase III-aware context"
    elif call.rna_class in {"snRNA", "lncRNA", "miRNA"}:
        system = "RNA polymerase II-aware context unless subtype-specific biology indicates otherwise"
    elif call.rna_class == "snoRNA":
        system = "snoRNA host-gene/processing context; architecture is family dependent"
    else:
        system = "Host- and RNA-class-specific eukaryotic transcription context"
    return {
        "route": "RNA Expression Cloning",
        "transcription_context": system,
        "processing_note": "Functional expression may depend on processing, localization, RNA modification and RNP assembly.",
        "sequence_optimization": "Preserve functional RNA sequence by default; do not use CDS codon optimization.",
    }


def classify_rna_sequence(document: SequenceDocument, *, domain: str) -> ResultEnvelope:
    if domain not in RNA_DOMAINS:
        raise ValueError(f"Unknown RNA analysis domain: {domain}")
    if not isinstance(document, SequenceDocument):
        raise TypeError("RNA Sequence Analysis requires a SequenceDocument.")
    if document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}:
        raise ValueError("RNA Sequence Analysis accepts nucleotide DNA or RNA input.")
    if not document.is_valid or not document.sequence:
        raise ValueError("Resolve the nucleotide input validation errors before RNA analysis.")

    annotation_call, annotations = _annotation_call(document, domain)
    raw_call = _raw_sequence_call(document, domain)
    call = annotation_call or raw_call
    if call is None:
        if document.molecule_type is MoleculeType.RNA:
            call = RnaCall(
                "RNA-like / uncertain",
                "unresolved RNA biotype",
                "Low",
                "The input uses an RNA alphabet, but no supported family could be resolved without specialized family models/annotation",
                EvidenceKind.DIRECT_CALCULATION,
                structural_rna_likely=False,
            )
        else:
            call = RnaCall(
                "Uncertain",
                "no supported RNA-family call",
                "Low",
                "No imported RNA annotation or supported transparent RNA-family signature was found",
                EvidenceKind.DIRECT_CALCULATION,
                structural_rna_likely=False,
            )

    opposite = _opposite_domain_signature(document, domain)
    warnings: list[str] = []
    if opposite:
        warnings.append(
            f"Sequence characteristics are more compatible with {opposite}. Consider opening that section's RNA Sequence Analysis tool."
        )
    if call.confidence in {"Low", "Moderate"} and annotation_call is None:
        warnings.append(
            "Raw-sequence classification is intentionally conservative. Validate family identity with curated annotation or specialized Rfam/Infernal/tRNAscan-SE analysis before experimental use."
        )
    if document.molecule_type is MoleculeType.DNA and call.rna_class not in {"Uncertain"}:
        warnings.append(
            "The input is DNA sequence encoding or containing an RNA feature; CloneOne reports the RNA biotype separately from the input molecule type."
        )

    evidence = [
        EvidenceRecord(
            kind=call.evidence_kind,
            statement=f"RNA classification: {call.rna_class} — {call.subtype} ({call.confidence} confidence).",
            method=call.basis,
            source_id="ncbi_pgap_rna" if call.evidence_kind is EvidenceKind.DATABASE_ANNOTATION else "cloneone_transparent_rna_rules",
            limitations=(
                "This public build does not bundle Rfam covariance models or tRNAscan-SE databases. "
                "Motif/length rules are screening evidence, not family-model confirmation."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement="RNA sequence composition and length were calculated directly from the supplied sequence.",
            method="CloneOne nucleotide composition calculation",
            limitations="Composition does not establish RNA family or function.",
        ),
    ]
    references = list(RNA_REFERENCES)
    if domain == EUKARYOTIC_DOMAIN:
        references.append(EUKARYOTIC_RRNA_REFERENCE)

    return ResultEnvelope(
        tool_id=("prokaryotic_rna_sequence_analysis" if domain == PROKARYOTIC_DOMAIN else "eukaryotic_rna_sequence_analysis"),
        method_version=__version__,
        input_ids=[document.record_id],
        settings={"domain": domain},
        results={
            "domain": domain,
            "classification": {
                "rna_class": call.rna_class,
                "subtype": call.subtype,
                "confidence": call.confidence,
                "basis": call.basis,
                "structural_rna_likely": call.structural_rna_likely,
            },
            "sequence_properties": _sequence_properties(document),
            "recognized_annotations": annotations,
            "expression_context": _expression_context(domain, call),
            "suggested_domain": opposite or domain,
            "structure": {
                "status": "not_run",
                "method": "Optional local ViennaRNA/RNAfold adapter",
            },
        },
        warnings=warnings,
        evidence=evidence,
        references=references,
        export_targets=["CSV"],
        handoff_targets=["RNA Expression Cloning"],
    )


def lightweight_rna_detection(
    document: SequenceDocument,
    *,
    domain: str | None = None,
) -> dict[str, Any]:
    """Small guardrail used by CDS-oriented tools before they process input."""
    if not isinstance(document, SequenceDocument) or not document.sequence:
        return {
            "is_rna_like": False,
            "structural_rna_likely": False,
            "rna_class": "",
            "subtype": "",
            "confidence": "Low",
            "reason": "No sequence",
            "suggested_domain": domain or PROKARYOTIC_DOMAIN,
        }
    domains = (domain,) if domain in RNA_DOMAINS else RNA_DOMAINS
    calls: list[tuple[str, RnaCall]] = []
    for candidate_domain in domains:
        annotation_call, _ = _annotation_call(document, candidate_domain)
        call = annotation_call or _raw_sequence_call(document, candidate_domain)
        if call:
            calls.append((candidate_domain, call))
    if calls:
        # High annotation evidence outranks transparent motif screens.
        rank = {"High": 3, "Moderate": 2, "Low": 1}
        candidate_domain, call = max(calls, key=lambda item: rank.get(item[1].confidence, 0))
        return {
            "is_rna_like": True,
            "structural_rna_likely": call.structural_rna_likely,
            "rna_class": call.rna_class,
            "subtype": call.subtype,
            "confidence": call.confidence,
            "reason": call.basis,
            "suggested_domain": candidate_domain,
        }
    if document.molecule_type is MoleculeType.RNA:
        return {
            "is_rna_like": True,
            "structural_rna_likely": False,
            "rna_class": "RNA",
            "subtype": "unresolved RNA biotype",
            "confidence": "High molecule-type / unresolved biotype",
            "reason": "The input uses an RNA alphabet (U rather than T).",
            "suggested_domain": domain or PROKARYOTIC_DOMAIN,
        }
    return {
        "is_rna_like": False,
        "structural_rna_likely": False,
        "rna_class": "",
        "subtype": "",
        "confidence": "Low",
        "reason": "No supported RNA evidence detected",
        "suggested_domain": domain or PROKARYOTIC_DOMAIN,
    }


def viennarna_available() -> bool:
    try:
        import RNA  # type: ignore  # noqa: F401
    except Exception:
        return False
    return True


def predict_secondary_structure(document: SequenceDocument) -> dict[str, Any]:
    """Run optional local ViennaRNA calculations without making it a hard dependency."""
    if document.length > 10_000:
        raise ValueError("Optional whole-sequence RNA folding is limited to 10,000 nt in CloneOne.")
    try:
        import RNA  # type: ignore
    except Exception as exc:  # noqa: BLE001
        raise RuntimeError(
            "ViennaRNA is not installed in this CloneOne environment. RNA family classification remains available without it."
        ) from exc
    sequence = _rna_string(document.sequence)
    fold = RNA.fold_compound(sequence)
    mfe_structure, mfe = fold.mfe()
    fold.exp_params_rescale(mfe)
    _, ensemble_free_energy = fold.pf()
    centroid_structure, centroid_distance = fold.centroid()
    return {
        "status": "calculated",
        "method": "ViennaRNA fold_compound: MFE + partition function + centroid",
        "mfe_structure": str(mfe_structure),
        "mfe_kcal_mol": round(float(mfe), 4),
        "ensemble_free_energy_kcal_mol": round(float(ensemble_free_energy), 4),
        "centroid_structure": str(centroid_structure),
        "centroid_distance": round(float(centroid_distance), 4),
        "ensemble_diversity": round(float(fold.mean_bp_distance()), 4),
        "limitations": "Computational secondary-structure prediction is not experimental structural validation.",
    }


def rna_analysis_csv(document: SequenceDocument, envelope: ResultEnvelope) -> str:
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["CloneOne RNA Sequence Analysis", __version__])
    writer.writerow(["Sequence name", document.name])
    writer.writerow(["Input molecule", document.molecule_type.value])
    writer.writerow(["Length (nt)", document.length])
    classification = envelope.results.get("classification", {})
    for key, label in (
        ("rna_class", "RNA class"),
        ("subtype", "RNA subtype"),
        ("confidence", "Classification confidence"),
        ("basis", "Classification basis"),
    ):
        writer.writerow([label, classification.get(key, "")])
    props = envelope.results.get("sequence_properties", {})
    writer.writerow(["GC (%)", props.get("gc_percent", "")])
    writer.writerow(["Canonical nucleotide fraction", props.get("canonical_fraction", "")])
    writer.writerow(["Shannon entropy (bits)", props.get("shannon_entropy_bits", "")])
    expression = envelope.results.get("expression_context", {})
    writer.writerow(["Expression route", expression.get("route", "")])
    writer.writerow(["Transcription context", expression.get("transcription_context", "")])
    writer.writerow(["Processing note", expression.get("processing_note", "")])
    writer.writerow(["Sequence optimization", expression.get("sequence_optimization", "")])
    for warning in envelope.warnings:
        writer.writerow(["Warning", warning])
    return output.getvalue()
