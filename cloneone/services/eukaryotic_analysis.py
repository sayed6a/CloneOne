"""Deterministic, annotation-aware eukaryotic analysis services.

The module deliberately avoids bundled biological-part or vector sequences.
Imported annotations are kept distinct from short motif screens, and motif
matches are never presented as experimentally verified features.
"""

from __future__ import annotations

import copy
import csv
import hashlib
import io
import math
import re
from bisect import bisect_left, bisect_right
from collections.abc import Iterable
from difflib import SequenceMatcher
from itertools import pairwise
from typing import Any
from urllib.parse import quote

from Bio.Data import CodonTable
from Bio.Seq import Seq
from PIL import Image, ImageDraw, ImageFont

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
    "Genomic DNA + transcript/cDNA",
    "Annotated genomic DNA",
    "Unannotated genomic DNA",
    "Annotated protein (GenPept/.gp)",
)

ANNOTATED_PROTEIN_INPUT_TYPE = "Annotated protein (GenPept/.gp)"
TRANSCRIPT_ALIGNMENT_INPUT_TYPE = "Genomic DNA + transcript/cDNA"
ANNOTATION_UPLOAD_EXTENSIONS = ("gff", "gff3", "gtf", "bed", "genepred")
RAW_SPLICE_MAX_SEQUENCE_NT = 250_000
RAW_SPLICE_MAX_MODELS = 25
RAW_SPLICE_MAX_INTRONS = 4
RAW_SPLICE_MIN_INTRON_NT = 20
RAW_SPLICE_MAX_INTRON_NT = 100_000
RAW_SPLICE_MIN_PEPTIDE_AA = 20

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
    ReferenceRecord(
        source_id="insdc_feature_table",
        title="DDBJ/ENA/GenBank Feature Table Definition",
        citation="International Nucleotide Sequence Database Collaboration",
        url="https://www.insdc.org/submitting-standards/feature-table/",
    ),
    ReferenceRecord(
        source_id="augustus_2006",
        title="AUGUSTUS: ab initio prediction of alternative transcripts",
        citation="Stanke M et al. Nucleic Acids Research 34:W435-W439 (2006)",
        doi="10.1093/nar/gkl200",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC1538822/",
    ),
    ReferenceRecord(
        source_id="uniprot_sequence_annotation",
        title="UniProt sequence annotation (features)",
        citation="UniProt Consortium",
        url="https://www.uniprot.org/help/sequence_annotation",
    ),
    ReferenceRecord(
        source_id="ucsc_blat_spec",
        title="UCSC BLAT user guide",
        citation="UCSC Genome Browser",
        url="https://genome.ucsc.edu/goldenpath/help/blatSpec.html",
    ),
    ReferenceRecord(
        source_id="ucsc_rest_api",
        title="UCSC Genome Browser REST API",
        citation="UCSC Genome Browser",
        url="https://genome.ucsc.edu/goldenpath/help/api.html",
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
        "sig_peptide",
        "signal_peptide",
        "transit_peptide",
        "propeptide",
        "pro_peptide",
        "mat_peptide",
        "mature_peptide",
        "chain",
        "peptide",
        "modified_residue",
        "mod_res",
        "glycosylation",
        "lipidation",
        "cross_link",
        "disulfide_bond",
        "bond",
        "site",
        "region",
    }
)
_PROCESSING_FEATURES: dict[str, tuple[str, str]] = {
    "sig_peptide": (
        "Signal peptide",
        "May define an N-terminal segment removed during maturation; cleavage must be imported or experimentally validated.",
    ),
    "signal_peptide": (
        "Signal peptide",
        "May define an N-terminal segment removed during maturation; cleavage must be imported or experimentally validated.",
    ),
    "transit_peptide": (
        "Transit peptide",
        "May define an organelle-targeting segment removed from the mature product.",
    ),
    "propeptide": (
        "Propeptide",
        "Defines an annotated precursor segment removed or processed to form a mature product.",
    ),
    "pro_peptide": (
        "Propeptide",
        "Defines an annotated precursor segment removed or processed to form a mature product.",
    ),
    "mat_peptide": (
        "Mature peptide product",
        "Defines an annotated mature peptide region after processing.",
    ),
    "mature_peptide": (
        "Mature peptide product",
        "Defines an annotated mature peptide region after processing.",
    ),
    "chain": (
        "Mature protein chain",
        "Defines an annotated retained protein-chain region.",
    ),
    "peptide": (
        "Mature peptide product",
        "Defines an annotated peptide product region.",
    ),
    "modified_residue": (
        "Modified residue",
        "Changes the chemical state of an annotated residue, not the primary amino-acid sequence.",
    ),
    "mod_res": (
        "Modified residue",
        "Changes the chemical state of an annotated residue, not the primary amino-acid sequence.",
    ),
    "glycosylation": (
        "Glycosylation site",
        "Adds an annotated glycan without changing the primary amino-acid sequence.",
    ),
    "lipidation": (
        "Lipidation site",
        "Adds an annotated lipid without changing the primary amino-acid sequence.",
    ),
    "cross_link": (
        "Cross-link",
        "Changes covalent connectivity without changing the primary amino-acid sequence.",
    ),
    "disulfide_bond": (
        "Disulfide bond",
        "Changes covalent connectivity without changing the primary amino-acid sequence.",
    ),
    "bond": (
        "Annotated bond",
        "Changes or records connectivity without defining a different primary sequence.",
    ),
    "site": (
        "Annotated protein site",
        "Records a site-level annotation; its specific effect depends on the imported qualifier.",
    ),
}
_MATURE_PRODUCT_TYPES = frozenset({"mat_peptide", "mature_peptide", "chain", "peptide"})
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


def _qualifier_text(feature: dict[str, Any], *keys: str) -> str:
    qualifiers = feature.get("qualifiers") or {}
    for key in keys:
        values = qualifiers.get(key)
        if values is None:
            continue
        if not isinstance(values, (list, tuple)):
            values = [values]
        cleaned = [str(value).strip() for value in values if str(value).strip()]
        if cleaned:
            return "; ".join(cleaned)
    return ""


def _ordered_feature_parts(
    feature: dict[str, Any],
    sequence_length: int,
) -> list[dict[str, Any]]:
    raw_parts = feature.get("parts") or [
        {
            "start": feature.get("start", 0),
            "end": feature.get("end", sequence_length),
            "strand": feature.get("strand"),
        }
    ]
    strand = -1 if feature.get("strand") in {-1, "-1"} else 1
    parts: list[dict[str, Any]] = []
    for raw_part in raw_parts:
        bounds = _feature_bounds(raw_part, sequence_length)
        if bounds is None:
            continue
        start, end = bounds
        part_strand = raw_part.get("strand", feature.get("strand"))
        parts.append(
            {
                "start": start,
                "end": end,
                "strand": -1 if part_strand in {-1, "-1"} else strand,
            }
        )
    return parts


def _feature_sequence(document: SequenceDocument, feature: dict[str, Any]) -> str:
    chunks: list[str] = []
    for part in _ordered_feature_parts(feature, document.length):
        start, end = part["start"], part["end"]
        chunk = document.sequence[start:end].replace("U", "T")
        strand = part.get("strand", feature.get("strand"))
        if strand in {-1, "-1"}:
            chunk = str(Seq(chunk).reverse_complement())
        chunks.append(chunk)
    return "".join(chunks)


def _oriented_interval_sequence(
    document: SequenceDocument,
    start: int,
    end: int,
    strand: int,
) -> str:
    sequence = document.sequence[start:end].replace("U", "T")
    return str(Seq(sequence).reverse_complement()) if strand == -1 else sequence


def _splice_components(
    document: SequenceDocument,
    parts: list[dict[str, Any]],
    *,
    model_id: str,
    model_label: str,
    component_role: str,
    evidence: str,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    exons: list[dict[str, Any]] = []
    introns: list[dict[str, Any]] = []
    if not parts:
        return exons, introns
    strand = -1 if parts[0].get("strand") == -1 else 1
    for ordinal, part in enumerate(parts, start=1):
        start, end = int(part["start"]), int(part["end"])
        exons.append(
            {
                "model_id": model_id,
                "model_label": model_label,
                "component": "Exon",
                "ordinal": ordinal,
                "role": component_role,
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
                "strand": strand,
                "length_nt": end - start,
                "evidence": evidence,
            }
        )
    for ordinal, (left_part, right_part) in enumerate(pairwise(parts), start=1):
        if strand == -1:
            start, end = int(right_part["end"]), int(left_part["start"])
        else:
            start, end = int(left_part["end"]), int(right_part["start"])
        if end <= start:
            continue
        intron_sequence = _oriented_interval_sequence(document, start, end, strand)
        donor = intron_sequence[:2]
        acceptor = intron_sequence[-2:]
        splice_class = {
            ("GT", "AG"): "Canonical GT-AG",
            ("GC", "AG"): "Non-canonical GC-AG",
            ("AT", "AC"): "Minor-spliceosome-like AT-AC",
        }.get((donor, acceptor), "Other/annotation-defined junction")
        introns.append(
            {
                "model_id": model_id,
                "model_label": model_label,
                "component": "Intron",
                "ordinal": ordinal,
                "role": "Intervening genomic region between adjacent model exons",
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
                "strand": strand,
                "length_nt": end - start,
                "donor": donor,
                "acceptor": acceptor,
                "splice_class": splice_class,
                "evidence": evidence,
            }
        )
    return exons, introns


def _annotation_attributes(text: str) -> dict[str, list[str]]:
    attributes: dict[str, list[str]] = {}
    for field in str(text).strip().strip(";").split(";"):
        field = field.strip()
        if not field:
            continue
        if "=" in field:
            key, value = field.split("=", 1)
        elif " " in field:
            key, value = field.split(None, 1)
        else:
            key, value = field, ""
        attributes.setdefault(key.strip(), []).append(value.strip().strip('"'))
    return attributes


def parse_gff_annotations(
    text: str, *, sequence_length: int, seqid: str = ""
) -> list[dict[str, Any]]:
    from cloneone.services.transcript_annotations import import_transcript_annotations

    rows = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    contigs = {line.split("\t")[0] for line in rows}
    if not seqid:
        if len(contigs) != 1:
            raise ValueError(
                "Choose an annotation contig identifier; a multi-contig file cannot be assigned to one record implicitly."
            )
        seqid = next(iter(contigs))
    format = "GFF3" if any("=" in line.split("\t")[-1] for line in rows) else "GTF"
    features = import_transcript_annotations(
        text, format=format, sequence_id=seqid, sequence_length=sequence_length
    )["features"]
    groups = {}
    for feature in features:
        if feature["type"] == "exon":
            groups.setdefault(feature["qualifiers"]["transcript_id"][0], []).append(feature)
    for name, exons in groups.items():
        strand = exons[0]["strand"]
        parts = [{"start": e["start"], "end": e["end"], "strand": strand} for e in exons]
        features.append(
            {
                "type": "transcript",
                "feature_id": name + ":transcript",
                "label": name,
                "start": min(p["start"] for p in parts),
                "end": max(p["end"] for p in parts),
                "strand": strand,
                "parts": parts,
                "qualifiers": {"transcript_id": [name], "source": [format]},
            }
        )
    return features


def parse_bed12_annotations(
    text: str, *, sequence_length: int, seqid: str = ""
) -> list[dict[str, Any]]:
    """Parse BED12 transcript blocks using native 0-based half-open coordinates."""
    contigs = {
        line.split("\t")[0]
        for line in text.splitlines()
        if line.strip() and not line.startswith(("#", "track", "browser"))
    }
    if not seqid and len(contigs) > 1:
        raise ValueError("Choose a contig identifier for a multi-contig BED12 file.")
    features: list[dict[str, Any]] = []
    for line_number, raw in enumerate(str(text or "").splitlines(), start=1):
        if not raw.strip() or raw.startswith(("#", "track", "browser")):
            continue
        columns = raw.split("\t")
        if seqid and columns[0] != seqid:
            continue
        if len(columns) < 12:
            raise ValueError(f"BED line {line_number} is not BED12.")
        try:
            start, end, count = int(columns[1]), int(columns[2]), int(columns[9])
            sizes = [int(value) for value in columns[10].rstrip(",").split(",")]
            offsets = [int(value) for value in columns[11].rstrip(",").split(",")]
        except ValueError as exc:
            raise ValueError(f"BED line {line_number} contains a non-integer field.") from exc
        if start < 0 or end <= start or end > sequence_length:
            raise ValueError(f"BED line {line_number} lies outside the loaded sequence.")
        if count != len(sizes) or count != len(offsets):
            raise ValueError(f"BED line {line_number} blockCount does not match block arrays.")
        if columns[5] not in ("+", "-"):
            raise ValueError("BED12 transcript strand is unresolved.")
        if count <= 0 or any(size <= 0 for size in sizes):
            raise ValueError("BED12 needs positive nonempty blocks.")
        strand = -1 if columns[5] == "-" else 1
        parts = [
            {"start": start + offset, "end": start + offset + size, "strand": strand}
            for size, offset in zip(sizes, offsets, strict=True)
        ]
        if any(part["start"] < start or part["end"] > end for part in parts):
            raise ValueError(f"BED line {line_number} has a block outside chromStart/chromEnd.")
        ordered = sorted(parts, key=lambda part: part["start"])
        if any(a["end"] > b["start"] for a, b in zip(ordered, ordered[1:])):
            raise ValueError("BED12 exon blocks overlap.")
        parts = ordered if strand == 1 else list(reversed(ordered))
        features.append(
            {
                "feature_id": f"bed12-{line_number}",
                "type": "transcript",
                "label": columns[3] or f"BED12 transcript {line_number}",
                "start": start,
                "end": end,
                "strand": strand,
                "parts": parts,
                "qualifiers": {
                    "transcript_id": [columns[3]],
                    "chromosome": [columns[0]],
                    "source": ["BED12"],
                },
            }
        )
    return features


def document_with_annotation_text(
    document: SequenceDocument, annotation_text: str, *, filename: str, seqid: str = ""
) -> SequenceDocument:
    suffix = filename.rsplit(".", 1)[-1].casefold() if "." in filename else ""
    if suffix in {"gff", "gff3", "gtf"}:
        features = parse_gff_annotations(
            annotation_text, sequence_length=document.length, seqid=seqid
        )
        annotation_format = "GFF3/GTF"
    elif suffix == "bed":
        features = parse_bed12_annotations(
            annotation_text, sequence_length=document.length, seqid=seqid
        )
        annotation_format = "BED12"
    elif suffix == "genepred":
        from cloneone.services.transcript_annotations import import_transcript_annotations

        if not seqid:
            raise ValueError("Specify the contig identifier for genePred import.")
        features = import_transcript_annotations(
            annotation_text, format="genePred", sequence_id=seqid, sequence_length=document.length
        )["features"]
        annotation_format = "genePred"
    else:
        raise ValueError(
            "Annotation upload must be .gff, .gff3, .gtf, BED12 .bed or explicit .genepred."
        )
    if not features:
        raise ValueError("No in-range annotation features were found in the uploaded file.")
    annotated = copy.deepcopy(document)
    annotated.features.extend(features)
    annotated.annotations["supplemental_annotation"] = {
        "filename": filename,
        "format": annotation_format,
        "feature_count": len(features),
        "annotation_sha256": hashlib.sha256(annotation_text.encode("utf-8")).hexdigest(),
        "seqid": seqid,
    }
    annotated.record_id += ":" + hashlib.sha256(annotation_text.encode("utf-8")).hexdigest()[:12]
    return annotated


def _decorate_splice_model(model: dict[str, Any]) -> dict[str, Any]:
    coding = (
        str(model.get("feature_type") or "").casefold()
        in {"cds", "coding_sequence", "predicted_cds"}
        or "orf" in str(model.get("model_class") or "").casefold()
    )
    cumulative = 0
    offset = int(model.get("codon_start", 1)) - 1
    for index, exon in enumerate(model.get("exons", [])):
        exon["region_class"] = "Coding exon" if coding else "Transcript exon; CDS/UTR not resolved"
        exon["phase"] = (
            (offset if index == 0 else (3 - (cumulative - offset) % 3) % 3) if coding else None
        )
        cumulative += int(exon.get("length_nt") or 0)
    for index, intron in enumerate(model.get("introns", [])):
        preceding = sum(
            int(item.get("length_nt") or 0) for item in model.get("exons", [])[: index + 1]
        )
        intron["phase"] = preceding % 3 if coding else None
    model["frame_status"] = (
        "Frame-continuous length"
        if coding and (cumulative - offset) % 3 == 0
        else "Coding length not divisible by three"
        if coding
        else "Not evaluated; CDS boundaries unavailable"
    )
    return model


def align_transcript_to_genome(
    genomic_document: SequenceDocument,
    transcript_document: SequenceDocument,
    *,
    minimum_block_nt: int = 12,
) -> dict[str, Any]:
    """Build a local exact-block model for high-identity transcript evidence."""
    genome = _nucleic_sequence(genomic_document)
    transcript = _nucleic_sequence(transcript_document)
    if len(genome) > RAW_SPLICE_MAX_SEQUENCE_NT or len(transcript) > 100_000:
        raise ValueError(
            "Transcript alignment is limited to 250,000 genomic and 100,000 transcript nt."
        )
    if len(transcript) < minimum_block_nt:
        raise ValueError(f"Transcript evidence must contain at least {minimum_block_nt} nt.")
    from cloneone.services.transcript_matching import exact_blocks

    alignments = exact_blocks(genome, transcript, minimum_block_nt)
    coverage, strand, blocks = max(alignments, key=lambda item: item[0])
    if not blocks:
        raise ValueError("No transcript/genome alignment block met the minimum exact-match length.")
    parts, intervals = [], []
    for genomic_start, transcript_start, size in blocks:
        start, end = (
            (genomic_start, genomic_start + size)
            if strand == 1
            else (len(genome) - genomic_start - size, len(genome) - genomic_start)
        )
        parts.append({"start": start, "end": end, "strand": strand})
        intervals.append((transcript_start, transcript_start + size))
    model_id = f"transcript-alignment:{hashlib.sha1((genomic_document.record_id + transcript_document.record_id).encode(), usedforsecurity=False).hexdigest()[:12]}"
    label = f"{transcript_document.name} aligned transcript"
    exons, introns = _splice_components(
        genomic_document,
        parts,
        model_id=model_id,
        model_label=label,
        component_role="Transcript-supported exon block",
        evidence="User-supplied transcript-to-genome alignment",
    )
    for exon, interval in zip(exons, intervals, strict=True):
        exon.update(
            {
                "transcript_start": interval[0],
                "transcript_end": interval[1],
                "transcript_ui_start": interval[0] + 1,
                "transcript_ui_end": interval[1],
            }
        )
    joined = "".join(
        _oriented_interval_sequence(genomic_document, part["start"], part["end"], strand)
        for part in parts
    )
    return _decorate_splice_model(
        {
            "model_id": model_id,
            "label": label,
            "model_class": "Transcript-supported splice model",
            "source": "Local high-identity transcript/genome alignment",
            "evidence": "User-supplied transcript-to-genome alignment",
            "feature_id": transcript_document.record_id,
            "feature_type": "transcript",
            "strand": strand,
            "exons": exons,
            "introns": introns,
            "joined_sequence": joined,
            "joined_length_nt": len(joined),
            "coordinate_scope": "Genomic coordinates; transcript blocks ordered 5′ to 3′",
            "heuristic_score": None,
            "alignment_identity": 100.0,
            "alignment_identity_scope": "Exact matched blocks only; coverage is reported separately",
            "complete_transcript_reconstruction": joined == transcript,
            "unmatched_transcript_nt": len(transcript) - sum(size for _, _, size in blocks),
            "alignment_method": "Bounded SequenceMatcher exact blocks; not a splice-aware aligner",
            "alignment_coverage": round(coverage * 100, 3),
            "transcript_name": transcript_document.name,
        }
    )


def isoform_comparison_rows(models: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    model_list = list(models)
    if not model_list:
        return []
    reference = [(item["start"], item["end"]) for item in model_list[0].get("exons", [])]
    rows = []
    for model in model_list:
        exons = [(item["start"], item["end"]) for item in model.get("exons", [])]
        rows.append(
            {
                "model_id": model.get("model_id"),
                "transcript": model.get("label"),
                "evidence": model.get("evidence"),
                "strand": model.get("strand"),
                "exon_count": len(exons),
                "transcript_length_nt": model.get("joined_length_nt"),
                "alternative_first_exon": bool(exons and reference and exons[0] != reference[0]),
                "alternative_last_exon": bool(exons and reference and exons[-1] != reference[-1]),
                "possible_exon_skipping": len(set(exons) & set(reference)) < len(reference)
                and len(exons) < len(reference),
                "frame_status": model.get("frame_status"),
            }
        )
    return rows


def ucsc_browser_url(*, assembly: str, chromosome: str, start: int, end: int) -> str:
    if not re.fullmatch(r"[A-Za-z0-9_.-]{1,40}", assembly or "") or not re.fullmatch(
        r"[A-Za-z0-9_.-]{1,80}", chromosome or ""
    ):
        raise ValueError("Invalid UCSC assembly or chromosome identifier.")
    if int(start) < 1 or int(end) < int(start):
        raise ValueError("UCSC coordinates must be 1-based with end ≥ start.")
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db={quote(assembly)}&position={quote(f'{chromosome}:{int(start)}-{int(end)}', safe=':-')}"


def gene_model_png(models: Iterable[dict[str, Any]], *, sequence_length: int, title: str) -> bytes:
    model_list = list(models)
    if sequence_length <= 0 or not model_list:
        raise ValueError("At least one splice model and a positive sequence length are required.")
    width, row_height = 1800, 86
    image = Image.new("RGB", (width, 150 + row_height * len(model_list)), "white")
    draw, font, left, right = ImageDraw.Draw(image), ImageFont.load_default(), 190, width - 70
    draw.text((left, 25), title[:120], fill="#17324D", font=font)
    draw.line((left, 90, right, 90), fill="#52636A", width=3)
    for tick in range(6):
        coordinate = round(sequence_length * tick / 5)
        x = left + round((right - left) * coordinate / sequence_length)
        draw.line((x, 82, x, 98), fill="#52636A", width=2)
        draw.text((x - 18, 62), f"{coordinate:,}", fill="#52636A", font=font)
    for index, model in enumerate(model_list):
        y = 140 + index * row_height
        draw.text((20, y - 8), str(model.get("label") or "model")[:26], fill="#172A3A", font=font)
        exons = list(model.get("exons") or [])
        if exons:
            x1 = left + round(
                (right - left) * min(item["start"] for item in exons) / sequence_length
            )
            x2 = left + round((right - left) * max(item["end"] for item in exons) / sequence_length)
            draw.line((x1, y, x2, y), fill="#67757C", width=3)
        for exon in exons:
            x1 = left + round((right - left) * exon["start"] / sequence_length)
            x2 = max(x1 + 4, left + round((right - left) * exon["end"] / sequence_length))
            draw.rectangle((x1, y - 12, x2, y + 12), fill="#78BFA3", outline="#17324D")
        draw.text(
            (right + 10, y - 7),
            ">" if model.get("strand", 1) == 1 else "<",
            fill="#17324D",
            font=font,
        )
    buffer = io.BytesIO()
    image.save(buffer, format="PNG", dpi=(300, 300), optimize=True)
    return buffer.getvalue()


def _splice_model_from_feature(
    document: SequenceDocument,
    feature: dict[str, Any],
    index: int,
) -> dict[str, Any] | None:
    feature_type = str(feature.get("type") or "").casefold()
    if feature_type not in {"cds", "coding_sequence", "mrna", "transcript"}:
        return None
    parts = _ordered_feature_parts(feature, document.length)
    if not parts:
        return None
    feature_id = _feature_identifier(feature, index)
    label = _feature_label(feature, index)
    model_id = f"annotation-model:{feature_id}"
    role = (
        "Coding exon segment" if feature_type in {"cds", "coding_sequence"} else "Transcript exon"
    )
    evidence = "Imported source annotation"
    exons, introns = _splice_components(
        document,
        parts,
        model_id=model_id,
        model_label=label,
        component_role=role,
        evidence=evidence,
    )
    return {
        "model_id": model_id,
        "label": label,
        "model_class": "Annotated CDS model"
        if role.startswith("Coding")
        else "Annotated transcript model",
        "source": f"Imported {feature.get('type') or 'feature'} annotation",
        "evidence": evidence,
        "feature_id": feature_id,
        "feature_type": str(feature.get("type") or "feature"),
        "codon_start": int((_qualifier_text(feature, "codon_start") or "1")),
        "strand": -1 if feature.get("strand") in {-1, "-1"} else 1,
        "exons": exons,
        "introns": introns,
        "joined_sequence": _feature_sequence(document, feature),
        "joined_length_nt": sum(item["length_nt"] for item in exons),
        "coordinate_scope": "Genomic coordinates; exons ordered 5′ to 3′ in the model",
        "heuristic_score": None,
    }


def _explicit_exon_models(document: SequenceDocument) -> list[dict[str, Any]]:
    grouped: dict[tuple[str, int], list[tuple[int, dict[str, Any]]]] = {}
    for index, feature in enumerate(document.features, start=1):
        if str(feature.get("type") or "").casefold() != "exon":
            continue
        group_label = _qualifier_text(
            feature,
            "transcript_id",
            "gene",
            "locus_tag",
            "parent",
        ) or str(feature.get("label") or "unassigned-exon-model")
        strand = -1 if feature.get("strand") in {-1, "-1"} else 1
        grouped.setdefault((group_label, strand), []).append((index, feature))

    models: list[dict[str, Any]] = []
    for group_index, ((group_label, strand), entries) in enumerate(grouped.items(), start=1):
        parts: list[dict[str, Any]] = []
        source_ids: list[str] = []
        for feature_index, feature in entries:
            parts.extend(_ordered_feature_parts(feature, document.length))
            source_ids.append(_feature_identifier(feature, feature_index))
        parts.sort(key=lambda item: item["start"], reverse=strand == -1)
        if not parts:
            continue
        model_id = f"exon-model:{group_index}:{hashlib.sha1('|'.join(source_ids).encode(), usedforsecurity=False).hexdigest()[:10]}"
        label = f"{group_label} exon model"
        exons, introns = _splice_components(
            document,
            parts,
            model_id=model_id,
            model_label=label,
            component_role="Imported exon",
            evidence="Imported source exon annotations grouped by transcript/gene identifier",
        )
        joined = "".join(
            _oriented_interval_sequence(
                document,
                int(part["start"]),
                int(part["end"]),
                strand,
            )
            for part in parts
        )
        models.append(
            {
                "model_id": model_id,
                "label": label,
                "model_class": "Annotated exon model",
                "source": "Imported exon annotations",
                "evidence": "Imported source annotation",
                "feature_id": ";".join(source_ids),
                "feature_type": "exon",
                "strand": strand,
                "exons": exons,
                "introns": introns,
                "joined_sequence": joined,
                "joined_length_nt": len(joined),
                "coordinate_scope": "Genomic coordinates; exons ordered 5′ to 3′ in the model",
                "heuristic_score": None,
            }
        )
    return models


def _annotation_splice_models(document: SequenceDocument) -> list[dict[str, Any]]:
    models = [
        model
        for index, feature in enumerate(document.features, start=1)
        if (model := _splice_model_from_feature(document, feature, index)) is not None
    ]
    represented = {
        tuple((item["start"], item["end"], item["strand"]) for item in model["exons"])
        for model in models
    }
    for model in _explicit_exon_models(document):
        signature = tuple((item["start"], item["end"], item["strand"]) for item in model["exons"])
        if signature not in represented:
            models.append(model)
            represented.add(signature)
    return models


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
    exons: list[dict[str, Any]] | None = None,
    introns: list[dict[str, Any]] | None = None,
    splice_model_id: str = "",
    coordinate_scope: str = "Input sequence coordinates",
    evidence: str = "",
    heuristic_score: float | None = None,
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
        "exons": list(exons or []),
        "introns": list(introns or []),
        "splice_model_id": splice_model_id,
        "coordinate_scope": coordinate_scope,
        "evidence": evidence,
        "heuristic_score": heuristic_score,
        "sequence": sequence,
    }


from cloneone.services.cds_annotations import annotated_cds, translate_annotated_cds


def _annotated_cds_candidates(
    document: SequenceDocument,
    stop_codons: set[str],
) -> list[dict[str, Any]]:
    output: list[dict[str, Any]] = []
    for index, feature in enumerate(document.features, start=1):
        if str(feature.get("type") or "").casefold() not in {"cds", "coding_sequence"}:
            continue
        bounds = _feature_bounds(feature, document.length)
        annotation = annotated_cds(document.sequence, feature)
        sequence = annotation["sequence"]
        splice_model = _splice_model_from_feature(document, feature, index)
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
                exons=list((splice_model or {}).get("exons") or []),
                introns=list((splice_model or {}).get("introns") or []),
                splice_model_id=str((splice_model or {}).get("model_id") or ""),
                coordinate_scope=str(
                    (splice_model or {}).get("coordinate_scope") or "Genomic coordinates"
                ),
                evidence="Imported coordinate-assigned CDS annotation",
            )
        )
        output[-1].update(annotation)
        from Bio.Data import CodonTable

        output[-1]["complete_stop"] = (
            sequence[-3:]
            in CodonTable.unambiguous_dna_by_id[annotation["translation_table"]].stop_codons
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


def _first_in_frame_stop(sequence: str, stop_codons: set[str]) -> int | None:
    for position in range(3, len(sequence) - 2, 3):
        if sequence[position : position + 3] in stop_codons:
            return position
    return None


def _raw_donor_score(sequence: str, position: int) -> float:
    score = 2.0
    if sequence[max(0, position - 2) : position] == "AG":
        score += 1.0
    downstream = sequence[position + 2 : position + 6]
    for observed, expected in zip(downstream, ("A/G", "A", "G", "T")):
        if observed in expected:
            score += 0.25
    return score


def _raw_acceptor_score(sequence: str, acceptor_end: int, intron_length: int) -> float:
    tract = sequence[max(0, acceptor_end - 22) : max(0, acceptor_end - 2)]
    pyrimidine_fraction = sum(base in {"C", "T"} for base in tract) / len(tract) if tract else 0.0
    length_score = min(1.0, math.log10(max(10, intron_length)) / 5.0)
    return 2.0 + pyrimidine_fraction * 2.0 + length_score


def _oriented_to_genomic_part(
    start: int,
    end: int,
    sequence_length: int,
    strand: int,
) -> dict[str, int]:
    if strand == -1:
        return {
            "start": sequence_length - end,
            "end": sequence_length - start,
            "strand": -1,
        }
    return {"start": start, "end": end, "strand": 1}


def _raw_splice_models_for_strand(
    document: SequenceDocument,
    sequence: str,
    *,
    strand: int,
    stop_codons: set[str],
    maximum: int,
) -> list[dict[str, Any]]:
    donor_positions = [match.start() for match in re.finditer(r"(?=GT)", sequence)]
    acceptor_ends = [match.start() + 2 for match in re.finditer(r"(?=AG)", sequence)]
    starts = [match.start() for match in re.finditer(r"(?=ATG)", sequence)]
    starts.sort(
        key=lambda start: (
            -int(start >= 3 and sequence[start - 3] in {"A", "G"}),
            -int(start + 3 < len(sequence) and sequence[start + 3] == "G"),
            start,
        )
    )
    starts = sorted(starts[:24])
    raw_models: list[dict[str, Any]] = []
    seen_models: set[tuple[tuple[int, int], ...]] = set()

    for start in starts:
        states = [
            {
                "previous_exons": [],
                "exon_start": start,
                "joined_prefix": "",
                "junction_score": 0.0,
            }
        ]
        for intron_depth in range(RAW_SPLICE_MAX_INTRONS + 1):
            next_states: list[dict[str, Any]] = []
            for state in states:
                exon_start = int(state["exon_start"])
                joined_prefix = str(state["joined_prefix"])
                search_end = min(len(sequence), exon_start + 20_000)
                searchable = joined_prefix + sequence[exon_start:search_end]
                stop_offset = _first_in_frame_stop(searchable, stop_codons)
                stop_start: int | None = None
                if stop_offset is not None and stop_offset >= len(joined_prefix):
                    stop_start = exon_start + stop_offset - len(joined_prefix)
                    final_end = stop_start + 3
                    oriented_parts = [
                        *state["previous_exons"],
                        (exon_start, final_end),
                    ]
                    joined = joined_prefix + sequence[exon_start:final_end]
                    peptide_length = max(0, len(joined) // 3 - 1)
                    signature = tuple(oriented_parts)
                    if peptide_length >= RAW_SPLICE_MIN_PEPTIDE_AA and signature not in seen_models:
                        seen_models.add(signature)
                        genomic_parts = [
                            _oriented_to_genomic_part(
                                part_start,
                                part_end,
                                document.length,
                                strand,
                            )
                            for part_start, part_end in oriented_parts
                        ]
                        digest = hashlib.sha1(f"{strand}:{signature}".encode("ascii"), usedforsecurity=False).hexdigest()[
                            :12
                        ]
                        model_id = f"raw-splice:{strand}:{digest}"
                        label = f"Raw splice hypothesis {len(raw_models) + 1} ({'+' if strand == 1 else '−'} strand)"
                        exons, introns = _splice_components(
                            document,
                            genomic_parts,
                            model_id=model_id,
                            model_label=label,
                            component_role="Predicted coding exon segment",
                            evidence="Motif/ORF heuristic; not an imported or confirmed exon",
                        )
                        junction_count = len(introns)
                        junction_component = (
                            float(state["junction_score"]) / junction_count / 10.0
                            if junction_count
                            else 0.0
                        )
                        raw_models.append(
                            {
                                "model_id": model_id,
                                "label": label,
                                "model_class": (
                                    "Motif-derived spliced ORF hypothesis"
                                    if introns
                                    else "Unspliced ORF hypothesis"
                                ),
                                "source": "Bounded canonical GT-AG splice-site and ORF heuristic",
                                "evidence": "Heuristic prediction; requires transcript/protein evidence",
                                "feature_id": "",
                                "feature_type": "predicted_CDS",
                                "strand": strand,
                                "exons": exons,
                                "introns": introns,
                                "joined_sequence": joined,
                                "joined_length_nt": len(joined),
                                "coordinate_scope": (
                                    "Predicted genomic span; exon coordinates listed separately"
                                ),
                                "heuristic_score": round(
                                    min(3.0, math.log10(max(10, peptide_length)))
                                    + junction_component
                                    - 0.1 * junction_count,
                                    3,
                                ),
                                "start_context": _kozak_context(sequence, start),
                            }
                        )

                if intron_depth >= RAW_SPLICE_MAX_INTRONS:
                    continue
                donor_limit = stop_start + 2 if stop_start is not None else search_end
                donor_left = bisect_left(donor_positions, exon_start + 3)
                donor_right = bisect_right(donor_positions, donor_limit)
                candidate_donors = donor_positions[donor_left : min(donor_right, donor_left + 256)]
                candidate_donors.sort(
                    key=lambda position: (-_raw_donor_score(sequence, position), position)
                )
                for donor in candidate_donors[:6]:
                    intron_min_end = donor + RAW_SPLICE_MIN_INTRON_NT
                    intron_max_end = min(
                        len(sequence) - 3,
                        donor + RAW_SPLICE_MAX_INTRON_NT,
                    )
                    acceptor_left = bisect_left(acceptor_ends, intron_min_end)
                    acceptor_right = bisect_right(acceptor_ends, intron_max_end)
                    candidate_acceptors = acceptor_ends[
                        acceptor_left : min(acceptor_right, acceptor_left + 256)
                    ]
                    candidate_acceptors.sort(
                        key=lambda end: (
                            -_raw_acceptor_score(sequence, end, end - donor),
                            end,
                        )
                    )
                    for acceptor_end in candidate_acceptors[:4]:
                        exon_piece = sequence[exon_start:donor]
                        if not exon_piece:
                            continue
                        next_states.append(
                            {
                                "previous_exons": [
                                    *state["previous_exons"],
                                    (exon_start, donor),
                                ],
                                "exon_start": acceptor_end,
                                "joined_prefix": joined_prefix + exon_piece,
                                "junction_score": float(state["junction_score"])
                                + _raw_donor_score(sequence, donor)
                                + _raw_acceptor_score(
                                    sequence,
                                    acceptor_end,
                                    acceptor_end - donor,
                                ),
                            }
                        )
            if not next_states:
                break
            next_states.sort(
                key=lambda state: (
                    -float(state["junction_score"]),
                    -len(str(state["joined_prefix"])),
                    int(state["exon_start"]),
                )
            )
            states = next_states[:24]
        if len(raw_models) >= maximum * 4:
            break

    raw_models.sort(
        key=lambda model: (
            -float(model["heuristic_score"] or 0.0),
            -int(model["joined_length_nt"]),
            model["model_id"],
        )
    )
    return raw_models[:maximum]


def _raw_splice_models(
    document: SequenceDocument,
    stop_codons: set[str],
    *,
    maximum: int = RAW_SPLICE_MAX_MODELS,
) -> list[dict[str, Any]]:
    if document.length > RAW_SPLICE_MAX_SEQUENCE_NT:
        raise ValueError(
            "Raw exon/intron candidate analysis is limited to 250,000 nt per record. "
            "Use an annotation-rich GenBank record or a dedicated evidence-aware genome "
            "annotation pipeline for larger sequences."
        )
    forward = document.sequence.replace("U", "T")
    reverse = str(Seq(forward).reverse_complement())
    per_strand = max(1, int(maximum))
    models = _raw_splice_models_for_strand(
        document,
        forward,
        strand=1,
        stop_codons=stop_codons,
        maximum=per_strand,
    )
    models.extend(
        _raw_splice_models_for_strand(
            document,
            reverse,
            strand=-1,
            stop_codons=stop_codons,
            maximum=per_strand,
        )
    )
    models.sort(
        key=lambda model: (
            -float(model["heuristic_score"] or 0.0),
            -int(model["joined_length_nt"]),
            model["model_id"],
        )
    )
    return models[:maximum]


def _candidate_from_splice_model(
    model: dict[str, Any],
    stop_codons: set[str],
) -> dict[str, Any]:
    exons = list(model.get("exons") or [])
    start = min((int(item["start"]) for item in exons), default=0)
    end = max((int(item["end"]) for item in exons), default=0)
    context = model.get("start_context") or _kozak_context(
        str(model.get("joined_sequence") or ""),
        0,
    )
    return _candidate(
        candidate_id=f"splice-candidate:{model['model_id']}",
        label=str(model.get("label") or "Splice model"),
        source=str(model.get("source") or "Splice model"),
        sequence=str(model.get("joined_sequence") or ""),
        start=start,
        end=end,
        strand=int(model.get("strand") or 1),
        context=context,
        stop_codons=stop_codons,
        candidate_class=str(model.get("model_class") or "Splice model candidate"),
        exons=exons,
        introns=list(model.get("introns") or []),
        splice_model_id=str(model.get("model_id") or ""),
        coordinate_scope=str(model.get("coordinate_scope") or "Genomic coordinates"),
        evidence=str(model.get("evidence") or ""),
        heuristic_score=model.get("heuristic_score"),
    )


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


def _processing_definition(feature: dict[str, Any]) -> tuple[str, str] | None:
    feature_type = str(feature.get("type") or "").casefold().replace("-", "_")
    if feature_type in _PROCESSING_FEATURES:
        return _PROCESSING_FEATURES[feature_type]
    qualifier_context = " ".join(
        (
            _qualifier_text(feature, "region_name", "site_type", "note", "function"),
            str(feature.get("label") or ""),
        )
    ).casefold()
    if feature_type == "region":
        for key in (
            "signal peptide",
            "transit peptide",
            "propeptide",
            "mature peptide",
            "mature chain",
        ):
            if key in qualifier_context:
                normalized = {
                    "signal peptide": "signal_peptide",
                    "transit peptide": "transit_peptide",
                    "propeptide": "propeptide",
                    "mature peptide": "mat_peptide",
                    "mature chain": "chain",
                }[key]
                return _PROCESSING_FEATURES[normalized]
    return None


def _processing_annotation_rows(document: SequenceDocument) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    coordinate_unit = "aa" if document.molecule_type is MoleculeType.PROTEIN else "nt"
    for index, feature in enumerate(document.features, start=1):
        definition = _processing_definition(feature)
        if definition is None:
            continue
        bounds = _feature_bounds(feature, document.length)
        if bounds is None:
            continue
        start, end = bounds
        category, impact = definition
        rows.append(
            {
                "feature_id": _feature_identifier(feature, index),
                "feature": _feature_label(feature, index),
                "source_type": str(feature.get("type") or "feature"),
                "category": category,
                "start": start,
                "end": end,
                "ui_start": start + 1,
                "ui_end": end,
                "coordinate_unit": coordinate_unit,
                "strand": feature.get("strand"),
                "impact": impact,
                "details": _qualifier_text(
                    feature,
                    "product",
                    "region_name",
                    "site_type",
                    "note",
                    "function",
                    "experiment",
                    "inference",
                ),
                "evidence": "Imported source annotation; not independently verified by CloneOne",
            }
        )
    return rows


def _mature_product_feature(feature: dict[str, Any]) -> bool:
    feature_type = str(feature.get("type") or "").casefold().replace("-", "_")
    if feature_type in _MATURE_PRODUCT_TYPES:
        return True
    if feature_type != "region":
        return False
    context = " ".join(
        (
            _qualifier_text(feature, "region_name", "note"),
            str(feature.get("label") or ""),
        )
    ).casefold()
    return "mature peptide" in context or "mature chain" in context


def final_peptide_products(
    document: SequenceDocument,
    *,
    translated_protein: SequenceDocument | None = None,
    candidate: dict[str, Any] | None = None,
    genetic_code: int = 1,
) -> list[dict[str, Any]]:
    """Return explicitly imported or manually generated peptide products.

    Residue modifications and covalent bonds are reported separately because
    they do not create a different primary amino-acid string. Only imported
    mature-product locations define additional peptide sequences here.
    """
    products: list[dict[str, Any]] = []
    if translated_protein is not None:
        products.append(
            {
                "product_id": "manual-translation",
                "name": translated_protein.name,
                "product_type": "Translated precursor/product",
                "start": 0,
                "end": translated_protein.length,
                "ui_start": 1,
                "ui_end": translated_protein.length,
                "coordinate_unit": "aa",
                "length_aa": translated_protein.length,
                "sequence": translated_protein.sequence,
                "impact": (
                    "Primary translation product. Imported processing annotations, when present, "
                    "are listed as separate mature products."
                ),
                "evidence": "Generated only after the user's manual translation action",
            }
        )

    for index, feature in enumerate(document.features, start=1):
        if not _mature_product_feature(feature):
            continue
        bounds = _feature_bounds(feature, document.length)
        if bounds is None:
            continue
        start, end = bounds
        if document.molecule_type is MoleculeType.PROTEIN:
            sequence = document.sequence[start:end]
            coordinate_unit = "aa"
            ui_start, ui_end = start + 1, end
        else:
            if translated_protein is None or candidate is None:
                continue
            candidate_start = int(candidate.get("start", 0))
            candidate_end = int(candidate.get("end", document.length))
            candidate_strand = int(candidate.get("strand") or 1)
            feature_strand = -1 if feature.get("strand") in {-1, "-1"} else 1
            if (
                end <= candidate_start
                or start >= candidate_end
                or feature_strand != candidate_strand
            ):
                continue
            coding = _feature_sequence(document, feature)
            usable = coding[: len(coding) - (len(coding) % 3)]
            if not usable:
                continue
            sequence = str(Seq(usable).translate(table=int(genetic_code)))
            coordinate_unit = "nt"
            ui_start, ui_end = start + 1, end
        if not sequence:
            continue
        products.append(
            {
                "product_id": f"annotation-product:{_feature_identifier(feature, index)}",
                "name": _feature_label(feature, index),
                "product_type": _processing_definition(feature)[0],
                "start": start,
                "end": end,
                "ui_start": ui_start,
                "ui_end": ui_end,
                "coordinate_unit": coordinate_unit,
                "length_aa": len(sequence.rstrip("*")),
                "sequence": sequence,
                "impact": "Imported mature-product boundary defines this retained peptide region.",
                "evidence": "Sequence extracted from an imported mature-product annotation",
            }
        )

    if document.molecule_type is MoleculeType.PROTEIN and not products:
        products.append(
            {
                "product_id": "imported-protein",
                "name": document.name,
                "product_type": "Imported protein sequence",
                "start": 0,
                "end": document.length,
                "ui_start": 1,
                "ui_end": document.length,
                "coordinate_unit": "aa",
                "length_aa": document.length,
                "sequence": document.sequence,
                "impact": "No imported mature-product boundary was available; this is the source sequence.",
                "evidence": "Directly imported protein sequence",
            }
        )
    return products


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
    transcript_document: SequenceDocument | None = None,
) -> ResultEnvelope:
    """Inspect eukaryotic gene structure, transcript/CDS or GenPept annotations."""
    profile = _require_profile(host_profile)
    if input_type not in EUKARYOTIC_INPUT_TYPES:
        raise ValueError(f"Unknown eukaryotic input interpretation: {input_type}")
    if not isinstance(document, SequenceDocument) or not document.is_valid:
        raise ValueError("A valid biological sequence document is required.")

    effective_input_type = input_type
    if document.molecule_type is MoleculeType.PROTEIN:
        effective_input_type = ANNOTATED_PROTEIN_INPUT_TYPE
    elif input_type == ANNOTATED_PROTEIN_INPUT_TYPE:
        raise ValueError("The annotated protein interpretation requires a protein/GenPept record.")
    if effective_input_type == TRANSCRIPT_ALIGNMENT_INPUT_TYPE:
        if transcript_document is None or not transcript_document.is_valid:
            raise ValueError("A valid transcript/cDNA sequence is required for genomic alignment.")
        if transcript_document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}:
            raise ValueError("Transcript/cDNA evidence must be DNA or RNA.")

    try:
        table = CodonTable.unambiguous_dna_by_id[int(genetic_code)]
    except KeyError as exc:
        raise ValueError(f"Unknown NCBI genetic code: {genetic_code}") from exc
    stop_codons = set(table.stop_codons)
    warnings: list[str] = []
    candidates: list[dict[str, Any]] = []
    splice_models: list[dict[str, Any]] = []
    processing_annotations = _processing_annotation_rows(document)
    peptide_products: list[dict[str, Any]] = []
    polyadenylation: list[dict[str, Any]] = []

    if effective_input_type == ANNOTATED_PROTEIN_INPUT_TYPE:
        peptide_products = final_peptide_products(document)
        if document.source.format != "GenPept":
            warnings.append(
                "This protein is accepted for annotation inspection, but it was not identified as a "
                "GenPept .gp/.gpt record. Only features preserved by the source parser are reported."
            )
        if not processing_annotations:
            warnings.append(
                "No coordinate-assigned protein processing or PTM feature was imported. CloneOne "
                "will not infer a mature peptide boundary from the protein sequence alone."
            )
    else:
        sequence = _nucleic_sequence(document)

    if effective_input_type == "Coding sequence (CDS/cDNA)":
        model_id = "input-model:complete-cds"
        exons, introns = _splice_components(
            document,
            [{"start": 0, "end": len(sequence), "strand": 1}],
            model_id=model_id,
            model_label=f"{document.name} coding sequence",
            component_role="User-declared coding sequence",
            evidence="User-declared CDS/cDNA",
        )
        splice_models = [
            {
                "model_id": model_id,
                "label": f"{document.name} coding sequence",
                "model_class": "User-declared single-exon coding sequence",
                "source": "User-declared CDS/cDNA",
                "evidence": "User declaration; not independently annotated",
                "feature_id": "",
                "feature_type": "CDS",
                "strand": 1,
                "exons": exons,
                "introns": introns,
                "joined_sequence": sequence,
                "joined_length_nt": len(sequence),
                "coordinate_scope": "Input CDS coordinates",
                "heuristic_score": None,
            }
        ]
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
                exons=exons,
                introns=introns,
                splice_model_id=model_id,
                coordinate_scope="Input CDS coordinates",
                evidence="User-declared CDS/cDNA",
            )
        ]
        if len(sequence) % 3:
            warnings.append(
                "The declared CDS length is not divisible by three; translation will omit the incomplete trailing bases."
            )
    elif effective_input_type == "Transcript or mRNA":
        candidates, truncated = _transcript_candidates(sequence, stop_codons)
        for candidate in candidates:
            candidate["coordinate_scope"] = "Spliced transcript coordinates"
            candidate["evidence"] = "AUG-to-stop scan in a user-declared transcript"
        if truncated:
            warnings.append(
                "The transcript candidate list was limited to the first 500 complete AUG-to-stop intervals."
            )
        if not candidates:
            warnings.append(
                "No complete AUG-to-stop transcript ORF candidate was found in the three sense frames."
            )
    elif effective_input_type == TRANSCRIPT_ALIGNMENT_INPUT_TYPE:
        model = align_transcript_to_genome(document, transcript_document)
        splice_models = [model]
        candidates, truncated = (
            _transcript_candidates(str(model["joined_sequence"]), stop_codons)
            if model["complete_transcript_reconstruction"]
            else ([], False)
        )
        if not model["complete_transcript_reconstruction"]:
            warnings.append(
                "Partial exact-block alignment: unmatched transcript sequence is not deleted to invent a CDS. Import a complete splice-aware transcript model."
            )
        for index, candidate in enumerate(candidates, start=1):
            candidate.update(
                {
                    "candidate_id": f"transcript-alignment:{model['model_id']}:{index}",
                    "label": f"{model['label']} ORF {index}",
                    "source": "User-supplied transcript alignment plus AUG-to-stop scan",
                    "candidate_class": "ORF candidate in transcript-supported exons",
                    "start": min(item["start"] for item in model["exons"]),
                    "end": max(item["end"] for item in model["exons"]),
                    "ui_start": min(item["ui_start"] for item in model["exons"]),
                    "ui_end": max(item["ui_end"] for item in model["exons"]),
                    "strand": model["strand"],
                    "exons": list(model["exons"]),
                    "introns": list(model["introns"]),
                    "splice_model_id": model["model_id"],
                    "coordinate_scope": f"Genomic model span; ORF at joined positions {candidate['ui_start']}–{candidate['ui_end']}",
                    "evidence": "Transcript-supported model plus motif-based ORF nomination",
                }
            )
        if truncated:
            warnings.append("The aligned-transcript ORF list was limited to 500 intervals.")
        if model["alignment_coverage"] < 95:
            warnings.append(
                f"Only {model['alignment_coverage']:.1f}% of the transcript aligned in exact blocks; confirm with a splice-aware aligner."
            )
        if not candidates:
            warnings.append(
                "No complete AUG-to-stop ORF was found in the aligned transcript model."
            )
    elif effective_input_type == "Annotated genomic DNA":
        splice_models = _annotation_splice_models(document)
        candidates = _annotated_cds_candidates(document, stop_codons)
        if not candidates:
            for model in splice_models:
                if str(model.get("feature_type") or "").casefold() in {
                    "cds",
                    "coding_sequence",
                }:
                    continue
                model_candidates, _ = _transcript_candidates(
                    str(model.get("joined_sequence") or ""),
                    stop_codons,
                    maximum=max(1, 500 - len(candidates)),
                )
                for candidate in model_candidates:
                    spliced_start = candidate["ui_start"]
                    spliced_end = candidate["ui_end"]
                    exons = list(model.get("exons") or [])
                    candidate.update(
                        {
                            "candidate_id": (
                                f"annotated-transcript:{model['model_id']}:"
                                f"{candidate['candidate_id']}"
                            ),
                            "label": f"{model['label']} ORF {len(candidates) + 1}",
                            "source": "Imported exon/transcript model plus AUG-to-stop scan",
                            "candidate_class": "ORF candidate in joined annotated exons",
                            "start": min(
                                (int(item["start"]) for item in exons),
                                default=0,
                            ),
                            "end": max(
                                (int(item["end"]) for item in exons),
                                default=0,
                            ),
                            "ui_start": min(
                                (int(item["ui_start"]) for item in exons),
                                default=1,
                            ),
                            "ui_end": max(
                                (int(item["ui_end"]) for item in exons),
                                default=0,
                            ),
                            "strand": int(model.get("strand") or 1),
                            "exons": exons,
                            "introns": list(model.get("introns") or []),
                            "splice_model_id": model["model_id"],
                            "coordinate_scope": (
                                f"Genomic model span; ORF at joined positions "
                                f"{spliced_start}–{spliced_end}"
                            ),
                            "evidence": (
                                "Imported exon coordinates plus motif-based ORF nomination"
                            ),
                        }
                    )
                    candidates.append(candidate)
                    if len(candidates) >= 500:
                        break
                if len(candidates) >= 500:
                    break
        if not candidates:
            warnings.append(
                "No coordinate-assigned CDS or translatable joined exon model was supplied. "
                "Imported exon/intron architecture is shown when available."
            )
        if not splice_models:
            warnings.append(
                "No coordinate-assigned CDS, mRNA/transcript or grouped exon annotation was found."
            )
    elif effective_input_type == "Unannotated genomic DNA":
        splice_models = _raw_splice_models(document, stop_codons)
        candidates = [_candidate_from_splice_model(model, stop_codons) for model in splice_models]
        warnings.append(
            "Raw genomic candidates are not translated automatically. Exon/intron rows are "
            "bounded GT-AG splice-motif/ORF hypotheses, not confirmed gene models."
        )
        warnings.append(
            "Raw FASTA alone cannot resolve transcript isoforms reliably. Confirm a selected model "
            "with transcript/protein evidence or an evidence-aware predictor such as "
            "AUGUSTUS/BRAKER/NCBI EGAP before experimental use."
        )
        warnings.append(
            "The raw screen uses canonical GT-AG junctions and a non-probabilistic ranking score; "
            "it can miss non-canonical introns and can nominate false splice combinations."
        )
        if len(splice_models) >= RAW_SPLICE_MAX_MODELS:
            warnings.append(
                f"The raw splice-model display was limited to {RAW_SPLICE_MAX_MODELS} ranked hypotheses."
            )
        if not splice_models:
            warnings.append(
                "No complete start-to-stop model meeting the bounded raw-analysis criteria was found."
            )

    annotations = _annotation_rows(document)
    if effective_input_type != ANNOTATED_PROTEIN_INPUT_TYPE:
        polyadenylation, polyadenylation_truncated = _polyadenylation_candidates(
            sequence,
            include_reverse=effective_input_type
            in {"Annotated genomic DNA", "Unannotated genomic DNA"},
        )
        if polyadenylation_truncated:
            warnings.append("The polyadenylation-motif candidate list was limited to 500 matches.")
    if document.molecule_type is MoleculeType.RNA:
        warnings.append(
            "RNA uracil symbols were converted to thymine only for codon and coordinate calculations."
        )
    if candidates and effective_input_type != ANNOTATED_PROTEIN_INPUT_TYPE:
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

    splice_models = [_decorate_splice_model(model) for model in splice_models]
    isoform_comparison = isoform_comparison_rows(splice_models)
    exon_count = sum(len(model.get("exons") or []) for model in splice_models)
    intron_count = sum(len(model.get("introns") or []) for model in splice_models)
    length_unit = "aa" if document.molecule_type is MoleculeType.PROTEIN else "nt"

    return ResultEnvelope(
        tool_id="eukaryotic_sequence_analysis",
        method_version=__version__,
        input_ids=[document.record_id]
        + ([transcript_document.record_id] if transcript_document else []),
        settings={
            "input_type": effective_input_type,
            "requested_input_type": input_type,
            "host_profile": host_profile,
            "host_group": profile["group"],
            "genetic_code": int(genetic_code),
            "coordinate_system": "internal 0-based half-open; displayed/exported 1-based inclusive",
        },
        results={
            "summary": {
                "sequence_name": document.name,
                "molecule": document.molecule_type.value,
                "sequence_length": document.length,
                "length_unit": length_unit,
                **(
                    {"length_aa": document.length}
                    if document.molecule_type is MoleculeType.PROTEIN
                    else {"length_nt": document.length}
                ),
                "host_profile": host_profile,
                "input_type": effective_input_type,
                "annotation_count": len(annotations),
                "cds_candidate_count": len(candidates),
                "splice_model_count": len(splice_models),
                "exon_count": exon_count,
                "intron_count": intron_count,
                "processing_annotation_count": len(processing_annotations),
                "final_peptide_count": len(peptide_products),
                "polyadenylation_motif_count": len(polyadenylation),
            },
            "annotations": annotations,
            "splice_models": splice_models,
            "isoform_comparison": isoform_comparison,
            "cds_candidates": candidates,
            "polyadenylation_candidates": polyadenylation,
            "processing_annotations": processing_annotations,
            "final_peptide_products": peptide_products,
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
                statement=(
                    "Kozak core positions, short polyadenylation motifs and raw splice models are "
                    "reported only as sequence-derived candidates."
                ),
                method="Transparent bounded motif/ORF screens",
                limitations=(
                    "A motif or ORF-compatible splice chain does not establish an exon, transcript, "
                    "translation-initiation site, mature peptide or expression product."
                ),
            ),
        ],
        references=list(EUKARYOTIC_SEQUENCE_REFERENCES),
        export_targets=[
            "CSV",
            "joined-exon FASTA when a multi-exon sequence is generated",
            "protein FASTA after manual translation",
        ],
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
    genetic_code: int | None = None,
    override_annotation: bool = False,
) -> SequenceDocument:
    """Translate one explicitly selected CDS candidate into a new protein document."""
    protein, validation = translate_annotated_cds(
        candidate, genetic_code=genetic_code, override_annotation=override_annotation
    )
    genetic_code = validation["genetic_code"]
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
            "coding_dna": validation["coding_dna"],
            "genetic_code": genetic_code,
            "translation_validation": validation,
            "source_coordinates_0b": candidate.get("source_coordinates_0b", []),
        },
    )


def protein_fasta(document: SequenceDocument) -> str:
    if document.molecule_type is not MoleculeType.PROTEIN:
        raise ValueError("Protein FASTA export requires a translated protein document.")
    sequence = "\n".join(
        document.sequence[index : index + 80] for index in range(0, document.length, 80)
    )
    return f">{document.name}\n{sequence}\n"


def joined_exon_fasta(document: SequenceDocument, candidate: dict[str, Any]) -> str:
    """Export a genuinely spliced multi-exon candidate as nucleotide FASTA."""
    exons = list(candidate.get("exons") or [])
    if len(exons) < 2:
        raise ValueError("Joined-exon FASTA requires a selected model with at least two exons.")
    sequence = str(candidate.get("sequence") or "").replace("U", "T")
    if not sequence:
        raise ValueError("The selected exon model has no joined nucleotide sequence.")
    label = re.sub(
        r"[^A-Za-z0-9_.-]+",
        "_",
        f"{document.name}_{candidate.get('label') or 'joined_exons'}",
    ).strip("_")[:160]
    wrapped = "\n".join(sequence[index : index + 80] for index in range(0, len(sequence), 80))
    return (
        f">{label} joined_exons={len(exons)} evidence={candidate.get('evidence', '')}\n{wrapped}\n"
    )


def peptide_products_fasta(products: Iterable[dict[str, Any]]) -> str:
    """Export annotated/generated mature products, excluding an unchanged source protein."""
    records: list[str] = []
    for index, product in enumerate(products, start=1):
        if product.get("product_id") == "imported-protein":
            continue
        sequence = str(product.get("sequence") or "")
        if not sequence:
            continue
        name = re.sub(
            r"[^A-Za-z0-9_.-]+",
            "_",
            str(product.get("name") or f"peptide_{index}"),
        ).strip("_")[:160]
        wrapped = "\n".join(
            sequence[position : position + 80] for position in range(0, len(sequence), 80)
        )
        records.append(f">{name} product_type={product.get('product_type', 'peptide')}\n{wrapped}")
    if not records:
        raise ValueError("No newly generated or annotation-extracted peptide product is available.")
    return "\n".join(records) + "\n"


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
    for model in envelope.results.get("splice_models", []):
        rows.append(
            {
                "Result type": "Exon/intron model",
                "Name": model.get("label"),
                "Type": model.get("model_class"),
                "Strand": model.get("strand"),
                "Length": model.get("joined_length_nt"),
                "Value": model.get("heuristic_score"),
                "Interpretation": model.get("coordinate_scope"),
                "Evidence": model.get("evidence"),
            }
        )
        for exon in model.get("exons", []):
            rows.append(
                {
                    "Result type": "Exon",
                    "Name": model.get("label"),
                    "Type": exon.get("region_class") or exon.get("role"),
                    "Start (1-based)": exon.get("ui_start"),
                    "End (1-based)": exon.get("ui_end"),
                    "Strand": exon.get("strand"),
                    "Length": exon.get("length_nt"),
                    "Value": exon.get("ordinal"),
                    "Interpretation": (
                        "Exon order is 5′ to 3′ in the selected model; "
                        f"phase={exon.get('phase')}; transcript="
                        f"{exon.get('transcript_ui_start', '')}–{exon.get('transcript_ui_end', '')}"
                    ),
                    "Evidence": exon.get("evidence"),
                }
            )
        for intron in model.get("introns", []):
            rows.append(
                {
                    "Result type": "Intron",
                    "Name": model.get("label"),
                    "Type": intron.get("splice_class"),
                    "Start (1-based)": intron.get("ui_start"),
                    "End (1-based)": intron.get("ui_end"),
                    "Strand": intron.get("strand"),
                    "Length": intron.get("length_nt"),
                    "Value": intron.get("ordinal"),
                    "Interpretation": (
                        f"donor={intron.get('donor')}; acceptor={intron.get('acceptor')}; "
                        f"phase={intron.get('phase')}"
                    ),
                    "Evidence": intron.get("evidence"),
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
    for isoform in envelope.results.get("isoform_comparison", []):
        rows.append(
            {
                "Result type": "Isoform comparison",
                "Name": isoform.get("transcript"),
                "Type": isoform.get("frame_status"),
                "Length": isoform.get("transcript_length_nt"),
                "Value": isoform.get("exon_count"),
                "Interpretation": (
                    f"alternative first exon={isoform.get('alternative_first_exon')}; "
                    f"alternative last exon={isoform.get('alternative_last_exon')}; "
                    f"possible exon skipping={isoform.get('possible_exon_skipping')}"
                ),
                "Evidence": isoform.get("evidence"),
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
    for feature in envelope.results.get("processing_annotations", []):
        rows.append(
            {
                "Result type": "Protein processing/PTM annotation",
                "Name": feature.get("feature"),
                "Type": feature.get("category"),
                "Start (1-based)": feature.get("ui_start"),
                "End (1-based)": feature.get("ui_end"),
                "Strand": feature.get("strand"),
                "Length": f"{feature.get('end', 0) - feature.get('start', 0)} {feature.get('coordinate_unit')}",
                "Value": feature.get("details"),
                "Interpretation": feature.get("impact"),
                "Evidence": feature.get("evidence"),
            }
        )
    for product in envelope.results.get("final_peptide_products", []):
        rows.append(
            {
                "Result type": "Final peptide product",
                "Name": product.get("name"),
                "Type": product.get("product_type"),
                "Start (1-based)": product.get("ui_start"),
                "End (1-based)": product.get("ui_end"),
                "Length": product.get("length_aa"),
                "Value": product.get("coordinate_unit"),
                "Interpretation": product.get("impact"),
                "Evidence": product.get("evidence"),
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
    from cloneone.services.protein_profiling import (
        profile_protein_expression,
        basic_cluster_regions,
    )

    shared = profile_protein_expression(
        document.sequence, domain="eukaryotic", origin="Unknown", host=host_profile
    )
    sequence = shared["sequence"]
    features = shared["features"]
    findings = []

    def add(kind, a, b, note, evidence="Shared sequence screen"):
        findings.append(
            {
                "type": kind,
                "label": sequence[a:b],
                "start": a,
                "end": b,
                "ui_start": a + 1,
                "ui_end": b,
                "interpretation": note,
                "evidence": evidence,
            }
        )

    for pos in features["n_glycosylation_sequons"]:
        add(
            "N-linked glycosylation sequon",
            pos - 1,
            pos + 2,
            "N-X-S/T motif candidate; occupancy is not predicted",
            "Exact motif screen",
        )
    for hit in features["tm_candidates"]:
        add(
            "N-terminal hydrophobic region" if hit["start"] <= 35 else "Hydrophobic/TM-like region",
            hit["start"] - 1,
            hit["end"],
            "Signal/anchor or membrane-segment candidate; cleavage and topology are unresolved.",
        )
    for a, b in basic_cluster_regions(sequence):
        add(
            "Basic-cluster/NLS-like motif",
            a,
            b,
            "Basic cluster candidate; nuclear localization is not established",
        )
    for hit in features["terminal_motifs"]:
        kind = (
            "ER-retention-like motif"
            if "ER retrieval" in hit["name"]
            else "PTS1-like motif"
            if "PTS1" in hit["name"]
            else hit["name"]
        )
        add(kind, hit["start"] - 1, hit["end"], hit["interpretation"])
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


def targeting_finding_rows(envelope: ResultEnvelope) -> list[dict[str, Any]]:
    """The targeting findings as the screens show them, one row per finding."""

    return [
        {
            "Finding": finding.get("type"),
            "Motif/region": finding.get("label"),
            "Coordinates (1-based)": f"{finding.get('ui_start')}–{finding.get('ui_end')}",
            "Interpretation": finding.get("interpretation"),
            "Evidence": finding.get("evidence"),
        }
        for finding in envelope.results.get("findings", [])
    ]


def cassette_check_rows(envelope: ResultEnvelope) -> list[dict[str, Any]]:
    """The cassette checks as the screens show them, one row per check."""

    return [
        {
            "Check": check.get("check"),
            "Status": check.get("status"),
            "Interpretation": check.get("message"),
            "Evidence": check.get("evidence"),
        }
        for check in envelope.results.get("checks", [])
    ]


def cassette_module_rows(envelope: ResultEnvelope) -> list[dict[str, Any]]:
    """The coordinate-assigned modules as the screens show them."""

    return [
        {
            "Module": module.get("label"),
            "Category": module.get("category"),
            "Coordinates (1-based)": f"{module.get('ui_start')}–{module.get('ui_end')}",
            "Strand": module.get("strand"),
            "Host hints": ", ".join(module.get("host_hints") or ()),
            "Evidence": module.get("evidence"),
        }
        for module in envelope.results.get("modules", [])
    ]


def annotation_rows(envelope: ResultEnvelope) -> list[dict[str, Any]]:
    """Coordinate-assigned imported annotations, as the screens show them."""

    return [
        {
            "Feature": item.get("feature"),
            "Type": item.get("type"),
            "Coordinates (1-based)": f"{item.get('ui_start')}–{item.get('ui_end')}",
            "Strand": item.get("strand"),
            "Evidence": item.get("evidence"),
        }
        for item in envelope.results.get("annotations", [])
    ]


def splice_model_rows(models: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """One row per transcript/CDS model."""

    return [
        {
            "Model": model.get("label"),
            "Class": model.get("model_class"),
            "Strand": "+" if model.get("strand") == 1 else "−",
            "Exons": len(model.get("exons") or []),
            "Introns": len(model.get("introns") or []),
            "Joined length (nt)": model.get("joined_length_nt"),
            "Heuristic rank score (not probability)": model.get("heuristic_score"),
            "Evidence": model.get("evidence"),
        }
        for model in models
    ]


def architecture_rows(models: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """Every exon and intron of the given models, in model order."""

    rows: list[dict[str, Any]] = []
    for model in models:
        for exon in model.get("exons", []):
            rows.append(
                {
                    "Model": model.get("label"),
                    "Class": model.get("model_class"),
                    "Component": "Exon",
                    "Number": exon.get("ordinal"),
                    "Coordinates (1-based)": f"{exon.get('ui_start')}–{exon.get('ui_end')}",
                    "Strand": "+" if exon.get("strand") == 1 else "−",
                    "Length (nt)": exon.get("length_nt"),
                    "Region": exon.get("region_class"),
                    "Phase": exon.get("phase"),
                    "Junction": "",
                    "Evidence": exon.get("evidence"),
                }
            )
        for intron in model.get("introns", []):
            rows.append(
                {
                    "Model": model.get("label"),
                    "Class": model.get("model_class"),
                    "Component": "Intron",
                    "Number": intron.get("ordinal"),
                    "Coordinates (1-based)": f"{intron.get('ui_start')}–{intron.get('ui_end')}",
                    "Strand": "+" if intron.get("strand") == 1 else "−",
                    "Length (nt)": intron.get("length_nt"),
                    "Region": "Intron",
                    "Phase": intron.get("phase"),
                    "Junction": (
                        f"{intron.get('donor', '')}-{intron.get('acceptor', '')} · "
                        f"{intron.get('splice_class', '')}"
                    ),
                    "Evidence": intron.get("evidence"),
                }
            )
    return rows


def cds_candidate_rows(candidates: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """The joined CDS/ORF candidates, as the screens show them."""

    return [
        {
            "Candidate": item.get("label"),
            "Class": item.get("candidate_class"),
            "Coordinates (1-based)": f"{item.get('ui_start')}–{item.get('ui_end')}",
            "Coordinate scope": item.get("coordinate_scope"),
            "Strand": "+" if item.get("strand") == 1 else "−",
            "Exons": len(item.get("exons") or []),
            "Introns": len(item.get("introns") or []),
            "Length (nt)": item.get("length_nt"),
            "ATG start": item.get("complete_start"),
            "Terminal stop": item.get("complete_stop"),
            "Length divisible by 3": item.get("in_frame_length"),
            "Kozak core": item.get("kozak_class"),
            "Context": item.get("kozak_context"),
            "Kozak scope": item.get("kozak_scope"),
            "Evidence": item.get("evidence"),
        }
        for item in candidates
    ]


def processing_rows(annotations: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """Imported protein processing and PTM annotations."""

    return [
        {
            "Feature": item.get("feature"),
            "Type": item.get("category"),
            "Coordinates (1-based)": (
                f"{item.get('ui_start')}–{item.get('ui_end')} {item.get('coordinate_unit')}"
            ),
            "Imported detail": item.get("details"),
            "Sequence impact": item.get("impact"),
            "Evidence": item.get("evidence"),
        }
        for item in annotations
    ]


def peptide_product_rows(products: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """The final peptide/product list, as the screens show it."""

    return [
        {
            "Peptide/product": item.get("name"),
            "Type": item.get("product_type"),
            "Coordinates (1-based)": (
                f"{item.get('ui_start')}–{item.get('ui_end')} {item.get('coordinate_unit')}"
            ),
            "Length (aa)": item.get("length_aa"),
            "Interpretation": item.get("impact"),
            "Evidence": item.get("evidence"),
        }
        for item in products
    ]


def polyadenylation_rows(envelope: ResultEnvelope) -> list[dict[str, Any]]:
    """Exact short-motif matches, not confirmed RNA-processing sites."""

    return [
        {
            "Motif": item.get("motif"),
            "Coordinates (1-based)": f"{item.get('ui_start')}–{item.get('ui_end')}",
            "Strand": "+" if item.get("strand") == 1 else "−",
            "Evidence": item.get("evidence"),
        }
        for item in envelope.results.get("polyadenylation_candidates", [])
    ]
