"""Streamlit-independent adapters for CloneOne's validated sequence parsers."""

from __future__ import annotations

import hashlib
import re
from collections.abc import Iterable
from copy import deepcopy
from dataclasses import replace
from io import BytesIO
from pathlib import Path
from typing import BinaryIO

from Bio import SeqIO

from cloneone import __version__
from cloneone.core.contracts import (
    FindingSeverity,
    MoleculeType,
    SequenceDocument,
    SourceProvenance,
    ValidationFinding,
)
from cloneone.legacy.sequence_utils import parse_sequence_upload

IUPAC_DNA = frozenset("ACGTRYSWKMBDHVN")
IUPAC_RNA = frozenset("ACGURYSWKMBDHVN")
IUPAC_PROTEIN = frozenset("ABCDEFGHIKLMNPQRSTVWXYZ*OUJ")


def sequence_metadata(record: SequenceDocument | dict) -> dict:
    """Resolve explicit metadata without guessing taxonomy from DNA or filenames."""
    data = record.to_dict() if isinstance(record, SequenceDocument) else record or {}
    annotations = data.get("annotations") or {}
    identity = annotations.get("display_identity") or {}
    description = str(data.get("description") or "")
    header = {k.casefold(): v.strip() for k, v in
              re.findall(r"\[([A-Za-z_]+)=([^\]]+)\]", description)}
    def first(value):
        values = value if isinstance(value, (list, tuple)) else [value]
        return next((str(v).strip() for v in values if v is not None and str(v).strip()), "")
    selected = data.get("selected_feature")
    features = [selected] if selected else list(data.get("features") or [])
    genes = []
    for feature in features:
        if not feature or str(feature.get("type", "")).casefold() not in {"gene", "cds"}:
            continue
        qualifiers = feature.get("qualifiers") or {}
        gene = first(qualifiers.get("gene")) or first(qualifiers.get("locus_tag"))
        if gene and gene not in genes:
            genes.append(gene)
    gn = re.search(r"(?:^|\s)GN=([^\s]+)", description)
    os_match = re.search(r"(?:^|\s)OS=(.*?)(?=\s(?:OX|GN|PE|SV)=|$)", description)
    gene = (identity.get("gene_name") or (genes[0] if len(genes) == 1 else "")
            or first(annotations.get("gene")) or header.get("gene", "")
            or (gn.group(1) if gn else ""))
    organism = (identity.get("organism") or first(annotations.get("organism"))
                or header.get("organism", "") or (os_match.group(1).strip() if os_match else ""))
    if not organism and not identity.get("user_override"):
        for feature in data.get("features") or []:
            if str(feature.get("type", "")).casefold() == "source":
                organism = first((feature.get("qualifiers") or {}).get("organism"))
                if organism:
                    break
    if identity.get("user_override"):
        organism = str(identity.get("organism", ""))
    record_name = str(data.get("name") or "").strip()
    generic = {"sequence", "pasted_sequence", "record", "unknown", "<unknown>", ""}
    display_name = identity.get("display_name") or gene or record_name
    return {"gene_name": str(gene), "organism": str(organism),
            "display_name": str(display_name), "original_name": identity.get("original_name", record_name),
            "name_source": "user" if identity.get("user_override") else "annotation/header" if gene else "record identifier",
            "needs_name": not gene and record_name.casefold() in generic,
            "multiple_genes": len(genes) > 1}


def rename_sequence_document(document: SequenceDocument, name: str, organism: str) -> SequenceDocument:
    """Create an identity revision; original bytes/features remain untouched."""
    name = " ".join(str(name or "").split())
    organism = " ".join(str(organism or "").split())
    if not name or len(name) > 120 or len(organism) > 200:
        raise ValueError("Enter a sequence name (up to 120 characters) and an organism (up to 200 characters).")
    out = deepcopy(document)
    current = sequence_metadata(document)
    prior = document.annotations.get("display_identity") or {}
    source_id = prior.get("source_record_id", document.record_id)
    out.name = name
    out.annotations["display_identity"] = {
        "display_name": name, "gene_name": name, "organism": organism,
        "original_name": current["original_name"], "source_record_id": source_id,
        "user_override": True,
    }
    signature = hashlib.sha256((name + "\0" + organism).encode()).hexdigest()[:12]
    out.record_id = source_id + ":identity:" + signature
    return out


class _UploadBytes(BytesIO):
    """Minimal upload object accepted by the existing parser."""

    def __init__(self, data: bytes, name: str) -> None:
        super().__init__(data)
        self.name = name

    def getvalue(self) -> bytes:
        return super().getvalue()


def _content_bytes(uploaded_file: BinaryIO) -> bytes:
    raw = uploaded_file.getvalue()
    return raw if isinstance(raw, bytes) else str(raw).encode("utf-8")


def _warning_findings(record: dict) -> list[ValidationFinding]:
    findings: list[ValidationFinding] = []
    warnings = [record.get("parse_warning", "")]
    warnings.append((record.get("snapgene") or {}).get("annotation_warning", ""))
    for index, message in enumerate(dict.fromkeys(str(item) for item in warnings if item)):
        findings.append(
            ValidationFinding(
                code=f"parser_warning_{index + 1}",
                message=message,
                severity=FindingSeverity.WARNING,
            )
        )
    return findings


def detect_molecule_type(sequence: str) -> MoleculeType:
    """Classify a normalized biological sequence without guessing mixed content."""
    symbols = set(str(sequence or "").upper())
    if not symbols:
        return MoleculeType.UNKNOWN
    if symbols <= IUPAC_DNA and "U" not in symbols:
        return MoleculeType.DNA
    if symbols <= IUPAC_RNA and "T" not in symbols:
        return MoleculeType.RNA
    if {"T", "U"} <= symbols <= (IUPAC_DNA | IUPAC_RNA):
        return MoleculeType.UNKNOWN
    if symbols <= IUPAC_PROTEIN:
        return MoleculeType.PROTEIN
    return MoleculeType.UNKNOWN


def _annotated_molecule_type(record: dict) -> MoleculeType:
    annotation = str((record.get("annotations") or {}).get("molecule_type") or "").lower()
    if "protein" in annotation or "peptide" in annotation:
        return MoleculeType.PROTEIN
    if "rna" in annotation:
        return MoleculeType.RNA
    if "dna" in annotation:
        return MoleculeType.DNA
    return detect_molecule_type(str(record.get("sequence") or ""))


def _symbol_findings(
    sequence: str,
    molecule_type: MoleculeType,
) -> tuple[tuple[str, ...], list[ValidationFinding]]:
    canonical = {
        MoleculeType.DNA: set("ACGTN"),
        MoleculeType.RNA: set("ACGUN"),
        MoleculeType.PROTEIN: set("ACDEFGHIKLMNPQRSTVWY*"),
    }
    supported = {
        MoleculeType.DNA: IUPAC_DNA,
        MoleculeType.RNA: IUPAC_RNA,
        MoleculeType.PROTEIN: IUPAC_PROTEIN,
    }
    symbols = tuple(sorted(set(sequence) - canonical.get(molecule_type, set())))
    findings: list[ValidationFinding] = []
    invalid = tuple(sorted(set(sequence) - supported.get(molecule_type, frozenset())))
    if molecule_type is MoleculeType.UNKNOWN:
        findings.append(
            ValidationFinding(
                code="unknown_molecule_type",
                message="CloneOne could not classify this content as DNA, RNA or protein.",
                severity=FindingSeverity.ERROR,
                symbols=tuple(sorted(set(sequence))),
            )
        )
    elif symbols:
        label = molecule_type.value
        findings.append(
            ValidationFinding(
                code=f"ambiguous_{label.lower()}_symbols",
                message=f"The sequence contains ambiguous {label} symbols.",
                severity=(FindingSeverity.ERROR if invalid else FindingSeverity.INFO),
                symbols=symbols,
                metadata={"unsupported_symbols": list(invalid)},
            )
        )
    return symbols, findings


def document_from_legacy_record(
    record: dict,
    *,
    original_content: bytes = b"",
    source_method: str = "upload",
    project_name: str = "",
) -> SequenceDocument:
    """Convert an existing parser record without changing its scientific content."""
    sequence = str(record.get("sequence") or "").upper()
    molecule_type = _annotated_molecule_type(record)

    normalized_rna = (
        molecule_type is MoleculeType.RNA
        and 'T' in sequence
        and set(sequence) <= IUPAC_DNA
    )
    if normalized_rna:
        # INSDC RNA records commonly serialize their sequence using DNA letters.
        # Preserve the uploaded bytes while making the molecule/alphabet contract explicit.
        sequence = sequence.replace('T', 'U')

    symbols, symbol_findings = _symbol_findings(sequence, molecule_type)
    findings = _warning_findings(record)
    findings.extend(symbol_findings)

    if normalized_rna:
        findings.append(
            ValidationFinding(
                code='annotated_rna_t_to_u',
                message=(
                    'Imported RNA annotation uses T notation; represented as U '
                    'without changing coordinates. Original upload is retained.'
                ),
                severity=FindingSeverity.INFO,
            )
        )


    filename = str(record.get("source_filename") or "")
    source_metadata = {}
    if record.get("snapgene"):
        source_metadata["snapgene"] = dict(record["snapgene"])

    source = SourceProvenance(
        method=source_method,
        filename=filename,
        format=str(record.get("format") or ""),
        parser="CloneOne sequence_utils.parse_sequence_upload",
        parser_version=__version__,
        sha256=hashlib.sha256(original_content).hexdigest() if original_content else "",
        size_bytes=len(original_content),
        project_name=project_name,
        metadata=source_metadata,
    )
    document = SequenceDocument(
        name=str(record.get("name") or Path(filename).stem or "sequence"),
        sequence=sequence,
        molecule_type=molecule_type,
        topology=str(record.get("topology") or "linear"),
        source=source,
        description=str(record.get("description") or ""),
        features=list(record.get("features") or []),
        annotations=dict(record.get("annotations") or {}),
        dbxrefs=list(record.get("dbxrefs") or []),
        ambiguous_symbols=symbols,
        findings=findings,
        original_content=original_content,
    )
    metadata = sequence_metadata(record)
    if metadata["gene_name"]:
        document.name = metadata["display_name"]
    document.annotations.setdefault("display_identity", {
        "display_name": document.name, "gene_name": metadata["gene_name"],
        "organism": metadata["organism"], "original_name": metadata["original_name"],
        "source_record_id": document.record_id, "user_override": False,
    })
    return document


def parse_uploaded_sequences(
    uploaded_file: BinaryIO | Iterable[BinaryIO] | None,
    *,
    source_method: str = "upload",
    project_name: str = "",
) -> list[SequenceDocument]:
    """Parse an upload through the existing parser and return canonical documents."""
    if uploaded_file is None:
        return []
    if isinstance(uploaded_file, (list, tuple)):
        documents: list[SequenceDocument] = []
        for item in uploaded_file:
            documents.extend(
                parse_uploaded_sequences(
                    item,
                    source_method=source_method,
                    project_name=project_name,
                )
            )
        return documents
    raw = _content_bytes(uploaded_file)
    records = parse_sequence_upload(uploaded_file)
    documents = [
        document_from_legacy_record(
            record,
            original_content=raw,
            source_method=source_method,
            project_name=project_name,
        )
        for record in records
    ]
    filename = str(getattr(uploaded_file, "name", "sequence") or "sequence")
    extension = Path(filename).suffix.lower()
    if not documents and extension in {
        ".txt",
        ".seq",
        ".faa",
        ".aa",
        ".pep",
        ".prot",
        ".protein",
        "",
    }:
        fallback_text = raw.decode("utf-8", errors="replace")
        if extension in {".faa", ".aa", ".pep", ".prot", ".protein"} and fallback_text.lstrip().startswith(">"):
            records = list(SeqIO.parse(BytesIO(raw), "fasta"))
            return [
                document_from_legacy_record(
                    {
                        "name": getattr(record, "name", "protein") or "protein",
                        "record_id": getattr(record, "id", "") or "",
                        "description": getattr(record, "description", "") or "",
                        "sequence": str(record.seq),
                        "format": "Protein FASTA",
                        "source_filename": filename,
                        "annotations": {},
                        "features": [],
                    },
                    original_content=raw,
                    source_method=source_method,
                    project_name=project_name,
                )
                for record in records
            ]
        fallback = parse_pasted_sequences(
            fallback_text,
            name=Path(filename).stem or "sequence",
        )
        for document in fallback:
            document.source = SourceProvenance(
                method=source_method,
                filename=filename,
                format="Plain biological sequence",
                parser="CloneOne strict pasted-sequence parser",
                parser_version=__version__,
                sha256=hashlib.sha256(raw).hexdigest(),
                size_bytes=len(raw),
                project_name=project_name,
            )
        return fallback
    return documents


def parse_project_sequence(path: str | Path, *, project_name: str = "") -> list[SequenceDocument]:
    """Parse a project file with the same adapter used for browser uploads."""
    source_path = Path(path)
    raw = source_path.read_bytes()
    upload = _UploadBytes(raw, source_path.name)
    return parse_uploaded_sequences(
        upload,
        source_method="project_file",
        project_name=project_name,
    )


def document_from_sequence(
    sequence: str,
    *,
    name: str = "sequence",
    molecule_type: MoleculeType = MoleculeType.DNA,
    topology: str = "linear",
    source_method: str = "pasted_sequence",
) -> SequenceDocument:
    """Create a canonical in-memory document for future non-file inputs."""
    normalized = "".join(str(sequence or "").split()).upper()
    if molecule_type is MoleculeType.UNKNOWN:
        molecule_type = detect_molecule_type(normalized)
    symbols, findings = _symbol_findings(normalized, molecule_type)
    return SequenceDocument(
        name=name,
        sequence=normalized,
        molecule_type=molecule_type,
        topology=topology,
        source=SourceProvenance(method=source_method, parser_version=__version__),
        ambiguous_symbols=symbols,
        findings=findings,
    )


def parse_pasted_sequences(text: str, *, name: str = "pasted_sequence") -> list[SequenceDocument]:
    """Parse pasted FASTA or a strictly delimited raw biological sequence.

    A leading ``>`` line is metadata, never sequence. Whitespace, line breaks,
    line numbering and common alignment-gap characters are ignored in pasted
    sequence bodies before molecule classification and validation.
    """
    raw_text = str(text or "")
    if not raw_text.strip():
        return []
    raw = raw_text.encode("utf-8")
    if raw_text.lstrip().startswith(">"):
        fasta_lines: list[str] = []
        for line in raw_text.lstrip().splitlines():
            if line.lstrip().startswith(">"):
                fasta_lines.append(">" + line.lstrip()[1:].strip())
            else:
                fasta_lines.append(re.sub(r"[\s\d.\-]+", "", line))
        normalized_fasta = "\n".join(fasta_lines) + "\n"
        documents = parse_uploaded_sequences(
            _UploadBytes(normalized_fasta.encode("utf-8"), f"{name or 'pasted_sequence'}.fasta"),
            source_method="pasted_sequence",
        )
        for document in documents:
            document.original_content = raw
            document.source = replace(
                document.source,
                sha256=hashlib.sha256(raw).hexdigest(),
                size_bytes=len(raw),
            )
        return documents

    # Only explicitly labelled metadata is removed. Never mine prose for DNA letters.
    metadata = {}
    sequence_lines = []
    for line in raw_text.splitlines():
        match = re.match(r"^\s*[;#]?\s*(gene|name|organism|source|description|sequence)\s*[:=]\s*(.*?)\s*$", line, re.IGNORECASE)
        if match and match[1].casefold() != "sequence":
            metadata[match[1].casefold()] = match[2]
        else:
            sequence_lines.append(match[2] if match else line)
    normalized = re.sub(r"[\s\d.\-]+", "", "\n".join(sequence_lines)).upper()
    molecule_type = detect_molecule_type(normalized)
    document = document_from_sequence(
        normalized,
        name=name or "pasted_sequence",
        molecule_type=molecule_type,
        source_method="pasted_sequence",
    )
    document.original_content = raw
    if metadata:
        document.description = metadata.get("description", "")
        document.annotations.update({"gene": metadata.get("gene", ""),
            "organism": metadata.get("organism", metadata.get("source", ""))})
        document.name = metadata.get("gene") or metadata.get("name") or document.name
    document.source = SourceProvenance(
        method="pasted_sequence",
        format="Pasted text",
        parser="CloneOne strict pasted-sequence parser",
        parser_version=__version__,
        sha256=hashlib.sha256(raw).hexdigest(),
        size_bytes=len(raw),
    )
    return [document]


def parse_single_nucleotide_input(text: str, *, name: str = "pasted_sequence", record: dict | None = None) -> tuple[str, dict | None]:
    """Canonical single-record adapter for existing legacy DNA text fields."""
    if not str(text or "").strip():
        return "", record
    documents = parse_pasted_sequences(text, name=name)
    if len(documents) != 1:
        raise ValueError("Select one sequence record for this field; multiple FASTA records cannot be concatenated.")
    document = documents[0]
    if record and document.sequence == str(record.get("selected_sequence", record.get("sequence", ""))).upper():
        data = deepcopy(record)
    else:
        data = {"name":document.name, "description":document.description,
            "sequence":document.sequence, "features":[], "annotations":deepcopy(document.annotations),
            "format":document.source.format, "topology":"linear", "source_filename":""}
        if record and record.get("features"):
            data["annotation_warning"] = "Sequence changed after import; original feature coordinates require revalidation."
    return document.sequence, data
