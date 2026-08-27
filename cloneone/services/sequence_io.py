"""Streamlit-independent adapters for CloneOne's validated sequence parsers."""

from __future__ import annotations

import hashlib
from io import BytesIO
from pathlib import Path
from typing import BinaryIO

from cloneone import __version__
from cloneone.core.contracts import (
    FindingSeverity,
    MoleculeType,
    SequenceDocument,
    SourceProvenance,
    ValidationFinding,
)
from sequence_utils import parse_sequence_upload

IUPAC_DNA = frozenset("ACGTRYSWKMBDHVN")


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


def document_from_legacy_record(
    record: dict,
    *,
    original_content: bytes = b"",
    source_method: str = "upload",
    project_name: str = "",
) -> SequenceDocument:
    """Convert an existing parser record without changing its scientific content."""
    sequence = str(record.get("sequence") or "").upper()
    symbols = tuple(sorted(set(sequence) - set("ACGTN")))
    findings = _warning_findings(record)
    unsupported = tuple(symbol for symbol in symbols if symbol not in IUPAC_DNA)
    if symbols:
        findings.append(
            ValidationFinding(
                code="ambiguous_dna_symbols",
                message="The sequence contains ambiguous nucleotide symbols.",
                severity=(FindingSeverity.ERROR if unsupported else FindingSeverity.INFO),
                symbols=symbols,
                metadata={"unsupported_symbols": list(unsupported)},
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
    return SequenceDocument(
        name=str(record.get("name") or Path(filename).stem or "sequence"),
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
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


def parse_uploaded_sequences(
    uploaded_file: BinaryIO | None,
    *,
    source_method: str = "upload",
    project_name: str = "",
) -> list[SequenceDocument]:
    """Parse an upload through the existing parser and return canonical documents."""
    if uploaded_file is None:
        return []
    raw = _content_bytes(uploaded_file)
    records = parse_sequence_upload(uploaded_file)
    return [
        document_from_legacy_record(
            record,
            original_content=raw,
            source_method=source_method,
            project_name=project_name,
        )
        for record in records
    ]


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
    symbols = tuple(sorted(set(normalized) - set("ACGTN")))
    unsupported = tuple(symbol for symbol in symbols if symbol not in IUPAC_DNA)
    findings = []
    if symbols:
        findings.append(
            ValidationFinding(
                code="ambiguous_dna_symbols",
                message="The sequence contains ambiguous nucleotide symbols.",
                severity=(FindingSeverity.ERROR if unsupported else FindingSeverity.INFO),
                symbols=symbols,
                metadata={"unsupported_symbols": list(unsupported)},
            )
        )
    return SequenceDocument(
        name=name,
        sequence=normalized,
        molecule_type=molecule_type,
        topology=topology,
        source=SourceProvenance(method=source_method, parser_version=__version__),
        ambiguous_symbols=symbols,
        findings=findings,
    )
