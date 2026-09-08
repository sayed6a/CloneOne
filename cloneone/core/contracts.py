"""Stable scientific data contracts shared by CloneOne services.

These records are independent from Streamlit.  They preserve source provenance,
make coordinate and evidence semantics explicit, and provide JSON-compatible
serialization without forcing existing scientific engines to change behavior.
"""

from __future__ import annotations

import base64
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from enum import Enum
from typing import Any
from uuid import uuid4


def _identifier(prefix: str) -> str:
    return f"{prefix}_{uuid4().hex[:12]}"


class MoleculeType(str, Enum):
    DNA = "DNA"
    RNA = "RNA"
    PROTEIN = "protein"
    UNKNOWN = "unknown"


class EvidenceKind(str, Enum):
    DIRECT_CALCULATION = "direct_sequence_calculation"
    DATABASE_ANNOTATION = "database_annotation"
    IMPORTED_ANNOTATION = "imported_annotation"
    MOTIF_PREDICTION = "motif_based_prediction"
    MODEL_PREDICTION = "model_based_prediction"
    AI_RECOMMENDATION = "ai_assisted_recommendation"


class FindingSeverity(str, Enum):
    INFO = "info"
    WARNING = "warning"
    ERROR = "error"


def _json_value(value: Any) -> Any:
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, dict):
        return {str(key): _json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(item) for item in value]
    return value


@dataclass(frozen=True)
class ValidationFinding:
    code: str
    message: str
    severity: FindingSeverity = FindingSeverity.WARNING
    position: int | None = None
    symbols: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return _json_value(asdict(self))


@dataclass(frozen=True)
class SourceProvenance:
    method: str
    filename: str = ""
    format: str = ""
    parser: str = ""
    parser_version: str = ""
    sha256: str = ""
    size_bytes: int = 0
    project_name: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return _json_value(asdict(self))


@dataclass
class SequenceDocument:
    name: str
    sequence: str
    molecule_type: MoleculeType = MoleculeType.UNKNOWN
    topology: str = "linear"
    source: SourceProvenance = field(default_factory=lambda: SourceProvenance("unknown"))
    record_id: str = field(default_factory=lambda: _identifier("seqdoc"))
    description: str = ""
    features: list[dict[str, Any]] = field(default_factory=list)
    annotations: dict[str, Any] = field(default_factory=dict)
    dbxrefs: list[str] = field(default_factory=list)
    ambiguous_symbols: tuple[str, ...] = ()
    findings: list[ValidationFinding] = field(default_factory=list)
    original_content: bytes = field(default=b"", repr=False)

    def __post_init__(self) -> None:
        self.sequence = str(self.sequence or "").upper()
        topology = str(self.topology or "linear").lower()
        self.topology = topology if topology in {"linear", "circular"} else "linear"
        if not isinstance(self.molecule_type, MoleculeType):
            try:
                self.molecule_type = MoleculeType(str(self.molecule_type))
            except ValueError:
                self.molecule_type = MoleculeType.UNKNOWN

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def is_valid(self) -> bool:
        return bool(self.sequence) and not any(
            finding.severity is FindingSeverity.ERROR for finding in self.findings
        )

    def to_dict(self, *, include_original: bool = False) -> dict[str, Any]:
        data = {
            "record_id": self.record_id,
            "name": self.name,
            "sequence": self.sequence,
            "length": self.length,
            "molecule_type": self.molecule_type,
            "topology": self.topology,
            "description": self.description,
            "features": self.features,
            "annotations": self.annotations,
            "dbxrefs": self.dbxrefs,
            "ambiguous_symbols": self.ambiguous_symbols,
            "findings": [finding.to_dict() for finding in self.findings],
            "source": self.source.to_dict(),
        }
        if include_original:
            data["original_content_base64"] = base64.b64encode(self.original_content).decode("ascii")
        return _json_value(data)


@dataclass(frozen=True)
class ReferenceRecord:
    source_id: str
    title: str
    citation: str = ""
    doi: str = ""
    url: str = ""
    accessed_on: str = ""
    licence: str = ""

    def to_dict(self) -> dict[str, Any]:
        return _json_value(asdict(self))


@dataclass(frozen=True)
class EvidenceRecord:
    kind: EvidenceKind
    statement: str
    method: str = ""
    source_id: str = ""
    confidence: float | None = None
    limitations: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return _json_value(asdict(self))


@dataclass
class ResultEnvelope:
    tool_id: str
    method_version: str
    input_ids: list[str]
    results: dict[str, Any]
    settings: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    evidence: list[EvidenceRecord] = field(default_factory=list)
    references: list[ReferenceRecord] = field(default_factory=list)
    export_targets: list[str] = field(default_factory=list)
    handoff_targets: list[str] = field(default_factory=list)
    result_id: str = field(default_factory=lambda: _identifier("result"))
    created_at: str = field(default_factory=lambda: datetime.now(UTC).isoformat())

    def to_dict(self) -> dict[str, Any]:
        return _json_value({
            "result_id": self.result_id,
            "created_at": self.created_at,
            "tool_id": self.tool_id,
            "method_version": self.method_version,
            "input_ids": self.input_ids,
            "settings": self.settings,
            "results": self.results,
            "warnings": self.warnings,
            "evidence": [item.to_dict() for item in self.evidence],
            "references": [item.to_dict() for item in self.references],
            "export_targets": self.export_targets,
            "handoff_targets": self.handoff_targets,
        })
