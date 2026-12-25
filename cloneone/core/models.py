from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Optional
from uuid import uuid4


def _id(prefix: str) -> str:
    return f"{prefix}_{uuid4().hex[:12]}"


@dataclass(frozen=True)
class SequenceChange:
    start: int
    end: int
    original: str
    replacement: str
    category: str
    reason: str
    source_module: str = "core"
    protein_effect: Optional[str] = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class SequenceRecord:
    name: str
    sequence: str
    molecule_type: str = "DNA"
    topology: str = "linear"
    record_id: str = field(default_factory=lambda: _id("seq"))
    parent_id: Optional[str] = None
    features: list[dict[str, Any]] = field(default_factory=list)
    changes: list[SequenceChange] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)

    def child(self, *, name: str, sequence: str, changes: list[SequenceChange] | None = None,
              metadata: dict[str, Any] | None = None) -> "SequenceRecord":
        return SequenceRecord(
            name=name,
            sequence=sequence,
            molecule_type=self.molecule_type,
            topology=self.topology,
            parent_id=self.record_id,
            features=list(self.features),
            changes=list(changes or []),
            metadata={**self.metadata, **(metadata or {})},
        )

    def to_dict(self) -> dict[str, Any]:
        out=asdict(self)
        out["changes"]=[c.to_dict() if hasattr(c,"to_dict") else c for c in self.changes]
        return out


@dataclass
class ConstructRecord:
    name: str
    sequence_record: SequenceRecord
    components: list[dict[str, Any]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    construct_id: str = field(default_factory=lambda: _id("construct"))
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "construct_id": self.construct_id,
            "name": self.name,
            "sequence_record": self.sequence_record.to_dict(),
            "components": self.components,
            "warnings": self.warnings,
            "metadata": self.metadata,
        }
