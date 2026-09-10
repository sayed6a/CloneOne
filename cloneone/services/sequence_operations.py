"""Auditable low-risk sequence operations and typed hand-offs for Stage 3."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any

from cloneone import __version__
from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    FindingSeverity,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
    SourceProvenance,
    ValidationFinding,
)
from cloneone.core.coordinates import to_ui_interval
from cloneone.services.sequence_io import IUPAC_DNA


class SequenceOperation(str, Enum):
    COMPLEMENT = "Complement"
    REVERSE = "Reverse"
    REVERSE_COMPLEMENT = "Reverse complement"


_COMPLEMENT = str.maketrans(
    {
        "A": "T",
        "T": "A",
        "C": "G",
        "G": "C",
        "R": "Y",
        "Y": "R",
        "S": "S",
        "W": "W",
        "K": "M",
        "M": "K",
        "B": "V",
        "V": "B",
        "D": "H",
        "H": "D",
        "N": "N",
    }
)


@dataclass(frozen=True)
class SequenceHandoff:
    """A typed, lossless transfer of one generated sequence to another tool."""

    source_tool: str
    target_tool: str
    operation: SequenceOperation
    parent_result_id: str
    parent_record_id: str
    document: SequenceDocument
    coordinate_system: str = "0-based half-open"

    def to_dict(self) -> dict[str, Any]:
        return {
            "source_tool": self.source_tool,
            "target_tool": self.target_tool,
            "operation": self.operation.value,
            "parent_result_id": self.parent_result_id,
            "parent_record_id": self.parent_record_id,
            "coordinate_system": self.coordinate_system,
            "document": self.document.to_dict(),
        }


def normalize_iupac_dna(sequence: str) -> str:
    """Normalize case/whitespace and reject every non-IUPAC DNA symbol."""
    normalized = "".join(str(sequence or "").split()).upper()
    if not normalized:
        raise ValueError("Enter a non-empty DNA sequence.")
    unsupported = sorted(set(normalized) - IUPAC_DNA)
    if unsupported:
        raise ValueError(f"Unsupported DNA symbol(s): {', '.join(unsupported)}")
    return normalized


def complement_iupac(sequence: str) -> str:
    return normalize_iupac_dna(sequence).translate(_COMPLEMENT)


def reverse_iupac(sequence: str) -> str:
    return normalize_iupac_dna(sequence)[::-1]


def reverse_complement_iupac(sequence: str) -> str:
    return complement_iupac(sequence)[::-1]


def map_interval_to_output(
    operation: SequenceOperation | str,
    start: int,
    end: int,
    sequence_length: int,
) -> tuple[int, int]:
    """Map a source interval to the result using 0-based half-open coordinates."""
    operation = SequenceOperation(operation)
    if start < 0 or end < start or end > sequence_length:
        raise ValueError("Interval is outside the input sequence.")
    if operation is SequenceOperation.COMPLEMENT:
        return start, end
    return sequence_length - end, sequence_length - start


def _operation_row(operation: SequenceOperation, sequence: str) -> dict[str, Any]:
    if operation is SequenceOperation.COMPLEMENT:
        output = complement_iupac(sequence)
        output_direction = "3′→5′ relative to the displayed input"
        reversed_coordinates = False
    elif operation is SequenceOperation.REVERSE:
        output = reverse_iupac(sequence)
        output_direction = "reversed character order"
        reversed_coordinates = True
    else:
        output = reverse_complement_iupac(sequence)
        output_direction = "5′→3′ opposite strand"
        reversed_coordinates = True
    return {
        "operation": operation.value,
        "input_sequence": sequence,
        "output_sequence": output,
        "sequence_length": len(sequence),
        "output_direction": output_direction,
        "coordinate_transform": {
            "internal_coordinate_system": "0-based half-open",
            "ui_coordinate_system": "1-based inclusive",
            "reversed": reversed_coordinates,
            "full_input_interval": [0, len(sequence)],
            "full_output_interval": [0, len(sequence)],
            "full_ui_interval": list(to_ui_interval(0, len(sequence))),
        },
    }


def run_sequence_operations(
    document: SequenceDocument,
    operations: list[SequenceOperation | str] | tuple[SequenceOperation | str, ...],
) -> ResultEnvelope:
    """Run one or more deterministic sequence operations on a canonical DNA document."""
    if document.molecule_type is not MoleculeType.DNA:
        raise ValueError("Complement and Reverse accepts DNA input only.")
    if not document.is_valid:
        raise ValueError("Resolve the input validation errors before running this tool.")
    sequence = normalize_iupac_dna(document.sequence)
    selected = list(dict.fromkeys(SequenceOperation(operation) for operation in operations))
    if not selected:
        raise ValueError("Select at least one sequence operation.")
    rows = [_operation_row(operation, sequence) for operation in selected]
    return ResultEnvelope(
        tool_id="complement_reverse",
        method_version=__version__,
        input_ids=[document.record_id],
        settings={"operations": [operation.value for operation in selected]},
        results={
            "input_name": document.name,
            "input_molecule_type": document.molecule_type.value,
            "operations": rows,
        },
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Outputs were calculated deterministically from the submitted sequence.",
                method="IUPAC nucleotide complement mapping and exact character-order reversal",
                source_id="nc_iub_nucleotide_symbols_1984",
                limitations=(
                    "This character-level transformation does not predict biological function or "
                    "experimental performance."
                ),
            )
        ],
        references=[
            ReferenceRecord(
                source_id="nc_iub_nucleotide_symbols_1984",
                title="Nomenclature for incompletely specified bases in nucleic acid sequences",
                citation="NC-IUB, Nucleic Acids Research 13(9):3021–3030 (1985)",
                doi="10.1093/nar/13.9.3021",
                url="https://academic.oup.com/nar/article/13/9/3021/2381659",
            )
        ],
        export_targets=["FASTA", "plain_text", "project"],
        handoff_targets=[
            "Complement and Reverse",
            "ORF Finder",
            "Translate",
            "Design Primers",
            "Find Restriction Sites & Map",
            "Illustrate Plasmid/Vector/Multiple CDS",
        ],
    )


def build_sequence_handoff(
    input_document: SequenceDocument,
    envelope: ResultEnvelope,
    operation: SequenceOperation | str,
    *,
    target_tool: str,
) -> SequenceHandoff:
    """Create an output document without silently retaining invalidated annotations."""
    operation = SequenceOperation(operation)
    row = next(
        (
            item
            for item in envelope.results.get("operations", [])
            if item.get("operation") == operation.value
        ),
        None,
    )
    if row is None:
        raise ValueError(f"{operation.value} was not calculated in this result.")
    if target_tool not in envelope.handoff_targets:
        raise ValueError(f"Unsupported hand-off target: {target_tool}")
    output_sequence = str(row["output_sequence"])
    transform = dict(row["coordinate_transform"])
    warnings: list[ValidationFinding] = []
    if input_document.features:
        warnings.append(
            ValidationFinding(
                code="source_features_not_transferred",
                message=(
                    "Source feature annotations were not copied because this sequence operation "
                    "can change base identity or orientation."
                ),
                severity=FindingSeverity.INFO,
            )
        )
    document = SequenceDocument(
        name=f"{input_document.name}_{operation.value.lower().replace(' ', '_')}",
        sequence=output_sequence,
        molecule_type=MoleculeType.DNA,
        topology=input_document.topology,
        source=SourceProvenance(
            method="tool_handoff",
            format="in-memory sequence result",
            parser="CloneOne complement_reverse",
            parser_version=__version__,
            metadata={
                "parent_record_id": input_document.record_id,
                "parent_result_id": envelope.result_id,
                "operation": operation.value,
                "coordinate_transform": transform,
                "upstream_source": input_document.source.to_dict(),
            },
        ),
        description=f"{operation.value} result derived from {input_document.name}",
        annotations={
            "display_direction": row["output_direction"],
            "coordinate_system": "0-based half-open",
            "parent_record_id": input_document.record_id,
            "parent_result_id": envelope.result_id,
        },
        ambiguous_symbols=tuple(sorted(set(output_sequence) - set("ACGTN"))),
        findings=warnings,
    )
    return SequenceHandoff(
        source_tool="Complement and Reverse",
        target_tool=target_tool,
        operation=operation,
        parent_result_id=envelope.result_id,
        parent_record_id=input_document.record_id,
        document=document,
    )


def fasta_export(name: str, operation: SequenceOperation | str, sequence: str) -> str:
    """Create a wrapping FASTA export that retains every validated IUPAC symbol."""
    operation = SequenceOperation(operation)
    normalized = normalize_iupac_dna(sequence)
    safe_name = "_".join(str(name or "sequence").split())
    suffix = operation.value.lower().replace(" ", "_")
    lines = [normalized[index:index + 80] for index in range(0, len(normalized), 80)]
    return f">{safe_name}_{suffix}\n" + "\n".join(lines) + "\n"
