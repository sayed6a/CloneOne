"""Explicit project persistence for validated sequence and protein results."""

from __future__ import annotations

import re
from pathlib import Path

from cloneone.core.contracts import MoleculeType
from cloneone.legacy.project_repository import (
    copy_number_path,
    project_info,
    proposed_fasta_path,
    repair_project,
)
from cloneone.services.sequence_io import IUPAC_DNA, IUPAC_PROTEIN
from cloneone.services.sequence_operations import (
    SequenceOperation,
    fasta_export,
    normalize_iupac_dna,
)


def fasta_record_text(
    sequence: str,
    *,
    record_name: str,
    molecule_type: MoleculeType | str,
    description: str = "",
) -> str:
    """Create a validated DNA or protein FASTA record without losing ambiguity symbols."""
    molecule_type = (
        molecule_type
        if isinstance(molecule_type, MoleculeType)
        else MoleculeType(str(molecule_type))
    )
    normalized = "".join(str(sequence or "").split()).upper()
    alphabet = IUPAC_DNA if molecule_type is MoleculeType.DNA else IUPAC_PROTEIN
    if molecule_type not in {MoleculeType.DNA, MoleculeType.PROTEIN}:
        raise ValueError("Project FASTA export currently supports DNA or protein records.")
    unsupported = sorted(set(normalized) - alphabet)
    if not normalized or unsupported:
        suffix = f" Unsupported symbol(s): {', '.join(unsupported)}." if unsupported else ""
        raise ValueError(f"Enter a non-empty valid {molecule_type.value} sequence.{suffix}")
    clean_name = re.sub(r"\s+", "_", str(record_name or "cloneone_sequence").strip())
    clean_description = str(description or "").replace("\n", " ").strip()
    header = clean_name + (f" {clean_description}" if clean_description else "")
    lines = [normalized[index:index + 80] for index in range(0, len(normalized), 80)]
    return f">{header}\n" + "\n".join(lines) + "\n"


def save_project_fasta_record(
    root: str | Path,
    project_name: str,
    filename: str,
    sequence: str,
    *,
    record_name: str,
    molecule_type: MoleculeType | str,
    description: str = "",
    collision: str = "copy",
) -> Path:
    """Save a validated FASTA record only after an explicit user action."""
    content = fasta_record_text(
        sequence,
        record_name=record_name,
        molecule_type=molecule_type,
        description=description,
    )
    info = project_info(root, project_name, create_missing=True)
    suffix = ".faa" if MoleculeType(molecule_type) is MoleculeType.PROTEIN else ".fasta"
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", Path(str(filename or "sequence")).stem).strip("._")
    target = info.path / f"{stem or 'sequence'}{suffix}"
    if target.exists():
        if collision == "replace":
            pass
        elif collision == "copy":
            target = copy_number_path(target)
        else:
            raise FileExistsError(target.name)
    target.write_text(content, encoding="utf-8")
    repair_project(root, project_name)
    return target


def save_iupac_fasta(
    root: str | Path,
    project_name: str,
    filename: str,
    sequence: str,
    *,
    record_name: str,
    operation: SequenceOperation | str,
    collision: str = "copy",
) -> Path:
    """Save a validated IUPAC DNA result; never overwrite unless explicitly requested."""
    normalize_iupac_dna(sequence)
    project_info(root, project_name, create_missing=True)
    target = proposed_fasta_path(root, project_name, None, filename)
    if target.exists():
        if collision == "replace":
            pass
        elif collision == "copy":
            target = copy_number_path(target)
        else:
            raise FileExistsError(target.name)
    target.write_text(fasta_export(record_name, operation, sequence), encoding="utf-8")
    repair_project(root, project_name)
    return target
