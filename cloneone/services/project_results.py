"""Explicit project persistence for validated Stage 3 sequence results."""

from __future__ import annotations

from pathlib import Path

from cloneone.services.sequence_operations import (
    SequenceOperation,
    fasta_export,
    normalize_iupac_dna,
)
from project_repository import copy_number_path, project_info, proposed_fasta_path, repair_project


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
