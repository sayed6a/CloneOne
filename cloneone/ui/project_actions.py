"""Shared explicit project-save actions for Basic Tools."""

from __future__ import annotations

from pathlib import Path

import streamlit as st

from cloneone.core.contracts import MoleculeType
from cloneone.services.project_results import save_project_fasta_record
from cloneone.ui.project_directory import (
    ACTIVE_PROJECT_KEY,
    LEGACY_PROJECT_KEY,
    active_project_name,
    workspace_root,
)


def save_sequence_to_active_project(
    *,
    filename: str,
    sequence: str,
    record_name: str,
    molecule_type: MoleculeType,
    description: str,
) -> tuple[str, Path]:
    """Save on explicit action, creating Untitled lazily only when required."""
    active = active_project_name()
    project_name = active or "Untitled"
    path = save_project_fasta_record(
        workspace_root(),
        project_name,
        filename,
        sequence,
        record_name=record_name,
        molecule_type=molecule_type,
        description=description,
        collision="copy",
    )
    if not active:
        st.session_state[ACTIVE_PROJECT_KEY] = project_name
        st.session_state[LEGACY_PROJECT_KEY] = project_name
    return project_name, path
