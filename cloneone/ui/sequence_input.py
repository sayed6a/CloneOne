"""Shared sequence input and validation interface for CloneOne Basic Tools."""

from __future__ import annotations

import streamlit as st

from cloneone.core.contracts import FindingSeverity, SequenceDocument
from cloneone.services.sequence_io import (
    parse_pasted_sequences,
    parse_project_sequence,
    parse_uploaded_sequences,
)
from cloneone.ui.project_directory import active_project_name, workspace_root
from project_repository import list_files
from sequence_utils import SEQUENCE_UPLOAD_EXTENSIONS

INPUT_DOCS_KEY = "shared_sequence_documents_v2138"
INPUT_SOURCE_KEY = "shared_sequence_source_v2138"
SUPPORTED_SUFFIXES = frozenset(f".{item.lower()}" for item in SEQUENCE_UPLOAD_EXTENSIONS)


def set_shared_input(documents: list[SequenceDocument], *, source_label: str) -> None:
    st.session_state[INPUT_DOCS_KEY] = documents
    st.session_state[INPUT_SOURCE_KEY] = source_label


def _load_documents(documents: list[SequenceDocument], source_label: str) -> None:
    if not documents:
        raise ValueError("No biological sequence record was found in this input.")
    set_shared_input(documents, source_label=source_label)


def _render_source_controls(key_prefix: str) -> None:
    method = st.radio(
        "Sequence source",
        ("Paste sequence", "Upload file", "Active project"),
        horizontal=True,
        key=f"{key_prefix}_source_method",
    )

    if method == "Paste sequence":
        name = st.text_input(
            "Sequence name",
            value="pasted_sequence",
            key=f"{key_prefix}_paste_name",
        )
        pasted = st.text_area(
            "Paste DNA sequence or FASTA",
            height=160,
            placeholder=">sequence_name\nATGCRYSWKMBDHVN",
            key=f"{key_prefix}_paste_text",
            help="Whitespace and line numbering are ignored. Unsupported symbols are reported.",
        )
        if st.button(
            "Load pasted sequence",
            type="primary",
            use_container_width=True,
            key=f"{key_prefix}_load_paste",
        ):
            try:
                _load_documents(parse_pasted_sequences(pasted, name=name), "Pasted sequence")
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
                st.error(str(exc))

    elif method == "Upload file":
        uploaded = st.file_uploader(
            "Upload a sequence file",
            type=SEQUENCE_UPLOAD_EXTENSIONS,
            key=f"{key_prefix}_upload",
            help="FASTA, multi-record FASTA, GenBank/ApE, EMBL, TXT/SEQ and SnapGene .dna.",
        )
        if st.button(
            "Load uploaded file",
            type="primary",
            use_container_width=True,
            disabled=uploaded is None,
            key=f"{key_prefix}_load_upload",
        ):
            try:
                _load_documents(parse_uploaded_sequences(uploaded), "Uploaded file")
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
                st.error(str(exc))

    else:
        project_name = active_project_name()
        if not project_name:
            st.info("Select an active project in Project Directory before using project input.")
            return
        files = [
            path
            for path in list_files(workspace_root(), project_name, None, fasta_only=False)
            if path.suffix.lower() in SUPPORTED_SUFFIXES
        ]
        if not files:
            st.info(f"No compatible sequence files are saved in project '{project_name}'.")
            return
        labels = {f"{path.name} — {path.stat().st_size:,} bytes": path for path in files}
        selected_label = st.selectbox(
            "Project sequence file",
            tuple(labels),
            key=f"{key_prefix}_project_file",
        )
        if st.button(
            "Load project sequence",
            type="primary",
            use_container_width=True,
            key=f"{key_prefix}_load_project",
        ):
            try:
                selected_path = labels[selected_label]
                _load_documents(
                    parse_project_sequence(selected_path, project_name=project_name),
                    f"Active project: {project_name}",
                )
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
                st.error(str(exc))


def _render_findings(document: SequenceDocument) -> None:
    for finding in document.findings:
        renderer = {
            FindingSeverity.ERROR: st.error,
            FindingSeverity.WARNING: st.warning,
            FindingSeverity.INFO: st.info,
        }[finding.severity]
        renderer(finding.message)


def render_shared_sequence_input(
    *,
    key_prefix: str,
    accepted_molecule: str = "DNA",
) -> SequenceDocument | None:
    """Render the shared input surface and return the explicitly selected record."""
    with st.container(border=True):
        st.markdown("### 1. Sequence input")
        _render_source_controls(key_prefix)

        documents = st.session_state.get(INPUT_DOCS_KEY, [])
        if not documents:
            st.caption("No sequence is loaded.")
            return None

        options = {
            f"{document.name} — {document.length:,} {document.molecule_type.value} symbols": document
            for document in documents
        }
        selected_label = st.selectbox(
            "Loaded sequence record",
            tuple(options),
            key=f"{key_prefix}_loaded_record",
            help="Multi-record files remain separate; select the record to analyse.",
        )
        document = options[selected_label]
        st.markdown("#### Input summary")
        summary_columns = st.columns(4)
        summary_columns[0].metric("Molecule", document.molecule_type.value)
        summary_columns[1].metric("Length", f"{document.length:,}")
        summary_columns[2].metric("Format", document.source.format or "in-memory")
        summary_columns[3].metric("Topology", document.topology)
        source_name = document.source.filename or st.session_state.get(
            INPUT_SOURCE_KEY,
            document.source.method,
        )
        st.caption(f"Source: {source_name} · Internal coordinates: 0-based half-open")
        if document.features:
            st.caption(f"{len(document.features)} source annotation(s) preserved in the input record.")
        if document.ambiguous_symbols:
            st.caption("Ambiguous symbols: " + ", ".join(document.ambiguous_symbols))
        _render_findings(document)
        if document.molecule_type.value != accepted_molecule:
            st.error(f"This tool accepts {accepted_molecule} input; detected {document.molecule_type.value}.")
        return document
