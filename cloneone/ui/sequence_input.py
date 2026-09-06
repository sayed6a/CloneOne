"""Shared sequence input and validation interface for CloneOne Basic Tools."""

from __future__ import annotations

import streamlit as st

from cloneone.core.contracts import FindingSeverity, SequenceDocument
from cloneone.deployment import (
    MEBIBYTE,
    UPLOAD_RESET_MODE_KEY,
    session_upload_bytes,
    unregister_upload_slot,
    upload_role_limit,
)
from cloneone.services.sequence_io import (
    parse_pasted_sequences,
    parse_uploaded_sequences,
)
from cloneone.ui.upload_controls import limited_file_uploader
from sequence_utils import SEQUENCE_UPLOAD_EXTENSIONS

INPUT_DOCS_KEY = "shared_sequence_documents_v2138"
INPUT_SOURCE_KEY = "shared_sequence_source_v2138"
INPUT_CATEGORIES = {
    "Gene of interest / insert — 1 MB": "insert",
    "Plasmid / vector — 1 MB": "plasmid",
    "Genome — 25 MB": "genome",
}


def set_shared_input(documents: list[SequenceDocument], *, source_label: str) -> None:
    st.session_state[INPUT_DOCS_KEY] = documents
    st.session_state[INPUT_SOURCE_KEY] = source_label


def _load_documents(documents: list[SequenceDocument], source_label: str) -> None:
    if not documents:
        raise ValueError("No biological sequence record was found in this input.")
    set_shared_input(documents, source_label=source_label)


def _render_source_controls(
    key_prefix: str,
    default_category: str,
    accepted_molecule: str | tuple[str, ...],
    *,
    accept_multiple_files: bool = False,
) -> None:
    category_labels = tuple(INPUT_CATEGORIES)
    requested_role = str(default_category or "insert").strip().lower()
    default_index = next(
        (
            index
            for index, label in enumerate(category_labels)
            if INPUT_CATEGORIES[label] == requested_role
        ),
        0,
    )
    category_label = st.selectbox(
        "Input category",
        category_labels,
        index=default_index,
        key=f"{key_prefix}_input_category_v2140",
        help="The selected category determines the strict per-file and pasted-input limit.",
    )
    role = INPUT_CATEGORIES[category_label]
    # Clear-all rotates the uploader identity but deliberately preserves the
    # user's selected source mode. A stale reset implementation forced this
    # radio to Upload file, leaving the paste controls out of sync.
    reset_requested = bool(st.session_state.pop(UPLOAD_RESET_MODE_KEY, False))
    method_key = f"{key_prefix}_source_method"
    source_options = ("Paste sequence", "Upload file")
    stored_method = st.session_state.get(method_key)
    previous_method = st.session_state.get(f"{key_prefix}_source_method_previous")
    radio_kwargs = {
        "horizontal": True,
        "key": method_key,
    }
    if stored_method not in source_options:
        radio_kwargs["index"] = 0
    method = st.radio("Sequence source", source_options, **radio_kwargs)
    generation_key = f"{key_prefix}_upload_generation"
    generation = int(st.session_state.get(generation_key, 0))
    if reset_requested and method == "Upload file":
        generation += 1
        st.session_state[generation_key] = generation
    if previous_method in source_options and previous_method != method:
        unregister_upload_slot(st.session_state, f"{key_prefix}_sequence_upload_v2140")
        if method == "Paste sequence":
            for key in list(st.session_state):
                if str(key).startswith(f"{key_prefix}_upload_"):
                    st.session_state.pop(key, None)
        else:
            st.session_state.pop(f"{key_prefix}_paste_name", None)
            st.session_state.pop(f"{key_prefix}_paste_text", None)
        generation += 1
        st.session_state[generation_key] = generation
    # Keep this marker separate from the radio widget so a clear-all reset can
    # preserve the selected mode while still removing stale controls when the
    # user subsequently switches modes.
    st.session_state[f"{key_prefix}_source_method_previous"] = method

    if method == "Paste sequence":
        name = st.text_input(
            "Sequence name",
            value="pasted_sequence",
            key=f"{key_prefix}_paste_name",
        )
        accepted_values = _accepted_molecule_values(accepted_molecule)
        molecule_label = "/".join(value.upper() for value in accepted_values)
        protein_only = {value.casefold() for value in accepted_values} == {"protein"}
        placeholder = (
            ">protein_name\nMKWVTFISLLFLFSSAYSR"
            if protein_only
            else ">sequence_name\nATGCRYSWKMBDHVN"
        )
        help_text = (
            "Paste a protein FASTA or plain amino-acid sequence. Multi-record FASTA remains selectable."
            if protein_only
            else "Whitespace and line numbering are ignored. Unsupported symbols are reported."
        )
        pasted = st.text_area(
            f"Paste {molecule_label} sequence or FASTA",
            height=160,
            placeholder=placeholder,
            key=f"{key_prefix}_paste_text",
            help=help_text,
        )
        if st.button(
            "Load pasted sequence",
            type="primary",
            width="stretch",
            key=f"{key_prefix}_load_paste",
        ):
            try:
                pasted_size = len(str(pasted or "").encode("utf-8"))
                role_limit = upload_role_limit(role)
                if pasted_size > role_limit:
                    raise ValueError(
                        f"{category_label.split(' —', 1)[0]} input is limited to "
                        f"{role_limit // MEBIBYTE} MB."
                    )
                _load_documents(parse_pasted_sequences(pasted, name=name), "Pasted sequence")
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
                st.error(str(exc))

    else:
        uploaded = limited_file_uploader(
            "Upload a sequence file",
            role=role,
            slot=f"{key_prefix}_sequence_upload_v2140",
            type=SEQUENCE_UPLOAD_EXTENSIONS,
            key=f"{key_prefix}_upload_{generation}",
            accept_multiple_files=accept_multiple_files,
            help=(
                "DNA/protein FASTA, .faa/.pep, GenBank/ApE, GenPept .gp/.gpt, EMBL, "
                "TXT/SEQ and SnapGene .dna. Multi-record or multi-file uploads remain selectable."
            ),
        )
        if st.button(
            "Load uploaded file",
            type="primary",
            width="stretch",
            disabled=uploaded is None,
            key=f"{key_prefix}_load_upload",
        ):
            try:
                _load_documents(parse_uploaded_sequences(uploaded), "Uploaded file")
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing validation.
                st.error(str(exc))
    used = session_upload_bytes(st.session_state)
    st.caption(
        f"Session upload use: {used / MEBIBYTE:.2f} of 30 MB. "
        "Files are processed in memory and are not saved by CloneOne."
    )


def _render_findings(document: SequenceDocument) -> None:
    for finding in document.findings:
        renderer = {
            FindingSeverity.ERROR: st.error,
            FindingSeverity.WARNING: st.warning,
            FindingSeverity.INFO: st.info,
        }[finding.severity]
        renderer(finding.message)


def _accepted_molecule_values(
    accepted_molecule: str | tuple[str, ...],
) -> tuple[str, ...]:
    values = (
        (accepted_molecule,) if isinstance(accepted_molecule, str) else tuple(accepted_molecule)
    )
    normalized = tuple(str(value).strip() for value in values if str(value).strip())
    return normalized or ("DNA",)


def render_shared_sequence_input(
    *,
    key_prefix: str,
    accepted_molecule: str | tuple[str, ...] = "DNA",
    default_category: str = "insert",
    accept_multiple_files: bool = False,
    section_title: str = "1. Sequence input",
) -> SequenceDocument | None:
    """Render the shared input surface and return the explicitly selected record."""
    with st.container(border=True):
        st.markdown(f"### {section_title}")
        _render_source_controls(
            key_prefix,
            default_category,
            accepted_molecule,
            accept_multiple_files=accept_multiple_files,
        )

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
            help=(
                "Multi-record or multi-file uploads remain separate; select the record to analyse."
            ),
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
            st.caption(
                f"{len(document.features)} source annotation(s) preserved in the input record."
            )
        if document.ambiguous_symbols:
            st.caption("Ambiguous symbols: " + ", ".join(document.ambiguous_symbols))
        _render_findings(document)
        accepted_values = _accepted_molecule_values(accepted_molecule)
        accepted_set = {value.casefold() for value in accepted_values}
        if document.molecule_type.value.casefold() not in accepted_set:
            accepted_label = "/".join(value.upper() for value in accepted_values)
            st.error(
                f"This tool accepts {accepted_label} input; "
                f"detected {document.molecule_type.value}."
            )
        return document
