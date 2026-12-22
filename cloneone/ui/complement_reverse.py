"""Complement, reverse and reverse-complement workspace for Stage 3."""

from __future__ import annotations

from cloneone.ui.i18n import st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.services.export_branding import branded_download_button
from cloneone.services.sequence_operations import (
    SequenceOperation,
    build_sequence_handoff,
    fasta_export,
    run_sequence_operations,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)
from cloneone.ui.provenance_export import as_documents, provenance_download_button

RESULT_KEY = "complement_reverse_result_v2138"
RESULT_INPUT_KEY = "complement_reverse_result_input_v2138"
NOTICE_KEY = "complement_reverse_notice_v2138"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("complement_reverse_",),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, RESULT_INPUT_KEY, NOTICE_KEY),
    )


def _filename_stem(document: SequenceDocument, operation: SequenceOperation) -> str:
    return f"{document.name}_{operation.value.lower().replace(' ', '_')}"


def _store_as_input(
    document: SequenceDocument,
    envelope: ResultEnvelope,
    operation: SequenceOperation,
) -> None:
    handoff = build_sequence_handoff(
        document,
        envelope,
        operation,
        target_tool="Complement and Reverse",
    )
    set_shared_input([handoff.document], source_label=f"{operation.value} result hand-off")
    st.session_state.pop(RESULT_KEY, None)
    st.session_state.pop(RESULT_INPUT_KEY, None)
    st.session_state[NOTICE_KEY] = (
        "success",
        f"{operation.value} output is now the loaded input. Sequence and coordinate metadata were retained.",
    )


def _render_result_row(
    document: SequenceDocument,
    envelope: ResultEnvelope,
    row: dict,
) -> None:
    operation = SequenceOperation(row["operation"])
    output = row["output_sequence"]
    with st.container(border=True):
        heading, length = st.columns([3, 1])
        heading.markdown(f"#### {operation.value}")
        length.metric("Length", f"{row['sequence_length']:,}")
        st.caption(row["output_direction"])
        sequence_columns = st.columns(2)
        with sequence_columns[0]:
            st.markdown("**Input sequence**")
            st.code(row["input_sequence"], language=None, wrap_lines=True)
        with sequence_columns[1]:
            st.markdown("**Output sequence**")
            st.code(output, language=None, wrap_lines=True)
        st.caption("Each sequence box includes Streamlit's native copy control.")
        st.button(
            "Use as new input",
            width="stretch",
            key=f"handoff_{operation.name}_v2138",
            on_click=_store_as_input,
            args=(document, envelope, operation),
            help="Transfers the exact output through CloneOne's typed hand-off contract.",
        )


def render_complement_reverse_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Complement and Reverse")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_complement_reverse_v2140",
        on_click=_reset_tool,
    )
    st.write(
        "Create a complement, reverse, or reverse-complement sequence using exact IUPAC "
        "nucleotide rules. Select one or more operations; none runs automatically."
    )
    notice = st.session_state.pop(NOTICE_KEY, None)
    if notice:
        (st.success if notice[0] == "success" else st.error)(notice[1])

    document = render_shared_sequence_input(
        key_prefix="complement_reverse_v2138",
        accepted_molecule="DNA",
    )
    with st.container(border=True):
        st.markdown("### 2. Select operations")
        selected_labels = st.multiselect(
            "Operations",
            tuple(operation.value for operation in SequenceOperation),
            default=[],
            key="complement_reverse_operations_v2138",
            help="Choose any one, two, or all three operations.",
        )
        valid_input = bool(
            document
            and document.is_valid
            and document.molecule_type is MoleculeType.DNA
        )
        if st.button(
            "Run selected operations",
            type="primary",
            width="stretch",
            disabled=not valid_input or not selected_labels,
            key="run_complement_reverse_v2138",
        ):
            try:
                envelope = run_sequence_operations(document, selected_labels)
                st.session_state[RESULT_KEY] = envelope
                st.session_state[RESULT_INPUT_KEY] = document
            except Exception as exc:  # noqa: BLE001 - calculation validation is user-facing.
                st.error(str(exc))

    envelope = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(RESULT_INPUT_KEY)
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if document is None or envelope.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run the selected operations again to refresh results.")
        return

    st.markdown("### 3. Results")
    rows = envelope.results["operations"]
    for row in rows:
        _render_result_row(result_input, envelope, row)

    st.markdown("### 4. Export Output")
    export_columns = st.columns(min(3, max(1, len(rows))))
    for column, row in zip(export_columns, rows, strict=False):
        operation = SequenceOperation(row["operation"])
        stem = _filename_stem(result_input, operation)
        branded_download_button(
            column,
            f"Download {operation.value.lower()} sequence as FASTA",
            fasta_export(result_input.name, operation, row["output_sequence"]),
            f"{stem}.fasta",
            "text/plain",
            tool="Complement and Reverse",
            width="stretch",
            key=f"download_fasta_{operation.name}_v2138",
        )
    provenance_download_button(
        st,
        envelope,
        documents=as_documents(result_input),
        tool="Complement and Reverse",
        stem=result_input.name,
        key="complement_reverse_provenance_json_v2210",
    )

    st.markdown("### 5. Method and References")
    with st.expander("Evidence and coordinate notes", expanded=False):
        st.markdown(
            "- Internal intervals use **0-based half-open** coordinates; UI/export intervals use "
            "**1-based inclusive** coordinates.\n"
            "- Reverse and reverse-complement results carry an explicit reversed-coordinate transform.\n"
            "- Source annotations remain preserved on the input record. They are not silently copied "
            "to transformed output records.\n"
            "- Results are direct calculations, not model predictions."
        )
        reference = envelope.references[0]
        st.markdown(f"Reference: [{reference.title}]({reference.url}) · DOI `{reference.doi}`")
