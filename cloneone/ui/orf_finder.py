"""Six-frame ORF Finder workspace for CloneOne Stage 4."""

from __future__ import annotations

import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.services.orf_analysis import (
    OrfSettings,
    analyze_orfs,
    build_orf_selection_handoff,
)
from cloneone.ui.orf_common import (
    analysis_json,
    candidate_csv,
    candidate_dna_fasta,
    candidate_protein_fasta,
    render_candidate_details,
    render_candidate_selector,
    render_candidate_table,
    render_orf_settings,
    render_six_frames,
    save_candidate_sequence,
)
from cloneone.ui.sequence_input import render_shared_sequence_input, set_shared_input

RESULT_KEY = "orf_finder_result_v2139"
INPUT_KEY = "orf_finder_input_v2139"
SETTINGS_KEY = "orf_finder_settings_v2139"
NOTICE_KEY = "orf_finder_notice_v2139"
ORF_HANDOFF_KEY = "orf_selection_handoff_v2139"


def _send_to_translate(
    document: SequenceDocument,
    envelope: ResultEnvelope,
    candidate_id: str,
    settings: OrfSettings,
) -> None:
    handoff = build_orf_selection_handoff(
        document,
        envelope,
        candidate_id,
        target_tool="Translate",
    )
    st.session_state[ORF_HANDOFF_KEY] = handoff
    set_shared_input([document], source_label="ORF Finder selection hand-off")
    st.session_state["translate_sequence_class_v2139"] = settings.sequence_class.value
    st.session_state["translate_genetic_code_v2139"] = settings.genetic_code
    st.session_state["translate_start_policy_v2139"] = settings.start_codon_policy.value
    st.session_state["translate_minimum_length_v2139"] = settings.minimum_protein_length
    st.session_state["translate_include_partial_v2139"] = settings.include_partial_orfs
    st.session_state["basic_tools_active_v2137"] = "Translate"


def _save_candidate(document: SequenceDocument, candidate: dict, molecule_type: MoleculeType) -> None:
    project, filename = save_candidate_sequence(
        document,
        candidate,
        molecule_type=molecule_type,
    )
    st.session_state[NOTICE_KEY] = (
        "success",
        f"Saved {molecule_type.value} result to project '{project}' as {filename}.",
    )


def render_orf_finder_tool() -> None:
    st.subheader("ORF Finder")
    st.write(
        "Enumerate candidate open reading frames across +1, +2, +3, −1, −2 and −3. "
        "ORF boundaries are direct calculations; ranking and regulatory context do not confirm gene expression."
    )
    notice = st.session_state.pop(NOTICE_KEY, None)
    if notice:
        (st.success if notice[0] == "success" else st.error)(notice[1])

    document = render_shared_sequence_input(
        key_prefix="orf_finder_v2139",
        accepted_molecule="DNA",
    )
    settings = render_orf_settings(key_prefix="orf_finder")
    valid_input = bool(
        document
        and document.is_valid
        and document.molecule_type is MoleculeType.DNA
    )
    if st.button(
        "Run six-frame ORF analysis",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="run_orf_finder_v2139",
    ):
        try:
            envelope = analyze_orfs(document, settings)
            st.session_state[RESULT_KEY] = envelope
            st.session_state[INPUT_KEY] = document
            st.session_state[SETTINGS_KEY] = settings
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    envelope = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    result_settings = st.session_state.get(SETTINGS_KEY)
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if document is None or envelope.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run ORF analysis again to refresh the results.")
        return

    st.markdown("### 3. ORF candidates")
    classification = envelope.results["classification"]
    st.caption(
        f"Sequence type: {classification['resolved']} · {classification['confidence']} · "
        f"Basis: {classification['basis']}"
    )
    for warning in envelope.warnings:
        st.warning(warning)
    if not envelope.results["candidates"]:
        return
    render_candidate_table(envelope)
    candidate = render_candidate_selector(envelope, key_prefix="orf_finder_v2139")
    if candidate is None:
        return

    st.markdown("### 4. Selected candidate")
    render_candidate_details(result_input, candidate)
    sequence_columns = st.columns(2)
    with sequence_columns[0]:
        st.markdown("#### ORF DNA")
        st.code(candidate["dna_sequence"], language=None, wrap_lines=True)
    with sequence_columns[1]:
        st.markdown("#### Protein translation")
        st.code(candidate["protein_sequence"], language=None, wrap_lines=True)
    st.caption("Each sequence box includes Streamlit's native copy control.")

    st.markdown("### 5. Download, save and hand-off")
    export_columns = st.columns(4)
    export_columns[0].download_button(
        "ORF table CSV",
        data=candidate_csv(envelope),
        file_name=f"{result_input.name}_orf_candidates.csv",
        mime="text/csv",
        width="stretch",
        key="orf_candidates_csv_v2139",
    )
    export_columns[1].download_button(
        "Analysis JSON",
        data=analysis_json(envelope),
        file_name=f"{result_input.name}_orf_analysis.json",
        mime="application/json",
        width="stretch",
        key="orf_analysis_json_v2139",
    )
    export_columns[2].download_button(
        "Selected DNA FASTA",
        data=candidate_dna_fasta(result_input, candidate),
        file_name=f"{result_input.name}_{candidate['candidate_id']}.fasta",
        mime="text/plain",
        width="stretch",
        key="orf_selected_dna_v2139",
    )
    export_columns[3].download_button(
        "Selected protein FASTA",
        data=candidate_protein_fasta(result_input, candidate),
        file_name=f"{result_input.name}_{candidate['candidate_id']}.faa",
        mime="text/plain",
        width="stretch",
        key="orf_selected_protein_v2139",
    )
    action_columns = st.columns(3)
    action_columns[0].button(
        "Save selected DNA",
        width="stretch",
        key="orf_save_dna_v2139",
        on_click=_save_candidate,
        args=(result_input, candidate, MoleculeType.DNA),
    )
    action_columns[1].button(
        "Save selected protein",
        width="stretch",
        key="orf_save_protein_v2139",
        on_click=_save_candidate,
        args=(result_input, candidate, MoleculeType.PROTEIN),
    )
    action_columns[2].button(
        "Send selection to Translate",
        type="primary",
        width="stretch",
        key="orf_send_translate_v2139",
        on_click=_send_to_translate,
        args=(result_input, envelope, candidate["candidate_id"], result_settings),
    )
    render_six_frames(envelope, key_prefix="orf_finder_v2139")

    with st.expander("Method, evidence and references", expanded=False):
        st.markdown(
            "- Internal coordinates are **0-based half-open**; displayed/exported coordinates are "
            "**1-based inclusive**.\n"
            "- CDS length excludes a terminal stop codon; ORF span and displayed end coordinates include it.\n"
            "- Alternative initiators use the selected NCBI table and are translated as methionine at initiation.\n"
            "- Short ORFs are retained by default; length contributes to ranking but is not proof of function."
        )
        for reference in envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
