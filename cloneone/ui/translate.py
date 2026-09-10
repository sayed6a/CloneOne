"""Frame-aware Translate workspace for selected complete ORFs."""

from __future__ import annotations

from dataclasses import replace

import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.orf_analysis import OrfSelectionHandoff, analyze_orfs
from cloneone.services.sequence_io import document_from_sequence
from cloneone.services.translation import translation_from_orf_analysis
from cloneone.ui.orf_common import (
    all_six_frame_protein_fasta,
    render_candidate_details_configured,
    render_candidate_selector,
    render_orf_settings,
    render_six_frame_translation_table,
)
from cloneone.ui.orf_finder import ORF_HANDOFF_KEY
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)

RESULT_KEY = "translate_result_v2139"
ANALYSIS_KEY = "translate_orf_analysis_v2139"
INPUT_KEY = "translate_input_v2139"
NOTICE_KEY = "translate_notice_v2139"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("translate_", "orf_selection_"),
        exact=(
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
            RESULT_KEY,
            ANALYSIS_KEY,
            INPUT_KEY,
            NOTICE_KEY,
            ORF_HANDOFF_KEY,
        ),
    )


def _complete_settings(settings):
    """Translate exposes only start-to-stop candidates in all six frames."""
    return replace(settings, include_partial_orfs=False)


def _translate_candidate(
    document: SequenceDocument,
    analysis: ResultEnvelope,
    candidate_id: str | None,
) -> ResultEnvelope:
    return translation_from_orf_analysis(
        document,
        analysis,
        candidate_id=candidate_id,
        include_protein_properties=False,
        include_codon_alignment=False,
    )


def _send_to_protein_analysis(document: SequenceDocument, candidate: dict) -> None:
    protein = str(candidate.get("protein_sequence") or "").rstrip("*")
    if not protein:
        st.session_state[NOTICE_KEY] = ("error", "The selected frame has no protein sequence to hand off.")
        return
    protein_document = document_from_sequence(
        protein,
        name=f"{document.name}_{candidate['candidate_id']}_protein",
        molecule_type=MoleculeType.PROTEIN,
        source_method="translate_selected_frame",
    )
    set_shared_input([protein_document], source_label="Translate selected frame hand-off")
    st.session_state["basic_tools_active_v2137"] = "Protein Analysis"


def _consume_handoff() -> None:
    handoff = st.session_state.pop(ORF_HANDOFF_KEY, None)
    if not isinstance(handoff, OrfSelectionHandoff):
        return
    set_shared_input([handoff.document], source_label="ORF Finder selection hand-off")
    analysis = handoff.analysis
    if not isinstance(analysis, ResultEnvelope):
        raise ValueError(
            "This ORF hand-off does not contain the originating analysis result. "
            "Run ORF Finder again before proceeding to Translate."
        )
    complete_candidates = [
        item
        for item in analysis.results.get("candidates", [])
        if item.get("start_complete") and item.get("stop_complete")
    ]
    complete_ids = {item["candidate_id"] for item in complete_candidates}
    selected_id = (
        handoff.candidate.get("candidate_id")
        if handoff.candidate.get("candidate_id") in complete_ids
        else (complete_candidates[0]["candidate_id"] if complete_candidates else None)
    )
    translation = (
        _translate_candidate(handoff.document, analysis, selected_id)
        if selected_id
        else None
    )
    st.session_state[ANALYSIS_KEY] = analysis
    st.session_state[RESULT_KEY] = translation
    st.session_state[INPUT_KEY] = handoff.document
    st.session_state[NOTICE_KEY] = (
        "success",
        "The ORF Finder selection was transferred without changing the source sequence or coordinates.",
    )


def render_translate_tool() -> None:
    try:
        _consume_handoff()
    except Exception as exc:  # noqa: BLE001 - capacity/validation is user-facing.
        st.error(str(exc))
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Translate")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_translate_v2140",
        on_click=_reset_tool,
    )
    st.write(
        "Translate DNA after selecting a complete start-to-stop ORF. All six reading frames are "
        "shown first; protein-property analysis is available only through the Protein Analysis hand-off."
    )
    notice = st.session_state.pop(NOTICE_KEY, None)
    if notice:
        (st.success if notice[0] == "success" else st.error)(notice[1])

    document = render_shared_sequence_input(
        key_prefix="translate_v2139",
        accepted_molecule="DNA",
    )
    settings = render_orf_settings(
        key_prefix="translate",
        allow_partial_orfs=False,
        section_title="2. Translation settings",
    )
    settings = _complete_settings(settings)
    valid_input = bool(
        document and document.is_valid and document.molecule_type is MoleculeType.DNA
    )
    if st.button(
        "Translate DNA",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="run_translate_v2139",
    ):
        try:
            with guarded_operation("translation", document.length):
                analysis = analyze_orfs(document, settings)
                candidate_id = analysis.results.get("best_candidate_id")
                translation = (
                    _translate_candidate(document, analysis, candidate_id)
                    if candidate_id
                    else None
                )
            st.session_state[ANALYSIS_KEY] = analysis
            st.session_state[RESULT_KEY] = translation
            st.session_state[INPUT_KEY] = document
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    analysis = st.session_state.get(ANALYSIS_KEY)
    translation = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not isinstance(analysis, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if document is None or analysis.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run Translate again to refresh the results.")
        return

    st.markdown("### 3. All six frames")
    st.caption(
        "Every frame is shown, including frames with no complete CDS. Identified CDS rows are "
        "labelled from methionine start through the in-frame stop codon."
    )
    for warning in analysis.warnings:
        st.warning(warning)
    render_six_frame_translation_table(analysis)
    complete_candidates = [
        item
        for item in analysis.results.get("candidates", [])
        if item.get("start_complete") and item.get("stop_complete")
    ]
    if not complete_candidates:
        st.warning("No complete start-to-stop ORF was identified in the six reading frames.")
        selected = None
    else:
        selected = render_candidate_selector(
            analysis,
            key_prefix="translate_v2139",
            complete_only=True,
            selection_label="Selected frame / CDS",
            default_candidate_id=(
                translation.settings.get("selected_candidate_id")
                if isinstance(translation, ResultEnvelope)
                else None
            ),
        )

    if selected is not None:
        selected_translation = translation
        if (
            not isinstance(translation, ResultEnvelope)
            or translation.settings.get("selected_candidate_id") != selected["candidate_id"]
        ):
            try:
                selected_translation = _translate_candidate(
                    result_input,
                    analysis,
                    selected["candidate_id"],
                )
                st.session_state[RESULT_KEY] = selected_translation
            except Exception as exc:  # noqa: BLE001
                st.error(str(exc))
                selected_translation = None
        st.markdown("### 4. Selected frame DNA")
        render_candidate_details_configured(
            result_input,
            selected,
            show_protein_metric=False,
            regulatory_feature_terms=("ribosome", "RBS", "promoter", "terminator"),
        )
        st.markdown("#### DNA sequence")
        st.code(selected["dna_sequence"], language=None, wrap_lines=True)
        st.caption("The DNA sequence is shown in the selected frame orientation with the ORF highlighted.")

        st.markdown("### 5. Protein Analysis hand-off")
        st.caption(
            "Submit the selected translated frame to Protein Analysis only when you want its "
            "physicochemical report. No protein report is calculated in Translate."
        )
        st.button(
            "Proceed to Protein Analysis",
            type="primary",
            width="stretch",
            key="translate_send_protein_analysis_v2139",
            on_click=_send_to_protein_analysis,
            args=(result_input, selected),
        )

    st.markdown("### 6. Method and References")
    with st.expander("Evidence, coordinates and limitations", expanded=False):
        st.markdown(
            "Translate reuses the shared six-frame ORF engine and restricts the visible candidate "
            "set to complete methionine-start-to-stop intervals. Regulatory context is shown only "
            "for identified features with assigned coordinates. Protein sequences and curated ORF "
            "evidence remain available to the calculation and method layer, but protein-property, "
            "composition and codon-alignment reports are intentionally hidden here."
        )
        for reference in analysis.references:
            st.markdown(f"- [{reference.title}]({reference.url})")

    st.markdown("### 7. Export Output")
    st.download_button(
        "Download all six-frame protein sequences as FASTA",
        data=all_six_frame_protein_fasta(result_input, analysis),
        file_name=f"{result_input.name}_all_six_frames.faa",
        mime="text/plain",
        width="stretch",
        key="translate_all_six_frame_protein_fasta_v2139",
    )
