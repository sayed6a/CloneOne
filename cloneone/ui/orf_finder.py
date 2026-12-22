"""Six-frame ORF Finder workspace for CloneOne Stage 4."""

from __future__ import annotations

from cloneone.ui.i18n import st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.export_branding import branded_download_button
from cloneone.services.rna_analysis import lightweight_rna_detection
from cloneone.services.orf_analysis import (
    OrfSettings,
    analyze_orfs,
    build_orf_selection_handoff,
)
from cloneone.services.orf_exports import candidate_csv, candidate_dna_fasta
from cloneone.ui.orf_common import (
    render_candidate_details_configured,
    render_candidate_selector,
    render_candidate_table,
    render_orf_settings,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)
from cloneone.ui.provenance_export import as_documents, provenance_download_button

RESULT_KEY = "orf_finder_result_v2139"
INPUT_KEY = "orf_finder_input_v2139"
SETTINGS_KEY = "orf_finder_settings_v2139"
NOTICE_KEY = "orf_finder_notice_v2139"
ORF_HANDOFF_KEY = "orf_selection_handoff_v2139"


def _open_rna_expression(domain: str) -> None:
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = "cloning"
    st.session_state["workflow_tabs"] = "RNA Expression Cloning"
    st.session_state["rna_expression_domain_v130"] = domain


def _render_rna_guardrail(document: SequenceDocument | None) -> dict | None:
    if not isinstance(document, SequenceDocument) or not document.sequence:
        return None
    detection = lightweight_rna_detection(document)
    if not detection.get("is_rna_like"):
        return detection
    st.warning(
        "RNA sequence or RNA-gene evidence was detected. ORF Finder is designed primarily for protein-coding DNA; "
        "ORF-like stretches can occur inside functional RNA genes and should not automatically be interpreted as CDSs."
    )
    st.caption(
        f"RNA evidence: {detection.get('rna_class') or 'RNA'} — {detection.get('subtype') or 'unresolved'} · "
        f"{detection.get('confidence')} · {detection.get('reason')}"
    )
    st.button(
        "Open RNA Expression Cloning",
        width="stretch",
        key="orf_open_rna_expression_v130",
        on_click=_open_rna_expression,
        args=(str(detection.get("suggested_domain") or "Prokaryotic Analysis"),),
    )
    if document.molecule_type is MoleculeType.RNA:
        st.info("RNA-alphabet input is not run through the DNA ORF engine. Use RNA Expression Cloning for RNA-specific expression design instead.")
    return detection


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("orf_finder_", "orf_selection_"),
        exact=(
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
            RESULT_KEY,
            INPUT_KEY,
            SETTINGS_KEY,
            NOTICE_KEY,
            ORF_HANDOFF_KEY,
        ),
    )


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


def render_orf_finder_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("ORF Finder")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_orf_finder_v2140",
        on_click=_reset_tool,
    )
    st.write(
        "Enumerate candidate open reading frames across +1, +2, +3, −1, −2 and −3. "
        "ORF boundaries are direct calculations; ranking and regulatory context do not confirm gene expression."
    )
    notice = st.session_state.pop(NOTICE_KEY, None)
    if notice:
        (st.success if notice[0] == "success" else st.error)(notice[1])

    document = render_shared_sequence_input(
        key_prefix="orf_finder_v2139",
        accepted_molecule=("DNA", "RNA"),
    )
    _render_rna_guardrail(document)
    settings = render_orf_settings(key_prefix="orf_finder")
    valid_input = bool(
        document and document.is_valid and document.molecule_type is MoleculeType.DNA
    )
    if st.button(
        "Run six-frame ORF analysis",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="run_orf_finder_v2139",
    ):
        try:
            with guarded_operation("orf_analysis", document.length):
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
    render_candidate_table(envelope, show_protein_length=False)
    candidate = render_candidate_selector(envelope, key_prefix="orf_finder_v2139")
    if candidate is None:
        return

    st.markdown("### 4. Selected ORF")
    render_candidate_details_configured(
        result_input,
        candidate,
        show_protein_metric=False,
    )
    st.markdown("#### ORF DNA")
    st.code(candidate["dna_sequence"], language=None, wrap_lines=True)
    st.caption("Each sequence box includes Streamlit's native copy control.")

    st.markdown("### 5. Translate selected ORF")
    st.caption(
        "ORF Finder identifies and selects a DNA interval. Translation and protein analysis are "
        "performed only after you send this selection to Translate or Protein Sequence Analysis."
    )
    if not (candidate.get("start_complete") and candidate.get("stop_complete")):
        st.info("Select a complete methionine-start-to-stop ORF before proceeding to Translate.")
    st.button(
        "Send selected ORF to Translate",
        type="primary",
        width="stretch",
        key="orf_send_translate_v2139",
        on_click=_send_to_translate,
        args=(result_input, envelope, candidate["candidate_id"], result_settings),
        disabled=not (candidate.get("start_complete") and candidate.get("stop_complete")),
    )

    st.markdown("### 6. Export Output")
    export_columns = st.columns(2)
    branded_download_button(
        export_columns[0],
        "Download ORF candidates as CSV",
        candidate_csv(envelope),
        f"{result_input.name}_orf_candidates.csv",
        "text/csv",
        tool="ORF Finder",
        width="stretch",
        key="orf_candidates_csv_v2139",
    )
    branded_download_button(
        export_columns[1],
        "Download selected ORF DNA as FASTA",
        candidate_dna_fasta(result_input, candidate),
        f"{result_input.name}_{candidate['candidate_id']}.fasta",
        "text/plain",
        tool="ORF Finder",
        width="stretch",
        key="orf_selected_dna_v2139",
    )
    provenance_download_button(
        st,
        envelope,
        documents=as_documents(result_input),
        tool="ORF Finder",
        stem=result_input.name,
        key="orf_provenance_json_v2210",
    )

    st.markdown("### 7. Method and References")
    with st.expander("Evidence, coordinates and limitations", expanded=False):
        st.markdown(
            "- Internal coordinates are **0-based half-open**; displayed/exported coordinates are "
            "**1-based inclusive**.\n"
            "- CDS length excludes a terminal stop codon; ORF span and displayed end coordinates include it.\n"
            "- Alternative initiators use the selected NCBI table and are translated as methionine at initiation.\n"
            "- Regulatory context lists only identified features with assigned coordinates."
        )
        for reference in envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
