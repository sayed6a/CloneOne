"""Codon-aligned Translate and protein-properties workspace for Stage 4."""

from __future__ import annotations

import json

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.orf_analysis import OrfSelectionHandoff, analyze_orfs
from cloneone.services.protein_analysis import HALF_LIFE_CONTEXTS
from cloneone.services.translation import translation_from_orf_analysis
from cloneone.ui.orf_common import (
    candidate_dna_fasta,
    candidate_protein_fasta,
    render_candidate_details,
    render_candidate_selector,
    render_candidate_table,
    render_orf_settings,
    render_six_frames,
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


def _property_rows(properties: dict) -> list[dict]:
    atomic = properties.get("atomic_composition") or {}
    rows = [
        {
            "Property": "Protein length",
            "Value": properties.get("protein_length_aa"),
            "Unit/note": "aa",
        },
        {
            "Property": "Molecular weight",
            "Value": properties.get("molecular_weight_kda"),
            "Unit/note": "kDa; average isotopic masses",
        },
        {
            "Property": "Theoretical pI",
            "Value": properties.get("theoretical_pi"),
            "Unit/note": "Sequence-derived",
        },
        {
            "Property": "Atomic formula",
            "Value": atomic.get("formula"),
            "Unit/note": "Unmodified polypeptide",
        },
        {
            "Property": "Extinction coefficient — reduced",
            "Value": properties.get("extinction_coefficient_reduced_molar"),
            "Unit/note": "M⁻¹ cm⁻¹ at 280 nm",
        },
        {
            "Property": "Extinction coefficient — disulfides",
            "Value": properties.get("extinction_coefficient_disulfide_molar"),
            "Unit/note": "M⁻¹ cm⁻¹ at 280 nm",
        },
        {
            "Property": "Estimated half-life",
            "Value": properties.get("estimated_half_life"),
            "Unit/note": properties.get("half_life_context"),
        },
        {
            "Property": "Instability index",
            "Value": properties.get("instability_index"),
            "Unit/note": properties.get("instability_interpretation"),
        },
        {
            "Property": "Aliphatic index",
            "Value": properties.get("aliphatic_index"),
            "Unit/note": "Ikai composition formula",
        },
        {
            "Property": "GRAVY",
            "Value": properties.get("gravy"),
            "Unit/note": "Kyte–Doolittle average",
        },
    ]
    for row in rows:
        row["Value"] = "" if row["Value"] is None else str(row["Value"])
    return rows


def _render_codon_blocks(rows: list[dict]) -> None:
    colours = {
        "Upstream": "#eef1f5",
        "Start codon": "#90caf9",
        "Predicted CDS": "#b7e4c7",
        "Stop codon": "#ffcccb",
        "Downstream": "#eef1f5",
    }
    selected_indexes = [
        index
        for index, row in enumerate(rows)
        if row["region"] in {"Start codon", "Predicted CDS", "Stop codon"}
    ]
    if selected_indexes:
        preview_start = max(0, min(selected_indexes) - 10)
        preview_end = min(len(rows), max(selected_indexes) + 11)
    else:
        preview_start, preview_end = 0, min(len(rows), 120)
    preview = rows[preview_start:preview_end]
    codons = "".join(
        f"<span style='display:inline-block;background:{colours[row['region']]};"
        "border-radius:5px;margin:2px;padding:4px 6px;font-family:monospace'>"
        f"{row['codon']}<br><b>{row['amino_acid']}</b></span>"
        for row in preview
    )
    st.markdown(codons, unsafe_allow_html=True)
    st.caption(
        "Codon-block preview shows up to 10 flanking codons around the selected ORF. "
        "The table below contains every complete codon in the selected frame."
    )


def _consume_handoff() -> None:
    handoff = st.session_state.pop(ORF_HANDOFF_KEY, None)
    if not isinstance(handoff, OrfSelectionHandoff):
        return
    set_shared_input([handoff.document], source_label="ORF Finder selection hand-off")
    try:
        with guarded_operation("translation", handoff.document.length):
            analysis = analyze_orfs(handoff.document, handoff.settings)
            translation = translation_from_orf_analysis(
                handoff.document,
                analysis,
                candidate_id=handoff.candidate["candidate_id"],
            )
    except Exception:
        st.session_state[ORF_HANDOFF_KEY] = handoff
        raise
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
        "Run the same shared six-frame ORF analysis used by ORF Finder, select a candidate, "
        "inspect every codon in its frame and calculate method-labelled protein properties."
    )
    notice = st.session_state.pop(NOTICE_KEY, None)
    if notice:
        (st.success if notice[0] == "success" else st.error)(notice[1])

    document = render_shared_sequence_input(
        key_prefix="translate_v2139",
        accepted_molecule="DNA",
    )
    settings = render_orf_settings(key_prefix="translate")
    with st.container(border=True):
        st.markdown("### 3. Protein-property context")
        half_life_context = st.selectbox(
            "Estimated half-life context",
            HALF_LIFE_CONTEXTS,
            index=2,
            key="translate_half_life_context_v2139",
            help="The N-end-rule estimate differs among experimental model contexts.",
        )
    valid_input = bool(
        document and document.is_valid and document.molecule_type is MoleculeType.DNA
    )
    if st.button(
        "Analyse ORFs and translate top candidate",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="run_translate_v2139",
    ):
        try:
            with guarded_operation("translation", document.length):
                analysis = analyze_orfs(document, settings)
                translation = translation_from_orf_analysis(
                    document,
                    analysis,
                    half_life_context=half_life_context,
                )
            st.session_state[ANALYSIS_KEY] = analysis
            st.session_state[RESULT_KEY] = translation
            st.session_state[INPUT_KEY] = document
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    analysis = st.session_state.get(ANALYSIS_KEY)
    translation = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not all(
        (
            isinstance(analysis, ResultEnvelope),
            isinstance(translation, ResultEnvelope),
            isinstance(result_input, SequenceDocument),
        )
    ):
        return
    if document is None or analysis.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run Translate again to refresh the results.")
        return

    st.markdown("### 4. Shared ORF candidates")
    for warning in analysis.warnings:
        st.warning(warning)
    render_candidate_table(analysis)
    selected_id = translation.settings["selected_candidate_id"]
    selected = render_candidate_selector(
        analysis,
        key_prefix="translate_v2139",
        default_candidate_id=selected_id,
    )
    if selected is None:
        return
    if st.button(
        "Translate selected ORF",
        width="stretch",
        disabled=(
            selected["candidate_id"] == selected_id
            and half_life_context == translation.settings["half_life_context"]
        ),
        key="translate_apply_candidate_v2139",
    ):
        try:
            translation = translation_from_orf_analysis(
                result_input,
                analysis,
                candidate_id=selected["candidate_id"],
                half_life_context=half_life_context,
            )
            st.session_state[RESULT_KEY] = translation
            st.rerun()
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    candidate = translation.results["selected_candidate"]
    st.markdown("### 5. Selected translation")
    render_candidate_details(result_input, candidate)
    st.markdown("#### Protein sequence")
    st.code(candidate["protein_sequence"], language=None, wrap_lines=True)
    st.caption("The protein box includes Streamlit's native copy control.")

    rows = translation.results["codon_alignment"]
    st.markdown("#### Codon-aligned frame")
    _render_codon_blocks(rows)
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Codon #": row["codon_index"],
                    "Frame": row["frame"],
                    "Position (1-based inclusive)": f"{row['ui_start']}–{row['ui_end']}",
                    "Codon": row["codon"],
                    "Amino acid": row["amino_acid"],
                    "Region": row["region"],
                    "Ambiguous": row["ambiguous"],
                }
                for row in rows
            ]
        ),
        width="stretch",
        hide_index=True,
    )

    st.markdown("### 6. Protein physicochemical analysis")
    properties = translation.results["protein_properties"]
    st.caption(f"Status: {properties['status']}")
    property_rows = _property_rows(properties)
    st.dataframe(pd.DataFrame(property_rows), width="stretch", hide_index=True)
    with st.expander("Amino-acid and atomic composition", expanded=False):
        st.dataframe(
            pd.DataFrame(properties["amino_acid_composition"]),
            width="stretch",
            hide_index=True,
        )
        if properties.get("atomic_composition"):
            st.json(properties["atomic_composition"])
    with st.expander("Assumptions and limitations", expanded=False):
        for name, assumption in properties.get("assumptions", {}).items():
            st.markdown(f"- **{name.replace('_', ' ').title()}:** {assumption}")
        for limitation in properties.get("limitations", []):
            st.markdown(f"- {limitation}")

    st.markdown("### 7. Downloads")
    export_columns = st.columns(4)
    export_columns[0].download_button(
        "Protein FASTA",
        data=candidate_protein_fasta(result_input, candidate),
        file_name=f"{result_input.name}_{candidate['candidate_id']}.faa",
        mime="text/plain",
        width="stretch",
        key="translate_protein_fasta_v2139",
    )
    export_columns[1].download_button(
        "Selected DNA FASTA",
        data=candidate_dna_fasta(result_input, candidate),
        file_name=f"{result_input.name}_{candidate['candidate_id']}.fasta",
        mime="text/plain",
        width="stretch",
        key="translate_dna_fasta_v2139",
    )
    export_columns[2].download_button(
        "Translation report JSON",
        data=json.dumps(translation.to_dict(), indent=2) + "\n",
        file_name=f"{result_input.name}_translation_report.json",
        mime="application/json",
        width="stretch",
        key="translate_report_json_v2139",
    )
    export_columns[3].download_button(
        "Property table CSV",
        data=pd.DataFrame(property_rows).to_csv(index=False),
        file_name=f"{result_input.name}_protein_properties.csv",
        mime="text/csv",
        width="stretch",
        key="translate_properties_csv_v2139",
    )
    st.download_button(
        "Codon alignment CSV",
        data=pd.DataFrame(rows).to_csv(index=False),
        file_name=f"{result_input.name}_{candidate['frame']}_codon_alignment.csv",
        mime="text/csv",
        width="stretch",
        key="translate_codon_csv_v2139",
    )
    render_six_frames(analysis, key_prefix="translate_v2139")

    with st.expander("Method and references", expanded=False):
        st.markdown(
            "Translate uses the exact shared ORF-analysis result shown above. It does not rerank "
            "the sequence with a second algorithm. Protein properties are sequence-derived estimates."
        )
        for reference in translation.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
