"""Standalone protein physicochemical analysis using the shared Stage 4 service."""

from __future__ import annotations

import json

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.protein_analysis import (
    HALF_LIFE_CONTEXTS,
    calculate_protein_properties,
    protein_property_references,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
)

RESULT_KEY = "protein_analysis_result_v2180"
INPUT_ID_KEY = "protein_analysis_input_id_v2180"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("protein_analysis_",),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, INPUT_ID_KEY),
    )


def _property_rows(properties: dict) -> list[dict]:
    atomic = properties.get("atomic_composition") or {}
    rows = [
        {"Property": "Protein length", "Value": properties.get("protein_length_aa"), "Unit / interpretation": "aa"},
        {"Property": "Molecular weight", "Value": properties.get("molecular_weight_kda"), "Unit / interpretation": "kDa; average isotopic masses"},
        {"Property": "Theoretical pI", "Value": properties.get("theoretical_pi"), "Unit / interpretation": "Sequence-derived"},
        {"Property": "Atomic formula", "Value": atomic.get("formula"), "Unit / interpretation": "Unmodified polypeptide"},
        {"Property": "Extinction coefficient — reduced", "Value": properties.get("extinction_coefficient_reduced_molar"), "Unit / interpretation": "M⁻¹ cm⁻¹ at 280 nm"},
        {"Property": "Extinction coefficient — disulfides", "Value": properties.get("extinction_coefficient_disulfide_molar"), "Unit / interpretation": "M⁻¹ cm⁻¹ at 280 nm"},
        {"Property": "Estimated half-life", "Value": properties.get("estimated_half_life"), "Unit / interpretation": properties.get("half_life_context")},
        {"Property": "Instability index", "Value": properties.get("instability_index"), "Unit / interpretation": properties.get("instability_interpretation")},
        {"Property": "Aliphatic index", "Value": properties.get("aliphatic_index"), "Unit / interpretation": "Ikai composition formula"},
        {"Property": "GRAVY", "Value": properties.get("gravy"), "Unit / interpretation": "Kyte–Doolittle average"},
    ]
    for row in rows:
        row["Value"] = "" if row["Value"] is None else str(row["Value"])
    return rows


def render_protein_analysis_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Protein Analysis")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_protein_analysis_v2180",
        on_click=_reset_tool,
    )
    st.write(
        "Calculate the same method-labelled protein properties used by CloneOne Translate. "
        "This standalone view accepts a protein sequence directly and does not infer an ORF."
    )

    document = render_shared_sequence_input(
        key_prefix="protein_analysis_v2180",
        accepted_molecule="PROTEIN",
        default_category="insert",
    )
    with st.container(border=True):
        st.markdown("### 2. Calculation context")
        half_life_context = st.selectbox(
            "Estimated half-life context",
            HALF_LIFE_CONTEXTS,
            index=2,
            key="protein_analysis_half_life_context_v2180",
            help="The N-end-rule estimate differs among experimental model contexts.",
        )

    valid_input = bool(
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type is MoleculeType.PROTEIN
    )
    if st.button(
        "Calculate protein properties",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="run_protein_analysis_v2180",
    ):
        try:
            with guarded_operation("protein_analysis", document.length):
                result = calculate_protein_properties(
                    document.sequence,
                    half_life_context=half_life_context,
                )
            st.session_state[RESULT_KEY] = result
            st.session_state[INPUT_ID_KEY] = document.record_id
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    result = st.session_state.get(RESULT_KEY)
    result_input_id = st.session_state.get(INPUT_ID_KEY)
    if not isinstance(result, dict):
        return
    if document is None or document.record_id != result_input_id:
        st.warning("The loaded input changed. Calculate Protein Analysis again to refresh the results.")
        return

    st.markdown("### 3. Protein physicochemical analysis")
    st.caption(f"Status: {result['status']}")
    for symbol in result.get("unknown_symbols", []):
        st.warning(f"Ambiguous or unsupported amino-acid symbol: {symbol}")
    st.dataframe(pd.DataFrame(_property_rows(result)), width="stretch", hide_index=True)
    with st.expander("Amino-acid and atomic composition", expanded=False):
        st.dataframe(
            pd.DataFrame(result["amino_acid_composition"]),
            width="stretch",
            hide_index=True,
        )
        if result.get("atomic_composition"):
            st.json(result["atomic_composition"])
    with st.expander("Assumptions, limitations and scientific basis", expanded=False):
        for label, value in (result.get("assumptions") or {}).items():
            st.markdown(f"- **{label.replace('_', ' ').title()}:** {value}")
        for limitation in result.get("limitations", []):
            st.markdown(f"- {limitation}")
        for reference in protein_property_references():
            st.markdown(f"- [{reference.citation}]({reference.url})")

    export_payload = json.dumps(result, indent=2, sort_keys=True)
    st.download_button(
        "Download protein analysis JSON",
        export_payload,
        "cloneone_protein_analysis.json",
        "application/json",
        width="stretch",
        key="download_protein_analysis_v2180",
    )
    st.caption(
        "Results are sequence-derived estimates. Post-translational modifications, cofactors, "
        "oligomerization and experimental buffer conditions are not modelled."
    )
