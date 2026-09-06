"""Standalone protein physicochemical analysis using the shared Stage 4 service."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.export_branding import branded_download_button
from cloneone.services.protein_analysis import (
    HALF_LIFE_CONTEXTS,
    calculate_protein_properties,
    protein_analysis_pdf,
    protein_property_references,
)
from cloneone.services.protein_profiling import (
    HOSTS,
    ORIGINS,
    profile_protein_expression,
    protein_profiling_references,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
)

RESULT_KEY = "protein_analysis_result_v2180"
PROFILE_KEY = "protein_expression_profile_v1200"
INPUT_ID_KEY = "protein_analysis_input_id_v2180"
PROFILE_INPUT_ID_KEY = "protein_expression_profile_input_id_v1200"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("protein_analysis_",),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, PROFILE_KEY, INPUT_ID_KEY, PROFILE_INPUT_ID_KEY),
    )


def _property_rows(properties: dict) -> list[dict]:
    atomic = properties.get("atomic_composition") or {}
    rows = [
        {"Property": "Protein length", "Value": properties.get("protein_length_aa"), "Unit / interpretation": "aa"},
        {"Property": "Molecular weight", "Value": properties.get("molecular_weight_kda"), "Unit / interpretation": "kDa; average isotopic masses"},
        {"Property": "Theoretical pI", "Value": properties.get("theoretical_pi"), "Unit / interpretation": "Sequence-derived"},
        {"Property": "Atomic formula", "Value": atomic.get("formula"), "Unit / interpretation": "Unmodified polypeptide"},
        {"Property": "Extinction coefficient — reduced", "Value": properties.get("extinction_coefficient_reduced_molar"), "Unit / interpretation": "M^-1 cm^-1 at 280 nm"},
        {"Property": "Extinction coefficient — disulfides", "Value": properties.get("extinction_coefficient_disulfide_molar"), "Unit / interpretation": "M^-1 cm^-1 at 280 nm"},
        {"Property": "Estimated half-life", "Value": properties.get("estimated_half_life"), "Unit / interpretation": properties.get("half_life_context")},
        {"Property": "Instability index", "Value": properties.get("instability_index"), "Unit / interpretation": properties.get("instability_interpretation")},
        {"Property": "Aliphatic index", "Value": properties.get("aliphatic_index"), "Unit / interpretation": "Ikai composition formula"},
        {"Property": "GRAVY", "Value": properties.get("gravy"), "Unit / interpretation": "Kyte–Doolittle average"},
    ]
    for row in rows:
        row["Value"] = "" if row["Value"] is None else str(row["Value"])
    return rows


def _atomic_rows(properties: dict) -> list[dict]:
    """Present elemental counts as a table rather than a JSON widget."""
    atomic = properties.get("atomic_composition") or {}
    counts = atomic.get("counts") or {}
    return [
        {"Element": element, "Count": counts[element]}
        for element in ("C", "H", "N", "O", "S")
        if element in counts
    ]


def render_protein_analysis_tool(*, biological_domain: str = "prokaryotic") -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Protein Sequence Analysis")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_protein_analysis_v2180",
        on_click=_reset_tool,
    )
    domain_label = "Prokaryotic" if biological_domain == "prokaryotic" else "Eukaryotic"
    st.caption(f"{domain_label} protein profiling")
    st.write(
        "Analyze physicochemical properties and build a conservative, host-aware protein-expression profile. "
        "Sequence-derived flags are kept separate from database-backed domain/function evidence."
    )

    document = render_shared_sequence_input(
        key_prefix="protein_analysis_v2180",
        accepted_molecule="PROTEIN",
        default_category="insert",
    )
    if isinstance(document, SequenceDocument):
        with st.container(border=True):
            st.markdown("### 2. Protein sequence")
            if document.source.method == "translate_selected_frame":
                st.success(
                    "The complete selected-frame protein sequence was transferred from Translate. "
                    "No protein properties have been calculated yet."
                )
            sequence_metrics = st.columns(3)
            sequence_metrics[0].metric("Sequence name", document.name)
            sequence_metrics[1].metric(
                "Amino acids",
                f"{len(document.sequence.replace('*', '')):,}",
            )
            sequence_metrics[2].metric("Stop symbols (*)", f"{document.sequence.count('*'):,}")
            wrapped_sequence = "\n".join(
                document.sequence[index : index + 80]
                for index in range(0, document.length, 80)
            )
            st.code(wrapped_sequence, language=None, wrap_lines=True)
            if "*" in document.sequence:
                st.caption(
                    "The full translated sequence is shown above. Stop symbols (*) are retained "
                    "for review and excluded when physicochemical properties are calculated."
                )
    with st.container(border=True):
        st.markdown("### 3. Calculation context")
        half_life_context = st.selectbox(
            "Estimated half-life context",
            HALF_LIFE_CONTEXTS,
            index=2,
            key="protein_analysis_half_life_context_v2180",
            help="The N-end-rule estimate differs among experimental model contexts.",
        )
        origin = st.selectbox(
            "Protein origin/context",
            ORIGINS[biological_domain],
            key=f"protein_profile_origin_{biological_domain}_v1200",
        )
        host = st.selectbox(
            "Expression host to assess",
            HOSTS[biological_domain],
            key=f"protein_profile_host_{biological_domain}_v1200",
        )
        st.caption(
            "Host compatibility is a transparent rule-based interpretation of detected sequence features, not a probability of soluble expression."
        )

    valid_input = bool(
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type is MoleculeType.PROTEIN
    )
    if st.button(
        "Analyze protein and expression profile",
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
                profile = profile_protein_expression(
                    document.sequence,
                    domain=biological_domain,
                    origin=origin,
                    host=host,
                )
            st.session_state[RESULT_KEY] = result
            st.session_state[PROFILE_KEY] = profile
            st.session_state[INPUT_ID_KEY] = document.record_id
            st.session_state[PROFILE_INPUT_ID_KEY] = document.record_id
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    result = st.session_state.get(RESULT_KEY)
    result_input_id = st.session_state.get(INPUT_ID_KEY)
    if not isinstance(result, dict):
        return
    if document is None or document.record_id != result_input_id:
        st.warning(
            "The loaded input changed. Calculate Protein Sequence Analysis again to refresh the results."
        )
        return

    st.markdown("### 4. Protein physicochemical analysis")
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
            st.dataframe(pd.DataFrame(_atomic_rows(result)), width="stretch", hide_index=True)
            st.caption(
                f"Formula: {result['atomic_composition'].get('formula', 'not available')} · "
                f"Total atoms: {result['atomic_composition'].get('total_atoms', 'not available'):,}"
            )
    with st.expander("Assumptions, limitations and scientific basis", expanded=False):
        for label, value in (result.get("assumptions") or {}).items():
            st.markdown(f"- **{label.replace('_', ' ').title()}:** {value}")
        for limitation in result.get("limitations", []):
            st.markdown(f"- {limitation}")

    profile = st.session_state.get(PROFILE_KEY)
    if isinstance(profile, dict) and st.session_state.get(PROFILE_INPUT_ID_KEY) == document.record_id:
        st.markdown("### 5. Protein identity, motifs and expression liabilities")
        st.caption(profile.get("interpretation", ""))
        features = profile.get("features", {})
        signal = features.get("signal_peptide_candidate")
        if signal:
            st.warning(
                f"{signal['type']} · residues {signal['start']}–{signal['end']}. "
                f"{signal['limitation']}"
            )
        tm_rows = [
            {
                "Feature": "Transmembrane-like hydrophobic region",
                "Start": item["start"],
                "End": item["end"],
                "Evidence": f"mean hydropathy up to {item['max_mean_hydropathy']:.2f}",
            }
            for item in features.get("tm_candidates", [])
        ]
        motif_rows = [
            {"Feature": item["name"], "Start": item["start"], "End": item["end"], "Evidence": item["interpretation"]}
            for item in features.get("terminal_motifs", []) + features.get("functional_motif_candidates", [])
        ]
        low_rows = [
            {"Feature": "Low-complexity region", "Start": item["start"], "End": item["end"], "Evidence": item["evidence"]}
            for item in features.get("low_complexity_regions", [])
        ]
        feature_rows = tm_rows + motif_rows + low_rows
        if feature_rows:
            st.dataframe(pd.DataFrame(feature_rows), width="stretch", hide_index=True)
        else:
            st.success("No major sequence-derived motif/topology/low-complexity feature was flagged by the built-in screening layer.")

        feature_metrics = st.columns(4)
        feature_metrics[0].metric("TM-like regions", len(features.get("tm_candidates", [])))
        feature_metrics[1].metric("Cysteines", features.get("cysteine_count", 0))
        feature_metrics[2].metric("Low-complexity regions", len(features.get("low_complexity_regions", [])))
        feature_metrics[3].metric("N-X-S/T sequons", len(features.get("n_glycosylation_sequons", [])))
        if biological_domain == "eukaryotic" and features.get("n_glycosylation_sequons"):
            st.caption(
                "N-X-S/T sequons are candidate glycosylation contexts, not proof of glycosylation; occupancy depends on topology and cellular context."
            )

        st.markdown("#### Soluble-expression liabilities")
        st.dataframe(pd.DataFrame(profile.get("liabilities", [])), width="stretch", hide_index=True)

        assessment = profile.get("host_assessment", {})
        with st.container(border=True):
            st.markdown(f"#### Host assessment · {assessment.get('host', host)}")
            st.markdown(f"**{assessment.get('rating', 'Compatible with caveats')}**")
            for reason in assessment.get("supporting_reasons", []):
                st.markdown(f"- ✓ {reason}")
            for concern in assessment.get("concerns", []):
                st.markdown(f"- ⚠ {concern}")
            if not assessment.get("supporting_reasons") and not assessment.get("concerns"):
                st.markdown("- No strong host-specific conclusion can be made from the built-in sequence screen alone.")

        st.markdown("### 6. Domain/function evidence and external validation")
        st.info(
            "CloneOne does not fabricate CDD, Pfam, InterPro, UniProt, SignalP, DeepTMHMM, HHpred or PHROGs hits. "
            "These resources are listed as validation layers and can be connected through optional adapters without bundling large databases."
        )
        st.dataframe(pd.DataFrame(profile.get("external_validation", [])), width="stretch", hide_index=True)

    st.markdown("### 7. Export Output")
    report = protein_analysis_pdf(document.name, document.sequence, result)
    branded_download_button(
        st,
        "Download protein sequence analysis report as PDF",
        report,
        f"{document.name}_protein_analysis.pdf",
        "application/pdf",
        tool="Protein Sequence Analysis",
        width="stretch",
        key="download_protein_analysis_pdf_v2180",
    )
    st.caption(
        "Results are sequence-derived estimates. Post-translational modifications, cofactors, "
        "oligomerization and experimental buffer conditions are not modelled."
    )

    st.markdown("### 8. Method and References")
    with st.expander("Evidence and calculation notes", expanded=False):
        st.markdown(
            "The report is calculated from the supplied protein sequence only. It does not infer "
            "an ORF or model post-translational modifications, cofactors or oligomerization."
        )
        for reference in protein_property_references():
            st.markdown(f"- [{reference.citation}]({reference.url})")
        for reference in protein_profiling_references():
            st.markdown(f"- [{reference['label']}]({reference['url']})")
