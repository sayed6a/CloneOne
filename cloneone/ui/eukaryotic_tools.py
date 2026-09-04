"""Simple public interfaces for CloneOne's eukaryotic analysis tools."""

from __future__ import annotations

from typing import Any

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.eukaryotic_analysis import (
    EUKARYOTIC_EXPRESSION_MODES,
    EUKARYOTIC_HOST_PROFILES,
    EUKARYOTIC_INPUT_TYPES,
    analyze_protein_targeting,
    candidate_by_id,
    eukaryotic_cassette_csv,
    eukaryotic_sequence_csv,
    inspect_eukaryotic_sequence,
    protein_fasta,
    protein_targeting_csv,
    translate_eukaryotic_candidate,
    validate_eukaryotic_cassette,
)
from cloneone.services.export_branding import branded_download_button, safe_export_stem
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)

GENETIC_CODE_OPTIONS = {
    "Standard nuclear code (NCBI table 1)": 1,
    "Vertebrate mitochondrial code (NCBI table 2)": 2,
    "Yeast mitochondrial code (NCBI table 3)": 3,
    "Mold/protozoan mitochondrial code (NCBI table 4)": 4,
    "Invertebrate mitochondrial code (NCBI table 5)": 5,
    "Alternative yeast nuclear code (NCBI table 12)": 12,
}

SEQUENCE_RESULT_KEY = "eukaryotic_sequence_result_v2190"
SEQUENCE_RESULT_CONTEXT_KEY = "eukaryotic_sequence_context_v2190"
TRANSLATED_PROTEIN_KEY = "eukaryotic_sequence_protein_v2190"
TRANSLATED_CANDIDATE_KEY = "eukaryotic_sequence_translated_candidate_v2190"

TARGETING_RESULT_KEY = "protein_targeting_result_v2190"
TARGETING_CONTEXT_KEY = "protein_targeting_context_v2190"

CASSETTE_RESULT_KEY = "eukaryotic_cassette_result_v2190"
CASSETTE_CONTEXT_KEY = "eukaryotic_cassette_context_v2190"


def _reset(prefix: str, *exact: str) -> None:
    clear_keys(
        st.session_state,
        prefixes=(prefix,),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, *exact),
    )


def _tool_header(title: str, description: str, *, reset_key: str, callback: Any) -> None:
    heading, action = st.columns([4.8, 1.2], vertical_alignment="center")
    heading.subheader(title)
    action.button("Reset tool", width="stretch", key=reset_key, on_click=callback)
    st.write(description)


def _host_profile_select(key: str) -> str:
    host_profile = st.selectbox(
        "Eukaryotic host profile",
        tuple(EUKARYOTIC_HOST_PROFILES),
        key=key,
        help=(
            "The profile records the intended biological context and changes applicable vector checks. "
            "It does not supply a biological sequence or turn a motif into verified evidence."
        ),
    )
    st.caption(EUKARYOTIC_HOST_PROFILES[host_profile]["description"])
    return host_profile


def _references(envelope: ResultEnvelope, text: str) -> None:
    with st.expander("Evidence, limitations and references", expanded=False):
        st.markdown(text)
        for warning in envelope.warnings:
            st.markdown(f"- {warning}")
        for reference in envelope.references:
            st.markdown(f"- [{reference.citation or reference.title}]({reference.url})")


def _send_protein(protein: SequenceDocument, target: str) -> None:
    set_shared_input([protein], source_label="Eukaryotic CDS translation hand-off")
    st.session_state["basic_tools_domain_v2190"] = "Eukaryotic Analysis"
    st.session_state["basic_tools_active_v2137"] = target


def _send_vector(document: SequenceDocument, target: str) -> None:
    set_shared_input([document], source_label="Eukaryotic cassette validation hand-off")
    st.session_state["basic_tools_domain_v2190"] = "Eukaryotic Analysis"
    st.session_state["basic_tools_active_v2137"] = target


def _sequence_reset() -> None:
    _reset(
        "eukaryotic_sequence_",
        SEQUENCE_RESULT_KEY,
        SEQUENCE_RESULT_CONTEXT_KEY,
        TRANSLATED_PROTEIN_KEY,
        TRANSLATED_CANDIDATE_KEY,
    )


def _candidate_table(candidates: list[dict[str, Any]]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Candidate": item.get("label"),
                "Class": item.get("candidate_class"),
                "Coordinates (1-based)": f"{item.get('ui_start')}–{item.get('ui_end')}",
                "Strand": "+" if item.get("strand") == 1 else "−",
                "Length (nt)": item.get("length_nt"),
                "ATG start": item.get("complete_start"),
                "Terminal stop": item.get("complete_stop"),
                "Length divisible by 3": item.get("in_frame_length"),
                "Kozak core": item.get("kozak_class"),
                "Context": item.get("kozak_context"),
                "Kozak scope": item.get("kozak_scope"),
            }
            for item in candidates
        ]
    )


def render_eukaryotic_sequence_tool() -> None:
    """Render transcript/CDS inspection with an explicit translation action."""
    _tool_header(
        "Eukaryotic CDS & Transcript Analysis",
        "Inspect a declared CDS, transcript or annotated genomic record. Imported annotations and short motif candidates remain clearly separated, and genomic DNA is never translated as a confirmed gene without a selected CDS.",
        reset_key="eukaryotic_sequence_reset_v2190",
        callback=_sequence_reset,
    )

    with st.container(border=True):
        st.markdown("### 1. Eukaryotic context")
        columns = st.columns(3)
        with columns[0]:
            host_profile = _host_profile_select("eukaryotic_sequence_host_v2190")
        input_type = columns[1].selectbox(
            "Input interpretation",
            EUKARYOTIC_INPUT_TYPES,
            key="eukaryotic_sequence_input_type_v2190",
            help="Choose genomic DNA only when the uploaded annotation and intended interpretation are known.",
        )
        genetic_code_label = columns[2].selectbox(
            "Genetic code",
            tuple(GENETIC_CODE_OPTIONS),
            key="eukaryotic_sequence_code_v2190",
        )
        genetic_code = GENETIC_CODE_OPTIONS[genetic_code_label]
        if input_type == "Unannotated genomic DNA":
            st.info(
                "Only imported features and transparent motif candidates will be reported. Exon structure and a protein sequence will not be inferred."
            )

    document = render_shared_sequence_input(
        key_prefix="eukaryotic_sequence_input_v2190",
        accepted_molecule=("DNA", "RNA"),
        default_category="insert",
        section_title="2. Sequence input",
    )
    valid_input = (
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type in {MoleculeType.DNA, MoleculeType.RNA}
    )
    context = (
        document.record_id if isinstance(document, SequenceDocument) else "",
        input_type,
        host_profile,
        genetic_code,
    )
    if st.button(
        "Analyze eukaryotic sequence",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="eukaryotic_sequence_run_v2190",
    ):
        try:
            assert document is not None
            with guarded_operation("eukaryotic_sequence", document.length):
                envelope = inspect_eukaryotic_sequence(
                    document,
                    input_type=input_type,
                    host_profile=host_profile,
                    genetic_code=genetic_code,
                )
            st.session_state[SEQUENCE_RESULT_KEY] = envelope
            st.session_state[SEQUENCE_RESULT_CONTEXT_KEY] = context
            st.session_state.pop(TRANSLATED_PROTEIN_KEY, None)
            st.session_state.pop(TRANSLATED_CANDIDATE_KEY, None)
        except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
            st.error(str(exc))

    envelope = st.session_state.get(SEQUENCE_RESULT_KEY)
    if not isinstance(envelope, ResultEnvelope):
        return
    if context != st.session_state.get(SEQUENCE_RESULT_CONTEXT_KEY):
        st.warning(
            "The input or analysis context changed. Run the analysis again to refresh the results."
        )
        return

    st.markdown("### 3. Analysis results")
    summary = envelope.results["summary"]
    metrics = st.columns(4)
    metrics[0].metric("Length", f"{summary['length_nt']:,} nt")
    metrics[1].metric("Imported features", summary["annotation_count"])
    metrics[2].metric("CDS candidates", summary["cds_candidate_count"])
    metrics[3].metric("Poly(A) motifs", summary["polyadenylation_motif_count"])
    for warning in envelope.warnings:
        st.warning(warning)

    annotations = envelope.results.get("annotations", [])
    if annotations:
        with st.expander("Coordinate-assigned imported annotations", expanded=True):
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "Feature": item["feature"],
                            "Type": item["type"],
                            "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                            "Strand": item.get("strand"),
                            "Evidence": item["evidence"],
                        }
                        for item in annotations
                    ]
                ),
                width="stretch",
                hide_index=True,
            )
    candidates = envelope.results.get("cds_candidates", [])
    if candidates:
        st.dataframe(_candidate_table(candidates), width="stretch", hide_index=True)
    motifs = envelope.results.get("polyadenylation_candidates", [])
    if motifs:
        with st.expander("Polyadenylation motif candidates", expanded=False):
            st.caption("These are exact short-motif matches, not confirmed RNA-processing sites.")
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "Motif": item["motif"],
                            "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                            "Strand": "+" if item["strand"] == 1 else "−",
                            "Evidence": item["evidence"],
                        }
                        for item in motifs
                    ]
                ),
                width="stretch",
                hide_index=True,
            )

    if candidates:
        st.markdown("### 4. Translate selected CDS")
        labels = {
            item["candidate_id"]: (
                f"{item['label']} · {item['ui_start']}–{item['ui_end']} · {item['length_nt']} nt"
            )
            for item in candidates
        }
        selected_id = st.selectbox(
            "CDS candidate",
            tuple(labels),
            format_func=lambda value: labels[value],
            key="eukaryotic_sequence_candidate_v2190",
        )
        selected = candidate_by_id(envelope, selected_id)
        st.markdown("#### Selected CDS DNA sequence")
        st.caption(
            f"{selected['label']} · {selected['ui_start']}–{selected['ui_end']} · "
            "shown in the annotated coding orientation"
        )
        selected_sequence = str(selected.get("sequence") or "")
        wrapped_dna = "\n".join(
            selected_sequence[index : index + 80] for index in range(0, len(selected_sequence), 80)
        )
        st.code(wrapped_dna, language=None, wrap_lines=True)
        st.caption("Translation begins only after the button is clicked.")
        if st.button(
            "Translate selected CDS",
            type="primary",
            width="stretch",
            key="eukaryotic_sequence_translate_v2190",
        ):
            try:
                assert document is not None
                protein = translate_eukaryotic_candidate(
                    document,
                    selected,
                    genetic_code=genetic_code,
                )
                st.session_state[TRANSLATED_PROTEIN_KEY] = protein
                st.session_state[TRANSLATED_CANDIDATE_KEY] = selected_id
            except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
                st.error(str(exc))

        protein = st.session_state.get(TRANSLATED_PROTEIN_KEY)
        translated_id = st.session_state.get(TRANSLATED_CANDIDATE_KEY)
        if isinstance(protein, SequenceDocument) and translated_id == selected_id:
            st.markdown("#### Generated protein sequence")
            st.caption(f"{protein.name} · {protein.length:,} amino-acid symbols · *=stop")
            st.code(protein.sequence, language=None, wrap_lines=True)
            handoffs = st.columns(2)
            handoffs[0].button(
                "Proceed to Protein Sequence Analysis",
                width="stretch",
                key="eukaryotic_sequence_to_protein_v2190",
                on_click=_send_protein,
                args=(protein, "Protein Sequence Analysis"),
            )
            handoffs[1].button(
                "Proceed to Protein Targeting & Secretion Analysis",
                width="stretch",
                key="eukaryotic_sequence_to_targeting_v2190",
                on_click=_send_protein,
                args=(protein, "Protein Targeting & Secretion Analysis"),
            )
    else:
        st.markdown("### 4. Translate selected CDS")
        st.info(
            "Translation is unavailable because no user-declared or coordinate-assigned CDS "
            "candidate is available in this analysis."
        )

    st.markdown("### 5. Export Output")
    output_stem = safe_export_stem(summary["sequence_name"], fallback="eukaryotic_sequence")
    translated = st.session_state.get(TRANSLATED_PROTEIN_KEY)
    translated_id = st.session_state.get(TRANSLATED_CANDIDATE_KEY)
    export_columns = st.columns(2)
    branded_download_button(
        export_columns[0],
        "Download sequence analysis as CSV",
        eukaryotic_sequence_csv(envelope),
        file_name=f"{output_stem}_eukaryotic_analysis.csv",
        mime="text/csv",
        tool="Eukaryotic CDS & Transcript Analysis",
        width="stretch",
        key="eukaryotic_sequence_csv_v2190",
    )
    if isinstance(translated, SequenceDocument) and translated_id:
        branded_download_button(
            export_columns[1],
            "Download generated protein as FASTA",
            protein_fasta(translated),
            file_name=f"{safe_export_stem(translated.name, fallback='translated_protein')}.faa",
            mime="text/x-fasta",
            tool="Eukaryotic CDS & Transcript Analysis",
            width="stretch",
            key="eukaryotic_sequence_fasta_v2190",
        )
    else:
        export_columns[1].caption(
            "Protein FASTA becomes available only after manual translation generates a protein sequence."
        )

    st.markdown("### 6. Method and References")
    _references(
        envelope,
        "Imported annotations are displayed as supplied. Kozak core positions and polyadenylation motifs are transparent sequence screens and remain candidates. CloneOne does not infer splice isoforms from unannotated genomic DNA.",
    )


def _targeting_reset() -> None:
    _reset("protein_targeting_", TARGETING_RESULT_KEY, TARGETING_CONTEXT_KEY)


def render_protein_targeting_tool() -> None:
    """Render the transparent eukaryotic targeting-motif screen."""
    _tool_header(
        "Protein Targeting & Secretion Analysis",
        "Screen a protein for transparent targeting and processing motifs. Results are candidates for review, not model-based localization or experimental evidence.",
        reset_key="protein_targeting_reset_v2190",
        callback=_targeting_reset,
    )
    with st.container(border=True):
        st.markdown("### 1. Host context")
        host_profile = _host_profile_select("protein_targeting_host_v2190")
    document = render_shared_sequence_input(
        key_prefix="protein_targeting_input_v2190",
        accepted_molecule="protein",
        default_category="insert",
        section_title="2. Protein sequence input",
    )
    valid_input = (
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type is MoleculeType.PROTEIN
    )
    context = (
        document.record_id if isinstance(document, SequenceDocument) else "",
        host_profile,
    )
    if st.button(
        "Analyze targeting and secretion motifs",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="protein_targeting_run_v2190",
    ):
        try:
            assert document is not None
            with guarded_operation("protein_targeting", document.length):
                envelope = analyze_protein_targeting(document, host_profile=host_profile)
            st.session_state[TARGETING_RESULT_KEY] = envelope
            st.session_state[TARGETING_CONTEXT_KEY] = context
        except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
            st.error(str(exc))

    envelope = st.session_state.get(TARGETING_RESULT_KEY)
    if not isinstance(envelope, ResultEnvelope):
        return
    if context != st.session_state.get(TARGETING_CONTEXT_KEY):
        st.warning(
            "The protein or host context changed. Run the analysis again to refresh the results."
        )
        return

    st.markdown("### 3. Analysis results")
    summary = envelope.results["summary"]
    metrics = st.columns(3)
    metrics[0].metric("Protein length", f"{summary['protein_length_aa']:,} aa")
    metrics[1].metric("Motif/region findings", summary["finding_count"])
    metrics[2].metric("Host profile", summary["host_profile"])
    findings = envelope.results.get("findings", [])
    if findings:
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "Finding": item["type"],
                        "Motif/region": item["label"],
                        "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                        "Interpretation": item["interpretation"],
                        "Evidence": item["evidence"],
                    }
                    for item in findings
                ]
            ),
            width="stretch",
            hide_index=True,
        )
    else:
        st.info("No motif represented by the current transparent screen was detected.")
    for warning in envelope.warnings:
        st.warning(warning)

    if isinstance(document, SequenceDocument):
        st.markdown("### 4. Continue with this protein")
        st.button(
            "Proceed to Protein Sequence Analysis",
            width="stretch",
            key="protein_targeting_to_protein_v2190",
            on_click=_send_protein,
            args=(document, "Protein Sequence Analysis"),
        )

    st.markdown("### 5. Export Output")
    output_stem = safe_export_stem(summary["sequence_name"], fallback="protein_targeting")
    branded_download_button(
        st,
        "Download targeting analysis as CSV",
        protein_targeting_csv(envelope),
        file_name=f"{output_stem}_targeting_analysis.csv",
        mime="text/csv",
        tool="Protein Targeting & Secretion Analysis",
        width="stretch",
        key="protein_targeting_csv_v2190",
    )
    st.caption(
        "No protein sequence file is offered because this tool analyzes the supplied protein and does not generate a new sequence."
    )

    st.markdown("### 6. Method and References")
    _references(
        envelope,
        "Exact N-X-S/T, C-terminal retention/PTS1-like and basic-cluster motifs are reported together with a declared hydrophobic-window heuristic. Full signal-peptide cleavage and localization prediction require validated external models.",
    )


def _cassette_reset() -> None:
    _reset("eukaryotic_cassette_", CASSETTE_RESULT_KEY, CASSETTE_CONTEXT_KEY)


def render_eukaryotic_cassette_tool() -> None:
    """Render purpose-aware eukaryotic expression-cassette validation."""
    _tool_header(
        "Eukaryotic Expression Cassette Validator",
        "Review an annotated mammalian, insect or yeast vector according to its intended expression mode. Only coordinate-assigned user annotations are treated as identified modules.",
        reset_key="eukaryotic_cassette_reset_v2190",
        callback=_cassette_reset,
    )
    with st.container(border=True):
        st.markdown("### 1. Host and vector context")
        columns = st.columns(2)
        with columns[0]:
            host_profile = _host_profile_select("eukaryotic_cassette_host_v2190")
        expression_mode = columns[1].selectbox(
            "Expression/vector mode",
            EUKARYOTIC_EXPRESSION_MODES,
            key="eukaryotic_cassette_mode_v2190",
        )
        options = st.columns(2)
        require_bacterial_propagation = options[0].checkbox(
            "Require bacterial propagation module",
            value=expression_mode != "Stable/integrating construct",
            key="eukaryotic_cassette_bacterial_v2190",
            help="Checks for an annotated bacterial origin and bacterial selection marker.",
        )
        require_target_selection = options[1].checkbox(
            "Require final-host selection marker",
            value=False,
            key="eukaryotic_cassette_selection_v2190",
        )
        st.caption(
            "A classical MCS is never required automatically. Episomal maintenance is checked only for episomal/shuttle mode; an integrating construct does not require a eukaryotic origin solely because it integrates."
        )

    document = render_shared_sequence_input(
        key_prefix="eukaryotic_cassette_input_v2190",
        accepted_molecule="DNA",
        default_category="plasmid",
        section_title="2. Annotated vector or cassette input",
    )
    valid_input = (
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type is MoleculeType.DNA
    )
    context = (
        document.record_id if isinstance(document, SequenceDocument) else "",
        host_profile,
        expression_mode,
        require_bacterial_propagation,
        require_target_selection,
    )
    if st.button(
        "Validate expression cassette",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="eukaryotic_cassette_run_v2190",
    ):
        try:
            assert document is not None
            with guarded_operation("eukaryotic_cassette", document.length):
                envelope = validate_eukaryotic_cassette(
                    document,
                    host_profile=host_profile,
                    expression_mode=expression_mode,
                    require_bacterial_propagation=require_bacterial_propagation,
                    require_target_selection=require_target_selection,
                )
            st.session_state[CASSETTE_RESULT_KEY] = envelope
            st.session_state[CASSETTE_CONTEXT_KEY] = context
        except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
            st.error(str(exc))

    envelope = st.session_state.get(CASSETTE_RESULT_KEY)
    if not isinstance(envelope, ResultEnvelope):
        return
    if context != st.session_state.get(CASSETTE_CONTEXT_KEY):
        st.warning(
            "The input or vector context changed. Run validation again to refresh the results."
        )
        return

    st.markdown("### 3. Validation results")
    summary = envelope.results["summary"]
    metrics = st.columns(4)
    metrics[0].metric("Length", f"{summary['sequence_length_bp']:,} bp")
    metrics[1].metric("Identified modules", summary["identified_module_count"])
    metrics[2].metric("Missing checks", summary["missing_check_count"])
    metrics[3].metric("Status", summary["status"])
    checks = envelope.results.get("checks", [])
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Check": item["check"],
                    "Status": item["status"],
                    "Interpretation": item["message"],
                    "Evidence": item["evidence"],
                }
                for item in checks
            ]
        ),
        width="stretch",
        hide_index=True,
    )
    modules = envelope.results.get("modules", [])
    if modules:
        with st.expander("Identified coordinate-assigned modules", expanded=True):
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "Module": item["label"],
                            "Category": item["category"],
                            "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                            "Strand": item.get("strand"),
                            "Host hints": ", ".join(item.get("host_hints") or ()),
                            "Evidence": item["evidence"],
                        }
                        for item in modules
                    ]
                ),
                width="stretch",
                hide_index=True,
            )
    for warning in envelope.warnings:
        st.warning(warning)

    if isinstance(document, SequenceDocument):
        st.markdown("### 4. Continue with the reviewed input")
        handoffs = st.columns(2)
        handoffs[0].button(
            "Proceed to Design and Generate Plasmid/Vector",
            width="stretch",
            key="eukaryotic_cassette_to_design_v2190",
            on_click=_send_vector,
            args=(document, "Design and Generate Plasmid/Vector"),
        )
        handoffs[1].button(
            "Proceed to Illustrate Plasmid/Vector/Multiple CDS",
            width="stretch",
            key="eukaryotic_cassette_to_map_v2190",
            on_click=_send_vector,
            args=(document, "Illustrate Plasmid/Vector/Multiple CDS"),
        )

    st.markdown("### 5. Export Output")
    output_stem = safe_export_stem(summary["sequence_name"], fallback="eukaryotic_cassette")
    branded_download_button(
        st,
        "Download cassette validation as CSV",
        eukaryotic_cassette_csv(envelope),
        file_name=f"{output_stem}_cassette_validation.csv",
        mime="text/csv",
        tool="Eukaryotic Expression Cassette Validator",
        width="stretch",
        key="eukaryotic_cassette_csv_v2190",
    )
    st.caption(
        "No DNA sequence file is offered because validation does not generate or alter a sequence."
    )

    st.markdown("### 6. Method and References")
    _references(
        envelope,
        "Validation is purpose-aware: transient, integrating, episomal/shuttle and baculovirus-transfer contexts use different requirements. Results depend on imported labels and coordinates and require expert review.",
    )
