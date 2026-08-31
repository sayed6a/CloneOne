"""Public, memory-only CRISPR guide RNA and PAM Site Finder."""

from __future__ import annotations

import json
from copy import deepcopy

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import MEBIBYTE, clear_keys, session_upload_bytes
from cloneone.security import guarded_operation
from cloneone.services.crispr_design import (
    MAX_OFFTARGET_GUIDES,
    analyze_crispr_off_targets,
    build_crispr_workbook,
    envelope_json,
    find_guides,
    guide_csv,
    guide_fasta,
    guide_features,
    guide_rows,
    off_target_csv,
    validate_target_region,
)
from cloneone.services.crispr_rules import (
    RULE_CATALOG_RELEASE,
    RULE_CATALOG_REVIEW_STATUS,
    crispr_systems,
    effector_rules,
    get_effector_rule,
)
from cloneone.services.plasmid_mapping import genbank_export, map_png, map_svg
from cloneone.services.sequence_io import parse_uploaded_sequences
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)
from cloneone.ui.upload_controls import limited_file_uploader

RESULT_KEY = "crispr_guide_result_v2144"
INPUT_KEY = "crispr_guide_input_v2144"
DOCUMENT_KEY = "crispr_guide_document_v2144"
BACKGROUND_KEY = "crispr_guide_background_v2144"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("crispr_guide_",),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, INPUT_KEY, BACKGROUND_KEY),
    )


def _sync_document(document: SequenceDocument) -> None:
    if st.session_state.get(DOCUMENT_KEY) == document.record_id:
        return
    clear_keys(
        st.session_state,
        prefixes=("crispr_guide_target_", "crispr_guide_selected_"),
        exact=(RESULT_KEY, INPUT_KEY, BACKGROUND_KEY),
    )
    st.session_state[DOCUMENT_KEY] = document.record_id


def _load_background(uploaded) -> None:
    documents = parse_uploaded_sequences(uploaded, source_method="crispr_off_target_background")
    if not documents:
        raise ValueError("No genome/background sequence record was found.")
    invalid = [
        document.name for document in documents if document.molecule_type is not MoleculeType.DNA
    ]
    if invalid:
        raise ValueError("Every genome/background record must be DNA: " + ", ".join(invalid))
    st.session_state[BACKGROUND_KEY] = documents


def _render_background_input() -> list[SequenceDocument]:
    with st.container(border=True):
        st.markdown("### 3. Optional genome/background sequence")
        st.caption(
            "Used only for local off-target nomination. Multi-record FASTA and annotated GenBank/EMBL "
            "are supported; annotations are used only to label overlapping functional context."
        )
        uploaded = limited_file_uploader(
            "Genome/background file",
            role="genome",
            slot="crispr_guide_background_upload_v2144",
            key="crispr_guide_background_upload_v2144",
            type=("fasta", "fa", "fas", "fna", "ffn", "frn", "gb", "gbk", "genbank", "embl"),
            help="Optional; up to 25 MB and subject to the 30 MB total session limit.",
        )
        if st.button(
            "Load genome/background file",
            width="stretch",
            disabled=uploaded is None,
            key="crispr_guide_load_background_v2144",
        ):
            try:
                _load_background(uploaded)
            except Exception as exc:  # noqa: BLE001 - parsing errors are user-facing.
                st.error(str(exc))
        backgrounds = list(st.session_state.get(BACKGROUND_KEY, []))
        if backgrounds:
            st.success(
                f"Loaded {len(backgrounds)} background record(s), "
                f"{sum(document.length for document in backgrounds):,} bp total."
            )
            annotated = sum(bool(document.features) for document in backgrounds)
            st.caption(
                f"{annotated} record(s) include source annotations. Unannotated loci are labelled "
                "'functional context unavailable', not assumed noncoding."
            )
        else:
            st.info("No background loaded; results will not claim genome-wide specificity.")
        st.caption(
            f"Session upload use: {session_upload_bytes(st.session_state) / MEBIBYTE:.2f} of 30 MB. "
            "CloneOne does not save these files."
        )
    return backgrounds


def _rule_label(rule) -> str:
    return f"{rule.effector} · {rule.pam_iupac} · {rule.default_guide_length} nt default"


def _render_rule(rule) -> None:
    st.markdown("#### Selected effector rule")
    metrics = st.columns(4)
    metrics[0].metric("Effector", rule.effector)
    metrics[1].metric("PAM site", rule.pam_iupac)
    metrics[2].metric("PAM position", rule.pam_side)
    metrics[3].metric("Seed screen", f"{rule.seed_length} nt {rule.seed_side}")
    st.caption(rule.pam_interpretation)
    st.caption(rule.guide_architecture)
    st.caption(f"Rule catalog {RULE_CATALOG_RELEASE} · {RULE_CATALOG_REVIEW_STATUS}")
    with st.expander("Effector limitations and source evidence", expanded=False):
        st.warning(
            "Only the selected native nuclease rule is applied. Base editors, prime editors, "
            "nickases, Cas13, engineered PAM variants and bulge-aware searches are not inferred."
        )
        for limitation in rule.limitations:
            st.markdown(f"- {limitation}")
        for reference in rule.references:
            st.markdown(f"[{reference.title}]({reference.url})")
            st.caption(reference.supports)


def _run_discovery(
    document: SequenceDocument,
    *,
    rule_id: str,
    start_1b: int,
    end_1b: int,
    guide_length: int,
    minimum_gc: float,
    maximum_gc: float,
) -> None:
    with guarded_operation("crispr_discovery", document.length):
        result = find_guides(
            document,
            rule_id=rule_id,
            start_1b=start_1b,
            end_1b=end_1b,
            guide_length=guide_length,
            minimum_gc=minimum_gc,
            maximum_gc=maximum_gc,
        )
    st.session_state[RESULT_KEY] = result
    st.session_state[INPUT_KEY] = document


def _candidate_label(guide: dict) -> str:
    return (
        f"#{guide['rank']} · {guide['guide_dna']} · {guide['pam_sequence']} · "
        f"{guide['strand']} · {guide['target_coordinates_1b']}"
    )


def _render_candidate_details(envelope: ResultEnvelope) -> list[str]:
    guides = envelope.results["guides"]
    st.markdown("### 5. Candidate guides")
    summary = st.columns(4)
    summary[0].metric("Candidates", f"{len(guides):,}")
    summary[1].metric("Effector", envelope.results["rule"]["effector"])
    summary[2].metric("PAM site", envelope.results["rule"]["pam_iupac"])
    summary[3].metric("On-target score", "Not calculated")
    if not guides:
        st.warning("No strict native-PAM candidate lies fully inside the selected target region.")
        return []

    table_rows = guide_rows(envelope)
    st.dataframe(pd.DataFrame(table_rows), width="stretch", hide_index=True)
    st.caption(
        "Ranking uses only the number of explicit warning flags and distance from 50% GC. It is not "
        "an experimental activity score. Select candidates manually for detailed review."
    )
    options = {guide["candidate_id"]: guide for guide in guides}
    selected_ids = st.multiselect(
        f"Candidates for detailed review, mapping and off-target screening (maximum {MAX_OFFTARGET_GUIDES})",
        tuple(options),
        format_func=lambda candidate_id: _candidate_label(options[candidate_id]),
        max_selections=MAX_OFFTARGET_GUIDES,
        key="crispr_guide_selected_ids_v2144",
    )
    for candidate_id in selected_ids:
        guide = options[candidate_id]
        with st.container(border=True):
            heading, quality = st.columns([4, 1])
            heading.markdown(f"#### Candidate #{guide['rank']} · {guide['effector']}")
            quality.metric("GC", f"{guide['gc_percent']:.1f}%")
            st.markdown("**DNA spacer, 5′→3′**")
            st.code(guide["guide_dna"], language=None, wrap_lines=True)
            st.markdown("**Guide RNA spacer, 5′→3′**")
            st.code(guide["guide_rna"], language=None, wrap_lines=True)
            details = st.columns(4)
            details[0].metric("PAM site", guide["pam_sequence"])
            details[1].metric("Strand", guide["strand"])
            details[2].metric("Target", guide["target_coordinates_1b"])
            details[3].metric("PAM coordinates", guide["pam_coordinates_1b"])
            cut_labels = "; ".join(
                f"{label}: after base {boundary}"
                for label, boundary in zip(
                    guide["cleavage_labels"], guide["cleavage_boundaries_0b"], strict=True
                )
            )
            st.caption(f"Expected cleavage boundary/boundaries: {cut_labels}")
            st.caption(guide["compatibility"])
            st.info(guide["on_target_method"])
            if guide["quality_warnings"]:
                for warning in guide["quality_warnings"]:
                    st.warning(warning)
            else:
                st.success(
                    "No configured GC, homopolymer, low-complexity or sequence self-match warning."
                )
            if guide["annotation_context"]:
                st.dataframe(
                    pd.DataFrame(guide["annotation_context"]), width="stretch", hide_index=True
                )
    return list(selected_ids)


def _run_off_targets(
    envelope: ResultEnvelope,
    document: SequenceDocument,
    backgrounds: list[SequenceDocument],
    selected_ids: list[str],
    maximum_total_mismatches: int,
    maximum_seed_mismatches: int,
) -> None:
    total_bases = document.length + sum(item.length for item in backgrounds)
    with guarded_operation("crispr_off_targets", total_bases):
        analyze_crispr_off_targets(
            envelope,
            document,
            backgrounds,
            guide_ids=selected_ids,
            maximum_total_mismatches=maximum_total_mismatches,
            maximum_seed_mismatches=maximum_seed_mismatches,
        )
    st.session_state[RESULT_KEY] = envelope


def _render_off_targets(
    envelope: ResultEnvelope,
    document: SequenceDocument,
    backgrounds: list[SequenceDocument],
    selected_ids: list[str],
) -> None:
    st.markdown("### 6. Local CRISPR off-target screen")
    st.warning(
        "Computational sequence matches do not guarantee cleavage, activity, specificity or safety. "
        "This local screen is not a clinical, regulatory or genome-wide validation method."
    )
    limits = st.columns(2)
    total_limit = limits[0].number_input(
        "Maximum total mismatches",
        min_value=0,
        max_value=4,
        value=4,
        key="crispr_guide_max_total_mismatches_v2144",
    )
    seed_limit = limits[1].number_input(
        "Maximum PAM-proximal seed mismatches",
        min_value=0,
        max_value=int(total_limit),
        value=min(2, int(total_limit)),
        key="crispr_guide_max_seed_mismatches_v2144",
    )
    if st.button(
        "Screen selected guides locally",
        type="primary",
        width="stretch",
        disabled=not selected_ids,
        key="crispr_guide_run_offtargets_v2144",
    ):
        try:
            _run_off_targets(
                envelope,
                document,
                backgrounds,
                selected_ids,
                int(total_limit),
                int(seed_limit),
            )
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    summary = envelope.results.get("off_target_summary") or {}
    if summary:
        st.dataframe(pd.DataFrame(summary.values()), width="stretch", hide_index=True)
        hits = envelope.results.get("off_targets") or []
        if hits:
            st.dataframe(pd.DataFrame(hits), width="stretch", hide_index=True)
        else:
            st.info(
                "No alternate strict-PAM site met the selected mismatch thresholds in the supplied sequences."
            )
        st.caption(
            "Risk ranks are transparent mismatch/seed categories, not cleavage probabilities. Bulges, "
            "non-canonical PAMs, chromatin and cellular context are not assessed."
        )


def _selected_payload(envelope: ResultEnvelope, selected_ids: list[str]) -> str:
    payload = envelope.to_dict()
    selected = set(selected_ids)
    payload["results"]["guides"] = [
        guide for guide in payload["results"]["guides"] if guide["candidate_id"] in selected
    ]
    payload["results"]["off_targets"] = [
        hit for hit in payload["results"].get("off_targets", []) if hit["guide_id"] in selected
    ]
    payload["results"]["off_target_summary"] = {
        key: value
        for key, value in payload["results"].get("off_target_summary", {}).items()
        if key in selected
    }
    return json.dumps(payload, indent=2, sort_keys=True) + "\n"


def _annotated_document(
    document: SequenceDocument,
    envelope: ResultEnvelope,
    selected_ids: list[str],
) -> tuple[SequenceDocument, list[dict]]:
    features = deepcopy(document.features) + guide_features(envelope, selected_ids=selected_ids)
    annotated = deepcopy(document)
    annotated.features = features
    annotated.description = (
        (document.description + " ").strip()
        + "CloneOne computational CRISPR candidates; experimental validation required."
    ).strip()
    return annotated, features


def _send_to_basic_tool(document: SequenceDocument, tool: str) -> None:
    set_shared_input([document], source_label="CRISPR guide candidate hand-off")
    st.session_state["basic_tools_active_v2137"] = tool


def _send_to_ai_review(payload: str) -> None:
    st.session_state["ai_review_handoff_content_v2143"] = payload
    st.session_state["ai_review_content_v2143"] = payload
    st.session_state["workflow_tabs"] = "AI Review"
    st.session_state["cloneone_surface_v2137"] = "cloning"


def _render_exports_and_handoffs(
    envelope: ResultEnvelope,
    document: SequenceDocument,
    selected_ids: list[str],
) -> None:
    st.markdown("### 7. Exports")
    workbook = build_crispr_workbook(envelope, document)
    first = st.columns(4)
    first[0].download_button(
        "All guide FASTA",
        guide_fasta(envelope),
        file_name=f"{document.name}_crispr_guides.fasta",
        mime="text/plain",
        width="stretch",
        key="crispr_guide_fasta_v2144",
    )
    first[1].download_button(
        "Guide CSV",
        guide_csv(envelope),
        file_name=f"{document.name}_crispr_guides.csv",
        mime="text/csv",
        width="stretch",
        key="crispr_guide_csv_v2144",
    )
    first[2].download_button(
        "Audit JSON",
        envelope_json(envelope),
        file_name=f"{document.name}_crispr_audit.json",
        mime="application/json",
        width="stretch",
        key="crispr_guide_json_v2144",
    )
    first[3].download_button(
        "Expanded Excel",
        workbook,
        file_name=f"{document.name}_crispr_design.xlsx",
        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        width="stretch",
        key="crispr_guide_excel_v2144",
    )
    st.download_button(
        "Off-target CSV",
        off_target_csv(envelope),
        file_name=f"{document.name}_crispr_offtargets.csv",
        mime="text/csv",
        width="stretch",
        key="crispr_guide_offtarget_csv_v2144",
    )

    if not selected_ids:
        st.info(
            "Select at least one candidate above to create annotated GenBank, SVG and PNG outputs."
        )
        return
    annotated, features = _annotated_document(document, envelope, selected_ids)
    svg = map_svg(
        annotated, features, topology=document.topology, title=f"{document.name} CRISPR candidates"
    )
    png = map_png(
        annotated,
        features,
        topology=document.topology,
        dpi=300,
        title=f"{document.name} CRISPR candidates",
    )
    genbank = genbank_export(
        annotated,
        features,
        name=f"{document.name}_CRISPR_candidates",
        topology=document.topology,
    )
    selected_downloads = st.columns(3)
    selected_downloads[0].download_button(
        "Selected annotated GenBank",
        genbank,
        file_name=f"{document.name}_selected_crispr_candidates.gb",
        mime="text/plain",
        width="stretch",
        key="crispr_guide_genbank_v2144",
    )
    selected_downloads[1].download_button(
        "Selected map SVG",
        svg,
        file_name=f"{document.name}_selected_crispr_candidates.svg",
        mime="image/svg+xml",
        width="stretch",
        key="crispr_guide_svg_v2144",
    )
    selected_downloads[2].download_button(
        "Selected map PNG",
        png,
        file_name=f"{document.name}_selected_crispr_candidates.png",
        mime="image/png",
        width="stretch",
        key="crispr_guide_png_v2144",
    )

    st.markdown("### 8. Explicit hand-offs")
    payload = _selected_payload(envelope, selected_ids)
    handoffs = st.columns(4)
    for column, tool in zip(
        handoffs,
        ("Plasmid Mapper", "Find Restriction Sites & Map", "Design Primers"),
        strict=False,
    ):
        column.button(
            f"Open {tool}",
            width="stretch",
            key=f"crispr_guide_handoff_{tool.lower().replace(' ', '_')}_v2144",
            on_click=_send_to_basic_tool,
            args=(annotated, tool),
        )
    handoffs[3].button(
        "Open AI Review preview",
        width="stretch",
        key="crispr_guide_handoff_ai_v2144",
        on_click=_send_to_ai_review,
        args=(payload,),
        help="Transfers only selected result JSON. AI Review remains preview-only and sends nothing.",
    )
    st.info(
        "Project Directory and server-side saving are unavailable in the public deployment. "
        "Download any output you want to keep; Reset clears this tool's session data."
    )


def render_crispr_guide_finder_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("CRISPR-Cas Guide RNA and PAM Site Finder")
    reset.button(
        "Reset tool",
        width="stretch",
        key="crispr_guide_reset_v2144",
        on_click=_reset_tool,
    )
    st.write(
        "Find strict native-PAM DNA guide candidates on both strands, inspect expected cleavage "
        "coordinates and run an optional local mismatch screen against submitted background sequences."
    )
    st.warning(
        "Research-use computational support only. A candidate is not proof of editing activity, "
        "specificity, safety or a successful biological outcome."
    )

    document = render_shared_sequence_input(
        key_prefix="crispr_guide_v2144",
        accepted_molecule="DNA",
        default_category="insert",
    )
    valid_document = bool(
        document and document.is_valid and document.molecule_type is MoleculeType.DNA
    )
    if not valid_document:
        return
    _sync_document(document)

    with st.container(border=True):
        st.markdown("### 2. Target region and effector")
        coordinates = st.columns(2)
        start_1b = coordinates[0].number_input(
            "Target start (1-based)",
            min_value=1,
            max_value=document.length,
            value=1,
            key="crispr_guide_target_start_v2144",
        )
        end_1b = coordinates[1].number_input(
            "Target end (1-based inclusive)",
            min_value=1,
            max_value=document.length,
            value=document.length,
            key="crispr_guide_target_end_v2144",
        )
        system = st.selectbox(
            "CRISPR system",
            crispr_systems(),
            key="crispr_guide_system_v2144",
        )
        rules = effector_rules(system)
        rule_labels = {_rule_label(rule): rule.rule_id for rule in rules}
        rule_label = st.selectbox(
            "Native DNA-targeting effector",
            tuple(rule_labels),
            key="crispr_guide_effector_v2144",
        )
        rule = get_effector_rule(rule_labels[rule_label])
        guide_length = st.selectbox(
            "Guide spacer length (nt)",
            rule.guide_lengths,
            index=rule.guide_lengths.index(rule.default_guide_length),
            key="crispr_guide_length_v2144",
        )
        gc_columns = st.columns(2)
        minimum_gc = gc_columns[0].number_input(
            "GC warning threshold, minimum (%)",
            min_value=0.0,
            max_value=100.0,
            value=30.0,
            step=1.0,
            key="crispr_guide_min_gc_v2144",
        )
        maximum_gc = gc_columns[1].number_input(
            "GC warning threshold, maximum (%)",
            min_value=0.0,
            max_value=100.0,
            value=70.0,
            step=1.0,
            key="crispr_guide_max_gc_v2144",
        )
        _render_rule(rule)
        try:
            validate_target_region(document, int(start_1b), int(end_1b))
            region_valid = float(minimum_gc) <= float(maximum_gc)
            if not region_valid:
                st.error("Minimum GC threshold cannot exceed the maximum threshold.")
        except ValueError as exc:
            st.error(str(exc))
            region_valid = False
        if st.button(
            "Generate guide candidates",
            type="primary",
            width="stretch",
            disabled=not region_valid,
            key="crispr_guide_run_v2144",
        ):
            try:
                _run_discovery(
                    document,
                    rule_id=rule.rule_id,
                    start_1b=int(start_1b),
                    end_1b=int(end_1b),
                    guide_length=int(guide_length),
                    minimum_gc=float(minimum_gc),
                    maximum_gc=float(maximum_gc),
                )
            except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
                st.error(str(exc))

    backgrounds = _render_background_input()
    envelope = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if envelope.input_ids != [document.record_id]:
        st.warning("The loaded target changed. Generate guide candidates again to refresh results.")
        return
    for warning in envelope.warnings:
        st.warning(warning)
    selected_ids = _render_candidate_details(envelope)
    if envelope.results["guides"]:
        _render_off_targets(envelope, result_input, backgrounds, selected_ids)
        _render_exports_and_handoffs(envelope, result_input, selected_ids)
