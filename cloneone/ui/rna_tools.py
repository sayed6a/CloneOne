"""Standalone RNA analysis tools and RNA Expression Cloning workflow."""

from __future__ import annotations

import copy
import hashlib

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.services.export_branding import branded_download_button
from cloneone.services.rna_analysis import (
    EUKARYOTIC_DOMAIN,
    PROKARYOTIC_DOMAIN,
    RNA_DOMAINS,
    classify_rna_sequence,
    predict_secondary_structure,
    rna_analysis_csv,
    viennarna_available,
)
from cloneone.services.rna_expression import (
    EUKARYOTIC_RNA_HOSTS,
    PROKARYOTIC_RNA_HOSTS,
    RNA_OBJECTIVES,
    RNA_OPTIMIZATION_MODES,
    RNAExpressionRequest,
    assemble_rna_expression_cassette,
    cassette_fasta,
    host_options,
    plan_rna_expression,
    rna_expression_plan_csv,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)

RNA_ANALYSIS_HANDOFF_KEY = "rna_analysis_expression_handoff_v110"
RNA_EXPRESSION_TAB = "RNA Expression Cloning"


def _domain_slug(domain: str) -> str:
    return "prok" if domain == PROKARYOTIC_DOMAIN else "euk"


def _reset_analysis(domain: str) -> None:
    slug = _domain_slug(domain)
    clear_keys(
        st.session_state,
        prefixes=(f"rna_analysis_{slug}_",),
        exact=(
            f"rna_analysis_result_{slug}_v110",
            f"rna_analysis_input_{slug}_v110",
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
        ),
    )


def _switch_basic_domain(domain: str) -> None:
    st.session_state["basic_tools_domain_v2190"] = domain
    st.session_state["showcase_basic_domain_v2190"] = domain
    st.session_state["basic_tools_active_v2137"] = "RNA Sequence Analysis"


def _send_to_rna_expression(
    domain: str,
    document: SequenceDocument,
    envelope: ResultEnvelope,
) -> None:
    st.session_state[RNA_ANALYSIS_HANDOFF_KEY] = {
        "domain": domain,
        "document": copy.deepcopy(document),
        "analysis": copy.deepcopy(envelope),
    }
    set_shared_input([document], source_label="RNA Sequence Analysis hand-off")
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = "cloning"
    st.session_state["workflow_tabs"] = RNA_EXPRESSION_TAB


def _render_classification_summary(document: SequenceDocument, envelope: ResultEnvelope) -> None:
    classification = envelope.results["classification"]
    properties = envelope.results["sequence_properties"]
    cols = st.columns(4)
    cols[0].metric("RNA class", classification["rna_class"])
    cols[1].metric("Subtype", classification["subtype"])
    cols[2].metric("Confidence", classification["confidence"])
    cols[3].metric("Length", f"{document.length:,} nt")
    st.caption(f"Basis: {classification['basis']}")

    stats = pd.DataFrame(
        [
            {"Property": "Input molecule", "Value": properties["input_molecule"]},
            {"Property": "GC", "Value": f"{properties['gc_percent']:.2f}%"},
            {"Property": "Canonical fraction", "Value": properties["canonical_fraction"]},
            {"Property": "Sequence entropy", "Value": f"{properties['shannon_entropy_bits']:.3f} bits"},
        ]
    )
    st.dataframe(stats, width="stretch", hide_index=True)

    annotations = envelope.results.get("recognized_annotations", [])
    if annotations:
        st.markdown("#### Recognized source annotations")
        st.dataframe(pd.DataFrame(annotations), width="stretch", hide_index=True)

    for warning in envelope.warnings:
        st.warning(warning)

    context = envelope.results.get("expression_context", {})
    with st.container(border=True):
        st.markdown("#### Expression considerations")
        st.write(context.get("transcription_context", ""))
        st.caption(context.get("processing_note", ""))
        st.info(context.get("sequence_optimization", ""))


def _render_optional_structure(domain: str, document: SequenceDocument, envelope: ResultEnvelope) -> None:
    slug = _domain_slug(domain)
    st.markdown("### 4. Secondary structure")
    st.caption(
        "RNA family identity and secondary-structure prediction are separate evidence layers. "
        "CloneOne does not use an MFE structure as proof of RNA family identity."
    )
    result_key = f"rna_analysis_structure_{slug}_v110"
    if not viennarna_available():
        st.info(
            "Optional local ViennaRNA/RNAfold support is not installed in this environment. "
            "RNA classification remains available without it; no sequence is sent to an external server."
        )
        return
    if st.button(
        "Run local RNA secondary-structure prediction",
        width="stretch",
        key=f"rna_analysis_structure_run_{slug}_v110",
    ):
        try:
            st.session_state[result_key] = predict_secondary_structure(document)
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))
    structure = st.session_state.get(result_key)
    if not isinstance(structure, dict) or structure.get("status") != "calculated":
        return
    metrics = st.columns(3)
    metrics[0].metric("MFE", f"{structure['mfe_kcal_mol']:.2f} kcal/mol")
    metrics[1].metric("Ensemble free energy", f"{structure['ensemble_free_energy_kcal_mol']:.2f} kcal/mol")
    metrics[2].metric("Ensemble diversity", f"{structure['ensemble_diversity']:.2f}")
    st.markdown("**MFE structure (dot-bracket)**")
    st.code(structure["mfe_structure"], language=None, wrap_lines=True)
    st.markdown("**Centroid structure (dot-bracket)**")
    st.code(structure["centroid_structure"], language=None, wrap_lines=True)
    st.caption(structure["limitations"])


def _render_rna_sequence_analysis(domain: str) -> None:
    slug = _domain_slug(domain)
    subtitle = (
        "Bacterial and supported prokaryotic structural/regulatory RNA analysis."
        if domain == PROKARYOTIC_DOMAIN
        else "Eukaryotic nuclear, cytosolic and organellar RNA analysis."
    )
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("RNA Sequence Analysis")
    reset.button(
        "Reset tool",
        width="stretch",
        key=f"rna_analysis_reset_{slug}_v110",
        on_click=_reset_analysis,
        args=(domain,),
    )
    st.caption(subtitle)
    st.write(
        "Classify RNA genes and transcripts using imported annotations first, followed by conservative "
        "domain-specific sequence evidence. Raw ambiguous sequences are kept uncertain rather than forced into a family."
    )

    document = render_shared_sequence_input(
        key_prefix=f"rna_analysis_{slug}_v110",
        accepted_molecule=("DNA", "RNA"),
        default_category="insert",
        section_title="1. RNA sequence input",
    )
    valid_input = bool(
        document
        and document.is_valid
        and document.molecule_type in {MoleculeType.DNA, MoleculeType.RNA}
    )
    if st.button(
        "Analyze RNA sequence",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key=f"rna_analysis_run_{slug}_v110",
    ):
        try:
            envelope = classify_rna_sequence(document, domain=domain)
            st.session_state[f"rna_analysis_result_{slug}_v110"] = envelope
            st.session_state[f"rna_analysis_input_{slug}_v110"] = document
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))

    envelope = st.session_state.get(f"rna_analysis_result_{slug}_v110")
    result_input = st.session_state.get(f"rna_analysis_input_{slug}_v110")
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if document is None or envelope.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run RNA Sequence Analysis again to refresh the results.")
        return

    st.markdown("### 2. RNA identity")
    _render_classification_summary(result_input, envelope)

    suggested_domain = envelope.results.get("suggested_domain")
    if suggested_domain in RNA_DOMAINS and suggested_domain != domain:
        st.button(
            f"Open {suggested_domain} → RNA Sequence Analysis",
            width="stretch",
            key=f"rna_analysis_switch_{slug}_v110",
            on_click=_switch_basic_domain,
            args=(suggested_domain,),
        )

    st.markdown("### 3. Evidence")
    for item in envelope.evidence:
        st.markdown(f"- **{item.kind.value}:** {item.statement}")
        if item.limitations:
            st.caption(item.limitations)

    _render_optional_structure(domain, result_input, envelope)

    st.markdown("### 5. RNA expression hand-off")
    st.caption(
        "RNA Sequence Analysis remains an analysis tool. Expression-system and cassette design are handled separately in RNA Expression Cloning."
    )
    st.button(
        "Proceed to RNA Expression Cloning",
        type="primary",
        width="stretch",
        key=f"rna_analysis_to_expression_{slug}_v110",
        on_click=_send_to_rna_expression,
        args=(domain, result_input, envelope),
    )

    st.markdown("### 6. Export Output")
    branded_download_button(
        st,
        "Download RNA analysis as CSV",
        rna_analysis_csv(result_input, envelope),
        f"{result_input.name}_{slug}_rna_analysis.csv",
        "text/csv",
        tool="RNA Sequence Analysis",
        width="stretch",
        key=f"rna_analysis_csv_{slug}_v110",
    )

    st.markdown("### 7. Method and References")
    with st.expander("Evidence hierarchy and scientific basis", expanded=False):
        st.markdown(
            "Imported RNA annotations outrank transparent sequence-screening rules. The public build does not bundle "
            "Rfam covariance models, tRNA reference databases or RNA reference sequences. Specialized Rfam/Infernal "
            "and tRNAscan-SE validation remains recommended for raw family assignment."
        )
        for reference in envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")


def render_prokaryotic_rna_sequence_analysis_tool() -> None:
    _render_rna_sequence_analysis(PROKARYOTIC_DOMAIN)


def render_eukaryotic_rna_sequence_analysis_tool() -> None:
    _render_rna_sequence_analysis(EUKARYOTIC_DOMAIN)


def _reset_rna_expression() -> None:
    clear_keys(
        st.session_state,
        prefixes=("rna_expression_",),
        exact=(
            RNA_ANALYSIS_HANDOFF_KEY,
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
        ),
    )


def _consume_rna_handoff() -> tuple[str | None, SequenceDocument | None, ResultEnvelope | None]:
    """Consume a Basic Tools hand-off once so later RNA-workflow edits are not overwritten."""
    handoff = st.session_state.pop(RNA_ANALYSIS_HANDOFF_KEY, None)
    if isinstance(handoff, dict):
        domain = handoff.get("domain")
        document = handoff.get("document")
        analysis = handoff.get("analysis")
        if domain in RNA_DOMAINS and isinstance(document, SequenceDocument) and isinstance(analysis, ResultEnvelope):
            set_shared_input([document], source_label="RNA Sequence Analysis hand-off")
            st.session_state["rna_expression_domain_v110"] = domain
            st.session_state["rna_expression_handoff_analysis_v110"] = copy.deepcopy(analysis)
            st.session_state["rna_expression_handoff_input_id_v110"] = document.record_id
    domain = st.session_state.get("rna_expression_domain_v110")
    analysis = st.session_state.get("rna_expression_handoff_analysis_v110")
    input_id = st.session_state.get("rna_expression_handoff_input_id_v110")
    if domain in RNA_DOMAINS and isinstance(analysis, ResultEnvelope):
        document = None
        docs = st.session_state.get(INPUT_DOCS_KEY)
        if isinstance(docs, list) and docs and isinstance(docs[0], SequenceDocument) and docs[0].record_id == input_id:
            document = docs[0]
        return domain, document, analysis
    return None, None, None


def _default_classification(analysis: ResultEnvelope | None) -> tuple[str, str]:
    if not isinstance(analysis, ResultEnvelope):
        return "Other ncRNA / uncertain", "Unresolved RNA"
    classification = analysis.results.get("classification", {})
    return (
        str(classification.get("rna_class") or "Other ncRNA / uncertain"),
        str(classification.get("subtype") or "Unresolved RNA"),
    )


def _expression_class_options(domain: str) -> tuple[str, ...]:
    if domain == PROKARYOTIC_DOMAIN:
        return ("rRNA", "tRNA", "tmRNA", "Regulatory RNA", "Ribozyme", "dsRNA", "Other ncRNA / uncertain")
    return ("rRNA", "tRNA", "snRNA", "snoRNA", "miRNA", "lncRNA", "Ribozyme", "Mitochondrial RNA", "Other ncRNA / uncertain")


def _subtype_options(domain: str, rna_class: str) -> tuple[str, ...]:
    if domain == PROKARYOTIC_DOMAIN:
        mapping = {
            "rRNA": ("16S / SSU rRNA", "23S / LSU rRNA", "5S rRNA", "prokaryotic rRNA"),
            "tRNA": ("tRNA",),
            "tmRNA": ("tmRNA",),
            "Regulatory RNA": ("small regulatory RNA", "antisense RNA", "riboswitch"),
            "Ribozyme": ("ribozyme",),
            "dsRNA": ("dsRNA",),
            "Other ncRNA / uncertain": ("unresolved prokaryotic RNA",),
        }
    else:
        mapping = {
            "rRNA": ("18S / SSU rRNA", "5.8S rRNA", "28S / LSU rRNA", "5S rRNA", "mitochondrial rRNA"),
            "tRNA": ("tRNA", "mitochondrial tRNA"),
            "snRNA": ("U1", "U2", "U4", "U5", "U6", "U11", "U12", "U4atac", "U6atac"),
            "snoRNA": ("C/D box snoRNA", "H/ACA box snoRNA", "snoRNA"),
            "miRNA": ("miRNA / precursor",),
            "lncRNA": ("lncRNA",),
            "Ribozyme": ("ribozyme",),
            "Mitochondrial RNA": ("mitochondrial rRNA", "mitochondrial RNA"),
            "Other ncRNA / uncertain": ("unresolved eukaryotic RNA",),
        }
    return mapping[rna_class]


def _component_field(component: dict, key_prefix: str) -> str:
    required = "required" if component.get("required") else "optional"
    role = str(component["role"])
    if role == "rna_gene":
        return ""
    return st.text_area(
        f"{component['name']} DNA ({required})",
        height=90,
        key=f"{key_prefix}_{role}",
        help=component.get("rationale", ""),
        placeholder="Paste user-supplied regulatory/processing DNA sequence...",
    )


def render_rna_expression_cloning_tool() -> None:
    handoff_domain, _, handoff_analysis = _consume_rna_handoff()
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("RNA Expression Cloning")
    reset.button(
        "Reset RNA workflow",
        width="stretch",
        key="rna_expression_reset_v110",
        on_click=_reset_rna_expression,
    )
    st.write(
        "Design RNA expression around RNA class, biological domain, host and experimental objective. "
        "This workflow does not use CDS codon optimization and does not bundle promoter, vector or reference-part sequences."
    )

    if handoff_analysis is not None:
        cls = handoff_analysis.results.get("classification", {})
        st.success(
            f"RNA Sequence Analysis hand-off: {cls.get('rna_class', '')} — {cls.get('subtype', '')} "
            f"({cls.get('confidence', '')})."
        )

    document = render_shared_sequence_input(
        key_prefix="rna_expression_input_v110",
        accepted_molecule=("DNA", "RNA"),
        default_category="insert",
        section_title="1. RNA sequence / gene input",
    )
    if not document or not document.is_valid or document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}:
        return

    st.markdown("### 2. Biological context")
    domain_default = handoff_domain if handoff_domain in RNA_DOMAINS else PROKARYOTIC_DOMAIN
    if st.session_state.get("rna_expression_domain_v110") not in RNA_DOMAINS:
        st.session_state["rna_expression_domain_v110"] = domain_default
    domain = st.segmented_control(
        "RNA biological domain",
        RNA_DOMAINS,
        key="rna_expression_domain_v110",
        width="stretch",
    )
    if domain not in RNA_DOMAINS:
        domain = domain_default

    analysis_key = "rna_expression_identity_result_v110"
    current_analysis = st.session_state.get(analysis_key)
    if handoff_analysis is not None and handoff_analysis.input_ids == [document.record_id]:
        current_analysis = handoff_analysis
        st.session_state[analysis_key] = current_analysis
    if st.button(
        "Confirm RNA identity for expression design",
        width="stretch",
        key="rna_expression_classify_v110",
    ):
        try:
            current_analysis = classify_rna_sequence(document, domain=domain)
            st.session_state[analysis_key] = current_analysis
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))

    predicted_class, predicted_subtype = _default_classification(current_analysis)
    class_options = _expression_class_options(domain)
    class_default = predicted_class if predicted_class in class_options else "Other ncRNA / uncertain"
    rna_class = st.selectbox(
        "RNA class used for expression design",
        class_options,
        index=class_options.index(class_default),
        key="rna_expression_class_v110",
        help="You may explicitly override a low-confidence automatic classification; the override is recorded as user-specified.",
    )
    subtype_choices = _subtype_options(domain, rna_class)
    subtype_default = predicted_subtype if predicted_subtype in subtype_choices else subtype_choices[0]
    subtype = st.selectbox(
        "RNA subtype",
        subtype_choices,
        index=subtype_choices.index(subtype_default),
        key="rna_expression_subtype_v110",
    )

    hosts = host_options(domain)
    host = st.selectbox("Expression host / cell system", hosts, key="rna_expression_host_v110")
    host_descriptions = PROKARYOTIC_RNA_HOSTS if domain == PROKARYOTIC_DOMAIN else EUKARYOTIC_RNA_HOSTS
    st.caption(host_descriptions[host])
    objective = st.selectbox("Experimental objective", RNA_OBJECTIVES, key="rna_expression_objective_v110")
    optimization_mode = st.selectbox(
        "RNA optimization policy",
        RNA_OPTIMIZATION_MODES,
        key="rna_expression_optimization_v110",
    )

    if st.button(
        "Create RNA expression plan",
        type="primary",
        width="stretch",
        key="rna_expression_plan_run_v110",
    ):
        try:
            plan = plan_rna_expression(
                RNAExpressionRequest(
                    domain=domain,
                    rna_class=rna_class,
                    subtype=subtype,
                    host=host,
                    objective=objective,
                    optimization_mode=optimization_mode,
                )
            )
            plan.input_ids = [document.record_id]
            st.session_state["rna_expression_plan_v110"] = plan
            st.session_state["rna_expression_plan_input_v110"] = document
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))

    plan = st.session_state.get("rna_expression_plan_v110")
    plan_input = st.session_state.get("rna_expression_plan_input_v110")
    if not isinstance(plan, ResultEnvelope) or not isinstance(plan_input, SequenceDocument):
        return
    if plan.input_ids != [document.record_id]:
        st.warning("The RNA input changed. Recreate the RNA expression plan.")
        return

    st.markdown("### 3. Recommended expression architecture")
    cols = st.columns(3)
    cols[0].metric("System", plan.results["system"])
    cols[1].metric("Polymerase", plan.results["polymerase"])
    cols[2].metric("Compatibility", plan.results["compatibility"])
    st.caption(plan.results["host_context"])
    st.info(plan.results["sequence_policy"])
    for warning in plan.warnings:
        st.warning(warning)

    components = list(plan.results.get("components", []))
    st.dataframe(pd.DataFrame(components), width="stretch", hide_index=True)

    st.markdown("### 4. Build expression cassette from user-supplied components")
    st.caption(
        "CloneOne does not supply promoter, processing or terminator sequences. Paste only sequences you have selected and validated for your host/system."
    )
    component_sequences: dict[str, str] = {}
    for component in components:
        value = _component_field(component, "rna_expression_component_v110")
        if component["role"] != "rna_gene":
            component_sequences[component["role"]] = value
    st.markdown("**RNA gene sequence used in the cassette**")
    rna_gene_dna = document.sequence.replace("U", "T")
    st.code(rna_gene_dna, language=None, wrap_lines=True)
    st.caption("RNA input is converted U→T only because the expression cassette itself is DNA. The RNA primary sequence is otherwise preserved.")

    cassette_name = st.text_input(
        "Cassette name",
        value=f"{document.name}_RNA_expression",
        key="rna_expression_cassette_name_v110",
    )
    if st.button(
        "Generate RNA expression cassette",
        type="primary",
        width="stretch",
        key="rna_expression_cassette_build_v110",
    ):
        try:
            cassette = assemble_rna_expression_cassette(
                name=cassette_name,
                rna_sequence=document.sequence,
                component_sequences=component_sequences,
                required_components=components,
            )
            st.session_state["rna_expression_cassette_v110"] = cassette
            st.session_state["rna_expression_cassette_signature_v110"] = hashlib.sha1(
                (document.record_id + str(plan.result_id)).encode("utf-8")
            ).hexdigest()
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))

    cassette = st.session_state.get("rna_expression_cassette_v110")
    if isinstance(cassette, SequenceDocument):
        st.markdown("### 5. Generated RNA expression cassette")
        st.success(
            f"Generated {cassette.length:,} bp from user-supplied components. The RNA gene sequence itself was not codon-optimized."
        )
        st.code(cassette.sequence, language=None, wrap_lines=True)
        st.dataframe(pd.DataFrame(cassette.features), width="stretch", hide_index=True)
        export_cols = st.columns(2)
        branded_download_button(
            export_cols[0],
            "Download RNA expression plan as CSV",
            rna_expression_plan_csv(plan),
            f"{document.name}_rna_expression_plan.csv",
            "text/csv",
            tool="RNA Expression Cloning",
            width="stretch",
            key="rna_expression_plan_csv_v110",
        )
        branded_download_button(
            export_cols[1],
            "Download generated cassette as FASTA",
            cassette_fasta(cassette),
            f"{cassette.name}.fasta",
            "text/plain",
            tool="RNA Expression Cloning",
            width="stretch",
            key="rna_expression_cassette_fasta_v110",
        )
    else:
        st.markdown("### 5. Export Output")
        branded_download_button(
            st,
            "Download RNA expression plan as CSV",
            rna_expression_plan_csv(plan),
            f"{document.name}_rna_expression_plan.csv",
            "text/csv",
            tool="RNA Expression Cloning",
            width="stretch",
            key="rna_expression_plan_csv_only_v110",
        )

    st.markdown("### 6. Method and limitations")
    with st.expander("Scientific scope", expanded=False):
        st.markdown(
            "The workflow separates transcription compatibility from functional RNA expression. Functional rRNA, tRNA, snRNA and snoRNA may require processing, "
            "modification, localization and RNP/ribosome assembly that cannot be inferred from a DNA cassette alone. "
            "Generated cassette DNA contains only sequences supplied by the user plus the supplied RNA gene converted to DNA alphabet."
        )
        for reference in plan.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
