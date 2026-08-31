"""Public, memory-only Design Plasmid interface for CloneOne Stage 7."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from cloneone.core.contracts import FindingSeverity, MoleculeType, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.parts_catalog import (
    HOST_CATEGORIES,
    PART_CATEGORIES,
    search_parts,
)
from cloneone.services.plasmid_design import (
    PlasmidDesign,
    assemble_plasmid,
    compatible_vector_types,
    component_from_part,
    custom_component,
    design_fasta,
    design_json,
    reference_vector_document,
)
from cloneone.services.plasmid_mapping import (
    feature_table_csv,
    genbank_export,
    map_svg,
)
from cloneone.services.reference_vectors import REFERENCE_VECTORS
from cloneone.ui.biological_parts_database import DESIGN_SELECTION_KEY
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)
from enzyme_data import ENZYMES, TYPE_IIS, conventional_site_addition_names

RESULT_KEY = "design_plasmid_result_v2143"
RESULT_INPUT_KEY = "design_plasmid_input_v2143"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("design_plasmid_",),
        exact=(
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
            RESULT_KEY,
            RESULT_INPUT_KEY,
            DESIGN_SELECTION_KEY,
        ),
    )


def _send_to_basic_tool(design: PlasmidDesign, tool: str) -> None:
    set_shared_input([design.document], source_label="Design Plasmid hand-off")
    st.session_state["basic_tools_active_v2137"] = tool


def _send_to_ai_review(design: PlasmidDesign) -> None:
    st.session_state["ai_review_handoff_content_v2143"] = design_json(design)
    st.session_state["ai_review_content_v2143"] = design_json(design)
    st.session_state["workflow_tabs"] = "AI Review"
    st.session_state["cloneone_surface_v2137"] = "cloning"


def _catalog_components(host: str):
    return [
        record
        for record in search_parts(host=host, sequence_status="redistributable")
        if record.category != "vector"
    ]


def _reference_backbone_options(host: str) -> dict[str, str]:
    return {
        f"{vector.name} · {vector.accession} · {vector.length:,} bp": accession
        for accession, vector in REFERENCE_VECTORS.items()
        if vector.host == host
    }


def _render_examples(host: str) -> None:
    examples = search_parts(host=host)[:6]
    if not examples:
        st.info(
            "No curator-approved catalog example is available for this host in the current release. "
            "Use only a sequence and provenance you independently verify."
        )
        return
    st.caption("Curated examples for orientation—not automatic design choices:")
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Example": record.name,
                    "Category": record.category,
                    "Sequence status": record.redistribution_status,
                    "Source": record.source_accession,
                    "Limitation": record.limitations,
                }
                for record in examples
            ]
        ),
        width="stretch",
        hide_index=True,
    )


def _render_issues(design: PlasmidDesign) -> None:
    st.markdown("### 4. Deterministic validation")
    if not design.issues:
        st.success(
            "No rule-based validation issue was detected. Experimental validation is still required."
        )
        return
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Severity": issue.severity.value,
                    "Code": issue.code,
                    "Finding": issue.message,
                    "Component": issue.component_id,
                }
                for issue in design.issues
            ]
        ),
        width="stretch",
        hide_index=True,
    )
    for issue in design.issues:
        renderer = {
            FindingSeverity.ERROR: st.error,
            FindingSeverity.WARNING: st.warning,
            FindingSeverity.INFO: st.info,
        }[issue.severity]
        renderer(issue.message)


def _render_outputs(design: PlasmidDesign) -> None:
    _render_issues(design)
    st.markdown("### 5. Design map and exports")
    st.markdown(
        map_svg(
            design.document,
            design.features,
            topology=design.document.topology,
            title=design.document.name,
        ),
        unsafe_allow_html=True,
    )
    summary = st.columns(4)
    summary[0].metric("Backbone", f"{design.envelope.results['backbone_length']:,} bp")
    summary[1].metric("Inserted", f"{design.envelope.results['inserted_length']:,} bp")
    summary[2].metric("Total", f"{design.document.length:,} bp")
    summary[3].metric("Status", design.envelope.results["status"])
    if design.has_errors:
        st.error(
            "This design is blocked by validation errors. Draft exports remain available for review, "
            "but tool hand-offs are disabled until the errors are corrected."
        )
    genbank = genbank_export(
        design.document,
        design.features,
        name=design.document.name,
        topology=design.document.topology,
    )
    downloads = st.columns(4)
    downloads[0].download_button(
        "Annotated GenBank",
        genbank,
        file_name=f"{design.document.name}_DRAFT.gb",
        mime="text/plain",
        width="stretch",
        key="design_plasmid_genbank_v2143",
    )
    downloads[1].download_button(
        "FASTA",
        design_fasta(design),
        file_name=f"{design.document.name}_DRAFT.fasta",
        mime="text/plain",
        width="stretch",
        key="design_plasmid_fasta_v2143",
    )
    downloads[2].download_button(
        "Feature CSV",
        feature_table_csv(design.features),
        file_name=f"{design.document.name}_features_DRAFT.csv",
        mime="text/csv",
        width="stretch",
        key="design_plasmid_features_v2143",
    )
    downloads[3].download_button(
        "Audit JSON",
        design_json(design),
        file_name=f"{design.document.name}_audit_DRAFT.json",
        mime="application/json",
        width="stretch",
        key="design_plasmid_json_v2143",
    )
    st.caption(
        "All outputs are generated in this browser session and labelled DRAFT. CloneOne does not save them."
    )

    st.markdown("### 6. Explicit hand-offs")
    handoffs = st.columns(4)
    for column, label in zip(
        handoffs,
        ("Plasmid Mapper", "Find Restriction Sites & Map", "Design Primers"),
        strict=False,
    ):
        column.button(
            f"Open {label}",
            width="stretch",
            key=f"design_plasmid_handoff_{label.lower().replace(' ', '_')}_v2143",
            on_click=_send_to_basic_tool,
            args=(design, label),
            disabled=design.has_errors,
        )
    handoffs[3].button(
        "Open AI Review preview",
        width="stretch",
        key="design_plasmid_handoff_ai_v2143",
        on_click=_send_to_ai_review,
        args=(design,),
        disabled=design.has_errors,
        help="Transfers the audit JSON only. AI Review remains preview-only and sends nothing.",
    )
    st.info(
        "Project saving is unavailable in the public deployment. Download any result you want to keep."
    )


def _sequence_component(
    *,
    label: str,
    category: str,
    host: str,
    key: str,
    required: bool,
) -> tuple[object | None, bool]:
    name_column, source_column = st.columns([1, 1.35])
    name = name_column.text_input(
        f"{label} name",
        value=label,
        key=f"design_plasmid_{key}_name_v2160",
    )
    source = source_column.text_input(
        f"{label} source or accession",
        key=f"design_plasmid_{key}_source_v2160",
    )
    sequence = st.text_area(
        f"{label} DNA sequence{' (required)' if required else ' (optional)'}",
        height=90,
        key=f"design_plasmid_{key}_sequence_v2160",
    )
    if not sequence.strip():
        return None, not required
    try:
        return (
            custom_component(
                name=name,
                category=category,
                sequence=sequence,
                hosts=(host,),
                source=source or "user-supplied; provenance not independently verified",
            ),
            True,
        )
    except ValueError as exc:
        st.error(str(exc))
        return None, False


def _guided_components(
    backbone: SequenceDocument,
    *,
    host: str,
    assembly_method: str,
) -> tuple[list, bool, dict]:
    components = []
    ready = True
    context: dict = {"assembly_method": assembly_method, "design_mode": "Guided default"}

    st.markdown("#### Propagation and selection module")
    propagation_features = [
        feature.get("label", feature.get("type", "feature"))
        for feature in backbone.features
        if feature.get("category") in {"origin", "marker", "copy-number control"}
    ]
    if propagation_features:
        st.success("Annotated backbone features: " + ", ".join(map(str, propagation_features)))
    else:
        st.warning(
            "No origin or propagation marker is annotated in this backbone. Add verified modules in Manual mode or use an annotated reference backbone."
        )
    st.caption(
        "CloneOne does not place arbitrary linkers around an origin. A propagation origin and marker must be compatible with the propagation host."
    )

    add_selection = st.checkbox(
        "Add a separate final-host selection cassette",
        key="design_plasmid_add_selection_v2160",
        help="Use only when selection in the final host is distinct from bacterial backbone propagation.",
    )
    if add_selection:
        for label, category, key in (
            ("Selection promoter", "promoter", "selection_promoter"),
            ("Selection marker", "marker", "selection_marker"),
            ("Selection terminator", "terminator", "selection_terminator"),
        ):
            component, valid = _sequence_component(
                label=label, category=category, host=host, key=key, required=True
            )
            ready &= valid
            if component:
                components.append(component)

    st.markdown("#### GOI expression cassette")
    promoter_system = st.selectbox(
        "Promoter system",
        ("Host-compatible constitutive", "T7", "Other inducible", "User-defined"),
        key="design_plasmid_promoter_system_v2160",
    )
    context["promoter_system"] = promoter_system
    if promoter_system == "T7":
        context["t7_rna_polymerase_available"] = st.checkbox(
            "The selected expression host/system provides T7 RNA polymerase",
            key="design_plasmid_t7_rnap_v2160",
        )
        if not context["t7_rna_polymerase_available"]:
            st.error(
                "A T7 promoter requires a compatible T7 RNA-polymerase source; the draft is blocked until confirmed."
            )
            ready = False

    required_slots = (
        ("GOI promoter/operator", "promoter", "goi_promoter"),
        (
            "RBS" if host == "Bacterium" else "Kozak/translation-initiation context",
            "RBS/Kozak",
            "translation_initiation",
        ),
    )
    for label, category, key in required_slots:
        component, valid = _sequence_component(
            label=label, category=category, host=host, key=key, required=True
        )
        ready &= valid
        if component:
            components.append(component)

    with st.expander("Optional N-terminal signal, tag or protein linker", expanded=False):
        for label, category, key in (
            ("Signal peptide", "signal peptide", "signal_peptide"),
            ("Purification tag", "purification tag", "purification_tag"),
            ("Solubility fusion", "solubility fusion", "solubility_fusion"),
            ("Protein linker", "protein linker", "protein_linker"),
        ):
            component, valid = _sequence_component(
                label=label, category=category, host=host, key=key, required=False
            )
            ready &= valid
            if component:
                components.append(component)

    cargo_mode = st.radio(
        "Cargo region",
        ("GOI coding sequence", "Multiple cloning site"),
        horizontal=True,
        key="design_plasmid_cargo_mode_v2160",
    )
    context["cargo_mode"] = cargo_mode
    if cargo_mode == "GOI coding sequence":
        component, valid = _sequence_component(
            label="Gene of interest", category="CDS", host=host, key="goi", required=True
        )
        ready &= valid
        if component:
            components.append(component)
    else:
        if assembly_method != "Restriction / MCS":
            st.error("A recognition-site MCS is only modelled in Restriction / MCS mode.")
            ready = False
        common = tuple(conventional_site_addition_names())
        preferred = tuple(
            name for name in ("EcoRI", "BamHI", "HindIII", "XhoI", "PstI") if name in common
        )
        enzymes = st.multiselect(
            "MCS enzymes",
            common,
            default=preferred,
            key="design_plasmid_mcs_enzymes_v2160",
            help="Five sites is a user-configurable design preference, not a universal biological requirement.",
        )
        require_five = st.checkbox(
            "Require at least five distinct MCS sites",
            value=True,
            key="design_plasmid_mcs_require_five_v2160",
        )
        spacer = st.text_input(
            "DNA spacer between recognition sites",
            value="GCTAGCTA",
            key="design_plasmid_mcs_spacer_v2160",
            help="This is a non-coding DNA spacer, not a peptide linker. Eight bases is a preference, not a universal rule.",
        )
        if require_five and len(enzymes) < 5:
            st.error("Select at least five distinct sites or turn off the five-site preference.")
            ready = False
        context["mcs_in_frame"] = st.checkbox(
            "The MCS is intended to remain in frame in a translated fusion",
            key="design_plasmid_mcs_in_frame_v2160",
        )
        try:
            if enzymes:
                mcs_sequence = spacer.join(str(ENZYMES[name]["site"]) for name in enzymes)
                components.append(
                    custom_component(
                        name="Multiple cloning site",
                        category="MCS/assembly",
                        sequence=mcs_sequence,
                        hosts=(host,),
                        source="user-selected commercial restriction-enzyme registry",
                    )
                )
                context["mcs_enzymes"] = list(enzymes)
                context["mcs_spacer_length"] = len(spacer.strip())
        except ValueError as exc:
            st.error(str(exc))
            ready = False

    with st.expander("Optional C-terminal tag or protein linker", expanded=False):
        for label, category, key in (
            ("C-terminal protein linker", "protein linker", "c_terminal_linker"),
            ("C-terminal tag", "purification tag", "c_terminal_tag"),
        ):
            component, valid = _sequence_component(
                label=label, category=category, host=host, key=key, required=False
            )
            ready &= valid
            if component:
                components.append(component)

    terminator_label = "Terminator/polyA" if host != "Bacterium" else "Transcription terminator"
    component, valid = _sequence_component(
        label=terminator_label,
        category="polyA" if host != "Bacterium" else "terminator",
        host=host,
        key="goi_terminator",
        required=True,
    )
    ready &= valid
    if component:
        components.append(component)

    with st.expander("Optional inter-cassette DNA spacer", expanded=False):
        component, valid = _sequence_component(
            label="Inter-cassette DNA spacer",
            category="DNA spacer",
            host=host,
            key="inter_cassette_spacer",
            required=False,
        )
        ready &= valid
        if component:
            components.append(component)
        st.caption(
            "Use only at a defined cassette junction. CloneOne does not automatically flank the replication origin with this spacer."
        )
    return components, ready, context


def _manual_components(host: str) -> tuple[list, bool]:
    available = _catalog_components(host)
    labels = {f"{record.name} · {record.category}": record for record in available}
    requested_ids = list(st.session_state.get(DESIGN_SELECTION_KEY, []))
    defaults = [label for label, record in labels.items() if record.part_id in requested_ids]
    selected_labels = st.multiselect(
        "Curated sequence parts (selection order is assembly order)",
        tuple(labels),
        default=defaults,
        key="design_plasmid_catalog_parts_v2143",
        help="Citation-only entries are excluded because CloneOne will not infer their sequence.",
    )
    components = []
    for index, label in enumerate(selected_labels):
        record = labels[label]
        orientation = st.selectbox(
            f"{record.name} orientation",
            ("forward", "reverse"),
            key=f"design_plasmid_orientation_{record.part_id}_{index}_v2143",
        )
        components.append(component_from_part(record, orientation=orientation))

    include_custom = st.checkbox(
        "Add one user-supplied component",
        key="design_plasmid_include_custom_v2143",
    )
    valid = True
    if include_custom:
        columns = st.columns(3)
        name = columns[0].text_input(
            "Custom component name", key="design_plasmid_custom_name_v2143"
        )
        category = columns[1].selectbox(
            "Custom category",
            tuple(category for category in PART_CATEGORIES if category != "vector"),
            key="design_plasmid_custom_category_v2143",
        )
        orientation = columns[2].selectbox(
            "Custom orientation",
            ("forward", "reverse"),
            key="design_plasmid_custom_orientation_v2143",
        )
        sequence = st.text_area(
            "Custom DNA sequence", height=120, key="design_plasmid_custom_sequence_v2143"
        )
        source = st.text_input(
            "Custom source/reference or 'user-designed'", key="design_plasmid_custom_source_v2143"
        )
        if name or sequence:
            try:
                components.append(
                    custom_component(
                        name=name,
                        category=category,
                        sequence=sequence,
                        orientation=orientation,
                        hosts=(host,),
                        source=source or "user-supplied",
                    )
                )
            except ValueError as exc:
                st.error(str(exc))
                valid = False
    return components, valid


def render_design_plasmid_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Design Plasmid")
    reset.button(
        "Reset tool", width="stretch", key="design_plasmid_reset_v2143", on_click=_reset_tool
    )
    st.write(
        "Create a host- and purpose-aware draft in Guided default mode, or explicitly order every "
        "component in Manual mode. CloneOne never chooses a biological part with AI."
    )
    st.warning(
        "This is an in-silico assembly specification, not proof of expression, safety, stability, "
        "licence, regulatory suitability or experimental success."
    )
    mode = st.radio(
        "Design mode",
        ("Guided default", "Manual assembly"),
        horizontal=True,
        key="design_plasmid_mode_v2160",
    )

    with st.container(border=True):
        st.markdown("### 1. Purpose, hosts and topology")
        purpose = st.selectbox(
            "Design purpose",
            (
                "Protein expression",
                "DNA propagation",
                "Reporter expression",
                "Genome editing/delivery",
                "Custom research construct",
            ),
            key="design_plasmid_purpose_v2160",
        )
        columns = st.columns(3)
        propagation_host = columns[0].selectbox(
            "Propagation host", HOST_CATEGORIES, key="design_plasmid_propagation_host_v2160"
        )
        expression_host = columns[1].selectbox(
            "Expression/final host", HOST_CATEGORIES, key="design_plasmid_expression_host_v2160"
        )
        topology_label = columns[2].selectbox(
            "Final topology",
            ("Circular plasmid", "Linear DNA construct"),
            key="design_plasmid_topology_v2160",
        )
        vector_options = compatible_vector_types(expression_host)
        preferred_type = (
            "Expression plasmid"
            if purpose in {"Protein expression", "Reporter expression"}
            and "Expression plasmid" in vector_options
            else vector_options[0]
        )
        vector_type = st.selectbox(
            "Compatible vector type",
            vector_options,
            index=vector_options.index(preferred_type),
            key="design_plasmid_vector_type_v2160",
        )
        _render_examples(expression_host)

    reference_options = _reference_backbone_options(propagation_host)
    source_choices = (
        ("Bundled checksum-verified reference", "Paste or upload my backbone")
        if reference_options
        else ("Paste or upload my backbone",)
    )
    with st.container(border=True):
        st.markdown("### 2. Propagation backbone")
        source = st.radio(
            "Backbone source",
            source_choices,
            horizontal=True,
            key="design_plasmid_backbone_source_v2143",
        )
        if source == "Bundled checksum-verified reference":
            selected_label = st.selectbox(
                "Reference vector",
                tuple(reference_options),
                key="design_plasmid_reference_vector_v2143",
            )
            backbone = reference_vector_document(reference_options[selected_label])
            st.success(
                f"Verified {backbone.name}: {backbone.length:,} bp · SHA-256 {backbone.source.sha256}"
            )
            st.caption(
                f"Source: {backbone.source.metadata['source_url']} · retrieved {backbone.source.metadata['accessed_on']}"
            )
        else:
            backbone = render_shared_sequence_input(
                key_prefix="design_plasmid_backbone_v2143",
                accepted_molecule="DNA",
                default_category="plasmid",
            )
    if (
        not isinstance(backbone, SequenceDocument)
        or not backbone.is_valid
        or backbone.molecule_type is not MoleculeType.DNA
    ):
        return

    with st.container(border=True):
        st.markdown("### 3. Assembly specification and ordered components")
        name = st.text_input(
            "Plasmid/construct name",
            value=f"{backbone.name}_design",
            key="design_plasmid_name_v2143",
        )
        insertion_position = st.number_input(
            "Insertion boundary (0-based; 0 is before the first base)",
            min_value=0,
            max_value=backbone.length,
            value=backbone.length,
            key="design_plasmid_position_v2143",
        )
        assembly_method = st.selectbox(
            "Assembly method",
            ("Restriction / MCS", "Gibson Assembly", "Golden Gate", "Other explicit assembly"),
            key="design_plasmid_assembly_method_v2160",
        )
        context = {
            "design_mode": mode,
            "purpose": purpose,
            "propagation_host": propagation_host,
            "expression_host": expression_host,
            "assembly_method": assembly_method,
        }
        if assembly_method == "Gibson Assembly":
            context["overlap_length"] = st.number_input(
                "Planned homology overlap length (bp)",
                15,
                80,
                25,
                key="design_plasmid_gibson_overlap_v2160",
            )
            st.caption(
                "Homology overlaps are DNA assembly junctions; they are not protein linkers."
            )
        elif assembly_method == "Golden Gate":
            context["type_iis_enzyme"] = st.selectbox(
                "Type IIS enzyme", tuple(TYPE_IIS), key="design_plasmid_type_iis_v2160"
            )
            st.caption(
                "Fusion overhangs must be unique, directional and checked against every part; internal Type IIS sites require domestication or another plan."
            )
        elif assembly_method == "Restriction / MCS":
            st.caption(
                "Recognition sites must be unique where required and absent from protected internal sequences."
            )

        if mode == "Guided default":
            components, valid, guided_context = _guided_components(
                backbone, host=expression_host, assembly_method=assembly_method
            )
            context.update(guided_context)
        else:
            components, valid = _manual_components(expression_host)
        if st.button(
            "Assemble and validate design",
            type="primary",
            width="stretch",
            key="design_plasmid_run_v2143",
            disabled=not components or not valid,
        ):
            try:
                total_bases = backbone.length + sum(len(item.sequence) for item in components)
                with guarded_operation("plasmid_design", total_bases):
                    design = assemble_plasmid(
                        backbone,
                        design_name=name,
                        host=expression_host,
                        vector_type=vector_type,
                        insertion_position=int(insertion_position),
                        components=components,
                        topology="circular" if topology_label == "Circular plasmid" else "linear",
                        design_context=context,
                    )
                st.session_state[RESULT_KEY] = design
                st.session_state[RESULT_INPUT_KEY] = backbone.record_id
            except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
                st.error(str(exc))

    design = st.session_state.get(RESULT_KEY)
    if isinstance(design, PlasmidDesign):
        st.caption("Results below reflect the last explicit assembly run.")
        _render_outputs(design)
