"""Public, memory-only Design Plasmid interface for CloneOne Stage 7."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from cloneone.core.contracts import FindingSeverity, MoleculeType, SequenceDocument
from cloneone.deployment import clear_keys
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

RESULT_KEY = "design_plasmid_result_v2143"
RESULT_INPUT_KEY = "design_plasmid_input_v2143"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("design_plasmid_",),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, RESULT_INPUT_KEY, DESIGN_SELECTION_KEY),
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
        st.success("No rule-based validation issue was detected. Experimental validation is still required.")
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
            topology="circular",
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
        topology="circular",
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
        ("Plasmid Mapper", "Restriction Mapper", "Design Primers"),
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
    st.info("Project saving is unavailable in the public deployment. Download any result you want to keep.")


def render_design_plasmid_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Design Plasmid")
    reset.button(
        "Reset tool",
        width="stretch",
        key="design_plasmid_reset_v2143",
        on_click=_reset_tool,
    )
    st.write(
        "Assemble explicitly selected biological parts into a DNA backbone, then review deterministic "
        "host, component, coordinate, frame, restriction-site and repeat checks. No AI chooses a part."
    )
    st.warning(
        "This tool produces an in-silico draft, not proof of function, safety, stability, licence, "
        "regulatory suitability or experimental success."
    )

    with st.container(border=True):
        st.markdown("### 1. Host and vector type")
        host_column, type_column = st.columns(2)
        host = host_column.selectbox(
            "Host category",
            HOST_CATEGORIES,
            key="design_plasmid_host_v2143",
        )
        vector_type = type_column.selectbox(
            "Compatible vector type",
            compatible_vector_types(host),
            key="design_plasmid_vector_type_v2143",
        )
        _render_examples(host)

    reference_options = _reference_backbone_options(host)
    source_choices = (
        ("Bundled checksum-verified reference", "Paste or upload my backbone")
        if reference_options
        else ("Paste or upload my backbone",)
    )
    with st.container(border=True):
        st.markdown("### 2. DNA backbone")
        backbone_source = st.radio(
            "Backbone source",
            source_choices,
            horizontal=True,
            key="design_plasmid_backbone_source_v2143",
        )
        if backbone_source == "Bundled checksum-verified reference":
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
                f"Source: {backbone.source.metadata['source_url']} · retrieved "
                f"{backbone.source.metadata['accessed_on']}"
            )
        else:
            backbone = render_shared_sequence_input(
                key_prefix="design_plasmid_backbone_v2143",
                accepted_molecule="DNA",
                default_category="plasmid",
            )
    if not (
        isinstance(backbone, SequenceDocument)
        and backbone.is_valid
        and backbone.molecule_type is MoleculeType.DNA
    ):
        return

    with st.container(border=True):
        st.markdown("### 3. Ordered components")
        name = st.text_input(
            "Design name",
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
        st.caption(
            "The selected parts are concatenated in the displayed order and inserted at this exact boundary."
        )
        available = _catalog_components(host)
        labels = {f"{record.name} · {record.category}": record for record in available}
        requested_ids = list(st.session_state.get(DESIGN_SELECTION_KEY, []))
        defaults = [
            label for label, record in labels.items() if record.part_id in requested_ids
        ]
        selected_labels = st.multiselect(
            "Curated sequence parts (selection order is assembly order)",
            tuple(labels),
            default=defaults,
            key="design_plasmid_catalog_parts_v2143",
            help="Citation-only entries are intentionally excluded because their sequence is not bundled.",
        )
        catalog_components = []
        for index, label in enumerate(selected_labels):
            record = labels[label]
            orientation = st.selectbox(
                f"{record.name} orientation",
                ("forward", "reverse"),
                key=f"design_plasmid_orientation_{record.part_id}_{index}_v2143",
            )
            catalog_components.append(component_from_part(record, orientation=orientation))

        include_custom = st.checkbox(
            "Add one user-supplied component",
            key="design_plasmid_include_custom_v2143",
        )
        custom = None
        if include_custom:
            custom_columns = st.columns(3)
            custom_name = custom_columns[0].text_input(
                "Custom component name",
                key="design_plasmid_custom_name_v2143",
            )
            custom_category = custom_columns[1].selectbox(
                "Custom category",
                tuple(category for category in PART_CATEGORIES if category != "vector"),
                key="design_plasmid_custom_category_v2143",
            )
            custom_orientation = custom_columns[2].selectbox(
                "Custom orientation",
                ("forward", "reverse"),
                key="design_plasmid_custom_orientation_v2143",
            )
            custom_sequence = st.text_area(
                "Custom DNA sequence",
                height=120,
                key="design_plasmid_custom_sequence_v2143",
            )
            custom_source = st.text_input(
                "Custom source/reference or 'user-designed'",
                key="design_plasmid_custom_source_v2143",
            )
            try:
                if custom_name or custom_sequence:
                    custom = custom_component(
                        name=custom_name,
                        category=custom_category,
                        sequence=custom_sequence,
                        orientation=custom_orientation,
                        hosts=(host,),
                        source=custom_source or "user-supplied",
                    )
            except ValueError as exc:
                st.error(str(exc))

        components = catalog_components + ([custom] if custom else [])
        if st.button(
            "Assemble and validate design",
            type="primary",
            width="stretch",
            key="design_plasmid_run_v2143",
            disabled=not components,
        ):
            try:
                design = assemble_plasmid(
                    backbone,
                    design_name=name,
                    host=host,
                    vector_type=vector_type,
                    insertion_position=int(insertion_position),
                    components=components,
                )
                st.session_state[RESULT_KEY] = design
                st.session_state[RESULT_INPUT_KEY] = backbone.record_id
            except Exception as exc:  # noqa: BLE001 - validation is rendered for the user.
                st.error(str(exc))

    design = st.session_state.get(RESULT_KEY)
    if isinstance(design, PlasmidDesign):
        st.caption("Results below reflect the last explicit assembly run.")
        _render_outputs(design)
