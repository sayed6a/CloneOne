"""Public, memory-only plasmid/vector design interface for CloneOne Stage 7."""

from __future__ import annotations

from copy import deepcopy

import pandas as pd
from cloneone.ui.i18n import st

from cloneone.core.contracts import FindingSeverity, MoleculeType, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.export_branding import branded_download_button, safe_export_stem
from cloneone.services.sequence_io import parse_single_nucleotide_input
from cloneone.services.plasmid_design import (
    HOST_CATEGORIES,
    PART_CATEGORIES,
    PlasmidDesign,
    assemble_plasmid,
    compatible_vector_types,
    component_from_detected_module,
    component_supports_host,
    custom_component,
    design_fasta,
    design_json,
    detect_plasmid_modules,
    intended_component_host,
    normalized_plasmid_features,
)
from cloneone.services.plasmid_mapping import (
    feature_table_csv,
    genbank_export,
    map_svg,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    render_legacy_identity_summary,
    set_shared_input,
)
from enzyme_data import ENZYMES, TYPE_IIS, conventional_site_addition_names

RESULT_KEY = "design_plasmid_result_v2143"
RESULT_INPUT_KEY = "design_plasmid_input_v2143"
DESIGN_NAME_KEY = "design_plasmid_name_v2143"
DESIGN_NAME_INPUT_KEY = "design_plasmid_name_input_v2185"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("design_plasmid_",),
        exact=(
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
            RESULT_KEY,
            RESULT_INPUT_KEY,
        ),
    )


def _send_to_basic_tool(design: PlasmidDesign, tool: str) -> None:
    set_shared_input(
        [design.document],
        source_label="Design and Generate Plasmid/Vector hand-off",
    )
    st.session_state["basic_tools_active_v2137"] = tool


def _send_to_ai_review(design: PlasmidDesign) -> None:
    st.session_state["ai_review_handoff_content_v2143"] = design_json(design)
    st.session_state["ai_review_content_v2143"] = design_json(design)
    st.session_state["workflow_tabs"] = "AI Review"
    st.session_state["cloneone_surface_v2137"] = "cloning"


def _render_issues(design: PlasmidDesign) -> None:
    st.markdown("### 5. Deterministic validation")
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


def _source_documents(backbone: SequenceDocument) -> list[SequenceDocument]:
    documents = [
        item
        for item in st.session_state.get(INPUT_DOCS_KEY, [])
        if isinstance(item, SequenceDocument)
        and item.molecule_type is MoleculeType.DNA
        and item.is_valid
    ]
    if not documents:
        documents = [backbone]
    seen: set[str] = set()
    unique: list[SequenceDocument] = []
    for document in documents:
        if document.record_id not in seen:
            unique.append(document)
            seen.add(document.record_id)
    return unique


def _render_detected_modules(
    backbone: SequenceDocument,
    source_documents: list[SequenceDocument],
    *,
    propagation_host: str,
    expression_host: str,
) -> tuple[SequenceDocument, list, dict]:
    """Expose annotated modules from every user-supplied plasmid file."""
    st.markdown("### 3. Detected modules")
    st.caption(
        "CloneOne reads labels, feature types and qualifiers from the supplied records. It does not "
        "query a bundled plasmid database or prove that a familiar label is biologically correct."
    )
    names: dict[str, str] = {}
    name_columns = st.columns(min(3, max(1, len(source_documents))))
    for index, source in enumerate(source_documents):
        name = name_columns[index % len(name_columns)].text_input(
            f"Source {index + 1} name",
            value=source.name,
            key=f"design_plasmid_source_name_{index}_v2182",
        )
        names[source.record_id] = name.strip() or source.name

    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Source name": names.get(source.record_id, source.name),
                    "Source file": source.source.filename or "pasted/in-memory",
                    "Length (bp)": source.length,
                    "Topology": source.topology,
                    "Imported annotations": len(source.features),
                    "Provenance": source.source.method,
                }
                for source in source_documents
            ]
        ),
        width="stretch",
        hide_index=True,
    )

    modules: list[dict] = []
    for source in source_documents:
        for module in detect_plasmid_modules(source):
            item = dict(module)
            item["source_name"] = names.get(source.record_id, source.name)
            modules.append(item)
    if not modules:
        st.warning(
            "No selectable origin, marker, promoter, terminator, MCS, CDS or other supported module "
            "was identified in the supplied annotations. Add verified modules in Manual assembly."
        )
        normalized = deepcopy(backbone)
        normalized.features = normalized_plasmid_features(backbone)
        return normalized, [], {
            "detected_modules": [],
            "detected_module_count": 0,
            "source_manifest": [
                {
                    "record_id": source.record_id,
                    "name": names.get(source.record_id, source.name),
                    "filename": source.source.filename,
                    "length": source.length,
                    "topology": source.topology,
                    "annotation_count": len(source.features),
                    "provenance": source.source.method,
                }
                for source in source_documents
            ],
        }

    labels = {
        module["module_id"]: (
            f"{module['source_name']} · {module['category']} · {module['label']} · "
            f"{module['ui_start']}–{module['ui_end']} · {module['confidence']}"
        )
        for module in modules
    }
    module_by_id = {module["module_id"]: module for module in modules}
    valid_ids = tuple(labels)
    previous = [
        item for item in st.session_state.get("design_plasmid_selected_modules_v2182", []) if item in labels
    ]
    selected_ids = st.multiselect(
        "Select imported modules to carry into the design",
        valid_ids,
        default=previous,
        format_func=lambda module_id: labels[module_id],
        key="design_plasmid_selected_modules_v2182",
        help="Modules already present in the selected backbone are used for validation; modules from another supplied file are inserted in the selected order.",
    )
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Source": module["source_name"],
                    "Module": module["label"],
                    "Category": module["category"],
                    "Coordinates (1-based)": f"{module['ui_start']}–{module['ui_end']}",
                    "Source file": module["source_filename"] or "pasted/in-memory",
                    "Strand": (
                        "+" if module.get("strand") == 1
                        else "−" if module.get("strand") == -1
                        else "unspecified"
                    ),
                    "Evidence": module["evidence"],
                    "Confidence": module["confidence"],
                    "Host hints": ", ".join(module["host_hints"]),
                    "Reference ID": module.get("reference_id", ""),
                    "Module caution": module.get("warning", ""),
                }
                for module in modules
            ]
        ),
        width="stretch",
        hide_index=True,
    )
    selected_modules: dict[str, dict] = {}
    if selected_ids:
        st.markdown("#### Selected module order and orientation")
        st.caption(
            "Selections remain in the order shown below. Rename or reverse-complement an imported module explicitly; its source sequence is never changed in place."
        )
        for order, module_id in enumerate(selected_ids, start=1):
            module = module_by_id[module_id]
            controls = st.columns([2.2, 1.4, 1.2])
            renamed = controls[0].text_input(
                f"Module {order} name",
                value=module["label"],
                key=f"design_plasmid_module_name_{order}_v2182",
            )
            orientation_label = controls[1].selectbox(
                "Assembly orientation",
                ("Annotated orientation", "Reverse-complement"),
                key=f"design_plasmid_module_orientation_{order}_v2182",
            )
            controls[2].metric("Length", f"{module['length']:,} bp")
            selected_module = dict(module)
            selected_module["label"] = renamed.strip() or module["label"]
            selected_module["assembly_orientation"] = (
                "reverse" if orientation_label == "Reverse-complement" else "forward"
            )
            selected_modules[module_id] = selected_module

    components = []
    for module_id in selected_ids:
        module = selected_modules.get(module_id, module_by_id[module_id])
        # A selected feature from the chosen backbone is already present in the
        # sequence.  A feature selected from another supplied file is inserted
        # as an explicit component below.
        if module["source_record_id"] == backbone.record_id:
            continue
        host = (
            propagation_host
            if module["category"] in {"origin", "marker", "copy-number control"}
            else expression_host
        )
        try:
            source_document = next(
                source
                for source in source_documents
                if source.record_id == module["source_record_id"]
            )
            components.append(
                component_from_detected_module(
                    source_document,
                    module,
                    host=host,
                    name=module["label"],
                    orientation=module.get("assembly_orientation", "forward"),
                )
            )
        except ValueError as exc:
            st.error(f"Could not import {module['label']}: {exc}")
    normalized = deepcopy(backbone)
    normalized.features = normalized_plasmid_features(backbone)
    return normalized, components, {
        "detected_modules": [selected_modules.get(module_id, module_by_id[module_id]) for module_id in selected_ids],
        "detected_module_count": len(selected_ids),
        "source_manifest": [
            {
                "record_id": source.record_id,
                "name": names.get(source.record_id, source.name),
                "filename": source.source.filename,
                "length": source.length,
                "topology": source.topology,
                "annotation_count": len(source.features),
                "provenance": source.source.method,
            }
            for source in source_documents
        ],
    }


def _render_outputs(design: PlasmidDesign) -> None:
    _render_issues(design)
    st.markdown("### 6. Design map")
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
    output_stem = safe_export_stem(design.document.name, fallback="CloneOne_vector_design")
    st.markdown("### 7. Explicit hand-offs")
    handoffs = st.columns(4)
    for column, label, key_name in zip(
        handoffs,
        (
            "Illustrate Plasmid/Vector/Multiple CDS",
            "Find Restriction Sites & Map",
            "Design Primers",
        ),
        ("plasmid_mapper", "restriction_mapper", "design_primers"),
        strict=False,
    ):
        column.button(
            f"Open {label}",
            width="stretch",
            key=f"design_plasmid_handoff_{key_name}_v2143",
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

    st.markdown("### 8. Export Output")
    downloads = st.columns(4)
    branded_download_button(
        downloads[0],
        "Download annotated design as GenBank",
        genbank,
        file_name=f"{output_stem}_DRAFT.gb",
        mime="text/plain",
        tool="Design and Generate Plasmid/Vector",
        width="stretch",
        key="design_plasmid_genbank_v2143",
    )
    branded_download_button(
        downloads[1],
        "Download design sequence as FASTA",
        design_fasta(design),
        file_name=f"{output_stem}_DRAFT.fasta",
        mime="text/plain",
        tool="Design and Generate Plasmid/Vector",
        width="stretch",
        key="design_plasmid_fasta_v2143",
    )
    branded_download_button(
        downloads[2],
        "Download feature table as CSV",
        feature_table_csv(design.features),
        file_name=f"{output_stem}_features_DRAFT.csv",
        mime="text/csv",
        tool="Design and Generate Plasmid/Vector",
        width="stretch",
        key="design_plasmid_features_v2143",
    )
    branded_download_button(
        downloads[3],
        "Download design audit as JSON",
        design_json(design),
        file_name=f"{output_stem}_audit_DRAFT.json",
        mime="application/json",
        tool="Design and Generate Plasmid/Vector",
        width="stretch",
        key="design_plasmid_json_v2143",
    )
    st.caption(
        "All outputs are generated in this browser session and labelled DRAFT. CloneOne does not save them."
    )

    st.markdown("### 9. Method and References")
    with st.expander("Design rules and limitations", expanded=False):
        st.markdown(
            "Detected modules are derived from user-supplied feature types, labels, qualifiers and "
            "coordinates. Host hints are heuristic. CloneOne does not provide a bundled vector/parts "
            "database, verify sequence identity, or establish propagation, expression, delivery or biosafety. "
            "The literature supports keeping propagation origins, selection systems, expression control, "
            "T-DNA borders and trans-acting factors distinct; it does not turn a familiar feature label "
            "into experimental verification."
        )
        for warning in design.envelope.warnings:
            st.markdown(f"- {warning}")
        for reference in design.envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")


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
        sequence, record = parse_single_nucleotide_input(sequence, name=name or label)
        record = render_legacy_identity_summary(sequence, record, key_prefix="design_plasmid_" + key + "_metadata",
                                                name=name, editable_name=False)
        return (
            custom_component(
                name=record["name"],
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
    propagation_host: str | None = None,
    assembly_method: str,
    vector_type: str = "Expression plasmid",
    prefilled_components: list | None = None,
    detected_context: dict | None = None,
) -> tuple[list, bool, dict]:
    components = list(prefilled_components or [])
    ready = True
    propagation_host = propagation_host or host
    context: dict = {
        "assembly_method": assembly_method,
        "design_mode": "Guided default",
        "require_mcs": vector_type == "Expression plasmid",
        "require_linker": vector_type == "Expression plasmid",
    }
    context.update(detected_context or {})
    existing_categories = {
        str(feature.get("category") or "") for feature in backbone.features
    }
    existing_categories.update(str(component.category) for component in components)

    for component in components:
        intended_host = intended_component_host(
            component,
            propagation_host=propagation_host,
            expression_host=host,
        )
        if not component_supports_host(component, intended_host):
            st.error(
                f"{component.name} is annotated for {', '.join(component.hosts)}, not the intended {intended_host} host. Select a compatible module before proceeding."
            )
            ready = False
    if propagation_host != host:
        origin_count = sum(
            str(feature.get("category") or "") == "origin" for feature in backbone.features
        ) + sum(component.category == "origin" for component in components)
        if origin_count < 2:
            st.warning(
                "Two different host roles are selected. Add a compatible origin for each host before proceeding."
            )
            ready = False

    st.markdown("#### Propagation and selection module")
    propagation_features = [
        feature.get("label", feature.get("type", "feature"))
        for feature in backbone.features
        if feature.get("category") in {"origin", "marker", "copy-number control"}
    ]
    propagation_features.extend(
        component.name
        for component in components
        if component.category in {"origin", "marker", "copy-number control"}
    )
    if propagation_features:
        st.success("Annotated backbone features: " + ", ".join(map(str, propagation_features)))
    else:
        st.warning(
            "No origin or propagation marker is annotated in this backbone. Add verified modules in Manual mode or use an annotated reference backbone."
        )
    if "origin" not in existing_categories:
        st.warning(
            f"No propagation origin is available for {propagation_host}. Add a user-supplied origin module before proceeding."
        )
        ready = False
    if "marker" not in existing_categories:
        st.warning(
            f"No propagation selection marker is available for {propagation_host}. Add a user-supplied marker module before proceeding."
        )
        ready = False
    st.caption(
        "CloneOne does not place arbitrary linkers around an origin. A propagation origin and marker must be compatible with the propagation host."
    )

    add_selection = st.checkbox(
        "Add a separate final-host selection cassette",
        key="design_plasmid_add_selection_v2160",
        help="Use only when selection in the final host is distinct from bacterial backbone propagation.",
    )
    target_selection_required = propagation_host != host and host != "Bacterium"
    external_selection = st.checkbox(
        "Target-host selection is provided externally",
        key="design_plasmid_external_selection_v2182",
        help="Use this only when selection is supplied by the host system or an explicitly documented external process.",
    )
    context["target_selection_required"] = target_selection_required
    context["external_selection"] = external_selection
    selection_marker_present = False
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
                selection_marker_present |= category == "marker"
    context["target_selection_present"] = selection_marker_present
    if target_selection_required and not external_selection and not add_selection:
        st.warning(
            f"{host} expression requires an explicit target-host selection marker, or mark selection as external."
        )
        ready = False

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

    if "promoter" in existing_categories:
        st.success("A promoter was detected in the selected backbone and will be retained.")
    else:
        promoter_component, promoter_valid = _sequence_component(
            label="GOI promoter/operator",
            category="promoter",
            host=host,
            key="goi_promoter",
            required=True,
        )
        ready &= promoter_valid
        if promoter_component:
            components.append(promoter_component)

    cargo_mode = st.radio(
        "Cargo region",
        ("GOI coding sequence", "Multiple cloning site"),
        horizontal=True,
        key="design_plasmid_cargo_mode_v2160",
    )
    context["cargo_mode"] = cargo_mode
    needs_mcs = (
        vector_type == "Expression plasmid"
        or assembly_method == "Restriction / MCS"
        or cargo_mode == "Multiple cloning site"
    )
    context["require_mcs"] = needs_mcs
    if needs_mcs and "MCS/assembly" not in existing_categories:
        st.info(
            "This design requires a user-supplied MCS/acceptor region. Define one below or select an annotated region from the uploaded records; the region is retained for later cloning even when the assembly method is Gibson or Golden Gate."
        )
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
            "Require at least five distinct MCS sites (optional preference)",
            value=False,
            key="design_plasmid_mcs_require_five_v2160",
        )
        spacer = st.text_input(
            "DNA spacer between recognition sites",
            value="GCTAGCTA",
            key="design_plasmid_mcs_spacer_v2160",
            help="This is a non-coding DNA spacer, not a peptide linker. Eight bases is a preference, not a universal rule.",
        )
        if not enzymes:
            st.error("Select at least one distinct MCS site or select an annotated acceptor region.")
            ready = False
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
    elif needs_mcs:
        st.success("An annotated multiple cloning/acceptor region is already present in the selected backbone.")

    if not any(category in existing_categories for category in ("linker", "DNA spacer")):
        st.markdown("#### Required assembly linker")
        linker_component, linker_valid = _sequence_component(
            label="Assembly linker / DNA spacer",
            category="linker",
            host=host,
            key="assembly_linker",
            required=True,
        )
        ready &= linker_valid
        if linker_component:
            components.append(linker_component)
        st.caption(
            "This is a user-supplied DNA junction sequence. It is placed before an optional CDS; it is not a protein-property calculation or an automatically generated biological part."
        )
    else:
        st.success("An assembly linker or DNA spacer is already present in the selected records.")

    if cargo_mode == "GOI coding sequence":
        component, valid = _sequence_component(
            label="Gene of interest", category="CDS", host=host, key="goi", required=False
        )
        if component:
            context["require_cds"] = True
            ready &= valid
            initiation_component, initiation_valid = _sequence_component(
                label=("RBS" if host == "Bacterium" else "Kozak/translation-initiation context"),
                category="RBS/Kozak",
                host=host,
                key="translation_initiation",
                required=True,
            )
            ready &= initiation_valid
            if initiation_component:
                components.append(initiation_component)
            # Keep the translation-initiation context immediately upstream of
            # the optional GOI in the ordered assembly specification.
            components.append(component)
        else:
            context["require_cds"] = False
            st.info("No GOI supplied. The expression cassette remains optional; the backbone can still be validated.")
    else:
        context["require_cds"] = False
        context["require_mcs"] = True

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
    terminator_category = "polyA" if host != "Bacterium" else "terminator"
    if terminator_category in existing_categories or (
        terminator_category == "polyA" and "terminator" in existing_categories
    ):
        st.success("A transcription termination/polyadenylation feature was detected and will be retained.")
    else:
        component, valid = _sequence_component(
            label=terminator_label,
            category=terminator_category,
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
    count = st.number_input(
        "Number of user-supplied components",
        min_value=1,
        max_value=12,
        value=1,
        step=1,
        key="design_plasmid_manual_component_count_v2181",
        help="Components are assembled in the order shown. CloneOne contains no bundled part records.",
    )
    components = []
    valid = True
    for index in range(int(count)):
        st.markdown(f"#### Component {index + 1}")
        columns = st.columns(3)
        name = columns[0].text_input(
            "Component name", key=f"design_plasmid_manual_name_{index}_v2181"
        )
        category = columns[1].selectbox(
            "Component category",
            PART_CATEGORIES,
            key=f"design_plasmid_manual_category_{index}_v2181",
        )
        orientation = columns[2].selectbox(
            "Component placement",
            ("forward", "reverse"),
            key=f"design_plasmid_manual_orientation_{index}_v2181",
        )
        sequence = st.text_area(
            "DNA sequence",
            height=110,
            key=f"design_plasmid_manual_sequence_{index}_v2181",
        )
        source = st.text_input(
            "Source, accession or 'user-designed'",
            key=f"design_plasmid_manual_source_{index}_v2181",
        )
        if name or sequence:
            try:
                sequence, record = parse_single_nucleotide_input(sequence, name=name or "component")
                record = render_legacy_identity_summary(sequence, record,
                    key_prefix=f"design_plasmid_manual_{index}_metadata", name=name, editable_name=False)
                components.append(
                    custom_component(
                        name=record["name"],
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
        else:
            valid = False
    return components, valid


def _missing_design_requirements(
    backbone: SequenceDocument,
    components: list,
    *,
    vector_type: str,
    propagation_host: str,
    expression_host: str,
) -> list[str]:
    """Provide an early UI gate for mandatory modules before assembly."""
    categories = [
        str(feature.get("category") or "") for feature in backbone.features
    ] + [str(component.category) for component in components]
    missing: list[str] = []
    if vector_type == "Expression plasmid":
        for category, label in (
            ("origin", "origin"),
            ("marker", "selection marker"),
            ("promoter", "promoter"),
            ("MCS/assembly", "MCS/acceptor region"),
            ("terminator", "terminator/polyA"),
        ):
            present = category in categories or (
                category == "terminator" and "polyA" in categories
            )
            if not present:
                missing.append(label)
        if not any(category in categories for category in ("linker", "DNA spacer")):
            missing.append("assembly linker/DNA spacer")
    if propagation_host != expression_host and categories.count("origin") < 2:
        missing.append("a compatible origin for each selected host")
    return missing


def render_design_plasmid_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Design and Generate Plasmid/Vector")
    reset.button(
        "Reset tool", width="stretch", key="design_plasmid_reset_v2143", on_click=_reset_tool
    )
    st.write(
        "Create a host- and purpose-aware draft in Guided default mode, or explicitly order every "
        "component in Manual mode. CloneOne contains no biological-parts database and never supplies "
        "or chooses a backbone or component sequence."
    )
    st.warning(
        "This is an in-silico assembly specification, not proof of expression, safety, stability, "
        "licence, regulatory suitability or experimental success. Use only sequences you are "
        "authorized to process."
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
        st.info(
            "CloneOne does not bundle vector or biological-part sequences. Host and vector-type "
            "choices configure validation rules only; they do not select biological material."
        )

    with st.container(border=True):
        st.caption(
            "Paste or upload a backbone you are authorized to use. CloneOne does not verify its "
            "identity, ownership, licensing, annotation or experimental suitability."
        )
        backbone = render_shared_sequence_input(
            key_prefix="design_plasmid_backbone_v2143",
            accepted_molecule="DNA",
            default_category="plasmid",
            accept_multiple_files=True,
            section_title="2. User-supplied propagation backbone",
        )
    if (
        not isinstance(backbone, SequenceDocument)
        or not backbone.is_valid
        or backbone.molecule_type is not MoleculeType.DNA
    ):
        return

    if st.session_state.get(DESIGN_NAME_INPUT_KEY) != backbone.record_id:
        st.session_state[DESIGN_NAME_KEY] = f"{backbone.name}_design"
        st.session_state[DESIGN_NAME_INPUT_KEY] = backbone.record_id

    source_documents = _source_documents(backbone)
    normalized_backbone, imported_components, detected_context = _render_detected_modules(
        backbone,
        source_documents,
        propagation_host=propagation_host,
        expression_host=expression_host,
    )

    with st.container(border=True):
        st.markdown("### 4. Assembly specification and ordered components")
        name = st.text_input(
            "Design and output file name (optional)",
            key=DESIGN_NAME_KEY,
            max_chars=120,
            help=(
                "Defaults to the uploaded backbone name. Change it to rename the generated "
                "construct, map title and downloaded files."
            ),
        )
        insertion_position = st.number_input(
            "Insertion boundary (0-based; 0 is before the first base)",
            min_value=0,
            max_value=normalized_backbone.length,
            value=normalized_backbone.length,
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
            "require_mcs": vector_type == "Expression plasmid",
            "require_linker": vector_type == "Expression plasmid",
        }
        context.update(detected_context)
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
                normalized_backbone,
                host=expression_host,
                propagation_host=propagation_host,
                assembly_method=assembly_method,
                vector_type=vector_type,
                prefilled_components=imported_components,
                detected_context=detected_context,
            )
            context.update(guided_context)
        else:
            manual_components, valid = _manual_components(expression_host)
            components = [*imported_components, *manual_components]
            missing = _missing_design_requirements(
                normalized_backbone,
                components,
                vector_type=vector_type,
                propagation_host=propagation_host,
                expression_host=expression_host,
            )
            if missing:
                st.error(
                    "Assembly is blocked until the required module(s) are supplied: "
                    + ", ".join(missing)
                    + "."
                )
                valid = False
        if st.button(
            "Assemble and validate design",
            type="primary",
            width="stretch",
            key="design_plasmid_run_v2143",
            disabled=not valid,
        ):
            try:
                total_bases = normalized_backbone.length + sum(len(item.sequence) for item in components)
                with guarded_operation("plasmid_design", total_bases):
                    design = assemble_plasmid(
                        normalized_backbone,
                        design_name=name,
                        host=expression_host,
                        vector_type=vector_type,
                        insertion_position=int(insertion_position),
                        components=components,
                        topology="circular" if topology_label == "Circular plasmid" else "linear",
                        design_context=context,
                    )
                st.session_state[RESULT_KEY] = design
                st.session_state[RESULT_INPUT_KEY] = normalized_backbone.record_id
            except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
                st.error(str(exc))

    design = st.session_state.get(RESULT_KEY)
    if isinstance(design, PlasmidDesign):
        st.caption("Results below reflect the last explicit assembly run.")
        _render_outputs(design)
