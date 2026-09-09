"""Plasmid/vector and multiple-CDS illustration workspace."""

from __future__ import annotations

import pandas as pd

from cloneone.core.contracts import MoleculeType
from cloneone.deployment import clear_keys
from cloneone.services.export_branding import branded_download_button, safe_export_stem
from cloneone.services.plasmid_mapping import (
    CATEGORY_COLORS,
    FEATURE_CATEGORIES,
    add_user_feature,
    apply_feature_edits,
    build_plasmid_map,
    genbank_export,
    map_png,
    map_svg,
    normalise_features,
    restriction_overlay_features,
    restriction_sites_within_mcs,
)
from cloneone.services.restriction_mapping import POPULAR_ENZYMES, scan_restriction_sites
from cloneone.ui.i18n import st
from cloneone.ui.restriction_mapper import HANDOFF_KEY
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
)

FEATURES_KEY = "plasmid_mapper_features_v2141"
FEATURES_INPUT_KEY = "plasmid_mapper_features_input_v2141"
RESULT_KEY = "plasmid_mapper_result_v2141"
EDIT_WARNINGS_KEY = "plasmid_mapper_edit_warnings_v2141"
OUTPUT_NAME_KEY = "plasmid_mapper_output_name_v2185"
OUTPUT_NAME_INPUT_KEY = "plasmid_mapper_output_name_input_v2185"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("plasmid_mapper_",),
        exact=(
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
            FEATURES_KEY,
            FEATURES_INPUT_KEY,
            RESULT_KEY,
            EDIT_WARNINGS_KEY,
            HANDOFF_KEY,
        ),
    )


def _editor_rows(features: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "feature_id": feature["feature_id"],
                "Name": feature["label"],
                "Type": feature["type"],
                "Category": feature["category"],
                "Start (1-based)": int(feature["start"]) + 1,
                "End (1-based inclusive)": int(feature["end"]),
                "Direction": int(feature.get("strand") or 0),
                "Color": feature["color"],
                "Compound": bool(feature.get("is_compound")),
            }
            for feature in features
        ]
    )


def _edits_from_editor(table: pd.DataFrame) -> list[dict]:
    return [
        {
            "feature_id": row["feature_id"],
            "label": row["Name"],
            "category": row["Category"],
            "start_0b": int(row["Start (1-based)"]) - 1,
            "end_0b": int(row["End (1-based inclusive)"]),
            "strand": int(row["Direction"]) or None,
            "color": row["Color"],
        }
        for _, row in table.iterrows()
    ]


def render_plasmid_mapper_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Illustrate Plasmid/Vector/Multiple CDS")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_plasmid_mapper_v2141",
        on_click=_reset_tool,
    )
    st.write(
        "Inspect circular or linear DNA maps, edit feature presentation and coordinates, "
        "and export a PNG illustration with an annotated GenBank file."
    )

    document = render_shared_sequence_input(
        key_prefix="plasmid_mapper_v2141",
        accepted_molecule="DNA",
    )
    valid_input = bool(
        document and document.is_valid and document.molecule_type is MoleculeType.DNA
    )
    if not valid_input:
        return

    if st.session_state.get(FEATURES_INPUT_KEY) != document.record_id:
        st.session_state[FEATURES_KEY] = normalise_features(document)
        st.session_state[FEATURES_INPUT_KEY] = document.record_id
        st.session_state.pop(RESULT_KEY, None)
        st.session_state.pop(EDIT_WARNINGS_KEY, None)
    if st.session_state.get(OUTPUT_NAME_INPUT_KEY) != document.record_id:
        st.session_state[OUTPUT_NAME_KEY] = document.name
        st.session_state[OUTPUT_NAME_INPUT_KEY] = document.record_id
    output_name = str(st.session_state.get(OUTPUT_NAME_KEY) or document.name)
    features = list(st.session_state.get(FEATURES_KEY, []))
    handoff = st.session_state.get(HANDOFF_KEY)
    handoff_sites = (
        list(handoff.get("site_rows") or [])
        if isinstance(handoff, dict) and handoff.get("document_id") == document.record_id
        else []
    )
    selected_mcs_sites: list[dict] = []

    with st.container(border=True):
        st.markdown("### 2. Map and source metadata")
        output_name = st.text_input(
            "Illustration and output file name (optional)",
            key=OUTPUT_NAME_KEY,
            max_chars=120,
            help=(
                "Defaults to the uploaded record name. Change it to rename the map title and "
                "downloaded files without altering the input sequence."
            ),
        )
        resolved_output_name = output_name.strip() or document.name
        topology = st.radio(
            "Map topology",
            ("linear", "circular"),
            index=1 if document.topology == "circular" else 0,
            horizontal=True,
            key="plasmid_mapper_topology_v2141",
        )
        if document.features:
            st.success(
                f"Source annotation metadata is present: {len(document.features)} feature(s) "
                f"from {document.source.format or 'the input record'}."
            )
        else:
            st.warning(
                "No source feature metadata is present. CloneOne will draw the DNA backbone; "
                "add features manually or upload annotated GenBank/SnapGene data for biological labels."
            )
        include_overlay = False
        if handoff_sites:
            include_overlay = st.checkbox(
                f"Overlay {len(handoff_sites)} transferred restriction-map site(s)",
                value=True,
                key="plasmid_mapper_restriction_overlay_v2141",
            )

        with st.expander("Restriction sites for the MCS", expanded=False):
            st.caption(
                "Choose enzymes to calculate from the loaded DNA and add their recognition sites "
                "to both the preview and downloaded illustration."
            )
            selected_enzymes = st.multiselect(
                "Restriction enzymes to illustrate",
                POPULAR_ENZYMES,
                default=(),
                key="plasmid_mapper_mcs_enzymes_v2193",
            )
            mcs_features = [feature for feature in features if feature.get("category") == "MCS"]
            mcs_only = st.checkbox(
                "Show selected sites only inside annotated MCS feature(s)",
                value=bool(mcs_features),
                disabled=not mcs_features,
                key="plasmid_mapper_mcs_only_v2193",
                help=(
                    "Upload an annotated record or add a feature with category MCS to enable "
                    "MCS-only filtering."
                ),
            )
            if selected_enzymes:
                restriction_result = scan_restriction_sites(
                    document,
                    selected_enzymes,
                    topology=topology,
                )
                selected_mcs_sites = list(restriction_result.results["site_rows"])
                if mcs_only:
                    selected_mcs_sites = restriction_sites_within_mcs(
                        selected_mcs_sites,
                        features,
                        sequence_length=document.length,
                    )
                st.caption(
                    f"{len(selected_mcs_sites)} matching site(s) will be included in the illustration."
                )

    st.markdown("### 3. Feature editor")
    if features:
        edited_table = st.data_editor(
            _editor_rows(features),
            width="stretch",
            hide_index=True,
            disabled=("feature_id", "Type", "Compound"),
            column_config={
                "Category": st.column_config.SelectboxColumn(options=FEATURE_CATEGORIES),
                "Direction": st.column_config.SelectboxColumn(options=(-1, 0, 1)),
            },
            key="plasmid_mapper_feature_editor_v2141",
        )
        if st.button(
            "Apply feature edits",
            width="stretch",
            key="plasmid_mapper_apply_edits_v2141",
        ):
            try:
                features, warnings = apply_feature_edits(
                    features,
                    _edits_from_editor(edited_table),
                    sequence_length=document.length,
                )
                st.session_state[FEATURES_KEY] = features
                st.session_state[EDIT_WARNINGS_KEY] = warnings
                st.session_state.pop(RESULT_KEY, None)
                st.rerun()
            except Exception as exc:  # noqa: BLE001
                st.error(str(exc))
    else:
        st.info("There are no imported features to edit. Add one below.")

    with st.expander("Add a user-defined feature", expanded=not features):
        add_columns = st.columns(3)
        label = add_columns[0].text_input(
            "Feature name",
            value="new feature",
            key="plasmid_mapper_add_label_v2141",
        )
        category = add_columns[1].selectbox(
            "Category",
            FEATURE_CATEGORIES,
            index=FEATURE_CATEGORIES.index("user-defined"),
            key="plasmid_mapper_add_category_v2141",
        )
        colour = add_columns[2].text_input(
            "Color",
            value=CATEGORY_COLORS[category],
            key="plasmid_mapper_add_color_v2141",
        )
        coordinate_columns = st.columns(3)
        start = coordinate_columns[0].number_input(
            "Start (1-based)",
            min_value=1,
            max_value=document.length,
            value=1,
            key="plasmid_mapper_add_start_v2141",
        )
        end = coordinate_columns[1].number_input(
            "End (1-based inclusive)",
            min_value=1,
            max_value=document.length,
            value=min(document.length, max(1, 100)),
            key="plasmid_mapper_add_end_v2141",
        )
        direction = coordinate_columns[2].selectbox(
            "Direction",
            (1, -1, 0),
            format_func=lambda value: {1: "forward (+)", -1: "reverse (−)", 0: "unspecified"}[value],
            key="plasmid_mapper_add_direction_v2141",
        )
        if st.button(
            "Add feature",
            type="primary",
            width="stretch",
            key="plasmid_mapper_add_feature_v2141",
        ):
            try:
                features = add_user_feature(
                    features,
                    sequence_length=document.length,
                    label=label,
                    start_1b=start,
                    end_1b=end,
                    strand=direction or None,
                    category=category,
                    color=colour,
                )
                st.session_state[FEATURES_KEY] = features
                st.session_state.pop(RESULT_KEY, None)
                st.rerun()
            except Exception as exc:  # noqa: BLE001
                st.error(str(exc))

    edit_warnings = list(st.session_state.get(EDIT_WARNINGS_KEY, []))
    overlay_sites = (handoff_sites if include_overlay else []) + selected_mcs_sites
    rendered_features = features + restriction_overlay_features(overlay_sites)
    for warning in edit_warnings:
        st.warning(warning)

    st.markdown("### 4. Sequence map")
    envelope = build_plasmid_map(
        document,
        features=rendered_features,
        topology=topology,
        edit_warnings=edit_warnings,
    )
    st.session_state[RESULT_KEY] = envelope
    svg = map_svg(document, rendered_features, topology=topology, title=resolved_output_name)
    st.markdown(svg, unsafe_allow_html=True)
    st.caption(
        "Feature geometry is calculated from explicit intervals. Imported labels and qualifiers "
        "are source annotations, while manually added or edited features are marked in the export."
    )

    st.markdown("### 5. Export Output")
    png_dpi = st.radio(
        "PNG resolution",
        (300, 600),
        horizontal=True,
        key="plasmid_mapper_png_dpi_v2141",
    )
    png = map_png(
        document,
        rendered_features,
        topology=topology,
        dpi=png_dpi,
        title=resolved_output_name,
    )
    genbank = genbank_export(
        document,
        features,
        name=resolved_output_name,
        topology=topology,
    )
    output_stem = safe_export_stem(resolved_output_name, fallback="CloneOne_sequence_map")
    first = st.columns(2)
    branded_download_button(
        first[0],
        f"Download plasmid map as PNG ({png_dpi} dpi)",
        png,
        file_name=f"{output_stem}_{topology}_{png_dpi}dpi.png",
        mime="image/png",
        tool="Illustrate Plasmid/Vector/Multiple CDS",
        width="stretch",
        key="plasmid_mapper_png_v2141",
    )
    branded_download_button(
        first[1],
        "Download annotated plasmid map as GenBank",
        genbank,
        file_name=f"{output_stem}_annotated.gb",
        mime="text/plain",
        tool="Illustrate Plasmid/Vector/Multiple CDS",
        width="stretch",
        key="plasmid_mapper_genbank_v2141",
    )
    st.caption(
        "Selected and transferred restriction-site overlays are visual-only and are not written into the annotated GenBank "
        "unless converted to explicit user features. No sequence or export is stored by CloneOne."
    )

    st.markdown("### 6. Method and References")
    with st.expander("Evidence, coordinates and round-trip notes", expanded=False):
        st.markdown(
            "- Internal feature intervals are **0-based half-open**; editor/export columns are "
            "**1-based inclusive**.\n"
            "- Compound feature parts, reverse strands, qualifiers, topology, description and "
            "record cross-references are preserved in the annotated GenBank export when coordinates are unchanged.\n"
            "- Editing the outer coordinates of a compound feature explicitly converts it to one "
            "simple interval and produces a warning."
        )
        for reference in envelope.references:
            st.markdown(f"[{reference.title}]({reference.url})")
