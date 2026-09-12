"""Find Restriction Sites & Map workspace for CloneOne."""

from __future__ import annotations

import pandas as pd
from cloneone.ui.i18n import st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.export_branding import branded_download_button
from cloneone.services.restriction_mapping import (
    POPULAR_ENZYMES,
    digest_sequence,
    enzyme_rows_csv,
    fragment_rows_csv,
    restriction_map_png,
    scan_restriction_sites,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
)
from enzyme_data import ENZYMES

RESULT_KEY = "restriction_mapper_result_v2141"
DIGEST_KEY = "restriction_mapper_digest_v2141"
INPUT_KEY = "restriction_mapper_input_v2141"
HANDOFF_KEY = "restriction_mapper_handoff_v2141"
MAP_NAME_KEY = "restriction_mapper_map_name_v2185"
MAP_NAME_INPUT_KEY = "restriction_mapper_map_name_input_v2185"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("restriction_mapper_",),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, DIGEST_KEY, INPUT_KEY, HANDOFF_KEY),
    )


def _enzyme_table(rows: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Enzyme": row["enzyme"],
                "Recognition site": row["recognition_site"],
                "Cut pattern": row["cut_pattern"],
                "Count": row["count"],
                "Class": row["cutting_class"],
                "Cut boundaries": ", ".join(row["cut_boundary_labels"]) or "none",
                "End": row["end_type"],
                "Overhang": row["overhang"],
                "Commercial": row["commercial"],
                "Methylation/activity caution": (
                    row["methylation_warning"] + " " + row["activity_warning"]
                ),
                "Reference": row["reference_url"],
            }
            for row in rows
        ]
    )


def _fragment_table(fragments: list[dict]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Fragment": fragment["fragment_id"],
                "Coordinates (1-based)": fragment["display_interval"],
                "Length (bp)": fragment["length"],
                "Wraps origin": fragment["wraps_origin"],
                "Left terminal": fragment["left_terminal"]["label"],
                "Right terminal": fragment["right_terminal"]["label"],
                "Sequence": fragment["sequence"],
            }
            for fragment in fragments
        ]
    )


def _fragment_table_html(fragments: list[dict]) -> str:
    """Render digest sequences in a wrapping table instead of a clipped grid."""
    table = _fragment_table(fragments).to_html(index=False, escape=True, classes="cloneone-fragments")
    return (
        "<style>"
        ".cloneone-fragments { width:100%; border-collapse:collapse; }"
        ".cloneone-fragments th, .cloneone-fragments td { border:1px solid #D0D5DD; "
        "padding:6px 8px; vertical-align:top; text-align:left; }"
        ".cloneone-fragments th { background:var(--co-surface,#F2F4F7); color:var(--co-fg,#16324f); }"
        ".cloneone-fragments td:last-child { white-space:pre-wrap; word-break:break-all; "
        "max-width:62rem; font-family:monospace; line-height:1.45; }"
        "</style>"
        + table
    )


def _end_type_filter(label: str) -> str | None:
    return {
        "All end types": None,
        "Blunt ends": "blunt",
        "5′ overhangs": "5' overhang",
        "3′ overhangs": "3' overhang",
        "Registry unknown": "unknown",
    }[label]


def _available_enzymes(end_type: str | None, source: str) -> tuple[str, ...]:
    names = POPULAR_ENZYMES if source == "Popular commercial enzymes" else tuple(ENZYMES)
    if end_type is None:
        return tuple(names)
    return tuple(name for name in names if str(ENZYMES[name].get("end_type", "")).lower() == end_type)


def render_restriction_mapper_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Find Restriction Sites & Map")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_restriction_mapper_v2141",
        on_click=_reset_tool,
    )
    st.write(
        "Search the commercial enzyme registry, map every selected restriction site across the "
        "whole sequence, and simulate an in-silico digest."
    )

    document = render_shared_sequence_input(
        key_prefix="restriction_mapper_v2141",
        accepted_molecule="DNA",
    )
    if document and st.session_state.get(MAP_NAME_INPUT_KEY) != document.record_id:
        st.session_state[MAP_NAME_KEY] = document.name
        st.session_state[MAP_NAME_INPUT_KEY] = document.record_id
    elif MAP_NAME_KEY not in st.session_state:
        st.session_state[MAP_NAME_KEY] = "Restriction map"
    with st.container(border=True):
        st.markdown("### 2. Enzymes and Topology")
        map_name = st.text_input(
            "Map name",
            key=MAP_NAME_KEY,
            max_chars=120,
            help="This name appears as the title of the map preview and downloaded PNG.",
        )
        end_type = st.selectbox(
            "Enzyme end type",
            ("All end types", "Blunt ends", "5′ overhangs", "3′ overhangs", "Registry unknown"),
            key="restriction_mapper_end_type_v2141",
            help="Choose the recognition-end class before selecting enzymes.",
        )
        source = st.radio(
            "Enzyme list",
            ("Popular commercial enzymes", "All commercial enzymes", "Choose enzymes"),
            horizontal=True,
            key="restriction_mapper_enzyme_source_v2141",
        )
        available = _available_enzymes(_end_type_filter(end_type), source)
        if source == "Choose enzymes":
            selected = st.multiselect(
                "Select commercial enzymes",
                available,
                default=available[:8],
                key="restriction_mapper_selected_enzymes_v2141",
            )
        else:
            selected = list(available)
            st.caption(f"{len(selected):,} enzyme(s) available in this preset.")
        topology_default = 1 if document and document.topology == "circular" else 0
        topology = st.radio(
            "Sequence topology",
            ("linear", "circular"),
            index=topology_default,
            horizontal=True,
            key="restriction_mapper_topology_v2141",
        )
        valid_input = bool(
            document and document.is_valid and document.molecule_type is MoleculeType.DNA
        )
        if st.button(
            "Map selected enzymes",
            type="primary",
            width="stretch",
            disabled=not valid_input or not selected,
            key="run_restriction_mapper_v2141",
        ):
            try:
                with guarded_operation("restriction_mapping", document.length):
                    envelope = scan_restriction_sites(document, selected, topology=topology)
                st.session_state[RESULT_KEY] = envelope
                st.session_state[INPUT_KEY] = document
                st.session_state.pop(DIGEST_KEY, None)
            except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
                st.error(str(exc))

    envelope = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if document is None or envelope.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run Find Restriction Sites & Map again to refresh results.")
        return

    st.markdown("### 3. Restriction-site results")
    counts = envelope.results["counts"]
    metrics = st.columns(5)
    metrics[0].metric("Enzymes", counts["all"])
    metrics[1].metric("Unique cutters", counts["unique"])
    metrics[2].metric("Multiple cutters", counts["multiple"])
    metrics[3].metric("Non-cutters", counts["non_cutters"])
    metrics[4].metric("Cut sites", counts["sites"])

    cutters_rows = [row for row in envelope.results["enzyme_rows"] if row["count"]]
    non_cutter_rows = [row for row in envelope.results["enzyme_rows"] if not row["count"]]
    cutter_column, non_cutter_column = st.columns(2, gap="large")
    with cutter_column:
        st.markdown("#### Cutter enzymes")
        st.dataframe(_enzyme_table(cutters_rows), width="stretch", hide_index=True)
    with non_cutter_column:
        st.markdown("#### Non-cutter enzymes")
        st.dataframe(_enzyme_table(non_cutter_rows), width="stretch", hide_index=True)

    cutters = [row["enzyme"] for row in cutters_rows]
    map_image = restriction_map_png(
        result_input.length,
        envelope.results["site_rows"],
        topology=envelope.results["topology"],
        title=str(map_name).strip() or result_input.name,
        dpi=600,
    )
    st.markdown("#### Complete sequence illustration")
    st.caption(
        "The whole sequence is shown from 0 bp to its supplied length. Site labels use separate "
        "lanes when sites are close together."
    )
    zoom = st.slider(
        "Map zoom",
        min_value=0.5,
        max_value=2.0,
        value=1.0,
        step=0.1,
        key="restriction_mapper_map_zoom_v2183",
        help="Zoom the complete map in the preview. The downloaded PNG remains a 600 dpi export.",
    )
    st.image(map_image, width=max(600, min(2200, int(1100 * float(zoom)))))

    # Keep the site/map exports together before the optional digest controls.
    # The fragment export becomes visible on the next rerun after a digest has
    # been calculated, while remaining in this single Export Output section.
    st.markdown("### 4. Export Output")
    export_columns = st.columns(2)
    branded_download_button(
        export_columns[0],
        "Download enzyme site table as CSV",
        enzyme_rows_csv(envelope.results["enzyme_rows"]),
        file_name=f"{result_input.name}_restriction_enzymes.csv",
        mime="text/csv",
        tool="Find Restriction Sites & Map",
        width="stretch",
        key="restriction_mapper_enzymes_csv_v2141",
    )
    branded_download_button(
        export_columns[1],
        "Download restriction map as PNG",
        map_image,
        file_name=f"{result_input.name}_restriction_map.png",
        mime="image/png",
        tool="Find Restriction Sites & Map",
        width="stretch",
        key="restriction_mapper_png_v2141",
    )
    digest = st.session_state.get(DIGEST_KEY)
    fragment_export_slot = st.empty()

    st.markdown("### 5. In-silico digest")
    if cutters:
        digest_enzyme = st.selectbox(
            "Digest enzyme",
            tuple(cutters),
            key="restriction_mapper_digest_enzyme_v2141",
        )
        if st.button(
            "Run in-silico digest",
            type="primary",
            width="stretch",
            key="run_restriction_digest_v2141",
        ):
            try:
                st.session_state[DIGEST_KEY] = digest_sequence(
                    result_input,
                    [digest_enzyme],
                    topology=envelope.results["topology"],
                )
            except Exception as exc:  # noqa: BLE001
                st.error(str(exc))
        digest = st.session_state.get(DIGEST_KEY)
    else:
        st.info("Select at least one cutter before running an in-silico digest.")

    if isinstance(digest, ResultEnvelope) and digest.input_ids == [result_input.record_id]:
        fragments = digest.results["fragments"]
        if digest.results["length_conserved"] and digest.results["reconstructed_exactly"]:
            st.success(
                f"Fragment conservation passed: {digest.results['total_fragment_length']:,} bp "
                f"across {digest.results['fragment_count']} fragment(s)."
            )
        st.markdown(_fragment_table_html(fragments), unsafe_allow_html=True)
        with fragment_export_slot.container():
            branded_download_button(
                st,
                "Download fragments as CSV",
                fragment_rows_csv(fragments),
                file_name=f"{result_input.name}_digest_fragments.csv",
                mime="text/csv",
                tool="Find Restriction Sites & Map",
                width="stretch",
                key="restriction_mapper_fragments_csv_v2141",
            )

    st.markdown("### 6. Method and References")
    with st.expander("Evidence, coordinates and limitations", expanded=False):
        st.markdown(
            "Recognition starts and cut boundaries are calculated from the supplied sequence using "
            "0-based half-open internal coordinates. The illustration labels the complete sequence "
            "from 0 bp; digest fragments report their start/end coordinates and preserve total length."
        )
        for evidence in envelope.evidence:
            st.markdown(f"- **{evidence.kind.value}:** {evidence.statement}")
        for warning in envelope.warnings:
            st.warning(warning)
        for reference in envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
