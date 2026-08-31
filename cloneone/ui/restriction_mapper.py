"""Find Restriction Sites & Map workspace for CloneOne."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.restriction_mapping import (
    POPULAR_ENZYMES,
    digest_sequence,
    envelope_json,
    enzyme_rows_csv,
    filter_enzyme_rows,
    fragment_rows_csv,
    fragments_fasta,
    restriction_map_svg,
    scan_restriction_sites,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)
from enzyme_data import ENZYMES

RESULT_KEY = "restriction_mapper_result_v2141"
DIGEST_KEY = "restriction_mapper_digest_v2141"
INPUT_KEY = "restriction_mapper_input_v2141"
HANDOFF_KEY = "restriction_mapper_handoff_v2141"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("restriction_mapper_",),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, DIGEST_KEY, INPUT_KEY, HANDOFF_KEY),
    )


def _send_to_plasmid_mapper(document: SequenceDocument, envelope: ResultEnvelope) -> None:
    set_shared_input([document], source_label="Find Restriction Sites & Map hand-off")
    st.session_state[HANDOFF_KEY] = {
        "document_id": document.record_id,
        "site_rows": list(envelope.results["site_rows"]),
    }
    st.session_state["basic_tools_active_v2137"] = "Plasmid Mapper"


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
        "Search commercial restriction enzymes, map exact cut boundaries and simulate a "
        "single or multiple digest. Site detection is a sequence calculation; experimental "
        "cleavage conditions must be checked with current REBASE and supplier guidance."
    )

    document = render_shared_sequence_input(
        key_prefix="restriction_mapper_v2141",
        accepted_molecule="DNA",
    )
    with st.container(border=True):
        st.markdown("### 2. Enzymes and topology")
        popular_column, custom_column = st.columns(2, gap="large")
        with popular_column:
            popular_names = st.multiselect(
                "Popular commercial enzymes",
                POPULAR_ENZYMES,
                default=POPULAR_ENZYMES[:8],
                key="restriction_mapper_popular_enzymes_v2141",
                help="A convenience preset, not a scientific ranking. Remove or add enzymes before scanning.",
            )
            st.caption(
                "Popular set is a manually editable preset and does not imply recommendation or suitability."
            )
        with custom_column:
            custom_names = st.multiselect(
                "Search and select commercial enzymes",
                tuple(ENZYMES),
                default=[],
                key="restriction_mapper_all_enzymes_v2141",
                help="Type an enzyme name to search the bundled Biopython/REBASE-derived commercial registry.",
            )
            st.caption(
                "Choose enzymes from the same canonical registry used by the popular preset."
            )
        enzyme_names = list(dict.fromkeys((*popular_names, *custom_names)))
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
            disabled=not valid_input or not enzyme_names,
            key="run_restriction_mapper_v2141",
        ):
            try:
                with guarded_operation("restriction_mapping", document.length):
                    envelope = scan_restriction_sites(document, enzyme_names, topology=topology)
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
        st.warning(
            "The loaded input changed. Run Find Restriction Sites & Map again to refresh results."
        )
        return

    st.markdown("### 3. Restriction-site results")
    counts = envelope.results["counts"]
    metrics = st.columns(5)
    metrics[0].metric("Enzymes", counts["all"])
    metrics[1].metric("Unique cutters", counts["unique"])
    metrics[2].metric("Multiple cutters", counts["multiple"])
    metrics[3].metric("Non-cutters", counts["non_cutters"])
    metrics[4].metric("Cut sites", counts["sites"])
    filter_columns = st.columns(3)
    cutting_classes = filter_columns[0].multiselect(
        "Cutting class",
        ("unique cutter", "multiple cutter", "non-cutter"),
        default=("unique cutter", "multiple cutter", "non-cutter"),
        key="restriction_mapper_class_filter_v2141",
    )
    end_types = filter_columns[1].multiselect(
        "End type",
        ("blunt", "5' overhang", "3' overhang", "unknown"),
        default=[],
        key="restriction_mapper_end_filter_v2141",
    )
    commercial_only = filter_columns[2].checkbox(
        "Commercial entries only",
        value=True,
        key="restriction_mapper_commercial_filter_v2141",
    )
    filtered_rows = filter_enzyme_rows(
        envelope.results["enzyme_rows"],
        cutting_classes=cutting_classes,
        end_types=end_types,
        commercial_only=commercial_only,
    )
    st.dataframe(_enzyme_table(filtered_rows), width="stretch", hide_index=True)

    cutters = [row["enzyme"] for row in envelope.results["enzyme_rows"] if row["count"]]
    highlighted = st.multiselect(
        "Highlight enzymes on the map",
        cutters,
        default=cutters[: min(4, len(cutters))],
        key="restriction_mapper_highlight_v2141",
    )
    svg = restriction_map_svg(
        result_input.length,
        envelope.results["site_rows"],
        topology=envelope.results["topology"],
        title=f"{result_input.name} restriction map",
        selected_enzymes=highlighted,
    )
    st.markdown(svg, unsafe_allow_html=True)
    if result_input.length:
        window_start = st.slider(
            "Sequence navigation — start base",
            1,
            result_input.length,
            1,
            key="restriction_mapper_window_start_v2141",
        )
        window_size = st.select_slider(
            "Sequence window",
            options=(60, 120, 240, 480, 960),
            value=120,
            key="restriction_mapper_window_size_v2141",
        )
        end = min(result_input.length, window_start - 1 + window_size)
        st.caption(f"Bases {window_start}–{end} (1-based inclusive)")
        st.code(result_input.sequence[window_start - 1 : end], language=None, wrap_lines=True)

    st.markdown("### 4. In-silico digest")
    digest_enzymes = st.multiselect(
        "Digest enzymes",
        tuple(envelope.settings["enzymes"]),
        default=cutters[: min(2, len(cutters))],
        key="restriction_mapper_digest_enzymes_v2141",
    )
    if st.button(
        "Run digest",
        type="primary",
        width="stretch",
        disabled=not digest_enzymes,
        key="run_restriction_digest_v2141",
    ):
        try:
            st.session_state[DIGEST_KEY] = digest_sequence(
                result_input,
                digest_enzymes,
                topology=envelope.results["topology"],
            )
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))

    digest = st.session_state.get(DIGEST_KEY)
    if isinstance(digest, ResultEnvelope) and digest.input_ids == [result_input.record_id]:
        fragments = digest.results["fragments"]
        if digest.results["length_conserved"] and digest.results["reconstructed_exactly"]:
            st.success(
                f"Fragment conservation passed: {digest.results['total_fragment_length']:,} bp "
                f"across {digest.results['fragment_count']} physical fragment(s)."
            )
        st.dataframe(_fragment_table(fragments), width="stretch", hide_index=True)
        download_columns = st.columns(4)
        download_columns[0].download_button(
            "Fragment table CSV",
            fragment_rows_csv(fragments),
            file_name=f"{result_input.name}_digest_fragments.csv",
            mime="text/csv",
            width="stretch",
            key="restriction_mapper_fragments_csv_v2141",
        )
        download_columns[1].download_button(
            "Fragments FASTA",
            fragments_fasta(result_input.name, fragments),
            file_name=f"{result_input.name}_digest_fragments.fasta",
            mime="text/plain",
            width="stretch",
            key="restriction_mapper_fragments_fasta_v2141",
        )
        download_columns[2].download_button(
            "Digest JSON",
            envelope_json(digest),
            file_name=f"{result_input.name}_digest.json",
            mime="application/json",
            width="stretch",
            key="restriction_mapper_digest_json_v2141",
        )
        download_columns[3].download_button(
            "Restriction map SVG",
            svg,
            file_name=f"{result_input.name}_restriction_map.svg",
            mime="image/svg+xml",
            width="stretch",
            key="restriction_mapper_svg_v2141",
        )

    st.markdown("### 5. Site-table exports and hand-off")
    export_columns = st.columns(3)
    export_columns[0].download_button(
        "Enzyme table CSV",
        enzyme_rows_csv(envelope.results["enzyme_rows"]),
        file_name=f"{result_input.name}_restriction_enzymes.csv",
        mime="text/csv",
        width="stretch",
        key="restriction_mapper_enzymes_csv_v2141",
    )
    export_columns[1].download_button(
        "Analysis JSON",
        envelope_json(envelope),
        file_name=f"{result_input.name}_restriction_analysis.json",
        mime="application/json",
        width="stretch",
        key="restriction_mapper_analysis_json_v2141",
    )
    export_columns[2].button(
        "Open in Plasmid Mapper",
        width="stretch",
        key="restriction_mapper_to_plasmid_v2141",
        on_click=_send_to_plasmid_mapper,
        args=(result_input, envelope),
    )
    with st.expander("Evidence, source and limitations", expanded=False):
        for evidence in envelope.evidence:
            st.markdown(f"- **{evidence.kind.value}:** {evidence.statement}")
        for warning in envelope.warnings:
            st.warning(warning)
        for reference in envelope.references:
            st.markdown(f"[{reference.title}]({reference.url})")
