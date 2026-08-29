"""Searchable Vectors & Biological Parts reference interface."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from cloneone.deployment import clear_keys
from cloneone.services.parts_catalog import (
    CATALOG_RELEASE,
    HOST_CATEGORIES,
    PART_CATEGORIES,
    REDISTRIBUTABLE,
    REFERENCE_ONLY,
    catalog_manifest,
    search_parts,
)

DESIGN_SELECTION_KEY = "design_plasmid_catalog_selection_v2143"


def _reset_tool() -> None:
    clear_keys(st.session_state, prefixes=("parts_database_",), exact=(DESIGN_SELECTION_KEY,))


def _send_to_design(part_id: str) -> None:
    selected = list(st.session_state.get(DESIGN_SELECTION_KEY, []))
    if part_id not in selected:
        selected.append(part_id)
    st.session_state[DESIGN_SELECTION_KEY] = selected
    st.session_state["basic_tools_active_v2137"] = "Design Plasmid"


def render_biological_parts_database_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Vectors & Biological Parts Database")
    reset.button(
        "Reset filters",
        width="stretch",
        key="parts_database_reset_v2143",
        on_click=_reset_tool,
    )
    st.write(
        "Browse CloneOne's small, offline, versioned reference catalog for vectors and functionally "
        "important biological parts. This database contains curated application data only: it never "
        "accepts, uploads, logs or stores a user's input sequence."
    )
    st.info(
        "Only records with an explicitly redistributable sequence can be handed to Design Plasmid. "
        "Citation-only records identify a source but never cause CloneOne to infer or fabricate a sequence."
    )
    manifest = catalog_manifest()
    metrics = st.columns(4)
    metrics[0].metric("Catalog release", CATALOG_RELEASE)
    metrics[1].metric("Records", manifest["record_count"])
    metrics[2].metric("Sequence records", manifest["sequence_records"])
    metrics[3].metric("Reference-only", manifest["reference_only_records"])

    with st.container(border=True):
        st.markdown("### Search and filters")
        search_column, host_column = st.columns([2, 1])
        query = search_column.text_input(
            "Search name, function, category or accession",
            key="parts_database_query_v2143",
        )
        host_choice = host_column.selectbox(
            "Host compatibility",
            ("All hosts",) + HOST_CATEGORIES,
            key="parts_database_host_v2143",
        )
        category_column, status_column, sort_column = st.columns(3)
        category_choice = category_column.selectbox(
            "Part category",
            ("All categories",) + PART_CATEGORIES,
            key="parts_database_category_v2143",
        )
        status_choice = status_column.selectbox(
            "Sequence status",
            ("All statuses", REDISTRIBUTABLE, REFERENCE_ONLY),
            key="parts_database_status_v2143",
        )
        sort_choice = sort_column.selectbox(
            "Sort",
            ("name", "category", "source"),
            key="parts_database_sort_v2143",
        )
    records = search_parts(
        query,
        host=None if host_choice == "All hosts" else host_choice,
        category=None if category_choice == "All categories" else category_choice,
        sequence_status=None if status_choice == "All statuses" else status_choice,
        sort_by=sort_choice,
    )
    if not records:
        st.info("No catalog record matches these filters.")
        return

    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Name": record.name,
                    "Category": record.category,
                    "Hosts": ", ".join(record.hosts),
                    "Sequence": (
                        f"available ({len(record.sequence):,} bp)"
                        if record.sequence_available
                        else "reference-only"
                    ),
                    "Source": record.source_accession,
                    "Evidence": record.evidence_status,
                    "Version": record.version,
                }
                for record in records
            ]
        ),
        width="stretch",
        hide_index=True,
    )

    labels = {f"{record.name} · {record.source_accession}": record for record in records}
    selected = labels[
        st.selectbox(
            "Record details",
            tuple(labels),
            key="parts_database_detail_v2143",
        )
    ]
    with st.container(border=True):
        st.markdown(f"### {selected.name}")
        detail_columns = st.columns(3)
        detail_columns[0].markdown(f"**Category:** {selected.category}")
        detail_columns[1].markdown(f"**Orientation:** {selected.orientation}")
        detail_columns[2].markdown(f"**Version:** {selected.version}")
        st.write(selected.function)
        st.markdown(f"**Compatible hosts:** {', '.join(selected.hosts)}")
        st.markdown(f"**Compatible vector types:** {', '.join(selected.vector_types)}")
        st.markdown(
            f"**Source:** [{selected.source_title}]({selected.source_url}) · "
            f"`{selected.source_accession}` · {selected.source_coordinates}"
        )
        st.markdown(f"**Evidence status:** {selected.evidence_status}")
        st.markdown(f"**Redistribution status:** {selected.redistribution_status}")
        st.caption(selected.licence_note)
        st.warning(selected.limitations)
        st.warning(selected.warnings)
        if selected.sequence_available:
            st.markdown("#### Verified sequence")
            st.code(selected.sequence, language=None, wrap_lines=True)
            st.caption("Use the copy control in the sequence box, or send the exact record to Design Plasmid.")
            st.button(
                "Use in Design Plasmid",
                type="primary",
                width="stretch",
                key="parts_database_send_design_v2143",
                on_click=_send_to_design,
                args=(selected.part_id,),
                disabled=selected.category == "vector",
                help=(
                    "Complete vectors are selected as a Design Plasmid backbone."
                    if selected.category == "vector"
                    else "Transfers this catalog record within the current browser session."
                ),
            )
        else:
            st.info(
                "Citation-only record: CloneOne intentionally provides no copy or design hand-off. "
                "Retrieve and verify the cited source before entering a user-supplied sequence."
            )

        st.markdown("#### Identification semantics")
        st.markdown(
            "- An **exact DNA match** means the complete stored reference sequence matched exactly in the stated orientation.\n"
            "- A **reference annotation** reports what the cited database record describes; it is not proof that a user's construct contains or expresses that feature.\n"
            "- Protein tags, signal peptides and related peptide features should be checked after translation or with a similarity-aware protein method. CloneOne does not treat one codon spelling as a universal DNA signature."
        )

    with st.expander("Catalog governance and limitations", expanded=False):
        st.markdown(
            "- Catalog data are immutable application reference data; filters are session-only and user sequences are never accepted here.\n"
            "- Sequence-bearing records are rebuilt from bundled data and checksum verified.\n"
            "- Independent scientific curator approval is still required before public launch.\n"
            "- Reference-only records are deliberately blocked from sequence hand-off.\n"
            "- Compatibility labels are rule-based screening metadata, not proof of function, safety, licence, or experimental performance.\n"
            "- Every record carries a source, evidence status, release version, redistribution note, limitation and warning.\n"
            "- No AI-generated or unverified inferred sequence is present in this release.\n"
            "- Database records are not downloadable; approved sequence-bearing parts can only be transferred explicitly to Design Plasmid in the current session."
        )
        st.json(manifest)
