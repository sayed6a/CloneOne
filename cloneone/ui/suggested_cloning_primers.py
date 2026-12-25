"""Suggested Cloning Primers page backed by the shared Stage 6 primer service."""

from __future__ import annotations

import pandas as pd

from cloneone.core.contracts import ResultEnvelope, SequenceDocument
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.sequence_utils import make_genbank
from cloneone.legacy.visualization import plasmid_raster, plasmid_svg
from cloneone.services.export_branding import branded_download_button
from cloneone.services.primer_design import (
    CONSTRUCT_CHANGED,
    NO_CONSTRUCT,
    PRIMER_PURPOSES,
    TRANSFERRED_PRIMER_NOTE,
    amplicon_fasta,
    build_primer_workbook,
    construct_document,
    default_primer_target,
    design_primers_for_purpose,
    envelope_json,
    primer_csv,
    primer_fasta,
    primer_report_markdown,
    safe_primer_name,
    validate_target_region,
)
from cloneone.ui.design_primers import render_primer_result_details, render_primer_specificity
from cloneone.ui.i18n import st
from cloneone.ui.provenance_export import as_documents, provenance_download_button

RESULT_KEY = "suggested_cloning_primer_result_v2150"
INPUT_KEY = "suggested_cloning_primer_input_v2150"


def render_suggested_cloning_primers(
    construct,
    *,
    name: str,
    topology: str,
    cloning_method: str = "",
    transferred_primer_rows: list[dict] | None = None,
) -> None:
    """Render detailed primers and exports for the validated final construct."""
    st.subheader("Suggested Cloning Primers")
    if construct is None or not getattr(construct, "sequence", ""):
        st.info(NO_CONSTRUCT)
        return

    document = construct_document(
        construct,
        name=name or "Final cloned construct",
        topology=topology,
        cloning_method=cloning_method,
    )
    st.markdown("### Final construct sequence")
    metrics = st.columns(4)
    metrics[0].metric("Name", document.name)
    metrics[1].metric("Length", f"{document.length:,} bp")
    metrics[2].metric("Topology", document.topology.title())
    metrics[3].metric("Annotations", len(document.features))
    st.caption(
        f"Source: {document.source.method} · Cloning workflow: {cloning_method or 'not recorded'} · "
        "Sequence and annotations remain in this browser session only."
    )
    st.code(document.sequence, language=None, wrap_lines=True)

    if transferred_primer_rows:
        st.markdown("### Primers transferred from GOI Cloning Tool")
        st.dataframe(pd.DataFrame(transferred_primer_rows), width="stretch", hide_index=True)
        st.caption(TRANSFERRED_PRIMER_NOTE)

    default_start, default_end = default_primer_target(construct, document.length)

    st.markdown("### Primer design target")
    target_columns = st.columns(2)
    target_start = int(
        target_columns[0].number_input(
            "Target start (1-based)",
            min_value=1,
            max_value=document.length,
            value=min(default_start, document.length),
            key="suggested_primers_target_start_v2150",
        )
    )
    target_end = int(
        target_columns[1].number_input(
            "Target end (inclusive)",
            min_value=1,
            max_value=document.length,
            value=min(default_end, document.length),
            key="suggested_primers_target_end_v2150",
        )
    )
    try:
        region = validate_target_region(document, target_start, target_end)
    except ValueError as exc:
        region = None
        st.error(str(exc))

    mode = st.selectbox(
        "Primer purpose",
        PRIMER_PURPOSES,
        key="suggested_primers_mode_v2150",
    )
    settings: dict = {}
    if mode == "Detection primers":
        settings = {
            "target_tm": float(
                st.number_input(
                    "Target annealing Tm (°C)",
                    50.0,
                    70.0,
                    60.0,
                    0.5,
                    key="suggested_primers_detection_tm_v2150",
                )
            )
        }
    elif mode == "Sanger sequencing primers":
        contexts = st.columns(2)
        settings = {
            "upstream_context": int(contexts[0].number_input("Upstream context (bp)", 0, 2000, 200, 50, key="suggested_primers_upstream_v2150")),
            "downstream_context": int(contexts[1].number_input("Downstream context (bp)", 0, 2000, 200, 50, key="suggested_primers_downstream_v2150")),
        }
    else:
        enzyme_names = sorted(ENZYMES)
        enzyme_columns = st.columns(2)
        forward_default = enzyme_names.index("EcoRI") if "EcoRI" in enzyme_names else 0
        reverse_default = enzyme_names.index("XhoI") if "XhoI" in enzyme_names else min(1, len(enzyme_names) - 1)
        settings = {
            "forward_enzyme": enzyme_columns[0].selectbox("Forward restriction enzyme", enzyme_names, index=forward_default, key="suggested_primers_forward_enzyme_v2150"),
            "reverse_enzyme": enzyme_columns[1].selectbox("Reverse restriction enzyme", enzyme_names, index=reverse_default, key="suggested_primers_reverse_enzyme_v2150"),
            "target_tm": float(st.number_input("Target annealing Tm (°C)", 50.0, 70.0, 60.0, 0.5, key="suggested_primers_cloning_tm_v2150")),
        }

    if st.button(
        "Design suggested primers",
        type="primary",
        width="stretch",
        disabled=region is None,
        key="suggested_primers_run_v2150",
    ):
        try:
            envelope = design_primers_for_purpose(document, region, mode, settings)
            st.session_state[RESULT_KEY] = envelope
            st.session_state[INPUT_KEY] = document
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    envelope = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if result_input.sequence != document.sequence or result_input.name != document.name:
        st.warning(CONSTRUCT_CHANGED)
        return

    for warning in envelope.warnings:
        st.warning(warning)
    render_primer_result_details(envelope)
    render_primer_specificity(envelope)

    st.markdown("### Export Output")
    safe_name = safe_primer_name(document.name)
    primer_table = primer_csv(envelope, document)
    amplicons = amplicon_fasta(envelope)
    construct_fasta = f">{safe_name} topology={document.topology} length={document.length}\n{document.sequence}\n"
    genbank = make_genbank(document.sequence, safe_name, document.topology, document.features)
    workbook = build_primer_workbook(envelope, document)
    map_svg = plasmid_svg(
        document.length,
        features=document.features,
        title=document.name,
        size=620,
        width=760,
        height=620,
    )
    map_png = plasmid_raster(
        document.length,
        features=document.features,
        title=document.name,
        width=760,
        height=620,
        dpi=300,
        fmt="PNG",
    )
    report = primer_report_markdown(envelope, document, cloning_method=cloning_method)

    rows = (
        ("Download primer table as CSV", primer_table, f"{safe_name}_primers.csv", "text/csv"),
        ("Download primers as FASTA", primer_fasta(envelope), f"{safe_name}_primers.fasta", "text/plain"),
        ("Download amplicons as FASTA", amplicons, f"{safe_name}_amplicons.fasta", "text/plain"),
        ("Download final construct as FASTA", construct_fasta, f"{safe_name}.fasta", "text/plain"),
        ("Download annotated construct as GenBank", genbank, f"{safe_name}.gb", "text/plain"),
        ("Download design audit as JSON", envelope_json(envelope), f"{safe_name}_primer_design.json", "application/json"),
        ("Download primer design workbook as XLSX", workbook, f"{safe_name}_primer_design.xlsx", "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"),
        ("Download map as SVG", map_svg, f"{safe_name}_map.svg", "image/svg+xml"),
        ("Download map as PNG", map_png, f"{safe_name}_map.png", "image/png"),
        ("Download full report as Markdown", report, f"{safe_name}_primer_report.md", "text/markdown"),
    )
    for start in range(0, len(rows), 4):
        download_columns = st.columns(4)
        for column, (label, data, filename, mime) in zip(download_columns, rows[start : start + 4], strict=False):
            branded_download_button(
                column,
                label,
                data,
                filename,
                mime,
                tool="Suggested Cloning Primers",
                width="stretch",
                key=f"suggested_download_{safe_primer_name(label).lower()}_v2150",
            )
    provenance_download_button(
        st,
        envelope,
        documents=as_documents(document),
        tool="Suggested Cloning Primers",
        stem=safe_name,
        key="suggested_primers_provenance_json_v2210",
    )

    st.markdown("### Map preview")
    st.iframe(map_svg, height=660)
    st.markdown("### Method and References")
    with st.expander("Evidence, design parameters and limitations", expanded=False):
        for evidence in envelope.evidence:
            st.markdown(f"- **{evidence.kind.value}:** {evidence.statement}")
            if evidence.limitations:
                st.caption(evidence.limitations)
        for reference in envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
        st.warning("In-silico result—experimental validation recommended.")
