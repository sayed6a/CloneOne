"""Suggested Cloning Primers page backed by the shared Stage 6 primer service."""

from __future__ import annotations

import hashlib

import pandas as pd
from cloneone.ui.i18n import st
import streamlit.components.v1 as components

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument, SourceProvenance
from cloneone.services.export_branding import branded_download_button
from cloneone.services.primer_design import (
    build_primer_workbook,
    design_cloning_primers,
    design_detection_primers,
    design_sequencing_primers,
    envelope_json,
    primer_csv,
    primer_fasta,
    primer_rows,
    validate_target_region,
)
from cloneone.ui.design_primers import render_primer_result_details, render_primer_specificity
from enzyme_data import ENZYMES
from sequence_utils import make_genbank
from visualization import plasmid_raster, plasmid_svg

RESULT_KEY = "suggested_cloning_primer_result_v2150"
INPUT_KEY = "suggested_cloning_primer_input_v2150"


def _safe_name(value: str) -> str:
    return "".join(character if character.isalnum() or character in "-_" else "_" for character in value) or "final_construct"


def _amplicon_fasta(envelope: ResultEnvelope) -> str:
    lines: list[str] = []
    for index, amplicon in enumerate(envelope.results.get("amplicons", []), start=1):
        name = str(amplicon.get("name") or f"amplicon_{index}").replace(" ", "_")
        lines.extend(
            [
                f">{name} size_bp={amplicon.get('size_bp', len(amplicon.get('sequence', '')))} coordinates={amplicon.get('coordinates_1b', '')}",
                str(amplicon.get("sequence", "")),
            ]
        )
    return "\n".join(lines) + ("\n" if lines else "")


def _full_report(
    envelope: ResultEnvelope,
    document: SequenceDocument,
    *,
    cloning_method: str,
) -> str:
    lines = [
        f"# Suggested Cloning Primers — {document.name}",
        "",
        f"- Final construct length: {document.length:,} bp",
        f"- Topology: {document.topology}",
        f"- Source: {document.source.method}",
        f"- Cloning workflow: {cloning_method or 'not recorded'}",
        f"- Primer mode: {envelope.settings.get('mode', envelope.tool_id)}",
        "",
        "## Primers",
        "",
    ]
    for primer, row in zip(
        envelope.results.get("primers", []), primer_rows(envelope), strict=True
    ):
        lines.extend(
            [
                f"### {row['Primer name']} ({row['Orientation']})",
                f"- Complete sequence 5′→3′: `{primer['full_sequence']}`",
                f"- Annealing sequence 5′→3′: `{primer['annealing_sequence']}`",
                f"- Binding coordinates: {row['Target coordinates']}",
                f"- Tm: {row['Tm (°C)']} °C; GC: {row['GC (%)']}%",
                f"- Hairpin / homodimer / heterodimer Tm: {row['Hairpin Tm (°C)']} / {row['Homodimer Tm (°C)']} / {row['Heterodimer Tm (°C)']} °C",
                f"- Amplicon: {row['Amplicon size']} bp",
                f"- Added components: {row['Tails / added components'] or 'none'}",
                f"- Warnings: {row['Warnings'] or 'no automatic warning'}",
                "",
            ]
        )
    lines.extend(["## Methods and limitations", ""])
    for evidence in envelope.evidence:
        lines.append(f"- **{evidence.kind.value}:** {evidence.statement} {evidence.limitations}".strip())
    for warning in envelope.warnings:
        lines.append(f"- Warning: {warning}")
    lines.extend(["", "## References", ""])
    for reference in envelope.references:
        lines.append(f"- [{reference.title}]({reference.url})")
    lines.extend(
        [
            "",
            "In-silico result—experimental validation is required. Local calculations do not replace a current database search or wet-lab specificity testing.",
        ]
    )
    return "\n".join(lines) + "\n"


def _make_document(
    construct,
    *,
    name: str,
    topology: str,
    cloning_method: str,
) -> SequenceDocument:
    sequence = str(construct.sequence).upper()
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        topology=topology,
        source=SourceProvenance(
            method="Final Construct Validation handoff",
            format=str((construct.metadata or {}).get("source_format", "CloneOne construct")),
            sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest(),
            size_bytes=len(sequence),
            metadata={
                "cloning_method": cloning_method,
                "workflow_provenance": dict(construct.metadata or {}),
            },
        ),
        features=[dict(feature) for feature in (construct.features or [])],
        annotations={"cloning_method": cloning_method},
    )


def _run_design(document: SequenceDocument, region, mode: str, settings: dict) -> ResultEnvelope:
    if mode == "Detection primers":
        return design_detection_primers(document, region, **settings)
    if mode == "Sanger sequencing primers":
        return design_sequencing_primers(document, region, workflow="Sanger sequencing", **settings)
    return design_cloning_primers(document, region, **settings)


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
        st.info(
            "Complete Final Construct Validation first, or return there and load a construct directly."
        )
        return

    document = _make_document(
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
        st.caption(
            "These rows preserve upstream workflow provenance. Use the shared design controls below "
            "for Primer3 thermodynamics, amplicon sequence and standardized exports."
        )

    default_start = 1
    default_end = document.length
    left_junction = getattr(construct, "left_junction", None)
    right_junction = getattr(construct, "right_junction", None)
    if left_junction is not None and right_junction is not None:
        proposed_start = int(left_junction) + 1
        proposed_end = int(right_junction)
        if proposed_end - proposed_start + 1 >= 50:
            default_start, default_end = proposed_start, proposed_end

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
        ("Detection primers", "Sanger sequencing primers", "Restriction cloning primers"),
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
            envelope = _run_design(document, region, mode, settings)
            st.session_state[RESULT_KEY] = envelope
            st.session_state[INPUT_KEY] = document
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    envelope = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if result_input.sequence != document.sequence or result_input.name != document.name:
        st.warning("The final construct changed. Design the suggested primers again.")
        return

    for warning in envelope.warnings:
        st.warning(warning)
    render_primer_result_details(envelope)
    render_primer_specificity(envelope)

    st.markdown("### Export Output")
    safe_name = _safe_name(document.name)
    primer_table = primer_csv(envelope, document)
    amplicon_fasta = _amplicon_fasta(envelope)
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
    report = _full_report(envelope, document, cloning_method=cloning_method)

    rows = (
        ("Download primer table as CSV", primer_table, f"{safe_name}_primers.csv", "text/csv"),
        ("Download primers as FASTA", primer_fasta(envelope), f"{safe_name}_primers.fasta", "text/plain"),
        ("Download amplicons as FASTA", amplicon_fasta, f"{safe_name}_amplicons.fasta", "text/plain"),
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
                key=f"suggested_download_{_safe_name(label).lower()}_v2150",
            )

    st.markdown("### Map preview")
    components.html(map_svg, height=660)
    st.markdown("### Method and References")
    with st.expander("Evidence, design parameters and limitations", expanded=False):
        for evidence in envelope.evidence:
            st.markdown(f"- **{evidence.kind.value}:** {evidence.statement}")
            if evidence.limitations:
                st.caption(evidence.limitations)
        for reference in envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
        st.warning("In-silico result—experimental validation recommended.")
