"""Public Design Primers workspace for CloneOne Stage 6."""

from __future__ import annotations

import hashlib
import html

import pandas as pd
from cloneone.ui.i18n import st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys, session_upload_bytes
from cloneone.security import guarded_operation
from cloneone.services.export_branding import branded_download_button
from cloneone.services.primer_design import (
    LONG_READ_PROFILES,
    PrimerMode,
    adaptive_detection_range,
    analyze_local_specificity,
    design_cloning_primers,
    design_detection_primers,
    design_qpcr_primers,
    design_sequencing_primers,
    primer_csv,
    primer_rows,
    screen_terminal_restriction_sites,
    validate_target_region,
)
from cloneone.services.sequence_io import parse_uploaded_sequences
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
)
from cloneone.ui.upload_controls import limited_file_uploader
from enzyme_data import conventional_site_addition_names

RESULT_KEY = "primer_design_result_v2142"
INPUT_KEY = "primer_design_input_v2142"
BACKGROUND_KEY = "primer_design_background_v2142"
DOCUMENT_KEY = "primer_design_document_v2142"


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("primer_design_",),
        exact=(
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
            RESULT_KEY,
            INPUT_KEY,
            BACKGROUND_KEY,
            DOCUMENT_KEY,
        ),
    )


def _sync_document(document: SequenceDocument) -> None:
    if st.session_state.get(DOCUMENT_KEY) == document.record_id:
        return
    for key in (
        "primer_design_target_start_v2142",
        "primer_design_target_end_v2142",
        RESULT_KEY,
        INPUT_KEY,
    ):
        st.session_state.pop(key, None)
    st.session_state[DOCUMENT_KEY] = document.record_id


def _load_background(uploaded) -> None:
    documents = parse_uploaded_sequences(uploaded, source_method="off_target_background")
    if not documents:
        raise ValueError("No FASTA background record was found.")
    invalid = [
        document.name for document in documents if document.molecule_type is not MoleculeType.DNA
    ]
    if invalid:
        raise ValueError("Every off-target background record must be DNA: " + ", ".join(invalid))
    st.session_state[BACKGROUND_KEY] = documents


def _render_background_input() -> list[SequenceDocument]:
    with st.container(border=True):
        st.markdown("### 3. Genome/Background Sequence")
        st.caption(
            "Optional · **For off-target search** · chromosome, contig or multi-record FASTA. "
            "The file is used only for this local specificity calculation and is not saved."
        )
        uploaded = limited_file_uploader(
            "For off-target search",
            role="genome",
            slot="primer_design_background_upload_v2142",
            key="primer_design_background_upload_v2142",
            type=("fasta", "fa", "fas", "fna", "ffn", "frn"),
            help="Optional FASTA only; up to 25 MB, subject to the 30 MB total session limit.",
        )
        if st.button(
            "Load background FASTA",
            width="stretch",
            disabled=uploaded is None,
            key="primer_design_load_background_v2142",
        ):
            try:
                _load_background(uploaded)
            except Exception as exc:  # noqa: BLE001 - parser errors are user-facing.
                st.error(str(exc))
        backgrounds = list(st.session_state.get(BACKGROUND_KEY, []))
        if backgrounds:
            st.success(
                f"Loaded {len(backgrounds)} background record(s), "
                f"{sum(document.length for document in backgrounds):,} bp total."
            )
        else:
            st.info("No background FASTA loaded; results will not claim genome-wide specificity.")
        st.caption(
            f"Current registered uploads: {session_upload_bytes(st.session_state) / (1024 * 1024):.2f} MB of 30 MB."
        )
    return backgrounds


def _render_cloning_anatomy(primer: dict) -> None:
    colours = {
        "protective_bases": "#DDEBF7",
        "restriction_site": "#F8CBAD",
        "codon_control": "#FFF2CC",
        "custom_5_prime_addition": "#E2F0D9",
        "linker": "#E4DFEC",
        "annealing_region": "#C6E0B4",
        "user_verified_5_prime_addition": "#E2F0D9",
    }
    blocks = []
    for name, sequence in primer["components"].items():
        if not sequence:
            continue
        label = name.replace("_", " ").title()
        blocks.append(
            f'<span title="{html.escape(label)}" style="display:inline-block;padding:7px 9px;'
            f"margin:2px;border-radius:7px;background:{colours.get(name, '#EEF2F6')};"
            f'font-family:monospace"><small style="display:block;font-family:Arial">'
            f"{html.escape(label)}</small>{html.escape(sequence)}</span>"
        )
    st.markdown("".join(blocks), unsafe_allow_html=True)


def _render_template_highlights(
    envelope: ResultEnvelope,
    document: SequenceDocument,
) -> None:
    """Show the complete template with separately labelled forward/reverse matches."""
    st.markdown("#### Primer binding verification")
    st.caption(
        "The template is shown 5′→3′. Green marks the exact binding interval; the reverse primer "
        "oligo itself is reported 5′→3′ in its own row and is reverse-complemented for this view."
    )
    template = document.sequence
    for primer in envelope.results.get("primers", []):
        start = max(0, int(primer.get("target_start_0b", 0)))
        end = min(document.length, int(primer.get("target_end_0b", 0)))
        if end <= start:
            continue
        orientation = str(primer.get("orientation", "")).casefold()
        label = "Forward primer" if orientation == "forward" else "Reverse primer"
        before = html.escape(template[:start])
        match = html.escape(template[start:end])
        after = html.escape(template[end:])
        st.markdown(
            f"**{html.escape(label)} · {html.escape(str(primer['name']))} · "
            f"template coordinates {html.escape(str(primer['target_coordinates_1b']))}**",
        )
        st.markdown(
            "<div style='font-family:monospace;line-height:1.8;overflow-wrap:anywhere'>"
            f"{before}<mark style='background:#B7E4C7;padding:2px 3px;border-radius:4px'>{match}</mark>{after}"
            "</div>",
            unsafe_allow_html=True,
        )


def _render_primer_details(
    envelope: ResultEnvelope,
    document: SequenceDocument | None = None,
) -> None:
    st.markdown("### 5. Primer results")
    st.dataframe(
        pd.DataFrame(primer_rows(envelope, document)),
        width="stretch",
        hide_index=True,
    )
    if document is not None:
        _render_template_highlights(envelope, document)
    for primer in envelope.results["primers"]:
        with st.container(border=True):
            heading, length = st.columns([4, 1])
            orientation = (
                "Forward primer" if primer["orientation"] == "forward" else "Reverse primer"
            )
            heading.markdown(f"#### {primer['name']} · {orientation}")
            length.metric(
                "Full / annealing", f"{primer['complete_length']} / {primer['annealing_length']} nt"
            )
            if len(primer["components"]) > 1:
                _render_cloning_anatomy(primer)
            st.code(primer["full_sequence"], language=None, wrap_lines=True)
            metrics = st.columns(4)
            metrics[0].metric("Annealing Tm", f"{primer['tm_c']:.2f} °C")
            metrics[1].metric("GC", f"{primer['gc_percent']:.1f}%")
            metrics[2].metric("Hairpin Tm", f"{primer['hairpin']['tm_c']:.2f} °C")
            metrics[3].metric("Homodimer Tm", f"{primer['homodimer']['tm_c']:.2f} °C")
            st.caption(
                f"Target {primer['target_coordinates_1b']} · Hairpin/homodimer/heterodimer values "
                "are Primer3 thermodynamic predictions, not experimental outcomes."
            )
            for warning in primer["warnings"]:
                st.warning(warning)

    if envelope.results.get("probes"):
        st.markdown("### TaqMan strategy only")
        for probe in envelope.results["probes"]:
            with st.container(border=True):
                st.markdown(f"#### {probe['name']}")
                st.code(probe["labelled_sequence"], language=None, wrap_lines=True)
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Probe sequence": probe["sequence"],
                                "Position": probe["coordinates_1b"],
                                "Orientation": probe["orientation"],
                                "FAM reporter dye / reporter": probe["reporter_dye"],
                                "Quencher": probe["quencher"],
                                "Tm (°C)": probe["tm_c"],
                                "GC (%)": probe["gc_percent"],
                                "Hairpin Tm (°C)": probe["hairpin"]["tm_c"],
                                "Amplicon offset (0-based)": probe["amplicon_position_0b"],
                            }
                        ]
                    ),
                    width="stretch",
                    hide_index=True,
                )
                for warning in probe["warnings"]:
                    st.warning(warning)

    for amplicon in envelope.results.get("amplicons", []):
        st.markdown(f"#### {amplicon['name']} · {amplicon['size_bp']:,} bp")
        st.caption(f"Coordinates: {amplicon['coordinates_1b']}")
        st.code(amplicon["sequence"], language=None, wrap_lines=True)


def render_primer_result_details(
    envelope: ResultEnvelope,
    document: SequenceDocument | None = None,
) -> None:
    """Render the shared validated primer result presentation."""
    _render_primer_details(envelope, document)


def _render_specificity(envelope: ResultEnvelope) -> None:
    specificity = envelope.results.get("specificity") or {}
    if not specificity:
        return
    st.markdown("### 6. Local specificity")
    st.info(specificity["target_statement"])
    st.info(specificity["background_statement"])
    sites = specificity["target_alternative_sites"] + specificity["background_sites"]
    if sites:
        st.markdown("#### Individual alternative binding sites")
        st.dataframe(pd.DataFrame(sites), width="stretch", hide_index=True)
    if specificity["unintended_products"]:
        st.markdown("#### Plausible unintended primer-pair products")
        st.dataframe(
            pd.DataFrame(specificity["unintended_products"]),
            width="stretch",
            hide_index=True,
        )
    st.caption(specificity["method_note"])


def render_primer_specificity(envelope: ResultEnvelope) -> None:
    """Render the shared local-specificity result presentation."""
    _render_specificity(envelope)


def _run_design(
    document: SequenceDocument,
    region,
    mode: str,
    settings: dict,
    backgrounds: list[SequenceDocument],
) -> None:
    total_bases = document.length + sum(item.length for item in backgrounds)
    with guarded_operation("primer_design", total_bases):
        if mode == PrimerMode.DETECTION.value:
            envelope = design_detection_primers(document, region, **settings)
        elif mode == PrimerMode.CLONING.value:
            envelope = design_cloning_primers(document, region, **settings)
        elif mode == PrimerMode.QPCR.value:
            envelope = design_qpcr_primers(document, region, **settings)
        else:
            envelope = design_sequencing_primers(document, region, **settings)
        analyze_local_specificity(envelope, document, backgrounds)
    st.session_state[RESULT_KEY] = envelope
    st.session_state[INPUT_KEY] = document


def render_design_primers_tool() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Design Primers")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_design_primers_v2142",
        on_click=_reset_tool,
    )
    st.write(
        "Design detection, cloning, qPCR/TaqMan or sequencing primers with Primer3-backed "
        "thermodynamics and optional local off-target analysis. No remote database is queried."
    )
    document = render_shared_sequence_input(
        key_prefix="primer_design_v2142",
        accepted_molecule="DNA",
    )
    valid_document = bool(
        document and document.is_valid and document.molecule_type is MoleculeType.DNA
    )
    if not valid_document:
        return
    _sync_document(document)

    with st.container(border=True):
        st.markdown("### 2. Select target region")
        coordinates = st.columns(2)
        start_1b = coordinates[0].number_input(
            "Target start (1-based)",
            min_value=1,
            max_value=document.length,
            value=1,
            key="primer_design_target_start_v2142",
        )
        end_1b = coordinates[1].number_input(
            "Target end (1-based inclusive)",
            min_value=1,
            max_value=document.length,
            value=document.length,
            key="primer_design_target_end_v2142",
        )
        st.caption(
            "Internal calculations use 0-based half-open intervals; displayed coordinates are 1-based inclusive."
        )
    backgrounds = _render_background_input()

    with st.container(border=True):
        st.markdown("### 4. Primer workflow and settings")
        mode = st.radio(
            "Primer mode",
            tuple(item.value for item in PrimerMode),
            horizontal=True,
            key="primer_design_mode_v2142",
        )
        try:
            region = validate_target_region(document, start_1b, end_1b)
        except ValueError as exc:
            st.error(str(exc))
            region = None
        settings: dict = {}
        internal_site_confirmation_required = False
        if region and mode == PrimerMode.DETECTION.value:
            default_min, default_max = adaptive_detection_range(region.length)
            minimum_amplicon = min(46, region.length)
            columns = st.columns(3)
            settings["product_min"] = columns[0].number_input(
                "Minimum amplicon (bp)",
                minimum_amplicon,
                region.length,
                default_min,
                key="primer_design_detection_min_v2142",
            )
            settings["product_max"] = columns[1].number_input(
                "Maximum amplicon (bp)",
                50,
                region.length,
                default_max,
                key="primer_design_detection_max_v2142",
            )
            settings["target_tm"] = columns[2].number_input(
                "Target primer Tm (°C)",
                50.0,
                70.0,
                60.0,
                0.5,
                key="primer_design_detection_tm_v2142",
            )
            st.caption(
                f"Adaptive default for this {region.length:,} bp target: {default_min}–{default_max} bp."
            )
        elif region and mode == PrimerMode.CLONING.value:
            enzyme_names = tuple(conventional_site_addition_names())
            columns = st.columns(2)
            forward_site_enabled = columns[0].checkbox(
                "Add a restriction site to the forward primer",
                value=False,
                key="primer_design_cloning_forward_site_enabled_v2184",
            )
            reverse_site_enabled = columns[1].checkbox(
                "Add a restriction site to the reverse primer",
                value=False,
                key="primer_design_cloning_reverse_site_enabled_v2184",
            )
            enzyme_columns = st.columns(2)
            settings["forward_enzyme"] = (
                enzyme_columns[0].selectbox(
                    "Forward restriction enzyme",
                    enzyme_names,
                    index=enzyme_names.index("EcoRI") if "EcoRI" in enzyme_names else 0,
                    key="primer_design_cloning_forward_enzyme_v2142",
                )
                if forward_site_enabled
                else None
            )
            settings["reverse_enzyme"] = (
                enzyme_columns[1].selectbox(
                    "Reverse restriction enzyme",
                    enzyme_names,
                    index=enzyme_names.index("XhoI") if "XhoI" in enzyme_names else 0,
                    key="primer_design_cloning_reverse_enzyme_v2142",
                )
                if reverse_site_enabled
                else None
            )
            additions = st.columns(2)
            settings["forward_addition"] = (
                additions[0]
                .text_input(
                    "Forward custom 5′ addition", key="primer_design_cloning_forward_addition_v2142"
                )
                .upper()
            )
            settings["reverse_addition"] = (
                additions[1]
                .text_input(
                    "Reverse custom 5′ addition", key="primer_design_cloning_reverse_addition_v2142"
                )
                .upper()
            )
            linkers = st.columns(2)
            settings["forward_linker"] = (
                linkers[0]
                .text_input("Forward linker", key="primer_design_cloning_forward_linker_v2142")
                .upper()
            )
            settings["reverse_linker"] = (
                linkers[1]
                .text_input("Reverse linker", key="primer_design_cloning_reverse_linker_v2142")
                .upper()
            )
            protective = st.columns(2)
            settings["forward_protective"] = (
                protective[0]
                .text_input(
                    "Forward protective bases (blank = suggest 6 nt)",
                    key="primer_design_cloning_forward_protective_v2142",
                )
                .upper()
                if forward_site_enabled
                else ""
            )
            settings["reverse_protective"] = (
                protective[1]
                .text_input(
                    "Reverse protective bases (blank = suggest 6 nt)",
                    key="primer_design_cloning_reverse_protective_v2142",
                )
                .upper()
                if reverse_site_enabled
                else ""
            )
            codons = st.columns(2)
            settings["start_control"] = codons[0].selectbox(
                "Start codon control",
                ("Preserve sequence", "Add ATG if absent", "Remove existing ATG"),
                key="primer_design_cloning_start_v2142",
            )
            settings["stop_control"] = codons[1].selectbox(
                "Stop codon control",
                ("Preserve sequence", "Add TAA if absent", "Remove existing stop"),
                key="primer_design_cloning_stop_v2142",
            )
            settings["preserve_reading_frame"] = st.checkbox(
                "Check reading-frame preservation",
                value=True,
                key="primer_design_cloning_frame_v2142",
            )
            selected_enzymes = bool(
                settings["forward_enzyme"] or settings["reverse_enzyme"]
            )
            if selected_enzymes:
                st.markdown("#### Terminal restriction-site pre-screen")
                try:
                    screen_rows = screen_terminal_restriction_sites(
                        document,
                        region,
                        forward_enzyme=settings["forward_enzyme"],
                        reverse_enzyme=settings["reverse_enzyme"],
                        start_control=settings["start_control"],
                        stop_control=settings["stop_control"],
                    )
                except ValueError as exc:
                    screen_rows = []
                    internal_site_confirmation_required = True
                    st.error(str(exc))
                if screen_rows:
                    st.dataframe(
                        pd.DataFrame(
                            [
                                {
                                    "Primer end": row["terminal"],
                                    "Enzyme": row["enzyme"],
                                    "Recognition site": row["recognition_site"],
                                    "Target sites": row["target_count"],
                                    "Target positions (1-based)": ", ".join(
                                        str(value)
                                        for value in row["target_positions_1b"]
                                    )
                                    or "None",
                                    "Whole-input sites": row["whole_sequence_count"],
                                    "Whole-input positions (1-based)": ", ".join(
                                        str(value)
                                        for value in row["whole_sequence_positions_1b"]
                                    )
                                    or "None",
                                    "Status": row["status"],
                                }
                                for row in screen_rows
                            ]
                        ),
                        width="stretch",
                        hide_index=True,
                    )
                    conflicts = [
                        row for row in screen_rows if int(row["target_count"]) > 0
                    ]
                    if conflicts:
                        st.warning(
                            "At least one selected enzyme cuts inside the cloning target. "
                            "Choose another enzyme or explicitly confirm continuation."
                        )
                        signature = hashlib.sha1(
                            (
                                f"{document.record_id}|{region.start_0b}|{region.end_0b}|"
                                f"{settings['forward_enzyme']}|{settings['reverse_enzyme']}|"
                                f"{settings['start_control']}|{settings['stop_control']}"
                            ).encode()
                        ).hexdigest()[:12]
                        confirmed = st.checkbox(
                            "I understand the selected enzyme(s) cut inside the target and want to continue",
                            value=False,
                            key=f"primer_design_confirm_internal_sites_{signature}_v2184",
                        )
                        settings["confirm_internal_sites"] = confirmed
                        internal_site_confirmation_required = not confirmed
                    else:
                        settings["confirm_internal_sites"] = False
                        st.success(
                            "No selected restriction-enzyme recognition site was detected inside the target."
                        )
            else:
                settings["confirm_internal_sites"] = False
                st.info(
                    "No terminal restriction site selected. Restriction sites and protective bases "
                    "will be omitted from both primers."
                )
            lengths = st.columns(3)
            settings["min_annealing_length"] = lengths[0].number_input(
                "Minimum annealing length",
                16,
                25,
                18,
                key="primer_design_cloning_min_len_v2142",
            )
            settings["max_annealing_length"] = lengths[1].number_input(
                "Maximum annealing length",
                20,
                35,
                28,
                key="primer_design_cloning_max_len_v2142",
            )
            settings["target_tm"] = lengths[2].number_input(
                "Target annealing Tm (°C)",
                50.0,
                70.0,
                60.0,
                0.5,
                key="primer_design_cloning_tm_v2142",
            )
        elif region and mode == PrimerMode.QPCR.value:
            minimum_amplicon = min(46, region.length)
            columns = st.columns(3)
            settings["product_min"] = columns[0].number_input(
                "Minimum qPCR amplicon (bp)",
                minimum_amplicon,
                region.length,
                min(100, region.length),
                key="primer_design_qpcr_min_v2142",
            )
            settings["product_max"] = columns[1].number_input(
                "Maximum qPCR amplicon (bp)",
                minimum_amplicon,
                region.length,
                min(150, region.length),
                key="primer_design_qpcr_max_v2142",
            )
            settings["target_tm"] = columns[2].number_input(
                "Target primer Tm (°C)",
                50.0,
                70.0,
                60.0,
                0.5,
                key="primer_design_qpcr_tm_v2142",
            )
            settings["taqman_strategy"] = st.checkbox(
                "TaqMan strategy only",
                value=False,
                key="primer_design_taqman_v2142",
            )
            if settings["taqman_strategy"]:
                labels = st.columns(2)
                settings["reporter_dye"] = labels[0].selectbox(
                    "Reporter dye",
                    ("FAM", "VIC", "HEX"),
                    key="primer_design_taqman_reporter_v2142",
                )
                settings["quencher"] = labels[1].selectbox(
                    "Quencher",
                    ("NFQ-MGB", "BHQ1", "TAMRA"),
                    key="primer_design_taqman_quencher_v2142",
                )
                st.caption("FAM is a reporter dye at the probe 5′ end; it is not a sequence site.")
        elif region:
            settings["workflow"] = st.radio(
                "Sequencing workflow",
                ("Sanger sequencing", "Long-read sequencing"),
                horizontal=True,
                key="primer_design_sequencing_workflow_v2142",
            )
            context = st.columns(2)
            settings["upstream_context"] = context[0].number_input(
                "Requested upstream context (bp)",
                0,
                2000,
                200,
                key="primer_design_sequencing_upstream_v2142",
            )
            settings["downstream_context"] = context[1].number_input(
                "Requested downstream context (bp)",
                0,
                2000,
                200,
                key="primer_design_sequencing_downstream_v2142",
            )
            if settings["workflow"] == "Long-read sequencing":
                settings["platform"] = st.selectbox(
                    "Platform/workflow",
                    tuple(LONG_READ_PROFILES),
                    key="primer_design_long_read_platform_v2142",
                )
                tails = st.columns(2)
                settings["forward_addition"] = (
                    tails[0]
                    .text_input(
                        "Verified forward 5′ addition (optional)",
                        key="primer_design_long_forward_addition_v2142",
                    )
                    .upper()
                )
                settings["reverse_addition"] = (
                    tails[1]
                    .text_input(
                        "Verified reverse 5′ addition (optional)",
                        key="primer_design_long_reverse_addition_v2142",
                    )
                    .upper()
                )
                st.info(LONG_READ_PROFILES[settings["platform"]]["adapter_policy"])

        if st.button(
            "Design primers and run local specificity",
            type="primary",
            width="stretch",
            disabled=region is None or internal_site_confirmation_required,
            key="run_primer_design_v2142",
        ):
            try:
                _run_design(document, region, mode, settings, backgrounds)
            except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
                st.error(str(exc))

    envelope = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not isinstance(envelope, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if envelope.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run Design Primers again to refresh results.")
        return
    for warning in envelope.warnings:
        st.warning(warning)
    _render_primer_details(envelope, result_input)
    _render_specificity(envelope)

    st.markdown("### 7. Export Output")
    branded_download_button(
        st,
        "Download primer table as CSV",
        primer_csv(envelope, result_input),
        file_name=f"{result_input.name}_primers.csv",
        mime="text/csv",
        tool="Design Primers",
        width="stretch",
        key="primer_design_csv_v2142",
    )

    st.markdown("### 8. Method and References")
    with st.expander("Evidence, design parameters and limitations", expanded=False):
        for evidence in envelope.evidence:
            st.markdown(f"- **{evidence.kind.value}:** {evidence.statement}")
            if evidence.limitations:
                st.caption(evidence.limitations)
        for reference in envelope.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
        st.warning(
            "In-silico result—experimental validation recommended. Local off-target screening "
            "does not replace a current database search or wet-lab specificity testing."
        )
