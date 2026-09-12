"""Standalone six-frame DNA-to-protein translation workspace."""

from __future__ import annotations

import html

from cloneone.ui.i18n import st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.export_branding import branded_download_button
from cloneone.services.orf_analysis import OrfSelectionHandoff, genetic_code_choices
from cloneone.services.project_results import fasta_record_text
from cloneone.services.rna_analysis import lightweight_rna_detection
from cloneone.services.sequence_io import document_from_sequence
from cloneone.services.sequence_operations import reverse_complement_iupac
from cloneone.services.translation import (
    methionine_to_stop_segments,
    six_frame_translation_csv,
    six_frame_translation_result,
)
from cloneone.ui.orf_finder import ORF_HANDOFF_KEY
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)

RESULT_KEY = "translate_result_v2139"
# Retain the legacy state key as an alias for session compatibility. It now
# stores the six-frame translation envelope, never an ORF-analysis payload.
ANALYSIS_KEY = "translate_orf_analysis_v2139"
INPUT_KEY = "translate_input_v2139"
NOTICE_KEY = "translate_notice_v2139"
FRAME_KEY = "translate_selected_frame_v2183"
HANDOFF_CONTEXT_KEY = "translate_handoff_context_v2183"


def _open_rna_expression(domain: str) -> None:
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = "cloning"
    st.session_state["workflow_tabs"] = "RNA Expression Cloning"
    st.session_state["rna_expression_domain_v130"] = domain


def _render_rna_guardrail(document: SequenceDocument | None) -> dict | None:
    if not isinstance(document, SequenceDocument) or not document.sequence:
        return None
    detection = lightweight_rna_detection(document)
    if not detection.get("is_rna_like"):
        return detection
    st.warning(
        "Functional RNA sequence or RNA-gene evidence was detected. Six-frame translation may be inspected manually, "
        "but it does not describe the biological function of rRNA, tRNA or other non-protein-coding RNA."
    )
    st.caption(
        f"RNA evidence: {detection.get('rna_class') or 'RNA'} — {detection.get('subtype') or 'unresolved'} · "
        f"{detection.get('confidence')}"
    )
    st.button(
        "Open RNA Expression Cloning",
        width="stretch",
        key="translate_open_rna_expression_v130",
        on_click=_open_rna_expression,
        args=(str(detection.get("suggested_domain") or "Prokaryotic Analysis"),),
    )
    if document.molecule_type is MoleculeType.RNA:
        st.info("RNA alphabet is converted U→T only for codon lookup; noncoding-RNA motifs do not establish a translated ORF.")
    return detection


def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("translate_", "orf_selection_"),
        exact=(
            INPUT_DOCS_KEY,
            INPUT_SOURCE_KEY,
            RESULT_KEY,
            ANALYSIS_KEY,
            INPUT_KEY,
            NOTICE_KEY,
            ORF_HANDOFF_KEY,
        ),
    )


def _selected_frame(result: ResultEnvelope) -> dict | None:
    rows = list(result.results.get("six_frames", []))
    if not rows:
        return None
    ids = [str(row.get("frame")) for row in rows]
    preferred = st.session_state.get(FRAME_KEY)
    if preferred not in ids:
        preferred = ids[0]
    selected_id = st.selectbox(
        "Select a frame for Protein Sequence Analysis or individual FASTA export",
        ids,
        index=ids.index(preferred),
        key=FRAME_KEY,
        help="This selection does not rank frames; it only chooses which translated frame to hand off.",
    )
    return next(row for row in rows if row.get("frame") == selected_id)


def _frame_dna_html(document: SequenceDocument, frame: dict) -> str:
    sequence = document.sequence.upper()
    oriented = sequence if int(frame["strand"]) == 1 else reverse_complement_iupac(sequence)
    offset = int(frame["frame_offset"])
    translated_length = int(frame["codon_count"]) * 3
    leading = oriented[:offset]
    translated = oriented[offset : offset + translated_length]
    trailing = oriented[offset + translated_length :]
    return (
        "<div style='font-family:monospace;line-height:2.0;overflow-wrap:anywhere'>"
        f"<span style='color:var(--co-muted,#667085)'>{html.escape(leading)}</span>"
        f"<mark style='background:#B7E4C7;border-radius:4px;padding:2px'>{html.escape(translated)}</mark>"
        f"<span style='color:var(--co-muted,#667085)'>{html.escape(trailing)}</span>"
        "</div>"
    )


def _protein_frame_html(sequence: str) -> str:
    """Render a selectable protein string with complete M-to-stop regions marked."""
    sequence = str(sequence or "")
    intervals = methionine_to_stop_segments(sequence)
    pieces: list[str] = []
    cursor = 0
    for start, end in intervals:
        pieces.append(html.escape(sequence[cursor:start]))
        pieces.append(
            "<mark style='background:#DDEEFF;color:#111111;border-radius:4px;"
            "padding:1px 2px'>"
            + html.escape(sequence[start:end])
            + "</mark>"
        )
        cursor = end
    pieces.append(html.escape(sequence[cursor:]))
    content = "".join(pieces) or "No complete codons in this frame."
    return (
        "<div style='font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;"
        "line-height:1.8;overflow-wrap:anywhere;white-space:pre-wrap;min-height:88px;"
        "max-height:220px;overflow-y:auto;border:1px solid rgba(49,51,63,.2);"
        "border-radius:8px;padding:10px 12px;background:#FFFFFF;color:#111111' "
        "aria-label='Translated protein sequence'>"
        + content
        + "</div>"
    )


def _render_frame_slots(result: ResultEnvelope) -> None:
    """Render six independent read-only protein sequence slots."""
    st.markdown("### 3. Six-frame protein translation")
    st.caption(
        "Each slot is the direct translation of one reading frame. ATG is represented as M, "
        "stop codons as *, and unresolved ambiguous codons as X."
    )
    for frame in result.results.get("six_frames", []):
        label = str(frame["frame"])
        sequence = str(frame.get("protein_sequence") or "")
        with st.container(border=True):
            st.markdown(f"#### Frame {label}")
            st.caption(
                f"5′→3′ translation · {int(frame.get('codon_count', 0)):,} complete codons · "
                f"{frame.get('translation_label', '')}"
            )
            st.markdown(_protein_frame_html(sequence), unsafe_allow_html=True)


def _send_to_protein_analysis(document: SequenceDocument, frame: dict) -> None:
    protein = str(frame.get("protein_sequence") or "").strip()
    if not protein.replace("*", ""):
        st.session_state[NOTICE_KEY] = (
            "error",
            "The selected frame has no translated amino-acid sequence to hand off.",
        )
        return
    protein_document = document_from_sequence(
        protein,
        name=f"{document.name}_{frame['frame']}_protein",
        molecule_type=MoleculeType.PROTEIN,
        source_method="translate_selected_frame",
    )
    protein_document.description = (
        f"Complete selected {frame['frame']} protein translation from {document.name}; "
        "* denotes a translated stop codon."
    )
    protein_document.annotations.update(
        {
            "source_frame": str(frame["frame"]),
            "coding_dna":frame.get("coding_dna",""),"genetic_code":frame.get("genetic_code",11),
            "translated_symbol_count": len(protein),
            "stop_symbol_count": protein.count("*"),
        }
    )
    set_shared_input([protein_document], source_label="Translate selected frame hand-off")
    for key in (
        "protein_analysis_result_v2180",
        "protein_analysis_input_id_v2180",
    ):
        st.session_state.pop(key, None)
    st.session_state["basic_tools_active_v2137"] = "Protein Sequence Analysis"


def _frame_protein_fasta(document: SequenceDocument, frame: dict) -> str:
    return fasta_record_text(
        str(frame.get("protein_sequence") or ""),
        record_name=f"{document.name}_{frame['frame']}_protein",
        molecule_type=MoleculeType.PROTEIN,
        description="direct six-frame translation; * denotes stop codon",
    )


def _consume_handoff() -> None:
    handoff = st.session_state.pop(ORF_HANDOFF_KEY, None)
    if not isinstance(handoff, OrfSelectionHandoff):
        return
    candidate = handoff.candidate
    selected_dna = str(candidate.get("dna_sequence") or "").strip()
    if not selected_dna:
        raise ValueError("The selected ORF does not contain a DNA sequence for translation.")
    selected_document = document_from_sequence(
        selected_dna,
        name=f"{handoff.document.name}_{candidate['candidate_id']}_selected",
        molecule_type=MoleculeType.DNA,
        topology=handoff.document.topology,
        source_method="orf_finder_selection",
    )
    selected_document.description = (
        f"Selected ORF DNA from {handoff.document.name}; source coordinates "
        f"{candidate.get('ui_start', '')}–{candidate.get('ui_end', '')}."
    )
    selected_document.annotations.update(
        {
            "parent_record_id": handoff.document.record_id,
            "parent_result_id": handoff.parent_result_id,
            "source_coordinates_1b": [candidate.get("ui_start"), candidate.get("ui_end")],
            "source_frame": candidate.get("frame"),
        }
    )
    set_shared_input([selected_document], source_label="ORF Finder selection hand-off")
    genetic_code = int(handoff.settings.genetic_code)
    for key in (RESULT_KEY, ANALYSIS_KEY, INPUT_KEY):
        st.session_state.pop(key, None)
    st.session_state["translate_genetic_code_v2139"] = genetic_code
    st.session_state["translate_genetic_code_v2183"] = genetic_code
    st.session_state[FRAME_KEY] = str(candidate.get("frame") or "+1")
    st.session_state[HANDOFF_CONTEXT_KEY] = {
        "record_id": selected_document.record_id,
        "name": selected_document.name,
        "length": selected_document.length,
        "frame": candidate.get("frame"),
        "coordinates": f"{candidate.get('ui_start')}–{candidate.get('ui_end')}",
    }
    st.session_state[NOTICE_KEY] = (
        "success",
        "The ORF Finder DNA selection was transferred. Review it, then click Translate six reading frames.",
    )


def _render_handoff_context(document: SequenceDocument | None) -> None:
    context = st.session_state.get(HANDOFF_CONTEXT_KEY)
    if (
        not isinstance(context, dict)
        or not isinstance(document, SequenceDocument)
        or context.get("record_id") != document.record_id
    ):
        return
    st.markdown("#### Transferred ORF DNA")
    metrics = st.columns(4)
    metrics[0].metric("Sequence", context.get("name", document.name))
    metrics[1].metric("Length", f"{int(context.get('length', document.length)):,} nt")
    # Keep provenance compact and consistent with the ORF Finder vocabulary;
    # this is context only, not an ORF result table or ranking surface.
    metrics[2].metric("Source frame", context.get("frame", ""))
    metrics[3].metric("Source coordinates", context.get("coordinates", ""))
    st.code(document.sequence, language=None, wrap_lines=True)
    st.caption("No translation has been run. Review this DNA and use the Translate button below.")


def render_translate_tool() -> None:
    try:
        _consume_handoff()
    except Exception as exc:  # noqa: BLE001 - user-facing input validation.
        st.error(str(exc))
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Translate")
    reset.button("Reset tool", width="stretch", key="reset_translate_v2140", on_click=_reset_tool)
    st.write(
        "Translate a nucleotide sequence directly in all six reading frames. Upload FASTA, paste DNA, "
        "or send a selected ORF from ORF Finder; no ORF ranking or protein report is performed here."
    )
    notice = st.session_state.pop(NOTICE_KEY, None)
    if notice:
        (st.success if notice[0] == "success" else st.error)(notice[1])

    document = render_shared_sequence_input(
        key_prefix="translate_v2139",
        accepted_molecule=("DNA", "RNA"),
    )
    _render_handoff_context(document)
    _render_rna_guardrail(document)
    with st.container(border=True):
        st.markdown("### 2. Translation settings")
        choices = genetic_code_choices()
        code_ids = tuple(choices)
        default_code = int(st.session_state.get("translate_genetic_code_v2139", 11))
        if default_code not in code_ids:
            default_code = code_ids[0]
        genetic_code = st.selectbox(
            "NCBI genetic code",
            code_ids,
            index=code_ids.index(default_code),
            format_func=lambda table_id: choices[table_id],
            key="translate_genetic_code_v2183",
        )

    valid_input = bool(
        document and document.is_valid and document.molecule_type in {MoleculeType.DNA,MoleculeType.RNA}
    )
    if st.button(
        "Translate six reading frames",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="run_translate_v2183",
    ):
        try:
            with guarded_operation("translation", document.length):
                result = six_frame_translation_result(document, genetic_code=int(genetic_code))
            st.session_state[RESULT_KEY] = result
            st.session_state[ANALYSIS_KEY] = result
            st.session_state[INPUT_KEY] = document
            context = st.session_state.get(HANDOFF_CONTEXT_KEY)
            if not isinstance(context, dict) or context.get("record_id") != document.record_id:
                st.session_state.pop(HANDOFF_CONTEXT_KEY, None)
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    result = st.session_state.get(RESULT_KEY)
    result_input = st.session_state.get(INPUT_KEY)
    if not isinstance(result, ResultEnvelope) or not isinstance(result_input, SequenceDocument):
        return
    if document is None or result.input_ids != [document.record_id]:
        st.warning("The loaded input changed. Run Translate again to refresh the results.")
        return

    for warning in result.warnings:
        st.warning(warning)
    _render_frame_slots(result)
    selected = _selected_frame(result)

    if selected is not None:
        st.markdown("### 4. Selected frame")
        st.caption(
            f"Frame {selected['frame']} is selected for optional Protein Sequence Analysis or individual FASTA export."
        )
        if st.checkbox(
            "View source DNA highlighted for the selected frame",
            key="translate_show_selected_dna_v2183",
        ):
            st.markdown(_frame_dna_html(result_input, selected), unsafe_allow_html=True)
            st.caption("Grey: bases outside the frame · Green: bases translated in the selected frame")
        st.button(
            "Proceed to Protein Sequence Analysis",
            type="primary",
            width="stretch",
            key="translate_send_protein_analysis_v2183",
            on_click=_send_to_protein_analysis,
            args=(result_input, selected),
        )

    st.markdown("### 5. Export Output")
    export_columns = st.columns(2)
    branded_download_button(
        export_columns[0],
        "Download all six-frame protein sequences as CSV",
        data=six_frame_translation_csv(result_input, result),
        file_name=f"{result_input.name}_all_six_frames.csv",
        mime="text/csv",
        tool="Translate",
        width="stretch",
        key="translate_all_six_frame_protein_csv_v2184",
    )
    branded_download_button(
        export_columns[1],
        "Download selected frame protein as FASTA",
        data=_frame_protein_fasta(result_input, selected) if selected else "",
        file_name=(
            f"{result_input.name}_{selected['frame']}_protein.faa" if selected else "selected_frame.faa"
        ),
        mime="text/plain",
        tool="Translate",
        width="stretch",
        disabled=selected is None,
        key="translate_selected_frame_protein_fasta_v2183",
    )

    st.markdown("### 6. Method and References")
    with st.expander("Translation method and limitations", expanded=False):
        st.markdown(
            "The supplied DNA is translated directly in the six standard reading frames using the "
            "selected NCBI genetic-code table. This view does not rank ORFs, infer expression, or "
            "calculate protein physicochemical reports. Use Protein Sequence Analysis separately for a selected "
            "protein sequence."
        )
        for evidence in result.evidence:
            st.markdown(f"- **{evidence.kind.value}:** {evidence.statement}")
        for reference in result.references:
            st.markdown(f"- [{reference.title}]({reference.url})")
