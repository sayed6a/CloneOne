"""Simple public interfaces for CloneOne's eukaryotic analysis tools."""

from __future__ import annotations

from typing import Any

import pandas as pd
from cloneone.ui.i18n import st

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.eukaryotic_analysis import (
    ANNOTATED_PROTEIN_INPUT_TYPE,
    ANNOTATION_UPLOAD_EXTENSIONS,
    EUKARYOTIC_EXPRESSION_MODES,
    EUKARYOTIC_HOST_PROFILES,
    EUKARYOTIC_INPUT_TYPES,
    TRANSCRIPT_ALIGNMENT_INPUT_TYPE,
    analyze_protein_targeting,
    candidate_by_id,
    document_with_annotation_text,
    eukaryotic_cassette_csv,
    eukaryotic_sequence_csv,
    final_peptide_products,
    gene_model_png,
    inspect_eukaryotic_sequence,
    joined_exon_fasta,
    peptide_products_fasta,
    protein_fasta,
    protein_targeting_csv,
    translate_eukaryotic_candidate,
    ucsc_browser_url,
    validate_eukaryotic_cassette,
)
from cloneone.services.export_branding import branded_download_button, safe_export_stem
from cloneone.services.sequence_io import parse_uploaded_sequences
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
    set_shared_input,
)
from cloneone.ui.upload_controls import limited_file_uploader

from cloneone.services.analysis_identity import fingerprint, invalidate_changed

GENETIC_CODE_OPTIONS = {
    "Standard nuclear code (NCBI table 1)": 1,
    "Vertebrate mitochondrial code (NCBI table 2)": 2,
    "Yeast mitochondrial code (NCBI table 3)": 3,
    "Mold/protozoan mitochondrial code (NCBI table 4)": 4,
    "Invertebrate mitochondrial code (NCBI table 5)": 5,
    "Alternative yeast nuclear code (NCBI table 12)": 12,
}

SEQUENCE_RESULT_KEY = "eukaryotic_sequence_result_v2190"
SEQUENCE_RESULT_CONTEXT_KEY = "eukaryotic_sequence_context_v2190"
TRANSLATED_PROTEIN_KEY = "eukaryotic_sequence_protein_v2190"
TRANSLATED_CANDIDATE_KEY = "eukaryotic_sequence_translated_candidate_v2190"

TARGETING_RESULT_KEY = "protein_targeting_result_v2190"
TARGETING_CONTEXT_KEY = "protein_targeting_context_v2190"

CASSETTE_RESULT_KEY = "eukaryotic_cassette_result_v2190"
CASSETTE_CONTEXT_KEY = "eukaryotic_cassette_context_v2190"


def _reset(prefix: str, *exact: str) -> None:
    clear_keys(
        st.session_state,
        prefixes=(prefix,),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, *exact),
    )


def _tool_header(title: str, description: str, *, reset_key: str, callback: Any) -> None:
    heading, action = st.columns([4.8, 1.2], vertical_alignment="center")
    heading.subheader(title)
    action.button("Reset tool", width="stretch", key=reset_key, on_click=callback)
    st.write(description)


def _host_profile_select(key: str) -> str:
    host_profile = st.selectbox(
        "Eukaryotic host profile",
        tuple(EUKARYOTIC_HOST_PROFILES),
        key=key,
        help=(
            "The profile records the intended biological context and changes applicable vector checks. "
            "It does not supply a biological sequence or turn a motif into verified evidence."
        ),
    )
    st.caption(EUKARYOTIC_HOST_PROFILES[host_profile]["description"])
    return host_profile


def _references(envelope: ResultEnvelope, text: str) -> None:
    with st.expander("Evidence, limitations and references", expanded=False):
        st.markdown(text)
        for warning in envelope.warnings:
            st.markdown(f"- {warning}")
        for reference in envelope.references:
            st.markdown(f"- [{reference.citation or reference.title}]({reference.url})")


def _send_protein(protein: SequenceDocument, target: str) -> None:
    set_shared_input([protein], source_label="Eukaryotic CDS translation hand-off")
    st.session_state["basic_tools_domain_v2190"] = "Eukaryotic Analysis"
    st.session_state["basic_tools_active_v2137"] = target


def _send_vector(document: SequenceDocument, target: str) -> None:
    set_shared_input([document], source_label="Eukaryotic cassette validation hand-off")
    st.session_state["basic_tools_domain_v2190"] = "Eukaryotic Analysis"
    st.session_state["basic_tools_active_v2137"] = target


def _sequence_reset() -> None:
    _reset(
        "eukaryotic_sequence_",
        SEQUENCE_RESULT_KEY,
        SEQUENCE_RESULT_CONTEXT_KEY,
        TRANSLATED_PROTEIN_KEY,
        TRANSLATED_CANDIDATE_KEY,
    )


def _candidate_table(candidates: list[dict[str, Any]]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Candidate": item.get("label"),
                "Class": item.get("candidate_class"),
                "Coordinates (1-based)": f"{item.get('ui_start')}–{item.get('ui_end')}",
                "Coordinate scope": item.get("coordinate_scope"),
                "Strand": "+" if item.get("strand") == 1 else "−",
                "Exons": len(item.get("exons") or []),
                "Introns": len(item.get("introns") or []),
                "Length (nt)": item.get("length_nt"),
                "ATG start": item.get("complete_start"),
                "Terminal stop": item.get("complete_stop"),
                "Length divisible by 3": item.get("in_frame_length"),
                "Kozak core": item.get("kozak_class"),
                "Context": item.get("kozak_context"),
                "Kozak scope": item.get("kozak_scope"),
                "Evidence": item.get("evidence"),
            }
            for item in candidates
        ]
    )


def _architecture_table(models: list[dict[str, Any]]) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for model in models:
        for exon in model.get("exons", []):
            rows.append(
                {
                    "Model": model.get("label"),
                    "Class": model.get("model_class"),
                    "Component": "Exon",
                    "Number": exon.get("ordinal"),
                    "Coordinates (1-based)": f"{exon.get('ui_start')}–{exon.get('ui_end')}",
                    "Strand": "+" if exon.get("strand") == 1 else "−",
                    "Length (nt)": exon.get("length_nt"),
                    "Region": exon.get("region_class"),
                    "Phase": exon.get("phase"),
                    "Junction": "",
                    "Evidence": exon.get("evidence"),
                }
            )
        for intron in model.get("introns", []):
            rows.append(
                {
                    "Model": model.get("label"),
                    "Class": model.get("model_class"),
                    "Component": "Intron",
                    "Number": intron.get("ordinal"),
                    "Coordinates (1-based)": (f"{intron.get('ui_start')}–{intron.get('ui_end')}"),
                    "Strand": "+" if intron.get("strand") == 1 else "−",
                    "Length (nt)": intron.get("length_nt"),
                    "Region": "Intron",
                    "Phase": intron.get("phase"),
                    "Junction": (
                        f"{intron.get('donor', '')}-{intron.get('acceptor', '')} · "
                        f"{intron.get('splice_class', '')}"
                    ),
                    "Evidence": intron.get("evidence"),
                }
            )
    return pd.DataFrame(rows)


def _processing_table(rows: list[dict[str, Any]]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Feature": item.get("feature"),
                "Type": item.get("category"),
                "Coordinates (1-based)": (
                    f"{item.get('ui_start')}–{item.get('ui_end')} {item.get('coordinate_unit')}"
                ),
                "Imported detail": item.get("details"),
                "Sequence impact": item.get("impact"),
                "Evidence": item.get("evidence"),
            }
            for item in rows
        ]
    )


def _peptide_product_table(products: list[dict[str, Any]]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Peptide/product": item.get("name"),
                "Type": item.get("product_type"),
                "Coordinates (1-based)": (
                    f"{item.get('ui_start')}–{item.get('ui_end')} {item.get('coordinate_unit')}"
                ),
                "Length (aa)": item.get("length_aa"),
                "Interpretation": item.get("impact"),
                "Evidence": item.get("evidence"),
            }
            for item in products
        ]
    )


def render_eukaryotic_sequence_tool() -> None:
    """Render transcript/CDS inspection with an explicit translation action."""
    _tool_header(
        "Eukaryotic CDS & Transcript Analysis",
        "Inspect raw or annotated eukaryotic genomic DNA, joined exon models, transcripts, "
        "CDSs and GenPept protein annotations. Imported evidence and bounded predictions remain "
        "separate, and translation always requires a selected model and a manual click.",
        reset_key="eukaryotic_sequence_reset_v2190",
        callback=_sequence_reset,
    )

    with st.container(border=True):
        st.markdown("### 1. Eukaryotic context")
        columns = st.columns(3)
        with columns[0]:
            host_profile = _host_profile_select("eukaryotic_sequence_host_v2190")
        input_type = columns[1].selectbox(
            "Input interpretation",
            EUKARYOTIC_INPUT_TYPES,
            key="eukaryotic_sequence_input_type_v2190",
            help="Choose genomic DNA only when the uploaded annotation and intended interpretation are known.",
        )
        genetic_code_label = columns[2].selectbox(
            "Genetic code",
            tuple(GENETIC_CODE_OPTIONS),
            key="eukaryotic_sequence_code_v2190",
        )
        genetic_code = GENETIC_CODE_OPTIONS[genetic_code_label]
        if input_type == "Unannotated genomic DNA":
            st.info(
                "CloneOne will nominate a bounded list of ORF-compatible GT-AG splice models on "
                "both strands. These are heuristic exon/intron candidates—not confirmed genes or "
                "isoforms—and require transcript/protein evidence before experimental use."
            )
        elif input_type == ANNOTATED_PROTEIN_INPUT_TYPE:
            st.info(
                "GenPept protein coordinates can define processing/PTM features and mature peptide "
                "products, but cannot reconstruct genomic introns without a nucleotide annotation."
            )

    document = render_shared_sequence_input(
        key_prefix="eukaryotic_sequence_input_v2190",
        accepted_molecule=("DNA", "RNA", "protein"),
        default_category="insert",
        section_title="2. Sequence input",
    )
    transcript_document: SequenceDocument | None = None
    annotation_upload = None
    if input_type == TRANSCRIPT_ALIGNMENT_INPUT_TYPE:
        with st.container(border=True):
            st.markdown("### 2a. Transcript/cDNA evidence")
            transcript_upload = limited_file_uploader(
                "Upload transcript or cDNA",
                role="insert",
                slot="eukaryotic_transcript_upload_v2192",
                key="eukaryotic_transcript_upload_v2192",
                type=["fasta", "fa", "fna", "ffn", "gb", "gbk", "txt", "seq"],
                help="Processed in memory and never sent to UCSC.",
            )
            if transcript_upload is not None:
                try:
                    loaded = parse_uploaded_sequences(
                        transcript_upload, source_method="transcript evidence upload"
                    )
                    if loaded:
                        selected_transcript=st.selectbox("Transcript record",range(len(loaded)),format_func=lambda i:loaded[i].name,key="euk_transcript_record")
                        transcript_document=loaded[selected_transcript]
                        transcript_document.record_id="transcript:"+fingerprint(transcript_document.sequence,transcript_document.features)[:16]
                    else: transcript_document=None
                    if transcript_document:
                        from cloneone.ui.sequence_input import render_input_identity, render_input_summary
                        transcript_document=render_input_identity(transcript_document,key_prefix='euk_transcript_metadata')
                        render_input_summary(transcript_document)
                except Exception as exc:  # noqa: BLE001
                    st.error(str(exc))
    elif input_type == "Annotated genomic DNA":
        with st.container(border=True):
            st.markdown("### 2a. Optional exon/transcript annotation")
            annotation_seqid=st.text_input("Annotation contig identifier (required for multiple contigs / genePred)",key="euk_annotation_seqid")
            annotation_upload = limited_file_uploader(
                "Upload GFF3, GTF or BED12 annotation",
                role="insert",
                slot="eukaryotic_annotation_upload_v2192",
                key="eukaryotic_annotation_upload_v2192",
                type=list(ANNOTATION_UPLOAD_EXTENSIONS),
            )
            if annotation_upload is not None and isinstance(document, SequenceDocument):
                try:
                    document = document_with_annotation_text(
                        document,
                        annotation_upload.getvalue().decode("utf-8", errors="replace"),
                        filename=str(annotation_upload.name),seqid=annotation_seqid,
                    )
                except Exception as exc:  # noqa: BLE001
                    st.error(str(exc))
    valid_input = (
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type in {MoleculeType.DNA, MoleculeType.RNA, MoleculeType.PROTEIN}
    )
    if input_type == TRANSCRIPT_ALIGNMENT_INPUT_TYPE:
        valid_input = valid_input and transcript_document is not None
    effective_input_type = (
        ANNOTATED_PROTEIN_INPUT_TYPE
        if isinstance(document, SequenceDocument) and document.molecule_type is MoleculeType.PROTEIN
        else input_type
    )
    if (
        isinstance(document, SequenceDocument)
        and document.molecule_type is MoleculeType.PROTEIN
        and input_type != ANNOTATED_PROTEIN_INPUT_TYPE
    ):
        st.info(
            "Protein input detected. CloneOne will use the annotated protein/GenPept "
            "interpretation for this run."
        )
    context = (
        fingerprint(document) if isinstance(document, SequenceDocument) else "",
        effective_input_type,
        host_profile,
        genetic_code,
        transcript_document.record_id if transcript_document else "",
        str(getattr(annotation_upload, "name", "")),
    )
    invalidate_changed(st.session_state,'euk_analysis_signature',fingerprint(context),
        exact=(SEQUENCE_RESULT_KEY,SEQUENCE_RESULT_CONTEXT_KEY,TRANSLATED_PROTEIN_KEY,TRANSLATED_CANDIDATE_KEY))
    if st.button(
        "Analyze eukaryotic sequence",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="eukaryotic_sequence_run_v2190",
    ):
        try:
            assert document is not None
            with guarded_operation("eukaryotic_sequence", document.length):
                envelope = inspect_eukaryotic_sequence(
                    document,
                    input_type=effective_input_type,
                    host_profile=host_profile,
                    genetic_code=genetic_code,
                    transcript_document=transcript_document,
                )
            st.session_state[SEQUENCE_RESULT_KEY] = envelope
            st.session_state[SEQUENCE_RESULT_CONTEXT_KEY] = context
            st.session_state.pop(TRANSLATED_PROTEIN_KEY, None)
            st.session_state.pop(TRANSLATED_CANDIDATE_KEY, None)
        except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
            st.error(str(exc))

    envelope = st.session_state.get(SEQUENCE_RESULT_KEY)
    if not isinstance(envelope, ResultEnvelope):
        return
    if context != st.session_state.get(SEQUENCE_RESULT_CONTEXT_KEY):
        st.warning(
            "The input or analysis context changed. Run the analysis again to refresh the results."
        )
        return

    st.markdown("### 3. Analysis results")
    summary = envelope.results["summary"]
    metrics = st.columns(4)
    metrics[0].metric(
        "Length",
        f"{summary['sequence_length']:,} {summary['length_unit']}",
    )
    metrics[1].metric("Splice models", summary["splice_model_count"])
    metrics[2].metric("Exons", summary["exon_count"])
    metrics[3].metric("Introns", summary["intron_count"])
    st.caption(
        f"Imported features: {summary['annotation_count']} · "
        f"CDS/ORF candidates: {summary['cds_candidate_count']} · "
        f"Processing/PTM annotations: {summary['processing_annotation_count']} · "
        f"Poly(A) motifs: {summary['polyadenylation_motif_count']}"
    )
    for warning in envelope.warnings:
        st.warning(warning)

    annotations = envelope.results.get("annotations", [])
    if annotations:
        with st.expander("Coordinate-assigned imported annotations", expanded=True):
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "Feature": item["feature"],
                            "Type": item["type"],
                            "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                            "Strand": item.get("strand"),
                            "Evidence": item["evidence"],
                        }
                        for item in annotations
                    ]
                ),
                width="stretch",
                hide_index=True,
            )
    splice_models = envelope.results.get("splice_models", [])
    if splice_models:
        st.markdown("#### Exon and intron models")
        st.caption(
            "Each row belongs to one transcript/CDS model. Imported models and raw-sequence "
            "hypotheses are identified separately in the Evidence column."
        )
        overview = pd.DataFrame(
            [
                {
                    "Model": model.get("label"),
                    "Class": model.get("model_class"),
                    "Strand": "+" if model.get("strand") == 1 else "−",
                    "Exons": len(model.get("exons") or []),
                    "Introns": len(model.get("introns") or []),
                    "Joined length (nt)": model.get("joined_length_nt"),
                    "Heuristic rank score (not probability)": model.get("heuristic_score"),
                    "Evidence": model.get("evidence"),
                }
                for model in splice_models
            ]
        )
        st.dataframe(overview, width="stretch", hide_index=True)
        with st.expander("Complete exon and intron coordinate list", expanded=True):
            st.dataframe(
                _architecture_table(splice_models),
                width="stretch",
                hide_index=True,
            )
        st.markdown("#### Whole-locus gene model")
        model_png = gene_model_png(
            splice_models, sequence_length=document.length, title=f"{document.name} gene models"
        )
        st.image(model_png, width="stretch")
        isoforms = envelope.results.get("isoform_comparison", [])
        if isoforms:
            st.markdown("#### Isoform comparison")
            st.dataframe(pd.DataFrame(isoforms), width="stretch", hide_index=True)
    candidates = envelope.results.get("cds_candidates", [])
    if candidates:
        st.markdown("#### Joined CDS/ORF candidates")
        st.dataframe(_candidate_table(candidates), width="stretch", hide_index=True)

    processing_annotations = envelope.results.get("processing_annotations", [])
    if processing_annotations:
        st.markdown("#### Imported protein processing and PTM annotations")
        st.caption(
            "Cleavage/product boundaries can change the mature peptide. Residue modifications, "
            "glycans and bonds change chemical state or connectivity but not the primary "
            "amino-acid string."
        )
        st.dataframe(
            _processing_table(processing_annotations),
            width="stretch",
            hide_index=True,
        )

    source_products = envelope.results.get("final_peptide_products", [])
    if source_products:
        st.markdown("#### Imported protein and final peptide/product list")
        st.dataframe(
            _peptide_product_table(source_products),
            width="stretch",
            hide_index=True,
        )
        product_labels = {
            item["product_id"]: f"{item['name']} · {item['length_aa']} aa"
            for item in source_products
        }
        product_id = st.selectbox(
            "View imported peptide/product sequence",
            tuple(product_labels),
            format_func=lambda value: product_labels[value],
            key="eukaryotic_sequence_imported_product_v2191",
        )
        product = next(item for item in source_products if item["product_id"] == product_id)
        st.code(product["sequence"], language=None, wrap_lines=True)
    motifs = envelope.results.get("polyadenylation_candidates", [])
    if motifs:
        with st.expander("Polyadenylation motif candidates", expanded=False):
            st.caption("These are exact short-motif matches, not confirmed RNA-processing sites.")
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "Motif": item["motif"],
                            "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                            "Strand": "+" if item["strand"] == 1 else "−",
                            "Evidence": item["evidence"],
                        }
                        for item in motifs
                    ]
                ),
                width="stretch",
                hide_index=True,
            )

    selected: dict[str, Any] | None = None
    generated_products: list[dict[str, Any]] = []
    if candidates and document.molecule_type is not MoleculeType.PROTEIN:
        st.markdown("### 4. Translate selected CDS")
        labels = {
            item["candidate_id"]: (
                f"{item['label']} · {item['ui_start']}–{item['ui_end']} · {item['length_nt']} nt"
            )
            for item in candidates
        }
        selected_id = st.selectbox(
            "CDS candidate",
            tuple(labels),
            format_func=lambda value: labels[value],
            key="eukaryotic_sequence_candidate_v2190",
        )
        selected = candidate_by_id(envelope, selected_id)
        selected_exons = list(selected.get("exons") or [])
        selected_introns = list(selected.get("introns") or [])
        if selected_exons:
            st.markdown("#### Selected exon/intron architecture")
            selected_model = {
                "label": selected.get("label"),
                "model_class": selected.get("candidate_class"),
                "exons": selected_exons,
                "introns": selected_introns,
            }
            st.dataframe(
                _architecture_table([selected_model]),
                width="stretch",
                hide_index=True,
            )
        st.markdown(
            "#### Joined exon CDS sequence"
            if len(selected_exons) > 1
            else "#### Selected CDS DNA sequence"
        )
        st.caption(
            f"{selected['label']} · {selected['ui_start']}–{selected['ui_end']} · "
            f"{selected.get('coordinate_scope', 'input coordinates')} · shown 5′ to 3′ in the "
            "selected coding orientation"
        )
        selected_sequence = str(selected.get("sequence") or "")
        wrapped_dna = "\n".join(
            selected_sequence[index : index + 80] for index in range(0, len(selected_sequence), 80)
        )
        st.code(wrapped_dna, language=None, wrap_lines=True)
        if len(selected_exons) > 1:
            st.caption(
                f"{len(selected_exons)} exon segments were joined in model order; "
                f"{len(selected_introns)} intervening region(s) were excluded."
            )
        st.caption("Translation begins only after the button is clicked.")
        if st.button(
            "Translate selected joined CDS"
            if len(selected_exons) > 1
            else "Translate selected CDS",
            type="primary",
            width="stretch",
            key="eukaryotic_sequence_translate_v2190",
        ):
            try:
                assert document is not None
                protein = translate_eukaryotic_candidate(
                    document,
                    selected,
                    genetic_code=None if selected.get("translation_table") else genetic_code,
                )
                st.session_state[TRANSLATED_PROTEIN_KEY] = protein
                st.session_state[TRANSLATED_CANDIDATE_KEY] = selected_id
            except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
                st.error(str(exc))

        protein = st.session_state.get(TRANSLATED_PROTEIN_KEY)
        translated_id = st.session_state.get(TRANSLATED_CANDIDATE_KEY)
        if isinstance(protein, SequenceDocument) and translated_id == selected_id:
            st.markdown("#### Generated protein sequence")
            st.caption(f"{protein.name} · {protein.length:,} amino-acid symbols · *=stop")
            st.code(protein.sequence, language=None, wrap_lines=True)
            generated_products = final_peptide_products(
                document,
                translated_protein=protein,
                candidate=selected,
                genetic_code=genetic_code,
            )
            st.markdown("#### Final peptide/product list")
            st.dataframe(
                _peptide_product_table(generated_products),
                width="stretch",
                hide_index=True,
            )
            if len(generated_products) > 1:
                generated_labels = {
                    item["product_id"]: f"{item['name']} · {item['length_aa']} aa"
                    for item in generated_products
                }
                generated_id = st.selectbox(
                    "View final peptide/product sequence",
                    tuple(generated_labels),
                    format_func=lambda value: generated_labels[value],
                    key="eukaryotic_sequence_generated_product_v2191",
                )
                generated_product = next(
                    item for item in generated_products if item["product_id"] == generated_id
                )
                st.code(generated_product["sequence"], language=None, wrap_lines=True)
            handoffs = st.columns(2)
            handoffs[0].button(
                "Proceed to Protein Sequence Analysis",
                width="stretch",
                key="eukaryotic_sequence_to_protein_v2190",
                on_click=_send_protein,
                args=(protein, "Protein Sequence Analysis"),
            )
            handoffs[1].button(
                "Proceed to Protein Targeting & Secretion Analysis",
                width="stretch",
                key="eukaryotic_sequence_to_targeting_v2190",
                on_click=_send_protein,
                args=(protein, "Protein Targeting & Secretion Analysis"),
            )
    elif document.molecule_type is not MoleculeType.PROTEIN:
        st.markdown("### 4. Translate selected CDS")
        st.info(
            "Translation is unavailable because no user-declared, imported or bounded "
            "raw-sequence CDS model is available in this analysis."
        )
    else:
        st.markdown("### 4. Translation")
        st.info(
            "The selected .gp/protein record is already translated. CloneOne therefore reports "
            "its imported processing/PTM features and peptide products without translating it again."
        )

    st.markdown("### 5. Export Output")
    output_stem = safe_export_stem(summary["sequence_name"], fallback="eukaryotic_sequence")
    translated = st.session_state.get(TRANSLATED_PROTEIN_KEY)
    translated_id = st.session_state.get(TRANSLATED_CANDIDATE_KEY)
    export_columns = st.columns(4)
    branded_download_button(
        export_columns[0],
        "Download sequence analysis as CSV",
        eukaryotic_sequence_csv(envelope),
        file_name=f"{output_stem}_eukaryotic_analysis.csv",
        mime="text/csv",
        tool="Eukaryotic CDS & Transcript Analysis",
        width="stretch",
        key="eukaryotic_sequence_csv_v2190",
    )
    joined_available = selected is not None and len(selected.get("exons") or []) > 1
    if joined_available:
        branded_download_button(
            export_columns[1],
            "Download joined exon sequence as FASTA",
            joined_exon_fasta(document, selected),
            file_name=f"{output_stem}_joined_exons.fna",
            mime="text/x-fasta",
            tool="Eukaryotic CDS & Transcript Analysis",
            width="stretch",
            key="eukaryotic_sequence_joined_fasta_v2191",
        )
    else:
        export_columns[1].caption(
            "Joined-exon FASTA appears only when the selected model contains multiple exons."
        )
    if isinstance(translated, SequenceDocument) and translated_id:
        branded_download_button(
            export_columns[2],
            "Download generated protein as FASTA",
            protein_fasta(translated),
            file_name=f"{safe_export_stem(translated.name, fallback='translated_protein')}.faa",
            mime="text/x-fasta",
            tool="Eukaryotic CDS & Transcript Analysis",
            width="stretch",
            key="eukaryotic_sequence_fasta_v2190",
        )
    else:
        extracted_products = [
            item for item in source_products if item.get("product_id") != "imported-protein"
        ]
        if extracted_products:
            branded_download_button(
                export_columns[2],
                "Download annotated peptide products as FASTA",
                peptide_products_fasta(extracted_products),
                file_name=f"{output_stem}_annotated_peptides.faa",
                mime="text/x-fasta",
                tool="Eukaryotic CDS & Transcript Analysis",
                width="stretch",
                key="eukaryotic_sequence_products_fasta_v2191",
            )
        else:
            export_columns[2].caption(
                "Protein FASTA appears only after manual translation or extraction of an "
                "annotated mature peptide product."
            )
    if splice_models:
        branded_download_button(
            export_columns[3],
            "Download gene model as PNG",
            gene_model_png(
                splice_models, sequence_length=document.length, title=f"{document.name} gene models"
            ),
            file_name=f"{output_stem}_gene_models.png",
            mime="image/png",
            tool="Eukaryotic CDS & Transcript Analysis",
            width="stretch",
            key="eukaryotic_sequence_model_png_v2192",
        )
    else:
        export_columns[3].caption("Gene-model PNG appears only when exon models are available.")

    with st.expander("Optional UCSC Genome Browser context", expanded=False):
        st.caption(
            "This creates a coordinate-only link; no sequence or annotation is uploaded to UCSC."
        )
        ucsc_columns = st.columns(4)
        assembly = ucsc_columns[0].text_input("Assembly", value="hg38", key="euk_ucsc_db_v2192")
        chromosome = ucsc_columns[1].text_input(
            "Chromosome/accession", value="chr1", key="euk_ucsc_chrom_v2192"
        )
        locus_start = ucsc_columns[2].number_input(
            "Start (1-based)", min_value=1, value=1, key="euk_ucsc_start_v2192"
        )
        locus_end = ucsc_columns[3].number_input(
            "End (1-based)", min_value=1, value=max(1, document.length), key="euk_ucsc_end_v2192"
        )
        try:
            st.link_button(
                "Open coordinates in UCSC Genome Browser",
                ucsc_browser_url(
                    assembly=assembly,
                    chromosome=chromosome,
                    start=int(locus_start),
                    end=int(locus_end),
                ),
                width="stretch",
            )
        except ValueError as exc:
            st.warning(str(exc))

    if len(generated_products) > 1:
        branded_download_button(
            st,
            "Download all generated peptide products as FASTA",
            peptide_products_fasta(generated_products),
            file_name=f"{output_stem}_generated_peptide_products.faa",
            mime="text/x-fasta",
            tool="Eukaryotic CDS & Transcript Analysis",
            width="stretch",
            key="eukaryotic_sequence_all_products_fasta_v2191",
        )

    st.markdown("### 6. Method and References")
    _references(
        envelope,
        "Imported exon/CDS locations are joined in annotated biological order. Raw FASTA models "
        "use a bounded canonical splice-site/ORF heuristic and remain hypotheses; robust genome "
        "annotation normally uses species models plus transcript/protein evidence. Imported "
        "processing features can define mature peptide boundaries, whereas residue PTMs and bonds "
        "do not rewrite the primary amino-acid sequence.",
    )


def _targeting_reset() -> None:
    _reset("protein_targeting_", TARGETING_RESULT_KEY, TARGETING_CONTEXT_KEY)


def render_protein_targeting_tool() -> None:
    """Render the transparent eukaryotic targeting-motif screen."""
    _tool_header(
        "Protein Targeting & Secretion Analysis",
        "Screen a protein for transparent targeting and processing motifs. Results are candidates for review, not model-based localization or experimental evidence.",
        reset_key="protein_targeting_reset_v2190",
        callback=_targeting_reset,
    )
    with st.container(border=True):
        st.markdown("### 1. Host context")
        host_profile = _host_profile_select("protein_targeting_host_v2190")
    document = render_shared_sequence_input(
        key_prefix="protein_targeting_input_v2190",
        accepted_molecule="protein",
        default_category="insert",
        section_title="2. Protein sequence input",
    )
    valid_input = (
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type is MoleculeType.PROTEIN
    )
    context = (
        document.record_id if isinstance(document, SequenceDocument) else "",
        host_profile,
    )
    if st.button(
        "Analyze targeting and secretion motifs",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="protein_targeting_run_v2190",
    ):
        try:
            assert document is not None
            with guarded_operation("protein_targeting", document.length):
                envelope = analyze_protein_targeting(document, host_profile=host_profile)
            st.session_state[TARGETING_RESULT_KEY] = envelope
            st.session_state[TARGETING_CONTEXT_KEY] = context
        except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
            st.error(str(exc))

    envelope = st.session_state.get(TARGETING_RESULT_KEY)
    if not isinstance(envelope, ResultEnvelope):
        return
    if context != st.session_state.get(TARGETING_CONTEXT_KEY):
        st.warning(
            "The protein or host context changed. Run the analysis again to refresh the results."
        )
        return

    st.markdown("### 3. Analysis results")
    summary = envelope.results["summary"]
    metrics = st.columns(3)
    metrics[0].metric("Protein length", f"{summary['protein_length_aa']:,} aa")
    metrics[1].metric("Motif/region findings", summary["finding_count"])
    metrics[2].metric("Host profile", summary["host_profile"])
    findings = envelope.results.get("findings", [])
    if findings:
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "Finding": item["type"],
                        "Motif/region": item["label"],
                        "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                        "Interpretation": item["interpretation"],
                        "Evidence": item["evidence"],
                    }
                    for item in findings
                ]
            ),
            width="stretch",
            hide_index=True,
        )
    else:
        st.info("No motif represented by the current transparent screen was detected.")
    for warning in envelope.warnings:
        st.warning(warning)

    if isinstance(document, SequenceDocument):
        st.markdown("### 4. Continue with this protein")
        st.button(
            "Proceed to Protein Sequence Analysis",
            width="stretch",
            key="protein_targeting_to_protein_v2190",
            on_click=_send_protein,
            args=(document, "Protein Sequence Analysis"),
        )

    st.markdown("### 5. Export Output")
    output_stem = safe_export_stem(summary["sequence_name"], fallback="protein_targeting")
    branded_download_button(
        st,
        "Download targeting analysis as CSV",
        protein_targeting_csv(envelope),
        file_name=f"{output_stem}_targeting_analysis.csv",
        mime="text/csv",
        tool="Protein Targeting & Secretion Analysis",
        width="stretch",
        key="protein_targeting_csv_v2190",
    )
    st.caption(
        "No protein sequence file is offered because this tool analyzes the supplied protein and does not generate a new sequence."
    )

    st.markdown("### 6. Method and References")
    _references(
        envelope,
        "Exact N-X-S/T, C-terminal retention/PTS1-like and basic-cluster motifs are reported together with a declared hydrophobic-window heuristic. Full signal-peptide cleavage and localization prediction require validated external models.",
    )


def _cassette_reset() -> None:
    _reset("eukaryotic_cassette_", CASSETTE_RESULT_KEY, CASSETTE_CONTEXT_KEY)


def render_eukaryotic_cassette_tool() -> None:
    """Render purpose-aware eukaryotic expression-cassette validation."""
    _tool_header(
        "Eukaryotic Expression Cassette Validator",
        "Review an annotated mammalian, insect or yeast vector according to its intended expression mode. Only coordinate-assigned user annotations are treated as identified modules.",
        reset_key="eukaryotic_cassette_reset_v2190",
        callback=_cassette_reset,
    )
    with st.container(border=True):
        st.markdown("### 1. Host and vector context")
        columns = st.columns(2)
        with columns[0]:
            host_profile = _host_profile_select("eukaryotic_cassette_host_v2190")
        expression_mode = columns[1].selectbox(
            "Expression/vector mode",
            EUKARYOTIC_EXPRESSION_MODES,
            key="eukaryotic_cassette_mode_v2190",
        )
        options = st.columns(2)
        require_bacterial_propagation = options[0].checkbox(
            "Require bacterial propagation module",
            value=expression_mode != "Stable/integrating construct",
            key="eukaryotic_cassette_bacterial_v2190",
            help="Checks for an annotated bacterial origin and bacterial selection marker.",
        )
        require_target_selection = options[1].checkbox(
            "Require final-host selection marker",
            value=False,
            key="eukaryotic_cassette_selection_v2190",
        )
        st.caption(
            "A classical MCS is never required automatically. Episomal maintenance is checked only for episomal/shuttle mode; an integrating construct does not require a eukaryotic origin solely because it integrates."
        )

    document = render_shared_sequence_input(
        key_prefix="eukaryotic_cassette_input_v2190",
        accepted_molecule="DNA",
        default_category="plasmid",
        section_title="2. Annotated vector or cassette input",
    )
    valid_input = (
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type is MoleculeType.DNA
    )
    context = (
        document.record_id if isinstance(document, SequenceDocument) else "",
        host_profile,
        expression_mode,
        require_bacterial_propagation,
        require_target_selection,
    )
    if st.button(
        "Validate expression cassette",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="eukaryotic_cassette_run_v2190",
    ):
        try:
            assert document is not None
            with guarded_operation("eukaryotic_cassette", document.length):
                envelope = validate_eukaryotic_cassette(
                    document,
                    host_profile=host_profile,
                    expression_mode=expression_mode,
                    require_bacterial_propagation=require_bacterial_propagation,
                    require_target_selection=require_target_selection,
                )
            st.session_state[CASSETTE_RESULT_KEY] = envelope
            st.session_state[CASSETTE_CONTEXT_KEY] = context
        except Exception as exc:  # noqa: BLE001 - rendered scientific validation.
            st.error(str(exc))

    envelope = st.session_state.get(CASSETTE_RESULT_KEY)
    if not isinstance(envelope, ResultEnvelope):
        return
    if context != st.session_state.get(CASSETTE_CONTEXT_KEY):
        st.warning(
            "The input or vector context changed. Run validation again to refresh the results."
        )
        return

    st.markdown("### 3. Validation results")
    summary = envelope.results["summary"]
    metrics = st.columns(4)
    metrics[0].metric("Length", f"{summary['sequence_length_bp']:,} bp")
    metrics[1].metric("Identified modules", summary["identified_module_count"])
    metrics[2].metric("Missing checks", summary["missing_check_count"])
    metrics[3].metric("Status", summary["status"])
    checks = envelope.results.get("checks", [])
    st.dataframe(
        pd.DataFrame(
            [
                {
                    "Check": item["check"],
                    "Status": item["status"],
                    "Interpretation": item["message"],
                    "Evidence": item["evidence"],
                }
                for item in checks
            ]
        ),
        width="stretch",
        hide_index=True,
    )
    modules = envelope.results.get("modules", [])
    if modules:
        with st.expander("Identified coordinate-assigned modules", expanded=True):
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "Module": item["label"],
                            "Category": item["category"],
                            "Coordinates (1-based)": f"{item['ui_start']}–{item['ui_end']}",
                            "Strand": item.get("strand"),
                            "Host hints": ", ".join(item.get("host_hints") or ()),
                            "Evidence": item["evidence"],
                        }
                        for item in modules
                    ]
                ),
                width="stretch",
                hide_index=True,
            )
    for warning in envelope.warnings:
        st.warning(warning)

    if isinstance(document, SequenceDocument):
        st.markdown("### 4. Continue with the reviewed input")
        handoffs = st.columns(2)
        handoffs[0].button(
            "Proceed to Design and Generate Plasmid/Vector",
            width="stretch",
            key="eukaryotic_cassette_to_design_v2190",
            on_click=_send_vector,
            args=(document, "Design and Generate Plasmid/Vector"),
        )
        handoffs[1].button(
            "Proceed to Illustrate Plasmid/Vector/Multiple CDS",
            width="stretch",
            key="eukaryotic_cassette_to_map_v2190",
            on_click=_send_vector,
            args=(document, "Illustrate Plasmid/Vector/Multiple CDS"),
        )

    st.markdown("### 5. Export Output")
    output_stem = safe_export_stem(summary["sequence_name"], fallback="eukaryotic_cassette")
    branded_download_button(
        st,
        "Download cassette validation as CSV",
        eukaryotic_cassette_csv(envelope),
        file_name=f"{output_stem}_cassette_validation.csv",
        mime="text/csv",
        tool="Eukaryotic Expression Cassette Validator",
        width="stretch",
        key="eukaryotic_cassette_csv_v2190",
    )
    st.caption(
        "No DNA sequence file is offered because validation does not generate or alter a sequence."
    )

    st.markdown("### 6. Method and References")
    _references(
        envelope,
        "Validation is purpose-aware: transient, integrating, episomal/shuttle and baculovirus-transfer contexts use different requirements. Results depend on imported labels and coordinates and require expert review.",
    )
