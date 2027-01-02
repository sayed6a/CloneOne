"""Standalone protein physicochemical analysis using the shared Stage 4 service."""

from __future__ import annotations

from copy import deepcopy

import pandas as pd

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.security import guarded_operation
from cloneone.services.analysis_identity import fingerprint, invalidate_changed
from cloneone.services.compatibility import protein_properties_result
from cloneone.services.export_branding import branded_download_button
from cloneone.services.expression_host_analysis import analyze_expression_hosts
from cloneone.services.protein_aggregation import (
    CITATIONS as AGGREGATION_CITATIONS,
)
from cloneone.services.protein_aggregation import (
    LIMITATIONS as AGGREGATION_LIMITATIONS,
)
from cloneone.services.protein_aggregation import (
    aggrescan,
)
from cloneone.services.protein_analysis import (
    HALF_LIFE_CONTEXTS,
    atomic_rows,
    calculate_protein_properties,
    property_rows,
    protein_analysis_pdf,
    protein_property_references,
)
from cloneone.services.protein_dna_design import analyze_coding_dna
from cloneone.services.protein_profiling import (
    ORIGINS,
    protein_profiling_references,
)
from cloneone.services.protein_solubility import (
    CITATIONS as SOLUBILITY_CITATIONS,
)
from cloneone.services.protein_solubility import (
    LIMITATIONS as SOLUBILITY_LIMITATIONS,
)
from cloneone.services.protein_solubility import (
    SWI_CITATIONS,
    SWI_LIMITATIONS,
    composition_indicators,
    solubility_weighted_index,
    wilkinson_harrison,
)
from cloneone.ui.host_selection import recipient_selector
from cloneone.ui.i18n import st
from cloneone.ui.protein_expression_panels import (
    expression_settings,
    render_expression_results,
    resolve_protein_input,
)
from cloneone.ui.provenance_export import (
    as_documents,
    provenance_download_button,
)
from cloneone.ui.sequence_input import (
    INPUT_DOCS_KEY,
    INPUT_SOURCE_KEY,
    render_shared_sequence_input,
)
from cloneone.ui.structure_evidence import render_structure_evidence

RESULT_KEY = "protein_analysis_result_v2180"
PROFILE_KEY = "protein_expression_profile_v1200"
INPUT_ID_KEY = "protein_analysis_input_id_v2180"
PROFILE_INPUT_ID_KEY = "protein_expression_profile_input_id_v1200"


#: Said under the provenance download in section 4. The record describes the
#: physicochemical properties only; the sections below it are computed by
#: other services and are not in the file.
SCOPE_SENTENCE = (
    "This record covers the physicochemical properties above. The solubility, "
    "aggregation and protein-identity sections below are calculated separately "
    "and are not in the file."
)

def _reset_tool() -> None:
    clear_keys(
        st.session_state,
        prefixes=("protein_analysis_", "protein_design_", "protein_dna_fold_"),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, RESULT_KEY, PROFILE_KEY, INPUT_ID_KEY, PROFILE_INPUT_ID_KEY),
    )


def render_protein_analysis_tool(*, biological_domain: str = "prokaryotic") -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("Protein Sequence Analysis")
    reset.button(
        "Reset tool",
        width="stretch",
        key="reset_protein_analysis_v2180",
        on_click=_reset_tool,
    )
    domain_label = "Prokaryotic" if biological_domain == "prokaryotic" else "Eukaryotic"
    st.caption(f"{domain_label} protein profiling")
    st.write(
        "Analyze physicochemical properties and build a conservative, host-aware protein-expression profile. "
        "Sequence-derived flags are kept separate from database-backed domain/function evidence."
    )

    document = render_shared_sequence_input(
        key_prefix="protein_analysis_v2180",
        accepted_molecule=("PROTEIN", "DNA", "RNA"),
        default_category="insert",
    )
    document=resolve_protein_input(document)
    if isinstance(document, SequenceDocument):
        with st.container(border=True):
            st.markdown("### 2. Protein sequence")
            if document.source.method == "translate_selected_frame":
                st.success(
                    "The complete selected-frame protein sequence was transferred from Translate. "
                    "No protein properties have been calculated yet."
                )
            sequence_metrics = st.columns(3)
            sequence_metrics[0].metric("Sequence name", document.name)
            sequence_metrics[1].metric(
                "Amino acids",
                f"{len(document.sequence.replace('*', '')):,}",
            )
            sequence_metrics[2].metric("Stop symbols (*)", f"{document.sequence.count('*'):,}")
            wrapped_sequence = "\n".join(
                document.sequence[index : index + 80]
                for index in range(0, document.length, 80)
            )
            st.code(wrapped_sequence, language=None, wrap_lines=True)
            if "*" in document.sequence:
                st.caption(
                    "The full translated sequence is shown above. Stop symbols (*) are retained "
                    "for review. Only one terminal stop can be excluded; internal stops require selection of an uninterrupted protein product."
                )
    if document is not None and '*' in document.sequence.removesuffix('*'):
        import re
        segments=[(m.start(),m.end()) for m in re.finditer(r'[^*]+',document.sequence)]
        selected=st.selectbox('Select an uninterrupted protein product',[-1]+list(range(len(segments))),
            format_func=lambda i:'Select a product before analysis' if i==-1 else f"Residues {segments[i][0]+1}–{segments[i][1]}",key='protein_analysis_product')
        if selected>=0:
            a,b=segments[selected];document=deepcopy(document)
            document.sequence=document.sequence[a:b]
            document.record_id+=':'+str(a)+':'+str(b)
            cds=document.annotations.get('coding_dna','')
            if cds: document.annotations['coding_dna']=cds[a*3:b*3]
            document.annotations['source_protein_interval_0b']=[a,b]
            st.caption(f'Explicit product selection: original residues {a+1}–{b}. Analysis coordinates restart at 1 for this selected product.')
    with st.container(border=True):
        st.markdown("### 3. Calculation context")
        half_life_context = st.selectbox(
            "Estimated half-life context",
            HALF_LIFE_CONTEXTS,
            index=2,
            key="protein_analysis_half_life_context_v2180",
            help="The N-end-rule estimate differs among experimental model contexts.",
        )
        origin = st.selectbox(
            "Protein origin/context",
            tuple(dict.fromkeys(ORIGINS[biological_domain] + ORIGINS['eukaryotic' if biological_domain=='prokaryotic' else 'prokaryotic'])),
            key=f"protein_profile_origin_{biological_domain}_v1200",
        )
        recipient=recipient_selector('protein_analysis_recipient',host_key=f"protein_profile_host_{biological_domain}_v1200",default_system=biological_domain)
        host=recipient['name']
        st.caption(
            "Host compatibility is a transparent rule-based interpretation of detected sequence features, not a probability of soluble expression."
        )

    source_domain=biological_domain
    if origin!='Unknown':
        if origin in ORIGINS['eukaryotic']: source_domain='eukaryotic'
        elif origin in ORIGINS['prokaryotic']: source_domain='prokaryotic'
    context=expression_settings(document,source_domain)
    analysis_identity=fingerprint(document,source_domain,half_life_context,origin,host,context,recipient)
    invalidate_changed(st.session_state,'protein_analysis_dependency_signature',analysis_identity,
        exact=(RESULT_KEY,PROFILE_KEY,INPUT_ID_KEY,PROFILE_INPUT_ID_KEY,'protein_design_result'))
    valid_input = bool(
        isinstance(document, SequenceDocument)
        and document.is_valid
        and document.molecule_type is MoleculeType.PROTEIN
        and recipient.get('status') == 'resolved'
    )
    if st.button(
        "Analyze protein and expression profile",
        type="primary",
        width="stretch",
        disabled=not valid_input,
        key="run_protein_analysis_v2180",
    ):
        try:
            with guarded_operation("protein_expression", document.length):
                result = calculate_protein_properties(
                    document.sequence,
                    half_life_context=half_life_context,
                )
                profile = analyze_expression_hosts(
                    document.sequence,
                    domain=source_domain,
                    origin=origin,
                    host=host,goal=context["goal"],require_native_glycosylation=context["require_native_glycosylation"],evidence=context["evidence"],recipient=recipient,
                )
                if context["coding_dna"].strip():
                    profile["dna_analysis"]=analyze_coding_dna(profile["sequence"],context["coding_dna"],genetic_code=context["genetic_code"],domain=recipient['system'],upstream_5=context["upstream_5"],regions=profile["regions"])
                profile["input_fingerprint"]=analysis_identity
                from cloneone.services.sequence_io import sequence_metadata
                profile['input_name']=document.name
                profile['input_identity']=sequence_metadata(document)
            st.session_state[RESULT_KEY] = result
            st.session_state[PROFILE_KEY] = profile
            st.session_state[INPUT_ID_KEY] = document.record_id
            st.session_state[PROFILE_INPUT_ID_KEY] = document.record_id
        except Exception as exc:  # noqa: BLE001 - scientific validation is user-facing.
            st.error(str(exc))

    result = st.session_state.get(RESULT_KEY)
    result_input_id = st.session_state.get(INPUT_ID_KEY)
    if not isinstance(result, dict):
        return
    if document is None or document.record_id != result_input_id:
        st.warning(
            "The loaded input changed. Calculate Protein Sequence Analysis again to refresh the results."
        )
        return

    st.markdown("### 4. Protein physicochemical analysis")
    st.caption(f"Status: {result['status']}")
    for symbol in result.get("unknown_symbols", []):
        st.warning(f"Ambiguous or unsupported amino-acid symbol: {symbol}")
    st.dataframe(pd.DataFrame(property_rows(result)), width="stretch", hide_index=True)
    with st.expander("Amino-acid and atomic composition", expanded=False):
        st.dataframe(
            pd.DataFrame(result["amino_acid_composition"]),
            width="stretch",
            hide_index=True,
        )
        if result.get("atomic_composition"):
            st.dataframe(pd.DataFrame(atomic_rows(result)), width="stretch", hide_index=True)
            st.caption(
                f"Formula: {result['atomic_composition'].get('formula', 'not available')} · "
                f"Total atoms: {result['atomic_composition'].get('total_atoms', 'not available'):,}"
            )
    with st.expander("Assumptions, limitations and scientific basis", expanded=False):
        for label, value in (result.get("assumptions") or {}).items():
            st.markdown(f"- **{label.replace('_', ' ').title()}:** {value}")
        for limitation in result.get("limitations", []):
            st.markdown(f"- {limitation}")

    # M-09. Deliberately here rather than beside the PDF in the export section:
    # this record covers *this* section's numbers -- the ones
    # `calculate_protein_properties` returns -- and not the solubility,
    # aggregation or profiling sections below, which are separate services with
    # their own limitations. A provenance file offered next to a whole-page
    # report would be read as describing the whole page.
    provenance_download_button(
        st,
        protein_properties_result(document.sequence, input_id=document.record_id),
        documents=as_documents(document),
        tool="Protein Sequence Analysis",
        key="download_protein_properties_provenance_v2210",
        stem=f"{document.name}_protein_properties",
    )
    st.caption(SCOPE_SENTENCE)

    st.markdown("### 5. Solubility on overexpression in E. coli")
    try:
        call = wilkinson_harrison(document.sequence)
    except ValueError as exc:
        st.caption(str(exc))
    else:
        st.write(
            f"**{call.prediction}** · canonical variable {call.canonical_variable:.2f} against the "
            f"discriminant {call.discriminant} (margin {call.margin:+.2f}) · revised "
            "Wilkinson–Harrison model"
        )
        st.dataframe(pd.DataFrame(call.rows()), width="stretch", hide_index=True)
        try:
            index = solubility_weighted_index(document.sequence)
        except ValueError:
            index = None
        if index is not None:
            st.write(
                f"**Solubility-Weighted Index {index.index:.3f}** · probability of solubility "
                f"{index.probability:.2f} (Bhandari et al. 2020)"
            )
            st.dataframe(pd.DataFrame(index.rows()), width="stretch", hide_index=True)
        with st.expander("Composition measures that solubility models are built from", expanded=False):
            st.dataframe(
                pd.DataFrame(composition_indicators(document.sequence)),
                width="stretch",
                hide_index=True,
            )
        with st.expander("Solubility model limitations and sources", expanded=False):
            for line in SOLUBILITY_LIMITATIONS:
                st.markdown(f"- {line}")
            st.markdown(
                "- CloneOne does not reproduce Protein-Sol's own score: its paper gives the "
                "feature list and the fitting procedure, not the feature weights. Run Protein-Sol "
                "yourself and import its result as evidence to record it here."
            )
            for line in SWI_LIMITATIONS:
                st.markdown(f"- {line}")
            st.markdown(
                "- NetSolP (a protein language model) and SOLart (a structure-based model) cannot "
                "be recomputed from their papers: they need trained model files, and SOLart needs "
                "a 3D structure. Run them yourself and import their results as evidence."
            )
            for citation in SOLUBILITY_CITATIONS + SWI_CITATIONS:
                st.markdown(f"- {citation}")

    st.markdown("### 6. Aggregation profile (AGGRESCAN)")
    try:
        aggregation = aggrescan(document.sequence)
    except ValueError as exc:
        st.caption(str(exc))
    else:
        st.write(
            f"**{len(aggregation.hot_spots)} hot spot(s)** · window {aggregation.window} residues · "
            f"threshold {aggregation.threshold} · a3v sequence average "
            f"{aggregation.a3v_sequence_average:.3f}"
        )
        st.line_chart(
            pd.DataFrame(
                {"a4v": aggregation.a4v},
                index=pd.Index(range(1, len(aggregation.a4v) + 1), name="Residue"),
            )
        )
        if aggregation.hot_spots:
            st.dataframe(
                pd.DataFrame(aggregation.hot_spot_rows()), width="stretch", hide_index=True
            )
        else:
            st.info(
                "No aggregation hot spot was found with AGGRESCAN's rule. This is not proof that "
                "the protein stays soluble."
            )
        with st.expander("AGGRESCAN measures, limitations and sources", expanded=False):
            st.dataframe(
                pd.DataFrame(aggregation.summary_rows()), width="stretch", hide_index=True
            )
            for line in AGGREGATION_LIMITATIONS:
                st.markdown(f"- {line}")
            for citation in AGGREGATION_CITATIONS:
                st.markdown(f"- {citation}")

    # Sections 5 and 6 are composition models: they read the sequence and
    # nothing else, and neither can say where in a protein a problem lies.
    # Section 7 is the first thing on this screen with a structure behind it,
    # and the first that is partly evidence rather than inference. It sits after
    # them deliberately, so that the weaker, always-available numbers are read
    # first and the structural ones are read as what they add.
    st.markdown("### 7. Predicted structure evidence (AlphaFold DB and Foldseek)")
    render_structure_evidence(document)

    profile = st.session_state.get(PROFILE_KEY)
    if isinstance(profile, dict) and st.session_state.get(PROFILE_INPUT_ID_KEY) == document.record_id:
        st.markdown("### 8. Protein identity, motifs and expression liabilities")
        st.caption(profile.get('interpretation',''))
        render_expression_results(profile,document)
        with st.expander('Additional model / database validation options',expanded=False):
            st.caption('Only imported results shown above supplied evidence. Listed tools have not been run by CloneOne.')
            st.dataframe(pd.DataFrame(profile.get('external_validation',[])),width='stretch',hide_index=True)

    st.markdown("### 9. Export Output")
    report = protein_analysis_pdf(document.name, document.sequence, result)
    branded_download_button(
        st,
        "Download protein sequence analysis report as PDF",
        report,
        f"{document.name}_protein_analysis.pdf",
        "application/pdf",
        tool="Protein Sequence Analysis",
        width="stretch",
        key="download_protein_analysis_pdf_v2180",
    )
    st.caption(
        "Results are sequence-derived estimates. Post-translational modifications, cofactors, "
        "oligomerization and experimental buffer conditions are not modelled."
    )

    st.markdown("### 10. Method and References")
    with st.expander("Evidence and calculation notes", expanded=False):
        st.markdown(
            "The report is calculated from the supplied protein sequence only. It does not infer "
            "an ORF or model post-translational modifications, cofactors or oligomerization."
        )
        for reference in protein_property_references():
            st.markdown(f"- [{reference.citation}]({reference.url})")
        for reference in protein_profiling_references():
            st.markdown(f"- [{reference['label']}]({reference['url']})")
