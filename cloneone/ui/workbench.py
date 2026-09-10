from __future__ import annotations
import copy
import hashlib
import html
import json
import os
import platform
import sys
import pandas as pd
from cloneone.ui.i18n import st, translate as translate_ui
import streamlit.components.v1 as components

from cloneone import __version__
from cloneone.services.analysis_identity import fingerprint, invalidate_changed
from cloneone.services.construct_validation import finalize_construct
from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.ai import BIOLOGICAL_MODELS, GENERAL_REVIEWERS, ReviewRequestError, build_review_request
from cloneone.ai.registry import labels as ai_option_labels
from cloneone.ai.requests import DATA_LEVELS
from cloneone.deployment import clear_all_session_data, clear_keys as clear_session_keys
from cloneone.legal import ADMIN_EMAIL, CONTACT_EMAIL, PRIVACY_EMAIL, SUPPORT_EMAIL
from cloneone.services.export_branding import branded_download_button
from cloneone.services.expression import ExpressionDesignRequest, run_expression_design
from cloneone.services.rna_analysis import lightweight_rna_detection
from cloneone.services.sequence_io import document_from_legacy_record, document_from_sequence, parse_single_nucleotide_input, sequence_metadata
from cloneone.ui.basic_style import render_basic_tools_css
from cloneone.ui.suggested_cloning_primers import render_suggested_cloning_primers
from cloneone.ui.rna_tools import render_rna_expression_cloning_tool
from cloneone.ui.upload_controls import limited_file_uploader
from cloneone.ui.sequence_input import set_shared_input, render_legacy_identity_summary

VERSION_SLUG = "v" + __version__.replace(".", "_")


def _cloning_download(
    container,
    label,
    data,
    file_name,
    mime="application/octet-stream",
    **kwargs,
):
    """Use the same immutable CloneOne branding for every workflow export."""
    return branded_download_button(
        container,
        label,
        data,
        file_name,
        mime,
        tool="Cloning workflow",
        **kwargs,
    )

from sequence_utils import (
    clean_sequence,validate_dna,gc_percent,translate,reverse_complement,
    parse_fasta_upload,parse_genbank_bytes,parse_sequence_upload,
    extract_feature_sequence,coding_boundary_summary,remove_terminal_stop_codon,SEQUENCE_UPLOAD_EXTENSIONS,make_genbank
)
from enzyme_data import ENZYMES,TYPE_IIS,conventional_site_addition_names
from restriction_tools import site_summary, restriction_sites, cut_positions, commercial_site_scan
from primer_tools import (
    default_annealing_primers, optimize_terminal_annealing_primers, build_cloning_primer, primer_metrics, suggest_ladder,
    validate_ladder, primer_annealing_guidance, design_detection_primers,
    design_sanger_primers, primer_rows_for_export, build_primer_excel,
)
from pcr_tools import simulate_pcr
from cloning_tools import ConstructResult, restriction_construct,gibson_design,homology_design,golden_gate_design,edit_replace
from cloning_workflow_tools import (
    validate_restriction_plan, prepare_insert_with_restriction_sites,
    verify_prepared_restriction_plan, digest_restriction_plan,
    ligate_selected_restriction_fragment, selected_fragment_ligation_check,
    restriction_digest_svg, restriction_rough_circle_svg, design_recombination_construct,
)
from golden_gate_tools import validate_overhangs,internal_sites
from sanger_tools import (
    align_many, combined_coverage, covered_region, infer_clone_group,
    trim_sanger_sequence, clone_level_results
)
from alignment_tools import compare_sequences
from verification_export_tools import (
    identify_reference_regions, orient_query_by_backbone, comparison_region_summary,
    comparison_visual_image, image_bytes, comparison_visual_pdf, alignment_text,
    line_alignment_pdf, build_confirmation_zip,
)
from visualization import (
    plasmid_pdf,plasmid_raster,plasmid_svg,linear_map_svg,sequence_window_html,protein_window_html,
    coverage_svg,sanger_tracks_svg,
)
from construct_review_tools import (
    window_bounds,translation_window,features_near_locus,feature_label,apply_window_edit,
)
from branding import cloneone_logo_svg
from report_tools import build_cloneone_pdf, clone_results_csv
from ab1_tools import parse_ab1_bytes, quality_summary, suggested_trim, trace_window_html, quality_track_html
from project_tools import build_project_package
from mutation_tools import consequences_from_comparison, consequences_to_rows, consequence_summary, mutation_visual_html
from cloneone.ui.host_selection import recipient_selector
from cloneone.services.expression_preflight import inspect_expression_input
from expression_tools import HOSTS, PREFERRED, optimize_cds, optimize_disfavored_cds, expression_assessment, buffer_guidance, RESTRICTION_SITES
from expression_architecture import DONOR_GROUPS, EXPRESSION_HOSTS, COMPONENT_LIBRARY, donor_expression_transition, component_options_for_host, resolve_component, design_expression_construct
from expression_report import build_expression_package
from expression_visualization import legend_html, final_construct_html, full_design_change_table_rows
from final_review_tools import (
    FRAME_LABELS, apply_review_edit, codon_protein_rows, construct_from_record, merge_features, normalize_strict_dna,
    metadata_auto_annotations, suggested_gene_name, six_frame_translations,
)

EMBEDDED_SHELL = bool(globals().get("CLONEONE_EMBEDDED_SHELL", False))
DIRECT_TOOL_ROUTE = bool(globals().get("CLONEONE_DIRECT_TOOL_ROUTE", False))
if not EMBEDDED_SHELL:
    st.set_page_config(page_title=f"CloneOne {__version__}",page_icon="🧬",layout="wide")
    st.markdown(
        """
        <style id="cloneone-compact-header-v2135">
        [data-testid="stMainBlockContainer"] {
            padding-top: 1.05rem !important;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )
    st.markdown(cloneone_logo_svg(width=260), unsafe_allow_html=True)
    st.caption(f"CloneOne {__version__} — cross-platform molecular design, cloning and verification workbench.")
render_basic_tools_css()

TAB_EXPRESSION="GOI Optimization Tool"
TAB_RNA_EXPRESSION="RNA Expression Cloning"
st.caption("Configure the GOI optimization settings first. The sequence workspace is kept below the settings panel for a cleaner tool layout.")
TAB_INPUTS="GOI Cloning Tool"
TAB_CONSTRUCT="Final Construct Validation"
TAB_PRIMERS="Suggested Cloning Primers"
TAB_VERIFICATION="Sequenced Construct Validation"
TAB_AI_REVIEW="AI Review"
TAB_TUTORIAL="Tutorial"
TAB_FAQ="FAQ & Comments"
TAB_ABOUT="About CloneOne"
TAB_PRICING="Premium & Pricing"
TAB_CONTACT="Contact & Support"
WORKFLOW_TABS=[
    TAB_EXPRESSION,
    TAB_RNA_EXPRESSION,
    TAB_INPUTS,
    TAB_CONSTRUCT,
    TAB_PRIMERS,
    TAB_AI_REVIEW,
    TAB_VERIFICATION,
]

# Mouse-first interaction styling. Workflow/review navigation is rendered with
# buttons instead of Streamlit tab widgets so arrow keys cannot switch sections.
st.markdown(
    """
    <style>
    div[data-testid="stButton"] > button {
        border-radius: 8px !important;
        min-height: 2.55rem;
        font-weight: 620;
        transition: background-color .10s ease, border-color .10s ease;
    }
    div[data-testid="stButton"] > button[kind="primary"] {
        background: #0065bd !important;
        border-color: #0065bd !important;
        color: #ffffff !important;
    }
    div[data-testid="stButton"] > button[kind="primary"]:hover {
        background: #3070B3 !important;
        border-color: #3070B3 !important;
    }
    div[data-testid="stButton"] > button[kind="secondary"] {
        border-color: rgba(0,101,189,.38) !important;
    }
    div[data-testid="stButton"] > button:hover {
        box-shadow: none !important;
    }
    div[data-testid="stVerticalBlockBorderWrapper"] {
        border-radius: 16px !important;
    }
    div[data-baseweb="tab-list"] {
        gap: .55rem !important;
    }
    div[data-baseweb="tab-list"] button {
        border: 1px solid rgba(127,127,127,.32) !important;
        border-radius: 12px !important;
        padding: .62rem .85rem !important;
        min-height: 2.7rem !important;
    }
    </style>
    """,
    unsafe_allow_html=True,
)

# Prevent arrow-key changes in option widgets while preserving normal cursor
# movement inside sequence/text editors. This is a defensive layer; major
# navigation and high-impact choices below also use click buttons directly.
components.html(
    """
    <script>
    (() => {
      try {
        const doc = window.parent.document;
        if (doc.documentElement.dataset.cloneoneArrowGuard === '1') return;
        doc.documentElement.dataset.cloneoneArrowGuard = '1';
        doc.addEventListener('keydown', (ev) => {
          if (!['ArrowUp','ArrowDown','ArrowLeft','ArrowRight'].includes(ev.key)) return;
          const t = ev.target;
          if (!t || !t.closest) return;
          const guarded = t.closest('[role="radio"], [role="combobox"], [role="slider"], [data-baseweb="select"], [data-baseweb="radio"]');
          if (guarded) {
            ev.preventDefault();
            ev.stopImmediatePropagation();
          }
        }, true);
      } catch (err) { /* Streamlit sandbox fallback: button navigation still applies. */ }
    })();
    </script>
    """,
    height=0,
)


def _set_state_value(key,value):
    st.session_state[key]=value
    if 'section' in key or key.endswith('_nav'):
        _request_scroll_top()


def _return_to_tools():
    clear_all_session_data(st.session_state,preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"]="showcase"
    st.session_state["showcase_top_nav_v2137"]="Tools"


def _open_basic_tool(label="ORF Finder"):
    clear_all_session_data(st.session_state,preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"]="tools"
    st.session_state["cloneone_tools_workspace_v2150"]="basic"
    st.session_state["basic_tools_active_v2137"]=label


def _request_scroll_top():
    from cloneone.ui.navigation_state import request_top
    request_top()


def _scroll_to_top_if_requested():
    from cloneone.ui.navigation_state import render_scroll_reset
    render_scroll_reset()


def _mouse_choice(label,options,key,default=None,columns=None,help_text=None):
    """Mouse-click choice control that is not changed by arrow navigation."""
    options=list(options)
    if not options:
        return None
    if key not in st.session_state or st.session_state.get(key) not in options:
        st.session_state[key]=default if default in options else options[0]
    if label:
        st.markdown(f"**{label}**")
    if help_text:
        st.caption(help_text)
    ncols=columns or min(len(options),4)
    ncols=max(1,min(ncols,len(options)))
    cols=st.columns(ncols)
    for i,opt in enumerate(options):
        selected=(st.session_state.get(key)==opt)
        suffix=hashlib.sha1(str(opt).encode()).hexdigest()[:8]
        cols[i % ncols].button(
            str(opt),
            key=f"{key}_click_{suffix}",
            type="primary" if selected else "secondary",
            width="stretch",
            on_click=_set_state_value,
            args=(key,opt),
        )
    return st.session_state.get(key)


def _workflow_nav():
    """Render every category inside the single public Tools workspace."""
    active=st.session_state.get("workflow_tabs",TAB_EXPRESSION)
    with st.sidebar:
        groups=(
            ("CDS Expression Cloning",(TAB_EXPRESSION,TAB_INPUTS,TAB_CONSTRUCT,TAB_PRIMERS,TAB_AI_REVIEW)),
            ("RNA Expression Cloning",(TAB_RNA_EXPRESSION,)),
            ("Post-application Tools",(TAB_VERIFICATION,)),
        )
        item_index=0
        for heading,items in groups:
            st.markdown(f"### {heading}")
            for label in items:
                st.button(
                    label,
                    key=f"workflow_nav_{item_index}_{VERSION_SLUG}",
                    type="primary" if active==label else "secondary",
                    width="stretch",
                    on_click=_go_to_workflow_tab,
                    args=(label,),
                )
                item_index+=1

    return st.session_state.get("workflow_tabs",active)


def _section_nav(items,key,default):
    """Compact scientific section navigation; click-only and text-only."""
    ids=[item[0] for item in items]
    if key not in st.session_state or st.session_state.get(key) not in ids:
        st.session_state[key]=default if default in ids else ids[0]
    active=st.session_state[key]
    cols=st.columns(len(items),gap="small")
    for i,item in enumerate(items):
        sid,title=item[0],item[1]
        cols[i].button(
            title,
            key=f"{key}_btn_{sid}_{VERSION_SLUG}",
            type="primary" if active==sid else "secondary",
            width="stretch",
            on_click=_set_state_value,
            args=(key,sid),
        )
    return active


def _clear_state(prefixes=(), exact=()):
    clear_session_keys(st.session_state,prefixes=prefixes,exact=exact)


def _workflow_error(message, reset_label):
    """Show an actionable error with the recovery action for the active workflow."""
    st.error(message)
    st.caption(f"If this window appears out of sync or an input does not refresh, click **{reset_label}** and load the input again.")


def _clear_clone_and_downstream_results():
    """Invalidate Clone-your-GOI and every later result without touching Optimize-GOI inputs."""
    _clear_state(
        prefixes=(
            "vector_","insert_","cloning_","restriction_","gibson_","gg_","recombination_",
            "homology_","targeting_","prepared_","selected_vector_","primers","detection_","sequencing_",
            "construct_edit_","construct_last_","review_","sanger","assembly","clone_","ab1_","mutation_",
            "confirmation_","verification_",
        ),
        exact=("construct","original_construct","history","expected","cloning_method"),
    )


def _invalidate_expression_results_for_new_input():
    """Clear stale expression outputs and all downstream results after the GOI itself changes."""
    _clear_state(
        prefixes=("expr_design_","expr_opt_","expr_assess_","expr_buffers_","expr_input_snapshot_"),
        exact=("expression_insert_for_cloning",),
    )
    _clear_clone_and_downstream_results()


def _reset_all_analysis():
    """Clear all user-derived data and return to the first Cloning Tool."""
    clear_all_session_data(st.session_state,preserve_navigation=True)
    st.session_state["workflow_tabs"]=TAB_EXPRESSION
    _request_scroll_top()


def _reset_optimize_goi():
    """Reset GOI Optimization Tool and downstream, including visible input widgets."""
    epoch=int(st.session_state.get("expr_input_epoch_v2127",0))+1
    _reset_all_analysis()
    # Explicit widget state prevents the browser from rehydrating the previous DNA.
    st.session_state["expr_cds"]=""
    st.session_state["expr_upload_open_v2123"]=False
    st.session_state["expr_input_epoch_v2127"]=epoch


def _reset_clone_tab():
    """Reset GOI Cloning Tool + downstream while preserving the optimized GOI upstream."""
    _clear_clone_and_downstream_results()
    # Project-directory GOI selections are widget-backed; clear them explicitly so a reset never reloads the previous project FASTA.
    _clear_state(prefixes=("insert_upload_project", "insert_upload_project_file", "insert_upload_project_record"))
    # Preserve the optimized GOI transfer, if one exists, as the natural fresh input.
    if st.session_state.get("expression_insert_for_cloning"):
        st.session_state["insert_sequence_input"]=st.session_state["expression_insert_for_cloning"]
        st.session_state["insert_name_v293"]=st.session_state.get("expression_goi_name_v293","")
        st.session_state["insert_source_record_v293"]=copy.deepcopy(st.session_state.get("expr_source_record_v293"))
    st.session_state["workflow_tabs"]=TAB_INPUTS
    _request_scroll_top()


def _reset_final_review():
    _clear_state(
        prefixes=("review_","construct_edit_","construct_last_","sanger","assembly","clone_","ab1_","mutation_"),
        exact=("expected",),
    )
    _clear_state(prefixes=("suggested_cloning_primer_",))
    st.session_state["workflow_tabs"]=TAB_CONSTRUCT
    _request_scroll_top()


def _reset_verification():
    """Reset only Sequenced Construct Validation; upstream reviewed-vector data remain available."""
    _clear_state(prefixes=("sanger","assembly","confirmation_","clone_","ab1_","verification_","mutation_"))
    st.session_state["workflow_tabs"]=TAB_VERIFICATION
    _request_scroll_top()


def _go_to_workflow_tab(label):
    if label==TAB_VERIFICATION and st.session_state.get("review_construct_v29"):
        review=st.session_state["review_construct_v29"]
        st.session_state["construct"]=copy.deepcopy(review)
        st.session_state["expected"]=review.sequence
        st.session_state["cloning_circular"]=bool(st.session_state.get("review_circular_v29",True))
    st.session_state["workflow_tabs"]=label
    _request_scroll_top()


def _rna_guardrail_document(sequence, legacy_record=None):
    if not sequence:
        return None
    if isinstance(legacy_record, dict):
        try:
            record=copy.deepcopy(legacy_record)
            selected=str(record.get("selected_sequence") or record.get("sequence") or "").upper()
            if selected and selected==str(sequence).upper():
                record["sequence"]=selected
                return document_from_legacy_record(record, source_method="cloning_workflow_input")
        except Exception:
            pass
    molecule=MoleculeType.RNA if "U" in str(sequence).upper() and "T" not in str(sequence).upper() else MoleculeType.DNA
    return document_from_sequence(
        sequence,
        name="cloning_workflow_input",
        molecule_type=molecule,
        source_method="cloning_workflow_input",
    )


def _open_rna_expression_from_cds(document, detection):
    if isinstance(document, SequenceDocument):
        set_shared_input([document], source_label="CDS workflow RNA detection")
    suggested=str((detection or {}).get("suggested_domain") or "Prokaryotic Analysis")
    st.session_state["rna_expression_domain_v110"]=suggested
    st.session_state["workflow_tabs"]=TAB_RNA_EXPRESSION
    _request_scroll_top()


def _set_restriction_step(label):
    st.session_state["restriction_step_v28"]=label


def _invalidate_restriction_ligation_handoff():
    st.session_state.pop("restriction_ligation_input_v281",None)
    st.session_state.pop("restriction_ligation_v28",None)


def _select_digest_fragment(fragment_id):
    st.session_state["selected_vector_fragment_v28"]=fragment_id
    _invalidate_restriction_ligation_handoff()


def _confirm_digest_for_ligation(next_step):
    digest=st.session_state.get("restriction_digest_v28")
    selected=st.session_state.get("selected_vector_fragment_v28")
    if not digest or not getattr(digest,"success",False) or not selected:
        return
    ok,_=selected_fragment_ligation_check(digest,selected)
    if not ok:
        return
    st.session_state["restriction_ligation_input_v281"]={
        "digest":digest,
        "fragment_id":selected,
        "plan_signature":st.session_state.get("restriction_plan_sig_v28",""),
    }
    st.session_state.pop("restriction_ligation_v28",None)
    st.session_state["restriction_step_v28"]=next_step


def _send_expression_to_inputs(sequence):
    st.session_state["expression_insert_for_cloning"]=sequence
    st.session_state["insert_sequence_input"]=sequence
    st.session_state["insert_name_v293"]=st.session_state.get("expression_goi_name_v293","")
    st.session_state["insert_source_record_v293"]=copy.deepcopy(st.session_state.get("expr_source_record_v293"))
    st.session_state["workflow_tabs"]=TAB_INPUTS
    _request_scroll_top()


def _attach_source_metadata_to_construct(cr):
    """Carry GOI/vector source identity into a newly created clone without guessing biology."""
    if not cr or not getattr(cr,"success",False):
        return cr
    cr=copy.deepcopy(cr)
    cr.metadata=dict(cr.metadata or {})
    goi_name=str(st.session_state.get("insert_name_v293") or st.session_state.get("expression_goi_name_v293") or "GOI").strip() or "GOI"
    cr.metadata["goi_name"]=goi_name
    cr.metadata.setdefault("source_annotation_count",len(cr.features or []))
    goi_record=st.session_state.get("insert_source_record_v293") or st.session_state.get("expr_source_record_v293")
    vector_record=st.session_state.get("vector_source_record_v293")
    if goi_record:
        cr.metadata["goi_source_name"]=goi_record.get("name","")
        cr.metadata["goi_source_format"]=goi_record.get("format","")
    if vector_record:
        cr.metadata["vector_source_name"]=vector_record.get("name","")
        cr.metadata["vector_source_format"]=vector_record.get("format","")
    # Rename an exact insertion-region placeholder when one already exists.
    updated=[]
    for feature in cr.features or []:
        f=dict(feature)
        if cr.left_junction is not None and cr.right_junction is not None:
            exact=(int(f.get("start",-1))==int(cr.left_junction) and int(f.get("end",-1))==int(cr.right_junction))
            if exact and str(f.get("label","")).strip().lower() in {"insert","goi"}:
                f["label"]=goi_name
        updated.append(f)
    cr.features=updated
    if goi_record:
        source_sequence=str(goi_record.get('selected_sequence') or goi_record.get('sequence') or '')
        features=goi_record.get('features',[]) if source_sequence==goi_record.get('sequence') else []
        if source_sequence:
            payload=SequenceDocument(goi_name,source_sequence,MoleculeType.DNA,features=features)
            cr=finalize_construct(cr,payload,circular=bool(st.session_state.get('cloning_circular',True)))
    return cr


def _send_recombination_to_restriction(sequence):
    st.session_state["insert_sequence_input"]=sequence
    st.session_state["cloning_method_v27"]="Restriction cloning"
    st.session_state["cloning_method"]="Restriction cloning"
    st.session_state["workflow_tabs"]=TAB_INPUTS


def _load_newly_cloned_vector_into_review():
    src=st.session_state.get("review_incoming_construct_v292")
    if not src:
        return
    review=copy.deepcopy(src)
    review.metadata=dict(review.metadata or {})
    review.metadata["review_source"]="newly_cloned_ligated_vector"
    st.session_state["review_construct_v29"]=review
    st.session_state["review_original_v29"]=copy.deepcopy(review)
    st.session_state["review_history_v29"]=[]
    st.session_state["review_circular_v29"]=bool(st.session_state.get("review_incoming_circular_v292",True))
    st.session_state["review_translation_snapshot_v29"]=review.sequence
    st.session_state["review_six_frames_v29"]=six_frame_translations(review.sequence)
    st.session_state["review_translation_stale_v29"]=False
    st.session_state["review_annotation_stale_v29"]=False
    st.session_state["review_source_mode_v292"]="Imported clone vector"


def _send_current_clone_to_final_review():
    src=st.session_state.get("construct")
    if not src:
        return
    st.session_state["review_incoming_construct_v292"]=copy.deepcopy(src)
    st.session_state["review_incoming_circular_v292"]=bool(st.session_state.get("cloning_circular",True))
    handoff=st.session_state.get("restriction_ligation_input_v281") or {}
    st.session_state["review_incoming_digest_v292"]=copy.deepcopy(handoff.get("digest"))
    st.session_state["review_incoming_fragment_v292"]=handoff.get("fragment_id")
    st.session_state["review_construct_name_v2150"]="Final cloned construct"
    _load_newly_cloned_vector_into_review()
    st.session_state["workflow_tabs"]=TAB_CONSTRUCT
    _request_scroll_top()


def _stay_in_final_review(section: str | None = None):
    st.session_state["workflow_tabs"]=TAB_CONSTRUCT
    if section:
        mapping={
            "Translate cloned vector and verify":"dna",
            "Annotate final Vector":"annotate",
            # Backward-compatible callback names from 2.9/2.10.
            "2 · DNA and translation review":"dna",
            "3 · Annotation":"annotate",
            "4 · Final annotated plasmid map":"annotate",
        }
        st.session_state["review_analysis_section_v210"]=mapping.get(section,section)


def _continue_to_suggested_primers():
    st.session_state["workflow_tabs"]=TAB_PRIMERS
    _request_scroll_top()


def _review_apply_auto_annotations_v293():
    cr=st.session_state.get("review_construct_v29")
    if not cr:
        return
    cr=copy.deepcopy(cr)
    goi_name=str(st.session_state.get("review_auto_goi_name_v293") or (cr.metadata or {}).get("goi_name") or "GOI").strip() or "GOI"
    before=len(cr.features or [])
    cr.features=metadata_auto_annotations(cr,goi_name)
    cr.metadata=dict(cr.metadata or {})
    cr.metadata["goi_name"]=goi_name
    st.session_state["review_construct_v29"]=cr
    added=max(0,len(cr.features or [])-before)
    if cr.left_junction is not None and cr.right_junction is not None:
        st.session_state["review_annotation_message_v292"]=("success",f"Source annotations retained and GOI region annotated as '{goi_name}'. {added} new feature(s) added.")
    else:
        st.session_state["review_annotation_message_v292"]=("success",f"Source-file metadata retained. {added} new feature(s) added; no CloneOne ligation boundaries were available for an automatic GOI region.")
    st.session_state["review_annotation_stale_v29"]=False
    _stay_in_final_review("Annotate final Vector")


def _review_add_manual_annotation_v292():
    cr=st.session_state.get("review_construct_v29")
    if not cr:
        return
    label=str(st.session_state.get("review_ann_label_v29","") or "").strip()
    start=int(st.session_state.get("review_ann_start_v29",1) or 1)
    end=int(st.session_state.get("review_ann_end_v29",len(cr.sequence)) or len(cr.sequence))
    if not label:
        st.session_state["review_annotation_message_v292"]=("error","Enter a feature label.")
    elif end < start:
        st.session_state["review_annotation_message_v292"]=("error","End must be at or after start.")
    else:
        strand=-1 if str(st.session_state.get("review_ann_strand_v29","")).startswith("Reverse") else 1
        feature_type=st.session_state.get("review_ann_type_v29","misc_feature")
        start0=start-1; end0=end
        cr=copy.deepcopy(cr)
        cr.features=merge_features(cr.features or [],[{
            "type":feature_type,"start":start0,"end":end0,"strand":strand,"label":label,
            "parts":[{"start":start0,"end":end0,"strand":strand}],"qualifiers":{},
        }])
        st.session_state["review_construct_v29"]=cr
        st.session_state["review_annotation_message_v292"]=("success",f"Annotation '{label}' added.")
    _stay_in_final_review("Annotate final Vector")


def _load_uploaded_record_into_review(record, sequence):
    review=construct_from_record(record,sequence)
    if not review.success:
        return
    st.session_state["review_construct_v29"]=review
    st.session_state["review_original_v29"]=copy.deepcopy(review)
    st.session_state["review_history_v29"]=[]
    st.session_state["review_circular_v29"]=str(record.get("topology","linear")).lower()=="circular"
    st.session_state["review_translation_snapshot_v29"]=review.sequence
    st.session_state["review_six_frames_v29"]=six_frame_translations(review.sequence)
    st.session_state["review_translation_stale_v29"]=False
    st.session_state["review_annotation_stale_v29"]=False
    st.session_state["review_construct_name_v2150"]=str(record.get("name") or "Final cloned construct")
    st.session_state["review_source_mode_v292"]="Direct upload or pasted sequence"


def _send_review_to_verification():
    review=st.session_state.get("review_construct_v29")
    if not review:
        return
    st.session_state["construct"]=copy.deepcopy(review)
    st.session_state["expected"]=review.sequence
    st.session_state["cloning_circular"]=bool(st.session_state.get("review_circular_v29",True))
    st.session_state["workflow_tabs"]=TAB_VERIFICATION
    _request_scroll_top()


def _workspace_root():
    raise RuntimeError("Project storage is unavailable in the public deployment.")


def _available_projects():
    return []


def _active_project_name():
    return None


def _project_file_editor(category,key_prefix,label,feature_selection=False):
    st.info("Project-file input is unavailable in the public beta. Paste or upload the sequence instead.")
    return "",None


def _save_to_cloneone_panel(sequence,suggested_filename,category,key_prefix,header=None):
    if not sequence:
        return
    st.caption("Project saving is disabled in the public beta. Use the download controls to keep this result.")

if not DIRECT_TOOL_ROUTE:
    with st.sidebar:
        st.markdown(f"**CloneOne {__version__}**")
        st.caption("Tools workspace · Cloning Workflow")
        st.caption("Public research beta · no login · memory-only session")
        if EMBEDDED_SHELL:
            st.button(
                "Back to Tools",
                icon=":material/arrow_back:",
                width="stretch",
                key="cloning_tools_back_v2137",
                on_click=_return_to_tools,
            )
        st.button(
            "Clear all session data",
            icon=":material/delete_sweep:",
            width="stretch",
            key="cloning_tools_clear_session_v2140",
            on_click=_reset_all_analysis,
        )
        st.divider()

if st.session_state.get("workflow_tabs") not in WORKFLOW_TABS:
    st.session_state["workflow_tabs"]=TAB_EXPRESSION

def _primer_anatomy_html(ladder, enzyme_name, site, frame_bases, annealing):
    parts = [
        ("Ladder", ladder, "#DCE6F1", "#1F4E78"),
        (enzyme_name, site, "#FCE4D6", "#C65911"),
    ]
    if frame_bases:
        parts.append(("Frame bases", frame_bases, "#E2F0D9", "#548235"))
    parts.append(("Complementary sequence", annealing, "#FFF2CC", "#7F6000"))
    blocks=[]
    for label,seq,bg,fg in parts:
        blocks.append(
            f'<span style="display:inline-block;vertical-align:top;margin:2px 4px 8px 0">'
            f'<small style="display:block;font-family:sans-serif;font-weight:700;color:#444;margin-bottom:3px">{html.escape(label)}</small>'
            f'<span style="display:block;padding:8px 10px;border-radius:6px;background:{bg};color:{fg};'
            f'font-family:monospace;font-weight:700">{html.escape(seq)}</span></span>'
        )
    final=(ladder+site+frame_bases+annealing).upper()
    return '<div>'+''.join(blocks)+f'<div style="margin-top:6px"><b>Final cloning primer (5′→3′)</b><br><code>{html.escape(final)}</code></div></div>'


def _primer_pair_guidance_table(for_ann, rev_ann):
    g=primer_annealing_guidance(for_ann,rev_ann)
    return pd.DataFrame([
        {"Polymerase / mix":"Standard Taq — starting estimate","Annealing temperature (°C)":round(g["taq_start_c"],1),"Basis":"~5°C below lower matched-region Tm; optimize by gradient when needed"},
        {"Polymerase / mix":"Phusion High-Fidelity — starting estimate","Annealing temperature (°C)":round(g["phusion_hf_start_c"],1),"Basis":"Matched-region Tm; classic Phusion is not a universal 60°C system"},
        {"Polymerase / mix":"Platinum SuperFi II","Annealing temperature (°C)":60.0,"Basis":"Universal 60°C starting annealing for most primers"},
    ])


def _cloning_export_row(name,direction,full,ladder,enzyme,site,annealing,guidance,notes=""):
    return {
        "Primer ID":name,
        "Category":"Cloning",
        "Purpose":"Restriction-cloning primer with 5′ ladder + recognition site + construct-complementary region",
        "Direction":direction,
        "Sequence 5′→3′":full,
        "Ladder / clamp":ladder,
        "Restriction enzyme":enzyme,
        "Restriction site":site,
        "Gene/template annealing region":annealing,
        "Template position":"Insert terminus",
        "Annealing Tm (°C)":round(guidance["forward_tm"] if direction=="Forward" else guidance["reverse_tm"],2),
        "GC (%)":round(gc_percent(annealing),1),
        "Taq start Ta (°C)":round(guidance["taq_start_c"],1),
        "Phusion HF start Ta (°C)":round(guidance["phusion_hf_start_c"],1),
        "Platinum SuperFi II Ta (°C)":60.0,
        "Expected product (bp)":"",
        "Notes":notes,
    }


def _feature_display_name(feature):
    return feature.get("label") or feature.get("type") or "unnamed feature"


def _feature_range_text(feature):
    parts=feature.get("parts") or []
    if not parts:
        return f"{int(feature.get('start',0))+1}-{int(feature.get('end',0))}"
    ranges=[]
    for part in parts:
        ranges.append(f"{int(part.get('start',0))+1}-{int(part.get('end',0))}")
    return "; ".join(ranges)


def _show_sequence_import_warning(record):
    """Show only actionable sequence-import warnings to end users.

    Verified native SnapGene files can legitimately need an internal fallback
    parser for legacy/cache packets.  Those diagnostics are useful for tests and
    debugging, but they should not be shown when the DNA and annotations were
    recovered successfully.  Keep a concise warning only when metadata recovery
    is genuinely incomplete.
    """
    snapgene_meta=(record or {}).get("snapgene") or {}
    is_native_snapgene=bool(snapgene_meta.get("native_binary"))

    parse_warning=str((record or {}).get("parse_warning") or "").strip()
    if parse_warning and not is_native_snapgene:
        st.warning(parse_warning)

    if not is_native_snapgene:
        return

    annotation_warning=str(snapgene_meta.get("annotation_warning") or "").strip()
    if not annotation_warning:
        return

    serious_markers=(
        "some/all SnapGene metadata could not be recovered",
        "annotations could not be decoded",
    )
    if any(marker in annotation_warning for marker in serious_markers):
        st.warning(
            "DNA sequence loaded correctly, but some source annotations could not be recovered."
        )


def _parse_dna_entry(text,record=None,name="pasted_sequence"):
    try:
        return parse_single_nucleotide_input(text,record=record,name=name)
    except ValueError as exc:
        st.error(str(exc))
        return "",None


def _uploaded_sequence_editor(uploaded_file,key_prefix,feature_selection=True,label="Imported sequence",editable=True):
    if uploaded_file is None:
        return "",None
    try:
        records=parse_sequence_upload(uploaded_file)
    except Exception as exc:
        _workflow_error(f"Could not read {uploaded_file.name}: {exc}", "Reset this window")
        if str(getattr(uploaded_file,"name","")).lower().endswith(".dna"):
            st.caption("SnapGene .dna files are binary annotated-plasmid files. Exported FASTA/GenBank files should use their matching extension instead of .dna.")
        return "",None
    if not records:
        _workflow_error("No DNA sequence could be read from this file.", "Reset this window")
        return "",None

    record_index=0
    if len(records)>1:
        record_index=st.selectbox(
            "Sequence record",
            range(len(records)),
            format_func=lambda i:f"{records[i]['name']} — {len(records[i]['sequence']):,} bp",
            key=f"{key_prefix}_record",
        )
    record=records[int(record_index)]
    selected_seq=record["sequence"]
    selected_feature=None
    features=record.get("features",[]) or []
    cds_features=[f for f in features if str(f.get("type","")).lower()=="cds"]

    _show_sequence_import_warning(record)

    if features:
        with st.expander(f"Source annotations ({len(features)})"):
            rows=[]
            for feature in features:
                quals=feature.get("qualifiers",{}) or {}
                detail=(quals.get("product") or quals.get("gene") or quals.get("note") or [""])[0]
                rows.append({
                    "Name":_feature_display_name(feature),
                    "Type":feature.get("type",""),
                    "Range":_feature_range_text(feature),
                    "Direction":"←" if int(feature.get("strand",1) or 1)==-1 else "→",
                    "Description":str(detail),
                })
            st.dataframe(pd.DataFrame(rows),width="stretch",hide_index=True)
            st.caption("Annotations are read from the source file; FASTA/plain-text files normally do not contain this feature information.")

    if feature_selection and cds_features:
        choices=[None]+cds_features
        feature_i=st.selectbox(
            "Use whole record or annotated CDS",
            range(len(choices)),
            format_func=lambda i:(
                "Whole record" if i==0 else
                f"CDS: {_feature_display_name(choices[i])} ({_feature_range_text(choices[i])})"
            ),
            key=f"{key_prefix}_feature",
        )
        if int(feature_i)>0:
            selected_feature=choices[int(feature_i)]
            selected_seq=extract_feature_sequence(record,selected_feature)
            st.caption(f"Selected annotated CDS: {_feature_display_name(selected_feature)} • {len(selected_seq):,} bp")

    record_view=copy.deepcopy(record)
    record_view["selected_feature"]=selected_feature
    record_view["selected_sequence"]=selected_seq
    metadata=sequence_metadata(record_view)
    if metadata["gene_name"]:
        record_view["name"]=metadata["gene_name"]
    if not editable:
        record_view["sequence_edited"]=False
        return clean_sequence(selected_seq),record_view

    raw=uploaded_file.getvalue()
    signature=hashlib.sha1(raw).hexdigest()[:10]
    edited=st.text_area(
        label,
        value=selected_seq,
        height=180,
        key=f"{key_prefix}_editor_{signature}_{record_index}_{len(selected_seq)}",
        help="The imported sequence remains editable before analysis.",
    )
    cleaned=clean_sequence(edited)
    record_view["sequence_edited"]=(cleaned!=selected_seq)
    if record_view["sequence_edited"] and features and selected_feature is None:
        st.warning("The sequence was edited after importing an annotated file. Source feature coordinates may no longer match the edited sequence.")
    return cleaned,record_view


def _sequence_input_control(label,key_prefix,default="",height=140,feature_selection=False,project_category=None):
    """Single DNA entry field with an optional file uploader; no Paste/Edit mode tab."""
    text_key=f"{key_prefix}_text"
    open_key=f"{key_prefix}_upload_open_v2123"
    load_sig_key=f"{key_prefix}_upload_sig_v2123"
    if text_key not in st.session_state and default:
        st.session_state[text_key]=default

    st.button(
        "Upload your sequence file",
        key=f"{key_prefix}_show_upload_v2123",
        type="secondary",
        on_click=_set_state_value,
        args=(open_key,not bool(st.session_state.get(open_key,False))),
    )
    if st.session_state.get(open_key,False):
        uploaded=limited_file_uploader(
            label,
            role="insert",
            slot=f"{key_prefix}_upload_slot_v2140",
            type=SEQUENCE_UPLOAD_EXTENSIONS,
            key=f"{key_prefix}_upload",
            label_visibility="collapsed",
            help="Supported: FASTA, .txt/.seq, GenBank/ApE, EMBL and native SnapGene .dna.",
        )
        file_seq,_record=_uploaded_sequence_editor(
            uploaded,f"{key_prefix}_file",feature_selection=feature_selection,label=label,editable=False
        )
        if uploaded is not None and file_seq:
            sig=hashlib.sha1(uploaded.getvalue()).hexdigest()
            if st.session_state.get(load_sig_key)!=sig:
                st.session_state[text_key]=file_seq
                st.session_state[load_sig_key]=sig
                st.session_state[key_prefix+"_source_record"]=_record

    pasted=st.text_area(
        label, height=height, key=text_key, label_visibility="collapsed",
        placeholder="Paste your DNA sequence here...",
    )
    sequence,record=_parse_dna_entry(pasted,st.session_state.get(key_prefix+"_source_record"),label)
    if sequence:
        record=render_legacy_identity_summary(sequence,record,key_prefix=key_prefix+"_identity")
        st.session_state[key_prefix+"_source_record"]=record
    return sequence


active_workflow_tab=_workflow_nav()
_scroll_to_top_if_requested()

if active_workflow_tab==TAB_INPUTS:
    cloning_settings={k:st.session_state[k] for k in st.session_state if
        k in {'vector_sequence_input','insert_sequence_input','vector_name_v293','insert_name_v293','cloning_method_v27','cloning_circular'}
        or k.startswith(('gg_','gibson_','homology_','restriction_left','restriction_right'))}
    invalidate_changed(st.session_state,'cds_clone_dependency_signature',fingerprint(cloning_settings),
        exact=('construct','original_construct','cloning_primer_rows','primers'))

if active_workflow_tab==TAB_RNA_EXPRESSION:
    render_rna_expression_cloning_tool()

elif active_workflow_tab==TAB_EXPRESSION:
    title_left,title_mid,title_right=st.columns([1.05,4.2,1.45])
    with title_mid:
        st.markdown("<h2 style='text-align:center;margin:.15rem 0 .4rem 0;'>GOI Optimization Tool</h2>",unsafe_allow_html=True)
    with title_right:
        st.button("Reset GOI Optimization Tool",width="stretch",on_click=_reset_optimize_goi,key="reset_optimize_goi_v210")

    # Read the current widget-backed sequence before drawing the settings panel.
    # Streamlit updates session_state before each rerun, so settings can react to
    # the current sequence even though the large sequence editor is rendered below.
    _expr_record=None
    expr_input,_expr_record=_parse_dna_entry(st.session_state.get("expr_cds",""),st.session_state.get("expr_loaded_record_v2124"))
    cached_record=st.session_state.get("expr_loaded_record_v2124")
    cached_sequence=st.session_state.get("expr_loaded_sequence_v2124","")
    if cached_record and expr_input and expr_input==cached_sequence:
        _expr_record=copy.deepcopy(cached_record)

    expr_ok=False
    native_stop_present=False
    current_start="—"
    if expr_input:
        expr_ok=(len(expr_input)%3==0 and all(b in "ACGT" for b in expr_input))
        native_stop_present=expr_input.endswith(("TAA","TAG","TGA"))
        current_start=expr_input[:3] if len(expr_input)>=3 else "—"

    # ------------------------------ OPTIMIZATION SETTINGS ------------------------------
    with st.container(border=True):
        st.markdown("### GOI optimization for expression")
        st.caption(
            "Configure the biological design choices first. All optimization controls stay above the sequence workspace, "
            "similar to a dedicated codon-optimization instrument while preserving CloneOne's full scientific options."
        )

        host_col,start_col,codon_col=st.columns([1.15,1.15,1.3],gap="large")
        with host_col:
            st.markdown("### Select Hosts")
            donor_group=st.selectbox("GOI donor host",DONOR_GROUPS,key="donor_group")
            recipient=recipient_selector("expr_recipient",host_key="expr_host_v22")
            expression_host=recipient["name"]
            transition=donor_expression_transition(donor_group,expression_host,recipient)
            st.caption(transition["explanation"])

        with start_col:
            st.markdown("### Start / Stop codons")
            start_choice=_mouse_choice(
                "Start-codon action",
                ["Keep original","ATG as start"],
                "start_codon_v22",
                default="Keep original",
                columns=1,
                help_text="ATG normalization is an explicit design action, separate from codon optimization.",
            )
            remove_terminal_stop=st.checkbox(
                "Remove terminal stop codon",
                value=False,
                disabled=bool(expr_input) and not native_stop_present,
                key="remove_target_stop_v22",
                help="Use this when translation must continue into a C-terminal tag/fusion.",
            )
            st.caption(f"Current first codon: {current_start}")
            if expr_input and current_start=="ATG":
                st.success("GOI already begins with ATG. Selecting ATG as start will not add a second ATG.")
            elif expr_input and current_start!="ATG":
                st.warning(f"The GOI starts with {current_start}, not ATG. Choose ATG as start only when that is intended for the expression construct.")
            if expr_input:
                st.caption("Terminal stop detected." if native_stop_present else "No terminal stop codon detected.")

        host_pref_name = recipient.get("profile", "")
        preferred_map=PREFERRED.get(host_pref_name, {})
        n_opts=component_options_for_host(expression_host,"N",recipient)
        c_opts=component_options_for_host(expression_host,"C",recipient)
        for key, available in [("n_components_v22",n_opts),("c_components_v22",c_opts)]:
            if key in st.session_state:
                st.session_state[key]=[v for v in st.session_state[key] if v in available]
        component_custom={}

        with codon_col:
            st.markdown("### Optimize Codons")
            five_prime_enabled=st.checkbox(
                "Adapt the early coding region for the expression host",
                value=False, help="Optional synonymous early-CDS design. It does not add a signal peptide or validate a secretion leader.",
                key="five_prime_enabled_v22")
            codon_labels=[
                "Keep original codons",
                "Change poor-fit codons only",
                "Balanced optimization",
                "Strong optimization",
            ]
            codon_map={
                "Keep original codons":"No codon changes",
                "Change poor-fit codons only":"Replace disfavored codons only",
                "Balanced optimization":"Balanced optimization",
                "Strong optimization":"Strong optimization",
            }
            codon_label=_mouse_choice(
                "Codon strategy",
                codon_labels,
                "codon_strategy_v22",
                default="Balanced optimization",
                columns=1,
            )
            rare_mode=codon_map[codon_label]
            if codon_label=="Strong optimization":
                st.warning("Strong optimization makes the largest synonymous change set and should be chosen deliberately rather than used as the default.")
            gc_lo,gc_hi=st.slider("Target GC range (%)",20,80,(40,65),key="gc_v22")
            with st.expander("Documented codon-frequency table (optional)"):
                frequency_text=st.text_area("Host codon-frequency JSON",key="expr_frequency_table",
                    help="Include host, source, release, genetic_code and all sense-codon frequencies. The host must match the selected recipient exactly.")

        st.divider()
        tag_col,restriction_col=st.columns([1.45,1],gap="large")
        with tag_col:
            st.markdown("### Add Tags")
            t1c,t2c=st.columns(2)
            n_selected=t1c.multiselect("N-terminal",n_opts,key="n_components_v22")
            c_selected=t2c.multiselect("C-terminal",c_opts,key="c_components_v22")
            if n_selected:
                st.caption("For an N-terminal fusion, the translation start belongs to the complete fusion and the GOI's original start is not duplicated internally.")
            if c_selected and native_stop_present and not remove_terminal_stop:
                st.warning("A C-terminal tag/fusion requires removal of the GOI terminal stop codon before translation can continue into the tag.")

            all_selected=list(dict.fromkeys(n_selected+c_selected))
            if all_selected:
                with st.expander("Optional component sequence details"):
                    for name in all_selected:
                        meta=COMPONENT_LIBRARY[name]
                        st.markdown(f"**{name}** — {meta.get('source_note','')}")
                        if meta.get("requires_user_sequence"):
                            caa=st.text_input(f"{name}: verified protein sequence (optional if DNA supplied)",key=f"aa_v22_{name}")
                            cdna=st.text_area(f"{name}: verified DNA sequence (optional if protein supplied)",height=70,key=f"dna_v22_{name}")
                            if cdna.strip():
                                cdna, component_record = _parse_dna_entry(cdna, name=name)
                                if cdna:
                                    render_legacy_identity_summary(cdna, component_record,
                                        key_prefix="expr_component_"+name, name=name, editable_name=False)
                            component_custom[name]=(caa,cdna)

            final_stop=_mouse_choice(
                "Stop codon at the end of the final construct",
                ["Host preferred","TAA","TAG","TGA","No stop codon"],
                "final_stop_v22",
                default="Host preferred",
                columns=3,
            )

        with restriction_col:
            st.markdown("### Restriction sites to avoid")
            st.caption("Avoid selected recognition sites during synonymous recoding where sequence constraints permit.")
            avoid_sites=st.multiselect(
                "Restriction sites to avoid",
                list(RESTRICTION_SITES.keys()),
                default=["NcoI","NdeI","EcoRI","BamHI","XhoI","NheI","HindIII","BsaI","BsmBI"],
                key="avoid_v22",
            )
            st.caption("'Poor-fit' uses CloneOne's host-preference heuristic; it is not a formal rare-codon frequency database.")

    # ------------------------------ SEQUENCE WORKSPACE ------------------------------
    with st.container(border=True):
        st.markdown("### Input your GOI")
        st.caption("Paste DNA or load an annotated sequence file. The sequence editor is intentionally below all optimization settings.")

        upload_col,name_col=st.columns([1,1.45],gap="large")
        with upload_col:
            expr_upload_open=bool(st.session_state.get("expr_upload_open_v2123",False))
            st.button(
                "Upload your sequence file",
                key="expr_upload_toggle_v2123",
                type="secondary",
                width="stretch",
                on_click=_set_state_value,
                args=("expr_upload_open_v2123",not expr_upload_open),
            )
            if expr_upload_open:
                expr_file=limited_file_uploader(
                    "GOI sequence file",
                    role="insert",
                    slot="expression_goi_upload_v2140",
                    type=SEQUENCE_UPLOAD_EXTENSIONS,
                    key=f"expr_sequence_upload_{int(st.session_state.get('expr_input_epoch_v2127',0))}",
                    label_visibility="collapsed",
                    help="Supported: FASTA, plain text, GenBank/NCBI flat files, EMBL, and SnapGene .dna.",
                )
                file_seq,uploaded_record=_uploaded_sequence_editor(
                    expr_file,"expr_upload",feature_selection=True,label="GOI sequence",editable=False
                )
                if expr_file is not None and file_seq:
                    sig=hashlib.sha1(expr_file.getvalue()).hexdigest()
                    current_expr=clean_sequence(st.session_state.get("expr_cds", ""))
                    if st.session_state.get("expr_upload_loaded_sig_v2123")!=sig or not current_expr:
                        st.session_state["expr_cds"]=file_seq
                        st.session_state["expr_upload_loaded_sig_v2123"]=sig
                        st.session_state["expr_loaded_sequence_v2124"]=file_seq
                        st.session_state["expr_loaded_record_v2124"]=copy.deepcopy(uploaded_record)
                        st.rerun()
                    _expr_record=uploaded_record
                    st.session_state["expr_loaded_sequence_v2124"]=file_seq
                    st.session_state["expr_loaded_record_v2124"]=copy.deepcopy(uploaded_record)

        detected_goi_name=suggested_gene_name(_expr_record)
        goi_name_sig=hashlib.sha1((expr_input+"|"+detected_goi_name).encode()).hexdigest() if expr_input else ""
        if goi_name_sig and st.session_state.get("expr_goi_name_sig_v293")!=goi_name_sig:
            st.session_state["expr_goi_name_v293"]=detected_goi_name
            st.session_state["expr_goi_name_sig_v293"]=goi_name_sig

        with name_col:
            goi_name=st.text_input(
                "GOI / gene name",
                key="expr_goi_name_v293",
                placeholder="e.g. fimH",
                help="Metadata is used when available. FASTA/TXT inputs without a useful gene name require a user-entered name.",
            )

        expr_text=st.text_area(
                "GOI DNA sequence",
                height=320,
                key="expr_cds",
                placeholder="Paste your DNA sequence here...",
            )
        expr_input,_expr_record=_parse_dna_entry(expr_text,_expr_record)

        if expr_input:
            expr_fingerprint=hashlib.sha1(expr_input.encode()).hexdigest()
            previous_fingerprint=st.session_state.get("expr_input_fingerprint_v2124")
            if previous_fingerprint and previous_fingerprint!=expr_fingerprint:
                _invalidate_expression_results_for_new_input()
            st.session_state["expr_input_fingerprint_v2124"]=expr_fingerprint

        cached_record=st.session_state.get("expr_loaded_record_v2124")
        cached_sequence=st.session_state.get("expr_loaded_sequence_v2124","")
        if cached_record and expr_input==cached_sequence:
            _expr_record=copy.deepcopy(cached_record)
        if _expr_record and expr_input and expr_input!=_expr_record.get("selected_sequence",_expr_record.get("sequence","")):
            st.caption("The DNA text was edited after file import; verify source annotations before relying on their coordinates.")
        if expr_input and not str(goi_name or "").strip():
            st.warning("No usable GOI name was found in the input metadata. Enter the GOI name before optimization, for example fimH.")

        rna_guard_document=_rna_guardrail_document(expr_input,_expr_record) if expr_input else None
        rna_guard=lightweight_rna_detection(rna_guard_document) if rna_guard_document else None
        if rna_guard and rna_guard.get("is_rna_like"):
            st.warning(
                "RNA sequence or RNA-gene evidence was detected. GOI Optimization is the CDS expression workflow and will not optimize functional RNA. "
                "Use RNA Expression Cloning for rRNA, tRNA, snRNA, snoRNA and other RNA-expression designs."
            )
            st.caption(
                f"RNA evidence: {rna_guard.get('rna_class') or 'RNA'} — {rna_guard.get('subtype') or 'unresolved'} · "
                f"{rna_guard.get('confidence')}"
            )
            st.button(
                "Open RNA Expression Cloning",
                width="stretch",
                key="expr_open_rna_expression_v110",
                on_click=_open_rna_expression_from_cds,
                args=(rna_guard_document,rna_guard),
            )

        expr_ok=False
        native_stop_present=False
        current_start="—"
        if expr_input:
            expr_ok=(len(expr_input)%3==0 and all(b in "ACGT" for b in expr_input) and not bool(rna_guard and rna_guard.get("structural_rna_likely")))
            native_stop_present=expr_input.endswith(("TAA","TAG","TGA"))
            current_start=expr_input[:3] if len(expr_input)>=3 else "—"
        gc_now=(100.0*(expr_input.count("G")+expr_input.count("C"))/len(expr_input)) if expr_input else 0.0
        if expr_input:
            _expr_record=render_legacy_identity_summary(expr_input,_expr_record,key_prefix="expr_input_metadata",name=goi_name,editable_name=False)
        if expr_input and not expr_ok:
            st.error("Enter an A/C/G/T coding sequence whose length is divisible by 3.")

        preflight=None
        if expr_input and recipient["status"]=="resolved":
            preflight_identity=fingerprint(expr_input,donor_group,recipient,_expr_record)
            cached=st.session_state.get('expr_preflight_cache',{})
            if cached.get('identity')!=preflight_identity:
                cached={'identity':preflight_identity,'result':inspect_expression_input(expr_input,donor_group=donor_group,recipient=recipient,source_record=_expr_record)}
                st.session_state['expr_preflight_cache']=cached
            preflight=cached['result']
            with st.expander("Sequence checks before optimization",expanded=True):
                for reason in preflight["blockers"]: st.error(reason)
                if preflight["findings"]: st.dataframe(preflight["findings"],hide_index=True,width="stretch")
                st.caption(preflight["scope"])
            if preflight["blockers"]: expr_ok=False
        from cloneone.services.analysis_identity import fingerprint, invalidate_changed
        request_identity=fingerprint(expr_input,goi_name,_expr_record,recipient,donor_group,start_choice,
            remove_terminal_stop,five_prime_enabled,rare_mode,n_selected,c_selected,component_custom,final_stop,gc_lo,gc_hi,avoid_sites,frequency_text)
        had_prior_request='expr_request_identity' in st.session_state
        changed_request=invalidate_changed(st.session_state,"expr_request_identity",request_identity,
            exact=("expr_design_v22","expr_opt_v22","expr_assess_v22","expr_buffers_v22"))
        if had_prior_request and changed_request:
            _invalidate_expression_results_for_new_input()
        action_space,action_col=st.columns([4.2,1.3])
        with action_col:
            run_design=st.button("OPTIMIZE GOI",type="primary",key="run_expression_v210",width="stretch",disabled=recipient["status"]!="resolved")

    if run_design:
        if not expr_ok:
            _workflow_error("Enter a valid CDS before running expression design.", "Reset GOI Optimization Tool")
        elif not str(goi_name or "").strip():
            _workflow_error("Enter the GOI / gene name before running expression design.", "Reset GOI Optimization Tool")
        elif c_selected and native_stop_present and not remove_terminal_stop:
            _workflow_error("Remove the target stop codon before adding a C-terminal tag/component.", "Reset GOI Optimization Tool")
        else:
            try:
                n_component_specs=[]
                c_component_specs=[]
                for name in n_selected:
                    aa,dna=component_custom.get(name,("",""))
                    n_component_specs.append({"name":name,"protein_seq":aa,"dna_seq":dna})
                for name in c_selected:
                    aa,dna=component_custom.get(name,("",""))
                    c_component_specs.append({"name":name,"protein_seq":aa,"dna_seq":dna})

                expression_result=run_expression_design(ExpressionDesignRequest(
                    target_cds=expr_input,
                    donor_group=donor_group,
                    expression_host=expression_host,
                    host_profile=host_pref_name,
                    recipient=recipient,
                    source_record=_expr_record,
                    codon_frequencies=json.loads(frequency_text) if frequency_text.strip() else None,
                    five_prime_enabled=five_prime_enabled,
                    codon_strategy=rare_mode,
                    n_components=n_component_specs,
                    c_components=c_component_specs,
                    start_codon_action="Use ATG" if start_choice=="ATG as start" else "Keep original",
                    native_stop_action="Remove native stop" if remove_terminal_stop else "Keep native stop",
                    final_stop_codon=final_stop,
                    target_gc=(int(gc_lo),int(gc_hi)),
                    avoid_sites=list(avoid_sites),
                ))
                design=expression_result.design
                opt=expression_result.optimization
                assess=expression_result.assessment
                buffers=expression_result.buffer_guidance

                st.session_state["expr_design_v22"]=design
                st.session_state["expr_opt_v22"]=opt
                st.session_state["expr_assess_v22"]=assess
                st.session_state["expr_buffers_v22"]=buffers
                st.session_state["expr_host_selected_v22"]=expression_host
                st.session_state["expr_input_snapshot_v22"]=expr_input
                st.session_state["expression_goi_name_v293"]=str(goi_name).strip()
                cached_record=st.session_state.get("expr_loaded_record_v2124")
                cached_sequence=st.session_state.get("expr_loaded_sequence_v2124","")
                source_record=_expr_record or (cached_record if cached_record and expr_input==cached_sequence else None)
                st.session_state["expr_source_record_v293"]=copy.deepcopy(source_record) if source_record else {
                    "name":str(goi_name).strip(),"sequence":expr_input,"features":[],"topology":"linear","format":"Pasted DNA","source_filename":""
                }
            except Exception as exc:
                _workflow_error(str(exc), "Reset GOI Optimization Tool")

    design=st.session_state.get("expr_design_v22")
    opt=st.session_state.get("expr_opt_v22")
    assess=st.session_state.get("expr_assess_v22")
    buffers=st.session_state.get("expr_buffers_v22")
    snapshot=st.session_state.get("expr_input_snapshot_v22")

    # ------------------------------ OUTPUT ------------------------------
    if design and opt and assess and snapshot==expr_input:
        st.markdown("## Designed / optimized expression GOI")
        for w in design.warnings + list(opt.warnings or []):
            st.warning(w)
        if not opt.protein_unchanged:
            st.error("The final codon-optimization step changed the designed protein sequence. Do not use this sequence.")

        out_seq,out_profile=st.columns([1.35,1],gap="large")
        with out_seq:
            with st.container(border=True):
                st.markdown("### Output · Final coding sequence")
                st.markdown(
                    legend_html(["start_codon","codon_optimization","n_terminal_tag","c_terminal_tag","stop_codon"]),
                    unsafe_allow_html=True,
                )
                components.html(
                    final_construct_html(opt.optimized,design.design_changes,opt.changes),
                    height=500,scrolling=True,
                )
        with out_profile:
            with st.container(border=True):
                st.markdown("### Protein expression profile")
                props=assess["properties"]
                p1,p2=st.columns(2)
                p1.metric("Protein length",f'{props.get("length_aa",0)} aa')
                p2.metric("Molecular weight",f'{props.get("molecular_weight_kDa",0):.2f} kDa')
                p3,p4=st.columns(2)
                p3.metric("Theoretical pI",f'{props.get("theoretical_pI",0):.2f}')
                p4.metric("GRAVY",f'{props.get("gravy",0):.3f}')
                st.dataframe(
                    pd.DataFrame(assess["risks"],columns=["Check","Level","Interpretation"]),
                    width="stretch",hide_index=True,
                )
                for row in assess.get('recipient_analysis',[]):
                    st.write('• '+translate_ui(row['Finding'])+' '+translate_ui(row['Action']))

        full_rows=full_design_change_table_rows(design.design_changes,opt.changes)
        with st.expander("Optional design details"):
            details=_section_nav(
                [
                    ("buffer","Purification guide"),
                    ("changes","Modification log"),
                    ("metrics","Optimization details"),
                ],
                "expression_detail_section_v210",
                "buffer",
            )
            if details=="buffer":
                st.caption("Sequence-based starting guidance only; optimize experimentally for the actual protein and purification method.")
                if buffers:
                    st.dataframe(pd.DataFrame(buffers,columns=["Parameter","Starting suggestion","Rationale"]),width="stretch",hide_index=True)
                else:
                    st.info("No buffer guidance available for this sequence.")
            elif details=="changes":
                if full_rows:
                    st.dataframe(pd.DataFrame(full_rows),width="stretch",hide_index=True)
                else:
                    st.info("No sequence modifications were recorded.")
            else:
                st.write({
                    "Designed CDS before optimization (bp)":len(design.preoptimization_cds),
                    "Final CDS (bp)":len(opt.optimized),
                    "GC before optimization (%)":round(opt.original_gc,2),
                    "GC final (%)":round(opt.optimized_gc,2),
                    "Codons changed":f"{opt.changed_codons}/{opt.total_codons}",
                    "Protein preserved during codon optimization":bool(opt.protein_unchanged),
                })

        project_name=st.session_state.get("project_name","My cloning project")
        package=build_expression_package(
            project_name,expr_input,
            st.session_state.get("expr_host_selected_v22",expression_host),
            design,opt,assess,buffers or [],full_rows,
        )
        st.markdown("### Export Output")
        a_export,a_next=st.columns(2)
        with a_export:
            _cloning_download(st,
                "Download GOI expression report (.zip)",
                package,
                f"CloneOne_{VERSION_SLUG}_expression_report.zip",
                "application/zip",
                width="stretch",
            )
        with a_next:
            st.button(
                "Send optimized GOI → GOI Cloning Tool",
                key="send_v210",
                type="primary",
                width="stretch",
                on_click=_send_expression_to_inputs,
                args=(opt.optimized,),
            )
        _save_to_cloneone_panel(
            opt.optimized,
            f"{str(goi_name or 'goi')}_optimize_goi.fasta",
            "goi_sequences_files",
            "save_optimized_goi",
            header=f"{str(goi_name or 'goi')}_optimized_goi",
        )
        st.caption("The report contains DNA FASTA, protein FASTA, PDF, modification log, JSON summary and optional purification guidance.")
        st.markdown("### Method and References")
        with st.expander("Optimization method and limitations", expanded=False):
            st.markdown(
                "Codon changes and expression assessments are deterministic, sequence-derived design aids. "
                "They do not establish expression, folding, toxicity, regulatory suitability or experimental success."
            )

elif active_workflow_tab==TAB_INPUTS:
    reset_b,head_b=st.columns([1,5])
    reset_b.button("Reset GOI Cloning Tool",width="stretch",on_click=_reset_clone_tab,key="reset_clone_goi_v29")
    st.markdown("## Choose Cloning Method to Proceed")

    method=_mouse_choice(
        "",
        ["Restriction cloning","Gibson Assembly","Golden Gate","Homology / recombination"],
        "cloning_method_v27",
        default="Restriction cloning",
        columns=4,
    )
    st.session_state["cloning_method"]=method

    # Homology/recombination is intentionally independent of plasmid input.
    if method=="Homology / recombination":
        st.info("Homology/recombination starts from a linear targeting construct rather than requiring a plasmid/vector at the beginning. Homology-arm length and PCR-fragment overlap length are separate design variables.")
        recomb_section=_section_nav(
            [
                ("construct","Targeting construct"),
                ("soe","SOE-PCR primer plan"),
            ],
            "recombination_section_v210",
            "construct",
        )
        if recomb_section=="construct":
            a,b=st.columns(2)
            with a:
                st.markdown("**Left homology arm**")
                left_arm=_sequence_input_control("Left homology arm","left_homology_arm_v28",height=150)
                if left_arm:
                    st.caption(f"Left arm: {len(left_arm):,} bp")
            with b:
                st.markdown("**Right homology arm**")
                right_arm=_sequence_input_control("Right homology arm","right_homology_arm_v28",height=150)
                if right_arm:
                    st.caption(f"Right arm: {len(right_arm):,} bp")

            include_internal=st.checkbox(
                "Include GOI / selection marker inside homology arms",
                key="include_recomb_internal_v2131",
                value=bool(st.session_state.get("expression_insert_for_cloning","")),
                help="Turn this on when a GOI or selection-marker cassette should be placed between the left and right homology arms.",
            )
            payload=""
            if include_internal:
                st.markdown("**GOI / selection marker inside homology arms**")
                payload=_sequence_input_control(
                    "GOI / selection marker inside homology arms","recomb_payload_v28",
                    default=st.session_state.get("expression_insert_for_cloning",""),height=150,feature_selection=True,
                )
            else:
                st.session_state.pop("recomb_payload_v28_text",None)
                st.session_state.pop("recomb_payload_v28_upload_sig_v2123",None)
                st.session_state.pop("recomb_payload_v28_file_state",None)

            marker_seq=""
            marker_label="Selection marker"

            overlap_len=st.slider(
                "Adjacent-fragment overlap/tail length for SOE-PCR primer design",
                12,30,18,key="soe_overlap_v27",
                help="This controls the PCR overlap tail only. It is not the biological recombination homology-arm length.",
            )

            if st.button("Create joined targeting construct",type="primary",key="create_recomb_construct_v27"):
                design=design_recombination_construct(
                    left_arm,right_arm,payload,marker_seq,marker_label,overlap_len
                )
                st.session_state["recombination_design_v27"]=design

            design=st.session_state.get("recombination_design_v27")
            if design:
                if design.success:
                    st.success(f"Joined targeting construct created: {len(design.construct):,} bp")
                    st.dataframe(pd.DataFrame([
                        {"Fragment":f["name"],"Start":f["start"]+1,"End":f["end"],"Length (bp)":f["length"]}
                        for f in design.fragments
                    ]),width="stretch",hide_index=True)
                    st.text_area("Joined targeting construct sequence",design.construct,height=180,disabled=True,key="joined_recomb_view_v27")
                    _cloning_download(st,
                        "Download joined construct FASTA",
                        data=f">{st.session_state.get('project_name','CloneOne')}_targeting_construct\n{design.construct}\n",
                        file_name="targeting_construct.fasta",mime="text/plain",key="download_recomb_construct_v27",
                    )
                    _save_to_cloneone_panel(
                        design.construct,
                        f"{str(st.session_state.get('expr_goi_name_v293') or 'targeting')}_recombination_construct.fasta",
                        "cloned_sequences_files",
                        "save_recombination_construct",
                        header=f"{str(st.session_state.get('expr_goi_name_v293') or 'targeting')}_recombination_construct",
                    )
                    for note in design.notes:
                        st.caption(note)
                    st.button(
                        "Save construct and proceed to restriction cloning",
                        key="recomb_to_restriction_v27",
                        on_click=_send_recombination_to_restriction,
                        args=(design.construct,),
                    )
                else:
                    st.error(design.message)

        elif recomb_section=="soe":
            design=st.session_state.get("recombination_design_v27")
            if not design or not design.success:
                st.info("Create the joined targeting construct first. CloneOne will then generate outer and internal overlap-extension primer pairs for each component fragment.")
            else:
                st.markdown("#### Primers for component amplification and overlap-extension assembly")
                st.dataframe(pd.DataFrame(design.primers),width="stretch",hide_index=True)
                st.info(
                    "Concept: first amplify each component with the listed overlapping tails. The adjacent PCR products then share complementary junction sequences and can extend across one another; the full-length joined product is subsequently amplified with the outermost forward and reverse primers. Exact reaction volumes, cycle counts and annealing conditions should follow the high-fidelity polymerase and a validated SOE-PCR protocol rather than a fixed universal setting."
                )
                st.caption("The classical SOE-PCR literature supports complementary overlap tails and subsequent full-length amplification; CloneOne therefore treats 18 nt as a user-adjustable overlap default, not as a universal recombination-arm length.")

    else:
        vector=""
        insert=""
        vector_features=[]
        vector_record=None
        _insert_record=None
        topology="circular"

        vector_summary={}
        insert_summary={}
        sequence_notes=[]
        c1,c2=st.columns(2)
        with c1:
            st.markdown("### Plasmid / Vector")
            vector_upload_open=bool(st.session_state.get("vector_upload_open_v2123",False))
            st.button(
                "Upload your sequence file",
                key="vector_upload_toggle_v2123",
                type="secondary",
                on_click=_set_state_value,
                args=("vector_upload_open_v2123",not vector_upload_open),
            )
            if vector_upload_open:
                vf=limited_file_uploader(
                    "Plasmid / Vector",role="plasmid",slot="cloning_vector_upload_v2140",
                    type=SEQUENCE_UPLOAD_EXTENSIONS,key="vector_upload_v23",
                    help="SnapGene .dna is read as a native binary annotated plasmid. GenBank/ApE and EMBL annotations are retained; FASTA contains sequence only.",
                    label_visibility="collapsed",
                )
                file_vector,vector_record=_uploaded_sequence_editor(
                    vf,"vector_upload",feature_selection=False,label="Vector sequence",editable=False
                )
                if vf is not None and file_vector:
                    sig=hashlib.sha1(vf.getvalue()).hexdigest()
                    if st.session_state.get("vector_upload_loaded_sig_v2123")!=sig:
                        st.session_state["vector_sequence_input_v23"]=file_vector
                        st.session_state["vector_upload_loaded_sig_v2123"]=sig
                    vector_features=vector_record.get("features",[]) if vector_record else []
                    topology=(vector_record or {}).get("topology","linear")
                    if vector_record:
                        st.session_state["vector_source_record_v293"]=copy.deepcopy(vector_record)
            vector_text=st.text_area(
                "Plasmid / Vector DNA",height=180,key="vector_sequence_input_v23",
                label_visibility="collapsed",placeholder="Paste your DNA sequence here..."
            )
            vector,vector_record=_parse_dna_entry(vector_text,vector_record or st.session_state.get("vector_source_record_v293"),"vector")
            if vector:
                vector_record=render_legacy_identity_summary(vector,vector_record,key_prefix="vector_input_metadata")
                st.session_state["vector_source_record_v293"]=copy.deepcopy(vector_record)
            if vector and not st.session_state.get("vector_source_record_v293"):
                st.session_state["vector_source_record_v293"]={
                    "name":"pasted_vector","sequence":vector,"features":[],"topology":"circular" if topology=="circular" else "linear",
                    "format":"Pasted DNA","source_filename":""
                }
            if vector_record and vector!=vector_record.get("selected_sequence",vector_record.get("sequence","")):
                st.caption("The vector DNA was edited after import; verify annotation coordinates before using source metadata.")
            circular=st.checkbox("Circular plasmid/vector",value=topology=="circular",key="vector_circular_v23")
            if vector and st.session_state.get("vector_source_record_v293"):
                st.session_state["vector_source_record_v293"]["topology"]="circular" if circular else "linear"
            vok,_=validate_dna(vector) if vector else (False,"")
            if vok:
                source_vector_record=vector_record or st.session_state.get("vector_source_record_v293") or {}
                vector_features=source_vector_record.get("features",[]) or vector_features
                vector_name=str(source_vector_record.get("name") or "vector")
                vector_summary={
                    "Input":"Vector",
                    "Name":vector_name,
                    "Length (bp)":len(vector),
                    "GC (%)":round(gc_percent(vector),1),
                    "Topology":"Circular" if circular else "Linear",
                    "5′ codon":"—",
                    "3′ stop":"—",
                    "Frame":"—",
                    "Annotations":len(vector_features),
                }

        with c2:
            st.markdown("### Insert / GOI")
            if "insert_sequence_input" not in st.session_state:
                st.session_state["insert_sequence_input"]=st.session_state.get("expression_insert_for_cloning","")

            insert_upload_open=bool(st.session_state.get("insert_upload_open_v2123",False))
            st.button(
                "Upload your sequence file",key="insert_upload_toggle_v2123",type="secondary",width="stretch",
                on_click=_set_state_value,args=("insert_upload_open_v2123",not insert_upload_open),
            )

            if insert_upload_open:
                inf=limited_file_uploader(
                    "Insert / GOI",role="insert",slot="cloning_insert_upload_v2140",
                    type=SEQUENCE_UPLOAD_EXTENSIONS,key="insert_upload_v23",
                    help="FASTA/text provide sequence; GenBank/NCBI, ApE, EMBL and SnapGene .dna can also provide names and annotated features.",
                    label_visibility="collapsed",
                )
                file_insert,_insert_record=_uploaded_sequence_editor(
                    inf,"insert_upload",feature_selection=True,label="Insert sequence",editable=False
                )
                if inf is not None and file_insert:
                    sig=hashlib.sha1(inf.getvalue()).hexdigest()
                    if st.session_state.get("insert_upload_loaded_sig_v2123")!=sig:
                        st.session_state["insert_sequence_input"]=file_insert
                        st.session_state["insert_upload_loaded_sig_v2123"]=sig
            insert_text=st.text_area(
                "Insert / GOI DNA",height=180,key="insert_sequence_input",
                label_visibility="collapsed",placeholder="Paste your DNA sequence here..."
            )
            insert_raw,_insert_record=_parse_dna_entry(insert_text,_insert_record or st.session_state.get("insert_source_record_v293"))
            if _insert_record and insert_raw!=_insert_record.get("selected_sequence",_insert_record.get("sequence","")):
                st.caption("The GOI DNA was edited after import; verify annotation coordinates before using source metadata.")

            detected_insert_name=suggested_gene_name(_insert_record)
            if not detected_insert_name and insert_raw and insert_raw==st.session_state.get("expression_insert_for_cloning",""):
                detected_insert_name=str(st.session_state.get("expression_goi_name_v293","") or "")
            insert_name_sig=hashlib.sha1((insert_raw+"|"+detected_insert_name).encode()).hexdigest() if insert_raw else ""
            if insert_name_sig and st.session_state.get("insert_name_sig_v293")!=insert_name_sig:
                st.session_state["insert_name_v293"]=detected_insert_name
                st.session_state["insert_name_sig_v293"]=insert_name_sig
                if _insert_record:
                    st.session_state["insert_source_record_v293"]=copy.deepcopy(_insert_record)
            insert_name=st.text_input(
                "GOI / insert name",
                key="insert_name_v293",
                placeholder="e.g. fimH",
                help="Metadata-derived gene/CDS names are used when available. If the uploaded/pasted insert has no usable metadata, enter a name manually so CloneOne can annotate the final clone.",
            )
            if insert_raw:
                _insert_record=render_legacy_identity_summary(insert_raw,_insert_record,key_prefix="insert_input_metadata",name=insert_name,editable_name=False)
                st.session_state["insert_source_record_v293"]=copy.deepcopy(_insert_record)

            raw_iok,_=validate_dna(insert_raw) if insert_raw else (False,"")
            insert=insert_raw
            iok=raw_iok and bool(str(insert_name or "").strip())
            if insert_raw and raw_iok and not str(insert_name or "").strip():
                st.warning("Enter a GOI/insert name before creating the clone.")
            if raw_iok:
                boundary=None
                if all(base in "ACGT" for base in insert_raw):
                    boundary=coding_boundary_summary(insert_raw)
                    start_label=boundary["first_codon"] or "—"
                    stop_label=boundary["terminal_stop"] or "None"
                    if not boundary["canonical_start"]:
                        if boundary["alternative_start"]:
                            sequence_notes.append(f"GOI starts with {start_label} rather than canonical ATG; verify the expression-vector context.")
                        else:
                            sequence_notes.append("GOI does not begin with ATG; this can be intentional when the vector supplies an upstream start/fusion.")
                    if boundary["has_terminal_stop"]:
                        remove_vector_stop=st.checkbox(
                            f"Remove terminal stop codon ({stop_label}) for a vector-encoded C-terminal tag/fusion",
                            value=False,key="remove_insert_stop_v26",
                        )
                        if remove_vector_stop:
                            insert,removed_stop=remove_terminal_stop_codon(insert_raw)
                            st.success(f"{removed_stop} removed for cloning. Effective GOI length: {len(insert):,} bp.")
                    if not boundary["in_frame"]:
                        sequence_notes.append("GOI length is not divisible by 3; verify whether non-coding prefixes/overhangs are intentional.")
                    if boundary["internal_stop_positions"]:
                        sequence_notes.append(f"Internal in-frame stop codon(s) detected near nucleotide position(s): {', '.join(map(str,boundary['internal_stop_positions']))}.")
                else:
                    start_label="Ambiguous"
                    stop_label="Ambiguous"
                    sequence_notes.append("Ambiguous IUPAC bases limit start/stop translation checks; cloning remains available.")

                iok,_=validate_dna(insert)
                insert_summary={
                    "Input":"GOI",
                    "Name":str(insert_name or "GOI"),
                    "Length (bp)":len(insert),
                    "GC (%)":round(gc_percent(insert),1),
                    "Topology":"Linear",
                    "5′ codon":start_label,
                    "3′ stop":stop_label,
                    "Frame":"In frame" if boundary and boundary["in_frame"] else ("Check" if boundary else "—"),
                    "Annotations":len((_insert_record or {}).get("features",[])),
                }
                st.session_state["insert_for_cloning_v26"]=insert

        if vector_summary or insert_summary:
            if sequence_notes:
                with st.expander("Sequence integrity notes",expanded=False):
                    for note in sequence_notes:
                        st.markdown(f"- {note}")

        st.divider()
        new=None
        primer_map={}
        if not (vok and iok):
            st.info("Add a valid vector and insert to configure this cloning strategy.")
        elif method=="Restriction cloning":
            st.markdown("## Cloning workflow")

            steps=["1 · Strategy & sites","2 · Prepared insert","3 · Digested sequences","4 · Ligation & clone"]
            if st.session_state.get("restriction_step_v28") not in steps:
                st.session_state["restriction_step_v28"]=steps[0]
            nav_col,body_col=st.columns([1.25,4.75],gap="large",vertical_alignment="top")
            with nav_col:
                restriction_step=_mouse_choice("",steps,"restriction_step_v28",default=steps[0],columns=1)

            with body_col:
                if restriction_step==steps[0]:
                    st.markdown("### Strategy & restriction sites")
                    digest_mode_label=_mouse_choice("Restriction-cloning mode",["Double enzyme — directional","Single enzyme — non-directional"],"restriction_mode_v28",default="Double enzyme — directional",columns=2)
                    digest_mode="double" if digest_mode_label.startswith("Double") else "single"
                    names=conventional_site_addition_names()
                    st.caption(f"CloneOne scans against {len(ENZYMES):,} commercially listed enzymes from the installed Biopython/REBASE registry. {len(names):,} enzymes currently meet CloneOne's automatic conventional terminal-site-addition rules; other commercial cutters remain visible in the detection tables.")
                    if digest_mode=="double":
                        a,b=st.columns(2)
                        left=a.selectbox("5′ restriction enzyme",names,index=names.index("NcoI") if "NcoI" in names else 0,key="left_enzyme_v28")
                        right=b.selectbox("3′ restriction enzyme",names,index=names.index("XhoI") if "XhoI" in names else min(1,len(names)-1),key="right_enzyme_v28")
                    else:
                        left=st.selectbox("Restriction enzyme used at both GOI ends",names,index=names.index("NdeI") if "NdeI" in names else 0,key="single_enzyme_v28")
                        right=left

                    selected=list(dict.fromkeys([left,right]))
                    selected_rows=[]
                    for e in selected:
                        meta=ENZYMES[e]
                        selected_rows.append({
                            "Enzyme":e,"Recognition site":meta["site"],"Cut":meta["elucidate"],
                            "End type":meta["end_type"],"Overhang":meta["overhang"] or ("blunt" if meta["end_type"]=="blunt" else "sequence-dependent"),
                        })
                    st.dataframe(pd.DataFrame(selected_rows),width="stretch",hide_index=True)

                    check=validate_restriction_plan(vector,insert,left,right,digest_mode,circular)
                    st.markdown("#### First verification — original vector and GOI")
                    st.dataframe(pd.DataFrame([
                        {"Molecule":"Vector","Enzyme":e,"Site":ENZYMES[e]["site"],"Count":check.vector_counts.get(e,0),"Required":"exactly 1"}
                        for e in selected
                    ]+[
                        {"Molecule":"Original GOI","Enzyme":e,"Site":ENZYMES[e]["site"],"Count":check.insert_counts.get(e,0),"Required":"0 internal sites"}
                        for e in selected
                    ]),width="stretch",hide_index=True)
                    for msg in check.errors: st.error(msg)
                    for msg in check.warnings: st.warning(msg)
                    if check.valid:
                        st.success("First verification passed. The selected vector sites are unique and the original GOI has no internal copies of the selected sites.")

                    with st.expander("All commercially detected restriction sites in the vector and original GOI"):
                        vs=commercial_site_scan(vector,circular)
                        ins= commercial_site_scan(insert,False)
                        vcol,icol=st.columns(2)
                        with vcol:
                            st.markdown(f"**Vector — {len(vs)} enzyme(s) detected**")
                            st.dataframe(pd.DataFrame(vs),width="stretch",hide_index=True,height=330)
                        with icol:
                            st.markdown(f"**Original GOI — {len(ins)} enzyme(s) detected**")
                            st.dataframe(pd.DataFrame(ins),width="stretch",hide_index=True,height=330)
                        st.caption("Detection includes commercially listed enzymes with degenerate recognition sequences and enzymes that cut outside their recognition site. Those may be detectable here even when they are not eligible for automatic conventional primer-tail construction.")

                    plan_sig=hashlib.sha256((vector+"|"+insert+"|"+digest_mode+"|"+left+"|"+right+"|"+str(circular)).encode()).hexdigest()
                    if st.session_state.get("restriction_plan_sig_v28") not in (None,plan_sig):
                        for k in ["prepared_insert_v28","prepared_check_v28","restriction_digest_v28","selected_vector_fragment_v28","restriction_ligation_input_v281","restriction_ligation_v28"]:
                            st.session_state.pop(k,None)
                    st.session_state["restriction_plan_sig_v28"]=plan_sig
                    st.session_state["restriction_plan_v28"]={"mode":digest_mode,"left":left,"right":right,"valid":check.valid,"signature":plan_sig}
                    if check.valid:
                        st.button("Continue → Prepared insert",type="primary",width="stretch",on_click=_set_restriction_step,args=(steps[1],),key="restriction_step1_next_v28")

                elif restriction_step==steps[1]:
                    plan=st.session_state.get("restriction_plan_v28",{})
                    if not plan.get("valid"):
                        st.info("Complete a valid Strategy & sites plan first.")
                    else:
                        left=plan["left"];right=plan["right"];digest_mode=plan["mode"]
                        st.markdown("### Add restriction sites to create a new GOI amplification product")
                        st.caption("CloneOne adds recommended non-editable ladder/clamp bases plus the selected recognition sites. The ladders support end-proximal digestion and are outside the final restriction-cut GOI fragment.")
                        f_ann,r_ann=optimize_terminal_annealing_primers(insert,target_tm=60.0)
                        other_f=[] if digest_mode=="single" else [ENZYMES[right]["site"]]
                        other_r=[] if digest_mode=="single" else [ENZYMES[left]["site"]]
                        l1=suggest_ladder(ENZYMES[left]["site"],other_f,"",f_ann)
                        l2=suggest_ladder(ENZYMES[right]["site"],other_r,"",r_ann)
                        st.dataframe(pd.DataFrame([
                            {"Primer":"C-For","Recommended ladder":l1,"Restriction enzyme":left,"Site":ENZYMES[left]["site"],"GOI annealing region":f_ann},
                            {"Primer":"C-Rev","Recommended ladder":l2,"Restriction enzyme":right,"Site":ENZYMES[right]["site"],"GOI annealing region":r_ann},
                        ]),width="stretch",hide_index=True)
                        if st.button("Add selected restriction site(s) to insert",type="primary",key="prepare_insert_sites_v28"):
                            prepared=prepare_insert_with_restriction_sites(insert,left,right,digest_mode,l1,reverse_complement(l2))
                            st.session_state["prepared_insert_v28"]=prepared
                            second=verify_prepared_restriction_plan(vector,prepared,left,right,digest_mode,circular)
                            st.session_state["prepared_check_v28"]=second
                            _invalidate_restriction_ligation_handoff()
                            st.session_state.pop("restriction_digest_v28",None)
                            st.session_state.pop("selected_vector_fragment_v28",None)
                            fp=build_cloning_primer(f_ann,ENZYMES[left]["site"],l1,"")
                            rp=build_cloning_primer(r_ann,ENZYMES[right]["site"],l2,"")
                            guidance=primer_annealing_guidance(f_ann,r_ann)
                            st.session_state["cloning_primer_design_v26"]={
                                "method":method,
                                "forward":{"name":"C-For","full":fp,"ladder":l1,"enzyme":left,"site":ENZYMES[left]["site"],"annealing":f_ann},
                                "reverse":{"name":"C-Rev","full":rp,"ladder":l2,"enzyme":right,"site":ENZYMES[right]["site"],"annealing":r_ann},
                                "guidance":guidance,
                            }
                            st.session_state["cloning_primer_rows"]=[
                                _cloning_export_row("C-For","Forward",fp,l1,left,ENZYMES[left]["site"],f_ann,guidance,ENZYMES[left].get("note","")),
                                _cloning_export_row("C-Rev","Reverse",rp,l2,right,ENZYMES[right]["site"],r_ann,guidance,ENZYMES[right].get("note","")),
                            ]
                        prepared=st.session_state.get("prepared_insert_v28")
                        second=st.session_state.get("prepared_check_v28")
                        if prepared:
                            st.success(f"New prepared GOI created: {len(prepared):,} bp")
                            st.text_area("Prepared GOI amplification product",prepared,height=170,disabled=True,key="prepared_insert_view_v28")
                        if second:
                            st.markdown("#### Second verification — vector vs new prepared GOI")
                            selected=list(dict.fromkeys([plan["left"],plan["right"]]))
                            st.dataframe(pd.DataFrame([
                                {"Molecule":"Vector","Enzyme":e,"Count":second.vector_counts.get(e,0),"Required":"exactly 1"}
                                for e in selected
                            ]+[
                                {"Molecule":"Prepared GOI","Enzyme":e,"Count":second.prepared_counts.get(e,0),"Required":"2 terminal copies" if plan["mode"]=="single" else "exactly 1 terminal site"}
                                for e in selected
                            ]),width="stretch",hide_index=True)
                            for msg in second.errors: st.error(msg)
                            for msg in second.warnings: st.warning(msg)
                            if second.valid:
                                st.success("Second verification passed. Vector and prepared GOI carry the expected matching restriction sites and can proceed to digestion.")
                            with st.expander("All commercially detected restriction sites in the new prepared GOI"):
                                prepared_scan=commercial_site_scan(prepared,False)
                                st.dataframe(pd.DataFrame(prepared_scan),width="stretch",hide_index=True,height=320)
                                st.caption("This full scan is informational. The second verification above specifically checks the selected cloning enzymes and expected copy numbers before digestion is enabled.")

                        st.divider()
                        st.markdown("#### Output — Prepared GOI")
                        st.markdown("##### Export Output")
                        if not prepared:
                            st.info("Create the new prepared GOI above to enable downloads and the next step.")
                        else:
                            project=st.session_state.get("project_name","CloneOne").replace(" ","_")
                            a,b=st.columns(2)
                            _cloning_download(a, "Download prepared GOI (.fasta)",f">{project}_prepared_GOI\n{prepared}\n",f"{project}_prepared_GOI.fasta","text/plain",width="stretch",key="download_prepared_fasta_v28")
                            _cloning_download(b, "Download prepared GOI (.txt)",prepared+"\n",f"{project}_prepared_GOI.txt","text/plain",width="stretch",key="download_prepared_txt_v28")
                            if second and second.valid:
                                st.button("Continue → Digested sequences",type="primary",width="stretch",on_click=_set_restriction_step,args=(steps[2],),key="restriction_step2_next_v28")

                elif restriction_step==steps[2]:
                    plan=st.session_state.get("restriction_plan_v28",{})
                    prepared=st.session_state.get("prepared_insert_v28")
                    second=st.session_state.get("prepared_check_v28")
                    if not (plan.get("valid") and prepared and second and second.valid):
                        st.info("Create and pass the second verification of the prepared GOI before digestion.")
                    else:
                        st.markdown("### Digest vector and prepared GOI")
                        if st.button("Digest vector and prepared insert",type="primary",key="digest_sequences_v28"):
                            digest=digest_restriction_plan(vector,prepared,plan["left"],plan["right"],plan["mode"],circular,vector_features)
                            st.session_state["restriction_digest_v28"]=digest
                            _invalidate_restriction_ligation_handoff()
                            if digest.success:
                                st.session_state["selected_vector_fragment_v28"]=digest.recommended_fragment_id
                        digest=st.session_state.get("restriction_digest_v28")
                        if digest:
                            if not digest.success:
                                st.error(digest.message)
                            else:
                                st.success(digest.message)
                                rows=[]
                                for frag in digest.vector_fragments:
                                    rows.append({
                                        "Fragment":frag["id"],"Length (bp)":frag["length"],
                                        "Start end":frag["start_enzyme"],"End end":frag["end_enzyme"],
                                        "Origin evidence":"Yes" if frag["ori_hits"] else "No",
                                        "Retained source features":", ".join(frag["feature_labels"][:6]) or "—",
                                        "Recommendation":"Recommended" if frag["recommended"] else "Alternative",
                                    })
                                st.dataframe(pd.DataFrame(rows),width="stretch",hide_index=True)
                                ids=[f["id"] for f in digest.vector_fragments]
                                recommended=digest.recommended_fragment_id
                                if st.session_state.get("selected_vector_fragment_v28") not in ids:
                                    st.session_state["selected_vector_fragment_v28"]=recommended if recommended in ids else ids[0]
                                st.markdown("**Select the digested vector fragment to use for ligation**")
                                frag_cols=st.columns(min(len(ids),3))
                                for idx,fid in enumerate(ids):
                                    frag=next(f for f in digest.vector_fragments if f["id"]==fid)
                                    label=f"{fid} · {frag['length']:,} bp" + (" · recommended" if fid==recommended else "")
                                    frag_cols[idx % len(frag_cols)].button(
                                        label,
                                        key=f"digest_fragment_click_{fid}_{VERSION_SLUG}",
                                        type="primary" if st.session_state.get("selected_vector_fragment_v28")==fid else "secondary",
                                        width="stretch",
                                        on_click=_select_digest_fragment,
                                        args=(fid,),
                                    )
                                selected=st.session_state.get("selected_vector_fragment_v28")
                                chosen=next(f for f in digest.vector_fragments if f["id"]==selected)
                                if chosen.get("recommendation_reason"):
                                    st.info(chosen["recommendation_reason"])
                                elif selected!=recommended:
                                    rec=next((f for f in digest.vector_fragments if f["id"]==recommended),None)
                                    if rec and rec.get("recommendation_reason"): st.caption("CloneOne recommendation: "+rec["recommendation_reason"])
                                ok,msgs=selected_fragment_ligation_check(digest,selected)
                                for msg in msgs: st.error(msg)
                                components.html(restriction_digest_svg(digest,selected,"digest"),height=260)
                                st.caption("Blue = selected vector fragment; green = digested GOI. The vector is displayed in ligation orientation, so each matching enzyme/end is vertically aligned with the same-colored GOI end.")
                                with st.expander("View all digested fragment sequences"):
                                    for frag in digest.vector_fragments:
                                        st.markdown(f"**Vector {frag['id']} — {frag['length']:,} bp**")
                                        st.code(frag["sequence"],language=None)
                                    st.markdown(f"**Digested GOI — {len(digest.digested_insert):,} bp**")
                                    st.code(digest.digested_insert,language=None)
                                for note in digest.notes: st.caption(note)

                        st.divider()
                        st.markdown("#### Output — Digested sequences")
                        st.markdown("##### Export Output")
                        digest=st.session_state.get("restriction_digest_v28")
                        selected=st.session_state.get("selected_vector_fragment_v28")
                        if not digest or not digest.success or not selected:
                            st.info("Run the digest and select a vector fragment above to enable the digest output.")
                        else:
                            frag=next(f for f in digest.vector_fragments if f["id"]==selected)
                            project=st.session_state.get("project_name","CloneOne").replace(" ","_")
                            digest_fasta=f">{project}_{selected}_digested_vector\n{frag['sequence']}\n>{project}_digested_GOI\n{digest.digested_insert}\n"
                            _cloning_download(st, "Download selected digest fragments (.fasta)",digest_fasta,f"{project}_digested_fragments.fasta","text/plain",width="stretch",key="download_digest_fasta_v28")
                            ok,msgs=selected_fragment_ligation_check(digest,selected)
                            if ok:
                                st.button("Confirm digest & continue → Ligation & clone",type="primary",width="stretch",on_click=_confirm_digest_for_ligation,args=(steps[3],),key="restriction_step3_next_v281")
                            else:
                                st.error("The selected vector fragment does not have compatible ends for the prepared GOI; choose another fragment above.")

                else:
                    handoff=st.session_state.get("restriction_ligation_input_v281") or {}
                    digest=handoff.get("digest")
                    selected=handoff.get("fragment_id")
                    if not digest or not getattr(digest,"success",False) or not selected:
                        st.info("Confirm the digested vector fragment in the Digested sequences step before ligation. CloneOne will carry that exact digest selection forward.")
                    else:
                        st.markdown("### Ligation & rough cloned-vector model")
                        ok,msgs=selected_fragment_ligation_check(digest,selected)
                        if not ok:
                            for msg in msgs: st.error(msg)
                        else:
                            components.html(restriction_digest_svg(digest,selected,"digest"),height=260)
                            if st.button("Ligate and create cloned vector",type="primary",key="ligate_clone_v28"):
                                new=_attach_source_metadata_to_construct(ligate_selected_restriction_fragment(digest,selected))
                                st.session_state["restriction_ligation_v28"]=new
                                if new.success:
                                    st.session_state["construct"]=new
                                    st.session_state["original_construct"]=copy.deepcopy(new)
                                    st.session_state["history"]=[]
                                    pdsg=st.session_state.get("cloning_primer_design_v26",{})
                                    st.session_state["primers"]={"C-For":pdsg.get("forward",{}).get("full",""),"C-Rev":pdsg.get("reverse",{}).get("full","")}
                                    st.session_state["cloning_circular"]=True
                            new=st.session_state.get("restriction_ligation_v28")
                            if new:
                                if new.success:
                                    st.success(f"Rough circular ligation generated: {len(new.sequence):,} bp")
                                    st.markdown("#### Restriction-junction assembly view")
                                    components.html(restriction_digest_svg(digest,selected,"ligation"),height=255)
                                    components.html(restriction_rough_circle_svg(digest,selected),height=245)
                                    st.caption("Blue = vector backbone; green = GOI.")
                                else:
                                    st.error(new.message)

                    st.divider()
                    st.markdown("#### Output — Rough cloned vector")
                    st.markdown("##### Export Output")
                    new=st.session_state.get("restriction_ligation_v28")
                    if not new or not new.success:
                        st.info("Generate the rough ligated clone above to enable sequence downloads and final review.")
                    else:
                        project=st.session_state.get("project_name","CloneOne").replace(" ","_")
                        st.text_area("Full rough ligated sequence",new.sequence,height=190,disabled=True,key="rough_ligation_sequence_v28")
                        a,b=st.columns(2)
                        _cloning_download(a, "Download cloned vector (.fasta)",f">{project}_rough_cloned_vector\n{new.sequence}\n",f"{project}_rough_cloned_vector.fasta","text/plain",width="stretch",key="download_ligation_fasta_v28")
                        _cloning_download(b, "Download cloned vector (.txt)",new.sequence+"\n",f"{project}_rough_cloned_vector.txt","text/plain",width="stretch",key="download_ligation_txt_v28")
                        _save_to_cloneone_panel(
                            new.sequence,
                            f"{str(st.session_state.get('insert_name_v293') or project)}_cloned_vector.fasta",
                            "cloned_sequences_files",
                            "save_restriction_clone",
                            header=f"{str(st.session_state.get('insert_name_v293') or project)}_cloned_vector",
                        )
                        st.success("Recommended next step: review and annotate the rough ligated construct in Final Construct Validation.")
                        st.button("Recommended → Final Construct Validation",type="primary",width="stretch",on_click=_send_current_clone_to_final_review,key="restriction_to_final_v28")

        elif method=="Gibson Assembly":
            st.markdown("## Gibson Assembly")
            st.info("Gibson Assembly is overlap-based and does not intrinsically require restriction sites. A restriction enzyme is only one optional way to linearize a circular vector.")
            linearization=_mouse_choice("Vector linearization",["PCR / sequence-defined opening","Restriction-enzyme linearization"],"gibson_linearization_v27",default="PCR / sequence-defined opening",columns=2)
            pos=None
            gibson_ready=True
            if linearization.startswith("PCR"):
                pos=int(st.number_input("Assembly opening / insertion position (1-based)",1,len(vector),min(100,len(vector)),key="gibson_pos_v27"))-1
            else:
                enz=st.selectbox("Vector-linearization restriction enzyme",list(ENZYMES),key="gibson_vector_enzyme_v27")
                sites=restriction_sites(vector,enz,circular)
                if not sites:
                    st.error(f"No selected restriction site found in the vector for {enz} ({ENZYMES[enz]['site']}). Select another restriction site or choose PCR / sequence-defined opening.")
                    gibson_ready=False
                elif len(sites)>1:
                    st.error(f"{enz} occurs {len(sites)} times in the vector; CloneOne requires a unique site for unambiguous restriction linearization.")
                    gibson_ready=False
                else:
                    pos=cut_positions(vector,enz,circular)[0]
                    st.success(f"Unique {enz} site found; vector will be modeled as opened at cut position {pos+1}.")
            ov=st.slider("Assembly overlap length",15,40,20,key="gibson_overlap_v27")
            if st.button("Create Gibson assembly model",type="primary",disabled=not gibson_ready,key="create_gibson_v27"):
                new,fp,rp=gibson_design(vector,insert,int(pos),int(ov),vector_features,circular=bool(circular))
                new=_attach_source_metadata_to_construct(new)
                if new.success:
                    st.session_state["construct"]=new
                    st.session_state["original_construct"]=copy.deepcopy(new)
                    st.session_state["history"]=[]
                    st.session_state["primers"]={"C-For":fp,"C-Rev":rp}
                    st.session_state["cloning_primer_rows"]=[
                        {"Primer ID":"C-For","Category":"Cloning","Purpose":"Gibson insert-amplification primer","Direction":"Forward","Sequence 5′→3′":fp,"Notes":"5′ vector overlap + insert annealing region"},
                        {"Primer ID":"C-Rev","Category":"Cloning","Purpose":"Gibson insert-amplification primer","Direction":"Reverse","Sequence 5′→3′":rp,"Notes":"5′ vector overlap + insert annealing region"},
                    ]
                    st.session_state["cloning_primer_design_v26"]={"method":method}
                    st.session_state["cloning_circular"]=bool(circular)
                    st.success(f"Expected Gibson construct created: {len(new.sequence):,} bp")
            if st.session_state.get("construct"):
                st.button("Continue → Final Construct Validation",type="primary",width="stretch",on_click=_send_current_clone_to_final_review,key="gibson_to_final_v27")

        elif method=="Golden Gate":
            st.markdown("## Golden Gate")
            enz=st.selectbox("Type IIS enzyme",list(TYPE_IIS),key="gg_enzyme_v27")
            vector_sites=internal_sites(vector,enz)
            insert_sites=internal_sites(insert,enz)
            st.caption('This model prepares the vector by inverse PCR with Type IIS adapters. Overhang bases are added at the two payload boundaries.')
            if vector_sites:
                st.error(f'The vector has {len(vector_sites)} internal {enz} sites; select another enzyme or explicitly redesign its DNA.')
            if insert_sites:
                st.error(f"The insert contains {len(insert_sites)} internal {enz} recognition site(s). Current CloneOne Golden Gate design does not automate domestication; choose another enzyme or redesign the insert.")
            pos=st.number_input("Insertion position (1-based)",1,len(vector),min(100,len(vector)),key="ggp_v27")
            a,b=st.columns(2)
            loh=a.text_input("Left 4-nt fusion overhang","AATG",max_chars=4,key="gg_left_v27")
            roh=b.text_input("Right 4-nt fusion overhang","GCTT",max_chars=4,key="gg_right_v27")
            gg_warnings=validate_overhangs(loh,roh)
            for w in gg_warnings: st.warning(w)
            gg_ready=not vector_sites and not insert_sites and not gg_warnings and bool(circular)
            if st.button("Create Golden Gate construct model",type="primary",disabled=not gg_ready,key="create_gg_v27"):
                new=golden_gate_design(vector,insert,int(pos)-1,loh,roh,vector_features,enzyme=enz)
                new=_attach_source_metadata_to_construct(new)
                if new.success:
                    st.session_state["construct"]=new
                    st.session_state["original_construct"]=copy.deepcopy(new)
                    st.session_state["history"]=[]
                    st.session_state["primers"]={}
                    st.session_state["cloning_primer_rows"]=[{'Primer':label+' '+direction,'Sequence 5′→3′':new.metadata[key][direction+'_primer']}
                        for key,label in [('payload_preparation','Insert'),('vector_preparation','Vector')] for direction in ('forward','reverse')]
                    st.session_state["cloning_primer_design_v26"]={"method":method}
                    st.session_state["cloning_circular"]=bool(circular)
                    st.success(f"Expected Golden Gate construct created: {len(new.sequence):,} bp")
                    st.dataframe(st.session_state["cloning_primer_rows"],hide_index=True,width="stretch")
                else: st.error(new.message)
            if st.session_state.get("construct"):
                st.button("Continue → Final Construct Validation",type="primary",width="stretch",on_click=_send_current_clone_to_final_review,key="gg_to_final_v27")

    st.markdown("### Method and References")
    with st.expander("Cloning method and limitations", expanded=False):
        st.markdown(
            "Restriction, Gibson, Golden Gate and homology models are calculated from the supplied sequences "
            "and explicitly selected settings. They are planning aids; verify junctions, orientation, "
            "enzyme conditions and construct identity experimentally."
        )

elif active_workflow_tab==TAB_CONSTRUCT:
    reset_c,head_c=st.columns([1.15,5])
    reset_c.button("Reset Final Construct Validation",width="stretch",on_click=_reset_final_review,key="reset_final_review_v29")
    st.subheader("Final Construct Validation")

    incoming=st.session_state.get("review_incoming_construct_v292")
    cr=st.session_state.get("review_construct_v29")
    transferred=bool(
        incoming is not None
        and cr is not None
        and (cr.metadata or {}).get("review_source")=="newly_cloned_ligated_vector"
    )

    if transferred:
        st.markdown("#### Transferred final cloned construct")
        st.success(
            "The final construct was transferred from GOI Cloning Tool with its sequence, topology, "
            "features and workflow provenance. Upload and paste controls are hidden to preserve continuity."
        )
        if "review_construct_name_v2150" not in st.session_state:
            st.session_state["review_construct_name_v2150"]="Final cloned construct"
        st.text_input("Construct name",key="review_construct_name_v2150")
        transfer_metrics=st.columns(3)
        transfer_metrics[0].metric("Length",f"{len(cr.sequence):,} bp")
        transfer_metrics[1].metric("Topology","Circular" if st.session_state.get("review_circular_v29",True) else "Linear")
        transfer_metrics[2].metric("Features",len(cr.features or []))
        st.caption(f"Workflow source: {st.session_state.get('cloning_method','Cloning Workflow')}")
    else:
        st.markdown("#### Input cloned construct / plasmid")
        st.caption(
            "Direct input is shown because no active GOI Cloning Tool handoff is loaded. Upload or paste "
            "one plasmid/construct sequence, then validate it below."
        )
        loaded_record=None; loaded_seq=""
        review_upload_open=bool(st.session_state.get("review_upload_open_v2123",False))
        st.button(
            "Upload your sequence file",key="review_upload_toggle_v2123",type="secondary",
            on_click=_set_state_value,args=("review_upload_open_v2123",not review_upload_open),
        )
        if review_upload_open:
            review_upload=limited_file_uploader(
                "Plasmid or cloned sequence",
                role="plasmid",
                slot="construct_review_upload_v2140",
                type=SEQUENCE_UPLOAD_EXTENSIONS,
                key=f"review_upload_v29_{int(st.session_state.get('review_input_epoch_v2127',0))}",
                label_visibility="collapsed",
                help="FASTA, TXT/SEQ, GenBank/ApE, EMBL and native SnapGene .dna are supported.",
            )
            file_review,loaded_record=_uploaded_sequence_editor(
                review_upload,"review_source_file_v29",feature_selection=False,label="Cloned-vector sequence",editable=False
            )
            if review_upload is not None and file_review:
                sig=hashlib.sha1(review_upload.getvalue()).hexdigest()
                if st.session_state.get("review_upload_loaded_sig_v2123")!=sig:
                    st.session_state["review_paste_v29"]=file_review
                    st.session_state["review_upload_loaded_sig_v2123"]=sig
        pasted=st.text_area(
            "Cloned vector DNA",height=180,key="review_paste_v29",
            placeholder="Paste your DNA sequence here...",label_visibility="collapsed"
        )
        loaded_seq,loaded_record=_parse_dna_entry(pasted,loaded_record,"Final cloned construct")
        topology_choice=_mouse_choice("Topology",["Circular","Linear"],"review_paste_topology_v29",default="Circular",columns=2)
        if loaded_seq:
            if loaded_record:
                loaded_record=copy.deepcopy(loaded_record)
                if loaded_seq!=loaded_record.get("selected_sequence",loaded_record.get("sequence","")) and loaded_record.get("features"):
                    st.caption("The DNA was edited after import; source feature coordinates should be rechecked.")
                loaded_record["sequence"]=loaded_seq
            else:
                loaded_record={
                    "name":"Final cloned construct","sequence":loaded_seq,"features":[],
                    "topology":"circular" if topology_choice=="Circular" else "linear",
                    "format":"Pasted DNA","source_filename":"",
                }
        if loaded_seq and loaded_record:
            loaded_record=render_legacy_identity_summary(loaded_seq,loaded_record,key_prefix="review_input_metadata")
            try:
                normalize_strict_dna(loaded_seq)
                can_load=True
            except ValueError as exc:
                st.error(str(exc));can_load=False
            if st.button("Load cloned vector",type="primary",width="stretch",disabled=not can_load,key="load_uploaded_review_v29"):
                _load_uploaded_record_into_review(loaded_record,loaded_seq)
                st.rerun()

    if not cr:
        st.info("Provide a plasmid or cloned-vector sequence to begin review.")
    else:
        seq=cr.sequence
        review_circular=bool(st.session_state.get("review_circular_v29",True))
        if not transferred:
            if "review_construct_name_v2150" not in st.session_state:
                st.session_state["review_construct_name_v2150"]="Final cloned construct"
            st.text_input("Construct name",key="review_construct_name_v2150")
            st.metric("Sequence length",f"{len(seq):,} bp")

        st.markdown("### Validation workflow")
        if st.session_state.get("review_analysis_section_v210") not in {"dna","annotate"}:
            st.session_state["review_analysis_section_v210"]="dna"
        review_section=st.session_state["review_analysis_section_v210"]
        st.button(
            "1. Translate cloned vector and verify",
            key=f"review_vertical_dna_{VERSION_SLUG}",
            type="primary" if review_section=="dna" else "secondary",
            width="stretch",
            on_click=_set_state_value,
            args=("review_analysis_section_v210","dna"),
        )
        st.button(
            "2. Annotate final vector",
            key=f"review_vertical_annotate_{VERSION_SLUG}",
            type="primary" if review_section=="annotate" else "secondary",
            width="stretch",
            on_click=_set_state_value,
            args=("review_analysis_section_v210","annotate"),
        )

        if review_section=="dna":
            n1,n2,n3=st.columns([1.3,1,1])
            locus=n1.slider("Sequence position",1,max(1,len(seq)),min(max(1,int(st.session_state.get("review_locus_v29",1))),max(1,len(seq))),key="review_locus_v29")
            window_bp=n2.selectbox("View window (bp)",[90,180,300,600,900],index=1,key="review_window_v29")
            frame_label=n3.selectbox("Translation frame",FRAME_LABELS,index=0,key="review_frame_v29")
            half=int(window_bp)//2
            view_start=max(0,min(len(seq),int(locus)-1-half))
            view_end=min(len(seq),view_start+int(window_bp))
            if view_end-view_start<int(window_bp):
                view_start=max(0,view_end-int(window_bp))

            edit_next=st.session_state.pop("review_edit_mode_next_v29",None)
            if edit_next is not None:
                st.session_state["review_edit_mode_v29"]=edit_next
            edit_mode=st.segmented_control("DNA mode",["View","Edit"],default="View",key="review_edit_mode_v29") or "View"

            if edit_mode=="View":
                components.html(sequence_window_html(seq,view_start,view_end),height=215,scrolling=True)
            else:
                active=st.session_state.get("review_edit_window_v29")
                if not active:
                    st.code(seq[view_start:view_end],language=None)
                    if st.button("Enable editing for this window",type="primary",key="review_unlock_v29"):
                        st.session_state["review_edit_window_v29"]=(view_start,view_end,seq[view_start:view_end])
                        st.rerun()
                else:
                    edit_start,edit_end,edit_original=active
                    edited=st.text_area("Edit DNA — A/T/G/C only",value=edit_original,height=190,key="review_edit_text_v29")
                    normalized="".join((edited or "").split()).upper()
                    e1,e2,e3=st.columns(3)
                    e1.metric("Original",f"{len(edit_original):,} bp")
                    e2.metric("Edited",f"{len(normalized):,} bp")
                    e3.metric("Change",f"{len(normalized)-len(edit_original):+,} bp")
                    save_col,cancel_col=st.columns(2)
                    if save_col.button("Save DNA edit",type="primary",width="stretch",key="review_save_edit_v29"):
                        try:
                            if normalized:
                                normalize_strict_dna(normalized)
                            resulting_length=len(seq)-(edit_end-edit_start)+len(normalized)
                            if resulting_length<=0:
                                raise ValueError("The complete plasmid/clone cannot be deleted.")
                            st.session_state.setdefault("review_history_v29",[]).append(copy.deepcopy(cr))
                            updated=apply_review_edit(cr,edit_start,edit_end,normalized)
                            st.session_state["review_construct_v29"]=updated
                            st.session_state["review_translation_stale_v29"]=True
                            st.session_state["review_annotation_stale_v29"]=True
                            st.session_state.pop("review_edit_window_v29",None)
                            st.session_state["review_edit_mode_next_v29"]="View"
                            st.rerun()
                        except ValueError as exc:
                            st.error(str(exc))
                    if cancel_col.button("Cancel edit",width="stretch",key="review_cancel_edit_v29"):
                        st.session_state.pop("review_edit_window_v29",None)
                        st.session_state["review_edit_mode_next_v29"]="View"
                        st.rerun()

            tr_stale=bool(st.session_state.get("review_translation_stale_v29",False))
            if tr_stale:
                st.warning("DNA changed. Update translation when the edit is complete.")
            up1,up2=st.columns([1,2])
            if up1.button("Update translation",type="primary",width="stretch",key="review_update_translation_v29"):
                st.session_state["review_translation_snapshot_v29"]=cr.sequence
                st.session_state["review_six_frames_v29"]=six_frame_translations(cr.sequence)
                st.session_state["review_translation_stale_v29"]=False
                st.rerun()

            snapshot=st.session_state.get("review_translation_snapshot_v29") or cr.sequence
            try:
                rows=codon_protein_rows(snapshot,frame_label,max(0,view_start),window_bp)
                codon_line=" ".join(rows["codons"])
                aa_line="  ".join(rows["amino_acids"])
                st.markdown(f"**Codons · frame {frame_label}**")
                st.code(codon_line or "No complete codons in this window.",language=None)
                st.markdown("**Protein**")
                st.code(aa_line or "No translated amino acids in this window.",language=None)
            except ValueError as exc:
                st.error(str(exc))

            undo1,undo2=st.columns(2)
            if undo1.button("Undo last DNA edit",disabled=not st.session_state.get("review_history_v29"),width="stretch",key="review_undo_v29"):
                history=st.session_state.get("review_history_v29",[])
                st.session_state["review_construct_v29"]=history.pop()
                st.session_state["review_history_v29"]=history
                st.session_state["review_translation_stale_v29"]=True
                st.session_state["review_annotation_stale_v29"]=True
                st.rerun()
            if undo2.button("Reset DNA to loaded sequence",width="stretch",key="review_reset_sequence_v29"):
                original=st.session_state.get("review_original_v29")
                if original:
                    st.session_state["review_construct_v29"]=copy.deepcopy(original)
                    st.session_state["review_history_v29"]=[]
                    st.session_state["review_translation_snapshot_v29"]=original.sequence
                    st.session_state["review_six_frames_v29"]=six_frame_translations(original.sequence)
                    st.session_state["review_translation_stale_v29"]=False
                    st.session_state["review_annotation_stale_v29"]=False
                    st.rerun()

            st.button(
                "Continue → Annotate final vector",
                type="primary",
                width="stretch",
                key="review_continue_to_annotation_v2150",
                on_click=_stay_in_final_review,
                args=("Annotate final Vector",),
            )

        elif review_section=="annotate":
            cr=st.session_state.get("review_construct_v29");seq=cr.sequence
            msg=st.session_state.pop("review_annotation_message_v292",None)
            if msg:
                kind,text=msg
                if kind=="success": st.success(text)
                elif kind=="error": st.error(text)
                else: st.info(text)

            annotation_section=_section_nav(
                [
                    ("manual","Manual annotation"),
                    ("auto","Auto annotate from source metadata"),
                ],
                "review_annotation_section_v210",
                "manual",
            )
            if annotation_section=="manual":
                default_goi_name=str((cr.metadata or {}).get("goi_name") or st.session_state.get("insert_name_v293") or "GOI").strip() or "GOI"
                if cr.left_junction is not None and cr.right_junction is not None:
                    suggested_start=int(cr.left_junction)+1
                    suggested_end=int(cr.right_junction)
                else:
                    suggested_start=1
                    suggested_end=len(seq)

                seed=f"{len(seq)}|{cr.left_junction}|{cr.right_junction}|{default_goi_name}"
                if st.session_state.get("review_ann_seed_v293")!=seed:
                    st.session_state["review_ann_seed_v293"]=seed
                    st.session_state["review_ann_label_v29"]=default_goi_name if cr.left_junction is not None else ""
                    st.session_state["review_ann_type_v29"]="CDS" if cr.left_junction is not None else "misc_feature"
                    st.session_state["review_ann_start_v29"]=suggested_start
                    st.session_state["review_ann_end_v29"]=suggested_end
                    st.session_state["review_ann_strand_v29"]="Forward / sense →"

                if cr.left_junction is not None and cr.right_junction is not None:
                    st.caption(f"Suggested GOI region: {suggested_start:,}–{suggested_end:,} bp.")
                a1,a2=st.columns(2)
                a1.text_input("Feature / gene name",key="review_ann_label_v29",placeholder="e.g. fimH")
                a1.selectbox("Feature type",["CDS","misc_feature","promoter","terminator","rep_origin","primer_bind","regulatory"],key="review_ann_type_v29")
                a2.number_input("Start (1-based)",1,len(seq),key="review_ann_start_v29")
                a2.number_input("End (inclusive)",1,len(seq),key="review_ann_end_v29")
                a2.selectbox("Direction",["Forward / sense →","Reverse / antisense ←"],key="review_ann_strand_v29")
                st.button("Add / verify annotation",type="primary",width="stretch",on_click=_review_add_manual_annotation_v292,key="review_add_manual_ann_v293")
            else:
                source_count=int((cr.metadata or {}).get("source_annotation_count",0) or 0)
                source_name=str((cr.metadata or {}).get("vector_source_name") or (cr.metadata or {}).get("source_name") or "source file")
                if source_count:
                    st.success(f"{source_count} annotation(s) retained from {source_name}.")
                else:
                    st.info("No source feature metadata is available; add missing vector features manually.")
                if cr.left_junction is not None and cr.right_junction is not None:
                    auto_name_default=str((cr.metadata or {}).get("goi_name") or st.session_state.get("insert_name_v293") or "GOI").strip() or "GOI"
                    if "review_auto_goi_name_v293" not in st.session_state:
                        st.session_state["review_auto_goi_name_v293"]=auto_name_default
                    st.text_input("GOI name",key="review_auto_goi_name_v293",placeholder="e.g. fimH")
                    st.button("Apply source metadata + GOI annotation",type="primary",width="stretch",on_click=_review_apply_auto_annotations_v293,key="review_apply_auto_v293")

            if st.session_state.get("review_annotation_stale_v29"):
                st.warning("DNA changed after annotation. Recheck feature coordinates before finalizing the map.")

            cr=st.session_state.get("review_construct_v29")
            source_meta=dict((cr.metadata or {}).get("source_annotations") or {})
            source_description=str((cr.metadata or {}).get("source_description") or "").strip()
            source_id=str((cr.metadata or {}).get("source_record_id") or "").strip()
            source_dbxrefs=list((cr.metadata or {}).get("source_dbxrefs") or [])
            if source_meta or source_description or source_id or source_dbxrefs:
                with st.expander("Source record metadata",expanded=False):
                    if source_id:
                        st.markdown(f"**Record ID:** `{html.escape(source_id)}`")
                    if source_description:
                        st.markdown(f"**Description:** {html.escape(source_description)}")
                    if source_dbxrefs:
                        st.markdown(f"**Database references:** {html.escape('; '.join(source_dbxrefs))}")
                    for key,value in source_meta.items():
                        if str(value).strip():
                            st.markdown(f"**{html.escape(str(key))}:** {html.escape(str(value))}")

            if cr.features:
                feature_rows=[]
                for f in cr.features:
                    strand=int(f.get("strand",0) or 0)
                    feature_rows.append({
                        "Feature":f.get("label") or f.get("type","feature"),
                        "Type":f.get("type",""),
                        "Location":f.get("location") or _feature_range_text(f),
                        "Direction":"← antisense" if strand<0 else ("→ sense" if strand>0 else "mixed / unspecified"),
                    })
                st.dataframe(pd.DataFrame(feature_rows),width="stretch",hide_index=True)
            else:
                st.info("No annotations are attached to this sequence yet.")

            st.divider()
            st.markdown("### Final vector map")
            map_title=st.text_input("Map title",value=st.session_state.get("review_construct_name_v2150","Final cloned construct"),key="review_map_title_v29")
            m1,m2=st.columns(2)
            map_topology=_mouse_choice("Map topology",["Circular","Linear"],"review_map_topology_v29",default="Circular" if review_circular else "Linear",columns=2)
            dpi_choice=_mouse_choice("Image resolution",["300 dpi","600 dpi"],"review_map_dpi_choice_v2101",default="300 dpi",columns=2)
            dpi=600 if str(dpi_choice).startswith("600") else 300
            if map_topology=="Circular":
                components.html(
                    plasmid_svg(
                        len(seq),
                        features=cr.features or [],
                        title=map_title,
                        size=620,
                        width=760,
                        height=620,
                    ),
                    height=660,
                )
                try:
                    map_kwargs={
                        "features":cr.features or [],
                        "title":map_title,
                        "width":760,
                        "height":620,
                        "dpi":dpi,
                    }
                    png=plasmid_raster(len(seq),fmt="PNG",**map_kwargs)
                    jpg=plasmid_raster(len(seq),fmt="JPEG",**map_kwargs)
                    tif=plasmid_raster(len(seq),fmt="TIFF",**map_kwargs)
                    pdf=plasmid_pdf(len(seq),**map_kwargs)
                    d1,d2,d3,d4=st.columns(4)
                    safe_name="".join(c if c.isalnum() or c in "-_" else "_" for c in map_title) or "CloneOne_map"
                    _cloning_download(d1, "Download final map as PNG",png,f"{safe_name}_{dpi}dpi.png","image/png",width="stretch",key="review_dl_png_v29")
                    _cloning_download(d2, "Download final map as JPG",jpg,f"{safe_name}_{dpi}dpi.jpg","image/jpeg",width="stretch",key="review_dl_jpg_v29")
                    _cloning_download(d3, "Download final map as TIFF",tif,f"{safe_name}_{dpi}dpi.tif","image/tiff",width="stretch",key="review_dl_tif_v29")
                    _cloning_download(d4, "Download final map as PDF",pdf,f"{safe_name}.pdf","application/pdf",width="stretch",key="review_dl_pdf_v29")
                except Exception as exc:
                    st.error(f"Could not render map export: {exc}")
            else:
                components.html(linear_map_svg(len(seq),cr.left_junction,cr.right_junction,features=cr.features),height=260)

        st.divider()
        st.markdown("## Final output files · Export Output")
        cr=st.session_state.get("review_construct_v29");seq=cr.sequence
        map_topology=st.session_state.get("review_map_topology_v29","Circular" if review_circular else "Linear")
        topology="circular" if map_topology=="Circular" else "linear"
        project="".join(c if c.isalnum() or c in "-_" else "_" for c in st.session_state.get("review_construct_name_v2150","Final_cloned_construct"))
        fasta=f">{project}_final_reviewed_sequence\n{seq}\n"
        gb=make_genbank(seq,f"{project}_final",topology,cr.features or [])
        six=st.session_state.get("review_six_frames_v29") or six_frame_translations(st.session_state.get("review_translation_snapshot_v29") or seq)
        protein_fasta="".join(f">{project}_frame_{label.replace('+','plus').replace('-','minus')}\n{protein}\n" for label,protein in six.items())
        f1,f2,f3,f4=st.columns(4)
        _cloning_download(f1, "Download final DNA as FASTA",fasta,f"{project}_final.fasta","text/plain",width="stretch",key="review_final_fasta_v29")
        _cloning_download(f2, "Download final DNA as TXT",seq+"\n",f"{project}_final.txt","text/plain",width="stretch",key="review_final_txt_v29")
        _cloning_download(f3, "Download final construct as GenBank",gb,f"{project}_final.gb","text/plain",width="stretch",key="review_final_gb_v29")
        _cloning_download(f4, "Download six-frame protein as FASTA",protein_fasta,f"{project}_six_frame_translation.fasta","text/plain",width="stretch",key="review_final_protein_v29")
        st.button("Continue → Suggested Cloning Primers",type="primary",width="stretch",on_click=_continue_to_suggested_primers,key="review_to_suggested_primers_v2150")
        st.markdown("### Method and References")
        with st.expander("Validation method and limitations", expanded=False):
            st.markdown(
                "Construct validation compares the supplied sequence and annotations with the selected review "
                "settings. A calculated match or map is not proof of identity, purity, expression or safety."
            )

elif active_workflow_tab==TAB_PRIMERS:
    primer_construct=st.session_state.get("review_construct_v29")
    primer_name=str(st.session_state.get("review_construct_name_v2150") or "Final cloned construct").strip() or "Final cloned construct"
    primer_topology="circular" if st.session_state.get("review_circular_v29",True) else "linear"
    render_suggested_cloning_primers(
        primer_construct,
        name=primer_name,
        topology=primer_topology,
        cloning_method=str(st.session_state.get("cloning_method") or ""),
        transferred_primer_rows=list(st.session_state.get("cloning_primer_rows") or []),
    )


elif active_workflow_tab==TAB_VERIFICATION:
    reset_d,head_d=st.columns([1,5])
    reset_d.button("Reset confirmation",width="stretch",on_click=_reset_verification,key="reset_verification_v29")
    st.subheader("Sequenced Construct Validation")
    expected=st.session_state.get("expected","");cr=st.session_state.get("construct")
    if not expected or not cr:
        st.markdown("### Expected cloned-vector reference")
        st.info("Transfer the finalized annotated vector from Final Construct Validation, or upload an annotated cloned-vector file here.")
        reference_file=limited_file_uploader(
            "Upload expected annotated cloned vector",
            role="plasmid",
            slot="verification_reference_upload_v2140",
            type=SEQUENCE_UPLOAD_EXTENSIONS,
            key="confirmation_reference_upload_v211",
            help="GenBank or SnapGene is preferred because feature metadata can identify the GOI and vector backbone.",
        )
        reference_records=[]
        if reference_file is not None:
            try:
                reference_records=parse_sequence_upload(reference_file)
            except Exception as exc:
                st.error(f"Could not parse reference file: {exc}")
        reference_record=None
        if reference_records:
            reference_record=reference_records[0]
            if len(reference_records)>1:
                labels=[f"{r.get('name','record')} — {len(r.get('sequence','')):,} bp" for r in reference_records]
                ridx=st.selectbox("Reference record",range(len(labels)),format_func=lambda i:labels[i],key="confirmation_reference_record_v211")
                reference_record=reference_records[int(ridx)]
            reference_record=render_legacy_identity_summary(reference_record["sequence"],reference_record,key_prefix="confirmation_reference_metadata")
            features=reference_record.get("features") or []
            candidates=[]
            for i,f in enumerate(features):
                if str(f.get("type") or "").lower() not in {"cds","gene","misc_feature"}:
                    continue
                label=feature_label(f) or f"feature_{i+1}"
                candidates.append((i,label,int(f.get("start",0) or 0),int(f.get("end",0) or 0)))
            chosen_feature=None
            if candidates:
                cidx=st.selectbox(
                    "GOI annotation in the expected vector",
                    range(len(candidates)),
                    format_func=lambda i:f"{candidates[i][1]} — {candidates[i][2]+1:,}–{candidates[i][3]:,} bp",
                    key="confirmation_reference_goi_v211",
                )
                chosen_feature=candidates[int(cidx)]
            else:
                st.warning("No CDS/gene feature metadata was found. The whole vector can still be compared, but backbone-versus-GOI confirmation needs a GOI annotation.")
            if st.button("Use this vector as confirmation reference",type="primary",width="stretch",key="use_confirmation_reference_v211"):
                loaded=construct_from_record(reference_record)
                if loaded.success:
                    if chosen_feature is not None:
                        _,label,start0,end0=chosen_feature
                        loaded.left_junction=start0
                        loaded.right_junction=end0
                        loaded.insert_segment=loaded.sequence[start0:end0]
                        loaded.metadata=dict(loaded.metadata or {})
                        loaded.metadata["goi_name"]=label
                    st.session_state["construct"]=loaded
                    st.session_state["expected"]=loaded.sequence
                    st.rerun()
    else:
        mode=_mouse_choice(
            "Verification mode",
            ["Multiple Sanger FASTA reads","AB1 chromatograms","Whole-plasmid sequencing / assembly","Raw FASTQ (advanced)"],
            "verification_mode_v210",default="Multiple Sanger FASTA reads",columns=4
        )

        if mode=="Multiple Sanger FASTA reads":
            st.subheader("Multiple Sanger reads -> one reference")
            st.caption("Reads are automatically tested in forward and reverse-complement orientations.")

            with st.expander("Sanger preprocessing and calling settings", expanded=True):
                c1,c2,c3,c4 = st.columns(4)
                trim_first = c1.number_input("Trim first bases", 0, 100, 15)
                trim_last = c2.number_input("Trim last bases", 0, 100, 20)
                min_identity = c3.number_input("Minimum read identity %", 80.0, 100.0, 98.0, 0.1)
                junction_flank = c4.number_input("Junction flank (bp)", 5, 100, 20)
                c5,c6 = st.columns(2)
                min_support = c5.number_input("Reads required to confirm a change", 1, 10, 2)
                min_fraction = c6.slider("Consensus fraction", 0.50, 1.00, 0.67, 0.01)

            files_in=limited_file_uploader(
                "Upload Sanger FASTA files",
                role="insert",
                slot="verification_sanger_uploads_v2140",
                key="sanger_fasta_uploads_v2140",
                type=["fasta","fa","fas","fna","fastq","fq","ab1","abi"],
                help="FASTA, FASTQ or AB1; quality values are retained when available.",
                accept_multiple_files=True
            )

            raw_reads=[]
            if files_in:
                for f in files_in:
                    from Bio import SeqIO
                    from io import BytesIO, StringIO
                    suffix=f.name.lower().rsplit('.',1)[-1]
                    fmt='abi' if suffix in {'ab1','abi'} else 'fastq' if suffix in {'fq','fastq'} else 'fasta'
                    handle=BytesIO(f.getvalue()) if fmt=='abi' else StringIO(f.getvalue().decode('utf-8'))
                    try: parsed=list(SeqIO.parse(handle,fmt))
                    except ValueError as exc:
                        st.error(f'Cannot parse {f.name}: {exc}');continue
                    for record in parsed:
                        record_name,seq_read=record.id,str(record.seq)
                        qualities=record.letter_annotations.get('phred_quality')
                        if qualities is not None: qualities=qualities[int(trim_first):len(seq_read)-int(trim_last) if trim_last else None]
                        display_name=f.name if len(parsed)==1 else f"{f.name}:{record_name}"
                        trimmed=trim_sanger_sequence(seq_read,trim_first,trim_last)
                        if trimmed:
                            raw_reads.append({
                                "Read":display_name,
                                "Clone":infer_clone_group(f.name),
                                "Sequence":trimmed,
                                "Original length":len(seq_read),
                                "Trimmed length":len(trimmed),
                                "Qualities":qualities,
                            })

                st.caption(f"Loaded {len(raw_reads)} sequence(s) after trimming.")

                if raw_reads:
                    st.markdown("#### Read-to-clone assignment")
                    assignment_df=pd.DataFrame(raw_reads)[["Read","Clone","Original length","Trimmed length"]]
                    edited=st.data_editor(
                        assignment_df,
                        width="stretch",
                        hide_index=True,
                        disabled=["Read","Original length","Trimmed length"],
                        key="clone_assignment_editor"
                    )
                    clone_override=dict(zip(edited["Read"],edited["Clone"]))

                    invalidate_changed(st.session_state,'sanger_input_signature',fingerprint(expected,raw_reads,clone_override,min_identity,min_support,min_fraction,junction_flank),
                        exact=('sanger_alignments','sanger_depth','clone_results'))
                    if st.button("Align and verify all Sanger reads",type="primary"):
                        read_pairs=[(r["Read"],r["Sequence"],r["Qualities"]) for r in raw_reads]
                        with st.spinner("Aligning reads in both orientations..."):
                            alns=align_many(expected,read_pairs)

                        # Apply manual grouping by embedding chosen clone name in a simple map.
                        st.session_state["clone_override"]=clone_override
                        st.session_state["sanger_alignments"]=alns
                        st.session_state["sanger_depth"]=combined_coverage(len(expected),alns)

                        # Temporarily use renamed alignment names for grouping, while preserving read label after "||".
                        import copy as _copy
                        grouped_alns=[]
                        for a in alns:
                            aa=_copy.deepcopy(a)
                            aa.name=f"{clone_override.get(a.name,infer_clone_group(a.name))}__READ__{a.name}"
                            grouped_alns.append(aa)

                        clone_results=clone_level_results(
                            expected,grouped_alns,
                            cr.left_junction,cr.right_junction,
                            junction_flank=int(junction_flank),
                            min_identity=float(min_identity),
                            min_support=int(min_support),
                            min_fraction=float(min_fraction),
                        )
                        # Clean group names and display read names.
                        for rr in clone_results:
                            rr["Clone"]=rr["Clone"].split("__READ__")[0]
                            for aa in rr["_alignments"]:
                                if "__READ__" in aa.name:
                                    aa.name=aa.name.split("__READ__",1)[1]

                        st.session_state["clone_results"]=clone_results
                        st.session_state["verification_settings"]={
                            "trim_first":int(trim_first),"trim_last":int(trim_last),
                            "min_identity":float(min_identity),"junction_flank":int(junction_flank),
                            "min_support":int(min_support),"min_fraction":float(min_fraction)
                        }

            alns=st.session_state.get("sanger_alignments",[])
            depth=st.session_state.get("sanger_depth")
            clone_results=st.session_state.get("clone_results",[])

            if alns:
                st.markdown("### Read alignment map")
                components.html(
                    sanger_tracks_svg(len(expected),alns,cr.left_junction,cr.right_junction),
                    height=min(760,100+28*len(alns)),
                    scrolling=True
                )

                rows=[]
                override=st.session_state.get("clone_override",{})
                for a in alns:
                    rows.append({
                        "Read":a.name,
                        "Clone":override.get(a.name,infer_clone_group(a.name)),
                        "Orientation":a.orientation,
                        "Reference start":a.ref_start+1,
                        "Reference end":a.ref_end,
                        "Aligned bases":a.aligned_length,
                        "Identity %":round(a.identity,3),
                        "Mismatches":a.mismatches,
                        "Gaps":a.gaps,
                    })
                read_df=pd.DataFrame(rows)
                st.dataframe(read_df,width="stretch",hide_index=True)

                if depth:
                    st.markdown("### Combined coverage")
                    components.html(coverage_svg(depth),height=190)
                    ds=pd.Series(depth)
                    covered=(ds>0).mean()*100
                    a,b,c,d=st.columns(4)
                    a.metric("Reference covered",f"{covered:.1f}%")
                    b.metric("Mean read depth",f"{ds.mean():.2f}x")
                    c.metric("Max depth",f"{ds.max()}x")
                    d.metric("Reads",len(alns))

            if clone_results:
                st.markdown("### Clone-level verification")
                summary_rows=[]
                for r in clone_results:
                    summary_rows.append({
                        "Clone":r["Clone"],
                        "Reads":r["Reads"],
                        "Mean identity %":round(r["Mean identity %"],2),
                        "Insert coverage %":round(r["Insert coverage %"],1),
                        "5' junction coverage %":round(r["5' junction coverage %"],1),
                        "3' junction coverage %":round(r["3' junction coverage %"],1),
                        "Confirmed changes":r["Confirmed changes"],
                        "Conflicts":r["Conflicts"],
                        "Result":r["Result"],
                    })
                summary_df=pd.DataFrame(summary_rows)
                st.dataframe(summary_df,width="stretch",hide_index=True)

                n_pass=sum(r["Result"]=="PASS" for r in clone_results)
                n_warn=sum(r["Result"]=="WARNING" for r in clone_results)
                n_fail=sum(r["Result"]=="FAIL" for r in clone_results)
                a,b,c,d=st.columns(4)
                a.metric("PASS",n_pass)
                b.metric("WARNING",n_warn)
                c.metric("FAIL",n_fail)
                d.metric("Clone groups",len(clone_results))

                st.markdown("### Inspect a clone")
                clone_names=[r["Clone"] for r in clone_results]
                selected_clone=st.selectbox("Clone",clone_names,key="clone_inspector")
                result=next(r for r in clone_results if r["Clone"]==selected_clone)

                c1,c2,c3,c4=st.columns(4)
                c1.metric("Result",result["Result"])
                c2.metric("Insert coverage",f'{result["Insert coverage %"]:.1f}%')
                c3.metric("Confirmed changes",result["Confirmed changes"])
                c4.metric("Read conflicts",result["Conflicts"])

                cds=st.session_state.get("mutation_cds")
                if cds:
                    clone_consensus=result.get("_consensus","")
                    if clone_consensus:
                        from alignment_tools import compare_sequences as _cmp_mut
                        mut_cmp=_cmp_mut(expected,clone_consensus)
                        consequences=consequences_from_comparison(
                            expected,clone_consensus,mut_cmp.variants,
                            cds_start0=cds["start0"],
                            cds_end0=cds["end0"],
                            strand=cds["strand"]
                        )
                        st.markdown("#### Mutation & protein consequence")
                        if consequences:
                            st.dataframe(
                                pd.DataFrame(consequences_to_rows(consequences)),
                                width="stretch",
                                hide_index=True
                            )
                            ml=[f"{x.dna_position_1based} | {x.consequence} | {x.protein_notation or ''}" for x in consequences]
                            mi=st.selectbox("Inspect mutation",range(len(ml)),format_func=lambda i:ml[i],key=f"clone_mut_{selected_clone}")
                            components.html(mutation_visual_html(consequences[mi]),height=330,scrolling=True)
                            st.write("Consequence summary:",consequence_summary(consequences))
                        else:
                            st.success("No coding-sequence differences detected in the selected CDS.")

                conflicts=result.get("_conflicts",[])
                if conflicts:
                    st.markdown("#### Consensus / conflict positions")
                    conflict_df=pd.DataFrame([{
                        "Position":x["position"],
                        "Reference":x["reference"],
                        "Consensus":x["consensus"],
                        "Support":x["support"],
                        "Depth":x["depth"],
                        "Fraction":round(x["fraction"],3),
                        "Status":x["status"],
                        "Supporting reads":", ".join(x["supporting_reads"][:5]),
                    } for x in conflicts])
                    st.dataframe(conflict_df,width="stretch",hide_index=True)
                else:
                    st.success("No consensus differences or read conflicts detected for this clone.")

                st.markdown("### Export Output")
                notes=st.text_area(
                    "Optional report notes",
                    placeholder="Example: Clone 02 retained for resequencing; Clone 01 selected for downstream work.",
                    key="report_notes"
                )

                csv_text=clone_results_csv(clone_results)
                selected_mutation_rows=[]
                cds_for_report=st.session_state.get("mutation_cds")
                if cds_for_report and result.get("_consensus"):
                    from alignment_tools import compare_sequences as _cmp_report
                    _r=_cmp_report(expected,result["_consensus"])
                    _cons=consequences_from_comparison(
                        expected,result["_consensus"],_r.variants,
                        cds_start0=cds_for_report["start0"],
                        cds_end0=cds_for_report["end0"],
                        strand=cds_for_report["strand"]
                    )
                    selected_mutation_rows=consequences_to_rows(_cons)

                pdf_bytes=build_cloneone_pdf(
                    project_name=st.session_state.get("project_name","My cloning project"),
                    reference_name="Expected construct",
                    reference_length=len(expected),
                    insert_start=cr.left_junction,
                    insert_end=cr.right_junction,
                    clone_results=clone_results,
                    notes=notes,
                    mutation_rows=selected_mutation_rows,
                )
                project_json=json.dumps({
                    "tool":"CloneOne","version":__version__,
                    "project":st.session_state.get("project_name","My cloning project"),
                    "reference_length":len(expected),
                    "insert_start_1based":cr.left_junction+1,
                    "insert_end_1based":cr.right_junction,
                    "settings":st.session_state.get("verification_settings",{}),
                    "clone_results":summary_rows,
                },indent=2)

                e1,e2,e3=st.columns(3)
                _cloning_download(e1, "Download CSV summary",csv_text,"CloneOne_clone_summary.csv","text/csv")
                _cloning_download(e2, "Download PDF report",pdf_bytes,"CloneOne_verification_report.pdf","application/pdf")
                _cloning_download(e3, "Download project JSON",project_json,"CloneOne_project.json","application/json")

                package_bytes,package_meta=build_project_package(
                    project_name=st.session_state.get("project_name","My cloning project"),
                    reference_seq=expected,
                    insert_start=cr.left_junction,
                    insert_end=cr.right_junction,
                    clone_results=clone_results,
                    settings=st.session_state.get("verification_settings",{}),
                    notes=notes,
                    ab1_summary=st.session_state.get("ab1_summary",[])
                )
                _cloning_download(st,
                    "Download complete CloneOne project package",
                    package_bytes,
                    f"CloneOne_{VERSION_SLUG}_project_package.zip",
                    "application/zip",
                    width="stretch"
                )
                st.caption("The package is generated automatically and contains the PDF report, CSV summary, project JSON, and expected-construct FASTA.")


                st.markdown("### Individual read inspector")
                labels=[f"{a.name} | {a.orientation} | {a.identity:.2f}% | {a.ref_start+1}-{a.ref_end}" for a in alns]
                idx=st.selectbox("Read",range(len(labels)),format_func=lambda i:labels[i],key="read_inspector")
                aa=alns[idx]
                c1,c2,c3,c4=st.columns(4)
                c1.metric("Orientation",aa.orientation)
                c2.metric("Identity",f"{aa.identity:.3f}%")
                c3.metric("Mismatches",aa.mismatches)
                c4.metric("Gaps",aa.gaps)
                with st.expander("Alignment"):
                    st.text("REF  "+aa.ref_aligned[:1500])
                    st.text("READ "+aa.query_aligned[:1500])

        elif mode=="AB1 chromatograms":
            st.subheader("AB1 chromatograms")
            st.caption("Inspect trace quality, suggested trimming, base calls, and optionally align AB1-derived sequences to the expected construct.")

            ab1_files=limited_file_uploader(
                "Upload ABI/AB1 chromatogram files",
                role="insert",
                slot="verification_ab1_uploads_v2140",
                type=["ab1","abi"],
                accept_multiple_files=True,
                key="ab1_uploads"
            )

            ab1_records=[]
            ab1_errors=[]
            if ab1_files:
                for f in ab1_files:
                    try:
                        rec=parse_ab1_bytes(f.getvalue(),f.name)
                        ab1_records.append(rec)
                    except Exception as exc:
                        ab1_errors.append(f"{f.name}: {exc}")

                if ab1_errors:
                    for err in ab1_errors:
                        st.error(err)

                if ab1_records:
                    st.success(f"Loaded {len(ab1_records)} AB1 chromatogram(s).")
                    names=[r.name for r in ab1_records]
                    selected_name=st.selectbox("Chromatogram",names,key="ab1_selected")
                    rec=next(r for r in ab1_records if r.name==selected_name)

                    qs=quality_summary(rec.qualities)
                    suggested_left,suggested_right=suggested_trim(rec.qualities,min_q=20,window=10)

                    a,b,c,d=st.columns(4)
                    a.metric("Base calls",len(rec.sequence))
                    b.metric("Mean Q",f'{qs["mean_q"]:.1f}')
                    c.metric("Q20 bases",f'{100*qs["q20_fraction"]:.1f}%')
                    d.metric("Q30 bases",f'{100*qs["q30_fraction"]:.1f}%')

                    st.markdown("#### Quality profile")
                    components.html(quality_track_html(rec.qualities),height=190)

                    st.markdown("#### Suggested trimming")
                    t1,t2,t3=st.columns(3)
                    left_trim=t1.number_input(
                        "Trim left bases",0,max(0,len(rec.sequence)-1),
                        min(suggested_left,max(0,len(rec.sequence)-1)),
                        key=f"ab1_left_{selected_name}"
                    )
                    right_trim=t2.number_input(
                        "Trim right bases",0,max(0,len(rec.sequence)-1),
                        min(suggested_right,max(0,len(rec.sequence)-1)),
                        key=f"ab1_right_{selected_name}"
                    )
                    min_q=t3.number_input("Quality reference threshold",0,60,20,key=f"ab1_q_{selected_name}")

                    trimmed_end=len(rec.sequence)-int(right_trim) if int(right_trim) else len(rec.sequence)
                    trimmed_seq=rec.sequence[int(left_trim):trimmed_end] if trimmed_end>int(left_trim) else ""

                    st.write(
                        f"Suggested from Q20 moving-window rule: trim {suggested_left} base(s) from the left "
                        f"and {suggested_right} base(s) from the right."
                    )

                    st.markdown("#### Chromatogram trace")
                    if len(rec.sequence)>0:
                        default_start=max(1,int(left_trim)+1)
                        default_end=min(len(rec.sequence),default_start+59)
                        c1,c2=st.columns(2)
                        trace_start=c1.number_input(
                            "Trace start base",1,len(rec.sequence),default_start,key=f"trace_start_{selected_name}"
                        )
                        trace_end=c2.number_input(
                            "Trace end base",int(trace_start),len(rec.sequence),default_end,key=f"trace_end_{selected_name}"
                        )
                        components.html(
                            trace_window_html(rec,int(trace_start)-1,int(trace_end)),
                            height=340,
                            scrolling=True
                        )

                    st.markdown("#### Sequence")
                    st.code(trimmed_seq[:2000],language=None)

                    if rec.source_tags:
                        with st.expander("AB1 metadata"):
                            st.json(rec.source_tags)

                    st.markdown("### Align all AB1 base calls to the expected construct")
                    use_suggested=st.checkbox("Use automatic Q20-based trimming for all AB1 files",value=True)
                    if st.button("Align AB1-derived sequences",type="primary"):
                        read_pairs=[]
                        ab1_summary=[]
                        for rr in ab1_records:
                            qsum=quality_summary(rr.qualities)
                            ltrim,rtrim=suggested_trim(rr.qualities,min_q=20,window=10) if use_suggested else (0,0)
                            end=len(rr.sequence)-rtrim if rtrim else len(rr.sequence)
                            seq_for_align=rr.sequence[ltrim:end] if end>ltrim else ""
                            if seq_for_align:
                                read_pairs.append((rr.name,seq_for_align))
                            ab1_summary.append({
                                "file":rr.name,
                                "bases":len(rr.sequence),
                                "mean_q":round(qsum["mean_q"],2),
                                "q20_fraction":round(qsum["q20_fraction"],4),
                                "q30_fraction":round(qsum["q30_fraction"],4),
                                "trim_left":ltrim,
                                "trim_right":rtrim,
                            })

                        if read_pairs:
                            alns=align_many(expected,read_pairs)
                            st.session_state["ab1_alignments"]=alns
                            st.session_state["ab1_summary"]=ab1_summary
                            st.session_state["ab1_depth"]=combined_coverage(len(expected),alns)

                    ab1_alns=st.session_state.get("ab1_alignments",[])
                    if ab1_alns:
                        components.html(
                            sanger_tracks_svg(len(expected),ab1_alns,cr.left_junction,cr.right_junction),
                            height=min(760,100+28*len(ab1_alns)),
                            scrolling=True
                        )
                        adf=pd.DataFrame([{
                            "Read":a.name,
                            "Orientation":a.orientation,
                            "Reference start":a.ref_start+1,
                            "Reference end":a.ref_end,
                            "Identity %":round(a.identity,3),
                            "Mismatches":a.mismatches,
                            "Gaps":a.gaps,
                        } for a in ab1_alns])
                        st.dataframe(adf,width="stretch",hide_index=True)

                        cds=st.session_state.get("mutation_cds")
                        if cds and ab1_alns:
                            st.markdown("#### AB1 mutation consequence inspector")
                            ab1_names=[a.name for a in ab1_alns]
                            chosen_ab1=st.selectbox("AB1 aligned read",ab1_names,key="ab1_mut_read")
                            aa=next(a for a in ab1_alns if a.name==chosen_ab1)
                            # Build a reference-length observed sequence using aligned calls.
                            observed=list(expected)
                            for pos,base in aa.base_calls.items():
                                if 0<=pos<len(observed):
                                    observed[pos]=base
                            observed="".join(observed)
                            from alignment_tools import compare_sequences as _cmp_ab1
                            cmp_ab1=_cmp_ab1(expected,observed)
                            consequences=consequences_from_comparison(
                                expected,observed,cmp_ab1.variants,
                                cds_start0=cds["start0"],
                                cds_end0=cds["end0"],
                                strand=cds["strand"]
                            )
                            if consequences:
                                st.dataframe(pd.DataFrame(consequences_to_rows(consequences)),width="stretch",hide_index=True)
                                ml=[f"{x.dna_position_1based} | {x.consequence} | {x.protein_notation or ''}" for x in consequences]
                                mi=st.selectbox("Inspect AB1 mutation",range(len(ml)),format_func=lambda i:ml[i],key="ab1_mut_visual")
                                components.html(mutation_visual_html(consequences[mi]),height=330,scrolling=True)
                            else:
                                st.success("No coding-sequence differences detected in this AB1-derived read.")

                        adepth=st.session_state.get("ab1_depth")
                        if adepth:
                            components.html(coverage_svg(adepth),height=190)

        elif mode=="Whole-plasmid sequencing / assembly":
            st.subheader("Whole-plasmid sequencing / assembly confirmation")
            st.caption("The annotated final cloned vector is used as the expected reference. CloneOne anchors the sequenced assembly to the vector backbone first, evaluates the GOI separately, and then confirms the complete construct.")

            ref_meta=dict(getattr(cr,"metadata",{}) or {})
            ref_name=str(ref_meta.get("source_name") or ref_meta.get("source_filename") or st.session_state.get("project_name") or "Final_cloned_vector").strip()
            ref_name=ref_name.rsplit(".",1)[0] if ref_name else "Final_cloned_vector"
            regions=identify_reference_regions(
                expected, getattr(cr,"features",[]) or [], ref_meta,
                getattr(cr,"left_junction",None), getattr(cr,"right_junction",None),
            )
            ref_rows=[
                {"Reference component":"Vector backbone","Source":"Final cloned annotated vector","Status":"Identified as sequence outside the GOI region" if regions.has_goi else "Whole reference used; GOI coordinates unavailable"},
            ]
            if regions.has_goi:
                ref_rows.append({
                    "Reference component":regions.goi_name,
                    "Source":regions.source,
                    "Status":f"{int(regions.goi_start)+1:,}–{int(regions.goi_end):,} bp",
                })
            st.dataframe(pd.DataFrame(ref_rows),width="stretch",hide_index=True)

            st.markdown("### Sequenced vector input")
            assembly_upload_open=bool(st.session_state.get("assembly_upload_open_v2123",False))
            st.button(
                "Upload your sequence file",key="assembly_upload_toggle_v2123",type="secondary",
                on_click=_set_state_value,args=("assembly_upload_open_v2123",not assembly_upload_open),
            )
            assembly_record=None
            if assembly_upload_open:
                assembly_file=limited_file_uploader(
                    "Sequenced vector file",
                    role="plasmid",
                    slot="verification_assembly_upload_v2140",
                    type=SEQUENCE_UPLOAD_EXTENSIONS,
                    key="assembly_upload_v211",
                    label_visibility="collapsed",
                    help="Accepted: FASTA, TXT/SEQ, GenBank/ApE, EMBL and native SnapGene .dna.",
                )
                assembly_records=[]
                if assembly_file is not None:
                    try:
                        assembly_records=parse_sequence_upload(assembly_file)
                    except Exception as exc:
                        st.error(f"Could not parse sequenced-vector file: {exc}")
                if assembly_records:
                    if len(assembly_records)==1:
                        assembly_record=assembly_records[0]
                    else:
                        labels=[f"{r.get('name','record')} — {len(r.get('sequence','')):,} bp" for r in assembly_records]
                        idx=st.selectbox("Sequence record",range(len(labels)),format_func=lambda i:labels[i],key="assembly_record_v211")
                        assembly_record=assembly_records[int(idx)]
                    _show_sequence_import_warning(assembly_record)
                    if assembly_file is not None and assembly_record.get("sequence"):
                        sig=hashlib.sha1(assembly_file.getvalue()).hexdigest()
                        if st.session_state.get("assembly_upload_loaded_sig_v2123")!=sig:
                            st.session_state["assembly_paste_v211"]=assembly_record["sequence"]
                            st.session_state["assembly_upload_loaded_sig_v2123"]=sig

            paste_assembly=st.text_area(
                "Sequenced vector DNA",
                height=130,
                key="assembly_paste_v211",
                placeholder="Paste your DNA sequence here...",
                label_visibility="collapsed",
            )
            query_seq,assembly_record=_parse_dna_entry(paste_assembly,assembly_record,"Sequenced_vector")
            if query_seq:
                assembly_record=render_legacy_identity_summary(query_seq,assembly_record,key_prefix="assembly_input_metadata")
            query_name=str((assembly_record or {}).get("name") or "Sequenced_vector").strip() or "Sequenced_vector"
            if query_seq:
                qok,qmsg=validate_dna(query_seq)
                qcols=st.columns(3)
                qcols[0].metric("Sequenced length",f"{len(query_seq):,} bp")
                qcols[1].metric("Expected length",f"{len(expected):,} bp")
                qcols[2].metric("Length difference",f"{len(query_seq)-len(expected):+,} bp")
                if not qok:
                    st.error(qmsg)

                if qok and st.button("Confirm sequenced vector",type="primary",width="stretch",key="confirm_assembly_v211"):
                    with st.spinner("Anchoring to vector backbone and aligning the complete construct..."):
                        oriented=orient_query_by_backbone(expected,query_seq,regions)
                        cmp=oriented.get("comparison") or compare_sequences(expected,oriented["sequence"])
                        meta={
                            "reference_source":"Final Construct Validation",
                            "reference_name":ref_name,
                            "sequenced_name":query_name,
                            "sequenced_source":str((assembly_record or {}).get("source_filename") or "pasted DNA"),
                            "sequenced_format":str((assembly_record or {}).get("format") or "pasted DNA"),
                            "orientation":oriented["orientation"],
                            "circular_rotation_bp":int(oriented["rotation"]),
                            "backbone_anchor_matches":int(oriented["anchor_matches"]),
                            "reference_annotation_count":len(getattr(cr,"features",[]) or []),
                            "goi_coordinate_source":regions.source,
                        }
                        st.session_state["assembly_confirmation_v211"]={
                            "query":oriented["sequence"],
                            "query_name":query_name,
                            "reference_name":ref_name,
                            "comparison":cmp,
                            "regions":regions,
                            "metadata":meta,
                        }

            confirmation=st.session_state.get("assembly_confirmation_v211")
            if confirmation:
                result=confirmation["comparison"]
                regions=confirmation["regions"]
                aligned_query=confirmation["query"]
                query_name=confirmation["query_name"]
                ref_name=confirmation["reference_name"]
                metadata=confirmation["metadata"]
                exact=result.substitutions==0 and result.insertions==0 and result.deletions==0
                if exact:
                    st.success("PASS — the sequenced vector matches the expected final cloned vector.")
                else:
                    st.warning("Differences were detected between the sequenced vector and expected construct.")

                st.markdown("### Backbone → GOI → whole-vector confirmation")
                summary_rows=comparison_region_summary(result,regions)
                st.dataframe(pd.DataFrame(summary_rows),width="stretch",hide_index=True)
                prep=pd.DataFrame([
                    {"Alignment preparation":"Reference source","Result":"Final cloned annotated vector"},
                    {"Alignment preparation":"Sequenced orientation","Result":metadata.get("orientation","")},
                    {"Alignment preparation":"Circular coordinate rotation","Result":f"{int(metadata.get('circular_rotation_bp',0)):,} bp"},
                    {"Alignment preparation":"Backbone anchors matched","Result":int(metadata.get("backbone_anchor_matches",0))},
                ])
                st.dataframe(prep,width="stretch",hide_index=True)

                if result.variants:
                    with st.expander("Sequence differences",expanded=False):
                        st.dataframe(pd.DataFrame([
                            {"Type":v.type,"Reference position":v.ref_pos_1based,"Reference":v.ref,"Sequenced":v.alt}
                            for v in result.variants[:1000]
                        ]),width="stretch",hide_index=True)

                st.markdown("### Visual comparison")
                dpi_choice=_mouse_choice("Export resolution",["300 dpi","600 dpi"],"assembly_dpi_v211",default="300 dpi",columns=2)
                dpi=int(dpi_choice.split()[0])
                visual_image=comparison_visual_image(len(expected),result,regions,ref_name,query_name,dpi=dpi)
                visual_png=image_bytes(visual_image,"PNG",dpi=dpi)
                visual_tif=image_bytes(visual_image,"TIFF",dpi=dpi)
                visual_pdf=comparison_visual_pdf(visual_image,dpi=dpi)
                st.image(visual_png,width="stretch")
                st.markdown("#### Export Output")
                v1,v2,v3=st.columns(3)
                _cloning_download(v1, "Download visual PNG",visual_png,f"{query_name}_comparison_{dpi}dpi.png","image/png",width="stretch",key="assembly_png_v211")
                _cloning_download(v2, "Download visual TIF",visual_tif,f"{query_name}_comparison_{dpi}dpi.tif","image/tiff",width="stretch",key="assembly_tif_v211")
                _cloning_download(v3, "Download visual PDF",visual_pdf,f"{query_name}_comparison.pdf","application/pdf",width="stretch",key="assembly_visual_pdf_v211")

                st.markdown("### Line-by-line alignment")
                alignment_display=alignment_text(result,ref_name,query_name,width=72)
                st.code(alignment_display,language=None)
                alignment_pdf=line_alignment_pdf(result,ref_name,query_name,summary_rows,metadata,width=72)

                st.markdown("### Final confirmation report")
                zip_bytes=build_confirmation_zip(
                    expected,aligned_query,result,regions,ref_name,query_name,metadata,dpi=dpi
                )
                _cloning_download(st,
                    "Download complete Sequenced Construct Validation (.zip)",
                    zip_bytes,
                    f"{query_name}_CloneOne_confirmation.zip",
                    "application/zip",
                    type="primary",
                    width="stretch",
                    key="assembly_confirmation_zip_v211",
                )
                st.caption("ZIP contents: visual comparison PNG/PDF, line-by-line alignment PDF, confirmation summary CSV, variants CSV, metadata JSON, and expected/sequenced FASTA files.")

        else:
            st.subheader("Raw FASTQ — advanced")
            st.info(
                f"Raw FASTQ processing is intentionally secondary in CloneOne {__version__}. "
                "The recommended routine cloning workflow is Sanger FASTA alignment or direct whole-plasmid assembly comparison."
            )

    st.markdown("### Method and References")
    with st.expander("Sequencing validation method and limitations", expanded=False):
        st.markdown(
            "Reads are trimmed, oriented and compared against the supplied reference using deterministic local "
            "alignment and coverage calculations. Thresholds and calls require review against the original data."
        )

elif active_workflow_tab==TAB_AI_REVIEW:
    st.subheader("AI Review")
    st.info(
        "AI Review is an optional, user-initiated advisory layer. CloneOne never selects a provider, "
        "model, task or data-sharing level automatically. This release creates a request preview only "
        "and does not contact an external service."
    )
    if st.session_state.pop("ai_review_handoff_content_v2143",None):
        st.success(
            "The Design and Generate Plasmid/Vector audit JSON was transferred into the review context. "
            "It remains local to this session and has not been sent."
        )
    st.markdown("### Prepare a manual review")
    with st.form("ai_review_request_v2134"):
        tasks=st.multiselect(
            "Review tasks",
            [
                "Genomic sequence assessment",
                "Protein sequence assessment",
                "Cloning-strategy review",
                "Codon-optimization review",
                "Mutation-effect assessment",
                "Construct annotation review",
                "Alignment interpretation",
                "Scientific explanation or report",
            ],
            default=[],
            placeholder="Select one or more tasks",
        )
        biological_models=st.multiselect(
            "Biological AI models",
            ai_option_labels(BIOLOGICAL_MODELS),
            default=[],
            placeholder="No biological model selected",
        )
        general_reviewers=st.multiselect(
            "General AI reviewers",
            ai_option_labels(GENERAL_REVIEWERS),
            default=[],
            placeholder="No general reviewer selected",
        )
        st.caption("Enter a model identifier only for each general reviewer you select.")
        openai_model=st.text_input("OpenAI model identifier",placeholder="Enter the exact provider model identifier")
        claude_model=st.text_input("Claude model identifier",placeholder="Enter the exact provider model identifier")
        deepseek_model=st.text_input("DeepSeek model identifier",placeholder="Enter the exact provider model identifier")
        data_level=st.selectbox(
            "Data-sharing level",
            DATA_LEVELS,
            index=None,
            placeholder="Select what may be included",
        )
        content=st.text_area(
            "Sequence, calculated result or review context",
            height=220,
            placeholder="Paste only the information you intend to include in the preview.",
            key="ai_review_content_v2143",
        )
        consent=st.checkbox(
            "I reviewed these choices and understand that a future connected provider may receive the selected data."
        )
        preview_submitted=st.form_submit_button(
            "Create request preview",
            type="primary",
            icon=":material/preview:",
            width="stretch",
        )

    if preview_submitted:
        reviewer_ids={"OpenAI":openai_model,"Claude":claude_model,"DeepSeek":deepseek_model}
        try:
            st.session_state["ai_review_preview_v2134"]=build_review_request(
                tasks=tasks,
                biological_models=biological_models,
                general_reviewers=general_reviewers,
                reviewer_model_ids=reviewer_ids,
                data_level=data_level,
                content=content,
                consent=consent,
            )
        except ReviewRequestError as exc:
            st.error(str(exc))

    preview=st.session_state.get("ai_review_preview_v2134")
    if preview:
        st.markdown("### Request preview")
        st.json(preview)
        _cloning_download(st,
            "Download request preview",
            json.dumps(preview,indent=2).encode("utf-8"),
            "CloneOne_AI_review_request_preview.json",
            "application/json",
            icon=":material/download:",
            width="stretch",
        )
        st.warning(
            "This preview has not been sent. AI output must not overwrite deterministic CloneOne results "
            "or be presented as experimental validation."
        )
    st.markdown("### Method and References")
    with st.expander("Review method and limitations", expanded=False):
        st.markdown(
            "AI Review creates a user-controlled request preview only. It does not contact an external provider "
            "in this release, and any future model output must remain separate from deterministic results."
        )

elif active_workflow_tab==TAB_TUTORIAL:
    st.subheader("Tutorial")
    with st.container():
        tutorial_section=_section_nav(
            [
                ("getting-started","Getting started"),
                ("tools","Tool tutorials"),
                ("workflow","Complete workflow"),
            ],
            "tutorial_section_v2135",
            "getting-started",
        )
        if tutorial_section=="getting-started":
            st.markdown("### Getting started")
            st.markdown(
                "1. Open a validated tool without signing in.\n"
                "2. Paste a sequence or upload an allowed sequence file.\n"
                "3. Choose the analysis settings and review the in-silico result.\n"
                "4. Download results you want to keep before resetting or closing the app."
            )
            st.warning(
                "Do not upload identifiable human genetic, patient, clinical, confidential or proprietary data."
            )
            st.info("CloneOne Resources contains tutorial content only; application distribution and installation are not published there.")
        elif tutorial_section=="tools":
            st.markdown("### Tool tutorials")
            st.markdown(
                "- **GOI Optimization Tool:** prepare an expression-oriented CDS and inspect every change.\n"
                "- **GOI Cloning Tool:** plan restriction cloning, Gibson Assembly, Golden Gate or recombination.\n"
                "- **Final Construct Validation:** review features, reading frames and plasmid maps.\n"
                "- **Suggested Cloning Primers:** design and export primers from the final construct.\n"
                "- **Sequenced Construct Validation:** compare the expected construct with sequencing results.\n"
                "- **AI Review:** manually prepare an optional advisory review request."
            )
        else:
            st.markdown("### Complete workflow")
            st.write(
                "The recommended order is GOI optimization → cloning design → construct annotation → "
                "sequence alignment. Project storage is disabled; download each result you need to retain. "
                "AI Review is optional and remains separate from deterministic validation."
            )

elif active_workflow_tab==TAB_FAQ:
    st.subheader("FAQ")
    with st.expander("Do I have to use the tools in order?",expanded=True):
        st.write("No. Each implemented scientific tool can be used independently.")
    with st.expander("Where is Project Directory?"):
        st.write("Project Directory is disabled in the public beta; download results you want to keep.")
    with st.expander("Can I install CloneOne from Resources?"):
        st.write("No. The public Resources page provides the tutorial only and does not publish application downloads or installation instructions.")
    with st.expander("Which sequence files can I import?"):
        st.write("The accepted formats and size limit are shown beside each uploader.")

elif active_workflow_tab==TAB_ABOUT:
    st.subheader("About CloneOne")
    st.write(
        "CloneOne is a focused molecular-cloning workbench for preparing a gene of interest, planning common "
        "cloning strategies, reviewing the resulting construct and comparing the designed vector with sequencing data. "
        "Its purpose is to keep sequence changes and cloning intermediates visible in one connected workflow."
    )
    st.markdown("### What CloneOne provides")
    st.markdown("""
- GOI preparation and expression-oriented sequence design.
- Restriction cloning, Gibson Assembly, Golden Gate and homology/recombination workflows.
- Annotated final-vector review with strand-aware plasmid maps.
- Primer planning and expected-versus-sequenced vector confirmation.
- Memory-only input processing with explicit result downloads.
- Optional, manually configured AI-review request previews.
""")
    st.markdown("### How it works")
    st.write(
        "CloneOne performs its scientific calculations locally using established deterministic sequence-analysis "
        "methods. The same input sequence and settings are intended to produce the same computational result. "
        "AI Review is separate, optional and manual; it cannot modify or approve a sequence automatically."
    )
    st.markdown("### Scientific reliability")
    st.write(
        "Exact sequence operations such as translation, motif matching, restriction-site checks and sequence comparison "
        "are deterministic for the supplied input. Design outputs such as primers, codon optimization and cloning plans "
        "remain in-silico predictions and should be verified against the experimental system. CloneOne therefore does not "
        "claim a single universal accuracy percentage and is not a diagnostic or clinical system."
    )
    st.markdown("### Performance")
    st.write(
        "CloneOne is designed for interactive CDS- and plasmid-scale work. Routine sequence analysis and cloning simulations "
        "run locally and are intended to respond during the working session. It is not intended to replace dedicated "
        "high-throughput genome or NGS analysis pipelines."
    )
    st.markdown("### Scope compared with established platforms")
    comparisons=[
        ("CloneOne","Focused, local workflow for GOI preparation, cloning intermediates, final construct review and sequence confirmation."),
        ("Benchling","Broader cloud R&D environment with collaboration, ELN, registry, inventory and organization-scale data workflows."),
        ("Geneious Prime","Broader desktop molecular-biology and bioinformatics environment with extensive sequence-analysis and genomics capabilities."),
    ]
    for name,description in comparisons:
        st.markdown(f"**{name}**")
        st.write(description)
    st.caption(
        "The comparison describes product scope rather than declaring one platform universally superior. CloneOne is intended "
        "to remain lightweight and cloning-focused, while Benchling and Geneious Prime cover substantially broader use cases."
    )

elif active_workflow_tab==TAB_PRICING:
    st.subheader("Free public beta")
    st.markdown("## €0")
    st.write("CloneOne has no login, advertising, payment, subscription or premium tier.")

elif active_workflow_tab==TAB_CONTACT:
    st.subheader("Contact & Support")
    st.markdown(
        f"- General enquiries: [{CONTACT_EMAIL}](mailto:{CONTACT_EMAIL})\n"
        f"- Technical support and security: [{SUPPORT_EMAIL}](mailto:{SUPPORT_EMAIL})\n"
        f"- Privacy requests: [{PRIVACY_EMAIL}](mailto:{PRIVACY_EMAIL})\n"
        f"- Operator administration: [{ADMIN_EMAIL}](mailto:{ADMIN_EMAIL})"
    )
    st.caption(
        "Do not include sequence data, passwords, API keys, patient information or confidential "
        "project material in a support email."
    )
    st.markdown("### Version & system information")
    st.code(
        f"CloneOne {__version__}\n"
        f"Python {platform.python_version()}\n"
        f"Operating system: {platform.system()} {platform.release()}\n"
        f"Architecture: {platform.machine()}\n"
        f"Executable: {sys.executable}",
        language=None,
    )
