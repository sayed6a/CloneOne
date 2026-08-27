from __future__ import annotations
import copy
import hashlib
import html
import json
import os
import platform
import sys
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from cloneone import __version__
from cloneone.ai import BIOLOGICAL_MODELS, GENERAL_REVIEWERS, ReviewRequestError, build_review_request
from cloneone.ai.registry import labels as ai_option_labels
from cloneone.ai.requests import DATA_LEVELS
from cloneone.auth import configured_auth_provider, development_auth_bypass
from cloneone.distribution import configured_downloads
from cloneone.support_feedback import (
    load_comments,
    save_bug_report,
    save_comment,
    save_support_request,
)

VERSION_SLUG = "v" + __version__.replace(".", "_")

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
    plasmid_svg,linear_map_svg,sequence_window_html,protein_window_html,
    coverage_svg,sanger_tracks_svg,
)
from construct_review_tools import (
    window_bounds,translation_window,features_near_locus,feature_label,apply_window_edit,
)
from branding import cloneone_logo_svg
from report_tools import build_cloneone_pdf, clone_results_csv
from ab1_tools import parse_ab1_bytes, quality_summary, suggested_trim, trace_window_html, quality_track_html
from project_tools import build_project_package
from project_repository import (
    PROJECT_SUBFOLDERS, CATEGORY_LABELS, default_workspace_root, ensure_workspace, list_projects,
    create_project, list_files as project_list_files, upload_like as project_upload_like,
    proposed_fasta_path, save_fasta as save_project_fasta, project_summary,
)
from mutation_tools import consequences_from_comparison, consequences_to_rows, consequence_summary, mutation_visual_html
from expression_tools import HOSTS, PREFERRED, optimize_cds, optimize_disfavored_cds, expression_assessment, buffer_guidance, RESTRICTION_SITES
from expression_architecture import DONOR_GROUPS, EXPRESSION_HOSTS, COMPONENT_LIBRARY, donor_expression_transition, component_options_for_host, resolve_component, design_expression_construct
from expression_report import build_expression_package
from expression_visualization import legend_html, final_construct_html, full_design_change_table_rows
from final_review_tools import (
    FRAME_LABELS, annotated_plasmid_pdf, annotated_plasmid_raster, annotated_plasmid_svg,
    apply_review_edit, codon_protein_rows, construct_from_record, merge_features, normalize_strict_dna,
    metadata_auto_annotations, suggested_gene_name, six_frame_translations,
)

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

TAB_PROJECTS="Create Project Directory"
TAB_SELECT_DIRECTORY="Select Directory"
TAB_EXPRESSION="GOI Optimization Tool"
st.caption("Configure the GOI optimization settings first. The sequence workspace is kept below the settings panel for a cleaner tool layout.")
TAB_INPUTS="GOI Cloning Tool"
TAB_CONSTRUCT="Construct Annotation Tool"
TAB_VERIFICATION="Construct Alignment Tool"
TAB_AI_REVIEW="AI Review"
TAB_TUTORIAL="Tutorial"
TAB_DOWNLOAD="Download"
TAB_FAQ="FAQ & Comments"
TAB_ABOUT="About CloneOne"
TAB_PRICING="Premium & Pricing"
TAB_CONTACT="Contact & Support"
WORKFLOW_TABS=[
    TAB_PROJECTS,
    TAB_SELECT_DIRECTORY,
    TAB_EXPRESSION,
    TAB_INPUTS,
    TAB_CONSTRUCT,
    TAB_VERIFICATION,
    TAB_AI_REVIEW,
    TAB_TUTORIAL,
    TAB_DOWNLOAD,
    TAB_FAQ,
    TAB_ABOUT,
    TAB_PRICING,
    TAB_CONTACT,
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


def _request_scroll_top():
    st.session_state["scroll_top_requested_v2101"]=True


def _scroll_to_top_if_requested():
    """Scroll the actual Streamlit viewport to the CloneOne header after main-window navigation."""
    if not st.session_state.pop("scroll_top_requested_v2101",False):
        return
    components.html(
        """<script>
        (() => {
          try {
            const w = window.parent;
            const d = w.document;
            const marker = "cloneoneMainScrollTopV2132";

            const scrollTop = () => {
              const candidates = [
                d.querySelector('[data-testid="stMain"]'),
                d.querySelector('section.main'),
                d.querySelector('[data-testid="stAppViewContainer"]'),
                d.scrollingElement,
                d.documentElement,
                d.body,
              ].filter(Boolean);

              const visited = new Set();
              for (const el of candidates) {
                if (visited.has(el)) continue;
                visited.add(el);
                try {
                  el.scrollTop = 0;
                  if (typeof el.scrollTo === "function") {
                    el.scrollTo({top: 0, left: 0, behavior: "auto"});
                  }
                } catch (_) {}
              }

              try {
                w.scrollTo({top: 0, left: 0, behavior: "auto"});
                w.scrollTo(0, 0);
              } catch (_) {}
            };

            d.documentElement.dataset.cloneoneMainScrollTop = marker;

            scrollTop();
            [25, 80, 180, 320].forEach((delay) => w.setTimeout(scrollTop, delay));
            w.requestAnimationFrame(scrollTop);
          } catch (_) {}
        })();
        </script>""",
        height=0,
    )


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
            use_container_width=True,
            on_click=_set_state_value,
            args=(key,opt),
        )
    return st.session_state.get(key)


def _auth_is_configured():
    try:
        return bool(st.secrets.get("auth"))
    except Exception:
        return False


def _is_authenticated():
    if development_auth_bypass():
        return True
    try:
        return bool(st.user.is_logged_in)
    except Exception:
        return False


def _current_user_label():
    if development_auth_bypass():
        return "Local development user"
    for key in ("name","email"):
        try:
            value=st.user.get(key)
        except Exception:
            value=None
        if value:
            return str(value)
    return "Signed-in user"


def _render_login_landing():
    """Render the minimal first display until the full landing page is designed."""
    left,center,right=st.columns([1.15,2.7,1.15])
    with center:
        with st.container(border=True):
            st.markdown("## Welcome to CloneOne")
            st.markdown("### Free use — login required")
            st.write(
                "Sign in before creating or selecting a project directory and before running "
                "any CloneOne scientific tool."
            )
            if _auth_is_configured():
                if st.button(
                    "Log in to CloneOne",
                    type="primary",
                    icon=":material/login:",
                    use_container_width=True,
                    key="cloneone_login_v2135",
                ):
                    try:
                        provider=configured_auth_provider()
                        if provider:
                            st.login(provider)
                        else:
                            st.login()
                    except Exception as exc:
                        st.error(f"Login could not be started: {exc}")
            else:
                st.button(
                    "Log in to CloneOne",
                    type="primary",
                    icon=":material/login:",
                    use_container_width=True,
                    disabled=True,
                    key="cloneone_login_unconfigured_v2135",
                )
                st.info(
                    "Secure sign-in has not been connected in this installation yet. "
                    "Configure an OpenID Connect provider before public use."
                )
            st.caption(
                "This is the temporary login-first display. The public landing-page design can be "
                "added later without changing the authentication gate."
            )


def _workflow_nav():
    """Render grouped CloneOne navigation vertically in the left sidebar."""
    active=st.session_state.get("workflow_tabs",TAB_PROJECTS)
    with st.sidebar:
        groups=(
            ("Project Directory",(TAB_PROJECTS,TAB_SELECT_DIRECTORY)),
            ("Tools",(TAB_EXPRESSION,TAB_INPUTS,TAB_CONSTRUCT,TAB_VERIFICATION,TAB_AI_REVIEW)),
            ("Resources",(TAB_TUTORIAL,TAB_DOWNLOAD,TAB_FAQ)),
            ("Company",(TAB_ABOUT,TAB_PRICING,TAB_CONTACT)),
        )
        item_index=0
        for heading,items in groups:
            st.markdown(f"### {heading}")
            for label in items:
                st.button(
                    label,
                    key=f"workflow_nav_{item_index}_{VERSION_SLUG}",
                    type="primary" if active==label else "secondary",
                    use_container_width=True,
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
            use_container_width=True,
            on_click=_set_state_value,
            args=(key,sid),
        )
    return active


def _render_download_panel():
    """Render the same configured releases in Tutorial and About."""
    for item in configured_downloads():
        with st.container(border=True):
            st.markdown(f"**{item['label']}**")
            st.caption(str(item["artifact"]))
            st.link_button(
                "Open download",
                str(item["url"]),
                disabled=not bool(item["available"]),
                width="stretch",
                icon=":material/download:",
            )
            if not item["available"]:
                st.caption("Coming soon — the release link has not been published yet.")


def _render_install_guide():
    """Render platform instructions with the shared download choices."""
    st.markdown("### How to install CloneOne")
    st.write("Choose your platform manually. Download links are enabled only after an official release is configured.")
    platform_choice=_section_nav(
        [
            ("windows","Windows"),
            ("macos","macOS"),
            ("linux","Linux"),
            ("python","Python / pip"),
            ("source","Run from source"),
        ],
        "tutorial_install_platform_v2134",
        "windows",
    )
    relevant={
        "windows":{"windows"},
        "macos":{"mac-apple","mac-intel"},
        "linux":{"linux"},
        "python":{"source"},
        "source":{"source"},
    }[platform_choice]
    for item in configured_downloads():
        if item["identifier"] not in relevant:
            continue
        with st.container(border=True):
            st.markdown(f"**{item['label']}**")
            st.caption(str(item["artifact"]))
            st.link_button(
                "Open download",
                str(item["url"]),
                disabled=not bool(item["available"]),
                width="stretch",
                icon=":material/download:",
            )
            if not item["available"]:
                st.caption("Coming soon — the official package has not been published yet.")
    if platform_choice=="windows":
        st.markdown("1. Download the signed `.exe` installer.\n2. Open it and follow the setup wizard.\n3. Launch CloneOne from the Start menu.")
    elif platform_choice=="macos":
        st.markdown("1. Choose Apple silicon for M1–M4 Macs, or Intel for older Macs.\n2. Open the `.dmg`.\n3. Drag CloneOne to Applications and launch it there.")
    elif platform_choice=="linux":
        st.markdown("1. Download the `.AppImage`.\n2. Mark it executable.\n3. Open the package from your applications menu or terminal.")
    elif platform_choice=="python":
        st.code("python -m pip install cloneone\ncloneone",language="bash")
        st.caption("The pip command becomes available after CloneOne is published to a Python package index.")
    else:
        st.code(
            "python -m venv .venv\nsource .venv/bin/activate\npython -m pip install -e .\ncloneone",
            language="bash",
        )
        st.caption("On Windows, activate with `.venv\\Scripts\\activate`.")


def _clear_state(prefixes=(), exact=()):
    for key in list(st.session_state.keys()):
        if key in exact or any(str(key).startswith(prefix) for prefix in prefixes):
            st.session_state.pop(key,None)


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
    """Clear scientific state while preserving the selected local project workspace."""
    keep={
        "cloneone_workspace_root_v212":st.session_state.get("cloneone_workspace_root_v212",str(default_workspace_root())),
        "active_project_name_v212":st.session_state.get("active_project_name_v212",""),
    }
    if st.session_state.get("project_name"):
        keep["project_name"]=st.session_state["project_name"]
    for key in list(st.session_state.keys()):
        if key not in keep:
            st.session_state.pop(key,None)
    st.session_state.update(keep)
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
    incoming=copy.deepcopy(st.session_state.get("review_incoming_construct_v292"))
    incoming_circular=st.session_state.get("review_incoming_circular_v292")
    incoming_digest=copy.deepcopy(st.session_state.get("review_incoming_digest_v292"))
    incoming_fragment=st.session_state.get("review_incoming_fragment_v292")
    _clear_state(
        prefixes=("review_","construct_edit_","construct_last_","sanger","assembly","clone_","ab1_","mutation_"),
        exact=("expected",),
    )
    if incoming is not None:
        st.session_state["review_incoming_construct_v292"]=incoming
        st.session_state["review_incoming_circular_v292"]=incoming_circular
        st.session_state["review_incoming_digest_v292"]=incoming_digest
        st.session_state["review_incoming_fragment_v292"]=incoming_fragment
    st.session_state["workflow_tabs"]=TAB_CONSTRUCT
    _request_scroll_top()


def _reset_verification():
    """Reset only Construct Alignment Tool; all upstream reviewed-vector data remain available."""
    _clear_state(prefixes=("sanger","assembly","confirmation_","clone_","ab1_","verification_","mutation_"))
    st.session_state["workflow_tabs"]=TAB_VERIFICATION
    _request_scroll_top()


def _go_to_workflow_tab(label):
    st.session_state["workflow_tabs"]=label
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
    _load_newly_cloned_vector_into_review()
    st.session_state["workflow_tabs"]=TAB_CONSTRUCT
    _request_scroll_top()


def _stay_in_final_review(section: str | None = None):
    st.session_state["workflow_tabs"]=TAB_CONSTRUCT
    if section:
        mapping={
            "Translate cloned vector and verify":"dna",
            "Annotate final Vector":"annotate",
            "Suggested Cloning Primers":"primers",
            # Backward-compatible callback names from 2.9/2.10.
            "2 · DNA and translation review":"dna",
            "3 · Annotation":"annotate",
            "4 · Final annotated plasmid map":"annotate",
            "5 · Optional primer review":"primers",
        }
        st.session_state["review_analysis_section_v210"]=mapping.get(section,section)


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
    raw=st.session_state.get("cloneone_workspace_root_v212",str(default_workspace_root()))
    try:
        root=ensure_workspace(raw)
    except Exception:
        root=ensure_workspace(default_workspace_root())
        st.session_state["cloneone_workspace_root_v212"]=str(root)
    return root


def _available_projects():
    try:
        return list_projects(_workspace_root())
    except Exception:
        return []


def _active_project_name():
    """Return only an explicitly selected project; never auto-select the first project."""
    projects=_available_projects()
    names=[p.name for p in projects]
    current=str(st.session_state.get("active_project_name_v212","") or "")
    if current not in names:
        current=""
        st.session_state["active_project_name_v212"]=""
        st.session_state.pop("project_name",None)
    elif current:
        st.session_state["project_name"]=current
    return current


def _project_file_editor(category,key_prefix,label,feature_selection=False):
    project=_active_project_name()
    if not project:
        st.info("Create or select a CloneOne project first in Project Directory.")
        return "",None
    files=project_list_files(_workspace_root(),project,category,fasta_only=True)
    if not files:
        st.info(f"No FASTA files are stored in {category} for project '{project}'.")
        return "",None
    selected=st.selectbox(
        label,
        range(len(files)),
        format_func=lambda i:files[i].name,
        key=f"{key_prefix}_project_file_v212",
    )
    upload=project_upload_like(files[int(selected)])
    return _uploaded_sequence_editor(upload,f"{key_prefix}_project",feature_selection=feature_selection,label=label,editable=False)


def _save_to_cloneone_panel(sequence,suggested_filename,category,key_prefix,header=None):
    if not sequence:
        return
    st.markdown("#### Save to CloneOne")

    projects=_available_projects()
    names=[p.name for p in projects]
    current=_active_project_name()
    untitled="Untitled"

    if current in names:
        options=[current]+[name for name in names if name!=current]
        default_project=current
    else:
        options=[untitled]+[name for name in names if name!=untitled]
        default_project=untitled
        st.caption(
            "No active project is selected. Save to CloneOne will use the Untitled project "
            "unless you choose an existing project here."
        )

    save_key=f"{key_prefix}_save_project_v212"
    if st.session_state.get(save_key) not in options:
        st.session_state[save_key]=default_project

    chosen=st.selectbox(
        "Project",
        options,
        index=options.index(st.session_state.get(save_key,default_project)),
        key=save_key,
    )

    chosen_exists=chosen in names
    target=proposed_fasta_path(_workspace_root(),chosen,category,suggested_filename) if chosen_exists else None

    if target is None:
        st.caption(f"Destination: {chosen}/ (project will be created when you save)")
        if st.button("Save FASTA to CloneOne",type="primary",key=f"{key_prefix}_save_v212",use_container_width=True):
            saved=save_project_fasta(
                _workspace_root(),chosen,category,suggested_filename,sequence,
                header=header,collision="error",
            )
            st.success(f"Saved: {saved.name}")
        return

    st.caption(f"Destination: {chosen}/{target.name}")
    if target.exists():
        st.warning(f"{target.name} already exists in this project.")
        c1,c2=st.columns(2)
        if c1.button("Replace existing file",key=f"{key_prefix}_replace_v212",use_container_width=True):
            saved=save_project_fasta(_workspace_root(),chosen,category,target.name,sequence,header=header,collision="replace")
            st.success(f"Saved: {saved.name}")
        if c2.button("Save as copy",key=f"{key_prefix}_copy_v212",use_container_width=True):
            saved=save_project_fasta(_workspace_root(),chosen,category,target.name,sequence,header=header,collision="copy")
            st.success(f"Saved: {saved.name}")
    else:
        if st.button("Save FASTA to CloneOne",type="primary",key=f"{key_prefix}_save_v212",use_container_width=True):
            saved=save_project_fasta(_workspace_root(),chosen,category,target.name,sequence,header=header,collision="error")
            st.success(f"Saved: {saved.name}")


if not _is_authenticated():
    _render_login_landing()
    st.stop()

with st.sidebar:
    st.markdown(f"**CloneOne {__version__}**")
    st.caption(f"Signed in as {_current_user_label()}")
    current_project=_active_project_name()
    st.caption(f"Active project: {current_project or 'None selected'}")
    if development_auth_bypass():
        st.caption("Development authentication bypass is active.")
    elif st.button(
        "Log out",
        icon=":material/logout:",
        use_container_width=True,
        key="cloneone_logout_v2135",
    ):
        st.logout()
    st.divider()

if st.session_state.get("workflow_tabs") not in WORKFLOW_TABS:
    st.session_state["workflow_tabs"]=TAB_PROJECTS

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

    st.caption(
        f"Loaded {record.get('format','sequence')} • {record.get('name',uploaded_file.name)} • "
        f"{len(record['sequence']):,} bp • {record.get('topology','linear')}"
    )
    if record.get("description"):
        st.caption(record["description"])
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
            st.dataframe(pd.DataFrame(rows),use_container_width=True,hide_index=True)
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
        uploaded=st.file_uploader(
            label, type=SEQUENCE_UPLOAD_EXTENSIONS, key=f"{key_prefix}_upload",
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

    pasted=st.text_area(
        label, height=height, key=text_key, label_visibility="collapsed",
        placeholder="Paste your DNA sequence here...",
    )
    return clean_sequence(pasted)


active_workflow_tab=_workflow_nav()
_scroll_to_top_if_requested()

if active_workflow_tab==TAB_PROJECTS:
    st.subheader("Create Project Directory")
    st.caption("Create a new CloneOne project inside the currently selected workspace directory.")
    st.markdown("**Current workspace directory**")
    st.code(str(_workspace_root()),language=None)
    with st.container(border=True):
        st.markdown("### New project directory")
        new_project=st.text_input("Project name",key="new_project_name_v212",placeholder="e.g. fliC_clone",max_chars=15,help="Maximum 15 characters.")
        if st.button("Create project directory",type="primary",use_container_width=True,key="create_project_v212"):
            try:
                info=create_project(_workspace_root(),new_project)
                st.session_state["active_project_name_v212"]=info.name
                st.session_state["project_name"]=info.name
                st.session_state["project_notice_v2135"]=("success",f"Project directory created and selected: {info.name}")
                st.session_state["workflow_tabs"]=TAB_SELECT_DIRECTORY
                _request_scroll_top()
                st.rerun()
            except Exception as exc:
                st.error(str(exc))
    st.caption("To use another workspace or activate an existing project, open Select Directory.")

elif active_workflow_tab==TAB_SELECT_DIRECTORY:
    st.subheader("Select Directory")
    notice=st.session_state.pop("project_notice_v2135",None)
    if notice:
        (st.success if notice[0]=="success" else st.error)(notice[1])

    st.markdown("### Workspace directory")
    st.caption("Choose the parent directory that contains your CloneOne project directories.")
    current_root=str(_workspace_root())
    path_col,select_col=st.columns([6.4,1.0],gap="small",vertical_alignment="bottom")
    with path_col:
        root_value=st.text_input(
            "Workspace directory path",
            value=current_root,
            key="workspace_root_input_v2135",
            label_visibility="collapsed",
        )
    with select_col:
        if st.button("Select",use_container_width=True,key="use_workspace_root_v2135"):
            try:
                new_root=ensure_workspace(root_value)
                st.session_state["cloneone_workspace_root_v212"]=str(new_root)
                st.session_state["active_project_name_v212"]=""
                st.session_state.pop("project_name",None)
                st.session_state["project_notice_v2135"]=("success",f"Workspace selected: {new_root}")
                st.rerun()
            except Exception as exc:
                st.error(f"Could not use this directory: {exc}")

    st.markdown("### Select an existing project directory")
    projects=_available_projects()
    names=[project.name for project in projects]
    if not names:
        st.info("No CloneOne project directories were found in this workspace.")
        st.button(
            "Create a project directory",
            type="primary",
            use_container_width=True,
            on_click=_go_to_workflow_tab,
            args=(TAB_PROJECTS,),
            key="select_directory_create_project_v2135",
        )
    else:
        placeholder="— Select a project directory —"
        selected=st.selectbox(
            "Project directory",
            [placeholder]+names,
            index=0,
            key="project_directory_selector_v2135",
        )
        activate_col,clear_col=st.columns(2)
        if activate_col.button(
            "Use selected directory",
            type="primary",
            use_container_width=True,
            disabled=selected==placeholder,
            key="activate_project_directory_v2135",
        ):
            st.session_state["active_project_name_v212"]=selected
            st.session_state["project_name"]=selected
            st.session_state["project_notice_v2135"]=("success",f"Active project directory: {selected}")
            st.rerun()
        if clear_col.button(
            "Clear selection",
            use_container_width=True,
            disabled=not bool(_active_project_name()),
            key="clear_project_directory_v2135",
        ):
            st.session_state["active_project_name_v212"]=""
            st.session_state.pop("project_name",None)
            st.session_state["project_notice_v2135"]=("success","Active project directory cleared.")
            st.rerun()

    with st.expander("All project directories",expanded=True):
        if not projects:
            st.caption("No CloneOne project directories are available in this workspace.")
        else:
            st.dataframe(
                pd.DataFrame([
                    {
                        "Project directory":project.name,
                        "Files":len(project_list_files(_workspace_root(),project.name,None,fasta_only=False)),
                        "Path":str(project.path),
                    }
                    for project in projects
                ]),
                use_container_width=True,
                hide_index=True,
            )

    active_name=_active_project_name()
    if active_name:
        st.markdown("### Active project directory")
        active_path=_workspace_root()/active_name
        st.code(str(active_path),language=None)
        files=project_list_files(_workspace_root(),active_name,None,fasta_only=False)
        if files:
            st.dataframe(
                pd.DataFrame([
                    {
                        "File":file_path.name,
                        "Size":f"{file_path.stat().st_size:,} bytes",
                        "Path":str(file_path),
                    }
                    for file_path in files
                ]),
                use_container_width=True,
                hide_index=True,
            )
        else:
            st.caption("This project directory does not contain saved files yet.")
    else:
        st.caption("No active project directory is selected.")

elif active_workflow_tab==TAB_EXPRESSION:
    title_left,title_mid,title_right=st.columns([1.05,4.2,1.45])
    with title_mid:
        st.markdown("<h2 style='text-align:center;margin:.15rem 0 .4rem 0;'>GOI Optimization Tool</h2>",unsafe_allow_html=True)
    with title_right:
        st.button("Reset GOI Optimization Tool",use_container_width=True,on_click=_reset_optimize_goi,key="reset_optimize_goi_v210")

    # Read the current widget-backed sequence before drawing the settings panel.
    # Streamlit updates session_state before each rerun, so settings can react to
    # the current sequence even though the large sequence editor is rendered below.
    _expr_record=None
    expr_input=clean_sequence(st.session_state.get("expr_cds",""))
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
            expression_host=st.selectbox("Expression host",list(EXPRESSION_HOSTS.keys()),key="expr_host_v22")
            transition=donor_expression_transition(donor_group,expression_host)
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

        host_pref_name = expression_host if expression_host in PREFERRED else (
            "E. coli BL21(DE3)" if EXPRESSION_HOSTS[expression_host]["group"]=="Bacterium"
            else "Saccharomyces cerevisiae" if EXPRESSION_HOSTS[expression_host]["group"]=="Yeast"
            else "HEK293" if EXPRESSION_HOSTS[expression_host]["group"]=="Mammal"
            else "Sf9 / Sf21" if EXPRESSION_HOSTS[expression_host]["group"]=="Insect"
            else "E. coli BL21(DE3)"
        )
        preferred_map=PREFERRED[host_pref_name]
        n_opts=component_options_for_host(expression_host,"N")
        c_opts=component_options_for_host(expression_host,"C")
        component_custom={}

        with codon_col:
            st.markdown("### Optimize Codons")
            if transition["five_prime_required"]:
                five_prime_enabled=st.checkbox(
                    "Adapt the early coding region for the expression host",
                    value=True,
                    help="Allows host-fit codon changes in approximately the first 20 codons.",
                    key="five_prime_enabled_v22",
                )
            else:
                five_prime_enabled=False
                st.checkbox(
                    "Adapt the early coding region for the expression host",
                    value=False,disabled=True,
                    help="Off by default because donor and expression host are closely matched.",
                    key="five_prime_locked_v22",
                )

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
                use_container_width=True,
                on_click=_set_state_value,
                args=("expr_upload_open_v2123",not expr_upload_open),
            )
            if expr_upload_open:
                expr_file=st.file_uploader(
                    "GOI sequence file",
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
                placeholder="e.g. fliC",
                help="Metadata is used when available. FASTA/TXT inputs without a useful gene name require a user-entered name.",
            )

        expr_input=clean_sequence(
            st.text_area(
                "GOI DNA sequence",
                height=320,
                key="expr_cds",
                placeholder="Paste your DNA sequence here...",
            )
        )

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
            st.warning("No usable GOI name was found in the input metadata. Enter the GOI name before optimization, for example fliC.")

        expr_ok=False
        native_stop_present=False
        current_start="—"
        if expr_input:
            expr_ok=(len(expr_input)%3==0 and all(b in "ACGT" for b in expr_input))
            native_stop_present=expr_input.endswith(("TAA","TAG","TGA"))
            current_start=expr_input[:3] if len(expr_input)>=3 else "—"
        gc_now=(100.0*(expr_input.count("G")+expr_input.count("C"))/len(expr_input)) if expr_input else 0.0
        m1,m2,m3,m4=st.columns(4)
        m1.metric("Bases",f"{len(expr_input):,}")
        m2.metric("GC",f"{gc_now:.1f}%" if expr_input else "—")
        m3.metric("Reading frame","In frame" if expr_input and len(expr_input)%3==0 else ("Check length" if expr_input else "—"))
        m4.metric("Terminal stop","Detected" if native_stop_present else ("Not detected" if expr_input else "—"))
        if expr_input and not expr_ok:
            st.error("Enter an A/C/G/T coding sequence whose length is divisible by 3.")

        action_space,action_col=st.columns([4.2,1.3])
        with action_col:
            run_design=st.button("OPTIMIZE GOI",type="primary",key="run_expression_v210",use_container_width=True)

    if run_design:
        if not expr_ok:
            _workflow_error("Enter a valid CDS before running expression design.", "Reset GOI Optimization Tool")
        elif not str(goi_name or "").strip():
            _workflow_error("Enter the GOI / gene name before running expression design.", "Reset GOI Optimization Tool")
        elif c_selected and native_stop_present and not remove_terminal_stop:
            _workflow_error("Remove the target stop codon before adding a C-terminal tag/component.", "Reset GOI Optimization Tool")
        else:
            try:
                n_components=[]
                c_components=[]
                for name in n_selected:
                    aa,dna=component_custom.get(name,("",""))
                    n_components.append(resolve_component(name,"N",preferred_map,aa,dna))
                for name in c_selected:
                    aa,dna=component_custom.get(name,("",""))
                    c_components.append(resolve_component(name,"C",preferred_map,aa,dna))

                design=design_expression_construct(
                    expr_input,donor_group,expression_host,preferred_map,
                    five_prime_enabled=five_prime_enabled,
                    rare_codon_mode=rare_mode,
                    n_components=n_components,
                    c_components=c_components,
                    start_codon_action="Use ATG" if start_choice=="ATG as start" else "Keep original",
                    native_stop_action="Remove native stop" if remove_terminal_stop else "Keep native stop",
                    final_stop_codon=final_stop,
                )

                pre=design.preoptimization_cds
                if rare_mode=="No codon changes":
                    opt=optimize_cds(pre,host_pref_name,target_gc_low=int(gc_lo),target_gc_high=int(gc_hi),avoid_sites=[],strength="Conservative")
                    opt.optimized=pre
                    opt.changed_codons=0
                    opt.optimized_gc=opt.original_gc
                    opt.optimized_preferred_fraction=opt.original_preferred_fraction
                    opt.protein_unchanged=True
                    opt.changes=[]
                elif rare_mode=="Replace disfavored codons only":
                    opt=optimize_disfavored_cds(
                        pre,host_pref_name,target_gc_low=int(gc_lo),target_gc_high=int(gc_hi),
                        avoid_sites=avoid_sites,five_prime_codons=20 if design.five_prime_enabled else 0
                    )
                else:
                    strength="Balanced" if rare_mode=="Balanced optimization" else "Aggressive"
                    opt=optimize_cds(
                        pre,host_pref_name,target_gc_low=int(gc_lo),target_gc_high=int(gc_hi),
                        avoid_sites=avoid_sites,strength=strength
                    )

                assess=expression_assessment(opt.protein,host_pref_name)
                tag_name="His6" if ("His6" in n_selected or "His6" in c_selected) else "None"
                buffers=buffer_guidance(assess["properties"],assess["tm_regions"],tag=tag_name)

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
                    use_container_width=True,hide_index=True,
                )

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
                    st.dataframe(pd.DataFrame(buffers,columns=["Parameter","Starting suggestion","Rationale"]),use_container_width=True,hide_index=True)
                else:
                    st.info("No buffer guidance available for this sequence.")
            elif details=="changes":
                if full_rows:
                    st.dataframe(pd.DataFrame(full_rows),use_container_width=True,hide_index=True)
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
        st.markdown("### Download / continue")
        a_export,a_next=st.columns(2)
        with a_export:
            st.download_button(
                "Download GOI expression report (.zip)",
                package,
                f"CloneOne_{VERSION_SLUG}_expression_report.zip",
                "application/zip",
                use_container_width=True,
            )
        with a_next:
            st.button(
                "Send optimized GOI → GOI Cloning Tool",
                key="send_v210",
                type="primary",
                use_container_width=True,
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

elif active_workflow_tab==TAB_INPUTS:
    reset_b,head_b=st.columns([1,5])
    reset_b.button("Reset GOI Cloning Tool",use_container_width=True,on_click=_reset_clone_tab,key="reset_clone_goi_v29")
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
                    ]),use_container_width=True,hide_index=True)
                    st.text_area("Joined targeting construct sequence",design.construct,height=180,disabled=True,key="joined_recomb_view_v27")
                    st.download_button(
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
                st.dataframe(pd.DataFrame(design.primers),use_container_width=True,hide_index=True)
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
                vf=st.file_uploader(
                    "Plasmid / Vector",type=SEQUENCE_UPLOAD_EXTENSIONS,key="vector_upload_v23",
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
            vector=clean_sequence(st.text_area(
                "Plasmid / Vector DNA",height=180,key="vector_sequence_input_v23",
                label_visibility="collapsed",placeholder="Paste your DNA sequence here..."
            ))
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

            upload_col,project_col=st.columns(2,gap="small")
            insert_upload_open=bool(st.session_state.get("insert_upload_open_v2123",False))
            insert_project_open=bool(st.session_state.get("insert_project_open_v2123",False))
            upload_col.button(
                "Upload your sequence file",key="insert_upload_toggle_v2123",type="secondary",use_container_width=True,
                on_click=_set_state_value,args=("insert_upload_open_v2123",not insert_upload_open),
            )
            project_col.button(
                "Select GOI from CloneOne project",key="insert_project_toggle_v2123",type="secondary",use_container_width=True,
                on_click=_set_state_value,args=("insert_project_open_v2123",not insert_project_open),
            )

            if insert_upload_open:
                inf=st.file_uploader(
                    "Insert / GOI",type=SEQUENCE_UPLOAD_EXTENSIONS,key="insert_upload_v23",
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
            elif insert_project_open:
                project_insert,_insert_record=_project_file_editor(
                    "goi_sequences_files","insert_upload","Select GOI FASTA from active CloneOne project",feature_selection=True
                )
                if project_insert:
                    project_sig=hashlib.sha1(project_insert.encode()).hexdigest()
                    if st.session_state.get("insert_project_loaded_sig_v2123")!=project_sig:
                        st.session_state["insert_sequence_input"]=project_insert
                        st.session_state["insert_project_loaded_sig_v2123"]=project_sig

            insert_raw=clean_sequence(st.text_area(
                "Insert / GOI DNA",height=180,key="insert_sequence_input",
                label_visibility="collapsed",placeholder="Paste your DNA sequence here..."
            ))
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
                placeholder="e.g. fliC",
                help="Metadata-derived gene/CDS names are used when available. If the uploaded/pasted insert has no usable metadata, enter a name manually so CloneOne can annotate the final clone.",
            )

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
            st.markdown("### Input sequence summary")
            summary_rows=[row for row in (vector_summary,insert_summary) if row]
            st.dataframe(pd.DataFrame(summary_rows),use_container_width=True,hide_index=True)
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
                    st.dataframe(pd.DataFrame(selected_rows),use_container_width=True,hide_index=True)

                    check=validate_restriction_plan(vector,insert,left,right,digest_mode,circular)
                    st.markdown("#### First verification — original vector and GOI")
                    st.dataframe(pd.DataFrame([
                        {"Molecule":"Vector","Enzyme":e,"Site":ENZYMES[e]["site"],"Count":check.vector_counts.get(e,0),"Required":"exactly 1"}
                        for e in selected
                    ]+[
                        {"Molecule":"Original GOI","Enzyme":e,"Site":ENZYMES[e]["site"],"Count":check.insert_counts.get(e,0),"Required":"0 internal sites"}
                        for e in selected
                    ]),use_container_width=True,hide_index=True)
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
                            st.dataframe(pd.DataFrame(vs),use_container_width=True,hide_index=True,height=330)
                        with icol:
                            st.markdown(f"**Original GOI — {len(ins)} enzyme(s) detected**")
                            st.dataframe(pd.DataFrame(ins),use_container_width=True,hide_index=True,height=330)
                        st.caption("Detection includes commercially listed enzymes with degenerate recognition sequences and enzymes that cut outside their recognition site. Those may be detectable here even when they are not eligible for automatic conventional primer-tail construction.")

                    plan_sig=hashlib.sha256((vector+"|"+insert+"|"+digest_mode+"|"+left+"|"+right+"|"+str(circular)).encode()).hexdigest()
                    if st.session_state.get("restriction_plan_sig_v28") not in (None,plan_sig):
                        for k in ["prepared_insert_v28","prepared_check_v28","restriction_digest_v28","selected_vector_fragment_v28","restriction_ligation_input_v281","restriction_ligation_v28"]:
                            st.session_state.pop(k,None)
                    st.session_state["restriction_plan_sig_v28"]=plan_sig
                    st.session_state["restriction_plan_v28"]={"mode":digest_mode,"left":left,"right":right,"valid":check.valid,"signature":plan_sig}
                    if check.valid:
                        st.button("Continue → Prepared insert",type="primary",use_container_width=True,on_click=_set_restriction_step,args=(steps[1],),key="restriction_step1_next_v28")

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
                        ]),use_container_width=True,hide_index=True)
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
                            ]),use_container_width=True,hide_index=True)
                            for msg in second.errors: st.error(msg)
                            for msg in second.warnings: st.warning(msg)
                            if second.valid:
                                st.success("Second verification passed. Vector and prepared GOI carry the expected matching restriction sites and can proceed to digestion.")
                            with st.expander("All commercially detected restriction sites in the new prepared GOI"):
                                prepared_scan=commercial_site_scan(prepared,False)
                                st.dataframe(pd.DataFrame(prepared_scan),use_container_width=True,hide_index=True,height=320)
                                st.caption("This full scan is informational. The second verification above specifically checks the selected cloning enzymes and expected copy numbers before digestion is enabled.")

                        st.divider()
                        st.markdown("#### Output — Prepared GOI")
                        if not prepared:
                            st.info("Create the new prepared GOI above to enable downloads and the next step.")
                        else:
                            project=st.session_state.get("project_name","CloneOne").replace(" ","_")
                            a,b=st.columns(2)
                            a.download_button("Download prepared GOI (.fasta)",f">{project}_prepared_GOI\n{prepared}\n",f"{project}_prepared_GOI.fasta","text/plain",use_container_width=True,key="download_prepared_fasta_v28")
                            b.download_button("Download prepared GOI (.txt)",prepared+"\n",f"{project}_prepared_GOI.txt","text/plain",use_container_width=True,key="download_prepared_txt_v28")
                            if second and second.valid:
                                st.button("Continue → Digested sequences",type="primary",use_container_width=True,on_click=_set_restriction_step,args=(steps[2],),key="restriction_step2_next_v28")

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
                                st.dataframe(pd.DataFrame(rows),use_container_width=True,hide_index=True)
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
                                        use_container_width=True,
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
                        digest=st.session_state.get("restriction_digest_v28")
                        selected=st.session_state.get("selected_vector_fragment_v28")
                        if not digest or not digest.success or not selected:
                            st.info("Run the digest and select a vector fragment above to enable the digest output.")
                        else:
                            frag=next(f for f in digest.vector_fragments if f["id"]==selected)
                            project=st.session_state.get("project_name","CloneOne").replace(" ","_")
                            digest_fasta=f">{project}_{selected}_digested_vector\n{frag['sequence']}\n>{project}_digested_GOI\n{digest.digested_insert}\n"
                            st.download_button("Download selected digest fragments (.fasta)",digest_fasta,f"{project}_digested_fragments.fasta","text/plain",use_container_width=True,key="download_digest_fasta_v28")
                            ok,msgs=selected_fragment_ligation_check(digest,selected)
                            if ok:
                                st.button("Confirm digest & continue → Ligation & clone",type="primary",use_container_width=True,on_click=_confirm_digest_for_ligation,args=(steps[3],),key="restriction_step3_next_v281")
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
                    new=st.session_state.get("restriction_ligation_v28")
                    if not new or not new.success:
                        st.info("Generate the rough ligated clone above to enable sequence downloads and final review.")
                    else:
                        project=st.session_state.get("project_name","CloneOne").replace(" ","_")
                        st.text_area("Full rough ligated sequence",new.sequence,height=190,disabled=True,key="rough_ligation_sequence_v28")
                        a,b=st.columns(2)
                        a.download_button("Download cloned vector (.fasta)",f">{project}_rough_cloned_vector\n{new.sequence}\n",f"{project}_rough_cloned_vector.fasta","text/plain",use_container_width=True,key="download_ligation_fasta_v28")
                        b.download_button("Download cloned vector (.txt)",new.sequence+"\n",f"{project}_rough_cloned_vector.txt","text/plain",use_container_width=True,key="download_ligation_txt_v28")
                        _save_to_cloneone_panel(
                            new.sequence,
                            f"{str(st.session_state.get('insert_name_v293') or project)}_cloned_vector.fasta",
                            "cloned_sequences_files",
                            "save_restriction_clone",
                            header=f"{str(st.session_state.get('insert_name_v293') or project)}_cloned_vector",
                        )
                        st.success("Recommended next step: annotate and verify the rough ligated construct in Construct Annotation Tool.")
                        st.button("Recommended → Construct Annotation Tool",type="primary",use_container_width=True,on_click=_send_current_clone_to_final_review,key="restriction_to_final_v28")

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
                new,fp,rp=gibson_design(vector,insert,int(pos),int(ov),vector_features)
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
                st.button("Continue → Construct Annotation Tool",type="primary",use_container_width=True,on_click=_send_current_clone_to_final_review,key="gibson_to_final_v27")

        elif method=="Golden Gate":
            st.markdown("## Golden Gate")
            enz=st.selectbox("Type IIS enzyme",list(TYPE_IIS),key="gg_enzyme_v27")
            vector_sites=internal_sites(vector,enz)
            insert_sites=internal_sites(insert,enz)
            if len(vector_sites)==0:
                st.error(f"No selected Type IIS restriction site found in the vector for {enz} ({TYPE_IIS[enz]['site']}). Select another destination vector/enzyme or engineer the required recipient-vector architecture.")
            elif len(vector_sites)<2:
                st.warning(f"Only one {enz} recognition site was detected in the vector. A standard Golden Gate destination architecture normally uses appropriately oriented Type IIS sites flanking the replaceable region.")
            else:
                st.success(f"Detected {len(vector_sites)} {enz} recognition sites in the vector; verify their orientation and destination-vector architecture.")
            if insert_sites:
                st.error(f"The insert contains {len(insert_sites)} internal {enz} recognition site(s). Current CloneOne Golden Gate design does not automate domestication; choose another enzyme or redesign the insert.")
            pos=st.number_input("Insertion position (1-based)",1,len(vector),min(100,len(vector)),key="ggp_v27")
            a,b=st.columns(2)
            loh=a.text_input("Left 4-nt fusion overhang","AATG",max_chars=4,key="gg_left_v27")
            roh=b.text_input("Right 4-nt fusion overhang","GCTT",max_chars=4,key="gg_right_v27")
            gg_warnings=validate_overhangs(loh,roh)
            for w in gg_warnings: st.warning(w)
            gg_ready=len(vector_sites)>=2 and not insert_sites and not gg_warnings
            if st.button("Create Golden Gate construct model",type="primary",disabled=not gg_ready,key="create_gg_v27"):
                new=golden_gate_design(vector,insert,int(pos)-1,loh,roh,vector_features)
                new=_attach_source_metadata_to_construct(new)
                if new.success:
                    st.session_state["construct"]=new
                    st.session_state["original_construct"]=copy.deepcopy(new)
                    st.session_state["history"]=[]
                    st.session_state["primers"]={}
                    st.session_state["cloning_primer_rows"]=[]
                    st.session_state["cloning_primer_design_v26"]={"method":method}
                    st.session_state["cloning_circular"]=bool(circular)
                    st.success(f"Expected Golden Gate construct created: {len(new.sequence):,} bp")
            if st.session_state.get("construct"):
                st.button("Continue → Construct Annotation Tool",type="primary",use_container_width=True,on_click=_send_current_clone_to_final_review,key="gg_to_final_v27")

elif active_workflow_tab==TAB_CONSTRUCT:
    reset_c,head_c=st.columns([1.15,5])
    reset_c.button("Reset final review",use_container_width=True,on_click=_reset_final_review,key="reset_final_review_v29")
    st.subheader("Construct Annotation Tool")

    incoming=st.session_state.get("review_incoming_construct_v292")
    st.markdown("#### Input Cloned Construct / plasmid")

    # Keep the upstream transfer convenient without presenting a confusing
    # source-mode tab. Independent plasmid/construct upload remains available
    # directly below, so every valid input route is visible without an extra choice.
    if incoming is not None:
        loaded=st.session_state.get("review_construct_v29")
        if not loaded or (loaded.metadata or {}).get("review_source")!="newly_cloned_ligated_vector":
            st.button("Load imported clone vector",type="primary",use_container_width=True,on_click=_load_newly_cloned_vector_into_review,key="load_new_clone_review_v292")

    loaded_record=None; loaded_seq=""
    review_upload_open=bool(st.session_state.get("review_upload_open_v2123",False))
    st.button(
        "Upload your sequence file",key="review_upload_toggle_v2123",type="secondary",
        on_click=_set_state_value,args=("review_upload_open_v2123",not review_upload_open),
    )
    if review_upload_open:
        review_upload=st.file_uploader(
            "Plasmid or cloned sequence",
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
    loaded_seq="".join((pasted or "").split()).upper()
    topology_choice=_mouse_choice("Topology",["Circular","Linear"],"review_paste_topology_v29",default="Circular",columns=2)
    if loaded_seq:
        if loaded_record:
            loaded_record=copy.deepcopy(loaded_record)
            if loaded_seq!=loaded_record.get("selected_sequence",loaded_record.get("sequence","")) and loaded_record.get("features"):
                st.caption("The DNA was edited after import; source feature coordinates should be rechecked.")
            loaded_record["sequence"]=loaded_seq
        else:
            loaded_record={
                "name":"pasted_sequence","sequence":loaded_seq,"features":[],
                "topology":"circular" if topology_choice=="Circular" else "linear",
                "format":"Pasted DNA","source_filename":"",
            }

    if loaded_seq and loaded_record:
        try:
            normalize_strict_dna(loaded_seq)
            can_load=True
        except ValueError as exc:
            st.error(str(exc));can_load=False
        if st.button("Load cloned vector",type="primary",use_container_width=True,disabled=not can_load,key="load_uploaded_review_v29"):
            _load_uploaded_record_into_review(loaded_record,loaded_seq)
            st.rerun()

    cr=st.session_state.get("review_construct_v29")
    if not cr:
        if incoming is None:
            st.info("Provide a plasmid or cloned-vector sequence to begin review.")
        else:
            st.info("Load the imported clone vector or upload/paste a cloned construct or plasmid.")
    else:
        seq=cr.sequence
        review_circular=bool(st.session_state.get("review_circular_v29",True))
        st.metric("Sequence length",f"{len(seq):,} bp")

        review_section=_section_nav(
            [
                ("dna","Translate cloned vector and verify"),
                ("annotate","Annotate final Vector"),
                ("primers","Suggested Cloning Primers"),
            ],
            "review_analysis_section_v210",
            "dna",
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
                    if save_col.button("Save DNA edit",type="primary",use_container_width=True,key="review_save_edit_v29"):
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
                    if cancel_col.button("Cancel edit",use_container_width=True,key="review_cancel_edit_v29"):
                        st.session_state.pop("review_edit_window_v29",None)
                        st.session_state["review_edit_mode_next_v29"]="View"
                        st.rerun()

            tr_stale=bool(st.session_state.get("review_translation_stale_v29",False))
            if tr_stale:
                st.warning("DNA changed. Update translation when the edit is complete.")
            up1,up2=st.columns([1,2])
            if up1.button("Update translation",type="primary",use_container_width=True,key="review_update_translation_v29"):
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
            if undo1.button("Undo last DNA edit",disabled=not st.session_state.get("review_history_v29"),use_container_width=True,key="review_undo_v29"):
                history=st.session_state.get("review_history_v29",[])
                st.session_state["review_construct_v29"]=history.pop()
                st.session_state["review_history_v29"]=history
                st.session_state["review_translation_stale_v29"]=True
                st.session_state["review_annotation_stale_v29"]=True
                st.rerun()
            if undo2.button("Reset DNA to loaded sequence",use_container_width=True,key="review_reset_sequence_v29"):
                original=st.session_state.get("review_original_v29")
                if original:
                    st.session_state["review_construct_v29"]=copy.deepcopy(original)
                    st.session_state["review_history_v29"]=[]
                    st.session_state["review_translation_snapshot_v29"]=original.sequence
                    st.session_state["review_six_frames_v29"]=six_frame_translations(original.sequence)
                    st.session_state["review_translation_stale_v29"]=False
                    st.session_state["review_annotation_stale_v29"]=False
                    st.rerun()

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
                a1.text_input("Feature / gene name",key="review_ann_label_v29",placeholder="e.g. fliC")
                a1.selectbox("Feature type",["CDS","misc_feature","promoter","terminator","rep_origin","primer_bind","regulatory"],key="review_ann_type_v29")
                a2.number_input("Start (1-based)",1,len(seq),key="review_ann_start_v29")
                a2.number_input("End (inclusive)",1,len(seq),key="review_ann_end_v29")
                a2.selectbox("Direction",["Forward / sense →","Reverse / antisense ←"],key="review_ann_strand_v29")
                st.button("Add / verify annotation",type="primary",use_container_width=True,on_click=_review_add_manual_annotation_v292,key="review_add_manual_ann_v293")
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
                    st.text_input("GOI name",key="review_auto_goi_name_v293",placeholder="e.g. fliC")
                    st.button("Apply source metadata + GOI annotation",type="primary",use_container_width=True,on_click=_review_apply_auto_annotations_v293,key="review_apply_auto_v293")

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
                st.dataframe(pd.DataFrame(feature_rows),use_container_width=True,hide_index=True)
            else:
                st.info("No annotations are attached to this sequence yet.")

            st.divider()
            st.markdown("### Final vector map")
            map_title=st.text_input("Map title",value=st.session_state.get("project_name","Final cloned vector"),key="review_map_title_v29")
            m1,m2=st.columns(2)
            map_topology=_mouse_choice("Map topology",["Circular","Linear"],"review_map_topology_v29",default="Circular" if review_circular else "Linear",columns=2)
            dpi_choice=_mouse_choice("Image resolution",["300 dpi","600 dpi"],"review_map_dpi_choice_v2101",default="300 dpi",columns=2)
            dpi=600 if str(dpi_choice).startswith("600") else 300
            if map_topology=="Circular":
                components.html(annotated_plasmid_svg(len(seq),cr.features or [],map_title),height=660)
                try:
                    png=annotated_plasmid_raster(len(seq),cr.features or [],map_title,"PNG",dpi)
                    jpg=annotated_plasmid_raster(len(seq),cr.features or [],map_title,"JPEG",dpi)
                    tif=annotated_plasmid_raster(len(seq),cr.features or [],map_title,"TIFF",dpi)
                    pdf=annotated_plasmid_pdf(len(seq),cr.features or [],map_title)
                    d1,d2,d3,d4=st.columns(4)
                    safe_name="".join(c if c.isalnum() or c in "-_" else "_" for c in map_title) or "CloneOne_map"
                    d1.download_button("PNG",png,f"{safe_name}_{dpi}dpi.png","image/png",use_container_width=True,key="review_dl_png_v29")
                    d2.download_button("JPG",jpg,f"{safe_name}_{dpi}dpi.jpg","image/jpeg",use_container_width=True,key="review_dl_jpg_v29")
                    d3.download_button("TIFF",tif,f"{safe_name}_{dpi}dpi.tif","image/tiff",use_container_width=True,key="review_dl_tif_v29")
                    d4.download_button("PDF",pdf,f"{safe_name}.pdf","application/pdf",use_container_width=True,key="review_dl_pdf_v29")
                except Exception as exc:
                    st.error(f"Could not render map export: {exc}")
            else:
                components.html(linear_map_svg(len(seq),cr.left_junction,cr.right_junction,features=cr.features),height=260)

        elif review_section=="primers":
            optional_view=st.selectbox("Primer analysis",["Optimized cloning primers","Clone detection primers","Sequencing primers","PCR annealing temperature"],key="review_optional_primer_v2101")
            cloning_method=st.session_state.get("cloning_method","Unknown")
            cloning_design=st.session_state.get("cloning_primer_design_v26") or {}
            cloning_rows=st.session_state.get("cloning_primer_rows",[])
            detection_default=None
            sequencing_default=None
            if cr.left_junction is not None and cr.right_junction is not None:
                try:
                    detection_default=design_detection_primers(cr.sequence,cr.left_junction,cr.right_junction,circular=review_circular)
                    sequencing_default=design_sanger_primers(cr.sequence,cr.left_junction,cr.right_junction,circular=review_circular)
                except Exception:
                    detection_default=None;sequencing_default=None

            if optional_view=="Optimized cloning primers":
                if cloning_rows:
                    st.dataframe(pd.DataFrame(cloning_rows),use_container_width=True,hide_index=True)
                else:
                    st.info("No cloning-primer design is attached to this vector.")
            elif optional_view=="Clone detection primers":
                if detection_default:
                    ds=detection_default["set1"]
                    st.dataframe(pd.DataFrame([
                        {"Primer":"D-For","Sequence 5′→3′":ds["forward"].sequence,"Tm (°C)":round(ds["forward"].tm,2),"Position":ds["forward"].position_text},
                        {"Primer":"D-Rev","Sequence 5′→3′":ds["reverse"].sequence,"Tm (°C)":round(ds["reverse"].tm,2),"Position":ds["reverse"].position_text},
                    ]),use_container_width=True,hide_index=True)
                else:
                    st.info("Clone-detection primers require known insertion junctions.")
            elif optional_view=="Sequencing primers":
                if sequencing_default:
                    st.dataframe(pd.DataFrame([{"Primer":p.name,"Direction":p.direction,"Sequence 5′→3′":p.sequence,"Tm (°C)":round(p.tm,2),"Position":p.position_text} for p in sequencing_default["primers"]]),use_container_width=True,hide_index=True)
                else:
                    st.info("Sequencing-primer planning requires known insertion junctions.")
            elif optional_view=="PCR annealing temperature":
                if cloning_method=="Restriction cloning" and cloning_design.get("forward") and cloning_design.get("reverse"):
                    st.dataframe(_primer_pair_guidance_table(cloning_design["forward"]["annealing"],cloning_design["reverse"]["annealing"]),use_container_width=True,hide_index=True)
                elif detection_default:
                    ds=detection_default["set1"]
                    st.dataframe(_primer_pair_guidance_table(ds["forward"].sequence,ds["reverse"].sequence),use_container_width=True,hide_index=True)
                else:
                    st.info("No primer pair with known annealing regions is attached to this vector.")

        st.divider()
        st.markdown("## Final output files")
        cr=st.session_state.get("review_construct_v29");seq=cr.sequence
        map_topology=st.session_state.get("review_map_topology_v29","Circular" if review_circular else "Linear")
        topology="circular" if map_topology=="Circular" else "linear"
        project="".join(c if c.isalnum() or c in "-_" else "_" for c in st.session_state.get("project_name","CloneOne"))
        fasta=f">{project}_final_reviewed_sequence\n{seq}\n"
        gb=make_genbank(seq,f"{project}_final",topology,cr.features or [])
        six=st.session_state.get("review_six_frames_v29") or six_frame_translations(st.session_state.get("review_translation_snapshot_v29") or seq)
        protein_fasta="".join(f">{project}_frame_{label.replace('+','plus').replace('-','minus')}\n{protein}\n" for label,protein in six.items())
        f1,f2,f3,f4=st.columns(4)
        f1.download_button("DNA FASTA",fasta,f"{project}_final.fasta","text/plain",use_container_width=True,key="review_final_fasta_v29")
        f2.download_button("DNA TXT",seq+"\n",f"{project}_final.txt","text/plain",use_container_width=True,key="review_final_txt_v29")
        f3.download_button("GenBank",gb,f"{project}_final.gb","text/plain",use_container_width=True,key="review_final_gb_v29")
        f4.download_button("6-frame protein FASTA",protein_fasta,f"{project}_six_frame_translation.fasta","text/plain",use_container_width=True,key="review_final_protein_v29")
        st.button("Continue → Construct Alignment Tool",type="primary",use_container_width=True,on_click=_send_review_to_verification,key="review_to_verification_v29")


elif active_workflow_tab==TAB_VERIFICATION:
    reset_d,head_d=st.columns([1,5])
    reset_d.button("Reset confirmation",use_container_width=True,on_click=_reset_verification,key="reset_verification_v29")
    st.subheader("Construct Alignment Tool")
    expected=st.session_state.get("expected","");cr=st.session_state.get("construct")
    if not expected or not cr:
        st.markdown("### Expected cloned-vector reference")
        st.info("Transfer the finalized annotated vector from Construct Annotation Tool, or upload an annotated cloned-vector file here.")
        reference_file=st.file_uploader(
            "Upload expected annotated cloned vector",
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
            if st.button("Use this vector as confirmation reference",type="primary",use_container_width=True,key="use_confirmation_reference_v211"):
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

            files_in=st.file_uploader(
                "Upload Sanger FASTA files",
                type=["fasta","fa","fas","fna"],
                accept_multiple_files=True
            )

            raw_reads=[]
            if files_in:
                for f in files_in:
                    parsed=parse_fasta_upload(f)
                    for record_name,seq_read in parsed:
                        display_name=f.name if len(parsed)==1 else f"{f.name}:{record_name}"
                        trimmed=trim_sanger_sequence(seq_read,trim_first,trim_last)
                        if trimmed:
                            raw_reads.append({
                                "Read":display_name,
                                "Clone":infer_clone_group(f.name),
                                "Sequence":trimmed,
                                "Original length":len(seq_read),
                                "Trimmed length":len(trimmed),
                            })

                st.caption(f"Loaded {len(raw_reads)} sequence(s) after trimming.")

                if raw_reads:
                    st.markdown("#### Read-to-clone assignment")
                    assignment_df=pd.DataFrame(raw_reads)[["Read","Clone","Original length","Trimmed length"]]
                    edited=st.data_editor(
                        assignment_df,
                        use_container_width=True,
                        hide_index=True,
                        disabled=["Read","Original length","Trimmed length"],
                        key="clone_assignment_editor"
                    )
                    clone_override=dict(zip(edited["Read"],edited["Clone"]))

                    if st.button("Align and verify all Sanger reads",type="primary"):
                        read_pairs=[(r["Read"],r["Sequence"]) for r in raw_reads]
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
                st.dataframe(read_df,use_container_width=True,hide_index=True)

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
                st.dataframe(summary_df,use_container_width=True,hide_index=True)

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
                                use_container_width=True,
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
                    st.dataframe(conflict_df,use_container_width=True,hide_index=True)
                else:
                    st.success("No consensus differences or read conflicts detected for this clone.")

                st.markdown("### Export CloneOne report")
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
                e1.download_button("Download CSV summary",csv_text,"CloneOne_clone_summary.csv","text/csv")
                e2.download_button("Download PDF report",pdf_bytes,"CloneOne_verification_report.pdf","application/pdf")
                e3.download_button("Download project JSON",project_json,"CloneOne_project.json","application/json")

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
                st.download_button(
                    "Download complete CloneOne project package",
                    package_bytes,
                    f"CloneOne_{VERSION_SLUG}_project_package.zip",
                    "application/zip",
                    use_container_width=True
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

            ab1_files=st.file_uploader(
                "Upload ABI/AB1 chromatogram files",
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
                        st.dataframe(adf,use_container_width=True,hide_index=True)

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
                                st.dataframe(pd.DataFrame(consequences_to_rows(consequences)),use_container_width=True,hide_index=True)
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
            st.dataframe(pd.DataFrame(ref_rows),use_container_width=True,hide_index=True)

            st.markdown("### Sequenced vector input")
            assembly_upload_open=bool(st.session_state.get("assembly_upload_open_v2123",False))
            st.button(
                "Upload your sequence file",key="assembly_upload_toggle_v2123",type="secondary",
                on_click=_set_state_value,args=("assembly_upload_open_v2123",not assembly_upload_open),
            )
            assembly_record=None
            if assembly_upload_open:
                assembly_file=st.file_uploader(
                    "Sequenced vector file",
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
            query_seq=clean_sequence(paste_assembly)
            query_name=str((assembly_record or {}).get("name") or "Sequenced_vector").strip() or "Sequenced_vector"
            if query_seq:
                qok,qmsg=validate_dna(query_seq)
                qcols=st.columns(3)
                qcols[0].metric("Sequenced length",f"{len(query_seq):,} bp")
                qcols[1].metric("Expected length",f"{len(expected):,} bp")
                qcols[2].metric("Length difference",f"{len(query_seq)-len(expected):+,} bp")
                if not qok:
                    st.error(qmsg)

                if qok and st.button("Confirm sequenced vector",type="primary",use_container_width=True,key="confirm_assembly_v211"):
                    with st.spinner("Anchoring to vector backbone and aligning the complete construct..."):
                        oriented=orient_query_by_backbone(expected,query_seq,regions)
                        cmp=oriented.get("comparison") or compare_sequences(expected,oriented["sequence"])
                        meta={
                            "reference_source":"Construct Annotation Tool",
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
                st.dataframe(pd.DataFrame(summary_rows),use_container_width=True,hide_index=True)
                prep=pd.DataFrame([
                    {"Alignment preparation":"Reference source","Result":"Final cloned annotated vector"},
                    {"Alignment preparation":"Sequenced orientation","Result":metadata.get("orientation","")},
                    {"Alignment preparation":"Circular coordinate rotation","Result":f"{int(metadata.get('circular_rotation_bp',0)):,} bp"},
                    {"Alignment preparation":"Backbone anchors matched","Result":int(metadata.get("backbone_anchor_matches",0))},
                ])
                st.dataframe(prep,use_container_width=True,hide_index=True)

                if result.variants:
                    with st.expander("Sequence differences",expanded=False):
                        st.dataframe(pd.DataFrame([
                            {"Type":v.type,"Reference position":v.ref_pos_1based,"Reference":v.ref,"Sequenced":v.alt}
                            for v in result.variants[:1000]
                        ]),use_container_width=True,hide_index=True)

                st.markdown("### Visual comparison")
                dpi_choice=_mouse_choice("Export resolution",["300 dpi","600 dpi"],"assembly_dpi_v211",default="300 dpi",columns=2)
                dpi=int(dpi_choice.split()[0])
                visual_image=comparison_visual_image(len(expected),result,regions,ref_name,query_name,dpi=dpi)
                visual_png=image_bytes(visual_image,"PNG",dpi=dpi)
                visual_tif=image_bytes(visual_image,"TIFF",dpi=dpi)
                visual_pdf=comparison_visual_pdf(visual_image,dpi=dpi)
                st.image(visual_png,use_container_width=True)
                v1,v2,v3=st.columns(3)
                v1.download_button("Download visual PNG",visual_png,f"{query_name}_comparison_{dpi}dpi.png","image/png",use_container_width=True,key="assembly_png_v211")
                v2.download_button("Download visual TIF",visual_tif,f"{query_name}_comparison_{dpi}dpi.tif","image/tiff",use_container_width=True,key="assembly_tif_v211")
                v3.download_button("Download visual PDF",visual_pdf,f"{query_name}_comparison.pdf","application/pdf",use_container_width=True,key="assembly_visual_pdf_v211")

                st.markdown("### Line-by-line alignment")
                alignment_display=alignment_text(result,ref_name,query_name,width=72)
                st.code(alignment_display,language=None)
                alignment_pdf=line_alignment_pdf(result,ref_name,query_name,summary_rows,metadata,width=72)

                st.markdown("### Final confirmation report")
                zip_bytes=build_confirmation_zip(
                    expected,aligned_query,result,regions,ref_name,query_name,metadata,dpi=dpi
                )
                st.download_button(
                    "Download complete Construct Alignment Tool (.zip)",
                    zip_bytes,
                    f"{query_name}_CloneOne_confirmation.zip",
                    "application/zip",
                    type="primary",
                    use_container_width=True,
                    key="assembly_confirmation_zip_v211",
                )
                st.caption("ZIP contents: visual comparison PNG/PDF, line-by-line alignment PDF, confirmation summary CSV, variants CSV, metadata JSON, and expected/sequenced FASTA files.")

        else:
            st.subheader("Raw FASTQ — advanced")
            st.info(
                f"Raw FASTQ processing is intentionally secondary in CloneOne {__version__}. "
                "The recommended routine cloning workflow is Sanger FASTA alignment or direct whole-plasmid assembly comparison."
            )

elif active_workflow_tab==TAB_AI_REVIEW:
    st.subheader("AI Review")
    st.info(
        "AI Review is an optional, user-initiated advisory layer. CloneOne never selects a provider, "
        "model, task or data-sharing level automatically. This release creates a request preview only "
        "and does not contact an external service."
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
        st.download_button(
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

elif active_workflow_tab==TAB_TUTORIAL:
    st.subheader("Tutorial")
    tutorial_main,tutorial_side=st.columns([3.7,1.15],gap="large")
    with tutorial_main:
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
                "1. Log in to CloneOne.\n"
                "2. Create a new project directory or explicitly select an existing one.\n"
                "3. Prepare and optimize the GOI when needed.\n"
                "4. Design the cloning strategy.\n"
                "5. Review the annotated construct.\n"
                "6. Compare the expected construct with sequencing data."
            )
            st.info("Installation and download information is kept in the separate Download resource.")
        elif tutorial_section=="tools":
            st.markdown("### Tool tutorials")
            st.markdown(
                "- **GOI Optimization Tool:** prepare an expression-oriented CDS and inspect every change.\n"
                "- **GOI Cloning Tool:** plan restriction cloning, Gibson Assembly, Golden Gate or recombination.\n"
                "- **Construct Annotation Tool:** review features, reading frames and plasmid maps.\n"
                "- **Construct Alignment Tool:** compare the expected construct with sequencing results.\n"
                "- **AI Review:** manually prepare an optional advisory review request."
            )
        else:
            st.markdown("### Complete workflow")
            st.write(
                "The recommended order is project directory → GOI optimization → cloning design → "
                "construct annotation → sequence alignment. AI Review is optional and remains "
                "separate from deterministic validation."
            )
    with tutorial_side:
        st.markdown("#### Advertisement")
        with st.container(border=True):
            st.markdown("### Google Ads")
            st.caption("Reserved advertisement space")
            st.write("This fixed right-column area will not cover tutorial text or navigation.")
        st.markdown("#### CloneOne updates")
        with st.container(border=True):
            st.markdown("**Newsletter & blog**")
            st.caption("Release notes, workflow articles and new tutorials will appear here.")
            st.text_input(
                "Newsletter email",
                placeholder="Newsletter signup coming soon",
                disabled=True,
                key="tutorial_newsletter_email_v2135",
            )
            st.button(
                "Subscribe — coming soon",
                disabled=True,
                use_container_width=True,
                key="tutorial_newsletter_button_v2135",
            )

elif active_workflow_tab==TAB_DOWNLOAD:
    st.subheader("Download")
    download_section=_section_nav(
        [("downloads","CloneOne downloads"),("install","How to install")],
        "download_section_v2135",
        "downloads",
    )
    if download_section=="install":
        _render_install_guide()
    else:
        st.markdown("### Download CloneOne")
        st.write("Choose an official web, desktop or source release.")
        _render_download_panel()

elif active_workflow_tab==TAB_FAQ:
    st.subheader("FAQ & Comments")
    faq_section=_section_nav(
        [
            ("faq","FAQ"),
            ("comment","Ask / Comment"),
            ("previous","Previous Comments & Review"),
        ],
        "faq_section_v2135",
        "faq",
    )
    if faq_section=="faq":
        with st.expander("Do I have to use the tools in order?",expanded=True):
            st.write("No. Each scientific tool can be used independently; the Tutorial shows the recommended connected workflow.")
        with st.expander("Why is no project selected when CloneOne starts?"):
            st.write("CloneOne never silently selects an old project. Open Select Directory and choose one explicitly.")
        with st.expander("Where are installation instructions?"):
            st.write("Open Resources → Download → How to install.")
        with st.expander("Which sequence files can I import?"):
            st.write("CloneOne supports the formats listed beside each uploader, including FASTA/text and supported annotated plasmid formats.")
    elif faq_section=="comment":
        st.markdown("### Ask a question or leave a comment")
        st.caption("Comments are saved in this CloneOne workspace and are not transmitted to a remote service.")
        with st.form("cloneone_comment_form_v2135",clear_on_submit=True):
            comment_title=st.text_input("Title",placeholder="Short topic")
            comment_text=st.text_area("Question or comment",height=150)
            rating=st.select_slider("Review rating (optional)",options=["Not rated",1,2,3,4,5],value="Not rated")
            submit_comment=st.form_submit_button("Save comment",type="primary")
        if submit_comment:
            try:
                save_comment(
                    _workspace_root(),
                    title=comment_title or "Untitled comment",
                    message=comment_text,
                    rating=None if rating=="Not rated" else int(rating),
                )
                st.success("Your comment was saved locally.")
            except Exception as exc:
                st.error(str(exc))
    else:
        st.markdown("### Previous Comments & Review")
        comments=load_comments(_workspace_root())
        if not comments:
            st.info("No comments or reviews have been saved yet.")
        else:
            for entry in comments:
                with st.expander(entry.get("title") or entry.get("name","Comment")):
                    st.text(entry.get("text",""))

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
- Local project storage for selected FASTA outputs.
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
    st.subheader("Premium & Pricing")
    free_col,premium_col=st.columns(2,gap="large")
    with free_col:
        with st.container(border=True):
            st.markdown("### Free use")
            st.markdown("## €0")
            st.markdown("**Login required**")
            st.write("Access the current CloneOne scientific tools, project directories, resources and preview-only AI Review foundation.")
    with premium_col:
        with st.container(border=True):
            st.markdown("### CloneOne Premium")
            st.markdown("## Coming soon")
            st.write("Premium features and pricing have not been published. No payment or subscription is collected in this release.")

elif active_workflow_tab==TAB_CONTACT:
    st.subheader("Contact & Support")
    contact_section=_section_nav(
        [
            ("contact","Contact support"),
            ("bug","Report a bug"),
            ("system","Version & system information"),
        ],
        "contact_section_v2135",
        "contact",
    )
    if contact_section=="contact":
        support_url=str(os.getenv("CLONEONE_SUPPORT_URL","") or "").strip()
        support_email=str(os.getenv("CLONEONE_SUPPORT_EMAIL","") or "").strip()
        if support_url.startswith(("https://","http://")):
            st.link_button("Open official support",support_url,icon=":material/support_agent:")
        if support_email:
            st.write(f"Support email: {support_email}")
        if not support_url and not support_email:
            st.info("The official online contact channel has not been published yet.")
        st.markdown("### Prepare a support request")
        st.caption("This form saves a local draft only; it does not send an email or upload data.")
        with st.form("cloneone_support_form_v2135",clear_on_submit=True):
            support_subject=st.text_input("Subject")
            support_contact=st.text_input("Reply email (optional)")
            support_message=st.text_area("How can we help?",height=160)
            submit_support=st.form_submit_button("Save support request",type="primary")
        if submit_support:
            try:
                path=save_support_request(
                    _workspace_root(),
                    subject=support_subject,
                    message=support_message,
                    contact=support_contact,
                )
                st.success(f"Support request saved locally: {path.name}")
            except Exception as exc:
                st.error(str(exc))
    elif contact_section=="bug":
        st.markdown("### Report a bug")
        st.caption("Bug reports are saved locally for developer review and are not transmitted automatically.")
        with st.form("cloneone_bug_form_v2135",clear_on_submit=True):
            bug_summary=st.text_input("Bug summary",placeholder="Short description of the problem")
            bug_window=st.selectbox(
                "Where did it happen?",
                [
                    TAB_PROJECTS,TAB_SELECT_DIRECTORY,TAB_EXPRESSION,TAB_INPUTS,
                    TAB_CONSTRUCT,TAB_VERIFICATION,TAB_AI_REVIEW,TAB_TUTORIAL,
                    TAB_DOWNLOAD,TAB_FAQ,TAB_ABOUT,TAB_PRICING,TAB_CONTACT,"Other",
                ],
            )
            bug_description=st.text_area("What happened?",height=150)
            bug_steps=st.text_area("Steps to reproduce (optional)",height=120)
            submit_bug=st.form_submit_button("Save bug report",type="primary")
        if submit_bug:
            try:
                path=save_bug_report(
                    _workspace_root(),
                    summary=bug_summary,
                    description=bug_description,
                    steps=bug_steps,
                    window=bug_window,
                )
                st.success(f"Bug report saved locally: {path.name}")
            except Exception as exc:
                st.error(str(exc))
    else:
        st.markdown("### Version & system information")
        st.code(
            f"CloneOne {__version__}\n"
            f"Python {platform.python_version()}\n"
            f"Operating system: {platform.system()} {platform.release()}\n"
            f"Architecture: {platform.machine()}\n"
            f"Executable: {sys.executable}",
            language=None,
        )
        st.caption("Use `cloneone --doctor` for the complete dependency and startup report.")
