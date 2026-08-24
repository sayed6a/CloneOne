from __future__ import annotations
import copy
import hashlib
import html
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from cloneone import __version__

VERSION_SLUG = "v" + __version__.replace(".", "_")

from sequence_utils import (
    clean_sequence,validate_dna,gc_percent,translate,reverse_complement,
    parse_fasta_upload,parse_genbank_bytes,parse_sequence_upload,
    extract_feature_sequence,coding_boundary_summary,remove_terminal_stop_codon,SEQUENCE_UPLOAD_EXTENSIONS,make_genbank
)
from enzyme_data import ENZYMES,TYPE_IIS
from restriction_tools import site_summary, restriction_sites, cut_positions
from primer_tools import (
    default_annealing_primers, optimize_terminal_annealing_primers, build_cloning_primer, primer_metrics, suggest_ladder,
    validate_ladder, primer_annealing_guidance, design_detection_primers,
    design_sanger_primers, primer_rows_for_export, build_primer_excel,
)
from pcr_tools import simulate_pcr
from cloning_tools import restriction_construct,gibson_design,homology_design,golden_gate_design,edit_replace
from cloning_workflow_tools import (
    validate_restriction_plan, prepare_insert_with_restriction_sites,
    digest_restriction_plan, ligate_restriction_plan, design_recombination_construct,
)
from golden_gate_tools import validate_overhangs,internal_sites
from sanger_tools import (
    align_many, combined_coverage, covered_region, infer_clone_group,
    trim_sanger_sequence, clone_level_results
)
from alignment_tools import compare_sequences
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
from mutation_tools import consequences_from_comparison, consequences_to_rows, consequence_summary, mutation_visual_html
from expression_tools import HOSTS, PREFERRED, optimize_cds, optimize_disfavored_cds, expression_assessment, buffer_guidance, RESTRICTION_SITES
from expression_architecture import DONOR_GROUPS, EXPRESSION_HOSTS, COMPONENT_LIBRARY, donor_expression_transition, component_options_for_host, resolve_component, design_expression_construct
from expression_report import build_expression_package
from expression_visualization import legend_html, final_construct_html, full_design_change_table_rows

st.set_page_config(page_title=f"CloneOne {__version__}",page_icon="🧬",layout="wide")
st.markdown(cloneone_logo_svg(), unsafe_allow_html=True)
st.caption(f"CloneOne {__version__} — cross-platform molecular design, cloning and verification workbench.")

with st.sidebar:
    st.session_state["project_name"]=st.text_input("Project","My cloning project")
    st.markdown(f"**CloneOne {__version__}**")
    st.markdown("1. Multiple Sanger reads\n2. AB1 chromatograms\n3. Clone-level consensus\n4. Whole-plasmid assembly\n5. Raw FASTQ advanced")
    if st.button("Clear construct"):
        for k in list(st.session_state.keys()):
            if k.startswith(("construct","original","history","expected","sanger","assembly")):
                st.session_state.pop(k,None)
        st.rerun()

TAB_EXPRESSION="Expression Design"
TAB_INPUTS="Construct & Expression Vector/Plasmid"
TAB_CONSTRUCT="Final Cloned Vector Review"
TAB_VERIFICATION="Verification & Report"
WORKFLOW_TABS=[TAB_EXPRESSION,TAB_INPUTS,TAB_CONSTRUCT,TAB_VERIFICATION]

if st.session_state.get("workflow_tabs") not in WORKFLOW_TABS:
    st.session_state["workflow_tabs"]=TAB_EXPRESSION

def _go_to_workflow_tab(label):
    st.session_state["workflow_tabs"]=label

def _send_expression_to_inputs(sequence):
    st.session_state["expression_insert_for_cloning"]=sequence
    st.session_state["insert_sequence_input"]=sequence
    st.session_state["insert_input_mode"]="Paste / edit sequence"
    st.session_state["workflow_tabs"]=TAB_INPUTS

def _send_recombination_to_restriction(sequence):
    """Transfer a joined targeting construct before the next widget render.

    Streamlit forbids assigning to a widget-backed Session State key after that
    widget has been instantiated in the same script run.  This function is used
    as a button callback, so the state update happens before the subsequent rerun
    recreates the cloning-method radio widget.
    """
    st.session_state["insert_sequence_input"]=sequence
    st.session_state["insert_input_mode"]="Paste / edit sequence"
    st.session_state["cloning_method_v27"]="Restriction cloning"
    st.session_state["cloning_method"]="Restriction cloning"
    st.session_state["workflow_tabs"]=TAB_INPUTS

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


def _uploaded_sequence_editor(uploaded_file,key_prefix,feature_selection=True,label="Imported sequence"):
    if uploaded_file is None:
        return "",None
    try:
        records=parse_sequence_upload(uploaded_file)
    except Exception as exc:
        st.error(f"Could not read {uploaded_file.name}: {exc}")
        if str(getattr(uploaded_file,"name","")).lower().endswith(".dna"):
            st.caption("SnapGene .dna files are binary annotated-plasmid files. Exported FASTA/GenBank files should use their matching extension instead of .dna.")
        return "",None
    if not records:
        st.error("No DNA sequence could be read from this file.")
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

    snapgene_meta=record.get("snapgene") or {}
    if snapgene_meta.get("native_binary"):
        st.caption(
            f"Native SnapGene container verified • DNA sequence: {int(snapgene_meta.get('dna_packet_length',len(record['sequence']))):,} bp • "
            f"parser: {snapgene_meta.get('parser','SnapGene')} • {int(snapgene_meta.get('packet_count',0))} binary packets. "
            "Only the SnapGene DNA sequence block is used as sequence; Notes/Features/Primers/History blocks remain metadata."
        )
        if snapgene_meta.get("annotation_warning"):
            st.warning(
                "The plasmid DNA sequence was recovered correctly, but some SnapGene annotations could not be decoded by the installed parser. "
                + str(snapgene_meta["annotation_warning"])
            )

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
    record_view=copy.deepcopy(record)
    record_view["selected_feature"]=selected_feature
    record_view["selected_sequence"]=selected_seq
    record_view["sequence_edited"]=(cleaned!=selected_seq)
    if record_view["sequence_edited"] and features and selected_feature is None:
        st.warning("The sequence was edited after importing an annotated file. Source feature coordinates may no longer match the edited sequence.")
    return cleaned,record_view

te,t1,t2,t3=st.tabs(
    WORKFLOW_TABS,
    key="workflow_tabs",
    on_change="rerun",
)

with te:
    st.subheader("Expression Construct Optimization")
    st.caption("Choose the expression design first. CloneOne then builds and optimizes the final coding sequence in one step.")

    # ------------------------------ INPUT ------------------------------
    st.markdown("## Input")
    top1,top2=st.columns([1.3,1])
    with top1:
        expr_source=st.radio(
            "CDS input method",
            ["Paste / edit sequence","Upload sequence file"],
            horizontal=True,
            key="expr_input_mode",
        )
        if expr_source=="Upload sequence file":
            expr_file=st.file_uploader(
                "Upload target CDS or annotated sequence",
                type=SEQUENCE_UPLOAD_EXTENSIONS,
                key="expr_sequence_upload",
                help="Supported: FASTA, plain text, GenBank/NCBI flat files, EMBL, and SnapGene .dna.",
            )
            expr_input,_expr_record=_uploaded_sequence_editor(
                expr_file,"expr_upload",feature_selection=True,label="Imported CDS (editable)"
            )
        else:
            expr_input=clean_sequence(
                st.text_area(
                    "Target coding sequence (CDS)",
                    height=180,
                    key="expr_cds",
                    placeholder="Paste DNA sequence or FASTA content here...",
                )
            )
    with top2:
        donor_group=st.selectbox("Gene donor",DONOR_GROUPS,key="donor_group")
        expression_host=st.selectbox("Expression host",list(EXPRESSION_HOSTS.keys()),key="expr_host_v22")
        transition=donor_expression_transition(donor_group,expression_host)
        st.info(transition["explanation"])

    expr_ok=False
    native_stop_present=False
    current_start="—"
    if expr_input:
        expr_ok=(len(expr_input)%3==0 and all(b in "ACGT" for b in expr_input))
        native_stop_present=expr_input.endswith(("TAA","TAG","TGA"))
        current_start=expr_input[:3] if len(expr_input)>=3 else "—"
        if not expr_ok:
            st.error("Enter an A/C/G/T coding sequence whose length is divisible by 3.")

    st.divider()
    st.markdown("### Start and stop codons")
    sc1,sc2=st.columns(2)
    with sc1:
        start_choice=st.radio(
            "Start codon for the complete expression construct",
            ["Keep original","ATG"],
            horizontal=True,
            key="start_codon_v22",
            help="Start-codon choice is separate from synonymous codon optimization."
        )
        st.caption(f"Current first codon: {current_start}")
        if expr_ok and current_start!="ATG":
            st.caption("ATG is available as an explicit design choice; alternative start codons can be context-dependent.")
    with sc2:
        remove_terminal_stop=st.checkbox(
            "Remove target stop codon before a C-terminal tag",
            value=False,
            disabled=bool(expr_input) and not native_stop_present,
            key="remove_target_stop_v22",
            help="Use this when a C-terminal tag/component must remain in the translated reading frame."
        )
        if expr_input:
            st.caption("Terminal stop detected." if native_stop_present else "No terminal stop codon detected in the target CDS.")

    st.divider()
    st.markdown("### Tags and expression components")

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
    a1,a2=st.columns(2)
    with a1:
        n_selected=st.multiselect("N-terminal tags / components",n_opts,key="n_components_v22")
    with a2:
        c_selected=st.multiselect("C-terminal tags / components",c_opts,key="c_components_v22")

    if n_selected:
        st.caption("N-terminal fusion rule: the chosen translation start is placed at the 5′ end of the complete fusion, and the target CDS start codon is removed from the internal tag/target junction.")

    if c_selected and native_stop_present and not remove_terminal_stop:
        st.warning("A C-terminal tag/component needs the target stop codon removed first. Select the stop-codon option above before running the design.")

    component_custom={}
    all_selected=list(dict.fromkeys(n_selected+c_selected))
    if all_selected:
        with st.expander("Optional: component sequence details"):
            for name in all_selected:
                meta=COMPONENT_LIBRARY[name]
                st.markdown(f"**{name}** — {meta.get('source_note','')}")
                if meta.get("requires_user_sequence"):
                    caa=st.text_input(f"{name}: verified protein sequence (optional if DNA supplied)",key=f"aa_v22_{name}")
                    cdna=st.text_area(f"{name}: verified DNA sequence (optional if protein supplied)",height=70,key=f"dna_v22_{name}")
                    component_custom[name]=(caa,cdna)

    final_stop=st.selectbox(
        "Stop codon at the end of the final construct",
        ["Host preferred","TAA","TAG","TGA","No stop codon"],
        key="final_stop_v22"
    )

    st.divider()
    st.markdown("### Codon optimization")
    if transition["five_prime_required"]:
        five_prime_enabled=st.checkbox(
            "Adapt the early coding region for the expression host",
            value=True,
            help="Allows host-fit codon changes in approximately the first 20 codons.",
            key="five_prime_enabled_v22"
        )
    else:
        five_prime_enabled=False
        st.checkbox(
            "Adapt the early coding region for the expression host",
            value=False,disabled=True,
            help="Off by default because donor and expression host are closely matched.",
            key="five_prime_locked_v22"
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
    codon_label=st.radio("Codon strategy",codon_labels,horizontal=True,index=2,key="codon_strategy_v22")
    rare_mode=codon_map[codon_label]
    st.caption("'Poor-fit' uses CloneOne's current host-preference heuristic; it is not a formal rare-codon frequency database.")

    gc_lo,gc_hi=st.slider("Target GC range (%)",20,80,(40,65),key="gc_v22")
    avoid_sites=st.multiselect(
        "Restriction sites to avoid where synonymous recoding permits",
        list(RESTRICTION_SITES.keys()),
        default=["NcoI","NdeI","EcoRI","BamHI","XhoI","NheI","HindIII","BsaI","BsmBI"],
        key="avoid_v22"
    )

    run_design=st.button("Design and optimize expression CDS",type="primary",key="run_expression_v22",use_container_width=True)
    if run_design:
        if not expr_ok:
            st.error("Enter a valid CDS before running expression design.")
        elif c_selected and native_stop_present and not remove_terminal_stop:
            st.error("Remove the target stop codon before adding a C-terminal tag/component.")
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
                    start_codon_action="Use ATG" if start_choice=="ATG" else "Keep original",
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
            except Exception as exc:
                st.error(str(exc))

    design=st.session_state.get("expr_design_v22")
    opt=st.session_state.get("expr_opt_v22")
    assess=st.session_state.get("expr_assess_v22")
    buffers=st.session_state.get("expr_buffers_v22")
    snapshot=st.session_state.get("expr_input_snapshot_v22")

    # ------------------------------ OUTPUT ------------------------------
    if design and opt and assess and snapshot==expr_input:
        st.divider()
        st.markdown("## Output")
        for w in design.warnings + list(opt.warnings or []):
            st.warning(w)

        if not opt.protein_unchanged:
            st.error("The final codon-optimization step changed the designed protein sequence. Do not use this sequence.")

        st.markdown("### Final coding sequence")
        st.markdown(
            legend_html(["start_codon","codon_optimization","n_terminal_tag","c_terminal_tag","stop_codon"]),
            unsafe_allow_html=True
        )
        components.html(
            final_construct_html(opt.optimized,design.design_changes,opt.changes),
            height=500,scrolling=True
        )

        st.markdown("### Protein expression profile")
        props=assess["properties"]
        p1,p2,p3,p4=st.columns(4)
        p1.metric("Protein length",f'{props.get("length_aa",0)} aa')
        p2.metric("Molecular weight",f'{props.get("molecular_weight_kDa",0):.2f} kDa')
        p3.metric("Theoretical isoelectric point (pI)",f'{props.get("theoretical_pI",0):.2f}')
        p4.metric("Grand average of hydropathy (GRAVY)",f'{props.get("gravy",0):.3f}')

        st.dataframe(
            pd.DataFrame(assess["risks"],columns=["Check","Level","Interpretation"]),
            use_container_width=True,hide_index=True
        )

        full_rows=full_design_change_table_rows(design.design_changes,opt.changes)
        with st.expander("Optional details"):
            tab_buffer,tab_changes,tab_metrics=st.tabs(["Purification guide","Modification log","Optimization details"])
            with tab_buffer:
                st.caption("Sequence-based starting guidance only; optimize experimentally for the actual protein and purification method.")
                if buffers:
                    st.dataframe(
                        pd.DataFrame(buffers,columns=["Parameter","Starting suggestion","Rationale"]),
                        use_container_width=True,hide_index=True
                    )
                else:
                    st.info("No buffer guidance available for this sequence.")
            with tab_changes:
                if full_rows:
                    st.dataframe(pd.DataFrame(full_rows),use_container_width=True,hide_index=True)
                else:
                    st.info("No sequence modifications were recorded.")
            with tab_metrics:
                st.write({
                    "Designed CDS before optimization (bp)":len(design.preoptimization_cds),
                    "Final CDS (bp)":len(opt.optimized),
                    "GC before optimization (%)":round(opt.original_gc,2),
                    "GC final (%)":round(opt.optimized_gc,2),
                    "Codons changed":f"{opt.changed_codons}/{opt.total_codons}",
                    "Protein preserved during codon optimization":bool(opt.protein_unchanged),
                })

        st.markdown("### Export / next step")
        st.caption("Save the expression-design package or continue directly with plasmid/construct inputs.")

        project_name=st.session_state.get("project_name","My cloning project")
        package=build_expression_package(
            project_name,expr_input,
            st.session_state.get("expr_host_selected_v22",expression_host),
            design,opt,assess,buffers or [],full_rows
        )
        a_export,a_next=st.columns(2)
        with a_export:
            st.download_button(
                "Download expression report (.zip)",
                package,
                f"CloneOne_{VERSION_SLUG}_expression_report.zip",
                "application/zip",
                use_container_width=True
            )
        with a_next:
            st.button(
                "Send optimized CDS → Construct & Expression Vector/Plasmid",
                key="send_v23",
                type="primary",
                use_container_width=True,
                on_click=_send_expression_to_inputs,
                args=(opt.optimized,),
            )
        st.caption("The ZIP contains DNA FASTA, protein FASTA, PDF, modification log, JSON summary, and optional purification guidance.")

with t1:
    st.subheader("Construct & Expression Vector/Plasmid")
    st.caption("Choose the cloning/assembly strategy first. CloneOne then asks only for the inputs that method actually requires and exposes the molecular intermediates step by step.")

    method=st.radio(
        "Cloning / DNA assembly strategy",
        ["Restriction cloning","Gibson Assembly","Golden Gate","Homology / recombination"],
        horizontal=True,
        key="cloning_method_v27",
    )
    st.session_state["cloning_method"]=method

    # Homology/recombination is intentionally independent of plasmid input.
    if method=="Homology / recombination":
        st.info("Homology/recombination starts from a linear targeting construct rather than requiring a plasmid/vector at the beginning. Homology-arm length and PCR-fragment overlap length are separate design variables.")
        rt1,rt2=st.tabs(["Targeting construct","SOE-PCR primer plan"])
        with rt1:
            a,b=st.columns(2)
            with a:
                left_arm=clean_sequence(st.text_area("Left homology arm",height=150,key="left_homology_arm_v27"))
                if left_arm:
                    st.caption(f"Left arm: {len(left_arm):,} bp")
            with b:
                right_arm=clean_sequence(st.text_area("Right homology arm",height=150,key="right_homology_arm_v27"))
                if right_arm:
                    st.caption(f"Right arm: {len(right_arm):,} bp")

            if "recomb_payload_v27" not in st.session_state:
                st.session_state["recomb_payload_v27"]=st.session_state.get("expression_insert_for_cloning","")
            payload=clean_sequence(st.text_area(
                "Payload / insert sequence (optional)",height=150,key="recomb_payload_v27",
                help="Sequence to place between the homology arms. Leave empty for a marker-only targeting cassette.",
            ))

            selection_mode=st.radio(
                "Selection design",["Markerless","Include selection marker"],horizontal=True,key="selection_mode_v27"
            )
            marker_seq=""
            marker_label="Selection marker"
            if selection_mode=="Include selection marker":
                marker_label=st.selectbox(
                    "Selection marker label",
                    ["Kanamycin resistance","Ampicillin resistance","Chloramphenicol resistance","Other marker"],
                    key="selection_marker_label_v27",
                )
                st.caption("CloneOne does not substitute a generic resistance-gene sequence from the marker name. Paste the exact cassette sequence you intend to use, including any required regulatory/FRT elements for your system.")
                marker_seq=clean_sequence(st.text_area("Selection-marker DNA sequence",height=150,key="selection_marker_sequence_v27"))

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

        with rt2:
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
        topology="circular"

        c1,c2=st.columns(2)
        with c1:
            st.markdown("### Plasmid / vector")
            vector_mode=st.radio(
                "Vector input method",
                ["Upload sequence file","Paste / edit sequence"],
                horizontal=True,key="vector_input_mode_v23",
            )
            if vector_mode=="Upload sequence file":
                vf=st.file_uploader(
                    "Upload plasmid/vector",type=SEQUENCE_UPLOAD_EXTENSIONS,key="vector_upload_v23",
                    help="SnapGene .dna is read as a native binary annotated plasmid. GenBank/ApE and EMBL annotations are also retained; FASTA contains sequence only.",
                )
                vector,vector_record=_uploaded_sequence_editor(vf,"vector_upload",feature_selection=False,label="Imported vector sequence (editable)")
                if vector_record:
                    vector_features=vector_record.get("features",[])
                    topology=vector_record.get("topology","linear")
            else:
                vector=clean_sequence(st.text_area("Paste vector DNA / FASTA",height=180,key="vector_sequence_input_v23"))
            circular=st.checkbox("Circular plasmid/vector",value=topology=="circular",key="vector_circular_v23")
            vok,_=validate_dna(vector) if vector else (False,"")
            if vok:
                a,b=st.columns(2)
                a.metric("Length",f"{len(vector):,} bp")
                b.metric("GC",f"{gc_percent(vector):.1f}%")
                if vector_features:
                    st.caption(f"{len(vector_features)} annotation(s) loaded from the source file.")

        with c2:
            st.markdown("### Insert / gene")
            if "insert_input_mode" not in st.session_state:
                st.session_state["insert_input_mode"]="Paste / edit sequence"
            if "insert_sequence_input" not in st.session_state:
                st.session_state["insert_sequence_input"]=st.session_state.get("expression_insert_for_cloning","")
            insert_mode=st.radio("Insert input method",["Paste / edit sequence","Upload sequence file"],horizontal=True,key="insert_input_mode")
            if insert_mode=="Upload sequence file":
                inf=st.file_uploader(
                    "Upload insert/gene sequence",type=SEQUENCE_UPLOAD_EXTENSIONS,key="insert_upload_v23",
                    help="FASTA/text provide sequence; GenBank/NCBI, ApE, EMBL and SnapGene .dna can also provide names and annotated features.",
                )
                insert_raw,_insert_record=_uploaded_sequence_editor(inf,"insert_upload",feature_selection=True,label="Imported insert sequence (editable)")
            else:
                insert_raw=clean_sequence(st.text_area("Insert / gene DNA",height=180,key="insert_sequence_input"))

            raw_iok,_=validate_dna(insert_raw) if insert_raw else (False,"")
            insert=insert_raw
            iok=raw_iok
            if raw_iok:
                a,b=st.columns(2)
                a.metric("Input length",f"{len(insert_raw):,} bp")
                b.metric("GC",f"{gc_percent(insert_raw):.1f}%")
                with st.expander("Translation"):
                    st.code(translate(insert_raw),language=None)

                st.markdown("#### Start/stop check — advisory")
                if all(base in "ACGT" for base in insert_raw):
                    boundary=coding_boundary_summary(insert_raw)
                    b1,b2=st.columns(2)
                    start_label=boundary["first_codon"] or "—"
                    stop_label=boundary["terminal_stop"] or "None"
                    b1.metric("5′ first codon",start_label)
                    b2.metric("3′ terminal stop",stop_label)
                    if not boundary["canonical_start"]:
                        if boundary["alternative_start"]:
                            st.warning(f"The construct begins with {start_label}, not canonical ATG. Verify the expression-vector context.")
                        else:
                            st.warning("The construct does not begin with ATG. This is allowed because a vector may provide an upstream start codon or N-terminal fusion.")
                    if boundary["has_terminal_stop"]:
                        st.info(f"Terminal stop codon {stop_label} is present. Keep it for a standalone protein, or remove it when translation must continue into a vector-encoded C-terminal tag/fusion.")
                        remove_vector_stop=st.checkbox(
                            "Remove terminal stop codon for vector-encoded C-terminal tag/fusion",
                            value=False,key="remove_insert_stop_v26",
                        )
                        if remove_vector_stop:
                            insert,removed_stop=remove_terminal_stop_codon(insert_raw)
                            st.success(f"{removed_stop} will be removed before cloning. Effective insert length: {len(insert):,} bp.")
                    else:
                        st.info("No terminal stop codon is present. Translation can continue into a vector-encoded C-terminal tag/fusion if the reading frame is compatible.")
                    if not boundary["in_frame"]:
                        st.warning("The imported construct length is not divisible by 3. Cloning remains available because prefixes, overhangs or non-coding sequence may be intentional.")
                    if boundary["internal_stop_positions"]:
                        st.warning(f"Internal in-frame stop codon(s) detected near nucleotide position(s): {', '.join(map(str,boundary['internal_stop_positions']))}.")
                else:
                    st.info("Start/stop translation checks are limited when ambiguous IUPAC bases are present; cloning remains available.")
                st.caption("These checks are warnings only and do not block cloning.")
                iok,_=validate_dna(insert)
                st.session_state["insert_for_cloning_v26"]=insert

        st.divider()
        new=None
        primer_map={}
        if not (vok and iok):
            st.info("Add a valid vector and insert to configure this cloning strategy.")
        elif method=="Restriction cloning":
            st.markdown("## Restriction-cloning workflow")
            st.caption("CloneOne now separates recognition-site validation, preparation of a new site-added insert, digestion, and ligation so each molecular intermediate can be reviewed before the final cloned-vector view.")
            rs1,rs2,rs3,rs4=st.tabs(["1 · Strategy & sites","2 · Prepared insert","3 · Digested sequences","4 · Ligation & clone"])

            with rs1:
                digest_mode_label=st.radio("Restriction-cloning mode",["Double enzyme — directional","Single enzyme — non-directional"],horizontal=True,key="restriction_mode_v27")
                digest_mode="double" if digest_mode_label.startswith("Double") else "single"
                names=list(ENZYMES)
                if digest_mode=="double":
                    a,b=st.columns(2)
                    left=a.selectbox("5′ restriction enzyme",names,index=names.index("NcoI"),key="left_enzyme_v27")
                    right=b.selectbox("3′ restriction enzyme",names,index=names.index("XhoI"),key="right_enzyme_v27")
                else:
                    left=st.selectbox("Restriction enzyme used at both insert ends",names,index=names.index("NdeI"),key="single_enzyme_v27")
                    right=left

                check=validate_restriction_plan(vector,insert,left,right,digest_mode,circular)
                st.dataframe(pd.DataFrame([
                    {"Molecule":"Vector","Enzyme":e,"Site":ENZYMES[e]["site"],"Count":check.vector_counts.get(e,0),"Interpretation":"must be exactly 1"}
                    for e in dict.fromkeys([left,right])
                ]+[
                    {"Molecule":"Original insert","Enzyme":e,"Site":ENZYMES[e]["site"],"Count":check.insert_counts.get(e,0),"Interpretation":"must be 0 internally; terminal sites are added next"}
                    for e in dict.fromkeys([left,right])
                ]),use_container_width=True,hide_index=True)
                for msg in check.errors:
                    st.error(msg)
                for msg in check.warnings:
                    st.warning(msg)
                if check.valid:
                    st.success("Selected vector restriction site(s) are unique and the unmodified insert has no internal copies of those sites.")
                    st.caption("The insert does not need to contain the selected terminal sites beforehand; the next step explicitly adds them to create a new prepared-insert sequence.")

                plan_sig=hashlib.sha256((vector+"|"+insert+"|"+digest_mode+"|"+left+"|"+right+"|"+str(circular)).encode()).hexdigest()
                if st.session_state.get("restriction_plan_sig_v27") not in (None,plan_sig):
                    for k in ["prepared_insert_v27","restriction_digest_v27"]:
                        st.session_state.pop(k,None)
                st.session_state["restriction_plan_sig_v27"]=plan_sig
                st.session_state["restriction_plan_v27"]={"mode":digest_mode,"left":left,"right":right,"valid":check.valid,"signature":plan_sig}

            with rs2:
                plan=st.session_state.get("restriction_plan_v27",{})
                if not plan.get("valid"):
                    st.info("Choose a valid restriction-site plan in step 1 first.")
                else:
                    left=plan["left"];right=plan["right"];digest_mode=plan["mode"]
                    st.markdown("#### Create a new insert sequence with terminal restriction sites")
                    st.caption("This step represents the engineered insert at the recognition-site level. Primer ladders/clamps remain primer-only additions and are tracked separately.")
                    if st.button("Add selected restriction site(s) to insert",type="primary",key="prepare_insert_sites_v27"):
                        prepared=prepare_insert_with_restriction_sites(insert,left,right,digest_mode)
                        st.session_state["prepared_insert_v27"]=prepared

                        f_ann,r_ann=optimize_terminal_annealing_primers(insert,target_tm=60.0)
                        other_f=[] if digest_mode=="single" else [ENZYMES[right]["site"]]
                        other_r=[] if digest_mode=="single" else [ENZYMES[left]["site"]]
                        l1=suggest_ladder(ENZYMES[left]["site"],other_f,"",f_ann)
                        l2=suggest_ladder(ENZYMES[right]["site"],other_r,"",r_ann)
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
                    prepared=st.session_state.get("prepared_insert_v27")
                    if prepared:
                        st.success(f"Prepared insert created: {len(prepared):,} bp")
                        st.dataframe(pd.DataFrame([
                            {"Sequence":"Original insert","Length (bp)":len(insert),"5′ end":insert[:30],"3′ end":insert[-30:]},
                            {"Sequence":"Prepared insert with restriction sites","Length (bp)":len(prepared),"5′ end":prepared[:30],"3′ end":prepared[-30:]},
                        ]),use_container_width=True,hide_index=True)
                        st.text_area("Prepared insert sequence",prepared,height=180,disabled=True,key="prepared_insert_view_v27")

            with rs3:
                plan=st.session_state.get("restriction_plan_v27",{})
                prepared=st.session_state.get("prepared_insert_v27")
                if not plan.get("valid") or not prepared:
                    st.info("Create the prepared insert in step 2 before generating the digest preview.")
                else:
                    if st.button("Digest vector and prepared insert",type="primary",key="digest_sequences_v27"):
                        digest=digest_restriction_plan(vector,prepared,plan["left"],plan["right"],plan["mode"],circular)
                        st.session_state["restriction_digest_v27"]=digest
                    digest=st.session_state.get("restriction_digest_v27")
                    if digest:
                        if digest.success:
                            st.success(digest.message)
                            st.write("**Vector cut position(s):** "+", ".join(map(str,digest.vector_cut_positions)))
                            st.write("**Prepared-insert cut position(s):** "+", ".join(map(str,digest.insert_cut_positions)))
                            d1,d2=st.columns(2)
                            with d1:
                                st.markdown("**Retained / linearized vector backbone**")
                                st.code(digest.retained_vector,language=None)
                            with d2:
                                st.markdown("**Digested insert fragment**")
                                st.code(digest.digested_insert,language=None)
                            if digest.removed_vector:
                                with st.expander("Removed vector fragment"):
                                    st.code(digest.removed_vector,language=None)
                            for note in digest.notes:
                                st.caption(note)
                        else:
                            st.error(digest.message)

            with rs4:
                plan=st.session_state.get("restriction_plan_v27",{})
                prepared=st.session_state.get("prepared_insert_v27")
                digest=st.session_state.get("restriction_digest_v27")
                if not (plan.get("valid") and prepared and digest and digest.success):
                    st.info("Complete the restriction-site preparation and digest preview before ligation.")
                else:
                    st.markdown("#### Ligation model")
                    st.caption("CloneOne joins the compatible digested vector and insert ends computationally and then sends the resulting expected sequence to Final Cloned Vector Review.")
                    if st.button("Ligate and create cloned vector",type="primary",key="ligate_clone_v27"):
                        new=ligate_restriction_plan(vector,prepared,plan["left"],plan["right"],plan["mode"],circular,vector_features)
                        if new.success:
                            st.session_state["construct"]=new
                            st.session_state["original_construct"]=copy.deepcopy(new)
                            st.session_state["history"]=[]
                            pdsg=st.session_state.get("cloning_primer_design_v26",{})
                            st.session_state["primers"]={
                                "C-For":pdsg.get("forward",{}).get("full",""),
                                "C-Rev":pdsg.get("reverse",{}).get("full",""),
                            }
                            st.session_state["cloning_circular"]=bool(circular)
                            st.success(f"Expected cloned vector created: {len(new.sequence):,} bp")
                        else:
                            st.error(new.message)
                    if st.session_state.get("construct"):
                        st.button(
                            "Continue → Final Cloned Vector Review",type="primary",use_container_width=True,
                            on_click=_go_to_workflow_tab,args=(TAB_CONSTRUCT,),key="restriction_to_final_v27",
                        )

        elif method=="Gibson Assembly":
            st.markdown("## Gibson Assembly")
            st.info("Gibson Assembly is overlap-based and does not intrinsically require restriction sites. A restriction enzyme is only one optional way to linearize a circular vector.")
            linearization=st.radio("Vector linearization",["PCR / sequence-defined opening","Restriction-enzyme linearization"],horizontal=True,key="gibson_linearization_v27")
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
                st.button("Continue → Final Cloned Vector Review",type="primary",use_container_width=True,on_click=_go_to_workflow_tab,args=(TAB_CONSTRUCT,),key="gibson_to_final_v27")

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
                st.button("Continue → Final Cloned Vector Review",type="primary",use_container_width=True,on_click=_go_to_workflow_tab,args=(TAB_CONSTRUCT,),key="gg_to_final_v27")

with t2:
    cr=st.session_state.get("construct")
    if not cr:
        st.info("Create a construct first.")
    else:
        seq=cr.sequence
        st.session_state["expected"]=seq
        review_circular=bool(st.session_state.get("cloning_circular",True))
        topology="circular" if review_circular else "linear"

        st.subheader("Construct map")
        st.caption("Read-only feature overview. → = forward/sense, ← = reverse/antisense; the map updates after saved sequence edits.")
        if review_circular:
            components.html(
                plasmid_svg(len(seq),cr.left_junction,cr.right_junction,cr.features,title=st.session_state.get("project_name","Construct")),
                height=560,
            )
        else:
            components.html(
                linear_map_svg(len(seq),cr.left_junction,cr.right_junction,features=cr.features),
                height=210,
            )

        st.divider()
        st.subheader("Optional primer & PCR views")
        st.caption("Primer design is kept out of the cloning-input page. Select a view only when you want to inspect or export it.")
        optional_view=st.segmented_control(
            "Open optional design view",
            ["Optimized cloning primers","Clone detection primers","Sequencing primers","PCR annealing temperature"],
            default=None,
            key="final_review_optional_view_v26",
        )

        review_circular=bool(st.session_state.get("cloning_circular",True))
        cloning_method=st.session_state.get("cloning_method","Restriction cloning")
        cloning_design=st.session_state.get("cloning_primer_design_v26") or {}
        cloning_rows=st.session_state.get("cloning_primer_rows",[])
        detection_default=None
        sequencing_default=None
        if cr.left_junction is not None and cr.right_junction is not None:
            detection_default=design_detection_primers(
                cr.sequence,cr.left_junction,cr.right_junction,
                vector_flank=120,internal_amplicon_target=500,circular=review_circular,
            )
            sequencing_default=design_sanger_primers(
                cr.sequence,cr.left_junction,cr.right_junction,
                vector_offset=150,walk_spacing=600,long_insert_threshold=900,circular=review_circular,
            )
            st.session_state["detection_primer_design"]=detection_default
            if not st.session_state.get("whole_plasmid_seq_v26"):
                st.session_state["sequencing_primer_design"]=sequencing_default

        if optional_view=="Optimized cloning primers":
            st.markdown("### Cloning primers for construct amplification with restriction sites included")
            if cloning_method=="Restriction cloning" and cloning_design.get("forward") and cloning_design.get("reverse"):
                st.caption("The 5′ ladder and restriction site are fixed by the selected cloning strategy. The construct-complementary region is chosen automatically with primer3-backed Tm scoring and may be longer or shorter than 20 nt.")
                for title,key in (("C-For — forward cloning primer","forward"),("C-Rev — reverse cloning primer","reverse")):
                    d=cloning_design[key]
                    st.markdown(f"#### {title}")
                    st.markdown(
                        _primer_anatomy_html(d["ladder"],d["enzyme"],d["site"],"",d["annealing"]),
                        unsafe_allow_html=True,
                    )
                    m=primer_metrics(d["full"],d["annealing"])
                    st.caption(f"Complementary region: {m.annealing_length} nt • Tm {m.tm:.1f} °C • GC {m.gc_ann:.1f}%")
            elif cloning_rows:
                st.caption(f"{cloning_method} cloning primers")
                st.dataframe(pd.DataFrame(cloning_rows),use_container_width=True,hide_index=True)
            else:
                st.info("No separate construct-amplification primer pair is currently stored for this cloning method.")

        elif optional_view=="Clone detection primers":
            st.markdown("### Clone detection / confirmation primers")
            st.caption("These optional PCRs are designed on the final cloned-vector sequence, not on the unmodified input plasmid.")
            if not detection_default:
                st.info("Insertion-junction coordinates are required before detection primers can be designed.")
            else:
                dset1,dset2=st.tabs(["Flanking clone check","~500 bp junction check"])
                with dset1:
                    ds=detection_default["set1"]
                    st.write(ds["notes"])
                    st.dataframe(pd.DataFrame([
                        {"Primer":"D-For","Direction":"Forward / left","Sequence 5′→3′":ds["forward"].sequence,"Tm (°C)":round(ds["forward"].tm,2),"Position":ds["forward"].position_text},
                        {"Primer":"D-Rev","Direction":"Reverse / right","Sequence 5′→3′":ds["reverse"].sequence,"Tm (°C)":round(ds["reverse"].tm,2),"Position":ds["reverse"].position_text},
                    ]),use_container_width=True,hide_index=True)
                    st.metric("Expected PCR product",f"{ds['amplicon_bp']:,} bp")
                    if len(cr.insert_segment)<=900:
                        st.info("For an insert up to ~900 bp, the flanking pair may also be useful for bidirectional Sanger confirmation, depending on sequencing-provider read quality.")
                with dset2:
                    ds=detection_default.get("set2")
                    if not ds:
                        st.info("The insert is too short for a useful separate ~500 bp vector-to-insert confirmation PCR; use the flanking set.")
                    else:
                        st.write(ds["notes"])
                        st.dataframe(pd.DataFrame([
                            {"Primer":"D2-For","Direction":"Forward / left","Sequence 5′→3′":ds["forward"].sequence,"Tm (°C)":round(ds["forward"].tm,2),"Position":ds["forward"].position_text},
                            {"Primer":"D2-Rev","Direction":"Reverse / internal","Sequence 5′→3′":ds["reverse"].sequence,"Tm (°C)":round(ds["reverse"].tm,2),"Position":ds["reverse"].position_text},
                        ]),use_container_width=True,hide_index=True)
                        st.metric("Expected PCR product",f"{ds['amplicon_bp']:,} bp")

        elif optional_view=="Sequencing primers":
            st.markdown("### Sequencing primers")
            whole_plasmid=st.toggle("Whole-plasmid sequencing planned",value=False,key="whole_plasmid_seq_v26")
            if whole_plasmid:
                st.success("No custom Sanger primer is required for a primer-free whole-plasmid sequencing service. Check the provider's sample-preparation requirements.")
                st.session_state["sequencing_primer_design"]={"primers":[]}
            elif not sequencing_default:
                st.info("Insertion-junction coordinates are required before Sanger primers can be designed.")
            else:
                with st.expander("Advanced Sanger planning settings",expanded=False):
                    sc1,sc2,sc3=st.columns(3)
                    seq_offset=sc1.slider("Vector sequence before/after insert (bp)",80,250,150,10,key="seq_offset_v26")
                    seq_threshold=sc2.slider("Add internal primers when insert exceeds (bp)",700,1200,900,50,key="seq_threshold_v26")
                    seq_spacing=sc3.slider("Primer-walk spacing (bp)",500,700,600,25,key="seq_spacing_v26")
                    sequencing_default=design_sanger_primers(
                        cr.sequence,cr.left_junction,cr.right_junction,
                        vector_offset=seq_offset,walk_spacing=seq_spacing,
                        long_insert_threshold=seq_threshold,circular=review_circular,
                    )
                seq_rows=[{
                    "Primer":p.name,"Direction":p.direction.title(),"Sequence 5′→3′":p.sequence,
                    "Tm (°C)":round(p.tm,2),"GC (%)":round(p.gc,1),"Template position":p.position_text,"Purpose":p.purpose,
                } for p in sequencing_default["primers"]]
                st.dataframe(pd.DataFrame(seq_rows),use_container_width=True,hide_index=True)
                if sequencing_default["flanking_only"]:
                    st.info("Upstream and downstream flanking primers are sufficient at the current ~900 bp planning threshold; no internal primer was added.")
                else:
                    st.info("The insert exceeds the current Sanger planning threshold, so internal primer-walking primers were added for overlapping coverage.")
                st.session_state["sequencing_primer_design"]=sequencing_default

        elif optional_view=="PCR annealing temperature":
            st.markdown("### Suggested PCR annealing temperatures")
            st.caption("These are starting conditions. Annealing calculations use only the template-complementary part of each primer; 5′ ladders and restriction sites are excluded.")
            if cloning_method=="Restriction cloning" and cloning_design.get("forward") and cloning_design.get("reverse"):
                st.markdown("#### Cloning-primer PCR")
                st.dataframe(
                    _primer_pair_guidance_table(cloning_design["forward"]["annealing"],cloning_design["reverse"]["annealing"]),
                    use_container_width=True,hide_index=True,
                )
            elif cloning_rows:
                st.info("Detailed polymerase-specific guidance is currently available when CloneOne can identify the template-complementary cloning-primer regions separately from their 5′ assembly tails.")
            if detection_default:
                st.markdown("#### Clone-detection PCR — flanking set")
                ds=detection_default["set1"]
                st.dataframe(_primer_pair_guidance_table(ds["forward"].sequence,ds["reverse"].sequence),use_container_width=True,hide_index=True)
                if detection_default.get("set2"):
                    st.markdown("#### Clone-detection PCR — junction set")
                    ds=detection_default["set2"]
                    st.dataframe(_primer_pair_guidance_table(ds["forward"].sequence,ds["reverse"].sequence),use_container_width=True,hide_index=True)
            st.caption("Use a temperature gradient if amplification is weak or nonspecific.")

        with st.expander("Primer workbook export",expanded=False):
            sequencing_for_export=st.session_state.get("sequencing_primer_design") or sequencing_default
            export_rows=primer_rows_for_export(cloning_rows,detection_default,sequencing_for_export)
            construct_summary={
                "Project":st.session_state.get("project_name","CloneOne project"),
                "Cloning method":cloning_method,
                "Construct length (bp)":len(cr.sequence),
                "Insert length (bp)":len(cr.insert_segment),
                "5′ insertion junction (1-based)":None if cr.left_junction is None else cr.left_junction+1,
                "3′ insertion junction (1-based)":cr.right_junction,
                "Construct sequence":cr.sequence,
            }
            xlsx=build_primer_excel(export_rows,construct_summary)
            st.download_button(
                "Download primers & cloned-vector workbook (.xlsx)",xlsx,
                f"CloneOne_{VERSION_SLUG}_primers_and_cloned_vector.xlsx",
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                use_container_width=True,
            )
            st.caption("Primer IDs: C = cloning, D = detection/confirmation, S = sequencing.")


        st.divider()
        st.subheader("Linear sequence browser")
        st.caption("Use the locus box to move through the construct. The blue window in the overview marks the bases shown below.")
        nav1,nav2,nav3=st.columns([1.3,1,1])
        locus=nav1.number_input(
            "Go to locus (bp)",min_value=1,max_value=max(1,len(seq)),
            value=min(max(1,int(st.session_state.get("construct_locus",cr.left_junction+1 if cr.left_junction is not None else 1))),max(1,len(seq))),
            step=1,key="construct_locus",
        )
        window_bp=nav2.selectbox("Window size",[60,120,180,300,600,900],index=2,key="construct_window_bp")
        translation_on=nav3.toggle("Translation mode",value=False,key="construct_translation_mode")
        frame=0
        if translation_on:
            frame=st.radio("Translation frame",[1,2,3],horizontal=True,index=0,key="construct_translation_frame")-1

        view_start,view_end=window_bounds(len(seq),int(locus),int(window_bp))
        tr=translation_window(seq,view_start,view_end,frame) if translation_on else {"signals":[],"codons":[],"protein":""}
        components.html(
            linear_map_svg(
                len(seq),cr.left_junction,cr.right_junction,features=cr.features,
                viewport_start=view_start,viewport_end=view_end,
            ),height=205,
        )

        mode_next=st.session_state.pop("construct_review_mode_next",None)
        if mode_next is not None:
            st.session_state["construct_review_mode"]=mode_next
        mode=st.segmented_control(
            "Sequence mode",["View","Edit"],default="View",key="construct_review_mode",
            help="View is read-only. Edit requires an explicit unlock and saves changes back into the construct.",
        ) or "View"

        if mode=="View":
            if translation_on:
                dna_col,protein_col=st.columns([1.55,1])
                with dna_col:
                    st.markdown(f"**DNA {view_start+1:,}–{view_end:,}**")
                    components.html(sequence_window_html(seq,view_start,view_end,tr.get("signals")),height=250,scrolling=True)
                with protein_col:
                    st.markdown(f"**Translation — frame {frame+1}**")
                    components.html(protein_window_html(tr),height=250,scrolling=True)
                    starts=[x for x in tr.get("signals",[]) if x["kind"]=="start"]
                    stops=[x for x in tr.get("signals",[]) if x["kind"]=="stop"]
                    st.caption(
                        f"Visible start codons: {', '.join(str(x['position']) for x in starts) or 'none'} • "
                        f"Visible stop codons: {', '.join(str(x['position']) for x in stops) or 'none'}"
                    )
            else:
                st.markdown(f"**DNA {view_start+1:,}–{view_end:,}**")
                components.html(sequence_window_html(seq,view_start,view_end),height=250,scrolling=True)

            nearby=features_near_locus(cr.features,int(locus))
            if nearby:
                st.caption("Feature(s) at selected locus: "+" • ".join(
                    f"{feature_label(f)} ({'→' if int(f.get('strand',0) or 0)>0 else ('←' if int(f.get('strand',0) or 0)<0 else 'unstranded')})"
                    for f in nearby[:6]
                ))
        else:
            st.warning("Editing changes the expected construct sequence. Unlock the current window before typing; Save changes returns automatically to View mode.")
            locked_window=(view_start,view_end,seq[view_start:view_end])
            active=st.session_state.get("construct_edit_window")
            if not st.session_state.get("construct_edit_unlocked") or not active:
                st.code(seq[view_start:view_end],language=None)
                if st.button("Enable editing for this window",type="primary",key="unlock_construct_edit_v25"):
                    st.session_state["construct_edit_unlocked"]=True
                    st.session_state["construct_edit_window"]=locked_window
                    st.session_state["construct_edit_text"]=seq[view_start:view_end]
                    st.rerun()
            else:
                edit_start,edit_end,edit_original=active
                st.caption(f"Editing locked window: {edit_start+1:,}–{edit_end:,} ({len(edit_original):,} bp original)")
                edited=st.text_area(
                    "Edit DNA directly (A/C/G/T or IUPAC DNA)",
                    value=st.session_state.get("construct_edit_text",edit_original),
                    height=190,key="construct_edit_text_area_v25",
                )
                normalized=''.join((edited or '').split()).upper()
                delta=len(normalized)-len(edit_original)
                e1,e2,e3=st.columns(3)
                e1.metric("Original window",f"{len(edit_original):,} bp")
                e2.metric("Edited window",f"{len(normalized):,} bp")
                e3.metric("Length change",f"{delta:+,} bp")
                save_col,cancel_col=st.columns(2)
                if save_col.button("Save changes",type="primary",use_container_width=True,key="save_construct_edit_v25"):
                    ok,msg=(validate_dna(normalized) if normalized else (True,""))
                    resulting_length=len(seq)-(edit_end-edit_start)+len(normalized)
                    if resulting_length<=0:
                        st.error("The complete construct cannot be deleted.")
                    elif not ok:
                        st.error(msg)
                    else:
                        st.session_state["history"].append(copy.deepcopy(cr))
                        updated,ops=apply_window_edit(cr,edit_start,edit_original,normalized,edit_replace)
                        st.session_state["construct"]=updated
                        st.session_state["expected"]=updated.sequence
                        st.session_state["construct_edit_unlocked"]=False
                        st.session_state.pop("construct_edit_window",None)
                        st.session_state.pop("construct_edit_text",None)
                        st.session_state["construct_review_mode_next"]="View"
                        if ops:
                            st.session_state["construct_last_edit_summary"]=ops
                        st.rerun()
                if cancel_col.button("Cancel edit",use_container_width=True,key="cancel_construct_edit_v25"):
                    st.session_state["construct_edit_unlocked"]=False
                    st.session_state.pop("construct_edit_window",None)
                    st.session_state.pop("construct_edit_text",None)
                    st.session_state["construct_review_mode_next"]="View"
                    st.rerun()

        if st.session_state.get("construct_last_edit_summary"):
            with st.expander("Last saved edit",expanded=False):
                st.dataframe(pd.DataFrame(st.session_state["construct_last_edit_summary"]),use_container_width=True,hide_index=True)

        with st.expander("Advanced frame and mutation-reference settings",expanded=False):
            st.markdown("#### Reading-frame check")
            cds_start=st.number_input("CDS start (1-based)",1,len(seq),1,key="construct_cds_start_v25")
            rf=st.radio("Frame",[0,1,2],horizontal=True,key="construct_frame_v25")
            prot=translate(seq[int(cds_start)-1:],rf)
            lp=(cr.left_junction-(int(cds_start)-1)-rf)%3
            rp=(cr.right_junction-(int(cds_start)-1)-rf)%3
            a,b=st.columns(2);a.metric("5′ junction phase",lp);b.metric("3′ junction phase",rp)
            if "*" in prot[:-1]:st.error("Internal stop codon detected in the selected reference frame.")
            elif lp==0 and rp==0:st.success("Both junctions are on codon boundaries.")
            else:st.warning("One or both junctions fall inside a codon.")

            st.markdown("#### Mutation consequence reference CDS")
            st.caption("These coordinates are used later to classify sequence changes during verification.")
            mc1,mc2,mc3=st.columns(3)
            mut_cds_start=mc1.number_input("Mutation-analysis CDS start (1-based)",1,len(seq),int(cds_start),key="mut_cds_start")
            mut_cds_end=mc2.number_input("Mutation-analysis CDS end (inclusive)",int(mut_cds_start),len(seq),len(seq),key="mut_cds_end")
            mut_strand=mc3.selectbox("CDS strand",["Forward (+)","Reverse (-)"],key="mut_cds_strand")
            st.session_state["mutation_cds"]={
                "start0":int(mut_cds_start)-1,"end0":int(mut_cds_end),
                "strand":1 if mut_strand=="Forward (+)" else -1,
            }

        undo_col,reset_col=st.columns(2)
        if undo_col.button("Undo last saved sequence edit",disabled=not st.session_state.get("history"),use_container_width=True,key="undo_construct_v25"):
            h=st.session_state["history"]
            st.session_state["construct"]=h.pop();st.session_state["history"]=h
            st.session_state["expected"]=st.session_state["construct"].sequence
            st.rerun()
        if reset_col.button("Reset construct to cloning result",use_container_width=True,key="reset_construct_v25"):
            st.session_state["construct"]=copy.deepcopy(st.session_state["original_construct"])
            st.session_state["history"]=[]
            st.session_state["expected"]=st.session_state["construct"].sequence
            st.rerun()

        st.divider()
        st.markdown("### Export / next step")
        seq=st.session_state["construct"].sequence
        fasta=f">CloneOne_expected_construct_{VERSION_SLUG}\n{seq}\n"
        gb=make_genbank(seq,"expected_construct",topology,st.session_state["construct"].features or [])
        a,b,c=st.columns(3)
        a.download_button("Download construct FASTA",fasta,f"CloneOne_{VERSION_SLUG}_expected_construct.fasta","text/plain",use_container_width=True)
        b.download_button("Download construct GenBank",gb,f"CloneOne_{VERSION_SLUG}_expected_construct.gb","text/plain",use_container_width=True)
        c.button(
            "Continue → Verification & Report",type="primary",use_container_width=True,
            on_click=_go_to_workflow_tab,args=(TAB_VERIFICATION,),key="construct_to_verification_v25",
        )

with t3:
    st.subheader("Verification & Final Report")
    expected=st.session_state.get("expected","");cr=st.session_state.get("construct")
    if not expected or not cr:
        st.info("Create an expected construct first.")
    else:
        mode=st.radio(
            "Verification mode",
            ["Multiple Sanger FASTA reads","AB1 chromatograms","Whole-plasmid assembly","Raw FASTQ (advanced)"],
            horizontal=True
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

        elif mode=="Whole-plasmid assembly":
            st.subheader("Whole-plasmid assembly → expected construct")
            q=clean_sequence(st.text_area("Paste assembled/consensus plasmid FASTA or DNA",height=180))
            qok,_=validate_dna(q) if q else (False,"")
            if qok and st.button("Validate whole assembly",type="primary"):
                st.session_state["assembly_cmp"]=compare_sequences(expected,q)
            res=st.session_state.get("assembly_cmp")
            if res:
                exact=res.substitutions==0 and res.insertions==0 and res.deletions==0
                if exact:st.success("PASS — assembly matches the expected construct.")
                else:st.warning("WARNING — differences detected.")
                a,b,c,d=st.columns(4)
                a.metric("Identity",f"{res.identity:.3f}%")
                b.metric("Substitutions",res.substitutions)
                c.metric("Insertions",res.insertions)
                d.metric("Deletions",res.deletions)
                if res.variants:
                    st.dataframe(pd.DataFrame([
                        {"Type":v.type,"Position":v.ref_pos_1based,"Reference":v.ref,"Observed":v.alt}
                        for v in res.variants[:500]
                    ]),use_container_width=True,hide_index=True)

                cds=st.session_state.get("mutation_cds")
                if cds and res.variants:
                    st.markdown("### Mutation & protein consequence")
                    consequences=consequences_from_comparison(
                        expected,q,res.variants,
                        cds_start0=cds["start0"],
                        cds_end0=cds["end0"],
                        strand=cds["strand"]
                    )
                    if consequences:
                        crows=consequences_to_rows(consequences)
                        st.dataframe(pd.DataFrame(crows),use_container_width=True,hide_index=True)
                        st.markdown("#### Visual mutation inspector")
                        mut_labels=[f"{x.dna_position_1based} | {x.consequence} | {x.protein_notation or ''}" for x in consequences]
                        mut_i=st.selectbox("Mutation",range(len(mut_labels)),format_func=lambda i:mut_labels[i],key="assembly_mut_visual")
                        components.html(mutation_visual_html(consequences[mut_i]),height=330,scrolling=True)
                        counts=consequence_summary(consequences)
                        st.markdown("#### Consequence summary")
                        st.write(counts)
                        high=[x for x in consequences if x.review_priority=="HIGH"]
                        review=[x for x in consequences if x.review_priority=="REVIEW"]
                        silent=[x for x in consequences if x.consequence=="synonymous"]
                        a,b,c=st.columns(3)
                        a.metric("High-review changes",len(high))
                        b.metric("Review changes",len(review))
                        c.metric("Synonymous changes",len(silent))
                        if high:
                            st.error("High-review coding consequence detected (for example frameshift, nonsense, or start-loss).")
                        elif review:
                            st.warning("Coding changes requiring review were detected.")
                        elif silent:
                            st.info("Only synonymous coding changes were detected in the selected CDS.")

        else:
            st.subheader("Raw FASTQ — advanced")
            st.info(
                f"Raw FASTQ processing is intentionally secondary in CloneOne {__version__}. "
                "The recommended routine cloning workflow is Sanger FASTA alignment or direct whole-plasmid assembly comparison."
            )

        st.divider()
        st.markdown("### Workflow navigation")
        vend1,vend2=st.columns(2)
        vend1.button(
            "← Final Cloned Vector Review",
            use_container_width=True,
            on_click=_go_to_workflow_tab,
            args=(TAB_CONSTRUCT,),
            key="verification_back_construct_v23",
        )
        vend2.button(
            "Start / review Expression Design",
            use_container_width=True,
            on_click=_go_to_workflow_tab,
            args=(TAB_EXPRESSION,),
            key="verification_to_expression_v23",
        )

