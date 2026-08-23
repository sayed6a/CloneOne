from __future__ import annotations
import copy
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from cloneone import __version__

VERSION_SLUG = "v" + __version__.replace(".", "_")

from sequence_utils import (
    clean_sequence,validate_dna,gc_percent,translate,
    parse_fasta_upload,parse_genbank_bytes,make_genbank
)
from enzyme_data import ENZYMES,TYPE_IIS
from restriction_tools import site_summary
from primer_tools import default_annealing_primers,build_cloning_primer,primer_metrics
from pcr_tools import simulate_pcr
from cloning_tools import restriction_construct,gibson_design,homology_design,golden_gate_design,edit_replace
from golden_gate_tools import validate_overhangs,internal_sites
from sanger_tools import (
    align_many, combined_coverage, covered_region, infer_clone_group,
    trim_sanger_sequence, clone_level_results
)
from alignment_tools import compare_sequences
from visualization import plasmid_svg,linear_map_svg,coverage_svg,sanger_tracks_svg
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

te,t1,t2,t3,t4=st.tabs(["Expression Design","Sequences","Cloning","Construct","Verification"])

with te:
    st.subheader("Expression Construct Optimization")
    st.caption("Choose the expression design first. CloneOne then builds and optimizes the final coding sequence in one step.")

    # ------------------------------ INPUT ------------------------------
    st.markdown("## Input")
    top1,top2=st.columns([1.3,1])
    with top1:
        expr_input=clean_sequence(st.text_area("Target coding sequence (CDS)",height=180,key="expr_cds"))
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
            "Start codon",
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

        st.markdown("### Next step / export")
        if st.button("Send optimized CDS to cloning workflow",key="send_v22",use_container_width=True):
            st.session_state["expression_insert_for_cloning"]=opt.optimized
            st.success("The optimized CDS is ready in the Cloning tab.")

        project_name=st.session_state.get("project_name","My cloning project")
        package=build_expression_package(
            project_name,expr_input,
            st.session_state.get("expr_host_selected_v22",expression_host),
            design,opt,assess,buffers or [],full_rows
        )
        st.download_button(
            "Download complete expression report (.zip)",
            package,
            f"CloneOne_{VERSION_SLUG}_expression_report.zip",
            "application/zip",
            use_container_width=True
        )
        st.caption("ZIP includes DNA FASTA, protein FASTA, PDF report, modification log, JSON summary, and the optional purification guide.")

with t1:
    c1,c2=st.columns(2)
    with c1:
        st.subheader("Vector")
        vf=st.file_uploader("GenBank vector",type=["gb","gbk","genbank"])
        vector_features=[];topology="circular"
        if vf:
            try:vector,vector_features,topology=parse_genbank_bytes(vf.getvalue())
            except Exception as e:st.error(str(e));vector=""
        else:
            vector=clean_sequence(st.text_area("Or paste vector DNA / FASTA",height=180))
        circular=st.checkbox("Circular",value=topology=="circular")
        vok,_=validate_dna(vector) if vector else (False,"")
        if vok:
            a,b=st.columns(2);a.metric("Length",f"{len(vector):,} bp");b.metric("GC",f"{gc_percent(vector):.1f}%")
    with c2:
        st.subheader("Insert")
        insert=clean_sequence(st.text_area("Insert/gene DNA or FASTA",value=st.session_state.get("expression_insert_for_cloning",""),height=180))
        iok,_=validate_dna(insert) if insert else (False,"")
        if iok:
            a,b=st.columns(2);a.metric("Length",f"{len(insert):,} bp");b.metric("GC",f"{gc_percent(insert):.1f}%")
            with st.expander("Translation"):st.code(translate(insert),language=None)

with t2:
    if not (vok and iok):
        st.info("Add valid vector and insert first.")
    else:
        method=st.radio("Method",["Restriction cloning","Gibson Assembly","Golden Gate","Homology / recombination"],horizontal=True)
        new=None;primers={}
        if method=="Restriction cloning":
            names=list(ENZYMES);a,b=st.columns(2)
            left=a.selectbox("5' enzyme",names,index=names.index("NcoI"));right=b.selectbox("3' enzyme",names,index=names.index("XhoI"))
            st.dataframe(pd.DataFrame([
                {"Molecule":"Vector",**site_summary(vector,left,circular)},
                {"Molecule":"Vector",**site_summary(vector,right,circular)},
                {"Molecule":"Insert",**site_summary(insert,left,False)},
                {"Molecule":"Insert",**site_summary(insert,right,False)},
            ]),use_container_width=True,hide_index=True)
            n=st.slider("Annealing length",15,min(35,len(insert)),min(20,len(insert)));f0,r0=default_annealing_primers(insert,n)
            p1,p2=st.columns(2)
            with p1:
                l1=st.text_input("Forward 5' leader",ENZYMES[left]["clamp"]);fa=st.text_input("Forward frame bases","")
                f_ann=st.text_input("Forward annealing region",f0);fp=build_cloning_primer(f_ann,ENZYMES[left]["site"],l1,fa);st.code(fp,language=None)
            with p2:
                l2=st.text_input("Reverse 5' leader",ENZYMES[right]["clamp"]);ra=st.text_input("Reverse frame bases","")
                r_ann=st.text_input("Reverse annealing region",r0);rp=build_cloning_primer(r_ann,ENZYMES[right]["site"],l2,ra);st.code(rp,language=None)
            fm,rm=primer_metrics(fp,f_ann),primer_metrics(rp,r_ann)
            st.dataframe(pd.DataFrame([
                {"Primer":"Forward","Total nt":fm.total_length,"Annealing Tm":round(fm.tm,2),"GC%":round(fm.gc_ann,1)},
                {"Primer":"Reverse","Total nt":rm.total_length,"Annealing Tm":round(rm.tm,2),"GC%":round(rm.gc_ann,1)}
            ]),use_container_width=True,hide_index=True)
            pcr=simulate_pcr(insert,f_ann,r_ann,l1+ENZYMES[left]["site"]+fa,l2+ENZYMES[right]["site"]+ra)
            if pcr.success and st.button("Create restriction construct",type="primary"):
                new=restriction_construct(vector,pcr.product,left,right,circular,vector_features);primers={"Forward":fp,"Reverse":rp}
        elif method=="Gibson Assembly":
            pos=st.number_input("Insertion position (1-based)",1,len(vector),min(100,len(vector)));ov=st.slider("Overlap length",12,min(60,max(12,len(vector)//2)),20)
            if st.button("Create Gibson construct",type="primary"):new,fp,rp=gibson_design(vector,insert,int(pos)-1,int(ov),vector_features);primers={"Forward":fp,"Reverse":rp}
        elif method=="Golden Gate":
            enz=st.selectbox("Type IIS enzyme",list(TYPE_IIS));pos=st.number_input("Insertion position (1-based)",1,len(vector),min(100,len(vector)),key="ggp")
            a,b=st.columns(2);loh=a.text_input("Left overhang","AATG",max_chars=4);roh=b.text_input("Right overhang","GCTT",max_chars=4)
            for w in validate_overhangs(loh,roh):st.warning(w)
            if internal_sites(vector,enz):st.warning(f"Vector contains internal {enz} site(s).")
            if internal_sites(insert,enz):st.warning(f"Insert contains internal {enz} site(s).")
            if st.button("Create Golden Gate construct",type="primary"):new=golden_gate_design(vector,insert,int(pos)-1,loh,roh,vector_features)
        else:
            pos=st.number_input("Insertion position (1-based)",1,len(vector),min(100,len(vector)),key="hrp");arm=st.slider("Homology arm",20,min(120,max(20,len(vector)//2)),40)
            if st.button("Create homology construct",type="primary"):new,fp,rp=homology_design(vector,insert,int(pos)-1,int(arm),vector_features);primers={"Forward":fp,"Reverse":rp}
        if new:
            if new.success:
                st.session_state["construct"]=copy.deepcopy(new);st.session_state["original_construct"]=copy.deepcopy(new)
                st.session_state["history"]=[];st.session_state["primers"]=primers;st.success(f"Construct created: {len(new.sequence):,} bp")
            else:st.error(new.message)

with t3:
    cr=st.session_state.get("construct")
    if not cr:
        st.info("Create a construct first.")
    else:
        seq=cr.sequence;st.session_state["expected"]=seq
        a,b,c,d=st.columns(4)
        a.metric("Construct",f"{len(seq):,} bp");b.metric("Insert",f"{len(cr.insert_segment):,} bp");c.metric("GC",f"{gc_percent(seq):.1f}%");d.metric("Features",len(cr.features or []))
        if circular:components.html(plasmid_svg(len(seq),cr.left_junction,cr.right_junction,cr.features),height=430)
        components.html(linear_map_svg(len(seq),cr.left_junction,cr.right_junction),height=190)

        st.subheader("Reading frame")
        cds_start=st.number_input("CDS start (1-based)",1,len(seq),1);frame=st.radio("Frame",[0,1,2],horizontal=True)
        prot=translate(seq[int(cds_start)-1:],frame)
        lp=(cr.left_junction-(int(cds_start)-1)-frame)%3;rp=(cr.right_junction-(int(cds_start)-1)-frame)%3
        a,b=st.columns(2);a.metric("5' junction phase",lp);b.metric("3' junction phase",rp)
        if "*" in prot[:-1]:st.error("Internal stop codon detected.")
        elif lp==0 and rp==0:st.success("Both junctions are on codon boundaries.")
        else:st.warning("One or both junctions fall inside a codon.")
        st.code(prot[:700],language=None)

        st.markdown("### Mutation consequence reference CDS")
        st.caption("These CDS coordinates are used later to classify sequence changes as synonymous, missense, nonsense, frameshift, in-frame indel, start-loss, stop-loss, or non-coding.")
        mc1,mc2,mc3=st.columns(3)
        mut_cds_start=mc1.number_input("Mutation-analysis CDS start (1-based)",1,len(seq),int(cds_start),key="mut_cds_start")
        mut_cds_end=mc2.number_input("Mutation-analysis CDS end (inclusive)",int(mut_cds_start),len(seq),len(seq),key="mut_cds_end")
        mut_strand=mc3.selectbox("CDS strand",["Forward (+)","Reverse (-)"],key="mut_cds_strand")
        st.session_state["mutation_cds"]={
            "start0":int(mut_cds_start)-1,
            "end0":int(mut_cds_end),
            "strand":1 if mut_strand=="Forward (+)" else -1
        }

        st.subheader("Edit construct")
        s1=st.number_input("Start (1-based)",1,len(seq),max(1,cr.left_junction+1));s2=st.number_input("End (inclusive)",int(s1),len(seq),min(len(seq),int(s1)+10))
        repl=clean_sequence(st.text_input("Replacement DNA (empty = delete)",""))
        if st.button("Apply edit"):
            ok,msg=validate_dna(repl) if repl else (True,"")
            if ok:
                st.session_state["history"].append(copy.deepcopy(cr));st.session_state["construct"]=edit_replace(cr,int(s1)-1,int(s2),repl);st.rerun()
            else:st.error(msg)
        a,b=st.columns(2)
        if a.button("Undo",disabled=not st.session_state.get("history")):
            h=st.session_state["history"];st.session_state["construct"]=h.pop();st.session_state["history"]=h;st.rerun()
        if b.button("Reset"):
            st.session_state["construct"]=copy.deepcopy(st.session_state["original_construct"]);st.session_state["history"]=[];st.rerun()

        fasta=f">expected_construct_v1_5\\n{seq}\\n";gb=make_genbank(seq,"expected_construct","circular" if circular else "linear",cr.features or [])
        a,b=st.columns(2);a.download_button("Download FASTA",fasta,"expected_construct_v1_5.fasta","text/plain");b.download_button("Download GenBank",gb,"expected_construct_v1_5.gb","text/plain")

with t4:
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
                    "tool":"CloneOne","version":"1.2",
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
                "Raw FASTQ processing is intentionally secondary in v1.0. "
                "The recommended routine cloning workflow is Sanger FASTA alignment or direct whole-plasmid assembly comparison."
            )
