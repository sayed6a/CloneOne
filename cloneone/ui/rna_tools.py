"""RNA Expression Cloning workflow for CloneOne.

RNA analysis is intentionally not exposed as a standalone Basic Tool. The RNA
workflow resolves input orientation, applies RNA-class-specific expression
rules, finalizes an RNA-encoding DNA cassette, and then reuses CloneOne's
existing cloning engines internally without redirecting the user to the CDS
workflow.
"""

from __future__ import annotations

from copy import deepcopy
import pandas as pd
from cloneone.services.analysis_identity import fingerprint, invalidate_changed
from cloneone.services.feature_coordinates import RNA_FEATURE_TYPES
from cloneone.services.construct_validation import finalize_construct
from cloneone.services.scientific_evidence import evidence_rna_features
from cloneone.ui.evidence_controls import evidence_input, folding_controls
from cloneone.security import guarded_operation
from cloneone.ui.i18n import st

from cloning_tools import gibson_design, golden_gate_design, homology_design
from cloning_workflow_tools import (
    digest_restriction_plan,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
    restriction_digest_svg,
    selected_fragment_ligation_check,
    validate_restriction_plan,
    verify_prepared_restriction_plan,
)
from enzyme_data import ENZYMES, TYPE_IIS, conventional_site_addition_names
from primer_tools import (
    build_cloning_primer,
    optimize_terminal_annealing_primers,
    suggest_ladder,
)
from restriction_tools import recognition_hits
from sequence_utils import SEQUENCE_UPLOAD_EXTENSIONS, reverse_complement
from visualization import final_map_artifacts

from cloneone.core.contracts import MoleculeType, ResultEnvelope, SequenceDocument
from cloneone.deployment import clear_keys
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.rna_analysis import (EUKARYOTIC_DOMAIN, PROKARYOTIC_DOMAIN, classify_rna_sequence,
    RNA_SOURCE_TAXA, rna_category_options, rna_subtype_options, rna_source_domain)
from cloneone.ui.host_selection import recipient_selector
from cloneone.services.expression_hosts import resolve_host
from cloneone.services.project_results import fasta_record_text
from cloneone.services.rna_expression import (
    RNA_INPUT_ORIENTATIONS,
    RNA_OBJECTIVES,
    RNA_OPTIMIZATION_MODES,
    RNAExpressionRequest,
    assemble_rna_expression_cassette,
    plan_rna_expression,
    resolve_rna_expression_sequence,
    annotate_rna_cassette, rna_cassette_provenance,
)
from cloneone.services.sequence_io import parse_uploaded_sequences, parse_pasted_sequences, parse_single_nucleotide_input
from cloneone.ui.sequence_input import INPUT_DOCS_KEY, INPUT_SOURCE_KEY, render_shared_sequence_input, render_input_identity, render_input_summary, render_legacy_identity_summary
from cloneone.ui.upload_controls import limited_file_uploader

RNA_EXPRESSION_TAB = "RNA Expression Cloning"
RNA_FINAL_TAB = "RNA Final Construct Validation"


RNA_CLONE_RESULTS=("rna_clone_result_v131","rna_clone_primers_v131","rna_clone_prepared_insert_v131",
    "rna_clone_prepared_check_v131","rna_clone_digest_v131","rna_clone_selected_vector_fragment_v131",
    "rna_workflow_final_source", "rna_workflow_rough_map", "rna_clone_assembly_candidate")


def _sync_clone(cassette,vector,*settings):
    identity=fingerprint(cassette.sequence,cassette.features,cassette.annotations,vector.name,vector.sequence,
        vector.features,vector.topology,vector.annotations,vector.description,settings)
    invalidate_changed(st.session_state,'rna_clone_dependency_signature',identity,exact=RNA_CLONE_RESULTS)
    return identity


def _cached(key, identity, compute):
    value=st.session_state.get(key)
    if not value or value[0]!=identity:
        value=(identity,compute());st.session_state[key]=value
    return value[1]


def _save_construct(result, cassette):
    result=finalize_construct(result,cassette,circular=(result.metadata or {}).get("topology","circular")=="circular")
    if not result.success:
        st.session_state['rna_clone_result_v131']=result
        st.error(result.message)
        return
    metadata=dict(result.metadata or {})
    rows=deepcopy(st.session_state.get('rna_clone_primers_v131',[]))
    for key,label in [('vector_forward_primer','Vector inverse forward'),('vector_reverse_primer','Vector inverse reverse')]:
        if metadata.get(key): rows.append({'Primer':label,'Sequence 5′→3′':metadata[key]})
    for key,label in [('payload_preparation','RNA cassette'),('vector_preparation','Vector')]:
        part=metadata.get(key,{})
        for direction in ('forward','reverse'):
            if part.get(direction+'_primer'): rows.append({'Primer':label+' '+direction,'Sequence 5′→3′':part[direction+'_primer']})
    st.session_state['rna_clone_primers_v131']=rows
    vector=st.session_state.get('rna_clone_vector_v131')
    plan=st.session_state.get('rna_expression_plan_v130')
    restriction=st.session_state.get('rna_clone_restriction_plan_v131',{}) if st.session_state.get('rna_clone_method_v131')=='Restriction cloning' else {}
    enzymes=list(dict.fromkeys(x for x in (restriction.get('left'),restriction.get('right'),metadata.get('enzyme')) if x))
    context=dict(cassette=dict(name=cassette.name,sequence=cassette.sequence,features=deepcopy(cassette.features),annotations=deepcopy(cassette.annotations)),
        settings=deepcopy(plan.settings if plan else cassette.annotations.get('expression_settings',{})),
        compatibility=plan.results.get('compatibility','') if plan else 'Legacy RNA context requires review',
        warnings=list(plan.warnings) if plan else [],primers=rows,enzymes=enzymes,
        restriction_plan=deepcopy(restriction))
    metadata.update(review_kind='rna',review_source='RNA Expression Cloning',
        rna_review_context=context,upstream_fingerprint=st.session_state.get('rna_clone_dependency_signature'),
        goi_source_metadata=rna_cassette_provenance(cassette),goi_name=cassette.name,
        source_annotations=deepcopy(vector.annotations) if vector else {},
        source_description=vector.description if vector else '',source_dbxrefs=list(vector.dbxrefs) if vector else [])
    result.metadata=metadata
    # Replace only the engines' unqualified placeholder when the mapped RNA supplies its identity.
    gene=next((f for f in result.features if f.get('feature_id')=='rna-cassette-rna_gene'),None)
    result.features=[f for f in result.features if not (gene and f.get('label')=='insert' and not f.get('qualifiers')
        and f.get('start')==gene.get('start') and f.get('end')==gene.get('end'))]
    for f in result.features:
        if f.get('label')=='insert' and not f.get('qualifiers'):f['label']=cassette.name+' cassette'
    st.session_state['rna_clone_result_v131']=result
    st.session_state.pop('rna_final_use_upload',None)
    st.session_state['rna_workflow_final_source']=fingerprint(result.sequence,result.features,metadata)
    _open_rna_final()
    st.rerun()


def _open_rna_final():
    st.session_state['workflow_tabs']=RNA_FINAL_TAB
    st.session_state['rna_workflow_stage']='final'
    page=st.session_state.get('rna_workflow_navigation_pages',{}).get('final')
    if page is not None:st.switch_page(page)


def _back_to_rna():
    st.session_state['workflow_tabs']=RNA_EXPRESSION_TAB
    st.session_state['rna_workflow_stage']='cloning'
    page=st.session_state.get('rna_workflow_navigation_pages',{}).get('cloning')
    if page is not None:st.switch_page(page)


def _remember_rna_controls():
    # Native Streamlit widgets are discarded when another stage is rendered.
    # Preserve values outside widget keys; results/documents already have durable session keys.
    prefixes=('rna_expression_','rna_clone_','rna_recipient_','rna_vector_metadata','rna_terminator_metadata','rna_evidence_','rna_fold_')
    values={k:deepcopy(v) for k,v in st.session_state.items() if k.startswith(prefixes) and k not in RNA_CLONE_RESULTS
            and (type(v) in (str,int,float) or isinstance(v,list) and all(type(x) in (str,int,float) for x in v))}
    previous={k:v for k,v in st.session_state.get('rna_workflow_controls',{}).items() if k not in RNA_CLONE_RESULTS}
    st.session_state['rna_workflow_controls']={**previous,**values}


def _restore_rna_controls():
    for key,value in st.session_state.get('rna_workflow_controls',{}).items():
        st.session_state.setdefault(key,deepcopy(value))


def _fasta_download(sequence,name,key,label='Download FASTA'):
    filename=safe_export_stem(name,fallback='rna_construct')
    st.download_button(label,fasta_record_text(sequence,record_name=name,molecule_type=MoleculeType.DNA),
        file_name=filename+'.fasta',mime='text/plain',key=key)



def _reset_rna_expression() -> None:
    cr=st.session_state.get('review_construct_v29')
    if cr and (cr.metadata or {}).get('review_kind')=='rna':
        clear_keys(st.session_state,prefixes=('review_',))
    st.session_state.setdefault('construct_review_sessions',{}).pop('rna',None)
    clear_keys(
        st.session_state,
        prefixes=("rna_expression_", "rna_clone_", "rna_workflow_", "rna_recipient_", "rna_evidence_", "rna_fold_"),
        exact=(INPUT_DOCS_KEY, INPUT_SOURCE_KEY, 'rna_final_use_upload'),
    )



def _component_field(component: dict, key_prefix: str) -> str:
    role = str(component.get("role") or "component")
    required = "required" if component.get("required") else "optional"
    text = st.text_area(
        f"{component['name']} DNA ({required})",
        height=90,
        key=f"{key_prefix}_{role}",
        help=component.get("rationale", ""),
        placeholder="Paste RNA-specific processing/context DNA sequence...",
    )
    if not text.strip():
        return ""
    try:
        sequence, record = parse_single_nucleotide_input(text, name=component["name"])
        record = render_legacy_identity_summary(sequence, record, key_prefix=key_prefix+"_"+role+"_metadata", name=component["name"], editable_name=False, rna_context=True)
        st.session_state[key_prefix+"_"+role+"_source_metadata"] = record
        return sequence
    except ValueError as exc:
        st.error(str(exc))
        return text


def _vector_architecture_rows(vector: SequenceDocument) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    keywords = (
        "promoter", "mcs", "multiple cloning", "terminator", "polyaden",
        "t7", "u6", "h1", "7sk", "rrn", "pol i", "pol iii",
    )
    for feature in vector.features or []:
        label = str(feature.get("label") or feature.get("type") or "feature")
        text = f"{feature.get('type', '')} {label}".casefold()
        if any(term in text for term in keywords):
            rows.append(
                {
                    "Feature": label,
                    "Type": feature.get("type", ""),
                    "Start": int(feature.get("start", 0)) + 1,
                    "End": int(feature.get("end", 0)),
                    "Strand": feature.get("strand", 0),
                }
            )
    return rows


def _render_rna_vector_input() -> SequenceDocument | None:
    st.markdown("### Expression vector")
    source = st.radio(
        "Vector source",
        ("Paste vector DNA", "Upload vector file"),
        horizontal=True,
        key="rna_clone_vector_source_v130",
    )
    vector: SequenceDocument | None = None
    if source == "Paste vector DNA":
        name = st.text_input(
            "Vector name", value="RNA_expression_vector", key="rna_clone_vector_name_v130"
        )
        text = st.text_area(
            "Paste circular vector DNA",
            height=150,
            key="rna_clone_vector_text_v130",
            placeholder="Paste plasmid/vector DNA sequence...",
        )
        if text.strip():
            try:
                parsed_vectors = parse_pasted_sequences(text, name=name or "RNA_expression_vector")
                if len(parsed_vectors) != 1:
                    raise ValueError("Provide one vector sequence for this input; records cannot be silently combined.")
                vector = parsed_vectors[0]
                sequence = vector.sequence.replace("U", "T")
            except ValueError as exc:
                st.error(str(exc))
                vector = None
                sequence = ""
            if sequence and set(sequence) <= set("ACGTN"):
                vector.sequence = sequence
                vector.molecule_type = MoleculeType.DNA
                vector.topology = "circular"
            else:
                vector = None
                st.error("Vector input must contain DNA symbols A/C/G/T/N only.")
    else:
        uploaded = limited_file_uploader(
            "Upload RNA expression vector",
            role="plasmid",
            slot="rna_clone_vector_upload_v130",
            type=SEQUENCE_UPLOAD_EXTENSIONS,
            key="rna_clone_vector_upload_widget_v130",
            help="GenBank, SnapGene .dna, FASTA and other CloneOne-supported vector formats.",
            on_change=lambda: st.session_state.pop("rna_clone_uploaded_vector",None),
        )
        if uploaded is not None:
            try:
                docs = _cached("rna_vector_parse_cache",fingerprint(uploaded.name,uploaded.getvalue()),lambda: parse_uploaded_sequences(uploaded,source_method="RNA Expression Cloning vector upload"))
                if len(docs)!=1 or docs[0].molecule_type is not MoleculeType.DNA:
                    raise ValueError("Upload a file containing exactly one DNA vector. Its annotations are retained internally.")
                vector=deepcopy(docs[0])
                st.session_state['rna_clone_uploaded_vector']=deepcopy(vector)
            except Exception as exc:  # noqa: BLE001
                st.error(str(exc))
        elif st.session_state.get("rna_clone_uploaded_vector") is not None:
            vector=deepcopy(st.session_state["rna_clone_uploaded_vector"])
    if isinstance(vector, SequenceDocument):
        vector = render_input_identity(vector,key_prefix="rna_vector_metadata",editable_name=source != "Paste vector DNA")
        render_input_summary(vector,rna_context=True)
        st.markdown("#### Predicted promoter and terminator")
        rows=_vector_architecture_rows(vector)
        for row in rows: row['Evidence']='Imported annotation; activity unverified'
        plan=st.session_state.get('rna_expression_plan_v130')
        for item in (plan.results.get('vector_requirements',[]) if plan else []):
            rows.append({'Feature':item['name'],'Type':item['role'],'Start':'—','End':'—','Strand':'—',
                'Evidence':'RNA-class requirement; sequence location unverified'})
        if rows: st.dataframe(pd.DataFrame(rows),width='stretch',hide_index=True)
        st.caption("Available evidence is imported vector annotation and RNA-class requirements. No de novo promoter/terminator model or functional activity is inferred.")
    return vector


def _restriction_message(message: str) -> str:
    if "requires a compatible assembly workflow" in message:
        head = message.split(" requires", 1)[0]
        return f"{head}: use Type IIS / assembly cloning or choose a conventional restriction enzyme."
    return message


def _render_restriction_cloning(vector: SequenceDocument, cassette: SequenceDocument) -> None:
    vector_seq=vector.sequence.replace('U','T');insert=cassette.sequence.replace('U','T')
    circular=vector.topology=='circular'
    if not circular:
        st.warning('The restriction-ligation engine requires a circular vector. Supply a circular vector record or paste the circular vector sequence.')
        for key in RNA_CLONE_RESULTS:st.session_state.pop(key,None)
        return
    names=tuple(conventional_site_addition_names())
    mode_label=st.radio('Restriction-cloning mode',('Double digest — directional','Single digest — non-directional'),
        horizontal=True,key='rna_clone_restriction_mode_v131')
    digest_mode='double' if mode_label.startswith('Double') else 'single'
    st.markdown('#### Restriction site selection')
    if digest_mode=='double':
        a,b=st.columns(2)
        left=a.selectbox('5′ restriction enzyme',names,index=names.index('NcoI'),key='rna_clone_left_enzyme_v131')
        right=b.selectbox('3′ restriction enzyme',names,index=names.index('XhoI'),key='rna_clone_right_enzyme_v131')
    else:
        left=st.selectbox('Restriction enzyme used at both RNA-cassette ends',names,index=names.index('NdeI'),key='rna_clone_single_enzyme_v131')
        right=left
    selected=list(dict.fromkeys([left,right]))
    _sync_clone(cassette,vector,'Restriction cloning',left,right,digest_mode)
    check=_cached('rna_restriction_check_cache',fingerprint(vector_seq,insert,left,right,digest_mode,circular),
        lambda:validate_restriction_plan(vector_seq,insert,left,right,digest_mode,circular))
    st.session_state['rna_clone_restriction_plan_v131']={'mode':digest_mode,'left':left,'right':right,'valid':check.valid}
    rows=[]
    for enzyme in selected:
        hits=recognition_hits(vector_seq,enzyme,circular)
        rows.append({'Enzyme':enzyme,'Recognition sequence':ENZYMES[enzyme]['site'],
            'Vector recognition positions (1-based)':', '.join(str(h['start']+1) for h in hits) or 'None',
            'Vector cut boundaries (top/bottom)':'; '.join(f"{c['top']}/{c['bottom']}" for h in hits for c in h['cuts']),
            'Mode':digest_mode,'Vector sites (required 1)':check.vector_counts.get(enzyme,0),
            'Internal cassette sites (required 0)':check.insert_counts.get(enzyme,0),
            'Strategy compatible':check.valid})
    st.dataframe(pd.DataFrame(rows),width='stretch',hide_index=True)
    for error in check.errors: st.error(_restriction_message(error))
    for warning in check.warnings: st.warning(_restriction_message(warning))
    if not check.valid:return
    if len(insert)<18:
        st.info('Terminal PCR primer design requires at least 18 nt; supply a longer precursor or processing context.')
        return
    if st.button('Prepare RNA cassette with selected sites',type='primary',key='rna_clone_prepare_insert_v131'):
        f_ann,r_ann=_cached('rna_annealing_cache',fingerprint(insert),lambda:optimize_terminal_annealing_primers(insert,target_tm=60.0))
        left_ladder=suggest_ladder(ENZYMES[left]['site'],[] if digest_mode=='single' else [ENZYMES[right]['site']],'',f_ann)
        right_ladder=suggest_ladder(ENZYMES[right]['site'],[] if digest_mode=='single' else [ENZYMES[left]['site']],'',r_ann)
        prepared=prepare_insert_with_restriction_sites(insert,left,right,digest_mode,left_ladder,reverse_complement(right_ladder))
        for key in ('rna_clone_digest_v131','rna_clone_result_v131','rna_workflow_final_source','rna_workflow_rough_map'):
            st.session_state.pop(key,None)
        st.session_state['rna_clone_prepared_insert_v131']=prepared
        st.session_state['rna_clone_prepared_check_v131']=verify_prepared_restriction_plan(vector_seq,prepared,left,right,digest_mode,circular)
        st.session_state['rna_clone_primers_v131']=[
            {'Primer':'RNA-For','Sequence 5′→3′':build_cloning_primer(f_ann,ENZYMES[left]['site'],left_ladder,''),'Restriction enzyme':left},
            {'Primer':'RNA-Rev','Sequence 5′→3′':build_cloning_primer(r_ann,ENZYMES[right]['site'],right_ladder,''),'Restriction enzyme':right}]
    prepared=st.session_state.get('rna_clone_prepared_insert_v131')
    prepared_check=st.session_state.get('rna_clone_prepared_check_v131')
    if not prepared or not prepared_check:return
    st.markdown('### 5. Prepared RNA cassette')
    st.caption(f'{cassette.name} · {len(prepared):,} bp · {digest_mode} restriction · '+', '.join(selected))
    st.code(prepared,language=None,wrap_lines=True)
    _fasta_download(prepared,cassette.name+'_prepared','rna_prepared_fasta')
    for error in prepared_check.errors:st.error(_restriction_message(error))
    for warning in prepared_check.warnings:st.warning(_restriction_message(warning))
    st.caption('Prepared recognition-site counts: '+', '.join(f'{enzyme}: {prepared_check.prepared_counts.get(enzyme,0)}' for enzyme in selected))
    if not prepared_check.valid:return
    st.markdown('### 6. Digest')
    if st.button('Digest vector and prepared RNA cassette',type='primary',key='rna_clone_digest_v131_button'):
        st.session_state['rna_clone_digest_v131']=digest_restriction_plan(vector_seq,prepared,left,right,digest_mode,circular,vector.features)
        for key in ('rna_clone_result_v131','rna_workflow_final_source','rna_workflow_rough_map'):st.session_state.pop(key,None)
    digest=st.session_state.get('rna_clone_digest_v131')
    if not digest:return
    if not digest.success:st.error(digest.message);return
    ids=[f['id'] for f in digest.vector_fragments]
    current=st.session_state.get('rna_clone_selected_vector_fragment_v131')
    if current not in ids:current=digest.recommended_fragment_id if digest.recommended_fragment_id in ids else ids[0]
    if st.session_state.get('rna_clone_fragment_select_v131') not in ids:st.session_state['rna_clone_fragment_select_v131']=current
    selected_fragment=st.selectbox('Vector fragment used for ligation',ids,key='rna_clone_fragment_select_v131')
    invalidate_changed(st.session_state,'rna_clone_fragment_signature',fingerprint(selected_fragment),
        exact=('rna_clone_result_v131','rna_workflow_final_source','rna_workflow_rough_map'))
    st.session_state['rna_clone_selected_vector_fragment_v131']=selected_fragment
    st.dataframe([{'Fragment':f['id'],'Length (bp)':f['length'],'Left end':f['start_enzyme'],'Right end':f['end_enzyme'],
        'Recommended':f['recommended']} for f in digest.vector_fragments],hide_index=True,width='stretch')
    st.iframe(restriction_digest_svg(digest,selected_fragment,'digest'),height=260)
    fragment=next(f for f in digest.vector_fragments if f['id']==selected_fragment)
    _fasta_download(fragment['sequence'],vector.name+'_digested_'+str(selected_fragment),'rna_digest_vector_fasta','Download vector-fragment FASTA')
    _fasta_download(digest.digested_insert,cassette.name+'_digested','rna_digest_insert_fasta','Download digested RNA-cassette FASTA')
    ok,messages=selected_fragment_ligation_check(digest,selected_fragment)
    for message in messages:st.error(_restriction_message(message))
    if not ok:return
    st.markdown('### 7. Ligation and clone')
    if st.button('Ligate and create final RNA construct',type='primary',key='rna_clone_ligate_v131'):
        _save_construct(ligate_selected_restriction_fragment(digest,selected_fragment),cassette)
    if getattr(st.session_state.get('rna_clone_result_v131'),'success',False):
        _render_ligation_output()
        st.button('Proceed to Final Construct Validation',key='rna_to_final',on_click=_open_rna_final)


def _render_ligation_output():
    result=st.session_state.get('rna_clone_result_v131')
    if not result or not result.success:return
    name=str((result.metadata or {}).get('goi_name') or 'RNA')+'_ligated_construct'
    st.caption(f'Ligated sequence · {len(result.sequence):,} bp. This intermediate product precedes manual validation.')
    _fasta_download(result.sequence,name,'rna_ligation_fasta')
    if (result.metadata or {}).get('topology')!='circular':return
    identity=fingerprint(result.sequence,result.features,name)
    if st.button('Generate rough circular construct TIFF (600 dpi)',key='rna_rough_generate'):
        art=final_map_artifacts(len(result.sequence),result.features,name,topology='circular',dpi=600)
        st.session_state['rna_workflow_rough_map']=(identity,art)
    saved=st.session_state.get('rna_workflow_rough_map')
    if saved and saved[0]==identity:
        st.image(saved[1]['preview_png'],caption='Rough ligation product; not the final edited map',width='stretch')
        st.download_button('Download rough circular construct TIFF',saved[1]['tiff'],file_name=safe_export_stem(name)+'.tiff',mime='image/tiff',key='rna_rough_tiff')


def _render_hidden_cloning_strategy(cassette: SequenceDocument) -> None:
    st.markdown("### 4. Cloning Strategy")
    vector = _render_rna_vector_input()
    if not isinstance(vector, SequenceDocument) or not vector.sequence:
        for key in RNA_CLONE_RESULTS: st.session_state.pop(key,None)
        return
    st.session_state["rna_clone_vector_v131"] = vector

    method = st.selectbox(
        "Cloning method",
        ("Restriction cloning", "Gibson Assembly", "Golden Gate", "Homology / recombination"),
        key="rna_clone_method_v131",
    )
    vector_seq = vector.sequence.replace("U", "T")
    insert = cassette.sequence.replace("U", "T")

    if method == "Restriction cloning":
        _render_restriction_cloning(vector, cassette)
        return

    if method == "Gibson Assembly":
        pos = st.number_input(
            "Vector insertion position (0-based)",
            min_value=0,
            max_value=max(0, len(vector_seq)),
            value=min(len(vector_seq), max(0, len(vector_seq) // 2)),
            step=1,
            key="rna_clone_gibson_pos_v131",
        )
        overlap = st.slider("Overlap length", 15, 60, 25, key="rna_clone_gibson_overlap_v131")
        _sync_clone(cassette,vector,method,int(pos),int(overlap))
        if st.button("Prepare Gibson assembly", type="primary", width="stretch", key="rna_clone_run_gibson_v131"):
            result, fp, rp = gibson_design(vector_seq, insert, int(pos), int(overlap), vector.features,circular=vector.topology=="circular")
            st.session_state["rna_clone_primers_v131"] = [
                {"Primer": "RNA cassette forward", "Sequence 5′→3′": fp},
                {"Primer": "RNA cassette reverse", "Sequence 5′→3′": rp},
            ]
            st.session_state['rna_clone_assembly_candidate']=result

    elif method == "Golden Gate":
        if vector.topology!="circular":
            st.warning("Golden Gate inverse-PCR preparation requires a circular vector.")
            for key in RNA_CLONE_RESULTS:st.session_state.pop(key,None)
            return
        pos = st.number_input(
            "Vector insertion position (0-based)",
            min_value=0,
            max_value=max(0, len(vector_seq)),
            value=min(len(vector_seq), max(0, len(vector_seq) // 2)),
            step=1,
            key="rna_clone_gg_pos_v131",
        )
        enzyme = st.selectbox("Type IIS enzyme", tuple(TYPE_IIS), key="rna_clone_gg_enzyme_v131")
        c1, c2 = st.columns(2)
        left_oh = c1.text_input("5′ overhang", value="AATG", max_chars=4, key="rna_clone_gg_left_v131").upper()
        right_oh = c2.text_input("3′ overhang", value="GCTT", max_chars=4, key="rna_clone_gg_right_v131").upper()
        _sync_clone(cassette,vector,method,int(pos),enzyme,left_oh,right_oh)
        st.caption("PCR preparation adds the displayed overhang bases outside the unchanged RNA cassette; internal sites must be absent.")
        if st.button("Prepare Golden Gate construct", type="primary", width="stretch", disabled=(len(left_oh) != 4 or len(right_oh) != 4), key="rna_clone_run_gg_v131"):
            result = golden_gate_design(vector_seq, insert, int(pos), left_oh, right_oh, vector.features,enzyme=enzyme)
            result.metadata = dict(result.metadata or {}, enzyme=enzyme)
            st.session_state["rna_clone_primers_v131"] = []
            st.session_state['rna_clone_assembly_candidate']=result

    else:
        pos = st.number_input(
            "Vector insertion position (0-based)",
            min_value=0,
            max_value=max(0, len(vector_seq)),
            value=min(len(vector_seq), max(0, len(vector_seq) // 2)),
            step=1,
            key="rna_clone_homology_pos_v131",
        )
        arm = st.slider("Homology-arm length", 20, 80, 40, key="rna_clone_homology_arm_v131")
        _sync_clone(cassette,vector,method,int(pos),int(arm))
        st.caption("This is plasmid overlap assembly. A genomic recombination design requires an explicit target locus and replacement interval.")
        if st.button("Prepare homology/recombination construct", type="primary", width="stretch", key="rna_clone_run_homology_v131"):
            result, fp, rp = homology_design(vector_seq, insert, int(pos), int(arm), vector.features,circular=vector.topology=="circular")
            st.session_state["rna_clone_primers_v131"] = [
                {"Primer": "RNA cassette forward", "Sequence 5′→3′": fp},
                {"Primer": "RNA cassette reverse", "Sequence 5′→3′": rp},
            ]
            st.session_state['rna_clone_assembly_candidate']=result


    candidate=st.session_state.get('rna_clone_assembly_candidate')
    if not candidate:return
    if not candidate.success:st.error(candidate.message);return
    metadata=candidate.metadata or {}
    payload=metadata.get('payload_preparation',{})
    prepared=payload.get('pcr_product') or metadata.get('insert_fragment')
    if prepared:
        st.markdown('### 5. Prepared RNA cassette')
        st.caption(f'{cassette.name} · {method} · {len(prepared):,} bp')
        st.code(prepared,language=None,wrap_lines=True)
        _fasta_download(prepared,cassette.name+'_prepared','rna_assembly_prepared_fasta')
    if payload.get('top_strand_fragment'):
        st.markdown('### 6. Digest')
        st.caption('Type IIS top-strand fragments calculated from the prepared products and cleavage geometry.')
        _fasta_download(payload['top_strand_fragment'],cassette.name+'_digested','rna_assembly_digest_fasta')
        backbone=metadata.get('vector_preparation',{}).get('top_strand_fragment')
        if backbone:_fasta_download(backbone,vector.name+'_digested','rna_assembly_vector_digest_fasta','Download vector-fragment FASTA')
    st.markdown('### 7. Ligation and clone')
    if st.button('Assemble and continue to Final Construct Validation',key='rna_assembly_ligate',type='primary'):
        _save_construct(candidate,cassette)
    if getattr(st.session_state.get('rna_clone_result_v131'),'success',False):
        _render_ligation_output()
        st.button('Proceed to Final Construct Validation',key='rna_to_final',on_click=_open_rna_final)


def _render_rna_cloning_inputs() -> None:
    title, reset = st.columns([4.5, 1.2], vertical_alignment="center")
    title.subheader("RNA Expression Cloning")
    reset.button(
        "Reset RNA workflow",
        width="stretch",
        key="rna_expression_reset_v130",
        on_click=_reset_rna_expression,
    )
    source_taxon=st.selectbox('RNA source taxon',RNA_SOURCE_TAXA,key='rna_expression_source_taxon')
    classes=rna_category_options(source_taxon)
    if st.session_state.get('rna_expression_class_v130') not in classes:
        st.session_state['rna_expression_class_v130']='Other ncRNA / uncertain'
    rna_class=st.selectbox('RNA category',classes,key='rna_expression_class_v130')
    subtypes=rna_subtype_options(source_taxon,rna_class)
    if st.session_state.get('rna_expression_subtype_v130') not in subtypes:st.session_state['rna_expression_subtype_v130']=subtypes[0]
    subtype=st.selectbox('RNA subtype',subtypes,key='rna_expression_subtype_v130')

    document = render_shared_sequence_input(
        key_prefix="rna_expression_input_v130",
        accepted_molecule=("DNA", "RNA"),
        default_category="insert",
        section_title="1. Gene / RNA sequence",
        rna_context=True,
    )
    invalidate_changed(st.session_state,'rna_input_signature',fingerprint(document),
        exact=('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS))
    if (
        not document
        or not document.is_valid
        or document.molecule_type not in {MoleculeType.DNA, MoleculeType.RNA}
    ):
        return

    st.markdown("### 2. Sequence orientation and RNA expression context")
    imported=evidence_input(document.sequence,document.molecule_type.value,"rna_evidence","Infernal",
        allow_template_download=False,persist_import=True)
    available_features=list(document.features)+evidence_rna_features(imported or {})
    candidates=[i for i,f in enumerate(available_features) if str(f.get('type','')).casefold() in RNA_FEATURE_TYPES]
    mode=st.selectbox('RNA sequence scope',('Whole record is my RNA insert','Extract an annotated RNA feature'),
                      index=1 if candidates else 0,key='rna_expression_scope')
    feature_index=None
    if mode.startswith('Extract'):
        if not candidates:
            st.info('Import a coordinate-assigned RNA annotation or choose the whole record explicitly.')
            for key in ('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS): st.session_state.pop(key,None)
            return
        feature_index=st.selectbox('RNA feature',candidates,
            format_func=lambda i:f"{available_features[i].get('label') or available_features[i].get('type')} · {int(available_features[i]['start'])+1}–{available_features[i]['end']}",key='rna_expression_feature')
    orientation = st.selectbox('How is the supplied sequence oriented?',RNA_INPUT_ORIENTATIONS,
        index=3 if feature_index is not None else 0,key='rna_expression_orientation_v130')
    flank5=flank3=0
    if feature_index is not None:
        c1,c2=st.columns(2)
        flank5=c1.number_input('5′ precursor flank (nt)',0,10000,0,key='rna_expression_flank5')
        flank3=c2.number_input('3′ precursor flank (nt)',0,10000,0,key='rna_expression_flank3')
    try:
        with guarded_operation('rna_analysis',document.length):
            resolved=resolve_rna_expression_sequence(document.sequence,molecule_type=document.molecule_type,
                orientation=orientation,features=available_features,feature_index=feature_index,
                selection_mode='feature' if feature_index is not None else 'whole_record',flank_5=int(flank5),flank_3=int(flank3))
    except ValueError as exc:
        for key in ('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS): st.session_state.pop(key,None)
        st.error(str(exc));return
    st.caption(resolved['basis'])
    if resolved['partial']: st.warning('Partial or fuzzy RNA boundaries are retained; mature-product identity needs review.')


    classified_document=deepcopy(document)
    classified_document.sequence=resolved['dna_insert']
    if feature_index is not None:classified_document.features=[available_features[feature_index]]
    classification=classify_rna_sequence(classified_document,domain=rna_source_domain(source_taxon))
    detected=classification.results['classification']
    st.caption(f"RNA evidence: {detected['rna_class']} · {detected['subtype']} · {detected['basis']}")
    suggested_class=detected['rna_class']
    if rna_class!=suggested_class or subtype!=detected['subtype']:
        st.caption('Selected RNA category is recorded separately from annotation/model evidence.')
    compartment=st.selectbox('Intended RNA compartment',('Native / unspecified','Cytosolic / nuclear','Mitochondrial','Other / unsupported'),key='rna_expression_compartment')
    # Resolve old names through the shared catalogue once, before widget creation.
    host_key='rna_expression_host_v130'
    old=st.session_state.get(host_key,'E. coli K-12')
    if old in {'Other prokaryotic host','Other eukaryotic host'}:
        st.session_state['rna_recipient_system']='prokaryotic' if old=='Other prokaryotic host' else 'eukaryotic'
        old=st.session_state[host_key]='Custom expression host'
    canonical=resolve_host(old)
    if canonical.get('status')=='resolved':st.session_state[host_key]=canonical['name']
    recipient=recipient_selector('rna_recipient',host_key=host_key,rna_context=True)
    domain=PROKARYOTIC_DOMAIN if recipient['system']=='prokaryotic' else EUKARYOTIC_DOMAIN
    host=recipient['name']
    objective = st.selectbox(
        "Experimental objective", RNA_OBJECTIVES, key="rna_expression_objective_v130"
    )
    optimization_mode = st.selectbox(
        "RNA expression optimization policy",
        RNA_OPTIMIZATION_MODES,
        key="rna_expression_optimization_v130",
    )

    plan_identity=fingerprint(document,resolved,domain,rna_class,subtype,host,objective,optimization_mode,source_taxon,compartment,imported,recipient)
    invalidate_changed(st.session_state,'rna_plan_signature',plan_identity,
        exact=('rna_expression_plan_v130','rna_expression_cassette_v130',*RNA_CLONE_RESULTS))
    if st.button(
        "Prepare RNA expression architecture",
        type="primary",
        width="stretch",
        key="rna_expression_plan_run_v130",
        disabled=recipient.get("status")!="resolved",
    ):
        try:
            plan = plan_rna_expression(
                RNAExpressionRequest(
                    domain=domain,
                    rna_class=rna_class,
                    subtype=subtype,
                    host=host,
                    objective=objective,
                    optimization_mode=optimization_mode,
                    source_taxon=source_taxon,compartment=compartment,recipient=recipient,
                )
            )
            plan.input_ids = [document.record_id]
            plan.settings.update(parent_fingerprint=plan_identity,classification=detected,manual_override=rna_class!=suggested_class or subtype!=detected["subtype"])
            st.session_state["rna_expression_plan_v130"] = plan
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))
    plan = st.session_state.get("rna_expression_plan_v130")
    if not isinstance(plan, ResultEnvelope):
        return

    st.markdown("### 3. RNA expression cassette preparation")
    components = list(plan.results.get("components", []))
    component_sequences: dict[str, str] = {}
    context_components = [item for item in components if item.get("role") != "rna_gene"]
    if context_components:
        st.markdown("#### RNA-specific processing/context sequences")
        for component in context_components:
            component_sequences[component["role"]] = _component_field(
                component, "rna_expression_component_v130"
            )

    st.markdown("#### RNA insert to clone")
    st.code(resolved["dna_insert"], language=None, wrap_lines=True)
    opt1, opt2 = st.columns(2)
    terminator_mode = opt1.selectbox(
        "Transcription terminator / 3′ boundary",
        (
            "Use vector termination architecture (recommended)",
            "Add native terminator / 3′ context to the RNA cassette",
            "Add custom transcription terminator to the RNA cassette",
        ),
        key="rna_expression_terminator_mode_v131",
    )
    stop_option=opt2.selectbox('Terminal stop codon',('Not applicable (noncoding RNA)',),
        key='rna_expression_stop_option_v131',help='A stop codon is not a transcription terminator. Translate a defined CDS in the CDS workflow.')
    if terminator_mode != "Use vector termination architecture (recommended)":
        component_sequences["terminator"] = st.text_area(
            "Terminator / 3′ boundary DNA",
            height=90,
            key="rna_expression_terminator_text_v131",
            placeholder="Paste the terminator or required 3′ boundary/context DNA...",
        )
        if component_sequences["terminator"].strip():
            try:
                terminator_sequence, terminator_record = parse_single_nucleotide_input(component_sequences["terminator"], name="RNA terminator")
                render_legacy_identity_summary(terminator_sequence,terminator_record,key_prefix="rna_terminator_metadata",editable_name=False, rna_context=True)
                component_sequences["terminator"] = terminator_sequence
            except ValueError as exc:
                st.error(str(exc))

    cassette_name = document.name
    cassette_identity=fingerprint(plan_identity,component_sequences,terminator_mode,stop_option,cassette_name)
    invalidate_changed(st.session_state,'rna_cassette_signature',cassette_identity,
        exact=('rna_expression_cassette_v130',*RNA_CLONE_RESULTS))
    if st.button(
        "Finalize RNA cassette",
        type="primary",
        width="stretch",
        key="rna_expression_cassette_build_v130",
    ):
        try:
            if terminator_mode != "Use vector termination architecture (recommended)" and not component_sequences.get("terminator", "").strip():
                raise ValueError("Supply the selected terminator/3′ context DNA before finalizing.")
            rna_gene_sequence = resolved["dna_insert"]
            cassette = assemble_rna_expression_cassette(
                name=cassette_name,
                rna_sequence=rna_gene_sequence,
                component_sequences=component_sequences,
                required_components=components,
            )
            annotated_source=deepcopy(document)
            annotated_source.features=available_features
            cassette=annotate_rna_cassette(cassette,annotated_source,resolved)
            if imported:cassette.annotations['source_model_evidence']=deepcopy(imported)
            cassette.annotations.update(
                {
                    "rna_input_orientation": orientation,
                    "parent_fingerprint":cassette_identity,"expression_settings":dict(plan.settings),
                    "polymerase":plan.results["polymerase"],"resolved_input":resolved,
                    "mature_rna":resolved["mature_rna"],
                    "primary_transcript_status":"UNVERIFIED until initiation/termination boundaries are defined",
                    "source_strand": resolved["source_strand"],
                    "intended_rna_transcript": resolved["rna_transcript"],
                    "vector_promoter_terminator_not_bundled": terminator_mode == "Use vector termination architecture (recommended)",
                    "terminator_source": terminator_mode,
                    "translation_stop_codon": stop_option,
                }
            )
            st.session_state["rna_expression_cassette_v130"] = cassette
            st.session_state.pop("rna_clone_result_v131", None)
            st.session_state.pop("rna_clone_digest_v131", None)
            st.session_state.pop("rna_clone_prepared_insert_v131", None)
            st.session_state.pop("rna_clone_prepared_check_v131", None)
        except Exception as exc:  # noqa: BLE001
            st.error(str(exc))

    cassette = st.session_state.get("rna_expression_cassette_v130")
    if not isinstance(cassette, SequenceDocument):
        return

    st.success(f"{cassette.name} cassette prepared: {cassette.length:,} bp. Continue below.")
    with st.expander('RNA sequence / structure screen',expanded=False):
        folding_controls(resolved['rna_transcript'],'rna_fold','Selected RNA precursor; primary transcript boundaries remain unverified')
    _render_hidden_cloning_strategy(cassette)
    with st.expander('RNA-expression evidence and limitations',expanded=False):
        for reference in plan.references:st.markdown(f'- [{reference.title}]({reference.url})')


def render_rna_expression_cloning_tool() -> None:
    # The public RNA route and the workbench share both stage implementations.
    if st.session_state.get('rna_workflow_stage')=='final':
        render_rna_final_construct_validation();return
    _restore_rna_controls()
    try:
        with st.container(key='rna_workflow'):_render_rna_cloning_inputs()
    finally:
        _remember_rna_controls()



def _load_another_rna_construct():
    for key in list(st.session_state):
        if key.startswith('review_'):del st.session_state[key]
    st.session_state.setdefault('construct_review_sessions',{}).pop('rna',None)
    st.session_state.pop('rna_workflow_review_source',None)
    st.session_state['rna_final_use_upload']=True


def render_rna_final_construct_validation() -> None:
    from final_review_tools import construct_from_record
    from cloneone.ui.final_construct_validation import (initialize_review_state,render_final_construct_validation,
        switch_review_context,remember_review_context)
    switch_review_context('rna')
    try:
        with st.container(key='rna_final_review'):
            st.subheader('Final Construct Validation')
            st.caption('RNA Expression Cloning')
            st.button('Back to RNA Expression Cloning',key='rna_final_back',on_click=_back_to_rna)
            st.button('Load another RNA construct',key='rna_final_new_input',on_click=_load_another_rna_construct)
            result=None if st.session_state.get('rna_final_use_upload') else st.session_state.get('rna_clone_result_v131')
            source=st.session_state.get('rna_workflow_final_source') if result else None
            previous=st.session_state.get('rna_workflow_review_source')
            # Migrate the old internal validation/final panels on their first handoff.
            if result and result.success and not (result.metadata or {}).get('rna_review_context'):
                cassette=st.session_state.get('rna_expression_cassette_v130')
                if cassette:_save_construct(result,cassette)
            if result and result.success and source != previous:
                result.metadata = dict(result.metadata or {})
                result.metadata['review_kind'] = 'rna'

                initialize_review_state(
                deepcopy(result),
                circular=(result.metadata or {}).get('topology') == 'circular'
                )
                st.session_state['review_construct_name_v2150'] = (
                str((result.metadata or {}).get('goi_name') or 'RNA') + '_construct'
                )
                st.session_state['rna_workflow_review_source'] = source
                st.session_state['review_final_enzymes'] = list(
                (result.metadata or {})
                .get('rna_review_context', {})
                .get('enzymes', [])
                )
            cr=st.session_state.get('review_construct_v29')
            if cr and previous and not source and (cr.metadata or {}).get('review_source')=='RNA Expression Cloning':
                st.warning('Upstream RNA inputs or cloning settings changed. Generate a new ligation product before exporting this workflow.')
                return
            if cr is None:
                uploaded=limited_file_uploader('Upload RNA construct',role='plasmid',slot='rna_final_upload',
                    type=SEQUENCE_UPLOAD_EXTENSIONS,key='rna_final_upload')
                text=st.text_area('Paste RNA construct DNA or FASTA',height=180,key='rna_final_paste')
                docs=[]
                try:
                    if uploaded is not None:docs=parse_uploaded_sequences(uploaded)
                    elif text.strip():docs=parse_pasted_sequences(text,name='RNA_construct')
                    if docs:
                        if len(docs)!=1 or docs[0].molecule_type is not MoleculeType.DNA:
                            raise ValueError('Supply exactly one DNA construct. RNA transcript letters do not define a vector.')
                        doc=render_input_identity(docs[0],key_prefix='rna_final_input')
                        render_input_summary(doc,rna_context=True)
                        if st.button('Load RNA construct for validation',key='rna_final_load'):
                            record=dict(name=doc.name,sequence=doc.sequence,features=doc.features,annotations=doc.annotations,
                                topology=doc.topology,description=doc.description,dbxrefs=doc.dbxrefs)
                            cr=construct_from_record(record)
                            cr.metadata['review_kind']='rna'
                            initialize_review_state(cr,circular=doc.topology=='circular')
                            st.session_state['review_construct_name_v2150']=doc.name
                            st.session_state.pop('rna_workflow_review_source',None)
                            st.rerun()
                except ValueError as exc:st.error(str(exc))
            else:
                st.text_input('Construct name',key='review_construct_name_v2150')
                render_final_construct_validation()
    finally:
        remember_review_context('rna')
