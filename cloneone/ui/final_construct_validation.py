"""Final-review UI using the shared construct, CDS, restriction and map services."""
from copy import deepcopy
import hashlib
import json
import re

import pandas as pd
import streamlit.components.v1 as components
from Bio.Data import CodonTable

from cloneone.ui.i18n import st
from cloneone.services.cds_annotations import qualifier_values
from cloneone.services.feature_coordinates import RNA_FEATURE_TYPES
from cloneone.services.construct_validation import rna_review_details
from enzyme_data import ENZYMES
from final_review_tools import (
    FRAME_LABELS, apply_review_sequence, final_sequence_exports, goi_validation,
    merge_features, normalize_strict_dna, prepare_review_construct, review_identity,
    six_frame_translations,
)
from restriction_tools import recognition_hits
from visualization import final_map_artifacts, sequence_window_html, translation_review_html



def remember_review_context(kind):
    """Keep RNA/CDS reviews separate, including widget values hidden on another stage."""
    values={k:deepcopy(v) for k,v in st.session_state.items() if k.startswith('review_')
        and not ('upload_v29_' in k or k.startswith('review_final_goi_name_'))
        and (not isinstance(v,bool) or k.startswith('review_final_ack_') or k in {
            'review_translation_stale_v29','review_circular_v29','review_annotation_stale_v29','review_upload_open_v2123'})}
    st.session_state.setdefault('construct_review_sessions',{})[kind]=values


def switch_review_context(kind):
    cr=st.session_state.get('review_construct_v29')
    active=(cr.metadata or {}).get('review_kind','cds') if cr else st.session_state.get('construct_review_kind','cds')
    sessions=st.session_state.setdefault('construct_review_sessions',{})
    if active!=kind:
        remember_review_context(active)
        for key in list(st.session_state):
            if key.startswith('review_'):del st.session_state[key]
        st.session_state.update(deepcopy(sessions.get(kind,{})))
    elif cr and 'review_final_dna_editor' not in st.session_state:
        # Leaving a page discards native widgets, not the persisted review model.
        for key,value in sessions.get(kind,{}).items():st.session_state.setdefault(key,deepcopy(value))
        st.session_state.setdefault('review_final_dna_editor',_wrapped(cr.sequence))
    st.session_state['construct_review_kind']=kind


def _wrapped(sequence):
    return '\n'.join(sequence[i:i+60] for i in range(0,len(sequence),60))


def initialize_review_state(construct, *, circular=None):
    cr=prepare_review_construct(construct)
    for key in list(st.session_state):
        if key.startswith('review_final_'):del st.session_state[key]
    if circular is not None:cr.metadata['topology']='circular' if circular else 'linear'
    st.session_state['review_construct_v29']=cr
    st.session_state['review_original_v29']=deepcopy(cr)
    st.session_state['review_history_v29']=[]
    st.session_state['review_final_dna_editor']=_wrapped(cr.sequence)
    st.session_state['review_frame_v29']='+1'
    st.session_state['review_map_topology_v29']='Circular' if cr.metadata.get('topology')=='circular' else 'Linear'
    st.session_state['review_circular_v29']=cr.metadata.get('topology')=='circular'
    cds=[f for f in cr.features if f.get('cloneone_goi') or str(f.get('type','')).lower()=='cds']
    try:code=int((qualifier_values(cds[0],'transl_table') or [1])[0]) if cds else 1
    except (ValueError,TypeError):code=1
    st.session_state['review_final_genetic_code']=code if code in CodonTable.unambiguous_dna_by_id else 1
    refresh_translation()


def _invalidate():
    for key in list(st.session_state):
        if key.startswith(('review_final_map_', 'review_final_confirm_', 'review_final_ack_', 'suggested_cloning_primer_', 'confirmation_')):
            del st.session_state[key]
    st.session_state['review_translation_stale_v29']=True


def commit_dna_edit():
    cr=st.session_state['review_construct_v29']
    try:
        updated=apply_review_sequence(cr,st.session_state['review_final_dna_editor'])
    except ValueError as exc:
        st.session_state['review_final_editor_error']=str(exc);_invalidate();return
    st.session_state.pop('review_final_editor_error',None)
    if updated.sequence!=cr.sequence:
        history=st.session_state.get('review_history_v29',[])
        st.session_state['review_history_v29']=(history+[deepcopy(cr)])[-5:]
        st.session_state['review_construct_v29']=updated
        st.session_state['review_annotation_stale_v29']=any(f.get('review_status')=='sequence_changed' for f in updated.features) or bool(updated.metadata.get('review_unmapped_features'))
        _invalidate()


def refresh_translation():
    commit_dna_edit() if 'review_final_dna_editor' in st.session_state else None
    if st.session_state.get('review_final_editor_error'):return
    cr=st.session_state['review_construct_v29']
    code=st.session_state.get('review_final_genetic_code',1)
    if (cr.metadata or {}).get('review_kind')!='rna':
        st.session_state['review_six_frames_v29']=six_frame_translations(cr.sequence,code)
    st.session_state['review_translation_snapshot_v29']=cr.sequence
    st.session_state['review_final_translation_code']=code
    st.session_state['review_translation_stale_v29']=False


def _restore(original=False):
    history=st.session_state.get('review_history_v29',[])
    if not original and not history:return
    cr=deepcopy(st.session_state['review_original_v29']) if original else history.pop()
    st.session_state['review_construct_v29']=cr
    st.session_state['review_history_v29']=[] if original else history
    st.session_state['review_final_dna_editor']=_wrapped(cr.sequence)
    st.session_state.pop('review_final_editor_error',None)
    _invalidate()


def _topology_changed():
    cr=deepcopy(st.session_state['review_construct_v29'])
    cr.metadata['topology']=st.session_state['review_map_topology_v29'].lower()
    st.session_state['review_construct_v29']=cr
    st.session_state['review_circular_v29']=cr.metadata['topology']=='circular'
    for key in list(st.session_state):
        if key.startswith(('review_final_map_','review_final_confirm_')):del st.session_state[key]


def _feature_rows(features):
    rows=[]
    for f in features:
        parts=f.get('parts') or [f]
        location='; '.join(f"{p['start']+1}–{p['end']}" for p in parts) if f.get('review_status')!='unmapped' else 'Unmapped — review required'
        rows.append({'Name':f.get('label',''),'Type':f.get('type',''),'Coordinates (1-based)':location,
            'Strand':{1:'+',-1:'-'}.get(f.get('strand'),'Unknown'),
            'Status':f.get('review_status','mapped'),'Qualifiers':json.dumps(f.get('qualifiers') or {},ensure_ascii=False),
            'Review note':f.get('review_note','')})
    return rows


def _select_dna_region(start,end,token):
    """Native selection highlights the existing textarea without changing its value."""
    components.html('''<script>
    const doc=window.parent.document;
    const editor=doc.querySelector('.st-key-review_final_dna_editor textarea');
    const token='''+json.dumps(token)+''';
    if(editor && window.parent.__cloneoneReviewSelection!==token){
      const offsets=[];for(let i=0;i<editor.value.length;i++)if(!/\\s/.test(editor.value[i]))offsets.push(i);
      const start='''+str(int(start))+''',end='''+str(int(end))+''';
      if(offsets[start]!==undefined){
        editor.focus({preventScroll:true});editor.setSelectionRange(offsets[start],(offsets[end-1]??offsets[start])+1);
        const line=editor.value.slice(0,offsets[start]).split('\\n').length-1;
        editor.scrollTop=line*(parseFloat(window.parent.getComputedStyle(editor).lineHeight)||22);
      }
      window.parent.__cloneoneReviewSelection=token;
    }</script>''',height=0)


def render_final_construct_validation(*, continue_callback=None):
    st.markdown('<style>.st-key-review_final_dna_editor textarea{font-family:ui-monospace,monospace!important;font-size:14px!important;line-height:1.5!important;white-space:pre-wrap!important;overflow-wrap:anywhere!important}</style>',unsafe_allow_html=True)
    cr=st.session_state['review_construct_v29']
    if not (cr.metadata or {}).get('review_initialized'):initialize_review_state(cr,circular=st.session_state.get('review_circular_v29'))
    cr=st.session_state['review_construct_v29']
    rna=(cr.metadata or {}).get('review_kind')=='rna'
    candidates=[f for f in cr.features if (str(f.get('type','')).lower() in RNA_FEATURE_TYPES or f.get('feature_id')=='rna-cassette-rna_gene')] if rna else [f for f in cr.features if f.get('cloneone_goi') or str(f.get('type','')).lower()=='cds']
    by_id={f['review_id']:f for f in candidates}
    preferred=[f['review_id'] for f in candidates if f.get('cloneone_goi')]
    default=preferred[0] if len(preferred)==1 else (candidates[0]['review_id'] if len(candidates)==1 else None)
    if st.session_state.get('review_final_goi') not in by_id:
        st.session_state['review_final_goi']=default
    selected=st.selectbox('RNA annotation to validate' if rna else 'GOI annotation to validate',[None,*by_id],key='review_final_goi',
        format_func=lambda value:'No GOI selected' if value is None else str(by_id[value].get('label') or value))
    goi=by_id.get(selected)
    manual,annotations,map_tab=st.tabs(['Manual Annotation','Add Features','Final vector map and illustrate'])
    with manual:
        st.markdown('### Manual Annotation')
        frame='+1';code=st.session_state.get('review_final_genetic_code',1)
        if not rna:
            a,b=st.columns(2)
            frame=a.selectbox('Reading frame',FRAME_LABELS,key='review_frame_v29')
            code=b.selectbox('Translation genetic code',sorted(CodonTable.unambiguous_dna_by_id),key='review_final_genetic_code',on_change=_invalidate,
                format_func=lambda value:f"{value}: {CodonTable.unambiguous_dna_by_id[value].names[0]}")
        enzymes=st.multiselect('Restriction enzymes / sites',sorted(ENZYMES),key='review_final_enzymes')
        hits=[hit for enzyme in enzymes for hit in recognition_hits(cr.sequence,enzyme,cr.metadata.get('topology')=='circular')]
        if st.session_state.get('review_final_site') not in [None,*range(len(hits))]:st.session_state['review_final_site']=None
        hit_index=st.selectbox('Recognition site to highlight',[None,*range(len(hits))],key='review_final_site',
            format_func=lambda i:'Choose a site' if i is None else f"{hits[i]['enzyme']}: {hits[i]['start']+1}–{hits[i]['end']} ({'−' if hits[i]['strand']==-1 else '+'})")
        hit=hits[hit_index] if hit_index is not None else None
        left,right=st.columns(2)
        with left:
            st.markdown('**DNA sequence — editable**')
            st.text_area('Construct DNA (editable)',height=350,key='review_final_dna_editor',on_change=commit_dna_edit,
                help='Complete DNA; insert, delete or replace bases. Edits commit when you leave the field or use Ctrl/Cmd+Enter. Whitespace is ignored.')
            st.caption(f"Current construct: {len(cr.sequence):,} bp. Initial wrapping: 60 bases per line. No bases are changed by choosing a restriction site.")
            if st.session_state.get('review_final_editor_error'):st.error(st.session_state['review_final_editor_error'])
        with right:
            st.button('Update RNA validation' if rna else 'Update Translation',key='review_update_translation_v29',on_click=refresh_translation,type='primary')
            stale=bool(st.session_state.get('review_translation_stale_v29')) or st.session_state.get('review_translation_snapshot_v29')!=cr.sequence
            if stale:st.warning('DNA changed. Refresh RNA validation; previous RNA findings are hidden.' if rna else 'DNA or genetic code changed. Translation needs an update; the previous translation is hidden.')
            details=None
            if rna:
                identity=(review_identity(cr),selected)
                cached=st.session_state.get('review_final_rna_details')
                if not stale:
                    if not cached or cached[0]!=identity:
                        cached=(identity,rna_review_details(cr,goi));st.session_state['review_final_rna_details']=cached
                    details=cached[1]
                st.text_area('RNA region — current annotated strand (5′→3′)',
                    value=_wrapped(details['transcript']) if details else '',height=350,disabled=True)
                st.caption('RNA is extracted from current DNA and its mapped feature. Primary-transcript boundaries and mature processing remain separate checks.')
            else:
                peptide='' if stale else st.session_state['review_six_frames_v29'][frame]
                components.html(translation_review_html(peptide,len(cr.sequence),frame,cr.features,selected),height=365,scrolling=True)
        u1,u2=st.columns(2)
        u1.button('Undo last DNA edit',key='review_undo_v29',on_click=_restore,disabled=not st.session_state.get('review_history_v29'))
        u2.button('Reset DNA to loaded sequence',key='review_reset_sequence_v29',on_click=_restore,args=(True,))
        position=st.number_input('DNA context start (1-based)',1,len(cr.sequence),value=min(hit['start']+1 if hit else 1,len(cr.sequence)),key=f"review_final_position_{hit_index}_{len(cr.sequence)}")
        signals=[]
        for f in cr.features:
            if str(f.get('type','')).lower() in (RNA_FEATURE_TYPES if rna else {'cds','gene','orf'}) or f.get('review_id')==selected:
                for p in f.get('parts') or [f]:signals.append({'position':p['start']+1,'end':p['end'],'kind':'goi' if f.get('review_id')==selected else 'feature','label':f.get('label','feature')})
        if hit:
            signals.append({'position':hit['start']+1,'end':min(hit['end'],len(cr.sequence)),'kind':'restriction','label':hit['enzyme']})
            if hit['wraps_origin']:signals.append({'position':1,'end':hit['end']%len(cr.sequence),'kind':'restriction','label':hit['enzyme']})
            _select_dna_region(hit['start'],min(hit['end'],len(cr.sequence)),f"{hit['enzyme']}:{hit['start']}:{hit['end']}:{cr.metadata.get('review_revision',0)}")
            st.code(f"{hit['enzyme']} recognition: {hit['sequence']} at {hit['start']+1}–{hit['end']}"+(' (wraps origin)' if hit['wraps_origin'] else ''))
            for cut in hit['cuts']:
                st.caption(f"Cut boundaries: top after base {cut['top']}; bottom after base {cut['bottom']}. "+('Available in this sequence.' if cut['supported'] else 'Outside the linear sequence: cleavage cannot be established.'))
        st.caption('Highlighted DNA context: selected RNA blue; other RNA features green; selected recognition site orange.' if rna else 'Highlighted DNA context: GOI blue; other coding features green; selected recognition site orange.')
        components.html(sequence_window_html(cr.sequence,position-1,min(len(cr.sequence),position+359),signals),height=205,scrolling=True)
        if hit and hit['wraps_origin']:
            st.caption('Recognition sequence continues across the origin at base 1:')
            components.html(sequence_window_html(cr.sequence,0,min(len(cr.sequence),max(60,hit['end']%len(cr.sequence))),signals),height=85,scrolling=True)
        if rna and details:
            st.markdown('#### RNA construct checks')
            st.dataframe(pd.DataFrame(details['checks']),hide_index=True,width='stretch')
            st.markdown('#### Cloning junctions')
            st.dataframe(pd.DataFrame(details['junctions']),hide_index=True,width='stretch')
            if details['sites']:
                st.markdown('#### Selected cloning-site state')
                st.dataframe(pd.DataFrame(details['sites']),hide_index=True,width='stretch')
            with st.expander('RNA context, primers and evidence',expanded=False):
                for warning in details['warnings']:st.caption(warning)
                if details['primers']:st.dataframe(pd.DataFrame(details['primers']),hide_index=True,width='stretch')
        elif not rna and goi and not stale:
            check=goi_validation(cr,goi,frame,code)
            st.markdown('#### GOI and junction validation')
            if 'protein' not in check:st.warning(check.get('reason','GOI coordinates are unresolved.'))
            else:
                if check.get('reason'):st.warning(check['reason'])
                st.dataframe(pd.DataFrame([{'GOI':check['name'],'Coding start (1-based)':check['start_1b'],'Coding end (1-based)':check['end_1b'],
                    'Strand':check['strand'],'GOI frame':check['frame'],'Selected frame matches':check['selected_frame_matches'],
                    'CDS length divisible by 3':check['in_frame_length'],'Valid start':check['valid_start'],'Terminal stop':check['terminal_stop'],
                    'Internal stop residues':', '.join(map(str,check['internal_stops_1b'])) or 'None','CDS integrity':check['status']}]),hide_index=True,width='stretch')
                st.code(_wrapped(check['protein']),language=None)
                st.caption('Source protein comparison: '+check['translation_check'])
                st.caption(f"GOI CDS translation uses code {check['translation_table']} and codon_start {check['codon_start']}. The whole-vector view translates the selected frame; CDS initiation is interpreted separately.")
                if check['translation_table']!=code:st.warning('The GOI annotation specifies a different genetic code from the whole-vector view. Its annotated code was retained for the CDS check.')
                if check['joined']:st.info('Joined CDS: translation follows annotated parts. The displayed GOI frame describes its first coding base; a single genomic frame may not span all parts.')
                for junction in check['junctions']:
                    st.markdown('**'+junction['junction']+' junction — GOI phase**')
                    st.dataframe(pd.DataFrame(junction['codons']),hide_index=True,width='stretch')
                st.caption('A different whole-vector frame does not by itself mean the GOI CDS is broken. Net length and stop-codon checks cannot prove that every edited amino acid is intended.')
        elif not goi:st.info('RNA coordinates are missing or ambiguous. Add an explicit RNA feature in Add Features.' if rna else 'GOI identity/coordinates are missing or ambiguous. Select a known CDS or add an explicit feature in Add Features.')
    with annotations:
        st.markdown('### Add Features')
        st.caption('Coordinates, strand, type and qualifiers follow the current construct. Only the selected GOI name is editable in its table.')
        if goi:
            rows=_feature_rows([goi])
            if not rna:rows[0]['GOI frame']=goi_validation(cr,goi,frame,code).get('frame','Unresolved')
            columns=list(rows[0])
            edited=st.data_editor(pd.DataFrame(rows),disabled=[c for c in columns if c!='Name'],num_rows='fixed',hide_index=True,
                key=f"review_final_goi_name_{selected}_{review_identity(cr)[:12]}",width='stretch')
            name=str(edited.iloc[0]['Name']).strip()
            if name and name!=goi.get('label'):
                updated=deepcopy(cr)
                f=next(f for f in updated.features if f['review_id']==selected)
                f['label']=name;f.setdefault('qualifiers',{})['label']=[name]
                if str(f.get('type','')).lower() in {'cds','gene'}:f['qualifiers']['gene']=[name]
                updated.metadata['goi_name']=name;st.session_state['review_construct_v29']=updated;st.rerun()
        others=[f for f in cr.features if not goi or f['review_id']!=selected]
        if others:st.dataframe(pd.DataFrame(_feature_rows(others)),hide_index=True,width='stretch')
        unresolved=cr.metadata.get('review_unmapped_features',[])
        if unresolved:
            st.warning('Some annotations cannot be safely mapped. Their source metadata is retained below; they are excluded from map coordinates.')
            st.dataframe(pd.DataFrame(_feature_rows(unresolved)),hide_index=True,width='stretch')
        changed=[f for f in cr.features if f.get('review_status')=='sequence_changed' or f.get('review_qualifier_warning')]
        if changed:st.warning('DNA changed within an annotation. Coordinates were recalculated, but its biological meaning and any source translation require review.')
        if cr.metadata.get('cloning_metadata_warnings'):
            for warning in cr.metadata['cloning_metadata_warnings']:st.warning(warning)
        with st.expander('Add a missing feature',expanded=False):
            for key in ('review_ann_start_v29','review_ann_end_v29'):
                if key in st.session_state:
                    st.session_state[key]=min(max(1,int(st.session_state[key])),len(cr.sequence))
            with st.form('review_final_add_feature'):
                label=st.text_input('Feature / gene name',key='review_ann_label_v29')
                kind=st.selectbox('Feature type',(['ncRNA','rRNA','tRNA','misc_RNA','tmRNA'] if rna else ['CDS'])+['misc_feature','promoter','terminator','rep_origin','primer_bind','regulatory'],key='review_ann_type_v29')
                start=st.number_input('Start (1-based)',1,len(cr.sequence),value=1,key='review_ann_start_v29')
                end=st.number_input('End (inclusive)',1,len(cr.sequence),value=len(cr.sequence),key='review_ann_end_v29')
                strand=st.selectbox('Direction',[1,-1],format_func=lambda s:'Forward (+)' if s==1 else 'Reverse (−)',key='review_final_add_strand')
                if st.form_submit_button('Add feature'):
                    if not label.strip() or start>end:st.error('Supply a feature name and valid start/end coordinates.')
                    else:
                        updated=deepcopy(cr)
                        updated.features=merge_features(updated.features,[{'type':kind,'label':label.strip(),'start':start-1,'end':end,'strand':strand,
                            'parts':[{'start':start-1,'end':end,'strand':strand}],'qualifiers':{},'review_id':'manual_'+hashlib.sha256(f'{label}:{start}:{end}:{strand}:{review_identity(cr)}'.encode()).hexdigest()[:16]}])
                        st.session_state['review_construct_v29']=updated;st.rerun()
        with st.expander('Source metadata',expanded=False):
            st.json({k:v for k,v in cr.metadata.items() if k.startswith(('source_','goi_source','vector_source'))})
    with map_tab:
        st.markdown('### Final vector map and illustrate')
        topology=st.radio('Map topology',['Circular','Linear'],key='review_map_topology_v29',horizontal=True,on_change=_topology_changed).lower()
        dpi=600 if rna else st.selectbox('Illustration resolution (dpi)',[600,300],key='review_final_dpi')
        name=str(st.session_state.get('review_construct_name_v2150') or 'Final cloned construct')
        ready=not stale and not st.session_state.get('review_final_editor_error')
        signature=hashlib.sha256(f'{review_identity(cr)}:{name}:{topology}:{dpi}:{enzymes}:{selected}'.encode()).hexdigest()
        ack=st.checkbox('I have reviewed changed annotations and the RNA construct findings. Unmapped features will remain documented without assigned coordinates.' if rna else 'I have reviewed changed annotations and the reported GOI/frame findings. Unmapped features will remain documented without assigned coordinates.',
            key='review_final_ack_'+signature,disabled=not ready)
        if not ready:st.warning('Update RNA validation from the current edited DNA before generating or exporting the final construct.' if rna else 'Update Translation from the current edited DNA before generating or exporting the final construct.')
        if st.button('Generate final map',key='review_final_generate_map',disabled=not (ready and ack),type='primary'):
            try:
                sites=[{'enzyme':h['enzyme'],'recognition_start_0b':h['start'],'position_0b':c['top'],'cut_boundary':c['top']} for h in hits for c in h['cuts'] if c['supported']]
                art=final_map_artifacts(len(cr.sequence),cr.features,name,topology=topology,restriction_sites=sites,dpi=dpi)
                st.session_state['review_final_map_result']=(signature,art)
            except (ValueError,OSError) as exc:st.error(f'Could not render final map: {exc}')
        cached=st.session_state.get('review_final_map_result')
        art=cached[1] if cached and cached[0]==signature and ready and ack else None
        if art:st.image(art['preview_png'],caption=f'{name} · {len(cr.sequence):,} bp · {topology} · {dpi} dpi',width='stretch')
        st.markdown('## Final output files · Export Output')
        if ready and ack:
            outputs=final_sequence_exports(cr,name,topology,translation_sequence=st.session_state['review_translation_snapshot_v29'],acknowledge_review=True,genetic_code=code)
            filename=re.sub(r'[^\w.-]+','_',name) or 'final_construct'
            d1,d2,d3=st.columns(3)
            d1.download_button('Updated sequence (.fasta)',outputs['fasta'],file_name=filename+'.fasta',mime='text/plain',key='review_final_fasta_v29')
            d2.download_button('GenBank (.gb)',outputs['genbank'],file_name=filename+'.gb',mime='text/plain',key='review_final_gb_v29')
            d3.download_button('Illustration (.tiff)',art['tiff'] if art else b'',file_name=filename+'_'+topology+'.tiff',mime='image/tiff',disabled=art is None,key='review_final_tiff')
            if continue_callback:st.button('Continue → Suggested Cloning Primers',key='review_to_suggested_primers_v2150',on_click=continue_callback)
        st.caption('The preview is decoded from the downloadable TIFF. Only FASTA, GenBank and TIFF are exported here. Sequence review is not experimental validation.')
