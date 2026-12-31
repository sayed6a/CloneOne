"""Host comparison, exact sequence regions and linked DNA design panels."""
import html
import json
from copy import deepcopy

import pandas as pd
from Bio.Seq import Seq

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.security import guarded_operation
from cloneone.services.analysis_identity import fingerprint, invalidate_changed
from cloneone.services.cds_annotations import annotated_cds, translate_annotated_cds
from cloneone.services.construct_validation import annotated_genbank
from cloneone.services.export_branding import branded_download_button
from cloneone.services.expression_host_analysis import EXPRESSION_GOALS, HOST_CONTEXTS
from cloneone.services.protein_dna_design import (
    analyze_coding_dna,
    design_dna_from_protein,
    load_codon_frequencies,
)
from cloneone.services.sequence_io import (
    document_from_sequence,
    parse_single_nucleotide_input,
    sequence_metadata,
)
from cloneone.ui.evidence_controls import evidence_input, folding_controls
from cloneone.ui.i18n import st
from cloneone.ui.i18n import translate as translate_ui
from cloneone.ui.sequence_input import render_legacy_identity_summary, set_shared_input


def resolve_protein_input(document):
    if document is None or document.molecule_type is MoleculeType.PROTEIN: return document
    if document.molecule_type not in (MoleculeType.DNA,MoleculeType.RNA): return None
    st.caption('Nucleotide input: select the coding feature/interval explicitly. Protein motifs are evaluated after translation, while DNA motifs are evaluated on the matching CDS.')
    features=[f for f in document.features if str(f.get('type','')).casefold()=='cds']
    choices=['Whole record is a CDS']+[f"CDS {i+1}: {f.get('label') or f.get('type')}" for i,f in enumerate(features)]
    selected=st.selectbox('Coding sequence to translate',choices,index=1 if features else 0,key='protein_analysis_cds_selection')
    code=st.number_input('NCBI genetic code for unannotated CDS',1,33,1,key='protein_analysis_input_code')
    try:
        if selected==choices[0]:
            cds=document.sequence.replace('U','T')
            if len(cds)%3: raise ValueError('Whole-record CDS has incomplete codons; select a CDS annotation or a complete coding sequence.')
            candidate={'sequence':cds}
        else:
            candidate=annotated_cds(document.sequence,features[choices.index(selected)-1]);code=None
        protein,validation=translate_annotated_cds(candidate,genetic_code=code)
        st.caption(f"Translation table {validation['genetic_code']} · {validation['translation_check']}")
        if validation['pseudo']: st.warning('Imported annotation marks this CDS as a pseudogene; expression suitability is unverified.')
        if validation['partial']: st.warning('Partial CDS boundaries are retained; select a complete product before expression design.')
        return SequenceDocument(document.name+'_protein',protein,MoleculeType.PROTEIN,
             record_id=document.record_id+':'+fingerprint(candidate,code)[:12],
             source=SourceProvenance('protein_tab_cds_translation',metadata={'source_record_id':document.record_id}),
             annotations={'coding_dna':validation['coding_dna'],'genetic_code':validation['genetic_code'],
                          'display_identity':sequence_metadata(document),
                          'translation_validation':validation,'source_coordinates_0b':candidate.get('source_coordinates_0b',[])})
    except (ValueError,KeyError) as exc:
        st.error(str(exc));return None


def expression_settings(document, domain):
    if document is None: return {'goal':EXPRESSION_GOALS[0],'require_native_glycosylation':False,'coding_dna':'','genetic_code':1,'upstream_5':'','evidence':[]}
    goal=st.selectbox('Desired protein product / compartment',EXPRESSION_GOALS,key='protein_analysis_goal')
    glyco=st.checkbox('Native-like mammalian glycosylation is required for this product',key='protein_analysis_require_glyco')
    signature=fingerprint(document.record_id,document.sequence,document.annotations)
    if invalidate_changed(st.session_state,'protein_analysis_link_source',signature,
            exact=('protein_analysis_linked_cds','protein_analysis_link_code','protein_analysis_upstream')):
        st.session_state['protein_analysis_linked_cds']=document.annotations.get('coding_dna','')
        st.session_state['protein_analysis_link_code']=int(document.annotations.get('genetic_code',1))
    with st.expander('Linked coding DNA and transcript context',expanded=bool(document.annotations.get('coding_dna'))):
        dna=st.text_area('Matching CDS DNA (5′→3′ coding strand)',key='protein_analysis_linked_cds',height=120)
        code=st.number_input('NCBI genetic code of linked CDS',1,33,key='protein_analysis_link_code')
        upstream=st.text_area('5′ transcribed UTR / context before this CDS (optional)',key='protein_analysis_upstream',height=90)
        for label, value in [('cds', dna), ('upstream', upstream)]:
            if not value.strip():
                continue
            try:
                parsed, metadata = parse_single_nucleotide_input(value, name=document.name + '_' + label)
                metadata = render_legacy_identity_summary(parsed, metadata, key_prefix='protein_link_' + label)
                st.session_state['protein_link_' + label + '_metadata'] = metadata
                if label == 'cds': dna = parsed
                else: upstream = parsed
            except ValueError as exc:
                st.error(str(exc))
        st.caption('Only an exact translation match is accepted. Without the original CDS, original DNA regulatory motifs cannot be assessed; a new synonymous design can still be generated.')
    imported=evidence_input(document.sequence.removesuffix('*'),'protein','protein_analysis_evidence','SignalP')
    packages=[imported] if imported else []
    if st.checkbox('Combine with another model / database result',key='protein_analysis_add_evidence'):
        additional=evidence_input(document.sequence.removesuffix('*'),'protein','protein_analysis_additional_evidence','InterProScan')
        if additional: packages.append(additional)
    return {'goal':goal,'require_native_glycosylation':glyco,'coding_dna':dna,'genetic_code':int(code),
            'upstream_5':upstream,'evidence':packages}


def _handoff_dna(result,name):
    doc=document_from_sequence(result['sequence'],name=name+'_designed_CDS',molecule_type=MoleculeType.DNA,source_method='Protein region DNA design')
    doc.features=deepcopy(result['features']);doc.annotations={'protein_design':deepcopy(result),
        'expression_host':result['host'],'genetic_code':result['genetic_code'],
        'parent_analysis_fingerprint':result['parent_analysis_fingerprint']}
    if result.get('input_identity'):
        doc.annotations['display_identity']=dict(deepcopy(result['input_identity']),display_name=doc.name)
    set_shared_input([doc],source_label='Protein analysis → new DNA design')
    st.session_state['insert_sequence_input']=result['sequence']
    st.session_state['expression_insert_for_cloning']=result['sequence']
    st.session_state['insert_name_v293']=name+'_designed_CDS'
    st.session_state['insert_source_record_v293']={'name':doc.name,'sequence':doc.sequence,'features':doc.features,
        'annotations':deepcopy(doc.annotations),'format':'CloneOne protein-directed DNA design','topology':'linear'}
    host_aliases={'E. coli cytoplasm':'E. coli BL21(DE3)','E. coli periplasm':'E. coli BL21(DE3)',
                  'S. cerevisiae':'Saccharomyces cerevisiae','Komagataella/Pichia':'Komagataella phaffii',
                  'Sf9/Sf21':'Sf9 / Sf21','HEK293/HEK293T':'HEK293'}
    from cloneone.services.expression_hosts import HOST_CATALOG
    linked_host=host_aliases.get(result['host'],result['host'])
    if linked_host in HOST_CATALOG:
        st.session_state['expr_host_v22']=linked_host
        st.session_state['expr_recipient_system']=HOST_CATALOG[linked_host]['system']
    elif result.get('recipient',{}).get('status')=='resolved':
        recipient=deepcopy(result['recipient'])
        species=recipient.get('taxonomy',{}).get('scientific_name',recipient.get('organism',''))
        st.session_state['expr_host_v22']='Custom expression host'
        st.session_state['expr_recipient_system']=recipient['system']
        st.session_state['expr_recipient_custom_name']=recipient['name']
        st.session_state['expr_recipient_custom_species']=species
        st.session_state['expr_recipient_validated_custom']={
            'signature':fingerprint(recipient['name'],species,recipient['system']),'result':recipient}
    st.session_state['cloneone_surface_v2137']='tools'
    st.session_state['cloneone_tools_workspace_v2150']='cloning'
    st.session_state['workflow_tabs']='GOI Cloning Tool'


def render_expression_results(profile, document):
    if profile.get('recipient_analysis'):
        st.markdown('#### Findings for the selected expression host')
        st.write(profile['recipient']['name'])
        for row in profile['recipient_analysis']:
            st.write('• '+translate_ui(row['Finding'])+' '+translate_ui(row['Action']))
    st.markdown('#### Exact protein regions and targeting candidates')
    if profile.get('model_run_summary'):
        st.dataframe(profile['model_run_summary'],hide_index=True,width='stretch')
    regions=profile['regions']
    if regions:
        st.dataframe(pd.DataFrame(regions).drop(columns=['start','end']),hide_index=True,width='stretch')
        labels=[f"{i+1}. {r['Feature']} · {r['Start (aa, 1-based)']}–{r['End (aa, inclusive)']}" for i,r in enumerate(regions)]
        chosen=st.selectbox('Inspect motif / sequence region',range(len(regions)),format_func=lambda i:labels[i],key='protein_analysis_region_view')
        hit=regions[chosen];seq=profile['sequence'];a,b=hit['start'],hit['end']
        start,end=max(0,a-25),min(len(seq),b+25)
        rendered=html.escape(seq[start:a])+'<mark>'+html.escape(seq[a:b])+'</mark>'+html.escape(seq[b:end])
        st.markdown(f'<div style="font-family:monospace;overflow-wrap:anywhere">{start+1} {rendered} {end}</div>',unsafe_allow_html=True)
        st.code(seq[a:b],language=None)
    else: st.info('No region was flagged by the enabled screens. This is not a negative result from a comprehensive motif/topology model.')
    st.dataframe(pd.DataFrame(profile['localization_candidates']),hide_index=True,width='stretch')
    if profile['hydropathy']:
        st.line_chart(pd.DataFrame(profile['hydropathy']).set_index('Residue'))
    st.markdown('#### Expression hosts to evaluate')
    st.write('Initial candidates for this objective: '+', '.join(profile['suggested_hosts']))
    st.caption('Rule-based priorities for an expression screen; no probability or guaranteed best host is inferred.')
    st.dataframe(pd.DataFrame(profile['host_comparison']).drop(columns=['priority','rule_ids']),hide_index=True,width='stretch')
    st.markdown('#### Folding and solubility risks')
    st.write(profile['folding_assessment']['interpretation'])
    st.dataframe(pd.DataFrame(profile.get('liabilities',[])),hide_index=True,width='stretch')
    st.caption('Tertiary structure: '+profile['folding_assessment']['tertiary_structure_status'])
    st.markdown('#### DNA-level expression analysis')
    dna=profile.get('dna_analysis')
    if dna:
        st.caption(f"Translation match: {dna['translation_match']} · table {dna['genetic_code']} · GC {dna['gc_percent']:.1f}%")
        if dna['findings']: st.dataframe(pd.DataFrame(dna['findings']),hide_index=True,width='stretch')
        else: st.info('No DNA risk motif was flagged in the enabled screens.')
        if dna['protein_regions_with_dna']:
            st.dataframe(pd.DataFrame(dna['protein_regions_with_dna']).drop(columns=['start','end']),hide_index=True,width='stretch')
        st.line_chart(pd.DataFrame(dna['gc_windows']).set_index('Start (nt, 1-based)')[['GC %']])
        dna['rna_structure']=folding_controls(dna['five_prime_transcript'],'protein_dna_fold',dna['five_prime_scope'])
    else: st.info('Original DNA analysis not run: provide the matching CDS. The protein and a newly designed CDS can still be assessed.')
    with st.expander('New DNA sequence design from this protein',expanded=False):
        st.caption('Select the complete protein or explicit residue boundaries. Signal peptides and functional motifs are never removed automatically.')
        c1,c2=st.columns(2)
        start=c1.number_input('First protein residue (1-based)',1,len(profile['sequence']),1,key='protein_design_start')
        end=c2.number_input('Last protein residue (inclusive)',int(start),len(profile['sequence']),len(profile['sequence']),key='protein_design_end')
        st.code(profile['sequence'][int(start)-1:int(end)],language=None)
        cuts=[r for r in profile['regions'] if str(r.get('Evidence','')).startswith('Imported ')
              and (r['start']<int(start)-1<r['end'] or r['start']<int(end)<r['end'])]
        if cuts:
            st.warning('The selected boundary cuts through imported model region(s). Check the complete domain/topology evidence before using this fragment: '+', '.join(r['Feature'] for r in cuts))
        design_host=profile.get('recipient',{}).get('name') or profile['suggested_hosts'][0]
        st.caption('DNA design recipient: '+design_host)
        code=st.number_input('NCBI genetic code for new DNA',1,33,profile.get('recipient',{}).get('genetic_code',11 if design_host.startswith(('E. coli','Bacillus')) else 1),key='protein_design_code')
        initial=st.checkbox('Add an initiator methionine if this selected region does not begin with M',key='protein_design_initial_m')
        stop=st.checkbox('Include a terminal translation stop',value=True,key='protein_design_stop')
        from cloneone.legacy.enzyme_data import ENZYMES
        enzymes=st.multiselect('Restriction sites to avoid in new DNA',list(ENZYMES),default=['BsaI','BsmBI'],key='protein_design_enzymes')
        gc=st.slider('Target overall / local GC interval (%)',0,100,(35,65),key='protein_design_gc')
        frequency_json=st.text_area('Host codon-frequency JSON (optional; documented in update notes)',height=90,key='protein_design_frequencies')
        identity=fingerprint(profile['analysis_fingerprint'],start,end,design_host,code,initial,stop,enzymes,gc,frequency_json)
        invalidate_changed(st.session_state,'protein_design_signature',identity,exact=('protein_design_result',))
        if st.button('Design and verify new coding DNA',key='protein_design_run',type='primary'):
            try:
                frequencies=load_codon_frequencies(frequency_json,int(code)) if frequency_json.strip() else None
                with guarded_operation('protein_dna_design',int(end)-int(start)+1):
                    result=design_dna_from_protein(profile['sequence'],host=design_host,genetic_code=int(code),start_aa=int(start),end_aa=int(end),
                        add_initiator_m=initial,add_stop=stop,frequencies=frequencies,avoid_sites=enzymes,target_gc=gc,
                        recipient_context=profile.get('recipient') or None)
                result['parent_analysis_fingerprint']=profile['analysis_fingerprint']
                result['recipient']=deepcopy(profile.get('recipient',{}))
                result['input_name']=document.name
                result['input_identity']=deepcopy(document.annotations.get('display_identity',{}))
                result['protein_evidence']=deepcopy(profile.get('imported_evidence',[]))
                result['source_region_evidence']=[deepcopy(r) for r in profile['regions']
                    if r['start']<int(end) and r['end']>int(start)-1]
                result['source_region_evidence_scope']='Coordinates refer to the analyzed source protein; sequence changes require new model runs.'
                result['result_fingerprint']=fingerprint(result)
                design_domain=profile.get('recipient',{}).get('system','prokaryotic' if design_host.startswith(('E. coli','Bacillus')) else 'eukaryotic')
                result['dna_analysis']=analyze_coding_dna(result['protein'],result['sequence'],genetic_code=int(code),domain=design_domain,enzyme_names=enzymes)
                st.session_state['protein_design_result']=result
            except (ValueError,KeyError,TypeError) as exc: st.error(str(exc))
        result=st.session_state.get('protein_design_result')
        if result:
            st.write('Translation preserved · '+result['constraint_status'])
            for reason in result['unresolved_constraints']: st.warning(reason)
            st.code(result['sequence'],language=None,wrap_lines=True)
            st.caption(result['codon_basis'])
            if result.get('codon_basis_detail'): st.caption(result['codon_basis_detail'])
            if result['dna_analysis']['findings']: st.dataframe(result['dna_analysis']['findings'],hide_index=True,width='stretch')
            for label,data,extension,mime in [('Download designed CDS FASTA',f">{document.name}_designed_CDS\n{result['sequence']}\n",'fasta','text/plain'),
                ('Download annotated designed CDS',annotated_genbank(document.name+'_designed_CDS',result['sequence'],result['features'],topology='linear',provenance={'result_fingerprint':result['result_fingerprint']}),'gb','text/plain'),
                ('Download DNA design evidence',json.dumps(result,indent=2),'json','application/json')]:
                branded_download_button(st,label,data,f'{document.name}_designed_CDS.{extension}',mime,tool='Protein Sequence Analysis',key='protein_design_download_'+extension)
            st.button('Use designed DNA in GOI Cloning Tool',key='protein_design_handoff',on_click=_handoff_dna,args=(result,document.name))
    export_rows=[]
    for section,key in [('Protein region','regions'),('Host comparison','host_comparison'),('Localization','localization_candidates')]:
        export_rows.extend(dict(Section=section,**row) for row in profile.get(key,[]))
    if dna: export_rows.extend(dict(Section='DNA region',**row) for row in dna.get('protein_regions_with_dna',[]))
    branded_download_button(st,'Download expression regions and hosts as CSV',pd.DataFrame(export_rows).to_csv(index=False),
                            f'{document.name}_expression_regions.csv','text/csv',tool='Protein Sequence Analysis',key='protein_expression_csv')
    branded_download_button(st,'Download complete expression analysis as JSON',json.dumps(profile,indent=2),f'{document.name}_expression_analysis.json',
                            'application/json',tool='Protein Sequence Analysis',key='protein_expression_json')
