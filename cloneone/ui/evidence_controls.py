"""Evidence and bounded folding controls reused inside existing tool panels."""
import io
import json

from Bio import SeqIO

from cloneone.security import guarded_operation
from cloneone.services.analysis_identity import fingerprint, invalidate_changed
from cloneone.services.export_branding import branded_download_button
from cloneone.services.rna_folding import MAX_FOLD_NT, fold_rna
from cloneone.services.scientific_evidence import (
    evidence_template,
    hmmer_domtblout,
    infernal_tblout,
    interproscan_tsv,
    load_evidence,
    signalp_summary,
    trnascan_table,
)
from cloneone.ui.i18n import st
from cloneone.ui.upload_controls import limited_file_uploader


def evidence_input(sequence, molecule, prefix, default_method, *, allow_template_download=True, persist_import=False):
    with st.expander('Import model / database evidence',expanded=False):
        st.caption('Import a sequence-bound JSON result using the template. Method/version, database release and exact sequence identity are checked. No sequence is sent to an external service.')
        if st.checkbox('Prepare an evidence import template',key=prefix+'_prepare_template'):
            template=json.dumps(evidence_template(sequence,molecule,default_method),indent=2)
            if allow_template_download:
                branded_download_button(st,'Download evidence template',template,
                                    f'{prefix}_evidence_template.json','application/json',tool='Scientific evidence',key=prefix+'_template')
            else:st.code(template,language='json')
        formats=['CloneOne evidence JSON']
        if molecule=='protein': formats+=['SignalP 6 summary','InterProScan 5 TSV','HMMER 3 hmmscan domtblout','HMMER 3 hmmsearch domtblout']
        elif molecule=='DNA': formats+=['Infernal cmscan tblout','Infernal cmsearch tblout','tRNAscan-SE table']
        selected=st.selectbox('Evidence format',formats,key=prefix+'_format')
        native=selected!='CloneOne evidence JSON'
        def uploaded_bytes(label,slot,key,types,saved_key):
            options={'on_change':lambda:st.session_state.pop(saved_key,None)} if persist_import else {}
            upload=limited_file_uploader(label,role='insert',slot=slot,type=types,key=key,**options)
            if upload is not None:
                content=upload.getvalue()
                if persist_import:st.session_state[saved_key]=content
                return content
            return st.session_state.get(saved_key,b'') if persist_import else b''
        content=uploaded_bytes('Model output' if native else 'Evidence JSON',prefix+'_upload',prefix+'_file',
            ['txt','tsv','tblout','domtblout'] if native else ['json'],prefix+'_saved_output')
        params={};run_content=b''
        if native:
            params['sequence_id']=st.text_input('Sequence ID used in model output',key=prefix+'_sequence_id')
            params['version']=st.text_input('Actual model / program version',key=prefix+'_version')
            if selected!='SignalP 6 summary':
                params['database_release']=st.text_input('Actual database / model release',key=prefix+'_release')
            if selected=='SignalP 6 summary':
                params['organism_mode']=st.selectbox('SignalP organism mode',('other','eukarya'),key=prefix+'_mode')
            elif selected=='tRNAscan-SE table':
                params['taxonomic_mode']=st.selectbox('tRNAscan-SE mode',('bacterial','archaeal','eukaryotic','mitochondrial','general'),key=prefix+'_mode')
            elif selected.startswith('HMMER'):
                params['program']='hmmscan' if 'hmmscan' in selected else 'hmmsearch'
                params['database_name']=st.text_input('HMM database name',value='Pfam',key=prefix+'_database_name')
                params['independent_evalue']=st.number_input('Independent domain E-value review threshold',min_value=1e-20,max_value=1.0,value=1e-5,format='%.2e',key=prefix+'_evalue')
                st.caption('All reported regions are retained with their scores. This review threshold does not replace family-specific Pfam gathering cutoffs.')
            elif selected.startswith('Infernal'):
                params['program']='cmscan' if 'cmscan' in selected else 'cmsearch'
                params['family_classes_json']=st.text_area('Optional verified Rfam accession-to-class mapping (JSON)',value='{}',key=prefix+'_classes')
                st.caption('Only included hits with a supplied family classification become selectable RNA features. All imported hits remain visible.')
            if selected!='InterProScan 5 TSV':
                run_content=uploaded_bytes('Original FASTA used for this model run',prefix+'_original_upload',prefix+'_original',
                    ['fa','fasta','fna','faa'],prefix+'_saved_original')
                st.caption('The original sequence is compared exactly; a matching identifier alone is insufficient.')
        invalidate_changed(st.session_state,prefix+'_signature',fingerprint(sequence,molecule,content,selected,params,run_content),exact=(prefix+'_data',prefix+'_error'))
        if st.button('Import evidence',disabled=not content,key=prefix+'_import'):
            try:
                if not native: data=load_evidence(content,sequence,molecule)
                else:
                    if not params['sequence_id'] or not params['version'] or ('database_release' in params and not params['database_release']):
                        raise ValueError('Provide the exact sequence ID, program version and applicable database release.')
                    if selected!='InterProScan 5 TSV':
                        records=list(SeqIO.parse(io.StringIO(run_content.decode('utf-8-sig')),'fasta'))
                        matches=[r for r in records if r.id==params['sequence_id']]
                        if len(matches)!=1 or str(matches[0].seq).upper()!=sequence:
                            raise ValueError('Original model-input FASTA must contain one matching ID with this exact sequence.')
                    text=content.decode('utf-8-sig')
                    if selected=='InterProScan 5 TSV': data=interproscan_tsv(text,sequence,**params)
                    elif selected=='SignalP 6 summary': data=signalp_summary(text,sequence,run_sequence=str(matches[0].seq).upper(),**params)
                    elif selected=='tRNAscan-SE table': data=trnascan_table(text,sequence,**params)
                    elif selected.startswith('HMMER'): data=hmmer_domtblout(text,sequence,run_sequence=str(matches[0].seq).upper(),**params)
                    else:
                        mapping=json.loads(params.pop('family_classes_json'))
                        if not isinstance(mapping,dict): raise ValueError('Rfam class mapping must be a JSON object.')
                        data=infernal_tblout(text,sequence,family_classes=mapping,**params)
                st.session_state[prefix+'_data']=data
                st.session_state.pop(prefix+'_error',None)
            except (ValueError,TypeError,KeyError,UnicodeError,AttributeError) as exc:
                st.session_state.pop(prefix+'_data',None)
                st.session_state[prefix+'_error']=str(exc)
        if st.session_state.get(prefix+'_error'): st.error(st.session_state[prefix+'_error'])
        data=st.session_state.get(prefix+'_data')
        if data:
            st.caption(f"{data['method']} {data['method_version']} · {data['run_status']} · {len(data['hits'])} imported hits")
            if data['hits']: st.dataframe(data['hits'],hide_index=True,width='stretch')
        return data


def folding_controls(sequence,prefix,scope):
    with st.expander('Optional RNA secondary structure',expanded=False):
        st.caption(f'Local ViennaRNA; at most {MAX_FOLD_NT} nt and 20 seconds per selected window. Folding does not establish expression or functional assembly.')
        if not sequence: return {'status':'not_run'}
        a,b=st.columns(2)
        start=a.number_input('First RNA base (1-based)',1,len(sequence),1,key=prefix+'_start')
        end=b.number_input('Last RNA base (inclusive)',int(start),len(sequence),min(len(sequence),max(int(start),150)),key=prefix+'_end')
        temperature=st.number_input('Temperature (°C)',0.0,100.0,37.0,key=prefix+'_temperature')
        seq=sequence[int(start)-1:int(end)]
        invalidate_changed(st.session_state,prefix+'_signature',fingerprint(sequence,start,end,temperature,scope),exact=(prefix+'_result',))
        if st.button('Calculate RNA structure',key=prefix+'_run',disabled=len(seq)>MAX_FOLD_NT):
            with guarded_operation('rna_folding',len(seq)):
                st.session_state[prefix+'_result']=fold_rna(seq,temperature_c=temperature,scope=f'{scope}; bases {start}–{end}')
        result=st.session_state.get(prefix+'_result',{'status':'not_run'})
        st.caption('Run status: '+result['status'])
        if result.get('reason'): st.info(result['reason'])
        if result['status']=='completed':
            st.code(seq.replace('T','U')+'\n'+result['structure'],language=None)
            st.write(f"MFE: {result['mfe_kcal_mol']:.2f} kcal/mol · ensemble: {result['ensemble_kcal_mol']:.2f} kcal/mol")
            st.json({k:v for k,v in result.items() if k not in {'structure','centroid'}})
        return result
