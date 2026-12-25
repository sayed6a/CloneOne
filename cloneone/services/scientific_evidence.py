"""Strict, sequence-bound imports of externally generated scientific evidence.

Importing validates identity/schema, not the truth of a claimed model output.
No function contacts an external service or installs reference models.
"""
import hashlib
import json
import math
import re
from copy import deepcopy

from cloneone.services.analysis_identity import sequence_sha256

METHODS={'Infernal','tRNAscan-SE','RNA reference alignment','Transcript reference alignment',
         'SignalP','DeepTMHMM','Phobius','InterProScan','CDD','Pfam','UniProt','IUPred3',
         'NetSurfP','Protein-Sol','AGGRESCAN3D','AlphaFold','Experimental structure','HMMER',
         'NetSolP','SOLart','CamSol'}
STATUSES={'not_run','unavailable','failed','timed_out','completed'}


def evidence_template(sequence, molecule_type, method='SignalP'):
    return {'schema_version':1,'sequence_sha256':sequence_sha256(sequence),
            'molecule_type':molecule_type,'method':method,'method_version':'REQUIRED',
            'database':{'name':'none','release':'not applicable'},'run_status':'not_run',
            'coordinate_system':'zero-based-half-open','settings':{},'hits':[]}


def load_evidence(content, sequence, molecule_type):
    if isinstance(content,(str,bytes)) and len(content)>2_000_000:
        raise ValueError('Evidence import exceeds 2 MB.')
    data=json.loads(content) if isinstance(content,(str,bytes)) else deepcopy(content)
    if not isinstance(data,dict) or data.get('schema_version')!=1: raise ValueError('Unsupported evidence schema.')
    if data.get('sequence_sha256')!=sequence_sha256(sequence): raise ValueError('Evidence sequence SHA256 does not match this exact sequence.')
    if data.get('molecule_type')!=molecule_type: raise ValueError('Evidence molecule type does not match.')
    if data.get('method') not in METHODS: raise ValueError('Unsupported evidence method; use the documented method names.')
    rna_methods={'Infernal','tRNAscan-SE','RNA reference alignment','Transcript reference alignment'}
    if (molecule_type=='protein') == (data['method'] in rna_methods):
        raise ValueError('Evidence method does not support the selected molecule type.')
    if not data.get('method_version') or data.get('method_version')=='REQUIRED': raise ValueError('Provide the actual method version.')
    if data.get('run_status') not in STATUSES: raise ValueError('Invalid evidence run status.')
    if data.get('coordinate_system')!='zero-based-half-open': raise ValueError('Convert evidence coordinates to zero-based half-open intervals.')
    database=data.get('database') or {}
    if not database.get('name') or not database.get('release'): raise ValueError('Record database name and release, or explicit none/not applicable.')
    hits=data.get('hits',[])
    if not isinstance(hits,list) or len(hits)>10000: raise ValueError('Invalid or excessive evidence hit list.')
    if hits and data['run_status']!='completed': raise ValueError('Unrun/failed evidence cannot contain successful predictions.')
    for hit in hits:
        if not isinstance(hit,dict) or type(hit.get('start')) is not int or type(hit.get('end')) is not int: raise ValueError('Every hit needs integer start/end coordinates.')
        a,b=hit['start'],hit['end']
        if not 0<=a<b<=len(sequence): raise ValueError('Evidence hit is outside the supplied sequence.')
        if not hit.get('type') or not hit.get('label'): raise ValueError('Every hit needs a type and label.')
        if hit.get('strand',1) not in (-1,1): raise ValueError('Evidence strand must be +1 or -1.')
        if molecule_type=='protein' and hit.get('strand',1)!=1: raise ValueError('Protein evidence uses the supplied amino-acid orientation.')
        for key in ('score','evalue','coverage','threshold'):
            if key in hit and (isinstance(hit[key],bool) or not isinstance(hit[key],(int,float)) or not math.isfinite(hit[key])):
                raise ValueError(f'Invalid finite evidence {key}.')
        if 'coverage' in hit and not 0<=hit['coverage']<=1: raise ValueError('Coverage must be a fraction between 0 and 1.')
        hit['sequence']=sequence[a:b]
        hit['evidence_kind']='imported_model_result' if data['method'] not in {'UniProt','Experimental structure'} else 'imported_annotation'
        hit['method']=data['method'];hit['method_version']=data['method_version']
        hit['provenance_note']='User-imported result; sequence identity/schema verified; origin not independently authenticated.'
    data['hits']=hits
    return data


def evidence_rna_features(data):
    """Only threshold-qualified, explicitly classified RNA hits become selectable features."""
    output=[]
    if data.get('run_status')!='completed': return output
    for hit in data.get('hits',[]):
        if not hit.get('rna_class') or hit.get('included') is not True: continue
        output.append({'type':hit['rna_class'],'label':hit.get('subtype') or hit['label'],
                       'start':hit['start'],'end':hit['end'],'strand':hit.get('strand',1),
                       'qualifiers':{'evidence_method':[data['method']], 'evidence_version':[data['method_version']],
                                     'accession':[hit.get('accession','')], 'inference':['User-imported model/alignment result']},
                       'model_evidence':deepcopy(hit)})
    return output


def infernal_tblout(text, sequence, *, sequence_id, program, version, database_release, family_classes):
    """Infernal default tblout (not cmscan fmt 2); require sequence/family identity."""
    if program not in ('cmscan','cmsearch'): raise ValueError('Select cmscan or cmsearch default tblout.')
    data=evidence_template(sequence,'DNA','Infernal');data.update(method_version=version,run_status='completed')
    data['database']={'name':'Rfam','release':database_release};data['settings']={'program':program}
    for line in text.splitlines():
        if not line.strip() or line.startswith('#'): continue
        row=line.split(maxsplit=17)
        if len(row)<17: raise ValueError('Invalid default Infernal tblout row.')
        target,query=row[0],row[2]
        if (query if program=='cmscan' else target)!=sequence_id: continue
        family,accession=(target,row[1]) if program=='cmscan' else (query,row[3])
        a,b=int(row[7]),int(row[8]); classification=family_classes.get(accession,{})
        data['hits'].append({'start':min(a,b)-1,'end':max(a,b),'strand':1 if row[9]=='+' else -1,
            'type':'RNA family','label':family,'accession':accession,'score':float(row[14]),
            'evalue':float(row[15]),'included':row[16]=='!', 'truncation':row[10],**classification})
    return load_evidence(data,sequence,'DNA')


def interproscan_tsv(text, sequence, *, sequence_id, version, database_release):
    """InterProScan 5 protein TSV; MD5 and length bind hits to their input."""
    data=evidence_template(sequence,'protein','InterProScan')
    data.update(method_version=version,run_status='completed')
    data['database']={'name':'InterPro/member databases','release':database_release}
    data['settings']={'input_format':'InterProScan 5 TSV','score_scope':'Original member-method score; scales are not interchangeable.'}
    digest=hashlib.md5(sequence.encode('ascii'),usedforsecurity=False).hexdigest()
    matched=False
    for line in text.splitlines():
        if not line.strip() or line.startswith('#'): continue
        row=line.split('\t')
        if row[0]!=sequence_id: continue
        matched=True
        if len(row)<11: raise ValueError('InterProScan TSV requires at least 11 columns.')
        if row[1].lower()!=digest or int(row[2])!=len(sequence):
            raise ValueError('InterProScan MD5/length differs from this exact protein.')
        if row[9]!='T': raise ValueError('InterProScan match status is not T; import structured evidence with the actual run state.')
        hit={'start':int(row[6])-1,'end':int(row[7]),'type':'signature_match',
             'label':row[5] if row[5]!='-' else row[4],'accession':row[4],
             'member_method':row[3],'member_score_raw':row[8],'run_date':row[10],
             'interpro_accession':row[11] if len(row)>11 else '',
             'interpretation':'Imported signature match; domain/family/function scope is determined by the member database entry.'}
        data['hits'].append(hit)
    if not matched: raise ValueError('No matching InterProScan rows. TSV omits unmatched proteins; absence cannot establish that this protein was analyzed.')
    return load_evidence(data,sequence,'protein')


def signalp_summary(text, sequence, *, sequence_id, version, organism_mode, run_sequence):
    """SignalP 6 prediction_results.txt; require the original model-input sequence."""
    if run_sequence!=sequence: raise ValueError('SignalP original input does not match this exact protein.')
    if organism_mode not in ('other','eukarya'): raise ValueError('Record the actual SignalP organism mode (other/eukarya).')
    rows=[line.split('\t') for line in text.splitlines() if line.strip() and not line.startswith('#')]
    selected=[row for row in rows if row[0]==sequence_id]
    if len(selected)!=1: raise ValueError('SignalP summary must contain exactly one matching sequence ID.')
    row=selected[0]
    if len(row)<8: raise ValueError('Expected SignalP 6 tab-separated summary with ID, prediction and six type probabilities.')
    kinds=('OTHER','SP','LIPO','TAT','TATLIPO','PILIN')
    if row[1] not in kinds: raise ValueError('Unsupported SignalP prediction type.')
    probabilities=[float(v) for v in row[2:8]]
    if any(not math.isfinite(v) or not 0<=v<=1 for v in probabilities): raise ValueError('Invalid SignalP probabilities.')
    data=evidence_template(sequence,'protein','SignalP')
    data.update(method_version=version,run_status='completed')
    data['settings']={'organism':organism_mode,'prediction':row[1],
                      'type_probabilities':dict(zip(kinds,probabilities)),
                      'identity_basis':'Original run FASTA compared exactly; output origin is not independently authenticated.'}
    if row[1]!='OTHER':
        cleavage=re.search(r'CS pos:\s*(\d+)\s*-\s*(\d+)', '\t'.join(row[8:]),re.I)
        if not cleavage:
            raise ValueError('SignalP predicts a signal without a resolved cleavage boundary; use JSON evidence without inventing a mature region.')
        last,first=int(cleavage[1]),int(cleavage[2])
        if first!=last+1 or not 0<last<len(sequence): raise ValueError('SignalP cleavage coordinates are inconsistent with the protein.')
        data['hits']=[{'start':0,'end':last,'type':'signal_peptide','label':f'SignalP {row[1]} signal peptide',
                       'cleavage_after_residue_1b':last,'predicted_mature_start_1b':first,
                       'interpretation':f'Imported signal-peptide prediction; predicted cleavage after residue {last}. Confirm processing before selecting a mature product.'}]
    return load_evidence(data,sequence,'protein')


def hmmer_domtblout(text, sequence, *, sequence_id, program, version, database_release,
                   run_sequence, database_name='Pfam', independent_evalue=1e-5):
    """HMMER 3 domain table: hmmscan query vs hmmsearch target protein identity.

    Alignment coordinates refer to residues; envelope and HMM coordinates are
    retained separately. A reported row is not automatically a trusted Pfam hit.
    """
    if program not in {'hmmscan','hmmsearch'}: raise ValueError('Select hmmscan or hmmsearch.')
    if not str(version).startswith('3'): raise ValueError('This adapter supports HMMER 3 domain tables.')
    if run_sequence!=sequence: raise ValueError('HMMER original input does not match this exact protein.')
    if not math.isfinite(independent_evalue) or independent_evalue<=0:
        raise ValueError('Use a positive finite independent domain E-value threshold.')
    data=evidence_template(sequence,'protein','Pfam' if database_name=='Pfam' else 'HMMER')
    data.update(method_version=version,run_status='completed')
    data['database']={'name':database_name,'release':database_release}
    data['settings']={'program':program,'input_format':'HMMER 3 domtblout',
        'independent_domain_evalue_threshold':independent_evalue,
        'threshold_scope':'User review threshold, not a Pfam gathering cutoff or HMMER inclusion status.',
        'identity_basis':'Exact original FASTA plus identifier and reported length; output origin is not independently authenticated.'}
    matched=False
    for line in text.splitlines():
        if not line.strip(): continue
        if line.startswith('#'):
            declared=re.match(r'#\s*Program:\s*(\S+)',line)
            if declared and declared[1]!=program: raise ValueError('HMMER program header conflicts with the selected mode.')
            continue
        row=line.split(maxsplit=22)
        if len(row)<22: raise ValueError('HMMER domtblout requires at least 22 fields.')
        if row[3 if program=='hmmscan' else 0]!=sequence_id: continue
        matched=True
        protein_length=int(row[5 if program=='hmmscan' else 2])
        if protein_length!=len(sequence): raise ValueError('HMMER reported protein length differs from this input.')
        model,accession,model_len=(row[0],row[1],int(row[2])) if program=='hmmscan' else (row[3],row[4],int(row[5]))
        if database_name=='Pfam' and not re.fullmatch(r'PF\d{5}(?:\.\d+)?',accession):
            raise ValueError('The claimed Pfam hit lacks a Pfam accession. Record the actual HMM database name.')
        hmm_a,hmm_b=int(row[15]),int(row[16]);a,b=int(row[17]),int(row[18]);env_a,env_b=int(row[19]),int(row[20])
        ie,ce,score=float(row[12]),float(row[11]),float(row[13])
        if not all(math.isfinite(v) for v in (ie,ce,score)) or min(ie,ce)<0: raise ValueError('Invalid HMMER domain scores.')
        if not 1<=hmm_a<=hmm_b<=model_len or not 1<=env_a<=a<=b<=env_b<=len(sequence):
            raise ValueError('HMMER alignment, envelope or model coordinates are inconsistent.')
        passed=ie<=independent_evalue
        data['hits'].append({'start':a-1,'end':b,'type':'domain_match','label':model,'accession':accession,
            'score':score,'evalue':ie,'conditional_evalue':ce,'threshold':independent_evalue,
            'passes_review_threshold':passed,'hmm_coordinates_1b':[hmm_a,hmm_b],
            'hmm_coverage':(hmm_b-hmm_a+1)/model_len,'envelope_coordinates_0b':[env_a-1,env_b],
            'interpretation':('Meets' if passed else 'Does not meet')+' the selected independent E-value review threshold. Check the database entry and gathering cutoff before assigning function or deleting this domain.'})
    if not matched: raise ValueError('No matching HMMER rows. Domain tables omit unmatched proteins; absence cannot establish a completed negative result.')
    return load_evidence(data,sequence,'protein')


def trnascan_table(text, sequence, *, sequence_id, version, taxonomic_mode, database_release):
    data=evidence_template(sequence,'DNA','tRNAscan-SE');data.update(method_version=version,run_status='completed')
    data['database']={'name':'tRNAscan-SE models','release':database_release};data['settings']={'taxonomic_mode':taxonomic_mode}
    if taxonomic_mode not in ('bacterial','archaeal','eukaryotic','mitochondrial','general'): raise ValueError('Record a supported tRNAscan taxonomic mode.')
    for line in text.splitlines():
        row=line.split()
        if not row or row[0]!=sequence_id: continue
        if len(row)<9: raise ValueError('Invalid tRNAscan-SE table row.')
        a,b=int(row[2]),int(row[3]); note=' '.join(row[9:]); special=bool(note.strip())
        data['hits'].append({'start':min(a,b)-1,'end':max(a,b),'strand':1 if a<=b else -1,
            'type':'tRNA','label':f'tRNA {row[4]} {row[5]}','rna_class':'tRNA','subtype':'tRNA',
            'score':float(row[8]),'isotype':row[4],'anticodon':row[5],'introns_1b':[row[6],row[7]],
            'special_flags':note,'included':not special})
    return load_evidence(data,sequence,'DNA')
