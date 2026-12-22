"""Linked CDS risk analysis and explicit protein-region-to-DNA design."""
import json
import math
import re
from collections import Counter

from Bio.Data import CodonTable
from Bio.Seq import Seq

from cloneone.legacy.restriction_tools import recognition_hits
from cloneone.services.analysis_identity import fingerprint, sequence_sha256


def validate_linked_cds(protein, dna, genetic_code=1):
    protein=''.join(protein.split()).upper().removesuffix('*')
    dna=''.join(dna.split()).upper().replace('U','T')
    if not dna or set(dna)-set('ACGT') or len(dna)%3:
        raise ValueError('Linked coding DNA must contain complete, unambiguous codons in transcript orientation.')
    table=CodonTable.unambiguous_dna_by_id[int(genetic_code)]
    translated=str(Seq(dna).translate(table=int(genetic_code)))
    if dna[:3] in table.start_codons and protein.startswith('M'):
        translated='M'+translated[1:]
    if '*' in translated.removesuffix('*'): raise ValueError('Linked CDS has an internal stop under the selected genetic code.')
    if translated.removesuffix('*')!=protein: raise ValueError('Linked CDS translation does not match this exact protein under the selected genetic code.')
    return dna


def analyze_coding_dna(protein, dna, *, genetic_code=1, domain='eukaryotic', upstream_5='', regions=(), enzyme_names=('BsaI','BsmBI')):
    dna=validate_linked_cds(protein,dna,genetic_code)
    upstream=''.join(upstream_5.split()).upper().replace('U','T')
    if set(upstream)-set('ACGT'): raise ValueError('The supplied 5′ transcript context must contain A/C/G/T/U only.')
    if len(upstream)>2000: raise ValueError('Use at most 2,000 nt of explicit 5′ transcript context.')
    findings=[]
    def add(label,a,b,reason,scope='CDS'):
        findings.append({'Feature':label,'Start (nt, 1-based)':a+1,'End (nt, inclusive)':b,'Sequence':dna[a:b],
                         'Scope':scope,'Interpretation':reason})
    for match in re.finditer(r'A{6,}|C{6,}|G{6,}|T{6,}',dna):
        add('Homopolymer',match.start(),match.end(),'Sequence handling/slippage risk screen; context determines impact.')
    for match in re.finditer(r'((?:[ACGT]{2,6}))\1{3,}',dna):
        add('Short tandem repeat',match.start(),match.end(),'Repeated sequence may affect stability/assembly; inspect actual copy context.')
    if domain=='eukaryotic':
        for label,pattern,note in [('Polyadenylation signal-like hexamer',r'AATAAA|ATTAAA','Short Pol-II regulatory candidate; hexamer alone does not prove cleavage/polyadenylation.'),
                                   ('Splice donor-like motif',r'[CA]AGGT[AG]AGT','Context-dependent candidate; full transcript and splice evidence are required.'),
                                   ('Pyrimidine/acceptor-like context',r'[CT]{6,12}[ACGT]{0,8}CAG','Context-dependent candidate; sequence alone does not establish a cryptic exon.')]:
            for match in re.finditer('(?=('+pattern+'))',dna):
                add(label,match.start(),match.start()+len(match[1]),note)
    else:
        for match in re.finditer('(?=(AGGAGG))',dna):
            following=dna[match.start()+6:match.start()+21]
            if 'ATG' in following or 'GTG' in following:
                add('Internal RBS/start-like context',match.start(),min(len(dna),match.start()+21),'Bacterial sequence-context candidate; does not establish an internal translation start.')
    for name in enzyme_names:
        for hit in recognition_hits(dna,name):
            add(name+' recognition site',hit['start'],hit['end'],f"Strand {hit['strand']:+d}; recognition is separate from cleavage geometry.")
    windows=[];width=min(60,len(dna));prefix=[0]
    for base in dna: prefix.append(prefix[-1]+(base in 'GC'))
    for start in range(0,len(dna)-width+1,max(1,width//3)):
        gc=100*(prefix[start+width]-prefix[start])/width
        windows.append({'Start (nt, 1-based)':start+1,'End (nt)':start+width,'GC %':round(gc,2)})
        if gc<25 or gc>75: add('Extreme local GC',start,start+width,'60-nt (or shorter complete CDS) window outside 25–75%; a screening threshold, not an expression optimum.')
    mapped=[]
    for region in regions:
        a,b=int(region['start'])*3,int(region['end'])*3
        mapped.append(dict(region,**{'CDS start (nt, 1-based)':a+1,'CDS end (nt, inclusive)':b,'Coding DNA':dna[a:b]}))
    five=upstream+dna[:min(150,len(dna))]
    return {'status':'completed','translation_match':'PASS','genetic_code':int(genetic_code),'sequence':dna,
            'sequence_sha256':sequence_sha256(dna),'gc_percent':100*(dna.count('G')+dna.count('C'))/len(dna),
            'findings':findings,'gc_windows':windows,'protein_regions_with_dna':mapped,
            'five_prime_transcript':five.replace('T','U'),'five_prime_scope':f'Supplied {len(upstream)}-nt 5′ UTR/context + first {min(150,len(dna))} CDS nt',
            'rna_structure':{'status':'not_run'},'coverage_note':'Protein motifs are screened on the translated CDS; DNA regulatory screens are host/context dependent and not exhaustive.'}


def load_codon_frequencies(content, genetic_code=1):
    """Documented JSON frequencies/counts; require full sense-codon support."""
    data=json.loads(content) if isinstance(content,(str,bytes)) else content
    required=('host','source','release','genetic_code','frequencies')
    if any(k not in data or data[k] in (None,'') for k in required): raise ValueError('Codon table needs host, source, release, genetic_code and frequencies.')
    if int(data['genetic_code'])!=int(genetic_code): raise ValueError('Codon table genetic code differs from the selected code.')
    freq={str(k).upper().replace('U','T'):v for k,v in data['frequencies'].items()}
    sense=CodonTable.unambiguous_dna_by_id[int(genetic_code)].forward_table
    if set(sense)-set(freq): raise ValueError('Frequency table must include all sense codons, including explicit zero values.')
    if any(c not in set(sense)|set(CodonTable.unambiguous_dna_by_id[int(genetic_code)].stop_codons) for c in freq): raise ValueError('Invalid codon in frequency table.')
    if any(isinstance(v,bool) or not isinstance(v,(float,int)) or not math.isfinite(v) or v<0 for v in freq.values()): raise ValueError('Codon frequencies must be finite nonnegative numbers.')
    for aa in set(sense.values()):
        if sum(freq[c] for c in sense if sense[c]==aa)<=0: raise ValueError(f'Codon frequencies for {aa} sum to zero.')
    return dict(data,frequencies=freq,validation='Schema/completeness checked; supplied source is recorded, not independently authenticated.')


def design_dna_from_protein(protein, *, host, genetic_code=1, start_aa=1, end_aa=None,
                            add_initiator_m=False, add_stop=True, frequencies=None,
                            avoid_sites=('BsaI','BsmBI'), target_gc=(35,65), max_beam=8,
                            template_dna=None, recipient_context=None, allow_code_override=False):
    protein=''.join(protein.split()).upper().removesuffix('*');end_aa=len(protein) if end_aa is None else int(end_aa)
    if not 1<=int(start_aa)<=end_aa<=len(protein): raise ValueError('Choose a nonempty protein interval within the sequence.')
    selected=protein[int(start_aa)-1:end_aa]
    if add_initiator_m and not selected.startswith('M'): selected='M'+selected
    if len(selected)>5000: raise ValueError('DNA design is bounded to 5,000 residues per selected construct.')
    table=CodonTable.unambiguous_dna_by_id[int(genetic_code)]
    template = validate_linked_cds(selected, template_dna, genetic_code) if template_dna else None
    options={aa:sorted(c for c,a in table.forward_table.items() if a==aa) for aa in set(selected)}
    if any(not c for c in options.values()): raise ValueError('Selected protein includes unsupported/ambiguous residues or internal stops for this genetic code.')
    if not 0<=target_gc[0]<=target_gc[1]<=100: raise ValueError('Invalid target GC interval.')
    frequencies=load_codon_frequencies(frequencies,genetic_code) if frequencies else None
    if frequencies and frequencies['host']!=host: raise ValueError('Frequency-table host must exactly match the selected host label.')
    from cloneone.legacy.expression_tools import PREFERRED
    aliases={'E. coli cytoplasm':'E. coli BL21(DE3)','E. coli periplasm':'E. coli BL21(DE3)', 'S. cerevisiae':'Saccharomyces cerevisiae','Komagataella/Pichia':'Komagataella phaffii','Sf9/Sf21':'Sf9 / Sf21','HEK293/HEK293T':'HEK293'}
    preset=PREFERRED.get(host,PREFERRED.get(aliases.get(host,''),{}))
    from cloneone.services.expression_hosts import resolve_host
    recipient = resolve_host(host)
    if recipient_context is not None:
        if recipient.get('status')!='resolved' and recipient_context.get('taxonomy'):
            recipient=resolve_host(host,recipient_context.get('system'),taxonomy=recipient_context['taxonomy'])
        if recipient.get('status')!='resolved' or recipient.get('name')!=recipient_context.get('name'):
            raise ValueError('DNA design recipient must match the validated host identity.')
        if int(genetic_code)!=recipient['genetic_code'] and not allow_code_override:
            raise ValueError('The DNA-design genetic code conflicts with the selected host/compartment. Resolve that context before designing its CDS.')
    if not preset and recipient.get('profile'):
        preset = PREFERRED.get(recipient['profile'], {})
    # Precompile all recognition patterns once, including reverse orientations.
    from Bio.Data.IUPACData import ambiguous_dna_values

    from cloneone.legacy.enzyme_data import ENZYMES
    patterns=[]
    for name in avoid_sites:
        if name not in ENZYMES: raise ValueError(f'Unknown enzyme: {name}')
        motif=ENZYMES[name]['site']
        for m in {motif,str(Seq(motif).reverse_complement())}:
            patterns.append(re.compile(''.join('['+ambiguous_dna_values[x]+']' for x in m)))
    beam=[('',0.0)]
    for i,aa in enumerate(selected):
        candidates=[]
        aa_options=options[aa]
        if template and i == 0:
            aa_options = [template[:3]]
        maxfreq=max((frequencies['frequencies'][c] for c in aa_options),default=1) if frequencies else 1
        for current,score in beam:
            for codon in aa_options:
                value=current+codon;recent=value[-60:];penalty=0
                if frequencies:
                    penalty-=math.log(max(frequencies['frequencies'][codon]/maxfreq,1e-8))
                elif preset:
                    penalty+=0 if codon==preset.get(aa) else 0.25
                if template and codon != template[i*3:i*3+3]:
                    penalty += 0.1
                gc=100*sum(b in 'GC' for b in recent)/len(recent)
                penalty+=max(0,target_gc[0]-gc,gc-target_gc[1])/20
                if re.search(r'(A{6}|T{6}|C{6}|G{6})$',value[-6:]): penalty+=8
                if any(p.search(value[max(0,len(value)-max(20,len(p.pattern))):]) for p in patterns): penalty+=100
                candidates.append((value,score+penalty))
        beam=sorted(candidates,key=lambda x:(x[1],x[0]))[:max(1,min(16,int(max_beam)))]
    dna=beam[0][0]
    if add_stop:
        dna += template[-3:] if template and template[-3:] in table.stop_codons else sorted(table.stop_codons)[0]
    validate_linked_cds(selected,dna,genetic_code)
    remaining=[hit for name in avoid_sites for hit in recognition_hits(dna,name)]
    gc=100*(dna.count('G')+dna.count('C'))/len(dna)
    unresolved=[]
    if recipient_context is not None and int(genetic_code) != recipient['genetic_code']:
        unresolved.append('Explicit genetic-code override differs from the resolved host; host/compartment compatibility is not established.')
    if remaining: unresolved.append('Selected restriction sites remain; choose another synonymous design or enzyme.')
    if not target_gc[0]<=gc<=target_gc[1]: unresolved.append('Overall GC remains outside the requested interval.')
    window=min(60,len(dna))
    prefix=[0]
    for base in dna: prefix.append(prefix[-1]+(base in 'GC'))
    local_violations=[{'start_0b':i,'end_0b':i+window,'gc_percent':100*(prefix[i+window]-prefix[i])/window}
                      for i in range(len(dna)-window+1)
                      if not target_gc[0]<=100*(prefix[i+window]-prefix[i])/window<=target_gc[1]]
    if local_violations:
        unresolved.append(f'{len(local_violations)} local GC windows ({window} nt, 1-nt step) remain outside the requested interval.')
    if re.search(r'A{6,}|T{6,}|C{6,}|G{6,}',dna): unresolved.append('A homopolymer of at least six bases remains.')
    result={'sequence':dna,'protein':selected,'host':host,'genetic_code':int(genetic_code),
            'source_region_1b':[int(start_aa),end_aa],'initiator_added':bool(add_initiator_m and not protein[int(start_aa)-1:end_aa].startswith('M')),
            'translation_preserved':True,'constraint_status':'UNRESOLVED' if unresolved else 'PASS for requested sequence constraints',
            'unresolved_constraints':unresolved,'remaining_sites':remaining,'gc_percent':gc,
            'local_gc_violations':local_violations,'target_gc_interval':list(target_gc),
            'codon_basis':'Supplied codon-frequency table' if frequencies else 'Heuristic preference/composition search; not CAI' if preset else 'Sequence constraints only; no host codon-frequency evidence',
            'frequency_provenance':{k:v for k,v in frequencies.items() if k!='frequencies'} if frequencies else None,
            'scope':'Selected protein is preserved; expression and solubility are not established by synonymous design.',
            'features':[{'type':'CDS','start':0,'end':len(dna),'strand':1,'label':'Designed protein CDS',
                         'qualifiers':{'translation':[selected],'transl_table':[str(genetic_code)],'codon_start':['1']}}]}
    if frequencies:
        weights=[]
        for i,aa in enumerate(selected):
            codon=dna[i*3:i*3+3];best=max(frequencies['frequencies'][c] for c in options[aa])
            weights.append(frequencies['frequencies'][codon]/best)
        result['relative_codon_adaptation']=0 if any(w==0 for w in weights) else math.exp(sum(math.log(w) for w in weights)/len(weights))
        result['adaptation_note']='Geometric relative codon adaptation to the supplied table; expression is not a probability and depends on the reference-set choice.'
    if recipient.get('status')=='resolved':
        result['recipient']=recipient
        result['codon_profile']=recipient.get('profile','') if preset and not frequencies else ''
        result['codon_basis_detail']=recipient['explanation'] if not frequencies else 'The supplied table is used for this recipient; provenance is recorded in frequency_provenance.'
    result['result_fingerprint']=fingerprint(result)
    return result
