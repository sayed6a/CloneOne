"""Shared sequence/feature/architecture checks, separate from expression success."""
from copy import deepcopy
import io
import re
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation, CompoundLocation, BeforePosition, AfterPosition
from cloneone.services.analysis_identity import fingerprint, sequence_sha256
from cloneone.services.feature_coordinates import sequence_occurrences, map_insert_features, feature_parts


def finding(check, status, detail):
    return {'Check':check,'Result':status,'Details':detail}


def finalize_construct(result, payload, *, circular=True):
    """Attach payload subfeatures and checks once, without mutating either input."""
    result=deepcopy(result)
    if not result.success: return result
    hits=sequence_occurrences(result.sequence,payload.sequence,circular=circular)
    checks=[finding('Exact payload copy count','PASS' if len(hits)==1 else 'FAIL',f'{len(hits)} exact both-strand occurrences')]
    metadata=dict(result.metadata or {})
    if len(hits)==1:
        hit=hits[0]
        orientation=hit['strand']
        checks.append(finding('Payload sequence orientation','PASS' if orientation==1 else 'FAIL' if orientation==-1 else 'UNVERIFIED',
                              'Relative to supplied coding-strand sequence; palindromes cannot establish orientation.'))
        if orientation is not None:
            mapped=map_insert_features(payload.features,hit['start'],payload.length,len(result.sequence),strand=orientation)
            existing=[f for f in result.features or [] if not f.get('cloneone_payload_feature')]
            for feature in mapped: feature['cloneone_payload_feature']=True
            result.features=existing+mapped
        metadata['payload_location']=hit
    metadata.update(payload_sha256=sequence_sha256(payload.sequence),final_sha256=sequence_sha256(result.sequence),
                    validation_findings=checks,topology='circular' if circular else 'linear',
                    result_fingerprint=fingerprint(result.sequence,result.features,payload.sequence,metadata.get('parent_fingerprint')))
    result.metadata=metadata
    return result


def validate_rna_construct(result, cassette, plan=None):
    if not result or not result.success:
        return [finding('Construct sequence','FAIL',getattr(result,'message','No construct'))]
    hits=sequence_occurrences(result.sequence,cassette.sequence,circular=True)
    checks=[finding('Finalized RNA cassette present','PASS' if len(hits)==1 else 'FAIL',f'{len(hits)} exact copies including origin-spanning/reverse matches')]
    if len(hits)!=1: return checks
    hit=hits[0]; strand=hit['strand']; n=len(result.sequence)
    features=result.features or []
    promoters=[f for f in features if str(f.get('type','')).casefold()=='promoter']
    terminators=[f for f in features if str(f.get('type','')).casefold()=='terminator']
    def architecture(items,role):
        if strand is None: return None,finding(role+' orientation','UNVERIFIED','Palindromic cassette; sequence alone cannot establish its orientation.')
        same=[f for f in items if f.get('strand')==strand]
        if not items: return None,finding(role+' orientation','UNVERIFIED',f'No {role.lower()} feature evidence on the final construct.')
        if not same:
            status='FAIL' if all(f.get('strand') in (-1,1) for f in items) else 'UNVERIFIED'
            return None,finding(role+' orientation',status,f'No {role.lower()} annotation is on the cassette transcription strand.')
        def distance(f):
            boundary=int(f['end'] if strand==1 else f['start']) if role=='Promoter' else int(f['start'] if strand==1 else f['end'])
            rna_start=hit['start'] if strand==1 else hit['end']%n
            rna_end=hit['end']%n if strand==1 else hit['start']
            target=rna_start if role=='Promoter' else rna_end
            return ((target-boundary)*strand if role=='Promoter' else (boundary-target)*strand)%n
        chosen=min(same,key=distance)
        return chosen,finding(role+' orientation','PASS',f'Annotated {chosen.get("label",role)} is on the cassette strand; distance {distance(chosen)} nt in transcription order. Function remains unverified.')
    promoter,pcheck=architecture(promoters,'Promoter'); term,tcheck=architecture(terminators,'Terminator')
    checks.extend([pcheck,tcheck])
    scope=(plan.settings if plan else cassette.annotations.get('expression_settings',{}))
    for role,item in [('Promoter',promoter),('Terminator',term)]:
        q=(item or {}).get('qualifiers',{})
        def one(key):
            value=q.get(key,''); return str(value[0] if isinstance(value,list) and value else value)
        compatible=(one('host')==scope.get('host') and one('polymerase')==(plan.results.get('polymerase') if plan else cassette.annotations.get('polymerase')))
        checks.append(finding(role+' host/polymerase scope','UNVERIFIED',
             'Imported host/polymerase annotations agree; independent functional evidence is still required.' if compatible else 'Host/polymerase identity and activity have not been established by sequence placement.'))
    # Check that an annotated terminator is not encountered between promoter and RNA.
    if promoter and strand in (-1,1):
        p_end=int(promoter['end'] if strand==1 else promoter['start'])%n
        rna_start=hit['start'] if strand==1 else hit['end']%n
        span=((rna_start-p_end)*strand)%n
        blocked=[t for t in terminators if t.get('strand')==strand and
                 ((int(t['start'] if strand==1 else t['end'])-p_end)*strand)%n<span]
        checks.append(finding('Transcription path','FAIL' if blocked else 'PASS','An annotated terminator precedes the RNA.' if blocked else 'No annotated terminator interrupts the promoter-to-cassette path.'))
    checks.append(finding('Primary transcript boundaries','UNVERIFIED','Cassette DNA is exact; vector-derived transcribed flanks, initiation/termination sites and mature RNA processing require boundary evidence.'))
    expected=cassette.annotations.get('intended_rna_transcript','').replace('U','T')
    genes=[f for f in cassette.features if f.get('feature_id')=='rna-cassette-rna_gene']
    preserved=bool(genes and cassette.sequence[genes[0]['start']:genes[0]['end']]==expected)
    checks.append(finding('RNA sequence preservation','PASS' if preserved else 'FAIL','Gene DNA reconciled with the recorded intended RNA; added context is kept separate.'))
    checks.append(finding('Terminal stop codon','NOT APPLICABLE','Noncoding RNA is not translated; stop codons do not terminate transcription.'))
    if plan and 'III' in plan.results.get('polymerase',''):
        runs=[{'start_1b':m.start()+1,'sequence':m.group()} for m in re.finditer('T{4,}',expected)]
        checks.append(finding('Internal Pol III termination-like sequence','UNVERIFIED' if runs else 'PASS',
                              str(runs) if runs else 'No run of ≥4 T in the coding strand; this screen does not prove termination efficiency.'))
    checks.append(finding('Functional RNA expression','UNVERIFIED','Sequence checks do not establish processing, localization, RNA modification or RNP/ribosome assembly.'))
    return checks


def annotated_genbank(name, sequence, features, *, topology='circular', provenance=None):
    """Newly designed sequence export using exactly the displayed feature model."""
    record=SeqRecord(Seq(sequence),id=re.sub(r'[^A-Za-z0-9_.-]','_',name)[:40] or 'construct',name='CloneOne',description=name)
    summary={k:v for k,v in (provenance or {}).items() if k in
             {'method','enzyme','result_fingerprint','parent_fingerprint','payload_sha256','final_sha256'}}
    record.annotations={'molecule_type':'DNA','topology':topology,
                        'comment':f'CloneOne designed sequence; SHA256 {sequence_sha256(sequence)}; provenance {summary}; full provenance SHA256 {fingerprint(provenance or {})}'}
    for f in deepcopy(features or []):
        parts=feature_parts(f,len(sequence),require_strand=False)
        position_types={'BeforePosition':BeforePosition,'AfterPosition':AfterPosition}
        locations=[SimpleLocation(position_types.get(p.get('start_fuzzy'),int)(p['start']),
                                  position_types.get(p.get('end_fuzzy'),int)(p['end']),strand=p['strand']) for p in parts]
        location=CompoundLocation(locations) if len(locations)>1 else locations[0]
        q=deepcopy(f.get('qualifiers') or {});q.setdefault('label',[str(f.get('label') or f.get('type') or 'feature')])
        record.features.append(SeqFeature(location,type=str(f.get('type') or 'misc_feature'),qualifiers=q))
    output=io.StringIO();SeqIO.write(record,output,'genbank');return output.getvalue()
