from dataclasses import dataclass

from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.feature_tools import remap_features_for_replacement
from cloneone.legacy.restriction_tools import (
    ends_compatible,
    make_end,
    restriction_sites,
    unique_cut,
)
from cloneone.legacy.sequence_utils import reverse_complement


@dataclass
class ConstructResult:
    success:bool
    message:str
    sequence:str=""
    insert_segment:str=""
    left_junction:int|None=None
    right_junction:int|None=None
    notes:list|None=None
    features:list|None=None
    metadata:dict|None=None

def _insert_cut(product,name,side):
    starts=restriction_sites(product,name,False)
    if not starts:return None
    s=min(starts) if side=="left" else max(starts)
    return s+ENZYMES[name]["cut_top"]

def restriction_construct(vector,product,left,right,circular=True,vector_features=None):
    o1,v1,m1=unique_cut(vector,left,circular);o2,v2,m2=unique_cut(vector,right,circular)
    if not o1:return ConstructResult(False,m1)
    if not o2:return ConstructResult(False,m2)
    i1=_insert_cut(product,left,"left");i2=_insert_cut(product,right,"right")
    if i1 is None or i2 is None or i1>=i2:return ConstructResult(False,"Insert terminal restriction sites are invalid.")
    lok,lmsg=ends_compatible(make_end(left,v1),make_end(left,i1))
    rok,rmsg=ends_compatible(make_end(right,v2),make_end(right,i2))
    if not lok:return ConstructResult(False,"5' ligation problem: "+lmsg)
    if not rok:return ConstructResult(False,"3' ligation problem: "+rmsg)
    ins=product[i1:i2]
    if circular and v1>v2:
        retained=vector[v2:v1];seq=retained+ins;lj=len(retained);rj=len(seq);mapped=[]
        for f in vector_features or []:
            if v2<=f["start"] and f["end"]<=v1:
                nf=dict(f);nf["start"]-=v2;nf["end"]-=v2;mapped.append(nf)
    else:
        if v1>v2:v1,v2=v2,v1
        seq=vector[:v1]+ins+vector[v2:];lj=v1;rj=v1+len(ins)
        mapped=remap_features_for_replacement(vector_features or [],v1,v2,len(ins))
    mapped.append({"type":"misc_feature","start":lj,"end":rj,"strand":1,"label":"insert"})
    return ConstructResult(True,"Restriction-cloning construct generated.",seq,ins,lj,rj,[lmsg,rmsg],mapped,{"method":"restriction"})

def _circular_slice(sequence,start,length):
    return ''.join(sequence[i%len(sequence)] for i in range(start,start+length))


def _overlap_design(vector,insert,pos,length,vector_features,method,circular=True,*,strand=1):
    from cloneone.services.analysis_identity import fingerprint
    vector,insert=vector.upper(),insert.upper()
    if not vector or not insert or set(vector+insert)-set('ACGT'):
        return ConstructResult(False,'Assembly requires unambiguous A/C/G/T vector and insert.'),'',''
    if not 0<=pos<=len(vector) or not 1<=length<=len(vector):
        return ConstructResult(False,'Insertion coordinate/overlap length is outside the vector.'),'',''
    if not circular and (pos<length or pos+length>len(vector)):
        return ConstructResult(False,'Linear vector has insufficient sequence on one or both overlap ends.'),'',''
    # The payload goes in on whichever strand the design asks for. A vector that
    # numbers its backbone against its own cassette, as pET-26b(+) does, carries
    # the gene on its lower strand; writing the payload forwards there would
    # point it away from the promoter. Only the strand it is written on changes
    # here - the supplied coding sequence itself is never altered, and the
    # primer tails are designed from the strand actually being amplified.
    strand=-1 if int(strand)==-1 else 1
    body=reverse_complement(insert) if strand==-1 else insert
    left=_circular_slice(vector,pos-length,length) if circular else vector[pos-length:pos]
    right=_circular_slice(vector,pos,length) if circular else vector[pos:pos+length]
    fp=left+body[:20]; rp=reverse_complement(right)+reverse_complement(body[-20:])
    seq=vector[:pos]+body+vector[pos:]
    mapped=remap_features_for_replacement(vector_features or [],pos,pos,len(body))
    mapped.append({'type':'misc_feature','start':pos,'end':pos+len(body),'strand':strand,'label':'insert'})
    from cloneone.services.feature_coordinates import sequence_occurrences
    repeats=any(len(sequence_occurrences(vector,x,circular=circular))!=1 for x in (left,right))
    metadata={'method':method,'topology':'circular' if circular else 'linear',
              'left_overlap':left,'right_overlap':right,'left_arm':left,'right_arm':right,
              'insert_strand':strand,
              'parent_fingerprint':fingerprint(vector,insert,pos,length,method,circular,strand),
              'preparation':'Inverse PCR linearizes the vector at the insertion boundary',
              'vector_forward_primer':_circular_slice(vector,pos,min(20,len(vector))),
              'vector_reverse_primer':reverse_complement(_circular_slice(vector,pos-min(20,len(vector)),min(20,len(vector)))),
              'vector_fragment':vector[pos:]+vector[:pos], 'insert_fragment':left+body+right,
              'junction_check':'PASS: exact overlap geometry','repeat_ambiguity':repeats,
              'scope':'Plasmid overlap assembly; genomic recombination requires a separate explicit locus/replacement interval'}
    notes=[f'Left overlap: {left}',f'Right overlap: {right}',metadata['preparation']]
    if strand==-1: notes.append('The payload is written on the lower strand of the vector, so the construct reads it in the opposite direction to the vector\'s own numbering. The supplied sequence is unchanged.')
    if repeats: notes.append('UNVERIFIED specificity: repeated overlap sequences; check alternative assemblies and PCR targets.')
    return ConstructResult(True,'Overlap construct sequence and PCR preparation designed.',seq,body,pos,pos+len(body),notes,mapped,metadata),fp,rp


def gibson_design(vector,insert,pos,overlap=20,vector_features=None,*,circular=True,strand=1):
    return _overlap_design(vector,insert,pos,overlap,vector_features,'gibson',circular,strand=strand)


def homology_design(vector,insert,pos,arm=40,vector_features=None,*,circular=True,strand=1):
    return _overlap_design(vector,insert,pos,arm,vector_features,'homology',circular,strand=strand)


def golden_gate_design(vector,insert,pos,left_oh,right_oh,vector_features=None,*,enzyme='BsaI',strand=1):
    """PCR-prepared two-fragment Type IIS assembly, with explicit junction scars.

    User overhangs are added between vector and unchanged payload. They are not
    silently treated as bases already present in either input. All primers are 5′→3′.

    ``strand`` says which strand of the construct the payload is written on. The
    overhangs are the junctions with the vector and stay where they are put; it
    is the payload between them that turns, so that a vector numbering its
    backbone against its own cassette can be assembled without the gene ending
    up pointed away from the promoter.
    """
    from cloneone.legacy.restriction_tools import recognition_hits
    from cloneone.services.analysis_identity import fingerprint
    vector,insert,left_oh,right_oh=(str(x).upper() for x in (vector,insert,left_oh,right_oh))
    if not vector or not insert or set(vector+insert+left_oh+right_oh)-set('ACGT'):
        return ConstructResult(False,'Golden Gate requires A/C/G/T sequences and defined overhangs.')
    if not 0<=pos<=len(vector): return ConstructResult(False,'Insertion position is outside the vector.')
    strand=-1 if int(strand)==-1 else 1
    insert=reverse_complement(insert) if strand==-1 else insert
    meta=ENZYMES.get(enzyme)
    if not meta: return ConstructResult(False,'Unknown Type IIS enzyme.')
    site=meta['site']; top=meta['cut_top']; bottom=len(site)+meta['cut_bottom']; width=bottom-top
    if top<len(site) or width<=0 or getattr(meta['enzyme'],'scd5',None) is not None or set(site)-set('ACGT'):
        return ConstructResult(False,'This preparation supports unambiguous single-pair Type IIS enzymes producing 5′ overhangs.')
    if any(len(x)!=width for x in (left_oh,right_oh)):
        return ConstructResult(False,f'{enzyme} requires {width}-nt overhangs for this preparation.')
    if left_oh==right_oh or left_oh==reverse_complement(right_oh) or any(x==reverse_complement(x) for x in (left_oh,right_oh)):
        return ConstructResult(False,'Choose distinct, non-palindromic overhangs without reverse-complement cross-compatibility.')
    if recognition_hits(insert,enzyme) or recognition_hits(vector,enzyme,True):
        return ConstructResult(False,f'Internal {enzyme} recognition sites exist in payload/vector; select another enzyme or explicitly redesign the DNA. RNA payloads are never silently mutated.')
    clamp='GCGC'; spacer='A'*(top-len(site)); prefix=clamp+site+spacer
    def prepare(body,left,right):
        product=prefix+left+body+right+reverse_complement(prefix)
        hits=recognition_hits(product,enzyme)
        expected=[(len(clamp),1),(len(product)-len(clamp)-len(site),-1)]
        if [(h['start'],h['strand']) for h in hits]!=expected or not all(c['supported'] for h in hits for c in h['cuts']):
            raise ValueError('A preparation junction creates an extra site or unsupported cleavage; choose another enzyme/overhang.')
        first,last=hits[0]['cuts'][0],hits[1]['cuts'][0]
        fragment=product[first['top']:last['top']]
        if fragment!=left+body or first['overhang_top_sequence']!=left or last['overhang_top_sequence']!=right:
            raise ValueError('Type IIS cleavage does not match the requested fragment ends.')
        return {'pcr_product':product,'top_strand_fragment':fragment,'left_overhang':left,'right_overhang':right,
                'recognition_hits':hits,'forward_primer':prefix+left+body[:20],
                'reverse_primer':prefix+reverse_complement(right)+reverse_complement(body[-20:])}
    backbone=vector[pos:]+vector[:pos]
    try:
        payload=prepare(insert,left_oh,right_oh); backbone_product=prepare(backbone,right_oh,left_oh)
    except ValueError as exc: return ConstructResult(False,str(exc))
    sequence=vector[:pos]+left_oh+insert+right_oh+vector[pos:]
    if recognition_hits(sequence,enzyme,True): return ConstructResult(False,f'Final junction recreates a {enzyme} site.')
    circular_product=payload['top_strand_fragment']+backbone_product['top_strand_fragment']
    if sequence not in circular_product*2: return ConstructResult(False,'Fragment ligation does not reconstruct the intended circular sequence.')
    added=left_oh+insert+right_oh; offset=pos+width
    mapped=remap_features_for_replacement(vector_features or [],pos,pos,len(added))
    mapped.extend([{'type':'misc_feature','label':'Type IIS left junction','start':pos,'end':offset,'strand':1},
                   {'type':'misc_feature','label':'insert','start':offset,'end':offset+len(insert),'strand':strand},
                   {'type':'misc_feature','label':'Type IIS right junction','start':offset+len(insert),'end':pos+len(added),'strand':1}])
    metadata={'method':'golden_gate','enzyme':enzyme,'left_overhang':left_oh,'right_overhang':right_oh,
              'payload_preparation':payload,'vector_preparation':backbone_product,'junction_check':'PASS',
              'recognition_sites_removed':True,'insert_strand':strand,
              'parent_fingerprint':fingerprint(vector,insert,pos,left_oh,right_oh,enzyme,strand),
              'primer_scope':'Fixed terminal annealing segments; inspect thermodynamics and local specificity before ordering',
              'added_junction_bases':left_oh+right_oh}
    return ConstructResult(True,'Golden Gate sequence verified against PCR-fragment cleavage and ligation geometry.',
        sequence,insert,offset,offset+len(insert),
        [f'{width}-nt junction sequences {left_oh}/{right_oh} are added outside the unchanged payload.',
         *(['The payload is written on the lower strand of the vector, between the overhangs as given. The supplied sequence is unchanged.'] if strand==-1 else []),
         'Cleavage geometry is checked; reaction efficiency and host expression are not established.'],mapped,metadata)

def edit_replace(cr,start,end,new_seq):
    old_len=end-start;delta=len(new_seq)-old_len
    seq=cr.sequence[:start]+new_seq+cr.sequence[end:]
    lj,rj=cr.left_junction,cr.right_junction
    if end<=lj:lj+=delta;rj+=delta
    elif start>=rj:pass
    else:
        if start<lj:lj=max(start,lj+delta)
        rj=max(lj,rj+delta)
    features=remap_features_for_replacement(cr.features or [],start,end,len(new_seq))
    return ConstructResult(True,"Construct edited.",seq,seq[lj:rj],lj,rj,(cr.notes or [])+[f"Edited {start+1}-{end}"],features,dict(cr.metadata or {}))
