from dataclasses import dataclass
from restriction_tools import unique_cut,restriction_sites,make_end,ends_compatible
from enzyme_data import ENZYMES
from sequence_utils import reverse_complement
from feature_tools import remap_features_for_replacement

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

def gibson_design(vector,insert,pos,overlap=20,vector_features=None):
    left=vector[max(0,pos-overlap):pos];right=vector[pos:min(len(vector),pos+overlap)]
    fp=left+insert[:20];rp=reverse_complement(right)+reverse_complement(insert[-20:])
    seq=vector[:pos]+insert+vector[pos:]
    mapped=remap_features_for_replacement(vector_features or [],pos,pos,len(insert))
    mapped.append({"type":"misc_feature","start":pos,"end":pos+len(insert),"strand":1,"label":"insert"})
    return ConstructResult(True,"Gibson construct generated.",seq,insert,pos,pos+len(insert),
                           [f"Left overlap: {left}",f"Right overlap: {right}"],mapped,
                           {"method":"gibson","left_overlap":left,"right_overlap":right}),fp,rp

def homology_design(vector,insert,pos,arm=40,vector_features=None):
    left=vector[max(0,pos-arm):pos];right=vector[pos:min(len(vector),pos+arm)]
    fp=left+insert[:20];rp=reverse_complement(right)+reverse_complement(insert[-20:])
    seq=vector[:pos]+insert+vector[pos:]
    mapped=remap_features_for_replacement(vector_features or [],pos,pos,len(insert))
    mapped.append({"type":"misc_feature","start":pos,"end":pos+len(insert),"strand":1,"label":"insert"})
    return ConstructResult(True,"Homology construct generated.",seq,insert,pos,pos+len(insert),
                           [f"Left arm: {left}",f"Right arm: {right}"],mapped,
                           {"method":"homology","left_arm":left,"right_arm":right}),fp,rp

def golden_gate_design(vector,insert,pos,left_oh,right_oh,vector_features=None):
    seq=vector[:pos]+insert+vector[pos:]
    mapped=remap_features_for_replacement(vector_features or [],pos,pos,len(insert))
    mapped.append({"type":"misc_feature","start":pos,"end":pos+len(insert),"strand":1,"label":"insert"})
    return ConstructResult(True,"Golden Gate construct generated.",seq,insert,pos,pos+len(insert),
                           [f"Left overhang: {left_oh}",f"Right overhang: {right_oh}"],mapped,
                           {"method":"golden_gate","left_overhang":left_oh,"right_overhang":right_oh})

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
