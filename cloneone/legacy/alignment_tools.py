from dataclasses import dataclass

from Bio.Align import PairwiseAligner


@dataclass
class Variant:
    type:str
    ref_pos_1based:int
    ref:str
    alt:str

@dataclass
class ComparisonResult:
    identity:float
    substitutions:int
    insertions:int
    deletions:int
    variants:list
    aligned_reference:str
    aligned_query:str

def _gapped(ref,qry,aln):
    c=aln.coordinates;ro=[];qo=[]
    for k in range(c.shape[1]-1):
        r0,r1=int(c[0,k]),int(c[0,k+1]);q0,q1=int(c[1,k]),int(c[1,k+1])
        dr,dq=r1-r0,q1-q0
        if dr>0 and dq>0:
            m=min(dr,dq);ro.append(ref[r0:r0+m]);qo.append(qry[q0:q0+m])
            if dr>m:ro.append(ref[r0+m:r1]);qo.append("-"*(dr-m))
            if dq>m:ro.append("-"*(dq-m));qo.append(qry[q0+m:q1])
        elif dr>0:ro.append(ref[r0:r1]);qo.append("-"*dr)
        elif dq>0:ro.append("-"*dq);qo.append(qry[q0:q1])
    return "".join(ro),"".join(qo)

def compare_sequences(ref,qry):
    a=PairwiseAligner();a.mode="global";a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-3;a.extend_gap_score=-0.5
    aln=a.align(ref,qry)[0];r,q=_gapped(ref,qry,aln)
    rp=0;m=comp=sub=ins=dele=0;vars=[]
    for rb,qb in zip(r,q):
        if rb!="-":rp+=1
        if rb=="-" and qb!="-":ins+=1;vars.append(Variant("insertion",max(rp,1),"-",qb))
        elif rb!="-" and qb=="-":dele+=1;vars.append(Variant("deletion",rp,rb,"-"))
        elif rb!="-" and qb!="-":
            comp+=1
            if rb==qb:m+=1
            else:sub+=1;vars.append(Variant("substitution",rp,rb,qb))
    return ComparisonResult(100*m/(comp+ins+dele) if (comp+ins+dele) else 0,sub,ins,dele,vars,r,q)
