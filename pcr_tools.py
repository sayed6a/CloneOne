from dataclasses import dataclass
from sequence_utils import reverse_complement

@dataclass
class PCRResult:
    success:bool
    message:str
    product:str=""

def _all(h,n):
    out=[];p=0
    while True:
        i=h.find(n,p)
        if i<0:return out
        out.append(i);p=i+1

def simulate_pcr(template,fwd_ann,rev_ann,fwd_ext="",rev_ext=""):
    rt=reverse_complement(rev_ann)
    cand=[]
    for f in _all(template,fwd_ann):
        for r in _all(template,rt):
            e=r+len(rt)
            if e>f:cand.append((f,e))
    if not cand:return PCRResult(False,"Could not identify exact PCR product.")
    s,e=min(cand,key=lambda x:x[1]-x[0])
    return PCRResult(True,"PCR product generated.",fwd_ext+template[s:e]+reverse_complement(rev_ext))
