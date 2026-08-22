from dataclasses import dataclass
from enzyme_data import ENZYMES
from sequence_utils import find_motif,reverse_complement

@dataclass
class RestrictionEnd:
    enzyme:str
    cut_pos:int
    end_type:str
    overhang:str

def restriction_sites(seq,name,circular=False):
    return find_motif(seq,ENZYMES[name]["site"],circular)

def cut_positions(seq,name,circular=False):
    e=ENZYMES[name]
    return [p+e["cut_top"] for p in restriction_sites(seq,name,circular)]

def site_summary(seq,name,circular=False):
    e=ENZYMES[name];s=restriction_sites(seq,name,circular)
    return {"enzyme":name,"site":e["site"],"count":len(s),"positions":[x+1 for x in s],
            "cut_positions":[x+e["cut_top"]+1 for x in s],
            "end_type":e["end_type"],"overhang":e["overhang"] or "blunt"}

def unique_cut(seq,name,circular=False):
    cuts=cut_positions(seq,name,circular)
    if len(cuts)==1:return True,cuts[0],""
    if not cuts:return False,None,f"{name} does not cut this sequence."
    return False,None,f"{name} cuts {len(cuts)} times; a unique site is required."

def make_end(name,cut_pos):
    e=ENZYMES[name]
    return RestrictionEnd(name,cut_pos,e["end_type"],e["overhang"])

def ends_compatible(a,b):
    if a.end_type=="blunt" and b.end_type=="blunt":return True,"Both ends are blunt."
    if a.end_type!=b.end_type:return False,"Sticky/blunt mismatch."
    if a.overhang==b.overhang or reverse_complement(a.overhang)==b.overhang:
        return True,f"Compatible cohesive ends: {a.overhang} / {b.overhang}"
    return False,f"Incompatible cohesive ends: {a.overhang} / {b.overhang}"
