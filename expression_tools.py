
from __future__ import annotations
from dataclasses import dataclass
from collections import Counter
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import math
import re

# Prototype host preference profiles.
# These are intentionally compact "preferred synonymous codon" maps rather than
# full organism-wide frequency tables. CloneOne labels them as heuristic presets.
HOSTS = {
    "E. coli BL21(DE3)": {
        "category":"Bacteria",
        "organism":"Escherichia coli",
        "notes":"Common bacterial expression host. Prototype codon-preference preset; verify against your preferred codon-usage source for production design.",
    },
    "E. coli K-12": {
        "category":"Bacteria",
        "organism":"Escherichia coli",
        "notes":"K-12 research host. Prototype codon-preference preset.",
    },
    "Saccharomyces cerevisiae": {
        "category":"Yeast",
        "organism":"Saccharomyces cerevisiae",
        "notes":"Budding yeast expression preset.",
    },
    "Komagataella phaffii": {
        "category":"Yeast",
        "organism":"Komagataella phaffii",
        "notes":"Pichia/Komagataella expression preset.",
    },
    "Sf9 / Sf21": {
        "category":"Insect",
        "organism":"Spodoptera frugiperda",
        "notes":"Insect-cell expression preset.",
    },
    "High Five": {
        "category":"Insect",
        "organism":"Trichoplusia ni",
        "notes":"Insect-cell expression preset.",
    },
    "HEK293": {
        "category":"Mammalian",
        "organism":"Homo sapiens",
        "notes":"Human-cell expression preset.",
    },
    "CHO": {
        "category":"Mammalian",
        "organism":"Cricetulus griseus",
        "notes":"CHO mammalian expression preset.",
    },
}

# Preferred synonymous codons. The aim in v1.5 is a transparent prototype
# optimizer, not vendor-grade synthesis optimization.
PREFERRED = {
    "E. coli BL21(DE3)": {
        "F":"TTC","L":"CTG","I":"ATT","M":"ATG","V":"GTG","S":"TCT","P":"CCG","T":"ACC",
        "A":"GCG","Y":"TAT","H":"CAC","Q":"CAG","N":"AAC","K":"AAA","D":"GAT","E":"GAA",
        "C":"TGC","W":"TGG","R":"CGT","G":"GGC","*":"TAA"
    },
    "E. coli K-12": {
        "F":"TTC","L":"CTG","I":"ATT","M":"ATG","V":"GTG","S":"TCT","P":"CCG","T":"ACC",
        "A":"GCG","Y":"TAT","H":"CAC","Q":"CAG","N":"AAC","K":"AAA","D":"GAT","E":"GAA",
        "C":"TGC","W":"TGG","R":"CGT","G":"GGC","*":"TAA"
    },
    "Saccharomyces cerevisiae": {
        "F":"TTT","L":"TTG","I":"ATT","M":"ATG","V":"GTT","S":"TCT","P":"CCA","T":"ACT",
        "A":"GCT","Y":"TAT","H":"CAT","Q":"CAA","N":"AAT","K":"AAA","D":"GAT","E":"GAA",
        "C":"TGT","W":"TGG","R":"AGA","G":"GGT","*":"TAA"
    },
    "Komagataella phaffii": {
        "F":"TTC","L":"TTG","I":"ATT","M":"ATG","V":"GTT","S":"TCT","P":"CCA","T":"ACC",
        "A":"GCT","Y":"TAC","H":"CAC","Q":"CAA","N":"AAC","K":"AAG","D":"GAC","E":"GAA",
        "C":"TGC","W":"TGG","R":"AGA","G":"GGT","*":"TAA"
    },
    "Sf9 / Sf21": {
        "F":"TTC","L":"CTG","I":"ATC","M":"ATG","V":"GTG","S":"TCC","P":"CCC","T":"ACC",
        "A":"GCC","Y":"TAC","H":"CAC","Q":"CAG","N":"AAC","K":"AAG","D":"GAC","E":"GAG",
        "C":"TGC","W":"TGG","R":"CGC","G":"GGC","*":"TGA"
    },
    "High Five": {
        "F":"TTC","L":"CTG","I":"ATC","M":"ATG","V":"GTG","S":"TCC","P":"CCC","T":"ACC",
        "A":"GCC","Y":"TAC","H":"CAC","Q":"CAG","N":"AAC","K":"AAG","D":"GAC","E":"GAG",
        "C":"TGC","W":"TGG","R":"CGC","G":"GGC","*":"TGA"
    },
    "HEK293": {
        "F":"TTC","L":"CTG","I":"ATC","M":"ATG","V":"GTG","S":"AGC","P":"CCC","T":"ACC",
        "A":"GCC","Y":"TAC","H":"CAC","Q":"CAG","N":"AAC","K":"AAG","D":"GAC","E":"GAG",
        "C":"TGC","W":"TGG","R":"CGC","G":"GGC","*":"TGA"
    },
    "CHO": {
        "F":"TTC","L":"CTG","I":"ATC","M":"ATG","V":"GTG","S":"AGC","P":"CCC","T":"ACC",
        "A":"GCC","Y":"TAC","H":"CAC","Q":"CAG","N":"AAC","K":"AAG","D":"GAC","E":"GAG",
        "C":"TGC","W":"TGG","R":"CGC","G":"GGC","*":"TGA"
    },
}

AA_TO_CODONS = {
    "F":["TTT","TTC"], "L":["TTA","TTG","CTT","CTC","CTA","CTG"],
    "I":["ATT","ATC","ATA"], "M":["ATG"], "V":["GTT","GTC","GTA","GTG"],
    "S":["TCT","TCC","TCA","TCG","AGT","AGC"], "P":["CCT","CCC","CCA","CCG"],
    "T":["ACT","ACC","ACA","ACG"], "A":["GCT","GCC","GCA","GCG"],
    "Y":["TAT","TAC"], "H":["CAT","CAC"], "Q":["CAA","CAG"],
    "N":["AAT","AAC"], "K":["AAA","AAG"], "D":["GAT","GAC"], "E":["GAA","GAG"],
    "C":["TGT","TGC"], "W":["TGG"], "R":["CGT","CGC","CGA","CGG","AGA","AGG"],
    "G":["GGT","GGC","GGA","GGG"], "*":["TAA","TAG","TGA"]
}

RESTRICTION_SITES = {
    "NcoI":"CCATGG","NdeI":"CATATG","EcoRI":"GAATTC","BamHI":"GGATCC","XhoI":"CTCGAG",
    "NheI":"GCTAGC","EcoRV":"GATATC","HindIII":"AAGCTT","NotI":"GCGGCCGC","SpeI":"ACTAGT",
    "BsaI":"GGTCTC","BsmBI":"CGTCTC"
}

@dataclass
class OptimizationResult:
    original:str
    optimized:str
    protein:str
    host:str
    changed_codons:int
    total_codons:int
    original_gc:float
    optimized_gc:float
    original_preferred_fraction:float
    optimized_preferred_fraction:float
    protein_unchanged:bool
    warnings:list
    removed_sites:list
    remaining_sites:list
    changes:list

def clean_cds(seq):
    return re.sub(r"[^ACGT]","",seq.upper())

def gc_percent(seq):
    if not seq:return 0.0
    return 100.0*(seq.count("G")+seq.count("C"))/len(seq)

def translate_cds(seq):
    if len(seq)%3 != 0:
        return ""
    return str(Seq(seq).translate())

def preferred_fraction(seq, host):
    pref=PREFERRED[host]
    if len(seq)%3:return 0.0
    codons=[seq[i:i+3] for i in range(0,len(seq),3)]
    aa=str(Seq(seq).translate())
    good=0
    eligible=0
    for codon,a in zip(codons,aa):
        if a in pref:
            eligible+=1
            if codon==pref[a]:
                good+=1
    return good/eligible if eligible else 0.0

def find_sites(seq):
    hits=[]
    for name,motif in RESTRICTION_SITES.items():
        pos=seq.find(motif)
        while pos>=0:
            hits.append((name,pos+1,motif))
            pos=seq.find(motif,pos+1)
    return hits

def _candidate_codons(aa, host, current):
    pref=PREFERRED[host].get(aa,current)
    candidates=[pref]+[c for c in AA_TO_CODONS.get(aa,[current]) if c!=pref]
    # keep current as fallback
    if current not in candidates:
        candidates.append(current)
    return candidates

def _local_penalty(seq, target_gc=(40,65)):
    p=0.0
    gc=gc_percent(seq)
    lo,hi=target_gc
    if gc<lo:p+=(lo-gc)*1.5
    if gc>hi:p+=(gc-hi)*1.5
    # homopolymers and long simple repeats
    for b in "ACGT":
        if b*6 in seq:p+=12
        elif b*5 in seq:p+=5
    if re.search(r"(.{2,6})\1\1",seq):
        p+=8
    return p


def classify_change_category(codon_index, original_codon, optimized_codon,
                             removed_site_positions=None, five_prime_codons=20):
    if original_codon == optimized_codon:
        return None
    pos1 = codon_index*3 + 1
    if removed_site_positions:
        for start,end in removed_site_positions:
            if not (pos1+2 < start or pos1 > end):
                return "restriction_site_correction"
    if codon_index < five_prime_codons:
        return "five_prime_adaptation"
    return "codon_optimization"

def build_change_log(original, optimized, protein, removed_sites=None, five_prime_codons=20):
    removed_site_positions=[]
    for name,pos,motif in removed_sites or []:
        removed_site_positions.append((pos, pos+len(motif)-1))

    changes=[]
    for i in range(0, min(len(original),len(optimized)), 3):
        o=original[i:i+3]
        n=optimized[i:i+3]
        if o==n:
            continue
        codon_index=i//3
        aa=protein[codon_index] if codon_index < len(protein) else "X"
        category=classify_change_category(
            codon_index,o,n,removed_site_positions,five_prime_codons=five_prime_codons
        )
        reason={
            "five_prime_adaptation":"5' host-adaptation / early-coding-region optimization",
            "restriction_site_correction":"restriction-site or motif correction",
            "codon_optimization":"host codon optimization",
        }.get(category,"sequence optimization")
        changes.append({
            "start":i,
            "end":i+3,
            "position_1based":i+1,
            "codon_number":codon_index+1,
            "original":o,
            "final":n,
            "category":category,
            "reason":reason,
            "amino_acid":aa,
            "protein_changed":False,
        })
    return changes


def replace_disfavored_codons_only(seq, host, five_prime_codons=20):
    """
    Conservative recoding mode: only replace codons that are not the host-preferred
    synonymous codon in the first coding region or when an extreme local sequence
    penalty is detected. This is a transparent heuristic, not a formal rare-codon database.
    """
    seq=clean_cds(seq)
    if len(seq)%3:
        raise ValueError("CDS length must be divisible by 3.")
    protein=translate_cds(seq)
    codons=[seq[i:i+3] for i in range(0,len(seq),3)]
    pref=PREFERRED[host]
    out=[]
    for i,(codon,aa) in enumerate(zip(codons,protein)):
        preferred=pref.get(aa,codon)
        use=codon
        local=("".join(out)+codon)[-45:]
        if i < five_prime_codons and codon != preferred:
            use=preferred
        elif _local_penalty(local,(35,70)) >= 10 and codon != preferred:
            use=preferred
        out.append(use)
    return "".join(out)

def optimize_disfavored_cds(seq, host, target_gc_low=40, target_gc_high=65,
                             avoid_sites=None, five_prime_codons=20):
    """Conservative host-fit mode with a complete audit trail.

    Only the existing poor-fit heuristic is applied broadly. Selected restriction
    motifs are then removed, where possible, by synonymous changes local to the motif.
    """
    seq=clean_cds(seq)
    if not seq or len(seq)%3:
        raise ValueError("CDS must contain A/C/G/T only and have a length divisible by 3.")
    protein=translate_cds(seq)
    if "*" in protein[:-1]:
        raise ValueError("CDS contains an internal stop codon.")

    avoid_sites=avoid_sites or []
    optimized=replace_disfavored_codons_only(seq,host,five_prime_codons=five_prime_codons)

    # Restriction-site cleanup is local and synonymous; it does not trigger general optimization.
    for enz in avoid_sites:
        motif=RESTRICTION_SITES.get(enz)
        if not motif:
            continue
        loops=0
        while motif in optimized and loops<20:
            loops+=1
            pos=optimized.find(motif)
            c0=max(0,pos//3-1)
            c1=min(len(seq)//3,math.ceil((pos+len(motif))/3)+1)
            changed=False
            for ci in range(c0,c1):
                aa=protein[ci]
                cur=optimized[ci*3:ci*3+3]
                for cand in _candidate_codons(aa,host,cur):
                    if cand==cur:
                        continue
                    test=optimized[:ci*3]+cand+optimized[ci*3+3:]
                    if motif not in test[max(0,pos-6):pos+len(motif)+6]:
                        optimized=test
                        changed=True
                        break
                if changed:
                    break
            if not changed:
                break

    protein2=translate_cds(optimized)
    before=find_sites(seq)
    after=find_sites(optimized)
    after_names={(n,p) for n,p,_ in after}
    removed=[x for x in before if (x[0],x[1]) not in after_names]
    warnings=[]
    final_gc=gc_percent(optimized)
    if final_gc<target_gc_low or final_gc>target_gc_high:
        warnings.append("Final sequence remains outside the selected overall GC range.")
    if protein2!=protein:
        warnings.append("Protein sequence changed — do not use this optimized sequence.")
    if any(name in avoid_sites for name,_,_ in after):
        warnings.append("One or more selected restriction sites remain; inspect before synthesis.")

    original_codons=[seq[i:i+3] for i in range(0,len(seq),3)]
    final_codons=[optimized[i:i+3] for i in range(0,len(optimized),3)]
    changed=sum(a!=b for a,b in zip(original_codons,final_codons))
    changes=build_change_log(
        seq,optimized,protein,removed_sites=removed,five_prime_codons=five_prime_codons
    )
    return OptimizationResult(
        original=seq,optimized=optimized,protein=protein,host=host,
        changed_codons=changed,total_codons=len(seq)//3,
        original_gc=gc_percent(seq),optimized_gc=final_gc,
        original_preferred_fraction=preferred_fraction(seq,host),
        optimized_preferred_fraction=preferred_fraction(optimized,host),
        protein_unchanged=(protein2==protein),warnings=warnings,
        removed_sites=removed,remaining_sites=after,changes=changes,
    )


def optimize_cds(seq, host, target_gc_low=40, target_gc_high=65,
                 avoid_sites=None, strength="Balanced"):
    seq=clean_cds(seq)
    if not seq or len(seq)%3:
        raise ValueError("CDS must contain A/C/G/T only and have a length divisible by 3.")
    protein=translate_cds(seq)
    if "*" in protein[:-1]:
        raise ValueError("CDS contains an internal stop codon.")

    avoid_sites=avoid_sites or list(RESTRICTION_SITES.keys())
    codons=[seq[i:i+3] for i in range(0,len(seq),3)]
    pref=PREFERRED[host]
    out=[]

    # Conservative keeps more original codons; Aggressive uses preferred more strongly.
    replace_weight={"Conservative":0.35,"Balanced":0.70,"Aggressive":1.0}.get(strength,0.70)

    for i,(codon,aa) in enumerate(zip(codons,protein)):
        candidates=_candidate_codons(aa,host,codon)
        best=codon
        best_score=10**9
        for cand in candidates:
            temp="".join(out)+cand
            local=temp[max(0,len(temp)-45):]
            score=_local_penalty(local,(target_gc_low,target_gc_high))

            if cand != pref.get(aa,cand):
                score += 3.5*replace_weight
            else:
                score -= 2.5*replace_weight

            # conservative bias toward original
            if cand==codon:
                score -= (1.0-replace_weight)*4.0

            # avoid forbidden motifs in recent window
            recent=temp[max(0,len(temp)-20):]
            for enz in avoid_sites:
                motif=RESTRICTION_SITES.get(enz)
                if motif and motif in recent:
                    score += 100

            if score<best_score:
                best_score=score
                best=cand
        out.append(best)

    optimized="".join(out)

    # second pass to try to silently remove selected restriction sites
    for enz in avoid_sites:
        motif=RESTRICTION_SITES.get(enz)
        if not motif:continue
        loops=0
        while motif in optimized and loops<20:
            loops+=1
            pos=optimized.find(motif)
            c0=max(0,pos//3-1)
            c1=min(len(codons),math.ceil((pos+len(motif))/3)+1)
            changed=False
            for ci in range(c0,c1):
                aa=protein[ci]
                cur=optimized[ci*3:ci*3+3]
                for cand in _candidate_codons(aa,host,cur):
                    if cand==cur:continue
                    test=optimized[:ci*3]+cand+optimized[ci*3+3:]
                    if motif not in test[max(0,pos-6):pos+len(motif)+6]:
                        optimized=test
                        changed=True
                        break
                if changed:break
            if not changed:break

    changed=sum(a!=b for a,b in zip(
        [seq[i:i+3] for i in range(0,len(seq),3)],
        [optimized[i:i+3] for i in range(0,len(optimized),3)]
    ))
    protein2=translate_cds(optimized)
    before=find_sites(seq)
    after=find_sites(optimized)
    before_names={(n,p) for n,p,_ in before}
    after_names={(n,p) for n,p,_ in after}
    removed=[x for x in before if (x[0],x[1]) not in after_names]
    warnings=[]
    if gc_percent(optimized)<target_gc_low or gc_percent(optimized)>target_gc_high:
        warnings.append("Optimized sequence remains outside the selected overall GC range.")
    if protein2!=protein:
        warnings.append("Protein sequence changed — do not use this optimized sequence.")
    if any(name in avoid_sites for name,_,_ in after):
        warnings.append("One or more selected restriction motifs remain; inspect before synthesis.")

    changes=build_change_log(seq,optimized,protein,removed_sites=removed,five_prime_codons=20)

    return OptimizationResult(
        original=seq,optimized=optimized,protein=protein,host=host,
        changed_codons=changed,total_codons=len(seq)//3,
        original_gc=gc_percent(seq),optimized_gc=gc_percent(optimized),
        original_preferred_fraction=preferred_fraction(seq,host),
        optimized_preferred_fraction=preferred_fraction(optimized,host),
        protein_unchanged=(protein2==protein),
        warnings=warnings,
        removed_sites=removed,
        remaining_sites=after,
        changes=changes
    )

def protein_properties(protein):
    protein=protein.replace("*","")
    valid="ACDEFGHIKLMNPQRSTVWY"
    cleaned="".join(a for a in protein if a in valid)
    if not cleaned:
        return {}
    pa=ProteinAnalysis(cleaned)
    aromaticity=pa.aromaticity()
    instability=pa.instability_index()
    gravy=pa.gravy()
    return {
        "length_aa":len(cleaned),
        "molecular_weight_kDa":pa.molecular_weight()/1000,
        "theoretical_pI":pa.isoelectric_point(),
        "aromaticity":aromaticity,
        "instability_index":instability,
        "gravy":gravy,
        "fraction_helix":pa.secondary_structure_fraction()[0],
        "fraction_turn":pa.secondary_structure_fraction()[1],
        "fraction_sheet":pa.secondary_structure_fraction()[2],
    }

def hydrophobic_windows(protein, window=19, threshold=1.6):
    # Kyte-Doolittle scale
    kd={"I":4.5,"V":4.2,"L":3.8,"F":2.8,"C":2.5,"M":1.9,"A":1.8,
        "G":-0.4,"T":-0.7,"S":-0.8,"W":-0.9,"Y":-1.3,"P":-1.6,
        "H":-3.2,"E":-3.5,"Q":-3.5,"D":-3.5,"N":-3.5,"K":-3.9,"R":-4.5}
    prof=[]
    for i in range(0,max(0,len(protein)-window+1)):
        frag=protein[i:i+window]
        if any(a not in kd for a in frag):continue
        score=sum(kd[a] for a in frag)/window
        prof.append((i+1,i+window,score))
    hits=[x for x in prof if x[2]>=threshold]
    # merge neighboring windows into broad hydrophobic regions
    regions=[]
    for s,e,sc in hits:
        if not regions or s>regions[-1][1]+1:
            regions.append([s,e,sc])
        else:
            regions[-1][1]=max(regions[-1][1],e)
            regions[-1][2]=max(regions[-1][2],sc)
    return prof,[tuple(x) for x in regions]

def signal_peptide_screen(protein):
    """
    Heuristic N-terminal signal-peptide screen.
    Looks for an N-terminal positively charged region followed by a hydrophobic core.
    This is NOT a replacement for SignalP.
    """
    n=protein[:35]
    if len(n)<18:return {"status":"not detected","score":0,"note":"Sequence too short for heuristic screen."}
    positive=sum(a in "KR" for a in n[:8])
    _,regions=hydrophobic_windows(n,window=15,threshold=1.3)
    has_core=any(s<=20 for s,e,sc in regions)
    score=positive + (3 if has_core else 0)
    status="possible" if score>=3 and has_core else "not detected"
    return {
        "status":status,
        "score":score,
        "note":"Heuristic only. Confirm signal peptides with a dedicated predictor such as SignalP."
    }

def expression_assessment(protein, host):
    props=protein_properties(protein)
    _,tm_regions=hydrophobic_windows(protein,window=19,threshold=1.6)
    sig=signal_peptide_screen(protein)
    risks=[]
    if len(tm_regions)>=1:
        risks.append(("Membrane-expression risk","HIGH" if len(tm_regions)>=2 else "REVIEW",
                      f"{len(tm_regions)} strong hydrophobic region(s) detected; may represent transmembrane segments."))
    else:
        risks.append(("Membrane-expression risk","LOW","No strong transmembrane-like hydrophobic region detected by the heuristic screen."))

    gravy=props.get("gravy",0)
    if gravy>0.5:
        risks.append(("Hydrophobicity / solubility","REVIEW","Grand average of hydropathy (GRAVY) suggests a relatively hydrophobic protein."))
    else:
        risks.append(("Hydrophobicity / solubility","LOW","Grand average of hydropathy (GRAVY) does not indicate strong overall hydrophobicity."))

    instability=props.get("instability_index",0)
    risks.append(("Sequence-derived stability indicator",
                  "REVIEW" if instability>40 else "LOW",
                  f"Instability index: {instability:.1f}. This is a sequence-based indicator, not a direct prediction of cellular half-life."))

    return {"properties":props,"tm_regions":tm_regions,"signal_screen":sig,"risks":risks}

def buffer_guidance(props, tm_regions, tag="None"):
    pI=props.get("theoretical_pI")
    guidance=[]
    if pI is None:
        return guidance

    # Pick a neutral working pH away from pI when feasible.
    if pI < 6.5:
        ph="7.5–8.0"
        buffer_class="Tris-HCl or phosphate"
    elif pI > 8.5:
        ph="6.5–7.5"
        buffer_class="phosphate, HEPES, or another compatible near-neutral buffer"
    else:
        ph="7.5–8.0 or a condition screened away from the pI"
        buffer_class="Tris-HCl, phosphate, or HEPES"

    guidance.append(("Suggested starting pH",ph,
                     "Keep the working pH reasonably separated from the theoretical pI when possible; experimental solubility screening is still required."))
    guidance.append(("Buffer class",buffer_class,"Starting suggestion only; final choice depends on assay and purification chemistry."))
    guidance.append(("Salt","150–300 mM NaCl","A common initial screening range for soluble proteins; optimize experimentally."))
    guidance.append(("Stabilizer","0–10% glycerol optional","Useful as a screening variable rather than a universal requirement."))

    if tag=="His6":
        guidance.append(("His-tag purification","Low imidazole during binding/wash may be considered",
                         "Exact imidazole concentration depends on resin, construct, and background binding."))
    if tm_regions:
        guidance.append(("Membrane protein note","Detergent or membrane-mimetic screening likely required",
                         "CloneOne does not select a detergent from sequence alone."))

    return guidance
