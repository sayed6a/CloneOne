from __future__ import annotations

from Bio.Seq import Seq

START_CODONS={"ATG"}
STOP_CODONS={"TAA","TAG","TGA"}


def window_bounds(length:int,locus_1based:int,window_bp:int)->tuple[int,int]:
    """Return a non-wrapping 0-based half-open window centered near a locus."""
    length=max(0,int(length)); window=max(1,min(int(window_bp),max(1,length)))
    if length==0:return 0,0
    locus=max(1,min(int(locus_1based),length))-1
    start=max(0,locus-window//2)
    end=min(length,start+window)
    start=max(0,end-window)
    return start,end


def translation_window(sequence:str,start0:int,end0:int,frame:int=0)->dict:
    """Translate the visible DNA window and report visible start/stop codon signals.

    Frame is global (0/1/2), so codon boundaries stay stable while the viewport moves.
    """
    seq=(sequence or "").upper(); start0=max(0,int(start0)); end0=min(len(seq),int(end0))
    frame=int(frame)%3
    first=start0 + ((frame-start0)%3)
    codons=[]; aa=[]; signals=[]
    for pos in range(first,end0-2,3):
        codon=seq[pos:pos+3]
        if len(codon)<3:break
        try:a=str(Seq(codon).translate())
        except Exception:a="?"
        aa.append(a)
        kind=""
        if codon in START_CODONS:kind="start"
        elif codon in STOP_CODONS:kind="stop"
        if kind:signals.append({"position":pos+1,"codon":codon,"aa":a,"kind":kind})
        codons.append({"position":pos+1,"codon":codon,"aa":a,"kind":kind})
    return {"first_codon_start0":first,"protein":"".join(aa),"signals":signals,"codons":codons}


def feature_label(feature:dict)->str:
    for key in ("label","name","gene","locus_tag","product"):
        v=feature.get(key)
        if v:
            if isinstance(v,(list,tuple)):v=v[0] if v else ""
            if str(v).strip():return str(v).strip()
    q=feature.get("qualifiers") or {}
    for key in ("label","gene","locus_tag","product","note"):
        v=q.get(key)
        if isinstance(v,(list,tuple)):v=v[0] if v else ""
        if v and str(v).strip():return str(v).strip()
    return str(feature.get("type") or "feature")


def features_near_locus(features:list|None,locus_1based:int)->list[dict]:
    pos=max(0,int(locus_1based)-1); out=[]
    for f in features or []:
        parts=f.get("parts") or [{"start":f.get("start",0),"end":f.get("end",0)}]
        if any(int(p.get("start",0)) <= pos < int(p.get("end",0)) for p in parts):
            out.append(f)
    return out


def apply_window_edit(cr,start0:int,old_window:str,new_window:str,edit_replace):
    """Apply a compact local sequence edit and preserve annotation coordinates.

    The unchanged prefix/suffix are removed first, so a user insertion, deletion or
    substitution is committed only across the smallest changed interval. This is
    deterministic even in repetitive coding sequence where generic diff algorithms
    can choose biologically confusing alignments.
    """
    old=(old_window or "").upper(); new=(new_window or "").upper()
    if old==new:return cr,[]
    prefix=0
    lim=min(len(old),len(new))
    while prefix<lim and old[prefix]==new[prefix]:prefix+=1
    suffix=0
    while (suffix < len(old)-prefix and suffix < len(new)-prefix
           and old[len(old)-1-suffix]==new[len(new)-1-suffix]):
        suffix+=1
    old_end=len(old)-suffix if suffix else len(old)
    new_end=len(new)-suffix if suffix else len(new)
    old_mid=old[prefix:old_end];new_mid=new[prefix:new_end]
    absolute_start=int(start0)+prefix
    absolute_end=int(start0)+old_end
    result=edit_replace(cr,absolute_start,absolute_end,new_mid)
    if not old_mid:kind="insert"
    elif not new_mid:kind="delete"
    elif len(old_mid)==len(new_mid):kind="substitute"
    else:kind="replace"
    operation={
        "type":kind,"start":absolute_start+1,"old":old_mid,"new":new_mid,
        "delta":len(new_mid)-len(old_mid),
    }
    return result,[operation]
