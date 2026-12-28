from __future__ import annotations

import re
from dataclasses import dataclass

from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Restriction import CommOnly
from Bio.Seq import Seq

from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.sequence_utils import reverse_complement


@dataclass
class RestrictionEnd:
    enzyme: str
    cut_pos: int
    end_type: str
    overhang: str


def _enzyme(name: str):
    if name not in ENZYMES:
        raise KeyError(f"Unknown commercial restriction enzyme: {name}")
    return ENZYMES[name]["enzyme"]


def cut_positions(seq: str, name: str, circular: bool = False) -> list[int]:
    """Return zero-based top-strand cut boundaries.

    Biopython's restriction search reports the first base of the downstream
    fragment using 1-based biological coordinates.  Subtracting one converts
    that value to a Python slice boundary.
    """
    if not seq:
        return []
    positions = _enzyme(name).search(Seq(seq.upper()), linear=not circular)
    return [int(pos) - 1 for pos in positions]


def restriction_sites(seq: str, name: str, circular: bool = False) -> list[int]:
    """Recognition starts, independent of cleavage and available flanking DNA."""
    return sorted({h['start'] for h in recognition_hits(seq, name, circular)})


def recognition_hits(seq: str, name: str, circular: bool = False) -> list[dict]:
    """Both-strand sites with distinct recognition intervals and cleavage boundaries.

    Cleavage is a sequence geometry calculation; methylation/activity is not inferred.
    Type IIB enzymes can produce two cleavage pairs per recognition occurrence.

    Where a degenerate site matches both strands at one position (MspJI, LpnPI, TspRI
    and TscAI in the current catalogue), both orientations are reported. Biopython's
    alternation regex credits such a position to one strand only, so this scan can
    list a cut that its search omits.
    """
    return recognition_hits_for_enzyme(seq, _enzyme(name), circular)


def recognition_hits_for_enzyme(seq: str, enzyme, circular: bool = False) -> list[dict]:
    """Recognition geometry for an explicit Biopython registry enzyme.

    The conventional cloning API above remains restricted to commercial entries.
    This helper also serves the all-enzyme mapping catalog without global mutation.
    """
    name=str(enzyme); seq=seq.upper(); motif=str(enzyme.site).upper(); n=len(seq)
    if not n or len(motif)>n:
        return []
    target=seq+seq[:len(motif)-1] if circular else seq
    rc=str(Seq(motif).reverse_complement()); out=[]
    for strand,site in [(1,motif)]+([] if rc==motif else [(-1,rc)]):
        pattern=''.join('['+ambiguous_dna_values[b]+']' for b in site)
        for match in re.finditer('(?=('+pattern+'))',target):
            start=match.start()
            if start>=n: continue
            cuts=[]
            for five,three in [('fst5','fst3'),('scd5','scd3')]:
                a,b=getattr(enzyme,five,None),getattr(enzyme,three,None)
                if a is None or b is None: continue
                top,bottom=(start+int(a), start+len(motif)+int(b)) if strand==1 else (start-int(b),start+len(motif)-int(a))
                # A boundary at 0 or n sits at the molecule end: there is no bond to break
                # inside this linear sequence, which also matches Biopython's cut set.
                supported=circular or (0<top<n and 0<bottom<n)
                low,high=min(top,bottom),max(top,bottom)
                overhang=''.join(seq[i%n] for i in range(low,high)) if supported else ''
                cuts.append({'top':top%n if circular else top,'bottom':bottom%n if circular else bottom,
                             'top_unwrapped':top,'bottom_unwrapped':bottom,'supported':supported,
                             'overhang_top_sequence':overhang,'overhang_length':abs(top-bottom)})
            out.append({'enzyme':name,'start':start,'end':start+len(motif),'strand':strand,
                        'sequence':match.group(1),'recognition_site':motif,'cuts':cuts,
                        'wraps_origin':start+len(motif)>n})
    return sorted(out,key=lambda x:(x['start'],x['strand']))


def commercial_site_scan(seq: str, circular: bool = False) -> list[dict]:
    """Scan a sequence against Biopython/REBASE's commercial-enzyme batch."""
    if not seq:
        return []
    result = CommOnly.search(Seq(seq.upper()), linear=not circular)
    rows = []
    for enzyme, positions in result.items():
        if not positions:
            continue
        name = str(enzyme)
        meta = ENZYMES.get(name)
        if not meta:
            continue
        rows.append({
            "enzyme": name,
            "site": meta["site"],
            "count": len(positions),
            "cut_positions": [int(p) for p in positions],
            "end_type": meta["end_type"],
            "overhang": meta["overhang"] or ("blunt" if meta["end_type"] == "blunt" else "sequence-dependent"),
            "simple_site_addition": bool(meta.get("simple_site_addition")),
        })
    rows.sort(key=lambda row: (row["count"], row["enzyme"]))
    return rows


def site_summary(seq: str, name: str, circular: bool = False):
    e = ENZYMES[name]
    cuts = cut_positions(seq, name, circular)
    starts = restriction_sites(seq, name, circular)
    return {
        "enzyme": name,
        "site": e["site"],
        "count": len(cuts),
        "positions": [x + 1 for x in starts],
        "cut_positions": [x + 1 for x in cuts],
        "end_type": e["end_type"],
        "overhang": e["overhang"] or ("blunt" if e["end_type"] == "blunt" else "sequence-dependent"),
    }


def unique_cut(seq: str, name: str, circular: bool = False):
    cuts = cut_positions(seq, name, circular)
    if len(cuts) == 1:
        return True, cuts[0], ""
    if not cuts:
        return False, None, f"{name} does not cut this sequence."
    return False, None, f"{name} cuts {len(cuts)} times; a unique site is required."


def make_end(name: str, cut_pos: int):
    e = ENZYMES[name]
    return RestrictionEnd(name, cut_pos, e["end_type"], e["overhang"])


def enzyme_ends_compatible(name_a: str, name_b: str) -> bool:
    """Use Biopython's restriction-end compatibility semantics."""
    try:
        return bool(_enzyme(name_a) % _enzyme(name_b))
    except Exception:  # noqa: BLE001 - Preserve the existing registry compatibility fallback.
        a = ENZYMES[name_a]
        b = ENZYMES[name_b]
        if a["end_type"] == "blunt" and b["end_type"] == "blunt":
            return True
        return bool(a["overhang"] and b["overhang"] and (a["overhang"] == b["overhang"] or reverse_complement(a["overhang"]) == b["overhang"]))


def ends_compatible(a: RestrictionEnd, b: RestrictionEnd):
    if enzyme_ends_compatible(a.enzyme, b.enzyme):
        if a.end_type == "blunt" and b.end_type == "blunt":
            return True, "Both ends are blunt and ligatable."
        ao = a.overhang or "sequence-dependent"
        bo = b.overhang or "sequence-dependent"
        return True, f"Compatible restriction ends: {a.enzyme} ({ao}) / {b.enzyme} ({bo})"
    if {a.end_type, b.end_type} == {"blunt", "5' overhang"} or {a.end_type, b.end_type} == {"blunt", "3' overhang"}:
        return False, "Sticky/blunt mismatch."
    return False, f"Incompatible restriction ends: {a.enzyme} / {b.enzyme}"
