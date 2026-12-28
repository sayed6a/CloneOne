from cloneone.legacy.enzyme_data import TYPE_IIS
from cloneone.legacy.sequence_utils import find_motif, reverse_complement


def _mismatches(a,b):
    """Positional mismatch count for two equal-length overhangs."""
    return sum(x!=y for x,y in zip(a,b)) if len(a)==len(b) else None

def overhang_report(left,right):
    """Separate blocking overhang faults from lower-confidence ligation advisories.

    Blocking entries make the pair unusable as written. Advisories describe reduced
    ligation fidelity reported for Type IIS assembly (Potapov et al. 2018, NEB ligase
    fidelity data): overhangs differing by a single base can cross-ligate, and
    overhangs with no G/C pair weakly. Neither is a substitute for a full
    set-level fidelity calculation across every junction in a multi-part assembly.
    """
    left=str(left).upper();right=str(right).upper()
    blocking=[];advisory=[]
    if len(left)!=4 or len(right)!=4:blocking.append("Overhangs should be 4 nt.")
    if any(b not in "ACGT" for b in left+right):blocking.append("Overhangs must contain A/C/G/T only.")
    if blocking:  # Later comparisons assume two defined, equal-length A/C/G/T overhangs.
        return {"blocking":blocking,"advisory":advisory}
    if any(x==reverse_complement(x) for x in (left,right)):blocking.append("Palindromic overhangs can self-ligate.")
    if left==right:blocking.append("Left and right overhangs are identical.")
    if reverse_complement(left)==right:blocking.append("Left and right overhangs are reverse complements.")
    # A single-base difference still anneals well enough to join the wrong fragments.
    if _mismatches(left,right)==1:
        advisory.append(f"{left} and {right} differ by one base; near-identical overhangs frequently mis-ligate. "
                        "Choose a pair differing by at least two bases.")
    if _mismatches(left,reverse_complement(right))==1:
        advisory.append(f"{left} and the complement of {right} differ by one base; the two junctions can cross-ligate. "
                        "Choose a pair differing by at least two bases.")
    for label,overhang in (("Left",left),("Right",right)):
        if not set(overhang)&set("GC"):
            advisory.append(f"{label} overhang {overhang} has no G/C and ligates weakly; prefer one or two G/C bases.")
    return {"blocking":blocking,"advisory":advisory}

def validate_overhangs(left,right):
    """Flat warning list retained for existing callers; see :func:`overhang_report`."""
    report=overhang_report(left,right)
    return report["blocking"]+report["advisory"]

def internal_sites(seq,enzyme):
    from cloneone.legacy.restriction_tools import restriction_sites
    return [i+1 for i in restriction_sites(seq,enzyme,False)]
