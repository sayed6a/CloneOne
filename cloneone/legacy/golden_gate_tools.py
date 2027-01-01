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


def internal_site_rows(seq,enzyme,*,circular=False):
    """Each internal recognition site with the strand and bases it occupies.

    :func:`internal_sites` collapses both strands to a bare recognition start,
    which says how many sites block an assembly but never which bases to change.
    Domestication needs the position, the strand the site reads on and the
    matched bases, so these rows carry all three. Positions are 1-based and
    inclusive of the first recognition base.

    ``circular`` scans across the origin, matching the scan
    :func:`cloneone.legacy.cloning_tools.golden_gate_design` performs on the
    vector. A linear scan of a circular vector misses an origin-spanning site
    and lets a design reach the point of refusal with no warning beforehand.
    """
    from cloneone.legacy.restriction_tools import recognition_hits
    rows=[]
    for hit in recognition_hits(seq,enzyme,circular):
        rows.append({
            "position":hit["start"]+1,
            "end":hit["end"] if not hit["wraps_origin"] else hit["end"]-len(seq),
            "strand":hit["strand"],
            "sequence":hit["sequence"],
            "wraps_origin":bool(hit["wraps_origin"]),
        })
    return rows


def describe_internal_sites(rows):
    """Positions and strands as one compact clause, origin-spanning sites marked."""
    parts=[]
    for row in rows:
        strand="+" if row["strand"]==1 else "\u2212"
        suffix=", spanning the origin" if row["wraps_origin"] else ""
        parts.append(f"{row['position']} ({strand}{suffix})")
    return ", ".join(parts)


VECTOR_INTERNAL_SITE_NOTICE=(
    "The vector has {count} internal {enzyme} site(s) at {sites}; select another enzyme "
    "or explicitly redesign its DNA."
)
INSERT_INTERNAL_SITE_NOTICE=(
    "The insert contains {count} internal {enzyme} recognition site(s) at {sites}. Current "
    "CloneOne Golden Gate design does not automate domestication; choose another enzyme or "
    "redesign the insert."
)


def internal_site_notice(rows,enzyme,*,role):
    """One blocking message naming every site, shared by the web and desktop panels.

    Both front ends render the same sentence so a user who moves between them
    reads the same positions for the same sequence.
    """
    if not rows:
        return ""
    template=VECTOR_INTERNAL_SITE_NOTICE if role=="vector" else INSERT_INTERNAL_SITE_NOTICE
    return template.format(count=len(rows),enzyme=enzyme,sites=describe_internal_sites(rows))
