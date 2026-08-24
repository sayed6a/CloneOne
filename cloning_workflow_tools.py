from __future__ import annotations

from dataclasses import dataclass, field
import html

from cloning_tools import ConstructResult, restriction_construct
from enzyme_data import ENZYMES
from primer_tools import optimize_terminal_annealing_primers
from restriction_tools import cut_positions, enzyme_ends_compatible
from sequence_utils import reverse_complement, validate_dna


@dataclass
class RestrictionPlanCheck:
    valid: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    vector_counts: dict[str, int] = field(default_factory=dict)
    insert_counts: dict[str, int] = field(default_factory=dict)


@dataclass
class PreparedInsertCheck:
    valid: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    vector_counts: dict[str, int] = field(default_factory=dict)
    prepared_counts: dict[str, int] = field(default_factory=dict)


@dataclass
class RestrictionDigestPreview:
    success: bool
    message: str
    prepared_insert: str = ""
    retained_vector: str = ""
    removed_vector: str = ""
    digested_insert: str = ""
    vector_cut_positions: list[int] = field(default_factory=list)
    insert_cut_positions: list[int] = field(default_factory=list)
    vector_fragments: list[dict] = field(default_factory=list)
    recommended_fragment_id: str = ""
    insert_start_enzyme: str = ""
    insert_end_enzyme: str = ""
    notes: list[str] = field(default_factory=list)


@dataclass
class RecombinationDesign:
    success: bool
    message: str
    construct: str = ""
    fragments: list[dict] = field(default_factory=list)
    primers: list[dict] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _enzyme_pair(left: str, right: str | None, mode: str) -> tuple[str, str]:
    if mode == "single":
        return left, left
    if not right:
        raise ValueError("A second restriction enzyme is required for double digestion.")
    return left, right


def _selected_enzymes(left: str, right: str, mode: str) -> list[str]:
    return [left] if mode == "single" else [left, right]


def validate_restriction_plan(
    vector: str,
    insert: str,
    left: str,
    right: str | None = None,
    mode: str = "double",
    circular: bool = True,
) -> RestrictionPlanCheck:
    """First-pass validation on the original vector and original GOI."""
    errors: list[str] = []
    warnings: list[str] = []

    lok, _ = validate_dna(vector)
    iok, _ = validate_dna(insert)
    if not lok:
        errors.append("A valid plasmid/vector sequence is required for restriction cloning.")
    if not iok:
        errors.append("A valid insert sequence is required for restriction cloning.")
    if errors:
        return RestrictionPlanCheck(False, errors, warnings)

    left, right = _enzyme_pair(left, right, mode)
    if left not in ENZYMES or right not in ENZYMES:
        errors.append("The selected restriction enzyme is not present in the installed commercial-enzyme registry.")
        return RestrictionPlanCheck(False, errors, warnings)
    if mode == "double" and left == right:
        errors.append("Double restriction cloning requires two different selected enzymes. Use single digestion if the same enzyme is intended at both ends.")

    enzymes = _selected_enzymes(left, right, mode)
    vector_counts: dict[str, int] = {}
    insert_counts: dict[str, int] = {}
    for enzyme in dict.fromkeys(enzymes):
        meta = ENZYMES[enzyme]
        vc = len(cut_positions(vector, enzyme, circular))
        ic = len(cut_positions(insert, enzyme, False))
        vector_counts[enzyme] = vc
        insert_counts[enzyme] = ic
        if vc == 0:
            errors.append(f"No selected restriction site found in the vector for {enzyme} ({meta['site']}). Select another restriction site.")
        elif vc > 1:
            errors.append(f"{enzyme} cuts the vector {vc} times. A unique vector site is required for this conventional restriction-cloning plan.")
        if ic:
            errors.append(f"The original insert contains {ic} internal {enzyme} site(s). Digesting the prepared insert would cut inside the insert/GOI; select another enzyme or redesign the insert.")
        if not meta.get("simple_site_addition"):
            errors.append(f"{enzyme} ({meta['site']}) is commercially detectable, but CloneOne cannot automatically create a conventional terminal-site PCR product for it. {meta.get('note','')}")

    if mode == "single":
        warnings.append("Single-enzyme cloning is non-directional unless another feature enforces orientation, and vector self-ligation is more likely than with two different incompatible ends.")
    else:
        ltype = ENZYMES[left]["end_type"]
        rtype = ENZYMES[right]["end_type"]
        if {ltype, rtype} & {"blunt"} and ltype != rtype:
            warnings.append(f"Mixed end chemistry selected: {left} produces {ltype}, whereas {right} produces {rtype}. Each vector end still pairs with the matching insert end, but blunt- and cohesive-end ligation behave differently; verify the experimental ligation conditions.")
        elif ltype == rtype == "blunt":
            warnings.append("Both selected enzymes produce blunt ends. The insert ends are ligatable but the restriction ends do not enforce orientation.")
        if enzyme_ends_compatible(left, right):
            warnings.append(f"{left} and {right} generate mutually compatible ends. This can reduce directional specificity because cross-ligation between the two selected ends may be possible.")

    return RestrictionPlanCheck(not errors, errors, warnings, vector_counts, insert_counts)


def prepare_insert_with_restriction_sites(
    insert: str,
    left: str,
    right: str | None = None,
    mode: str = "double",
    left_ladder: str = "",
    right_ladder: str = "",
) -> str:
    """Create the sequence intended to be restriction-digested."""
    left, right = _enzyme_pair(left, right, mode)
    if not ENZYMES[left].get("simple_site_addition") or not ENZYMES[right].get("simple_site_addition"):
        raise ValueError("Selected enzyme is not supported for automatic conventional terminal-site addition.")
    return (left_ladder or "").upper() + ENZYMES[left]["site"] + insert.upper() + ENZYMES[right]["site"] + (right_ladder or "").upper()


def verify_prepared_restriction_plan(
    vector: str,
    prepared_insert: str,
    left: str,
    right: str | None = None,
    mode: str = "double",
    circular: bool = True,
) -> PreparedInsertCheck:
    """Second verification after CloneOne creates the site-added GOI."""
    left, right = _enzyme_pair(left, right, mode)
    errors: list[str] = []
    warnings: list[str] = []
    vector_counts: dict[str, int] = {}
    prepared_counts: dict[str, int] = {}

    for enzyme in dict.fromkeys(_selected_enzymes(left, right, mode)):
        vc = len(cut_positions(vector, enzyme, circular))
        pc = len(cut_positions(prepared_insert, enzyme, False))
        vector_counts[enzyme] = vc
        prepared_counts[enzyme] = pc
        if vc != 1:
            errors.append(f"Second verification failed: vector has {vc} {enzyme} cut site(s); exactly one is required.")
        expected = 2 if mode == "single" else 1
        if pc != expected:
            errors.append(f"Second verification failed: prepared GOI has {pc} {enzyme} cut site(s); expected {expected}. Check for an unintended internal site or failed terminal-site addition.")

    if not enzyme_ends_compatible(left, left):
        errors.append(f"The {left}-generated vector and insert ends are not reported as compatible.")
    if mode == "double" and not enzyme_ends_compatible(right, right):
        errors.append(f"The {right}-generated vector and insert ends are not reported as compatible.")

    ltype = ENZYMES[left]["end_type"]
    rtype = ENZYMES[right]["end_type"]
    if mode == "double" and ltype != rtype:
        warnings.append(f"Prepared GOI carries mixed end types: {left} = {ltype}; {right} = {rtype}.")

    return PreparedInsertCheck(not errors, errors, warnings, vector_counts, prepared_counts)


def _feature_labels_for_intervals(vector_features, intervals: list[tuple[int, int]]) -> list[str]:
    labels: list[str] = []
    for feature in vector_features or []:
        parts = feature.get("parts") or [{"start": feature.get("start", 0), "end": feature.get("end", 0)}]
        hit = False
        for part in parts:
            fs = int(part.get("start", 0))
            fe = int(part.get("end", 0))
            for a, b in intervals:
                if max(fs, a) < min(fe, b):
                    hit = True
                    break
            if hit:
                break
        if hit:
            label = str(feature.get("label") or feature.get("type") or "feature")
            if label not in labels:
                labels.append(label)
    return labels


def _backbone_evidence(labels: list[str]) -> tuple[int, int]:
    text = " ".join(labels).lower()
    ori_terms = ("ori", "origin", "replication", "pmb1", "cole1", "p15a", "rk2", "r6k")
    marker_terms = ("amp", "bla", "kan", "cat", "chlor", "tet", "resistance", "selection", "marker")
    return sum(term in text for term in ori_terms), sum(term in text for term in marker_terms)


def _circular_fragment(vector: str, start: int, end: int) -> tuple[str, list[tuple[int, int]], bool]:
    n = len(vector)
    if start < end:
        return vector[start:end], [(start, end)], False
    return vector[start:] + vector[:end], [(start, n), (0, end)], True


def _fragment_row(fragment_id, sequence, start_cut, end_cut, start_enzyme, end_enzyme, intervals, wraps_origin, vector_features):
    labels = _feature_labels_for_intervals(vector_features, intervals)
    ori_hits, marker_hits = _backbone_evidence(labels)
    return {
        "id": fragment_id,
        "sequence": sequence,
        "length": len(sequence),
        "start_cut": start_cut,
        "end_cut": end_cut,
        "start_enzyme": start_enzyme,
        "end_enzyme": end_enzyme,
        "wraps_origin": wraps_origin,
        "feature_labels": labels,
        "ori_hits": ori_hits,
        "marker_hits": marker_hits,
        "recommended": False,
        "recommendation_reason": "",
    }


def _recommend_backbone(fragments: list[dict], insert_start_enzyme: str, insert_end_enzyme: str) -> str:
    if not fragments:
        return ""

    def ligatable(fragment):
        if fragment["start_enzyme"] == "linear-end" or fragment["end_enzyme"] == "linear-end":
            return False
        return (
            enzyme_ends_compatible(fragment["end_enzyme"], insert_start_enzyme)
            and enzyme_ends_compatible(insert_end_enzyme, fragment["start_enzyme"])
        )

    recommended = max(
        fragments,
        key=lambda f: (ligatable(f), bool(f["ori_hits"]), f["marker_hits"], f["length"]),
    )
    if ligatable(recommended) and recommended["ori_hits"]:
        reason = "Recommended because this fragment has the correct two ligatable restriction ends and contains origin/replication evidence; selectable-marker evidence and size were secondary criteria."
    elif ligatable(recommended) and recommended["marker_hits"]:
        reason = "Recommended because this fragment has the correct ligatable ends and retains selectable-marker/backbone evidence; size was secondary."
    elif ligatable(recommended):
        reason = "Recommended because this fragment has the correct restriction-end orientation for the prepared GOI. With no origin/marker evidence available, the largest ligatable fragment was preferred."
    elif recommended["ori_hits"]:
        reason = "No fragment passed the current end-compatibility test. This fragment is highlighted only because it contains origin/replication evidence; verify the digest plan manually before ligation."
    else:
        reason = "No fragment passed the current end-compatibility test. The largest fragment is shown for manual inspection, but ligation remains blocked until compatible ends are selected."
    recommended["recommended"] = True
    recommended["recommendation_reason"] = reason
    return recommended["id"]


def digest_restriction_plan(vector, prepared_insert, left, right=None, mode="double", circular=True, vector_features=None) -> RestrictionDigestPreview:
    """Generate physical digest fragments and recommend, but never force, a backbone."""
    left, right = _enzyme_pair(left, right, mode)
    second = verify_prepared_restriction_plan(vector, prepared_insert, left, right, mode, circular)
    if not second.valid:
        return RestrictionDigestPreview(False, "Second restriction-site verification failed: " + " ".join(second.errors), prepared_insert=prepared_insert)

    vc_left = cut_positions(vector, left, circular)
    vc_right = cut_positions(vector, right, circular)
    v1 = vc_left[0]
    v2 = vc_right[0]
    i_left = cut_positions(prepared_insert, left, False)
    i_right = cut_positions(prepared_insert, right, False)
    if mode == "single":
        allcuts = sorted(i_left)
        if len(allcuts) != 2:
            return RestrictionDigestPreview(False, "Prepared insert does not contain exactly two terminal copies of the selected restriction site.", prepared_insert=prepared_insert)
        i1, i2 = allcuts
    else:
        i1, i2 = i_left[0], i_right[0]
        if i1 > i2:
            i1, i2 = i2, i1
    if i1 >= i2:
        return RestrictionDigestPreview(False, "Insert digest boundaries are invalid.", prepared_insert=prepared_insert)
    digested_insert = prepared_insert[i1:i2]

    fragments: list[dict] = []
    notes = list(second.warnings)
    if mode == "single":
        seq = vector[v1:] + vector[:v1] if circular else vector
        intervals = [(v1, len(vector)), (0, v1)] if circular else [(0, len(vector))]
        fragments.append(_fragment_row("V1", seq, v1, v1, left, left, intervals, circular, vector_features))
        notes.append(f"{left} linearizes the vector at cut position {v1 + 1}.")
    elif circular:
        f1_seq, f1_int, f1_wrap = _circular_fragment(vector, v1, v2)
        f2_seq, f2_int, f2_wrap = _circular_fragment(vector, v2, v1)
        fragments = [
            _fragment_row("V1", f1_seq, v1, v2, left, right, f1_int, f1_wrap, vector_features),
            _fragment_row("V2", f2_seq, v2, v1, right, left, f2_int, f2_wrap, vector_features),
        ]
        notes.append("A circular vector cut twice produces two physical DNA fragments. CloneOne lists both and recommends a likely backbone; the user chooses the fragment used for ligation.")
    else:
        a, b = sorted((v1, v2))
        cut_to_enzyme = {v1: left, v2: right}
        pieces = [
            ("V1", vector[:a], 0, a, "linear-end", cut_to_enzyme[a], [(0, a)]),
            ("V2", vector[a:b], a, b, cut_to_enzyme[a], cut_to_enzyme[b], [(a, b)]),
            ("V3", vector[b:], b, len(vector), cut_to_enzyme[b], "linear-end", [(b, len(vector))]),
        ]
        for fid, seq, start, end, se, ee, intervals in pieces:
            if seq:
                fragments.append(_fragment_row(fid, seq, start, end, se, ee, intervals, False, vector_features))
        notes.append("The vector is marked linear, so double digestion produces up to three physical fragments. Manual fragment verification is required before using this as a circular-cloning model.")

    recommended_id = _recommend_backbone(fragments, left, right)
    recommended = next((f for f in fragments if f["id"] == recommended_id), fragments[0] if fragments else None)
    removed = ""
    if len(fragments) == 2 and recommended:
        removed = next((f["sequence"] for f in fragments if f["id"] != recommended_id), "")

    return RestrictionDigestPreview(
        True,
        "Vector and prepared GOI digest generated and independently re-verified.",
        prepared_insert=prepared_insert,
        retained_vector=recommended["sequence"] if recommended else "",
        removed_vector=removed,
        digested_insert=digested_insert,
        vector_cut_positions=[v1 + 1] if mode == "single" else [v1 + 1, v2 + 1],
        insert_cut_positions=[i1 + 1, i2 + 1],
        vector_fragments=fragments,
        recommended_fragment_id=recommended_id,
        insert_start_enzyme=left,
        insert_end_enzyme=right,
        notes=notes + ([recommended["recommendation_reason"]] if recommended and recommended.get("recommendation_reason") else []),
    )


def selected_fragment_ligation_check(digest: RestrictionDigestPreview, fragment_id: str) -> tuple[bool, list[str]]:
    fragment = next((f for f in digest.vector_fragments if f["id"] == fragment_id), None)
    if not fragment:
        return False, ["Select a valid digested vector fragment."]
    if fragment["start_enzyme"] == "linear-end" or fragment["end_enzyme"] == "linear-end":
        return False, ["The selected linear-vector fragment does not carry two restriction-generated ends required by this circular ligation model."]
    messages = []
    left_ok = enzyme_ends_compatible(fragment["end_enzyme"], digest.insert_start_enzyme)
    right_ok = enzyme_ends_compatible(digest.insert_end_enzyme, fragment["start_enzyme"])
    if not left_ok:
        messages.append(f"Vector fragment end {fragment['end_enzyme']} is not compatible with the GOI {digest.insert_start_enzyme} end.")
    if not right_ok:
        messages.append(f"GOI {digest.insert_end_enzyme} end is not compatible with vector fragment end {fragment['start_enzyme']}.")
    return left_ok and right_ok, messages


def ligate_selected_restriction_fragment(digest: RestrictionDigestPreview, fragment_id: str) -> ConstructResult:
    """Create an intentionally rough, unannotated circular ligation product."""
    ok, messages = selected_fragment_ligation_check(digest, fragment_id)
    if not ok:
        return ConstructResult(False, " ".join(messages))
    fragment = next(f for f in digest.vector_fragments if f["id"] == fragment_id)
    backbone = fragment["sequence"]
    insert = digest.digested_insert
    seq = backbone + insert
    lj = len(backbone)
    rj = len(seq)
    notes = [
        f"Backbone fragment {fragment_id} was selected manually for ligation.",
        f"Junction 1: {fragment['end_enzyme']} vector end ↔ {digest.insert_start_enzyme} GOI end.",
        f"Junction 2: {digest.insert_end_enzyme} GOI end ↔ {fragment['start_enzyme']} vector end.",
        "This first-pass ligation output is deliberately unannotated. Continue to Final Cloned Vector Review to manually annotate and verify the expected construct.",
    ]
    return ConstructResult(True, "Rough circular restriction-ligation product generated.", seq, insert, lj, rj, notes, [], {
        "method": "restriction",
        "rough_unannotated": True,
        "backbone_fragment_id": fragment_id,
        "left_enzyme": digest.insert_start_enzyme,
        "right_enzyme": digest.insert_end_enzyme,
    })


def ligate_restriction_plan(vector, prepared_insert, left, right=None, mode="double", circular=True, vector_features=None) -> ConstructResult:
    """Compatibility wrapper retained for older callers/tests.

    The v2.8 interactive restriction workflow uses explicit physical-fragment
    selection for circular plasmids.  Linear design-model callers retain the
    previous replacement behavior for backward compatibility.
    """
    if not circular:
        left, right = _enzyme_pair(left, right, mode)
        return restriction_construct(vector, prepared_insert, left, right, circular, vector_features)
    digest = digest_restriction_plan(vector, prepared_insert, left, right, mode, circular, vector_features)
    if not digest.success:
        return ConstructResult(False, digest.message)
    return ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)


def restriction_digest_svg(digest: RestrictionDigestPreview, fragment_id: str, stage: str = "digest") -> str:
    """Molecule-level SVG with enzyme identity preserved across matching ends.

    In the digest view the selected vector fragment is intentionally displayed
    in *ligation orientation*: fragment.end is drawn on the left so it aligns
    vertically with GOI.start, while fragment.start is drawn on the right so it
    aligns with GOI.end. This mirrors the two junctions used by
    ``selected_fragment_ligation_check``.
    """
    fragment = next((f for f in digest.vector_fragments if f["id"] == fragment_id), None)
    if not fragment:
        return ""

    vector_color = "#2563eb"
    insert_color = "#16a34a"
    start_color = "#f59e0b"
    end_color = start_color if digest.insert_start_enzyme == digest.insert_end_enzyme else "#8b5cf6"

    # Actual ligation pairings:
    # vector fragment END  <-> GOI START
    # GOI END             <-> vector fragment START
    vector_left_enzyme = fragment["end_enzyme"]
    vector_right_enzyme = fragment["start_enzyme"]
    vector_left_color = start_color if enzyme_ends_compatible(vector_left_enzyme, digest.insert_start_enzyme) else "#dc2626"
    vector_right_color = end_color if enzyme_ends_compatible(vector_right_enzyme, digest.insert_end_enzyme) else "#dc2626"

    if stage == "ligation":
        total = max(1, fragment["length"] + len(digest.digested_insert))
        insert_fraction = max(0.04, min(0.75, len(digest.digested_insert) / total))
        circumference = 2 * 3.14159265 * 88
        green = circumference * insert_fraction
        blue = circumference - green
        return f'''<div style="font-family:system-ui">
<svg viewBox="0 0 620 280" width="100%" height="270" role="img" aria-label="Rough ligated circular construct">
<style>@keyframes pulse{{0%,100%{{r:7;opacity:.65}}50%{{r:11;opacity:1}}}} .pulse{{animation:pulse 1.4s infinite}}</style>
<circle cx="310" cy="125" r="88" fill="none" stroke="{vector_color}" stroke-width="18"/>
<circle cx="310" cy="125" r="88" fill="none" stroke="{insert_color}" stroke-width="18" stroke-linecap="round" transform="rotate(-90 310 125)" stroke-dasharray="{green:.1f} {blue:.1f}"/>
<circle class="pulse" cx="310" cy="37" r="7" fill="{start_color}"/>
<circle class="pulse" cx="371" cy="188" r="7" fill="{end_color}"/>
<text x="30" y="28" font-size="16" font-weight="700">Rough circular ligation — unannotated</text>
<text x="30" y="224" font-size="14" fill="{vector_color}">■ Vector backbone {html.escape(fragment_id)} ({fragment['length']:,} bp)</text>
<text x="315" y="224" font-size="14" fill="{insert_color}">■ GOI ({len(digest.digested_insert):,} bp)</text>
<text x="30" y="248" font-size="13" fill="{start_color}">● {html.escape(vector_left_enzyme)} ↔ {html.escape(digest.insert_start_enzyme)}</text>
<text x="315" y="248" font-size="13" fill="{end_color}">● {html.escape(digest.insert_end_enzyme)} ↔ {html.escape(vector_right_enzyme)}</text>
<text x="30" y="270" font-size="12" fill="#475569">Junction colors are carried directly from the confirmed digest ends.</text>
</svg></div>'''

    return f'''<div style="font-family:system-ui">
<svg viewBox="0 0 760 255" width="100%" height="245" role="img" aria-label="Digested vector and insert fragments aligned by ligation-compatible ends">
<style>@keyframes dash{{to{{stroke-dashoffset:-18}}}} .match{{stroke-dasharray:5 5;animation:dash 1.2s linear infinite}}</style>
<text x="20" y="26" font-size="16" font-weight="700">Actual selected digest fragments — aligned for ligation</text>
<text x="20" y="49" font-size="12" fill="#475569">Vector is displayed in ligation orientation so matching restriction ends sit directly above one another.</text>
<text x="20" y="78" font-size="14">Vector {html.escape(fragment_id)} • {fragment['length']:,} bp</text>
<line x1="120" y1="98" x2="640" y2="98" stroke="{vector_color}" stroke-width="14" stroke-linecap="round"/>
<rect x="108" y="86" width="22" height="24" rx="4" fill="{vector_left_color}"/>
<rect x="630" y="86" width="22" height="24" rx="4" fill="{vector_right_color}"/>
<text x="72" y="130" font-size="12" fill="{vector_left_color}">{html.escape(vector_left_enzyme)}</text>
<text x="620" y="130" font-size="12" fill="{vector_right_color}">{html.escape(vector_right_enzyme)}</text>
<text x="20" y="166" font-size="14">Digested GOI • {len(digest.digested_insert):,} bp</text>
<line x1="120" y1="186" x2="640" y2="186" stroke="{insert_color}" stroke-width="14" stroke-linecap="round"/>
<rect x="108" y="174" width="22" height="24" rx="4" fill="{start_color}"/>
<rect x="630" y="174" width="22" height="24" rx="4" fill="{end_color}"/>
<text x="72" y="218" font-size="12" fill="{start_color}">{html.escape(digest.insert_start_enzyme)}</text>
<text x="620" y="218" font-size="12" fill="{end_color}">{html.escape(digest.insert_end_enzyme)}</text>
<line class="match" x1="119" y1="136" x2="119" y2="164" stroke="{start_color}" stroke-width="3"/>
<line class="match" x1="641" y1="136" x2="641" y2="164" stroke="{end_color}" stroke-width="3"/>
<text x="240" y="244" font-size="12" fill="#475569">Left pair: {html.escape(vector_left_enzyme)} ↔ {html.escape(digest.insert_start_enzyme)}   •   Right pair: {html.escape(digest.insert_end_enzyme)} ↔ {html.escape(vector_right_enzyme)}</text>
</svg></div>'''

def _fragment_primer_rows(fragments: list[tuple[str, str]], overlap_len: int = 18) -> list[dict]:
    """Design conceptual SOE-PCR primer pairs with adjacent-fragment tails.

    The overlap length controls only the 5′ tail taken from the adjacent fragment.
    Matched annealing regions are independently optimized with primer3-backed Tm
    scoring when available.
    """
    rows: list[dict] = []
    terminal: list[tuple[str, str]] = []
    for _name, seq in fragments:
        fwd, rev = optimize_terminal_annealing_primers(seq, target_tm=60.0, min_len=18, max_len=28)
        terminal.append((fwd, rev))

    for idx, (name, seq) in enumerate(fragments):
        fwd_ann, rev_ann = terminal[idx]
        if idx == 0:
            fwd = fwd_ann
            fwd_note = "Outermost forward primer."
        else:
            prev_seq = fragments[idx - 1][1]
            tail = prev_seq[-overlap_len:]
            fwd = tail + fwd_ann
            fwd_note = f"5′ tail contains {len(tail)} nt from the preceding fragment to create a shared overlap."

        if idx == len(fragments) - 1:
            rev = rev_ann
            rev_note = "Outermost reverse primer."
        else:
            next_seq = fragments[idx + 1][1]
            tail = reverse_complement(next_seq[:overlap_len])
            rev = tail + rev_ann
            rev_note = f"5′ tail contains {len(next_seq[:overlap_len])} nt complementary to the following fragment to create a shared overlap."

        rows.extend([
            {
                "Primer ID": f"{name}-F",
                "Fragment": name,
                "Direction": "Forward",
                "Sequence 5′→3′": fwd,
                "Annealing region": fwd_ann,
                "Junction tail": fwd[:-len(fwd_ann)] if len(fwd) > len(fwd_ann) else "",
                "Notes": fwd_note,
            },
            {
                "Primer ID": f"{name}-R",
                "Fragment": name,
                "Direction": "Reverse",
                "Sequence 5′→3′": rev,
                "Annealing region": rev_ann,
                "Junction tail": rev[:-len(rev_ann)] if len(rev) > len(rev_ann) else "",
                "Notes": rev_note,
            },
        ])
    return rows


def design_recombination_construct(
    left_arm: str,
    right_arm: str,
    payload: str = "",
    marker_sequence: str = "",
    marker_label: str = "Selection marker",
    overlap_len: int = 18,
) -> RecombinationDesign:
    left_arm = left_arm.upper()
    right_arm = right_arm.upper()
    payload = payload.upper()
    marker_sequence = marker_sequence.upper()

    for label, seq, required in [
        ("Left homology arm", left_arm, True),
        ("Right homology arm", right_arm, True),
        ("Payload/insert", payload, False),
        (marker_label, marker_sequence, False),
    ]:
        if required and not seq:
            return RecombinationDesign(False, f"{label} is required.")
        if seq:
            ok, msg = validate_dna(seq)
            if not ok:
                return RecombinationDesign(False, f"{label}: {msg}")

    fragments: list[tuple[str, str]] = [("Left-arm", left_arm)]
    if payload:
        fragments.append(("Payload", payload))
    if marker_sequence:
        fragments.append((marker_label.replace(" ", "-"), marker_sequence))
    fragments.append(("Right-arm", right_arm))

    if any(len(seq) < 18 for _name, seq in fragments):
        return RecombinationDesign(False, "Each fragment must be at least 18 bp for the current primer-design routine.")

    construct = "".join(seq for _name, seq in fragments)
    primer_rows = _fragment_primer_rows(fragments, overlap_len=overlap_len)
    fragment_rows = []
    pos = 0
    for name, seq in fragments:
        fragment_rows.append({"name": name, "start": pos, "end": pos + len(seq), "length": len(seq), "sequence": seq})
        pos += len(seq)

    notes = [
        "The joined sequence is a targeting/assembly construct; it is not automatically a plasmid.",
        f"Internal SOE-PCR primer tails use {overlap_len} nt from the adjacent fragment. This overlap setting is distinct from the biological homology-arm length used for recombination.",
        "A standard overlap-extension concept is: amplify the component fragments with overlapping primer tails, allow complementary products to extend across the junctions, then amplify the full-length joined product with the outermost primer pair. Exact cycling conditions should follow the polymerase and validated laboratory protocol rather than a fixed universal program.",
    ]
    return RecombinationDesign(True, "Recombination targeting construct generated.", construct, fragment_rows, primer_rows, notes)
