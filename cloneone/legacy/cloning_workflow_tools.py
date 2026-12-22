from __future__ import annotations

import hashlib
import html
import math
from dataclasses import dataclass, field

from cloneone.legacy.cloning_tools import ConstructResult, restriction_construct
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.primer_tools import optimize_terminal_annealing_primers
from cloneone.legacy.restriction_tools import (
    cut_positions,
    enzyme_ends_compatible,
    recognition_hits,
)
from cloneone.legacy.sequence_utils import reverse_complement, validate_dna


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


# How the frame can be put right, by what the method lets the user change. The
# construct is never corrected for them: these say what to change and clone again.
FUSION_REMEDY = {
    "primer": (
        "The {bases} base(s) that would correct it are carried by the forward primer, between "
        "the recognition site and the {subject}'s first base: amplifying with that primer gives "
        "an insert {bases} base(s) longer than the one shown here, and a clone that reads "
        "through {upstream} in frame. Clone from those primers to get it."
    ),
    "position": (
        "Moving the insertion point by {bases} base(s) would correct it, or carrying {bases} "
        "extra base(s) on the 5' end of the insert, which the assembly primer's tail can do. "
        "Either gives a clone that reads through {upstream} in frame."
    ),
    "overhang": (
        "Carrying {bases} extra base(s) on the 5' fusion overhang would correct it, or moving "
        "the insertion point by {bases}. Either gives a clone that reads through {upstream} in "
        "frame."
    ),
}
FUSION_NOTE = (
    "{site} sits inside what the vector already encodes: a {subject} placed there is translated "
    "as a fusion to {upstream}, and has to be read in that same frame. As built, the {subject} "
    "lands {shift} base(s) out of it. Nothing is added to the construct here \u2014 it is left "
    "exactly as this plan builds it, so what is shown is what the plan gives. {remedy} The "
    "sequence shown is the uncorrected one."
)
# Two more ways a payload fails to be translated as intended. Neither is an
# upstream fusion, so neither is put right by moving the payload into frame.
STOP_WARNING = (
    "Translation ends before the {subject}: an in-frame stop codon at base {where} sits "
    "between the start codon and the {subject}, so the {subject} is not translated at all."
)
STOP_NOTE = (
    "{site} leaves an in-frame stop codon at base {where}, between the start codon and the "
    "{subject}. A ribosome stops there, so the {subject} is not translated however well its "
    "own frame reads. Seventeen commercially available enzymes carry a stop codon in one of "
    "their three frames \u2014 XbaI, SpeI, NheI, AvrII and their isoschizomers all do, and they "
    "sit in most multiple cloning sites. Another site, or this one in another frame, is what "
    "fixes it: adding bases cannot, because the stop is in the sequence itself. Nothing is "
    "changed here."
)
TAG_STOPPED_WARNING = (
    "{name} is not translated: the {subject}'s own stop codon at base {where} ends translation "
    "before it."
)
TAG_STOPPED_NOTE = (
    "The vector encodes {name} after the {subject}, but the {subject} keeps its own stop codon "
    "at base {where}, and a ribosome stops there. The tag is in the construct and will not "
    "appear in the protein. Clone the {subject} without its terminal stop codon to read "
    "through into the tag.{hint} Nothing is changed here."
)
# Named only where the screen actually offers it, so the advice stays true.
STOP_CODON_HINT = " On this screen, that is the option to remove the terminal stop codon."
TAG_SHIFTED_WARNING = (
    "{name} follows the {subject} but is {shift} base(s) out of its frame, so what is read "
    "there is not that tag."
)
TAG_SHIFTED_NOTE = (
    "The vector encodes {name} after the {subject}, and translation reaches it, but it is "
    "{shift} base(s) out of the {subject}'s frame: what is read there is not the tag. The "
    "{subject}'s own length decides this, so it is corrected by cloning a {subject} whose "
    "length keeps the tag in frame, not by anything at this junction. Nothing is changed here."
)


@dataclass
class FrameWarning:
    """One thing wrong with how a finished construct would be translated."""

    kind: str
    warning: str
    note: str


FUSION_WARNING = (
    "{site} fuses the {subject} to {upstream}, and as built the {subject} is {shift} base(s) "
    "out of that frame. {bases} base(s) would correct it \u2014 the construct shown does not "
    "include them."
)


@dataclass
class FusionFrame:
    """Whether a cloning site fuses the gene to something the vector encodes.

    Nothing here changes a construct. ``bases`` is what the forward primer
    should carry to keep the gene in the vector's frame, and ``warning`` says
    so where the results are shown; the construct is built from the ends as
    they are, so what CloneOne displays stays the honest product of the two
    enzymes the user picked.
    """

    fuses: bool = False
    shift: int = 0
    bases: int = 0
    filler: str = ""
    upstream: str = ""
    site: str = ""
    note: str = ""
    warning: str = ""
    # Problems that are not an upstream fusion, so not put right by moving the
    # payload into frame: a stop codon before it, or a C-terminal tag it never
    # reaches. They are reported beside the fusion warning, not instead of it.
    extras: list = field(default_factory=list)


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
    frame_bases: str = "",
) -> str:
    """Create the sequence intended to be restriction-digested.

    ``frame_bases`` are placed between the 5' recognition site and the insert,
    where a cloning primer carries them, so a gene can be kept in the reading
    frame of whatever the vector already encodes upstream.
    """
    left, right = _enzyme_pair(left, right, mode)
    if not ENZYMES[left].get("simple_site_addition") or not ENZYMES[right].get("simple_site_addition"):
        raise ValueError("Selected enzyme is not supported for automatic conventional terminal-site addition.")
    return ((left_ladder or "").upper() + ENZYMES[left]["site"] + (frame_bases or "").upper()
            + insert.upper() + ENZYMES[right]["site"] + (right_ladder or "").upper())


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


def _map_features_to_fragment(vector_features, intervals: list[tuple[int, int]]) -> list[dict]:
    """Map source-vector annotations onto the concatenated physical digest fragment.

    Features fully retained by the selected fragment preserve their original label,
    type, qualifiers and strand.  A feature cut by the digest is retained as a
    clearly marked truncated feature instead of silently pretending it is intact.
    """
    mapped: list[dict] = []
    offsets=[]
    running=0
    for a,b in intervals:
        offsets.append((a,b,running))
        running += max(0,b-a)

    for feature in vector_features or []:
        source_parts=feature.get("parts") or [{
            "start":feature.get("start",0),"end":feature.get("end",0),"strand":feature.get("strand",0)
        }]
        mapped_parts=[]
        source_len=0
        retained_len=0
        for part in source_parts:
            fs=int(part.get("start",0) or 0); fe=int(part.get("end",0) or 0)
            if fe<=fs:
                continue
            source_len += fe-fs
            for a,b,offset in offsets:
                lo=max(fs,a); hi=min(fe,b)
                if hi<=lo:
                    continue
                ms=offset+(lo-a); me=offset+(hi-a)
                retained_len += me-ms
                mapped_parts.append({
                    "start":ms,"end":me,
                    "strand":int(part.get("strand",feature.get("strand",0)) or 0),
                })
        if not mapped_parts:
            continue
        truncated=retained_len < source_len
        out=dict(feature)
        out["parts"]=mapped_parts
        out["start"]=min(x["start"] for x in mapped_parts)
        out["end"]=max(x["end"] for x in mapped_parts)
        label=str(out.get("label") or out.get("type") or "feature")
        if truncated and "truncated" not in label.lower():
            out["label"]=label+" [truncated]"
            quals={k:list(v) if isinstance(v,list) else [v] for k,v in (out.get("qualifiers") or {}).items()}
            quals.setdefault("note",[]).append("Feature was truncated by the selected restriction digest fragment.")
            out["qualifiers"]=quals
        mapped.append(out)
    return mapped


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
        "source_intervals": list(intervals),
        "features": _map_features_to_fragment(vector_features, intervals),
        "feature_labels": labels,
        "ori_hits": ori_hits,
        "marker_hits": marker_hits,
        "recommended": False,
        "recommendation_reason": "",
    }


def _rebuilds_site(one: str, other: str) -> bool:
    """Would ligating these two ends write the recognition sequence back?

    Two ends reform a site when they were cut from the same recognition
    sequence, which is why isoschizomers are compared by their site and not by
    their name.  Ends that are merely compatible do not: XhoI and SalI both
    leave a TCGA overhang, but joining them gives a hybrid that is neither.
    """
    first, second = ENZYMES.get(one), ENZYMES.get(other)
    if not first or not second:
        return False
    return str(first["site"]).upper() == str(second["site"]).upper()


def _ligation_orientation(fragment: dict, digest: RestrictionDigestPreview) -> dict:
    """Resolve a physical dsDNA fragment into a sequence orientation for ligation.

    A restriction fragment is double stranded, so the stored sequence's ``start``
    and ``end`` labels are not a biological requirement. CloneOne evaluates both
    sequence representations and chooses the one that places matching enzyme ends
    together while keeping the prepared GOI in its designed 5′→3′ orientation.

    Where both representations would ligate, the one that writes the recognition
    sequences back is preferred.  Blunt ends make that choice matter: they are
    all mutually compatible, so the first representation tried always ligates,
    but joining an EcoRV end to a SmaI end abolishes both sites and inverts the
    GOI, where pairing each end with its own enzyme keeps both and the designed
    orientation.
    """
    if fragment["start_enzyme"] == "linear-end" or fragment["end_enzyme"] == "linear-end":
        return {
            "ok": False,
            "orientation": "",
            "sequence": fragment.get("sequence", ""),
            "messages": ["The selected linear-vector fragment does not carry two restriction-generated ends required by this circular ligation model."],
        }

    left_end, right_end = digest.insert_start_enzyme, digest.insert_end_enzyme
    candidates = []
    for orientation, vector_left, vector_right in (
        ("forward", fragment["end_enzyme"], fragment["start_enzyme"]),
        ("reverse-complement", fragment["start_enzyme"], fragment["end_enzyme"]),
    ):
        if not (enzyme_ends_compatible(vector_left, left_end) and enzyme_ends_compatible(right_end, vector_right)):
            continue
        rebuilt = int(_rebuilds_site(vector_left, left_end)) + int(_rebuilds_site(right_end, vector_right))
        candidates.append((rebuilt, orientation, vector_left, vector_right))

    if candidates:
        # Most sites rebuilt wins; a tie keeps the fragment as it is stored.
        rebuilt, orientation, vector_left, vector_right = max(
            candidates, key=lambda row: (row[0], row[1] == "forward")
        )
        sequence = (
            fragment["sequence"]
            if orientation == "forward"
            else reverse_complement(fragment["sequence"])
        )
        messages = []
        if rebuilt < 2:
            messages.append(
                f"The ligatable ends available on fragment {fragment['id']} do not write both "
                f"recognition sequences back, so the product cannot be cut out again with "
                f"{left_end} and {right_end}. Ends of this chemistry also fix no orientation, "
                f"so the GOI may be inserted either way round."
            )
        return {
            "ok": True,
            "orientation": orientation,
            "sequence": sequence,
            "vector_left_enzyme": vector_left,
            "vector_right_enzyme": vector_right,
            "left_pair": (vector_left, left_end),
            "right_pair": (right_end, vector_right),
            "sites_rebuilt": rebuilt,
            "messages": messages,
        }

    return {
        "ok": False,
        "orientation": "",
        "sequence": fragment["sequence"],
        "messages": [
            f"Neither orientation of vector fragment {fragment['id']} provides both required ligation pairs "
            f"({digest.insert_start_enzyme} ↔ {digest.insert_start_enzyme} and "
            f"{digest.insert_end_enzyme} ↔ {digest.insert_end_enzyme})."
        ],
    }


def _recommend_backbone(fragments: list[dict], insert_start_enzyme: str, insert_end_enzyme: str) -> str:
    if not fragments:
        return ""

    shell = RestrictionDigestPreview(
        True, "", insert_start_enzyme=insert_start_enzyme, insert_end_enzyme=insert_end_enzyme
    )

    def ligatable(fragment):
        return bool(_ligation_orientation(fragment, shell).get("ok"))

    recommended = max(
        fragments,
        key=lambda f: (ligatable(f), bool(f["ori_hits"]), f["marker_hits"], f["length"]),
    )
    if ligatable(recommended) and recommended["ori_hits"]:
        reason = "Recommended because this physical fragment has compatible restriction ends (allowing either dsDNA sequence orientation) and contains origin/replication evidence; selectable-marker evidence and size were secondary criteria."
    elif ligatable(recommended) and recommended["marker_hits"]:
        reason = "Recommended because this physical fragment has compatible restriction ends and retains selectable-marker/backbone evidence; size was secondary."
    elif ligatable(recommended):
        reason = "Recommended because this physical fragment can ligate to both prepared-GOI ends. With no origin/marker evidence available, the largest ligatable fragment was preferred."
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
    resolved = _ligation_orientation(fragment, digest)
    return bool(resolved.get("ok")), list(resolved.get("messages") or [])


def _insert_cut_on_its_other_strand(digest: RestrictionDigestPreview) -> str:
    """The digested insert, sliced at its bottom-strand cut boundaries.

    A digested piece is held as the slice between its *top-strand* cut
    boundaries, and the two strands of a sticky end are not cut at the same
    base: NdeI (``CA^TATG``) is offset by two, XhoI (``C^TCGAG``) by four. An
    insert that goes into the backbone the other way round is therefore paired
    against the backbone's bottom strand, and has to be sliced on its own
    bottom strand to match. Slicing both the same way duplicates the overhang
    at one junction and deletes it at the other, which destroys both
    recognition sites and shifts the reading frame. The offset is zero for
    blunt enzymes, so this returns the same slice for them.
    """
    prepared = digest.prepared_insert or ""
    cuts = [int(position) - 1 for position in digest.insert_cut_positions]
    if not prepared or len(cuts) != 2:
        return digest.digested_insert
    boundaries: list[int] = []
    enzymes = (digest.insert_start_enzyme, digest.insert_end_enzyme)
    for top_cut, enzyme in zip(sorted(cuts), enzymes, strict=True):
        bottom = next(
            (
                int(pair["bottom"])
                for hit in recognition_hits(prepared, enzyme, False)
                for pair in hit["cuts"]
                if pair.get("top") == top_cut and pair.get("bottom") is not None
            ),
            None,
        )
        if bottom is None or not 0 <= bottom <= len(prepared):
            return digest.digested_insert
        boundaries.append(bottom)
    first, second = sorted(boundaries)
    return prepared[first:second]


def _parent_origin_in_fragment(fragment: dict) -> int | None:
    """Where the parent vector's first base sits inside this fragment's sequence.

    A fragment is a run of the vector, or two runs where it crosses the origin,
    and ``source_intervals`` lists them in the order the sequence holds them.
    The vector's first base is in the fragment only when one of those runs
    starts at it; a backbone that does not carry it has no parent numbering to
    inherit, and ``None`` says so.
    """
    running = 0
    for start, end in fragment.get("source_intervals") or ():
        span = max(0, int(end) - int(start))
        if int(start) == 0 and span:
            return running
        running += span
    return None


def _rotated_features(features: list[dict], offset: int, length: int) -> list[dict]:
    """Move fragment-relative features onto a construct rotated by ``offset``.

    A feature that crosses the rotated origin is kept as the two stretches it
    really covers, not as one run from its lowest base to its highest, which
    would claim it spans nearly the whole plasmid.
    """
    if not offset:
        return [dict(feature) for feature in features or []]
    out: list[dict] = []
    for feature in features or []:
        source = feature.get("parts") or [{
            "start": feature.get("start", 0),
            "end": feature.get("end", 0),
            "strand": feature.get("strand", 0),
        }]
        parts: list[dict] = []
        for part in source:
            first = int(part.get("start", 0) or 0)
            last = int(part.get("end", 0) or 0)
            if last <= first:
                continue
            strand = int(part.get("strand", feature.get("strand", 0)) or 0)
            moved = (first - offset) % length
            finish = moved + (last - first)
            if finish <= length:
                parts.append({"start": moved, "end": finish, "strand": strand})
                continue
            pieces = [
                {"start": moved, "end": length, "strand": strand},
                {"start": 0, "end": finish - length, "strand": strand},
            ]
            # Parts are held in the order the feature is read, so a feature on
            # the lower strand is read from the piece after the origin.
            if strand == -1:
                pieces.reverse()
            parts.extend(pieces)
        if not parts:
            continue
        moved_feature = dict(feature)
        moved_feature["parts"] = parts
        moved_feature["start"] = min(piece["start"] for piece in parts)
        moved_feature["end"] = max(piece["end"] for piece in parts)
        out.append(moved_feature)
    return out


def ligate_selected_restriction_fragment(digest: RestrictionDigestPreview, fragment_id: str) -> ConstructResult:
    """Create an intentionally rough, unannotated circular ligation product.

    The construct is written in the parent vector's own frame: the selected
    backbone fragment is kept exactly as the vector stores it, and the GOI is
    written on whichever strand the chosen pair of ends puts it. The sequence is
    then turned so that the vector's first base is the construct's first base,
    which is what a cloned plasmid is conventionally numbered by — upstream of
    the insertion every coordinate is the vector's own, and downstream they
    shift by the change in size. It also keeps both junctions away from the
    origin, where a recognition site split across base 1 is hard to read.

    Where the gene runs against the vector's numbering, as it does in pET-26b(+)
    and the other pET vectors, the GOI is annotated on the lower strand. That is
    what the molecule is: the plasmid cannot both keep its own numbering and
    carry the gene on its upper strand.
    """
    fragment = next((f for f in digest.vector_fragments if f["id"] == fragment_id), None)
    if not fragment:
        return ConstructResult(False, "Select a valid digested vector fragment.")
    resolved = _ligation_orientation(fragment, digest)
    if not resolved.get("ok"):
        return ConstructResult(False, " ".join(resolved.get("messages") or []))

    backbone = fragment["sequence"]
    reversed_insert = resolved["orientation"] == "reverse-complement"
    # A fragment is stored as the slice between its top-strand cut boundaries.
    # The partner that goes in the other way round has to be sliced at its
    # bottom-strand boundaries instead, because the two strands of a sticky end
    # are not cut at the same base: slicing both the same way duplicates the
    # overhang at one junction and deletes it at the other, which destroys both
    # recognition sites and shifts the reading frame.
    insert = (
        reverse_complement(_insert_cut_on_its_other_strand(digest))
        if reversed_insert
        else digest.digested_insert
    )
    insert_strand = -1 if reversed_insert else 1
    seq = backbone + insert
    lj = len(backbone)
    rj = len(seq)
    features = list(fragment.get("features") or [])

    origin = _parent_origin_in_fragment(fragment)
    if origin:
        seq = seq[origin:] + seq[:origin]
        lj -= origin
        rj -= origin
        features = _rotated_features(features, origin, len(seq))

    numbering_note = (
        "The construct is numbered from the parent vector's first base, so coordinates up to the insertion point are the vector's own and those after it shift by the change in size."
        if origin is not None
        else "The selected backbone does not carry the parent vector's first base, so the vector's numbering cannot be inherited and the construct is numbered from the backbone's own first base."
    )
    orientation_note = (
        f"The chosen pair of ends places the GOI on the lower strand of the vector's own numbering, which is how {digest.insert_start_enzyme}/{digest.insert_end_enzyme} cloning into a vector whose cassette runs against its numbering comes out."
        if reversed_insert
        else "The GOI reads forward on the vector's own numbering."
    )
    notes = [
        f"Backbone fragment {fragment_id} was selected manually for ligation.",
        numbering_note,
        orientation_note,
        f"Junction 1: {resolved['left_pair'][0]} vector end ↔ {resolved['left_pair'][1]} GOI end.",
        f"Junction 2: {resolved['right_pair'][0]} GOI end ↔ {resolved['right_pair'][1]} vector end.",
        *(resolved.get("messages") or ()),
        "This first-pass ligation output is deliberately unannotated. Continue to Final Cloned Annotation and Review to annotate and verify the expected construct.",
    ]
    return ConstructResult(True, "Rough circular restriction-ligation product generated.", seq, insert, lj, rj, notes, features, {
        "method": "restriction",
        "rough_unannotated": True,
        "source_vector_annotations_retained": len(features),
        "backbone_fragment_id": fragment_id,
        "backbone_sequence_orientation": resolved["orientation"],
        "insert_strand": insert_strand,
        "parent_numbering": origin is not None,
        "parent_origin_offset": origin,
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


def frame_bases_for_fusion(
    vector,
    insert,
    left,
    right=None,
    mode="double",
    left_ladder="",
    right_ladder="",
    circular=True,
    vector_features=None,
    subject="gene",
    hint="",
) -> FusionFrame:
    """Work out what keeps the insert in the frame the vector already reads.

    Some cloning sites sit inside something the vector itself encodes. In
    pET-26b(+) the NcoI site lies downstream of the pelB leader, so a gene
    cloned there is translated as a fusion to that leader and has to share its
    frame; the NdeI site upstream of it removes the leader instead, and a gene
    cloned there begins its own protein. Which of the two a pair of enzymes
    gives is a property of the vector, not something the user should have to
    work out, so it is worked out here.

    The construct is built once with nothing added, and read the way a ribosome
    would read it. If the gene lands out of the frame translation begins in,
    the bases that would fix it are returned, to be carried by the forward
    primer's tail, together with the warning to show beside the results. The
    construct itself is never corrected: it is what the chosen ends give, and
    silently padding it would hide the choice the user is making. No fusion is
    invented either - a gene that starts its own protein needs no bases and
    gets none.

    ``subject`` is what the payload is called in the warning, so the RNA screen
    can say cassette where the CDS screen says gene.
    """

    from cloneone.services.frame_integrity import check_frame_integrity

    try:
        trial = digest_restriction_plan(
            vector,
            prepare_insert_with_restriction_sites(
                insert, left, right, mode, left_ladder, right_ladder, ""
            ),
            left,
            right,
            mode,
            circular,
            vector_features,
        )
        if not trial.success or not trial.recommended_fragment_id:
            return FusionFrame()
        clone = ligate_selected_restriction_fragment(trial, trial.recommended_fragment_id)
        check = check_frame_integrity(clone.sequence, clone.features, gene_sequence=insert)
    except (ValueError, KeyError, IndexError):
        # A plan that cannot be built at all is not this function's business to
        # report: the checks the screen already runs say what is wrong with it.
        return FusionFrame()

    return _fusion_from_check(
        check, site=f"The {_enzyme_pair(left, right, mode)[0]} site", subject=subject,
        remedy="primer", hint=hint,
    )


def _extra_warnings(check, *, site: str, subject: str, hint: str = "") -> list[FrameWarning]:
    """What else would stop this construct being translated as intended.

    Neither of these is an upstream fusion. A stop codon between the start
    codon and the payload ends translation whatever frame the payload is in,
    and a C-terminal tag is reached only when the payload's own stop codon is
    out of the way and its length keeps the tag in frame.
    """

    extras: list[FrameWarning] = []
    if check.stop_before_gene:
        where = check.stop_before_gene
        extras.append(
            FrameWarning(
                "stop-before-payload",
                STOP_WARNING.format(subject=subject, where=where),
                STOP_NOTE.format(site=site, subject=subject, where=where),
            )
        )
    for element in check.elements:
        if not element.after_gene:
            continue
        if check.gene_keeps_stop:
            # The payload's own stop codon, in the plasmid's numbering: at the
            # high end of the gene when it reads with the numbering, and at the
            # low end when it reads against it, as a pET cassette does.
            where = (
                (check.gene_end or 0) - 2
                if check.strand == 1
                else (check.gene_start or 0) + 1
            )
            extras.append(
                FrameWarning(
                    "c-terminal-tag",
                    TAG_STOPPED_WARNING.format(
                        name=element.name, subject=subject, where=where
                    ),
                    TAG_STOPPED_NOTE.format(
                        name=element.name, subject=subject, where=where, hint=hint
                    ),
                )
            )
        elif not element.in_frame:
            extras.append(
                FrameWarning(
                    "c-terminal-tag",
                    TAG_SHIFTED_WARNING.format(
                        name=element.name, subject=subject, shift=element.shift
                    ),
                    TAG_SHIFTED_NOTE.format(
                        name=element.name, subject=subject, shift=element.shift
                    ),
                )
            )
    return extras


def _fusion_from_check(
    check, *, site: str, subject: str, remedy: str, hint: str = ""
) -> FusionFrame:
    """Turn a frame-integrity result into the warnings to show, or nothing."""

    extras = _extra_warnings(check, site=site, subject=subject, hint=hint)
    upstream = next(
        (e.name for e in reversed(check.elements) if e.in_frame and not e.after_gene), ""
    )
    # A shift measured against a chance initiator in an unannotated vector
    # would warn about a partner it cannot name, which tells the user nothing
    # they can act on. The extras stand on their own either way.
    if not check.shift or not upstream:
        return FusionFrame(extras=extras)
    parts = {
        "bases": check.bases_to_add,
        "shift": check.shift,
        "upstream": upstream,
        "subject": subject,
        "site": site,
    }
    return FusionFrame(
        fuses=True,
        shift=check.shift,
        bases=check.bases_to_add,
        filler=check.filler or "G" * check.bases_to_add,
        upstream=upstream,
        site=site,
        note=FUSION_NOTE.format(
            remedy=FUSION_REMEDY[remedy].format(**parts), **parts
        ),
        warning=FUSION_WARNING.format(**parts),
        extras=extras,
    )


def fusion_frame_in_construct(
    sequence,
    features,
    insert,
    *,
    site="This insertion point",
    subject="gene",
    remedy="position",
    hint="",
) -> FusionFrame:
    """Read a finished construct and say whether its payload is out of frame.

    The same question as :func:`frame_bases_for_fusion` asks of a restriction
    plan, asked of a construct that already exists however it was built. The
    overlap and Type IIS engines place the payload wherever they are pointed,
    so there the frame turns on the insertion point rather than on a pair of
    cut ends - and a point one base out gives exactly the same frameshift that
    the wrong cloning site does. Nothing is changed here either.
    """

    from cloneone.services.frame_integrity import check_frame_integrity

    try:
        check = check_frame_integrity(sequence, features, gene_sequence=insert)
    except (ValueError, KeyError, IndexError):
        return FusionFrame()
    return _fusion_from_check(check, site=site, subject=subject, remedy=remedy, hint=hint)


def _enzyme_color(name: str) -> str:
    """Return a stable color for an enzyme identity across digest/ligation views."""
    palette = ("#f59e0b", "#8b5cf6", "#ef4444", "#06b6d4", "#ec4899", "#84cc16", "#f97316", "#6366f1")
    idx = int(hashlib.sha1(name.encode("utf-8"), usedforsecurity=False).hexdigest()[:8], 16) % len(palette)
    return palette[idx]


def _junction_shape_svg(x: int, y_top: int, enzyme: str, side: str) -> str:
    """Render a two-strand blunt/sticky restriction-ligation junction."""
    meta = ENZYMES.get(enzyme, {})
    end_type = meta.get("end_type", "unknown")
    overhang = html.escape(meta.get("overhang") or "")
    site_color = _enzyme_color(enzyme)
    y1, y2 = y_top, y_top + 18

    if side == "left":
        if end_type == "5' overhang":
            joint = f'''<line x1="{x-22}" y1="{y1}" x2="{x+8}" y2="{y1}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-8}" y1="{y2}" x2="{x+22}" y2="{y2}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-8}" y1="{y1}" x2="{x-8}" y2="{y2}" stroke="{site_color}" stroke-width="2" stroke-dasharray="2 2"/>'''
        elif end_type == "3' overhang":
            joint = f'''<line x1="{x-8}" y1="{y1}" x2="{x+22}" y2="{y1}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-22}" y1="{y2}" x2="{x+8}" y2="{y2}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x+8}" y1="{y1}" x2="{x+8}" y2="{y2}" stroke="{site_color}" stroke-width="2" stroke-dasharray="2 2"/>'''
        else:
            joint = f'''<line x1="{x-18}" y1="{y1}" x2="{x+18}" y2="{y1}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-18}" y1="{y2}" x2="{x+18}" y2="{y2}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x}" y1="{y1-5}" x2="{x}" y2="{y2+5}" stroke="{site_color}" stroke-width="3"/>'''
    else:
        if end_type == "5' overhang":
            joint = f'''<line x1="{x-8}" y1="{y1}" x2="{x+22}" y2="{y1}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-22}" y1="{y2}" x2="{x+8}" y2="{y2}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x+8}" y1="{y1}" x2="{x+8}" y2="{y2}" stroke="{site_color}" stroke-width="2" stroke-dasharray="2 2"/>'''
        elif end_type == "3' overhang":
            joint = f'''<line x1="{x-22}" y1="{y1}" x2="{x+8}" y2="{y1}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-8}" y1="{y2}" x2="{x+22}" y2="{y2}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-8}" y1="{y1}" x2="{x-8}" y2="{y2}" stroke="{site_color}" stroke-width="2" stroke-dasharray="2 2"/>'''
        else:
            joint = f'''<line x1="{x-18}" y1="{y1}" x2="{x+18}" y2="{y1}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x-18}" y1="{y2}" x2="{x+18}" y2="{y2}" stroke="{site_color}" stroke-width="5"/>
<line x1="{x}" y1="{y1-5}" x2="{x}" y2="{y2+5}" stroke="{site_color}" stroke-width="3"/>'''

    chemistry = end_type + ((f" • {overhang}") if overhang else "")
    return joint + (
        f'<text x="{x}" y="{y2+27}" text-anchor="middle" font-size="11" fill="{site_color}" font-weight="700">{html.escape(enzyme)}</text>'
        f'<text x="{x}" y="{y2+42}" text-anchor="middle" font-size="10" fill="#64748b">{html.escape(chemistry)}</text>'
    )


def restriction_digest_svg(digest: RestrictionDigestPreview, fragment_id: str, stage: str = "digest") -> str:
    """Render a dsDNA digest alignment or a true restriction-junction ligation view."""
    fragment = next((f for f in digest.vector_fragments if f["id"] == fragment_id), None)
    if not fragment:
        return ""
    resolved = _ligation_orientation(fragment, digest)
    if not resolved.get("ok"):
        return '<div style="font-family:system-ui;color:#b91c1c">The selected fragment cannot be oriented to provide both required ligation ends.</div>'

    vector_color = "#2563eb"
    insert_color = "#16a34a"
    left_enzyme = digest.insert_start_enzyme
    right_enzyme = digest.insert_end_enzyme
    left_color = _enzyme_color(left_enzyme)
    right_color = _enzyme_color(right_enzyme)
    orientation = "reverse-complemented for ligation" if resolved["orientation"] == "reverse-complement" else "forward sequence representation"

    if stage == "ligation":
        left_joint = _junction_shape_svg(245, 116, left_enzyme, "left")
        right_joint = _junction_shape_svg(515, 116, right_enzyme, "right")
        return f'''<div style="font-family:system-ui">
<svg viewBox="0 0 760 245" width="100%" height="240" role="img" aria-label="Restriction ligation junctions shown as double-stranded DNA">
<text x="20" y="27" font-size="16" font-weight="700">Ligation junction model — actual restriction-end pairing</text>
<text x="20" y="49" font-size="12" fill="#475569">Blue = vector • green = GOI • colored joint = restriction-generated ligation site • backbone shown as {html.escape(orientation)}</text>
<line x1="45" y1="116" x2="227" y2="116" stroke="{vector_color}" stroke-width="5" stroke-linecap="round"/>
<line x1="45" y1="134" x2="227" y2="134" stroke="{vector_color}" stroke-width="5" stroke-linecap="round"/>
<line x1="263" y1="116" x2="497" y2="116" stroke="{insert_color}" stroke-width="5"/>
<line x1="263" y1="134" x2="497" y2="134" stroke="{insert_color}" stroke-width="5"/>
<line x1="533" y1="116" x2="715" y2="116" stroke="{vector_color}" stroke-width="5" stroke-linecap="round"/>
<line x1="533" y1="134" x2="715" y2="134" stroke="{vector_color}" stroke-width="5" stroke-linecap="round"/>
{left_joint}
{right_joint}
<text x="74" y="92" font-size="12" fill="{vector_color}" font-weight="700">VECTOR</text>
<text x="355" y="92" font-size="12" fill="{insert_color}" font-weight="700">GOI</text>
<text x="626" y="92" font-size="12" fill="{vector_color}" font-weight="700">VECTOR</text>
<text x="20" y="220" font-size="11" fill="#475569">Left pair: {html.escape(resolved['left_pair'][0])} ↔ {html.escape(resolved['left_pair'][1])}   •   Right pair: {html.escape(resolved['right_pair'][0])} ↔ {html.escape(resolved['right_pair'][1])}</text>
</svg></div>'''

    return f'''<div style="font-family:system-ui">
<svg viewBox="0 0 760 270" width="100%" height="260" role="img" aria-label="Digested vector and GOI aligned by compatible restriction ends">
<text x="20" y="26" font-size="16" font-weight="700">Selected digest fragments — aligned for ligation by physical ends</text>
<text x="20" y="48" font-size="12" fill="#475569">The vector fragment may be reverse-complemented for display because a physical restriction fragment is double stranded.</text>
<text x="20" y="78" font-size="13" fill="{vector_color}">Vector {html.escape(fragment_id)} • {fragment['length']:,} bp • {html.escape(orientation)}</text>
<line x1="120" y1="98" x2="640" y2="98" stroke="{vector_color}" stroke-width="5"/>
<line x1="120" y1="116" x2="640" y2="116" stroke="{vector_color}" stroke-width="5"/>
<line x1="112" y1="92" x2="132" y2="92" stroke="{left_color}" stroke-width="5"/>
<line x1="112" y1="122" x2="132" y2="122" stroke="{left_color}" stroke-width="5"/>
<line x1="628" y1="92" x2="648" y2="92" stroke="{right_color}" stroke-width="5"/>
<line x1="628" y1="122" x2="648" y2="122" stroke="{right_color}" stroke-width="5"/>
<text x="96" y="143" font-size="11" fill="{left_color}" font-weight="700">{html.escape(resolved['vector_left_enzyme'])}</text>
<text x="620" y="143" font-size="11" fill="{right_color}" font-weight="700">{html.escape(resolved['vector_right_enzyme'])}</text>
<text x="20" y="176" font-size="13" fill="{insert_color}">Digested GOI • {len(digest.digested_insert):,} bp</text>
<line x1="120" y1="196" x2="640" y2="196" stroke="{insert_color}" stroke-width="5"/>
<line x1="120" y1="214" x2="640" y2="214" stroke="{insert_color}" stroke-width="5"/>
<line x1="112" y1="190" x2="132" y2="190" stroke="{left_color}" stroke-width="5"/>
<line x1="112" y1="220" x2="132" y2="220" stroke="{left_color}" stroke-width="5"/>
<line x1="628" y1="190" x2="648" y2="190" stroke="{right_color}" stroke-width="5"/>
<line x1="628" y1="220" x2="648" y2="220" stroke="{right_color}" stroke-width="5"/>
<text x="96" y="244" font-size="11" fill="{left_color}" font-weight="700">{html.escape(digest.insert_start_enzyme)}</text>
<text x="620" y="244" font-size="11" fill="{right_color}" font-weight="700">{html.escape(digest.insert_end_enzyme)}</text>
<text x="215" y="264" font-size="11" fill="#475569">Left pair: {html.escape(resolved['left_pair'][0])} ↔ {html.escape(resolved['left_pair'][1])}   •   Right pair: {html.escape(resolved['right_pair'][0])} ↔ {html.escape(resolved['right_pair'][1])}</text>
</svg></div>'''



def restriction_rough_circle_svg(digest: RestrictionDigestPreview, fragment_id: str) -> str:
    '''Secondary circular placement overview with junction markers at the true arc boundaries.'''
    fragment = next((f for f in digest.vector_fragments if f["id"] == fragment_id), None)
    if not fragment:
        return ""
    vector_color = "#2563eb"
    insert_color = "#16a34a"
    left_enzyme = digest.insert_start_enzyme
    right_enzyme = digest.insert_end_enzyme
    left_color = _enzyme_color(left_enzyme)
    right_color = _enzyme_color(right_enzyme)
    total = max(1, fragment["length"] + len(digest.digested_insert))
    insert_fraction = max(0.04, min(0.75, len(digest.digested_insert) / total))
    circumference = 2 * math.pi * 78
    green = circumference * insert_fraction
    blue = circumference - green

    # The green GOI arc begins at 12 o'clock (-90 degrees) and extends clockwise.
    # Both site markers must therefore sit at those two physical arc boundaries.
    cx, cy, r = 310.0, 120.0, 78.0
    start_angle = -90.0
    end_angle = start_angle + 360.0 * insert_fraction

    def radial_marker(angle_deg: float, color: str, enzyme: str, label_side: str) -> str:
        a = math.radians(angle_deg)
        x1 = cx + (r - 9) * math.cos(a)
        y1 = cy + (r - 9) * math.sin(a)
        x2 = cx + (r + 10) * math.cos(a)
        y2 = cy + (r + 10) * math.sin(a)
        xt = cx + (r + 30) * math.cos(a)
        yt = cy + (r + 30) * math.sin(a)
        anchor = "middle" if abs(math.cos(a)) < 0.25 else ("start" if math.cos(a) > 0 else "end")
        dy = -4 if label_side == "top" else 5
        return (
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="6" stroke-linecap="round"/>'
            f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.5" fill="{color}"/>'
            f'<text x="{xt:.1f}" y="{yt+dy:.1f}" text-anchor="{anchor}" font-size="11" fill="{color}" font-weight="700">{html.escape(enzyme)}</text>'
        )

    left_marker = radial_marker(start_angle, left_color, left_enzyme, "top")
    right_marker = radial_marker(end_angle, right_color, right_enzyme, "bottom")

    return f'''<div style="font-family:system-ui">
<svg viewBox="0 0 620 265" width="100%" height="255" role="img" aria-label="Secondary rough circular ligation overview">
<text x="25" y="25" font-size="15" font-weight="700">Rough circular product — secondary overview</text>
<circle cx="310" cy="120" r="78" fill="none" stroke="{vector_color}" stroke-width="12"/>
<circle cx="310" cy="120" r="78" fill="none" stroke="{insert_color}" stroke-width="12" stroke-linecap="butt" transform="rotate(-90 310 120)" stroke-dasharray="{green:.1f} {blue:.1f}"/>
{left_marker}
{right_marker}
<text x="25" y="237" font-size="11" fill="#475569">Colored radial markers are placed at the actual vector–GOI arc boundaries. Detailed sticky/blunt junction chemistry is shown in the two-strand ligation view above.</text>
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
