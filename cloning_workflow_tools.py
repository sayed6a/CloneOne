from __future__ import annotations

from dataclasses import dataclass, field

from cloning_tools import ConstructResult, restriction_construct
from enzyme_data import ENZYMES
from primer_tools import optimize_terminal_annealing_primers
from restriction_tools import cut_positions, restriction_sites
from sequence_utils import reverse_complement, validate_dna


@dataclass
class RestrictionPlanCheck:
    valid: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    vector_counts: dict[str, int] = field(default_factory=dict)
    insert_counts: dict[str, int] = field(default_factory=dict)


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


def validate_restriction_plan(
    vector: str,
    insert: str,
    left: str,
    right: str | None = None,
    mode: str = "double",
    circular: bool = True,
) -> RestrictionPlanCheck:
    """Validate a conventional restriction-cloning plan before sequence editing.

    Vector sites must be unique because CloneOne needs an unambiguous digest.
    The unmodified insert should not contain internal copies of the selected sites;
    terminal sites can be added later as PCR-primer tails.
    """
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
    if mode == "double" and left == right:
        errors.append("Double restriction cloning requires two different selected enzymes. Use single digestion if the same enzyme is intended at both ends.")

    enzymes = [left] if mode == "single" else [left, right]
    vector_counts: dict[str, int] = {}
    insert_counts: dict[str, int] = {}
    for enzyme in dict.fromkeys(enzymes):
        vc = len(restriction_sites(vector, enzyme, circular))
        ic = len(restriction_sites(insert, enzyme, False))
        vector_counts[enzyme] = vc
        insert_counts[enzyme] = ic
        if vc == 0:
            errors.append(
                f"No selected restriction site found in the vector for {enzyme} ({ENZYMES[enzyme]['site']}). Select another restriction site or another vector-linearization strategy."
            )
        elif vc > 1:
            errors.append(
                f"{enzyme} cuts the vector {vc} times. A unique vector site is required for this restriction-cloning plan."
            )
        if ic:
            errors.append(
                f"The unmodified insert contains {ic} internal {enzyme} site(s). Digesting the prepared insert would also cut inside the insert; select another enzyme or redesign the insert."
            )

    if mode == "single":
        warnings.append(
            "Single-enzyme cloning is non-directional unless another feature enforces orientation, and vector self-ligation is more likely than with two distinct compatible ends."
        )
    else:
        l_end = ENZYMES[left].get("overhang", "")
        r_end = ENZYMES[right].get("overhang", "")
        if ENZYMES[left]["end_type"] == "blunt" and ENZYMES[right]["end_type"] == "blunt":
            warnings.append("Both selected enzymes produce blunt ends, so the insertion is not directionally constrained by cohesive ends.")
        elif l_end and r_end and (l_end == r_end or reverse_complement(l_end) == r_end):
            warnings.append("The selected enzymes generate compatible cohesive ends; directional constraint may be reduced.")

    return RestrictionPlanCheck(not errors, errors, warnings, vector_counts, insert_counts)


def prepare_insert_with_restriction_sites(
    insert: str,
    left: str,
    right: str | None = None,
    mode: str = "double",
) -> str:
    """Return the sequence-level insert after adding terminal recognition sites.

    This represents the planned insert/PCR product at the recognition-site level.
    Primer clamps/ladders are tracked separately and are not part of the final
    digested insert sequence.
    """
    left, right = _enzyme_pair(left, right, mode)
    return ENZYMES[left]["site"] + insert.upper() + ENZYMES[right]["site"]


def digest_restriction_plan(
    vector: str,
    prepared_insert: str,
    left: str,
    right: str | None = None,
    mode: str = "double",
    circular: bool = True,
) -> RestrictionDigestPreview:
    left, right = _enzyme_pair(left, right, mode)
    vc_left = cut_positions(vector, left, circular)
    vc_right = cut_positions(vector, right, circular)
    if len(vc_left) != 1 or len(vc_right) != 1:
        return RestrictionDigestPreview(False, "Vector digestion is ambiguous; each selected vector site must be unique.", prepared_insert=prepared_insert)

    v1, v2 = vc_left[0], vc_right[0]
    # Insert terminal sites can occur twice when single-enzyme cloning is used.
    i_left = cut_positions(prepared_insert, left, False)
    i_right = cut_positions(prepared_insert, right, False)
    if mode == "single":
        allcuts = sorted(i_left)
        if len(allcuts) < 2:
            return RestrictionDigestPreview(False, "Prepared insert does not contain two terminal copies of the selected restriction site.", prepared_insert=prepared_insert)
        i1, i2 = allcuts[0], allcuts[-1]
    else:
        if not i_left or not i_right:
            return RestrictionDigestPreview(False, "Prepared insert does not contain both selected terminal restriction sites.", prepared_insert=prepared_insert)
        i1, i2 = min(i_left), max(i_right)
        if i1 >= i2:
            # Try the opposite ordering if recognition sites appear in the other order.
            i1, i2 = min(i_right), max(i_left)
    if i1 >= i2:
        return RestrictionDigestPreview(False, "Insert digest boundaries are invalid.", prepared_insert=prepared_insert)

    digested_insert = prepared_insert[i1:i2]

    if mode == "single":
        # A single cut linearizes a circular vector without removing a defined stuffer.
        retained = vector[v1:] + vector[:v1] if circular else vector
        removed = ""
        notes = [f"{left} linearizes the vector at cut position {v1 + 1}."]
    elif circular and v1 > v2:
        retained = vector[v2:v1]
        removed = vector[v1:] + vector[:v2]
        notes = ["CloneOne retained the vector backbone between the selected 3′ and 5′ cut positions and treated the complementary arc as the removed fragment."]
    else:
        a, b = sorted((v1, v2))
        retained = vector[:a] + vector[b:]
        removed = vector[a:b]
        notes = ["CloneOne retained the vector sequence outside the two selected cut positions and treated the intervening sequence as the removed fragment."]

    return RestrictionDigestPreview(
        True,
        "Vector and prepared insert digest preview generated.",
        prepared_insert=prepared_insert,
        retained_vector=retained,
        removed_vector=removed,
        digested_insert=digested_insert,
        vector_cut_positions=[v1 + 1] if mode == "single" else [v1 + 1, v2 + 1],
        insert_cut_positions=[i1 + 1, i2 + 1],
        notes=notes,
    )


def ligate_restriction_plan(
    vector: str,
    prepared_insert: str,
    left: str,
    right: str | None = None,
    mode: str = "double",
    circular: bool = True,
    vector_features=None,
) -> ConstructResult:
    left, right = _enzyme_pair(left, right, mode)
    return restriction_construct(vector, prepared_insert, left, right, circular, vector_features)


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
