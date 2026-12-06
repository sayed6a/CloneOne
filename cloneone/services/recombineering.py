"""λ-Red recombineering: the fragment, the primers that make it, and the proof.

A linear fragment with homology to the chromosome at both ends will replace
what lies between those arms when λ-Red's Exo, Beta and Gam are expressed
(Murphy, *J Bacteriol* 180:2063, 1998; Datsenko & Wanner, *PNAS*
97:6640–6645, 2000). This module designs that fragment and the oligos that
build and check it:

* the **arms** — the chromosomal sequence flanking the target, taken from
  the record itself, of a length the person chooses within the range the
  method works over;
* the **fragment** — arm, optional recombinase recognition site, the
  cassette the person supplies, the other site, arm;
* the **long primers** that amplify that fragment from the cassette, each
  carrying its arm as a 5′ tail;
* the **verification primers**, which sit outside both arms, so a product
  proves the chromosome changed rather than that the cassette exists.

What this module will not do:

* it carries no marker, no plasmid and no strain. The cassette is supplied
  by the person, and what it is is their statement, not CloneOne's;
* it reports no recombination efficiency. That is a bench result, and no
  arrangement of sequence predicts it;
* it does not check that the target is the gene the person means. It
  checks that the arms are where they say they are, and unique.

The recognition sites offered for flanking are published sequences, carried
the way restriction sites are: FRT (Broach & Hicks, *Cell* 21:501, 1980;
the 34 nt minimal site) and loxP (Sternberg & Hamilton, *J Mol Biol*
150:467, 1981). A site is not a marker and not a plasmid.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance
from cloneone.services.nucleic_thermodynamics import melting_temperature, reverse_complement

# λ-Red works with short homology; below this it fails, and above it the
# oligos grow expensive for no gain (Datsenko & Wanner 2000; Murphy 1998).
ARM_MINIMUM = 30
ARM_MAXIMUM = 120
ARM_DEFAULT = 50
# The part of each long primer that anneals to the cassette.
ANNEAL_MINIMUM = 18
ANNEAL_MAXIMUM = 30
ANNEAL_DEFAULT = 20
# Where a verification primer may sit, measured out from the arm. The gap
# keeps the recombination junction well inside the product, so a sequencing
# read that starts at the primer has crossed it by the time it is reliable.
CHECK_WINDOW = 400
CHECK_GAP = 50
CHECK_MINIMUM = 18
CHECK_MAXIMUM = 26
# How far apart two primers of a pair may melt and still share one
# annealing temperature.
TM_SPREAD = 5.0
# Beyond this, a melting temperature is not a useful number for an oligo.
TM_REPORT_LIMIT = 50
# A fragment this short is ordered as an oligo rather than amplified
# (Ellis, Yu & Court, *PNAS* 98:6742–6746, 2001).
OLIGO_FRAGMENT_LIMIT = 200

RECOGNITION_SITES = {
    "None": "",
    "FRT (34 nt, Flp)": "GAAGTTCCTATTCTCTAGAAAGTATAGGAACTTC",
    "loxP (34 nt, Cre)": "ATAACTTCGTATAATGTATGCTATACGAAGTTAT",
}

OPERATIONS = ("Replace the target region", "Delete the target region", "Insert at a point")


@dataclass(frozen=True)
class Oligo:
    name: str
    sequence: str
    purpose: str
    anneals: str = ""
    tail: str = ""

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def melting_c(self) -> float | None:
        """The melting temperature of the part that anneals, not the tail.

        An oligo that anneals to nothing — a recombineering oligo is the
        product, not a primer — has no melting temperature to report, and
        None is returned rather than a number that means nothing.
        """

        annealing = self.anneals
        if not annealing or len(annealing) > TM_REPORT_LIMIT:
            return None
        try:
            return round(melting_temperature(annealing, molecule="dna", strand_nm=250.0), 1)
        except ValueError:
            return None


@dataclass(frozen=True)
class Design:
    operation: str
    left_arm: str
    right_arm: str
    cassette: str
    fragment: str
    oligos: list[Oligo]
    findings: list[dict] = field(default_factory=list)
    products: list[dict] = field(default_factory=list)
    target_start: int = 0
    target_end: int = 0

    @property
    def fragment_length(self) -> int:
        return len(self.fragment)


def _clean(sequence: str) -> str:
    return "".join(str(sequence or "").split()).upper().replace("U", "T")


def occurrences(genome: str, probe: str) -> int:
    """How many times a sequence appears, counting both strands."""

    if not probe:
        return 0
    text, needle = _clean(genome), _clean(probe)
    forward = text.count(needle)
    other = reverse_complement(needle, "dna")
    return forward + (text.count(other) if other != needle else 0)


def homology_arms(
    genome: str, start: int, end: int, *, length: int = ARM_DEFAULT
) -> tuple[str, str]:
    """The chromosomal sequence on each side of the target, 1-based inclusive."""

    text = _clean(genome)
    if not ARM_MINIMUM <= length <= ARM_MAXIMUM:
        raise ValueError(
            f"Homology arms are designed between {ARM_MINIMUM} and {ARM_MAXIMUM} bases; "
            f"{length} is outside that."
        )
    if not 1 <= start <= end <= len(text):
        raise ValueError("The target region lies outside the sequence.")
    left_from = start - 1 - length
    right_to = end + length
    if left_from < 0 or right_to > len(text):
        raise ValueError(
            f"There is not {length} bases of sequence on both sides of the target in this "
            "record. Load more of the locus, or shorten the arms."
        )
    return text[left_from : start - 1], text[end:right_to]


@dataclass(frozen=True)
class Placement:
    """A verification primer and where its footprint sits in the record."""

    oligo: str
    start: int  # 0-based, inclusive: where the amplicon begins or ends
    end: int


def _pick_check_primer(
    text: str, *, outer: int, inner: int, forward: bool, target_tm: float
) -> Placement | None:
    """The best verification primer in ``text[outer:inner]``.

    The region is the sequence beyond one arm, already cut back by
    :data:`CHECK_GAP` so the junction falls inside the product. Every
    placement in it is scored by how close its melting temperature comes to
    the one asked for, with a small penalty for an A or T at the 3′ end,
    which primes less cleanly. Placements are tried from the end nearest
    the target outwards and only a strict improvement replaces the one
    held, so of two equal primers the one giving the shorter product wins.
    """

    if inner - outer < CHECK_MINIMUM:
        return None
    best: tuple[float, Placement] | None = None
    # Positions of the primer's 3′ end (forward) or 5′ end on the top
    # strand (reverse), walking away from the target.
    anchors = range(inner, outer - 1, -1) if forward else range(outer, inner + 1)
    for anchor in anchors:
        for length in range(CHECK_MINIMUM, CHECK_MAXIMUM + 1):
            start, stop = (anchor - length, anchor) if forward else (anchor, anchor + length)
            if start < outer or stop > inner:
                continue
            footprint = text[start:stop]
            oligo = footprint if forward else reverse_complement(footprint, "dna")
            if set(oligo) - set("ACGT"):
                continue
            try:
                melting = melting_temperature(oligo, molecule="dna", strand_nm=250.0)
            except ValueError:
                continue
            clamp = 0.0 if oligo[-1] in "GC" else 0.4
            score = abs(melting - target_tm) + clamp
            if best is None or score < best[0]:
                best = (score, Placement(oligo=oligo, start=start, end=stop))
    return None if best is None else best[1]


def design_recombineering(
    genome: str,
    *,
    start: int,
    end: int,
    cassette: str,
    operation: str = OPERATIONS[0],
    arm_length: int = ARM_DEFAULT,
    anneal_length: int = ANNEAL_DEFAULT,
    flank: str = "",
    target_tm: float = 60.0,
    gene_start: int | None = None,
) -> Design:
    """Design the fragment, the long primers and the verification primers."""

    text = _clean(genome)
    cassette = _clean(cassette)
    flank = _clean(flank)
    if operation not in OPERATIONS:
        raise ValueError(f"Unknown recombineering operation: {operation}")
    if operation == "Delete the target region":
        if cassette:
            raise ValueError(
                "A deletion carries no cassette. Leave it empty, or choose a replacement."
            )
    elif not cassette:
        raise ValueError("Supply the cassette this design is to insert.")
    if not ANNEAL_MINIMUM <= anneal_length <= ANNEAL_MAXIMUM:
        raise ValueError(
            f"The part of each primer that anneals to the cassette is "
            f"{ANNEAL_MINIMUM}–{ANNEAL_MAXIMUM} bases."
        )
    if operation == "Insert at a point":
        # Nothing is removed: the fragment goes in before base `start`, so the
        # arms are the sequence either side of that join. An empty target is
        # written as end = start - 1, which is what the rest of the design and
        # the product sizes then work from.
        end = start - 1
        if not ARM_MINIMUM <= arm_length <= ARM_MAXIMUM:
            raise ValueError(
                f"Homology arms are designed between {ARM_MINIMUM} and {ARM_MAXIMUM} bases; "
                f"{arm_length} is outside that."
            )
        if not 1 <= start <= len(text) + 1:
            raise ValueError("The insertion point lies outside the sequence.")
        left_arm = text[max(0, start - 1 - arm_length) : start - 1]
        right_arm = text[start - 1 : start - 1 + arm_length]
        if len(left_arm) < arm_length or len(right_arm) < arm_length:
            raise ValueError(
                f"There is not {arm_length} bases of sequence on both sides of that point in "
                "this record. Load more of the locus, or shorten the arms."
            )
    else:
        left_arm, right_arm = homology_arms(text, start, end, length=arm_length)

    payload = f"{flank}{cassette}{flank}" if (flank and cassette) else cassette
    fragment = f"{left_arm}{payload}{right_arm}"

    oligos: list[Oligo] = []
    if cassette:
        forward_anneal = cassette[:anneal_length]
        reverse_anneal = reverse_complement(cassette[-anneal_length:], "dna")
        oligos.append(
            Oligo(
                name="Cassette forward (arm tail)",
                sequence=f"{left_arm}{flank}{forward_anneal}",
                purpose="Amplifies the cassette and carries the left arm as a 5′ tail.",
                anneals=forward_anneal,
                tail=f"{left_arm}{flank}",
            )
        )
        reverse_tail = reverse_complement(f"{flank}{right_arm}", "dna")
        oligos.append(
            Oligo(
                name="Cassette reverse (arm tail)",
                sequence=f"{reverse_tail}{reverse_anneal}",
                purpose="Amplifies the cassette and carries the right arm as a 5′ tail.",
                anneals=reverse_anneal,
                tail=reverse_tail,
            )
        )
    elif len(fragment) <= OLIGO_FRAGMENT_LIMIT:
        # Nothing to amplify: the fragment is the two arms joined, and at
        # this length it is ordered as a single-stranded oligo, which
        # recombineers without a marker (Ellis, Yu & Court 2001).
        oligos.append(
            Oligo(
                name="Deletion oligo (top strand)",
                sequence=fragment,
                purpose=(
                    "The fragment itself, to order as a single-stranded oligo. It joins the "
                    "two arms, so the target is simply absent from it."
                ),
            )
        )
        oligos.append(
            Oligo(
                name="Deletion oligo (bottom strand)",
                sequence=reverse_complement(fragment, "dna"),
                purpose=(
                    "The same fragment on the other strand. A single-stranded oligo "
                    "recombineers far better in the lagging-strand orientation, and which "
                    "strand that is depends on where this locus lies relative to the "
                    "replication origin — which a piece of sequence does not say."
                ),
            )
        )

    left_arm_start = start - 1 - arm_length
    right_arm_end = end + arm_length
    forward_check = _pick_check_primer(
        text,
        outer=max(0, left_arm_start - CHECK_WINDOW),
        inner=max(0, left_arm_start - CHECK_GAP),
        forward=True,
        target_tm=target_tm,
    )
    reverse_check = _pick_check_primer(
        text,
        outer=min(len(text), right_arm_end + CHECK_GAP),
        inner=min(len(text), right_arm_end + CHECK_WINDOW),
        forward=False,
        target_tm=target_tm,
    )
    if forward_check:
        oligos.append(
            Oligo(
                name="Verification forward",
                sequence=forward_check.oligo,
                purpose="Sits outside the left arm, so a product proves the chromosome changed.",
                anneals=forward_check.oligo,
            )
        )
    if reverse_check:
        oligos.append(
            Oligo(
                name="Verification reverse",
                sequence=reverse_check.oligo,
                purpose="Sits outside the right arm, on the other side of the target.",
                anneals=reverse_check.oligo,
            )
        )

    findings = _check(
        text,
        left_arm=left_arm,
        right_arm=right_arm,
        cassette=cassette,
        start=start,
        end=end,
        operation=operation,
        gene_start=gene_start,
        payload=payload,
        forward_check=forward_check,
        reverse_check=reverse_check,
        oligos=oligos,
        fragment=fragment,
    )
    products = _products(
        start=start,
        end=end,
        payload=payload,
        forward_check=forward_check,
        reverse_check=reverse_check,
    )
    return Design(
        operation=operation,
        left_arm=left_arm,
        right_arm=right_arm,
        cassette=cassette,
        fragment=fragment,
        oligos=oligos,
        findings=findings,
        products=products,
        target_start=start,
        target_end=end,
    )


def _check(
    text,
    *,
    left_arm,
    right_arm,
    cassette,
    start,
    end,
    operation,
    gene_start,
    payload,
    forward_check,
    reverse_check,
    oligos,
    fragment,
) -> list[dict]:
    """Everything that can be said about this design from the sequence."""

    findings: list[dict] = []

    def add(what: str, verdict: str, detail: str) -> None:
        findings.append({"Check": what, "Verdict": verdict, "Detail": detail})

    if cassette:
        add(
            "How the fragment is made",
            "Information",
            f"{len(fragment):,} bp, by PCR from the cassette with the two long primers below. "
            "Treat the template with DpnI, or carry it through a gel, so no circular template "
            "survives into the electroporation.",
        )
    elif len(fragment) <= OLIGO_FRAGMENT_LIMIT:
        add(
            "How the fragment is made",
            "Information",
            f"{len(fragment):,} bp, ordered as the oligo below. A single-stranded oligo needs "
            "only Beta, not the whole λ-Red system (Ellis, Yu & Court 2001).",
        )
    else:
        add(
            "How the fragment is made",
            "Warning",
            f"{len(fragment):,} bp of joined arms, with nothing to amplify it from. Shorten the "
            f"arms to {OLIGO_FRAGMENT_LIMIT // 2} bases or fewer each to order it as an oligo, "
            "or supply a cassette and make this a replacement.",
        )

    for name, arm in (("Left arm", left_arm), ("Right arm", right_arm)):
        found = occurrences(text, arm)
        if found == 1:
            add(f"{name} is unique", "Pass", f"{len(arm)} bases, found once in this record.")
        elif found == 0:  # pragma: no cover - the arm is taken from the record
            add(f"{name} is unique", "Fail", "The arm was not found in the record it came from.")
        else:
            add(
                f"{name} is unique",
                "Warning",
                f"The arm appears {found} times in this record; recombination may land "
                "somewhere else. Move the target or lengthen the arm.",
            )
    if cassette:
        shared = occurrences(text, cassette[:40])
        if shared:
            add(
                "Cassette is foreign to the locus",
                "Warning",
                "The first 40 bases of the cassette are already present in this record; "
                "the fragment may recombine at the wrong place.",
            )
        else:
            add(
                "Cassette is foreign to the locus",
                "Pass",
                "No part of the cassette's start was found in the record.",
            )
    for label, prefix in (("cassette primers", "Cassette"), ("verification primers", "Verif")):
        pair = [oligo for oligo in oligos if oligo.name.startswith(prefix)]
        if len(pair) != 2:
            continue
        first, second = (oligo.melting_c for oligo in pair)
        if first is None or second is None:
            continue
        spread = abs(first - second)
        add(
            f"The {label} melt together",
            "Pass" if spread <= TM_SPREAD else "Warning",
            (
                f"{first:.1f} °C and {second:.1f} °C: {spread:.1f} °C apart."
                if spread <= TM_SPREAD
                else f"{first:.1f} °C and {second:.1f} °C are {spread:.1f} °C apart, more than "
                f"the {TM_SPREAD:.0f} °C a single annealing temperature holds. "
                + (
                    "Move the annealing length, or start the cassette elsewhere."
                    if prefix == "Cassette"
                    else "Ask for a different melting temperature, or extend the record."
                )
            ),
        )
    if operation != "Insert at a point":
        removed = end - start + 1
        add(
            "What is removed",
            "Information",
            f"{removed:,} bases between {start:,} and {end:,} leave the chromosome.",
        )
        if gene_start is not None:
            offset = (start - gene_start) % 3
            if cassette:
                shift = (len(payload) - removed) % 3
                add(
                    "Reading frame across the junction",
                    "Pass" if shift == 0 else "Warning",
                    (
                        "The fragment replaces the target with a multiple of three bases, so "
                        "a translational fusion keeps its frame."
                        if shift == 0
                        else f"The replacement changes the length by {shift} base(s) out of "
                        "frame. For a fusion, adjust the cassette or the target boundary."
                    ),
                )
            else:
                add(
                    "Reading frame across the junction",
                    "Pass" if removed % 3 == 0 else "Warning",
                    (
                        f"The deletion removes {removed:,} bases, a multiple of three."
                        if removed % 3 == 0
                        else f"The deletion removes {removed:,} bases and shifts the frame "
                        "downstream."
                    ),
                )
            add(
                "Target start within the gene",
                "Information",
                f"The target begins {offset} base(s) into a codon of the gene at {gene_start:,}.",
            )
    for name, placement in (("forward", forward_check), ("reverse", reverse_check)):
        if placement is None:
            add(
                f"Verification primer ({name})",
                "Warning",
                f"There is not enough sequence beyond the arm in this record to place one: "
                f"it needs {CHECK_GAP + CHECK_MINIMUM} bases clear of the arm. Load more of "
                "the locus.",
            )
        elif occurrences(text, placement.oligo) != 1:
            add(
                f"Verification primer ({name})",
                "Warning",
                "The primer is not unique in this record; it may prime elsewhere.",
            )
        else:
            add(
                f"Verification primer ({name})",
                "Pass",
                f"Unique in this record, {len(placement.oligo)} nt, sitting clear of the arm so "
                "the junction falls inside the product.",
            )
    add(
        "Recombination efficiency",
        "Not calculated",
        "No arrangement of sequence predicts how often the event happens. Select on the "
        "bench and confirm by PCR and sequencing.",
    )
    return findings


def _products(*, start, end, payload, forward_check, reverse_check) -> list[dict]:
    """What the verification PCR should give, before and after.

    The product runs from the 5′ end of the forward primer to the 5′ end of
    the reverse one. On the unchanged chromosome that is the record's own
    distance; on a recombinant the target region has been swapped for the
    fragment's payload, so the product changes by that difference.
    """

    if not (forward_check and reverse_check):
        return []
    wild_type = reverse_check.end - forward_check.start
    removed = end - start + 1  # zero for an insertion, where end = start - 1
    recombinant = wild_type - removed + len(payload)
    difference = recombinant - wild_type
    return [
        {
            "Template": "Unchanged chromosome",
            "Product (bp)": wild_type,
            "Note": (
                "Nothing has gone in yet." if removed <= 0 else "The target region is still there."
            ),
        },
        {
            "Template": "Recombinant",
            "Product (bp)": recombinant,
            "Note": (
                f"{'The fragment has gone in' if removed <= 0 else 'The fragment has replaced it'}"
                f": {difference:+,} bp, and that difference on a gel is the evidence."
            ),
        },
    ]


def fragment_fasta(design: Design, name: str = "recombineering fragment") -> str:
    """The linear fragment to make, as FASTA."""

    lines = [f">{name} · {design.fragment_length:,} bp · {design.operation}"]
    sequence = design.fragment
    lines.extend(sequence[index : index + 60] for index in range(0, len(sequence), 60))
    return "\n".join(lines) + "\n"


def oligo_rows(design: Design) -> list[dict]:
    """The oligos as a table, each with what it is for."""

    return [
        {
            "Oligo": oligo.name,
            "Length (nt)": oligo.length,
            "Tm of the annealing part (°C)": "—" if oligo.melting_c is None else oligo.melting_c,
            "Sequence (5′→3′)": oligo.sequence,
            "Purpose": oligo.purpose,
        }
        for oligo in design.oligos
    ]


def oligo_csv(design: Design) -> str:
    """The oligos as a CSV, ready for an order form."""

    import csv
    import io

    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(
        ["Oligo", "Length (nt)", "Tm of annealing part (C)", "Sequence 5'->3'", "Purpose"]
    )
    for oligo in design.oligos:
        writer.writerow(
            [
                oligo.name,
                oligo.length,
                "" if oligo.melting_c is None else oligo.melting_c,
                oligo.sequence,
                oligo.purpose,
            ]
        )
    return buffer.getvalue()


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "The replacement fragment, its amplification primers and the "
                "verification primers were built from the supplied record."
            ),
            method=(
                "Homology arms taken from the record flanking the target, with "
                "verification primers placed outside both arms"
            ),
            source_id="datsenko_wanner_2000",
            limitations=(
                "No recombination efficiency is reported: that is a bench "
                "result, and no arrangement of sequence predicts it. The "
                "cassette is supplied by the person and what it contains is "
                "their statement. CloneOne checks that the arms are where they "
                "say they are and unique, not that the target is the intended "
                "gene."
            ),
        ),
    ),
    source_ids=(
        "murphy_1998",
        "datsenko_wanner_2000",
        "broach_hicks_1980",
        "sternberg_hamilton_1981",
    ),
)
