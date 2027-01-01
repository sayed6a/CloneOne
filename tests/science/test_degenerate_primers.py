"""Degenerate primers through the design path.

A degenerate primer carries IUPAC ambiguity codes on purpose: one
synthesis yields a pool of oligos, so a single primer can prime a family
of related templates whose sequence is not known exactly. That makes the
ambiguity codes data, not noise, and every step has to carry them
through without quietly resolving, deleting or miscounting them.

``tests/test_science_review_fixes.py`` already covers the melting
temperature's method label -- primer3 refuses anything but A/C/G/T, so
an ambiguous primer falls back to the Wallace rule and must never be
presented as a nearest-neighbour value. These tests cover what that one
does not: the reverse complement, the GC share, the construction of the
full oligo, the two design entry points, and how far the fallback Tm
sits from the truth.
"""

from __future__ import annotations

import itertools

import pytest

from cloneone.legacy import primer_tools as pt
from cloneone.legacy import sequence_utils as su
from cloneone.services.sequence_composition import composition

#: What each IUPAC code stands for. The test derives expectations from
#: this rather than from the implementation it is checking.
RESOLUTIONS = {
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

#: The pairs a reverse complement has to swap. A four-base translation
#: table passes all of these through untouched, which is exactly the bug
#: that was found in the transcript matcher.
COMPLEMENTS = {
    "R": "Y",
    "Y": "R",
    "K": "M",
    "M": "K",
    "B": "V",
    "V": "B",
    "D": "H",
    "H": "D",
    "S": "S",
    "W": "W",
    "N": "N",
}

#: A real template with a degenerate codon in the middle, long enough for
#: the design functions to have room to move.
TEMPLATE = (
    "ATGGCACGTTACCGGATCAGTCCATGACCGGTTACAGGCATTACGGATCCGTTAAGGCACGT"
    "RYNGCATTACCGGTTACAGGCATTACGGATCCGTTAAGGCACGTTACCGGATCAGTCCATGA"
)


def _resolve_all(primer: str) -> list[str]:
    """Every concrete oligo the degenerate primer stands for.

    This is the pool that actually goes into the tube, and it is what the
    reported numbers should be read against.
    """

    positions = [index for index, base in enumerate(primer) if base in RESOLUTIONS]
    pools = [RESOLUTIONS[primer[index]] for index in positions]
    concrete = []
    for combination in itertools.product(*pools):
        bases = list(primer)
        for index, base in zip(positions, combination, strict=True):
            bases[index] = base
        concrete.append("".join(bases))
    return concrete


# -- the codes have to survive the trip -----------------------------------


def test_a_degenerate_primer_is_accepted_as_dna():
    """If validation rejected these, nothing below would be reachable."""

    ok, message = su.validate_dna("ACGTRYKMSWBDHVN")
    assert ok, message


@pytest.mark.parametrize(("code", "complement"), sorted(COMPLEMENTS.items()))
def test_every_ambiguity_code_is_complemented(code, complement):
    """R pairs with Y, K with M, B with V, D with H; S, W and N are their
    own complements."""

    assert su.reverse_complement(f"AAA{code}TTT") == f"AAA{complement}TTT"


def test_the_reverse_complement_of_a_degenerate_primer_keeps_its_length():
    """A primer that shrinks under reverse complementing has had bases
    dropped, and every position after the dropped one has moved."""

    primer = "ACGTRYKMSWBDHVNACGT"
    assert len(su.reverse_complement(primer)) == len(primer)
    assert su.reverse_complement(su.reverse_complement(primer)) == primer


def test_the_complement_of_a_degenerate_position_covers_the_same_bases():
    """The real test of a complement table: the pool on the other strand
    has to be the complement of the pool on this one."""

    for code, complement in COMPLEMENTS.items():
        here = {su.reverse_complement(base) for base in RESOLUTIONS[code]}
        there = set(RESOLUTIONS.get(complement, complement))
        assert here == there, code


def test_building_the_full_oligo_does_not_drop_the_codes():
    """The leader, the site and the frame bases are added in front; the
    annealing region has to come through unchanged."""

    annealing = "ACGTACGTNNGTACGTACGT"
    built = pt.build_cloning_primer(annealing, site="GAATTC", leader="GGTGCT", frame_bases="A")
    assert built.endswith(annealing)
    assert built.count("N") == annealing.count("N")
    assert len(built) == len("GGTGCT") + len("GAATTC") + 1 + len(annealing)


# -- the GC share ---------------------------------------------------------


def test_gc_counts_the_degenerate_positions_in_the_denominator():
    """A degenerate position is not known to be GC, and not known not to
    be. Counting it in the denominator makes the reported GC a lower
    bound, which cannot overstate the GC of a pool nobody has resolved."""

    assert su.gc_percent("GGGGNNNN") == pytest.approx(50.0)
    assert su.gc_percent("ACGTACGTNNGTACGTACGT") == pytest.approx(45.0)


@pytest.mark.parametrize(
    "primer",
    ["ACGTACGTNNGTACGTACGT", "ACGTRYKMSWBDHVNACGT", "GGGGNNNN", "NNNNNNNN"],
)
def test_the_primer_path_and_the_desktop_services_agree_on_gc(primer):
    """The primer tools use the web helper and the desktop screens use the
    services. A designer who reads two different GC values for one primer
    cannot tell which is the product's answer."""

    assert su.gc_percent(primer) == pytest.approx(composition(primer).gc_percent, abs=0.01)


def test_the_reported_gc_is_a_lower_bound_on_the_pool():
    """Every oligo in the pool has at least the reported GC."""

    primer = "ACGTACGTNNGTACGTACGT"
    reported = su.gc_percent(primer)
    concrete = [su.gc_percent(oligo) for oligo in _resolve_all(primer)]
    assert reported <= min(concrete) + 1e-9
    assert reported < max(concrete), "a bound that is never strict would be the wrong bound"


# -- the melting temperature the fallback reports -------------------------


@pytest.mark.parametrize(
    "primer", ["ACGTACGTNNGTACGTACGT", "ACGTACGTRYGTACGTACGT", "ACGTACGTNNNNACGTACGT"]
)
def test_the_fallback_tm_understates_a_degenerate_primer(primer):
    """A finding this file records rather than fixes.

    ``_wallace_tm`` counts A, T, G and C and nothing else, so a degenerate
    position contributes zero degrees instead of the two to four it is
    worth. The reported Tm therefore sits *below* every oligo in the pool
    -- by 8 to 16 degrees for a primer with four N -- and the note that
    accompanies it says to confirm the value before ordering without
    saying in which direction it is wrong.

    Reporting a floor is the safe direction to err for annealing, but the
    number is not labelled as one. Deciding what should be reported
    instead -- the pool's range, its midpoint, or a refusal -- is a design
    question, so this test pins the behaviour as it is and names it.
    """

    reported = pt.tm_estimate(primer).tm_c
    pool = [pt._wallace_tm(oligo) for oligo in _resolve_all(primer)]
    assert reported < min(pool), "the reported Tm is below the whole pool"
    assert min(pool) - reported >= 4.0


def test_the_fallback_is_still_labelled_and_names_the_codes():
    """The label is what keeps the understated Tm from being read as a
    nearest-neighbour value. Covered for its own sake in
    tests/test_science_review_fixes.py; asserted here because every
    assertion above about the Tm depends on it."""

    estimate = pt.tm_estimate("ACGTACGTNNGTACGTACGT")
    assert estimate.method == "wallace"
    assert not estimate.is_nearest_neighbor
    assert "N" in estimate.note


def test_an_unambiguous_primer_still_gets_the_nearest_neighbour_model():
    """The fallback must not spread to primers that do not need it."""

    estimate = pt.tm_estimate("ACGTACGTACGTACGTACGT")
    assert estimate.method == "primer3"
    assert estimate.is_nearest_neighbor
    assert estimate.note == ""


# -- the design entry points ----------------------------------------------


def test_terminal_primers_stay_anchored_when_the_ends_are_degenerate():
    """The forward primer must start at the 5′ end and the reverse must
    end at the 3′ end; that is what makes them cloning primers. A
    degenerate base at either end does not change it."""

    template = "RYNGCACGTTACCGGATCAGTCCATGACCGGTTACAGGCATTACGGATCCGTTAAGGRYNGC"
    forward, reverse = pt.optimize_terminal_annealing_primers(template)
    assert template.startswith(forward)
    assert su.reverse_complement(template[-len(reverse) :]) == reverse


def test_a_degenerate_terminal_primer_carries_its_codes_and_says_so():
    """Having kept the codes, the Tm has to be the labelled fallback."""

    template = "RYNGCACGTTACCGGATCAGTCCATGACCGGTTACAGGCATTACGGATCCGTTAAGGCACGT"
    forward, _ = pt.optimize_terminal_annealing_primers(template)
    assert set(forward) - set("ACGT"), "the degenerate 5′ end was not preserved"
    assert pt.tm_estimate(forward).method == "wallace"


def test_terminal_design_is_unaffected_by_degeneracy_in_the_middle():
    """Ambiguity the primers never reach must not move them."""

    clean = TEMPLATE.replace("RYN", "GCA")
    assert pt.optimize_terminal_annealing_primers(TEMPLATE) == (
        pt.optimize_terminal_annealing_primers(clean)
    )


def test_a_chosen_primer_is_the_template_it_claims_to_be():
    """The coordinates have to address the sequence returned, degenerate
    bases included -- a primer reported at the wrong position is ordered
    against the wrong locus."""

    candidate = pt.choose_primer_near(TEMPLATE, 60, "forward", "deg_F", "test")
    assert TEMPLATE[candidate.start : candidate.end] == candidate.sequence
    assert candidate.end - candidate.start == len(candidate.sequence)


def test_choosing_a_primer_over_a_degenerate_stretch_does_not_resolve_it():
    """If the chooser lands on ambiguity it reports the ambiguity, rather
    than picking one base and presenting a primer nobody can order."""

    template = "N" * 40 + "ATGGCACGTTACCGGATCAGTCCATGACCGGTTACAGG"
    candidate = pt.choose_primer_near(template, 5, "forward", "f", "p")
    assert template[candidate.start : candidate.end] == candidate.sequence
    assert candidate.gc == pytest.approx(su.gc_percent(candidate.sequence))


def test_a_reverse_primer_on_a_degenerate_template_is_a_reverse_complement():
    """The direction and the complement are the two things a reverse
    primer has to get right, and ambiguity codes are where a
    hand-rolled complement table fails."""

    candidate = pt.choose_primer_near(TEMPLATE, 70, "reverse", "deg_R", "test")
    assert candidate.direction == "reverse"
    assert su.reverse_complement(TEMPLATE[candidate.start : candidate.end]) == candidate.sequence


def test_full_oligo_structures_refuse_a_degenerate_primer_by_name():
    """Hairpin and dimer prediction has no parameters for an ambiguity
    code, so ``primer_metrics`` refuses rather than guessing. The
    annealing guidance is the path that does report on these primers."""

    with pytest.raises(ValueError, match="A/C/G/T only"):
        pt.primer_metrics("GGTGCT" + "ACGTACGTNNGTACGTACGT", "ACGTACGTNNGTACGTACGT")

    guidance = pt.primer_annealing_guidance("ACGTACGTNNGTACGTACGT", "ACGTACGTACGTACGTACGT")
    assert guidance["forward_tm_method"] == "wallace"
    assert guidance["reverse_tm_method"] == "primer3"


# -- how big is the pool --------------------------------------------------


@pytest.mark.parametrize(
    ("primer", "fold"),
    [
        ("ACGTACGTACGTACGTACGT", 1),
        ("ACGTACGTRYGTACGTACGT", 4),
        ("ACGTACGTNNGTACGTACGT", 16),
        ("ACGTACGTNNNNACGTACGT", 256),
    ],
)
def test_the_degeneracy_fold_is_what_the_codes_multiply_to(primer, fold):
    """The number of distinct oligos one synthesis yields.

    Nothing in the application reports this today, which is the gap this
    test documents: fold is what decides whether a degenerate primer is
    usable, because the concentration of any one oligo in the pool is the
    total divided by it. A 256-fold primer ordered at 10 µM delivers each
    sequence at about 39 nM.
    """

    assert len(_resolve_all(primer)) == fold
