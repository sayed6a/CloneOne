"""λ-Red recombineering design.

The arithmetic has to close: the fragment must be what the two long
primers make from the cassette, and the product sizes must be what the
verification primers measure off the record itself. These tests hold that,
and hold the refusals and the things the module says it will not do.
"""

from __future__ import annotations

import random

import pytest

from cloneone.services.nucleic_thermodynamics import reverse_complement
from cloneone.services.recombineering import (
    ARM_MAXIMUM,
    ARM_MINIMUM,
    CHECK_GAP,
    OLIGO_FRAGMENT_LIMIT,
    RECOGNITION_SITES,
    TM_SPREAD,
    Design,
    design_recombineering,
    fragment_fasta,
    homology_arms,
    occurrences,
    oligo_csv,
    oligo_rows,
)

FRT = RECOGNITION_SITES["FRT (34 nt, Flp)"]


def _sequence(length: int, seed: int) -> str:
    source = random.Random(seed)
    return "".join(source.choice("ACGT") for _ in range(length))


GENOME = _sequence(3000, 11)
CASSETTE = _sequence(900, 23)


def _verdict(design: Design, check: str) -> str:
    for row in design.findings:
        if row["Check"].startswith(check):
            return row["Verdict"]
    raise AssertionError(f"no check named {check!r} in {[r['Check'] for r in design.findings]}")


def _named(design: Design, prefix: str):
    return next(oligo for oligo in design.oligos if oligo.name.startswith(prefix))


# -- the arms ---------------------------------------------------------------


def test_the_arms_are_cut_from_the_record_either_side_of_the_target():
    left, right = homology_arms(GENOME, 1101, 1400, length=50)
    assert left == GENOME[1050:1100]
    assert right == GENOME[1400:1450]


@pytest.mark.parametrize("length", [ARM_MINIMUM - 1, ARM_MAXIMUM + 1])
def test_an_arm_outside_the_range_the_method_works_over_is_refused(length):
    with pytest.raises(ValueError, match="between 30 and 120"):
        homology_arms(GENOME, 1101, 1400, length=length)


def test_a_target_too_near_the_edge_of_the_record_is_refused():
    with pytest.raises(ValueError, match="not 50 bases of sequence on both sides"):
        homology_arms(GENOME, 10, 50, length=50)


def test_occurrences_counts_both_strands():
    probe = GENOME[500:530]
    assert occurrences(GENOME, probe) == 1
    assert occurrences(probe + reverse_complement(probe, "dna"), probe) == 2


# -- a replacement ----------------------------------------------------------


@pytest.fixture
def replacement() -> Design:
    return design_recombineering(
        GENOME,
        start=1101,
        end=1400,
        cassette=CASSETTE,
        operation="Replace the target region",
        arm_length=50,
        flank=FRT,
        gene_start=1001,
    )


def test_the_fragment_is_arm_site_cassette_site_arm(replacement):
    assert replacement.fragment == (GENOME[1050:1100] + FRT + CASSETTE + FRT + GENOME[1400:1450])
    assert replacement.fragment_length == 50 + 34 + 900 + 34 + 50


def test_the_two_long_primers_make_exactly_that_fragment(replacement):
    forward = _named(replacement, "Cassette forward")
    reverse = _named(replacement, "Cassette reverse")
    # One PCR off the cassette: each primer contributes its whole length,
    # and the cassette supplies what lies between the two annealing sites.
    product = (
        forward.sequence
        + CASSETTE[len(forward.anneals) : -len(reverse.anneals)]
        + reverse_complement(reverse.sequence, "dna")
    )
    assert product == replacement.fragment


def test_each_long_primer_carries_its_arm_as_a_tail(replacement):
    forward = _named(replacement, "Cassette forward")
    assert forward.tail == replacement.left_arm + FRT
    assert forward.anneals == CASSETTE[: len(forward.anneals)]
    reverse = _named(replacement, "Cassette reverse")
    assert reverse.tail == reverse_complement(FRT + replacement.right_arm, "dna")


def test_the_melting_temperature_is_of_the_annealing_part_not_the_tail(replacement):
    forward = _named(replacement, "Cassette forward")
    assert forward.length == 104  # 50 arm + 34 site + 20 annealing
    assert 30.0 < forward.melting_c < 75.0  # an oligo of 20, not of 104


def test_the_verification_primers_sit_clear_of_the_arms(replacement):
    forward = _named(replacement, "Verification forward")
    reverse = _named(replacement, "Verification reverse")
    assert occurrences(GENOME, forward.sequence) == 1
    footprint = reverse_complement(reverse.sequence, "dna")
    assert occurrences(GENOME, footprint) == 1
    # Neither may touch the arm it guards, or a product would prove nothing.
    assert GENOME.find(forward.sequence) + len(forward.sequence) <= 1050 - CHECK_GAP
    assert GENOME.find(footprint) >= 1450 + CHECK_GAP


def test_the_product_sizes_are_what_the_primers_measure_off_the_record(replacement):
    forward = _named(replacement, "Verification forward")
    reverse = _named(replacement, "Verification reverse")
    footprint = reverse_complement(reverse.sequence, "dna")
    measured = GENOME.find(footprint) + len(footprint) - GENOME.find(forward.sequence)
    sizes = {row["Template"]: row["Product (bp)"] for row in replacement.products}
    assert sizes["Unchanged chromosome"] == measured
    # 300 bases out, 968 in: the difference is what shows on the gel.
    assert sizes["Recombinant"] == measured - 300 + 968


def test_an_out_of_frame_replacement_is_reported_as_a_warning(replacement):
    assert _verdict(replacement, "Reading frame") == "Warning"


def test_an_in_frame_replacement_passes():
    design = design_recombineering(
        GENOME,
        start=1101,
        end=1400,
        cassette=CASSETTE[:300],
        operation="Replace the target region",
        arm_length=50,
        gene_start=1001,
    )
    assert _verdict(design, "Reading frame") == "Pass"


def test_a_repeated_arm_is_reported_rather_than_designed_around():
    # The same 40 bases on both sides of the target: an arm that matches
    # twice may put the fragment somewhere else entirely.
    repeat = _sequence(40, 7)
    genome = _sequence(600, 3) + repeat + _sequence(200, 5) + repeat + _sequence(600, 9)
    design = design_recombineering(
        genome,
        start=641,
        end=840,
        cassette=CASSETTE,
        operation="Replace the target region",
        arm_length=40,
    )
    assert _verdict(design, "Left arm is unique") == "Warning"
    assert _verdict(design, "Right arm is unique") == "Warning"


def test_uniqueness_is_claimed_only_for_the_record_it_was_checked_against(replacement):
    """A registered limit: see docs/SCIENTIFIC_LIMITS.md.

    CloneOne ships no genome, so an arm is counted against the record
    loaded and nothing wider. Every check that says "unique" says where.
    """

    for row in replacement.findings:
        if "unique" in row["Check"] and row["Verdict"] in {"Pass", "Warning"}:
            assert "in this record" in row["Detail"]


def test_a_cassette_already_in_the_locus_is_reported():
    design = design_recombineering(
        GENOME,
        start=1101,
        end=1400,
        cassette=GENOME[2000:2400],
        operation="Replace the target region",
        arm_length=50,
    )
    assert _verdict(design, "Cassette is foreign") == "Warning"


def test_primers_that_cannot_share_an_annealing_temperature_are_reported(replacement):
    forward = _named(replacement, "Cassette forward")
    reverse = _named(replacement, "Cassette reverse")
    apart = abs(forward.melting_c - reverse.melting_c)
    expected = "Pass" if apart <= TM_SPREAD else "Warning"
    assert _verdict(replacement, "The cassette primers melt together") == expected


def test_efficiency_is_never_predicted(replacement):
    assert _verdict(replacement, "Recombination efficiency") == "Not calculated"


# -- a deletion -------------------------------------------------------------


@pytest.fixture
def deletion() -> Design:
    return design_recombineering(
        GENOME,
        start=1101,
        end=1400,
        cassette="",
        operation="Delete the target region",
        arm_length=40,
        gene_start=1001,
    )


def test_a_deletion_joins_the_two_arms_and_carries_nothing(deletion):
    assert deletion.fragment == GENOME[1060:1100] + GENOME[1400:1440]
    assert deletion.cassette == ""


def test_a_short_deletion_is_ordered_as_an_oligo_on_either_strand(deletion):
    top = _named(deletion, "Deletion oligo (top")
    bottom = _named(deletion, "Deletion oligo (bottom")
    assert top.sequence == deletion.fragment
    assert bottom.sequence == reverse_complement(deletion.fragment, "dna")
    # Neither is a primer, so neither is given a melting temperature.
    assert top.melting_c is None and bottom.melting_c is None
    assert "lagging-strand" in bottom.purpose
    assert _verdict(deletion, "How the fragment is made") == "Information"


def test_a_deletion_too_long_to_order_as_an_oligo_says_so():
    design = design_recombineering(
        GENOME,
        start=1101,
        end=1400,
        cassette="",
        operation="Delete the target region",
        arm_length=ARM_MAXIMUM,
    )
    assert design.fragment_length > OLIGO_FRAGMENT_LIMIT
    assert _verdict(design, "How the fragment is made") == "Warning"
    assert not [oligo for oligo in design.oligos if oligo.name.startswith("Deletion")]


def test_a_deletion_of_a_multiple_of_three_keeps_the_frame(deletion):
    assert _verdict(deletion, "Reading frame") == "Pass"
    design = design_recombineering(
        GENOME,
        start=1101,
        end=1399,
        cassette="",
        operation="Delete the target region",
        arm_length=40,
        gene_start=1001,
    )
    assert _verdict(design, "Reading frame") == "Warning"


def test_the_deletion_product_is_shorter_by_what_was_removed(deletion):
    sizes = {row["Template"]: row["Product (bp)"] for row in deletion.products}
    assert sizes["Unchanged chromosome"] - sizes["Recombinant"] == 300


# -- an insertion -----------------------------------------------------------


@pytest.fixture
def insertion() -> Design:
    return design_recombineering(
        GENOME,
        start=1101,
        end=1101,
        cassette=CASSETTE,
        operation="Insert at a point",
        arm_length=45,
    )


def test_an_insertion_removes_nothing(insertion):
    assert insertion.target_end == insertion.target_start - 1
    assert insertion.left_arm == GENOME[1055:1100]
    assert insertion.right_arm == GENOME[1100:1145]
    # The two arms are adjacent in the record: nothing comes out between them.
    assert insertion.left_arm + insertion.right_arm == GENOME[1055:1145]
    assert insertion.fragment == GENOME[1055:1100] + CASSETTE + GENOME[1100:1145]


def test_the_insertion_product_grows_by_the_whole_cassette(insertion):
    sizes = {row["Template"]: row["Product (bp)"] for row in insertion.products}
    assert sizes["Recombinant"] - sizes["Unchanged chromosome"] == len(CASSETTE)
    note = next(row["Note"] for row in insertion.products if row["Template"] == "Recombinant")
    assert "gone in" in note  # nothing was replaced


# -- refusals and exports ---------------------------------------------------


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        (
            {"cassette": "ACGT", "operation": "Delete the target region"},
            "deletion carries no cassette",
        ),
        ({"cassette": "", "operation": "Replace the target region"}, "Supply the cassette"),
        (
            {"cassette": CASSETTE, "operation": "Replace the target region", "anneal_length": 4},
            "18–30 bases",
        ),
        ({"cassette": CASSETTE, "operation": "Transmogrify"}, "Unknown recombineering"),
    ],
)
def test_a_design_that_cannot_be_made_is_refused_in_words(kwargs, message):
    with pytest.raises(ValueError, match=message):
        design_recombineering(GENOME, start=1101, end=1400, **kwargs)


def test_the_fragment_is_saved_as_fasta(replacement):
    text = fragment_fasta(replacement, "lacZ replacement")
    assert text.startswith(">lacZ replacement · 1,068 bp")
    body = "".join(text.splitlines()[1:])
    assert body == replacement.fragment
    assert max(len(line) for line in text.splitlines()[1:]) == 60


def test_the_oligos_are_saved_as_csv(replacement, deletion):
    rows = oligo_rows(replacement)
    assert [row["Oligo"] for row in rows][:2] == [
        "Cassette forward (arm tail)",
        "Cassette reverse (arm tail)",
    ]
    text = oligo_csv(replacement)
    assert text.splitlines()[0].startswith("Oligo,Length (nt),Tm of annealing part (C)")
    assert len(text.splitlines()) == len(replacement.oligos) + 1
    # An oligo with no melting temperature leaves the column empty rather
    # than printing a nought.
    assert oligo_rows(deletion)[0]["Tm of the annealing part (°C)"] == "—"
    assert ",," in oligo_csv(deletion).splitlines()[1]
