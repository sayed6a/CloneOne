"""Ambiguity, case and alphabet, checked for agreement between modules.

Every module in CloneOne handles IUPAC ambiguity codes. The audit
question is not whether each one handles them but whether they handle
them *the same way*, because a sequence that means one thing to the
translator and another to the reverse complement is worse than one that
is rejected by both.

The failure this file was written after: ``cloneone.core.sequence``
deleted every ambiguity code while cleaning, so a sequence came back
shorter than it went in, and ``translate_dna`` removed N before
translating, which shifted the reading frame and returned a protein for a
sequence nobody had supplied.
"""

from __future__ import annotations

import pytest

from cloneone.core import sequence as core_sequence
from cloneone.legacy import sequence_utils
from cloneone.services import nucleic_thermodynamics as thermo
from cloneone.services.sequence_composition import composition, melting_rows
from cloneone.services.sequence_model import reverse_complement, translate
from cloneone.services.sequence_operations import reverse_complement_iupac

#: The ten two- and three-way codes, plus N. Every one of these is a
#: legitimate base in a GenBank record.
AMBIGUITY_CODES = "RYKMSWBDHVN"
ALL_CODES = "ACGT" + AMBIGUITY_CODES


# -- nothing may change length ---------------------------------------------


def test_cleaning_a_sequence_keeps_every_nucleotide_code():
    """A cleaner that shortens the sequence moves every coordinate after
    the base it dropped. That is the whole hazard."""

    assert core_sequence.clean_dna(ALL_CODES) == ALL_CODES
    assert len(core_sequence.clean_dna(ALL_CODES)) == len(ALL_CODES)


def test_cleaning_still_removes_what_is_not_a_base():
    assert core_sequence.clean_dna("acg t\n1-2 ZZ") == "ACGT"


@pytest.mark.parametrize("code", AMBIGUITY_CODES)
def test_an_ambiguity_code_survives_cleaning_on_its_own(code):
    assert core_sequence.clean_dna(f"AC{code}GT") == f"AC{code}GT"


def test_reverse_complement_preserves_length_through_every_code():
    for implementation in (
        core_sequence.reverse_complement,
        reverse_complement,
        reverse_complement_iupac,
    ):
        got = implementation(ALL_CODES)
        assert len(got) == len(ALL_CODES), (
            f"{implementation.__module__}.{implementation.__name__} returned "
            f"{len(got)} bases for {len(ALL_CODES)}"
        )


# -- the implementations that must agree -----------------------------------

#: Reverse complement is implemented in more than one place. These three
#: are the general-purpose ones and must give the same answer.
GENERAL_PURPOSE = (
    core_sequence.reverse_complement,
    reverse_complement,
    reverse_complement_iupac,
)


def test_the_general_purpose_reverse_complements_agree_on_ambiguity():
    answers = {implementation(ALL_CODES).upper() for implementation in GENERAL_PURPOSE}
    assert len(answers) == 1, f"they disagree: {answers}"


@pytest.mark.parametrize(
    ("code", "complement"),
    [
        ("R", "Y"),
        ("Y", "R"),
        ("K", "M"),
        ("M", "K"),
        ("B", "V"),
        ("V", "B"),
        ("D", "H"),
        ("H", "D"),
        ("S", "S"),
        ("W", "W"),
        ("N", "N"),
    ],
)
def test_each_ambiguity_code_complements_to_the_right_partner(code, complement):
    """R is A-or-G, so its complement is T-or-C, which is Y. S and W are
    their own complements, and getting those wrong would be invisible."""

    for implementation in GENERAL_PURPOSE:
        assert implementation(code).upper() == complement, (
            f"{implementation.__module__} complements {code} to "
            f"{implementation(code)}, not {complement}"
        )


def test_the_thermodynamic_reverse_complement_is_deliberately_narrower():
    """It serves a model that has no stack for an ambiguity code.

    Collapsing to N is fine there because the duplex is then refused
    outright; it is pinned here so the difference stays deliberate rather
    than becoming a surprise to the next reader.
    """

    assert thermo.reverse_complement("ACGTRY") == "NNACGT"
    assert thermo.reverse_complement("ACGT") == "ACGT"


# -- translation must not move the frame -----------------------------------


def test_an_ambiguous_base_is_translated_in_place_not_removed():
    """Deleting the N turns ATG-N-AAACCCGGG into ATGAAACCCGGG, which reads
    MKPG. The sequence actually supplied reads MXTR."""

    supplied = "ATGNAAACCCGGG"
    assert core_sequence.translate_dna(supplied) == "MXTR"
    assert translate(supplied, 1) == "MXTR"
    assert sequence_utils.translate(supplied) == "MXTR"
    # The sequence without the N is a different sequence and reads differently.
    assert core_sequence.translate_dna("ATGAAACCCGGG") == "MKPG"


def test_the_translators_agree_on_ambiguous_codons():
    for supplied in ("ATGNNNCCC", "ATGRYACCC", "ATGNAACCC", "CTNCTNCTN"):
        answers = {
            core_sequence.translate_dna(supplied),
            translate(supplied, 1),
            sequence_utils.translate(supplied),
        }
        assert len(answers) == 1, f"{supplied} translates {len(answers)} ways: {answers}"


def test_a_protein_is_never_longer_than_the_codons_supplied():
    for supplied in ("ATG", "ATGN", "ATGNN", "ATGNNN", "ATGNNNN"):
        assert len(translate(supplied, 1)) == len(supplied) // 3


# -- GC share: one convention, stated -------------------------------------


@pytest.mark.parametrize("sequence", ["ACGTNRY", "GGGGNNNN", "ATGC", "NNNN"])
def test_the_core_helper_and_the_services_agree_on_gc(sequence):
    """Both count ambiguous bases in the denominator."""

    assert core_sequence.gc_percent(sequence) == pytest.approx(
        composition(sequence).gc_percent, abs=0.01
    )


def test_gc_counts_ambiguous_bases_in_the_denominator():
    """A sequence half N is not a sequence that is wholly GC."""

    found = composition("GGGGNNNN")
    assert found.gc_percent == pytest.approx(50.0)
    assert found.ambiguous == 4
    assert core_sequence.gc_percent("GGGGNNNN") == pytest.approx(50.0)


def test_gc_and_at_shares_only_sum_to_a_hundred_without_ambiguity():
    """Worth stating, because it looks like an invariant and is not.

    With ambiguous bases in the denominator the two shares leave the
    ambiguous fraction unaccounted for, which is why the count is
    reported beside them.
    """

    clean = composition("ACGTACGT")
    assert clean.gc_percent + clean.at_percent == pytest.approx(100.0)

    ambiguous = composition("ACGTACGTNRY")
    assert ambiguous.gc_percent + ambiguous.at_percent < 100.0
    unaccounted = 100.0 - ambiguous.gc_percent - ambiguous.at_percent
    assert unaccounted == pytest.approx(100.0 * 3 / 11, abs=0.01)


# The web helper used to count GC over the unambiguous bases only, so
# GGGGNNNN read as 100% there and 50% in the desktop services. Both
# conventions are defensible; carrying both in one product without saying
# which was which is not. The helper now follows the services, and these
# tests hold the two together rather than merely recording that they differ.


@pytest.mark.parametrize(
    "sequence",
    [
        "GGGGNNNN",
        "ACGTACGT",
        "ACGTACGTNRY",
        "NNNNNNNN",
        "GCGCGCGC",
        "ATATATAT",
        "ACGTRYKMSWBDHVN",
        "acgtnnnn",
        "ACGT ACGT\nNNNN",
        "ACGU",
    ],
)
def test_the_web_helper_and_the_desktop_services_report_the_same_gc(sequence):
    """One sequence, one GC number, wherever it is asked.

    A user who reads 50% on the desktop and 100% in the browser for the
    same sequence has no way to tell which is the product's answer.
    """

    assert sequence_utils.gc_percent(sequence) == pytest.approx(
        composition(sequence).gc_percent, abs=0.01
    )


def test_ambiguous_bases_are_in_the_gc_denominator_on_both_sides():
    """The convention itself, stated once so changing it fails here.

    GGGGNNNN is 50%: a lower bound on the GC of a sequence half of which
    is unknown, not the GC of the half that is known.
    """

    assert sequence_utils.gc_percent("GGGGNNNN") == pytest.approx(50.0)
    assert composition("GGGGNNNN").gc_percent == pytest.approx(50.0)


def test_the_web_helper_does_not_count_whitespace_as_a_base():
    """Putting ambiguous bases in the denominator only helps if nothing
    else gets in there too. Pasted sequence arrives wrapped."""

    assert sequence_utils.gc_percent("GG\nCC") == pytest.approx(100.0)
    assert sequence_utils.gc_percent("  AATT  ") == pytest.approx(0.0)


# -- case and alphabet -----------------------------------------------------


@pytest.mark.parametrize(
    "pair", [("atgaaacccggg", "ATGAAACCCGGG"), ("AtGaAaCcCgGg", "ATGAAACCCGGG")]
)
def test_soft_masked_input_gives_the_same_science(pair):
    """Lowercase marks a repeat-masked region; it does not change the DNA."""

    lower, upper = pair
    assert translate(lower, 1) == translate(upper, 1)
    assert composition(lower).gc_percent == composition(upper).gc_percent
    assert core_sequence.clean_dna(lower) == upper


def test_lowercase_does_not_change_a_melting_temperature():
    lower = "acgtacgtacgtacgt"
    assert thermo.melting_temperature(lower) == thermo.melting_temperature(lower.upper())


def test_the_reverse_complement_keeps_the_case_it_was_given():
    """Soft-masking survives the operation, which is the point of it."""

    assert reverse_complement("atgc") == "gcat"
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("AtGc") == "gCaT"


@pytest.mark.parametrize("rna", ["AUGAAACCCGGG", "augaaacccggg"])
def test_a_transcript_pasted_in_is_read_as_its_dna(rna):
    """U for T, so an mRNA sequence translates rather than failing."""

    assert translate(rna, 1) == "MKPG"
    assert composition(rna).counts["T"] == composition("ATGAAACCCGGG").counts["T"]


def test_uracil_is_counted_as_thymine_not_as_ambiguous():
    found = composition("ACGUACGU")
    assert found.ambiguous == 0
    assert found.counts["T"] == 2
    assert found.length == 8


# -- refusals say what is wrong -------------------------------------------


def test_the_nearest_neighbour_model_names_the_codes_it_cannot_use():
    """It has no stack for an ambiguity code, and the refusal used to
    report that R does not pair with N -- true, and no help in finding
    the R."""

    with pytest.raises(ValueError, match="unambiguous sequence") as problem:
        thermo.melting_temperature("ACGTACGTNRYACGTACGT")
    message = str(problem.value)
    for code in ("N", "R", "Y"):
        assert code in message


def test_a_genuine_mismatch_is_still_reported_as_a_mismatch():
    """The ambiguity check must not swallow the case it was not for."""

    with pytest.raises(ValueError, match="perfect duplex"):
        thermo.duplex("ACGTACGTAC", "GTACGTACGA")


def test_the_melting_table_declines_rather_than_guessing_on_ambiguity():
    rows = melting_rows("ACGTACGTNRYACGTACGT")
    nearest = [row for row in rows if "Nearest-neighbour" in row["Rule"]]
    assert nearest, rows
    assert nearest[0]["Tm (°C)"] == ""
    assert "needs A, C, G" in nearest[0]["Note"]
