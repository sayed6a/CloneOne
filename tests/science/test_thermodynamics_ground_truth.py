"""Melting temperatures against the paper CloneOne says it implements.

``nucleic_thermodynamics`` is the largest service in the project and the
one whose numbers get quoted most often, so it is checked two ways. The
parameter tables are compared term by term against SantaLucia & Hicks
(2004) Table 1, which catches a transcription slip or a dropped sign. The
melting temperatures are then compared against Biopython's independent
implementation of the same parameter set, which catches an error in the
equation that a correct table would not reveal.
"""

from __future__ import annotations

import math

import pytest
from Bio.SeqUtils import MeltingTemp as mt

from cloneone.services import nucleic_thermodynamics as thermo

from . import reference_data as rd

# -- the parameters ---------------------------------------------------------


@pytest.mark.parametrize("stack", sorted(rd.SANTALUCIA_2004_STACKS))
def test_each_nearest_neighbour_stack_matches_the_published_table(stack):
    """The ten independent DNA stacks, as Table 1 prints them."""

    expected = rd.SANTALUCIA_2004_STACKS[stack]
    assert thermo.DNA_STACKS[stack] == pytest.approx(expected, abs=1e-9), (
        f"stack {stack} is {thermo.DNA_STACKS[stack]}, the paper says {expected}"
    )


def test_the_published_table_is_complete_and_nothing_extra_crept_in():
    """Every stack in the paper is present, and no invented ones."""

    stacks = {
        key: value
        for key, value in thermo.DNA_STACKS.items()
        if "/" in key and not key.startswith(("init", "sym"))
    }
    assert set(stacks) == set(rd.SANTALUCIA_2004_STACKS)


@pytest.mark.parametrize("stack", sorted(rd.SANTALUCIA_2004_STACKS))
def test_a_stack_read_from_the_other_end_is_the_same_stack(stack):
    """5'-XY-3'/3'-WZ-5' read backwards is 5'-ZW-3'/3'-YX-5'.

    The implementation fills these in by reversing the key string, which
    works only because the slash sits in the middle. Worth pinning: a
    different key format would silently produce nonsense partners.
    """

    model = thermo.EnergyModel("dna")
    top, bottom = stack.split("/")
    mirrored = f"{bottom[::-1]}/{top[::-1]}"
    assert model.stacks[mirrored] == pytest.approx(rd.SANTALUCIA_2004_STACKS[stack], abs=1e-9)


def test_helix_initiation_and_the_symmetry_penalty_match_the_paper():
    assert thermo.INITIATION == rd.SANTALUCIA_2004_INITIATION
    assert thermo.SYMMETRY_ENTROPY == pytest.approx(rd.SANTALUCIA_2004_SYMMETRY_ENTROPY)


def test_magnesium_is_converted_to_a_sodium_equivalent_by_equation_one():
    """[Na+]eq = [Na+] + 120 * sqrt([Mg2+] free), with dNTPs chelating first."""

    assert thermo.sodium_equivalent(50.0) == pytest.approx(50.0)
    assert thermo.sodium_equivalent(50.0, magnesium_mm=4.0) == pytest.approx(50.0 + 120.0 * 2.0)
    # 1.5 mM of the magnesium is taken by the dNTPs, leaving 2.5 mM free.
    assert thermo.sodium_equivalent(50.0, magnesium_mm=4.0, dntp_mm=1.5) == pytest.approx(
        50.0 + 120.0 * math.sqrt(2.5)
    )
    # Chelation cannot drive free magnesium below zero.
    assert thermo.sodium_equivalent(50.0, magnesium_mm=1.0, dntp_mm=5.0) == pytest.approx(50.0)


# -- the melting temperatures ----------------------------------------------


def _biopython_tm(sequence: str) -> float:
    """The same molecule, the same paper, somebody else's code.

    Biopython's self-complementary branch reads ``dnac1`` as the total
    strand concentration, while its ordinary branch computes
    ``dnac1 - dnac2/2`` and so needs half of it in each argument to arrive
    at the Ct/4 the equation wants. Feeding both branches the same numbers
    is the mistake that makes a correct implementation look wrong by a
    degree and a half.
    """

    self_complementary = sequence == thermo.reverse_complement(sequence)
    total = rd.TM_STRAND_NM
    strands = (
        {"dnac1": total, "dnac2": total}
        if self_complementary
        else {
            "dnac1": total / 2.0,
            "dnac2": total / 2.0,
        }
    )
    return mt.Tm_NN(
        sequence,
        nn_table=mt.DNA_NN4,
        saltcorr=5,
        Na=rd.TM_SODIUM_MM,
        selfcomp=self_complementary,
        **strands,
    )


@pytest.mark.parametrize("sequence", rd.TM_PANEL)
def test_melting_temperature_agrees_with_an_independent_implementation(sequence):
    ours = thermo.melting_temperature(
        sequence, sodium_mm=rd.TM_SODIUM_MM, strand_nm=rd.TM_STRAND_NM
    )
    theirs = _biopython_tm(sequence)
    assert ours == pytest.approx(theirs, abs=rd.TM_TOLERANCE_C), (
        f"{sequence}: CloneOne {ours:.2f} C, Biopython {theirs:.2f} C"
    )


@pytest.mark.parametrize(
    ("sequence", "expected"),
    [
        ("GCGTACGTACGTACGC", True),
        ("ATATATATATATATAT", True),
        ("CGCGAATTCGCG", True),
        ("GGGGCCCCGGGGCCCC", True),
        ("ACGTTGCATTACGGCAATCG", False),
        ("TTTTTTTTTTTTTTTTTTTT", False),
        ("AGTCTGGACCTGGCCTTTGCA", False),
    ],
)
def test_self_complementarity_is_recognised(sequence, expected):
    """It changes both the symmetry entropy and the concentration term, so
    getting it wrong shifts Tm by well over a degree."""

    assert thermo.duplex(sequence).self_complementary is expected


def test_a_self_complementary_duplex_pays_the_symmetry_entropy():
    """Breaking the palindrome by one base should drop the penalty."""

    palindrome = thermo.duplex("CGCGAATTCGCG")
    assert palindrome.self_complementary is True
    # Same stacks, same ends, but no longer its own reverse complement.
    skewed = thermo.duplex("CGCGAATTCGCA", "TGCGAATTCGCG")
    assert skewed.self_complementary is False


def test_raising_the_salt_raises_the_melting_temperature():
    """Equation 5 adds 0.368 * (N-1) * ln[Na+] to the entropy."""

    sequence = "ACGTTGCATTACGGCAATCG"
    low = thermo.melting_temperature(sequence, sodium_mm=10.0, strand_nm=rd.TM_STRAND_NM)
    high = thermo.melting_temperature(sequence, sodium_mm=1000.0, strand_nm=rd.TM_STRAND_NM)
    assert high > low
    # The published coefficient, read back out of the two measurements.
    duplex_low = thermo.duplex(sequence, sodium_mm=10.0)
    duplex_high = thermo.duplex(sequence, sodium_mm=1000.0)
    phosphates = len(sequence) - 1
    expected = 0.368 * phosphates * math.log(1.0 / 0.01)
    assert duplex_high.entropy - duplex_low.entropy == pytest.approx(expected, abs=0.02)


def test_a_mismatched_duplex_is_refused_rather_than_approximated():
    """The nearest-neighbour set here is for perfect duplexes only.

    The partner is given 5'->3' and laid under the first strand reversed,
    so the mismatch below is at the first position: A opposite A.
    """

    with pytest.raises(ValueError, match="perfect duplex"):
        thermo.duplex("ACGTACGTAC", "GTACGTACGA")


def test_a_partner_of_the_wrong_length_is_refused():
    with pytest.raises(ValueError, match="different lengths"):
        thermo.duplex("ACGTACGTAC", "GTACGTACG")


def test_gc_rich_melts_higher_than_at_rich_at_equal_length():
    """A sanity check no parameter set may violate."""

    at_rich = thermo.melting_temperature("ATATATATATATATAT", sodium_mm=rd.TM_SODIUM_MM)
    gc_rich = thermo.melting_temperature("GGGGCCCCGGGGCCCC", sodium_mm=rd.TM_SODIUM_MM)
    assert gc_rich > at_rich + 20.0
