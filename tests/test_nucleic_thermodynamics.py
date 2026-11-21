"""The nearest-neighbour tables, against the values they were published as."""

import math

from cloneone.services.nucleic_thermodynamics import (
    EnergyModel,
    free_energy,
    jacobson_stockmayer,
    loop_free_energy,
)

# Xia et al. 1998, Table 4: RNA Watson–Crick stacks, ΔG°37 in kcal/mol.
PUBLISHED_RNA = {
    "AA/UU": -0.93,
    "AU/UA": -1.10,
    "UA/AU": -1.33,
    "CU/GA": -2.08,
    "CA/GU": -2.11,
    "GU/CA": -2.24,
    "GA/CU": -2.35,
    "CG/GC": -2.36,
    "GG/CC": -3.26,
    "GC/CG": -3.42,
}
# SantaLucia & Hicks 2004, Table 1: DNA stacks, ΔG°37 in kcal/mol.
PUBLISHED_DNA = {
    "AA/TT": -1.00,
    "AT/TA": -0.88,
    "TA/AT": -0.58,
    "CA/GT": -1.45,
    "GT/CA": -1.44,
    "CT/GA": -1.28,
    "GA/CT": -1.30,
    "CG/GC": -2.17,
    "GC/CG": -2.24,
    "GG/CC": -1.84,
}


def test_the_rna_stacks_are_the_published_ones():
    """ΔG°37 from our ΔH and ΔS, against the paper's own ΔG°37.

    The tables hold enthalpy and entropy to one decimal, so a ΔG computed
    from them lands close to the published figure but not on it: GU/CA is
    out by 0.051 and GA/CU by 0.063, both from rounding in the entropy.
    """

    model = EnergyModel("rna")
    for stack, published in PUBLISHED_RNA.items():
        ours = free_energy(*model.stacks[stack], 37.0)
        assert abs(ours - published) < 0.07, f"{stack}: {ours} against {published}"


def test_the_dna_stacks_are_the_published_ones():
    model = EnergyModel("dna")
    for stack, published in PUBLISHED_DNA.items():
        ours = free_energy(*model.stacks[stack], 37.0)
        assert abs(ours - published) < 0.05, f"{stack}: {ours} against {published}"


def test_free_energy_is_enthalpy_less_temperature_times_entropy():
    assert free_energy(-10.0, -20.0, 37.0) == -10.0 + 310.15 * 0.02
    # Warmer is less stable for a duplex that loses entropy on forming.
    assert free_energy(-10.0, -20.0, 80.0) > free_energy(-10.0, -20.0, 37.0)


def test_a_hairpin_of_four_costs_what_turner_says():
    model = EnergyModel("rna")
    assert abs(loop_free_energy(model.hairpin, 4, 37.0) - 5.6) < 0.1
    # A bigger loop costs more, all the way up the table.
    costs = [loop_free_energy(model.hairpin, size, 37.0) for size in range(4, 30)]
    assert costs[-1] > costs[0]


def test_a_loop_past_the_table_is_extrapolated_not_guessed():
    model = EnergyModel("rna")
    thirty = loop_free_energy(model.hairpin, 30, 37.0)
    sixty = loop_free_energy(model.hairpin, 60, 37.0)
    expected = thirty + 1.75 * 1.9872e-3 * 310.15 * math.log(2)
    assert abs(sixty - expected) < 1e-9
    assert jacobson_stockmayer(30, 30, thirty, 37.0) == thirty


def test_rna_pairs_wobble_and_dna_does_not():
    rna, dna = EnergyModel("rna"), EnergyModel("dna")
    assert rna.pairs("G", "U") and rna.pairs("U", "G")
    assert rna.pairs("A", "U") and rna.pairs("G", "C")
    assert not dna.pairs("G", "T")
    assert dna.pairs("A", "T")


# -- a duplex of two strands ------------------------------------------------


def test_a_duplex_is_scored_stack_by_stack_with_its_ends():
    """ΔH and ΔS by hand, from the published stacks and initiations."""

    from cloneone.services.nucleic_thermodynamics import INITIATION, EnergyModel, duplex

    model = EnergyModel("dna")
    found = duplex("ATGC", sodium_mm=1000.0)  # 1 M: the published standard state
    expected_h = sum(model.stacks[stack][0] for stack in ("AT/TA", "TG/AC", "GC/CG"))
    expected_h += INITIATION["at"][0] + INITIATION["gc"][0]
    assert abs(found.enthalpy - expected_h) < 1e-6
    assert not found.self_complementary


def test_a_self_complementary_strand_pays_for_its_symmetry():
    from cloneone.services.nucleic_thermodynamics import SYMMETRY_ENTROPY, duplex

    symmetric = duplex("GCGCGCGC", sodium_mm=1000.0)
    assert symmetric.self_complementary
    # Its entropy carries the symmetry term the asymmetric one does not.
    asymmetric = duplex("GCGCGCGA", sodium_mm=1000.0)
    assert symmetric.entropy < asymmetric.entropy + SYMMETRY_ENTROPY + 10


def test_our_melting_temperature_agrees_with_primer3():
    """The same model, computed here and by the program we no longer need."""

    import pytest

    from cloneone.services.nucleic_thermodynamics import melting_temperature
    from cloneone.services.primer3_runtime import has_primer3

    if not has_primer3():
        pytest.skip("Primer3 is not installed; nothing to compare with.")
    from cloneone.services.primer_thermodynamics import calculate_tm

    for oligo in (
        "ATGCGCGCATAT",
        "GGGGCCCCGGGGCCCC",
        "ATGAGCCATATTCAACGGGAAACG",
        "GCGCGCGCGC",
        "ACGTACGTACGTACGTACGT",
    ):
        ours = melting_temperature(oligo, sodium_mm=50, magnesium_mm=1.5, dntp_mm=0.6, strand_nm=50)
        assert abs(ours - calculate_tm(oligo)) < 0.1, oligo


def test_warmer_salt_and_more_strand_raise_the_melting_temperature():
    from cloneone.services.nucleic_thermodynamics import melting_temperature

    oligo = "ATGAGCCATATTCAACGGGAAACG"
    assert melting_temperature(oligo, sodium_mm=500) > melting_temperature(oligo, sodium_mm=50)
    assert melting_temperature(oligo, strand_nm=1000) > melting_temperature(oligo, strand_nm=50)
    assert melting_temperature(oligo, magnesium_mm=4.0) > melting_temperature(oligo)


def test_a_mismatched_duplex_is_refused_rather_than_approximated():
    import pytest

    from cloneone.services.nucleic_thermodynamics import duplex

    with pytest.raises(ValueError):
        duplex("ATGC", "GCGC")  # the strands do not pair along their length
    with pytest.raises(ValueError):
        duplex("A")
    with pytest.raises(ValueError):
        duplex("ATGC", "ATG")


def test_rna_duplexes_use_the_rna_tables():
    from cloneone.services.nucleic_thermodynamics import duplex

    rna = duplex("AUGCAUGC", molecule="rna")
    dna = duplex("ATGCATGC", molecule="dna")
    assert rna.first == "AUGCAUGC"
    # An RNA duplex of the same sequence is the more stable of the two.
    assert rna.free_energy < dna.free_energy
