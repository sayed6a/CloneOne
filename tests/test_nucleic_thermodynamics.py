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
