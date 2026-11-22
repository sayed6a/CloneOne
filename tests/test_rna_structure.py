"""Folding: the recurrences, the traceback, and what the model cannot do."""

import pytest

from cloneone.services.rna_structure import MAX_LENGTH, energy_of, fold

HAIRPIN = "GGGGAAAACCCC"
LONG_STEM = "GCGCGCGCAAAAAGCGCGCGC"
# Yeast tRNA-Phe and the cloverleaf it is known to take.
TRNA = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"
CLOVERLEAF = "(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))...."


def test_a_designed_hairpin_folds_as_it_was_designed():
    found = fold(HAIRPIN)
    assert found.dot_bracket == "((((....))))"
    assert found.pairs == [(0, 11), (1, 10), (2, 9), (3, 8)]
    assert found.free_energy < -4.0


def test_the_fold_and_the_score_of_that_fold_agree():
    """The traceback and the energy table must tell the same story."""

    for sequence in (HAIRPIN, LONG_STEM, "GGGGAAAACCCCAAAAGGGGAAAACCCC"):
        found = fold(sequence)
        assert energy_of(sequence, found.dot_bracket) == found.free_energy


def test_a_sequence_that_cannot_pair_has_no_structure():
    found = fold("AAAAAAAAAAAAAAAAAAAA")
    assert found.dot_bracket == "." * 20
    assert found.free_energy == 0.0
    assert found.pairs == []


def test_a_longer_stem_is_more_stable_than_a_shorter_one():
    assert fold(LONG_STEM).free_energy < fold(HAIRPIN).free_energy


def test_no_base_pair_stands_alone():
    """A helix is at least two stacked pairs, in every fold."""

    for sequence in (TRNA, LONG_STEM, "GGCAUGCAAGCUUGGCACCGAUAGCAUGCUAGCUUAGCGGAUC"):
        pairs = set(fold(sequence).pairs)
        for i, j in pairs:
            assert (i + 1, j - 1) in pairs or (i - 1, j + 1) in pairs, (i, j)


def test_warmth_costs_a_structure_its_stability():
    cold = fold(HAIRPIN, temperature_c=10.0)
    warm = fold(HAIRPIN, temperature_c=75.0)
    assert warm.free_energy > cold.free_energy
    # Four G·C pairs hold at 75 °C; a weak stem does not.
    weak = "GAUAAAAAUAUC"
    assert fold(weak, temperature_c=10.0).pairs
    assert fold(weak, temperature_c=75.0).pairs == []


def test_what_the_model_cannot_do_yet_is_measured_not_hidden():
    """tRNA-Phe still does not fold into its cloverleaf, and by how much.

    The measured hairpin table, Turner's multibranch approximation and the
    dangling ends took this gap from 8.8 to 5.3 kcal/mol. What is left is
    coaxial stacking: in a tRNA the acceptor stem stacks on the T-arm and
    the D-arm on the anticodon arm, and this model scores neither. The test
    holds the gap so that adding it has to change this line too.
    """

    predicted = fold(TRNA)
    known = energy_of(TRNA, CLOVERLEAF)
    gap = known - predicted.free_energy
    assert 4.0 < gap < 7.0, gap
    assert predicted.dot_bracket != CLOVERLEAF


def test_a_structure_can_be_scored_as_well_as_predicted():
    assert energy_of(HAIRPIN, "((((....))))") == fold(HAIRPIN).free_energy
    assert energy_of(HAIRPIN, "." * 12) == 0.0
    with pytest.raises(ValueError):
        energy_of(HAIRPIN, "(((")
    with pytest.raises(ValueError):
        energy_of(HAIRPIN, "(((((((.....")


def test_what_folding_refuses():
    with pytest.raises(ValueError):
        fold("")
    with pytest.raises(ValueError):
        fold("ACGUNNNNACGU")  # an ambiguous base has no thermodynamics
    with pytest.raises(ValueError):
        fold("A" * (MAX_LENGTH + 1))


def test_dna_folds_too_and_pairs_no_wobble():
    found = fold("GGGGAAAACCCC", molecule="dna")
    assert found.molecule == "dna"
    assert found.dot_bracket == "((((....))))"
    assert "U" not in found.sequence


def test_a_measured_tetraloop_is_scored_from_the_table_not_the_equation():
    """A UUCG loop closed by C·G is one Turner measured: 3.7 kcal/mol."""

    from cloneone.services.nucleic_thermodynamics import special_hairpin

    assert abs(special_hairpin("CUUCGG") - 3.7) < 1e-9
    # Stem stacks of −3.29 and −3.39, plus that loop, and nothing else.
    found = fold("GGCUUCGGCC")
    assert found.dot_bracket == "(((....)))"
    assert abs(found.free_energy - (-3.29 - 3.39 + 3.7)) < 0.05


def test_an_all_c_loop_and_an_au_closure_each_pay_their_penalty():
    from cloneone.services.nucleic_thermodynamics import (
        HAIRPIN_C3_PENALTY,
        TERMINAL_AU_GU_PENALTY,
    )

    assert HAIRPIN_C3_PENALTY == 1.5
    assert TERMINAL_AU_GU_PENALTY == 0.5
    # The same stem and loop size, closed by G·C and by A·U.
    strong = fold("GGGGAAAACCCC").free_energy
    weak = fold("GGGAAAAACCCU").free_energy
    assert weak > strong
