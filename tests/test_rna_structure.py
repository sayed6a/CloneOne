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
    """tRNA-Phe does not fold into its cloverleaf under this parameter set.

    Coaxial stacking and the stable-tetraloop bonuses are not in the tables
    this model carries, and they are worth roughly the gap below. The test
    holds the gap so that adding those terms has to change it here too.
    """

    predicted = fold(TRNA)
    known = energy_of(TRNA, CLOVERLEAF)
    gap = known - predicted.free_energy
    assert 6.0 < gap < 12.0, gap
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
