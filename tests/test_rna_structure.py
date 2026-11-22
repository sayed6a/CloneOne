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


def test_a_trna_folds_into_its_cloverleaf():
    """The structure yeast tRNA-Phe actually takes, found by this model.

    mfold 3.0 publishes its own folding of this sequence at −22.3 kcal/mol
    (Zuker, Mathews & Turner 1999, Table 4). Ours is within about a
    kilocalorie of that, with every base pair in the same place.
    """

    predicted = fold(TRNA)
    assert predicted.dot_bracket == CLOVERLEAF
    assert -25.0 < predicted.free_energy < -21.0
    assert energy_of(TRNA, CLOVERLEAF) == predicted.free_energy
    assert predicted.stems == 4  # acceptor, D, anticodon and T arms


def test_small_internal_loops_cost_rather_than_pay():
    """A 1×1, a 1×2 and a 2×2 loop all destabilise a helix.

    They were free or better than free when the loop tables were read
    without Turner's own approximation, and a chain of lonely-ish helices
    beat the cloverleaf as a result.
    """

    from cloneone.services.nucleic_thermodynamics import EnergyModel
    from cloneone.services.rna_structure import _internal

    model = EnergyModel("rna")
    one_by_one = "GAC" + "GGGGAAAACCCC" + "CUG"
    assert _internal(one_by_one, 0, 17, 2, 15, 1, 1, model, 37.0) > 0
    text = "GAACC" + "GGGGAAAACCCC" + "GGUUC"
    assert _internal(text, 0, len(text) - 1, 3, len(text) - 4, 2, 2, model, 37.0) > 0
    assert _internal(text, 0, len(text) - 1, 2, len(text) - 4, 1, 2, model, 37.0) > 0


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


# -- helices stacked on one another -----------------------------------------


def test_two_helices_side_by_side_stack_on_each_other():
    """Flush coaxial stacking: no base between them, so they read as one."""

    from cloneone.services.nucleic_thermodynamics import EnergyModel
    from cloneone.services.rna_structure import loop_terms

    model = EnergyModel("rna")
    text = "GGGGAAAACCCCGGGGAAAACCCC"
    flush = [(0, 11), (12, 23)]
    apart = [(0, 11), (13, 24)]
    stacked = loop_terms(text, flush, None, model, 37.0)
    separate = loop_terms(text + "A", apart, model=model, closing=None, temperature=37.0)
    assert stacked < separate  # the stack is worth something
    assert stacked < 0


def test_the_fold_and_the_score_agree_on_every_structure():
    """The search and the energy function are one model, checked both ways."""

    import random

    random.seed(5)
    for _ in range(40):
        sequence = "".join(random.choices("ACGU", k=random.randint(20, 80)))
        found = fold(sequence)
        assert abs(energy_of(sequence, found.dot_bracket) - found.free_energy) < 0.011


def test_the_search_never_claims_better_than_the_full_score():
    """Where the two differ, the search is the pessimistic one."""

    import random

    random.seed(11)
    differences = []
    for _ in range(40):
        sequence = "".join(random.choices("ACGU", k=random.randint(30, 80)))
        found = fold(sequence)
        assert found.free_energy <= found.search_energy + 1e-9
        if found.search_energy - found.free_energy > 0.011:
            differences.append(found.search_energy - found.free_energy)
    # A coaxial stack that straddles a decomposition is missed by the
    # search and found by the scorer. It should stay rare and small.
    assert len(differences) <= 6
    assert all(difference < 3.0 for difference in differences)


def test_our_stacks_match_mfolds_published_decomposition():
    """mfold 3.0 printed its own working for this helix; ours is the same.

    Zuker, Mathews & Turner (1999), Table 4: the acceptor stem of yeast
    tRNA-Phe, stack by stack, with the helix totalling −9.7 kcal/mol.
    """

    from cloneone.services.nucleic_thermodynamics import EnergyModel
    from cloneone.services.rna_structure import _stack

    model = EnergyModel("rna")
    published = [-3.4, -2.4, -1.5, -1.3, -1.1]
    pairs = [(0, 71), (1, 70), (2, 69), (3, 68), (4, 67)]
    ours = [_stack(TRNA, i, i + 1, j, j - 1, model, 37.0) for i, j in pairs]
    for mine, theirs in zip(ours, published, strict=True):
        assert abs(mine - theirs) < 0.05, (mine, theirs)
    assert abs(sum(ours) - (-9.7)) < 0.05
