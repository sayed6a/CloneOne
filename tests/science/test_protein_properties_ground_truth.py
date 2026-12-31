"""Protein properties against values CloneOne did not produce.

``calculate_protein_properties`` hands back a dozen numbers, most of them
from Biopython's ``ProteinAnalysis``. The rest of the suite checks that the
wiring around them is right. Nothing checked that the numbers themselves are
right, so the claim rested on trusting the dependency.

**What is anchored outside CloneOne, and how**

* *Residue count and average mass* against UniProtKB's own ``molWeight``.
  A curated database value, not a second run of the same formula.
* *Extinction coefficient* against Gill & von Hippel's published per-residue
  contributions, recomputed here from the paper's constants. Biopython is not
  consulted for the expected value.
* *GRAVY* against the Kyte-Doolittle table in
  ``cloneone.services.protein_profiling``. That is a second, independently
  transcribed copy of the scale living in this repository, so the check also
  catches a transcription error in either table. It is cross-validation, not
  an external anchor.
* *Aliphatic index* against Ikai's formula recomputed from composition.

**What is not anchored, and is labelled as such**

* *Theoretical pI* has no external reference here. ExPASy publishes the
  Bjellqvist pKa set, but transcribing it from memory would invent the very
  ground truth the test exists to supply, and Biopython's own table cannot
  check Biopython. What is verified is the defining property: net charge is
  zero at the reported pI. A pI that is simply the wrong root of the right
  equation passes this; a pI that is not a root fails it.
* *Instability index* is not anchored here, and the reason first given for
  that was wrong. It said Guruprasad's DIWV matrix is "not published in a form
  this repository holds"; Biopython ships it as
  ``Bio.SeqUtils.ProtParamData.DIWV``. What is impossible is an *anchor*, for
  the same reason as the pI above: Biopython computes the index, so Biopython's
  own table cannot check it. It is covered as a delegation in
  ``test_protein_delegation.py`` instead.

Both gaps are recorded in ``docs/protein_production/feature_gap_matrix.csv``.

Sources
-------
- Gill SC, von Hippel PH. Calculation of protein extinction coefficients from
  amino acid sequence data. Anal Biochem 182:319-326 (1989).
- Kyte J, Doolittle RF. A simple method for displaying the hydropathic
  character of a protein. J Mol Biol 157:105-132 (1982).
- Ikai A. Thermostability and aliphatic index of globular proteins.
  J Biochem 88:1895-1898 (1980).
- UniProt Consortium. UniProt: the Universal Protein Knowledgebase.
"""

from __future__ import annotations

from collections import Counter

import pytest
from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint

from cloneone.services.protein_analysis import calculate_protein_properties
from cloneone.services.protein_profiling import HYDROPATHY

from . import reference_data as rd

# Gill & von Hippel (1989): molar absorptivity at 280 nm contributed by one
# tryptophan, one tyrosine and one cystine (a pair of cysteines), in M-1 cm-1.
TRYPTOPHAN_280 = 5500
TYROSINE_280 = 1490
CYSTINE_280 = 125

ACCESSIONS = rd.PROTEIN_ACCESSIONS


@pytest.fixture(scope="module", params=ACCESSIONS)
def protein(request):
    """One reference protein: its accession, sequence and computed properties."""

    accession = request.param
    sequence = rd.protein_sequence(accession)
    return accession, sequence, calculate_protein_properties(sequence)


def test_the_vendored_record_is_the_protein_it_claims_to_be(protein):
    accession, sequence, _ = protein
    assert len(sequence) == rd.protein_length(accession), rd.PROTEIN_NAMES[accession]
    assert set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY"), (
        f"{accession} holds a non-standard residue, so the formula-dependent "
        "properties would not be calculated and this file is the wrong fixture"
    )


def test_the_residue_count_matches_uniprot(protein):
    accession, _, properties = protein
    assert properties["protein_length_aa"] == rd.protein_length(accession)


def test_the_average_mass_matches_the_mass_uniprot_publishes(protein):
    """Within 1 Da, which is what UniProt's rounding to whole daltons allows."""

    accession, _, properties = protein
    expected = rd.protein_mass_da(accession)
    assert properties["molecular_weight_da"] == pytest.approx(expected, abs=1.0), (
        f"{rd.PROTEIN_NAMES[accession]}: UniProt publishes {expected} Da"
    )


def test_the_kilodalton_mass_is_the_dalton_mass(protein):
    """Both are rounded to six decimals, so they agree to that resolution."""

    _, _, properties = protein
    assert properties["molecular_weight_kda"] == pytest.approx(
        properties["molecular_weight_da"] / 1000, abs=1e-6
    )


def test_the_extinction_coefficients_are_gill_and_von_hippels(protein):
    """Recomputed from the paper's constants, not read back from Biopython."""

    _, sequence, properties = protein
    counts = Counter(sequence)
    reduced = counts["W"] * TRYPTOPHAN_280 + counts["Y"] * TYROSINE_280
    # The disulfide limit assumes every cysteine that can pair has paired.
    oxidised = reduced + (counts["C"] // 2) * CYSTINE_280
    assert properties["extinction_coefficient_reduced_molar"] == reduced
    assert properties["extinction_coefficient_disulfide_molar"] == oxidised


def test_a_protein_without_a_cysteine_pair_has_one_extinction_coefficient(protein):
    _, sequence, properties = protein
    if Counter(sequence)["C"] >= 2:
        pytest.skip("this protein can form at least one cystine")
    assert (
        properties["extinction_coefficient_reduced_molar"]
        == properties["extinction_coefficient_disulfide_molar"]
    )


def test_gravy_is_the_mean_kyte_doolittle_value(protein):
    """Checked against this repository's other copy of the same scale."""

    _, sequence, properties = protein
    expected = sum(HYDROPATHY[residue] for residue in sequence) / len(sequence)
    assert properties["gravy"] == pytest.approx(expected, abs=1e-6)


def test_the_aliphatic_index_is_ikais_formula(protein):
    _, sequence, properties = protein
    counts = Counter(sequence)
    percent = {a: 100 * counts[a] / len(sequence) for a in "AVIL"}
    expected = percent["A"] + 2.9 * percent["V"] + 3.9 * (percent["I"] + percent["L"])
    assert properties["aliphatic_index"] == pytest.approx(expected, abs=1e-6)


def test_the_net_charge_is_zero_at_the_reported_pi(protein):
    """Self-consistency, not an external anchor: see this module's docstring."""

    _, sequence, properties = protein
    charge = IsoelectricPoint(sequence).charge_at_pH(properties["theoretical_pi"])
    assert charge == pytest.approx(0.0, abs=1e-3)


def test_the_composition_percentages_sum_to_a_hundred(protein):
    _, sequence, properties = protein
    rows = properties["amino_acid_composition"]
    assert sum(row["count"] for row in rows) == len(sequence)
    assert sum(row["percent"] for row in rows) == pytest.approx(100.0, abs=1e-3)


def test_the_atomic_composition_carries_the_elements_a_protein_is_made_of(protein):
    _, _, properties = protein
    composition = properties["atomic_composition"]
    counts = composition["counts"]
    assert {"C", "H", "N", "O", "S"} <= set(counts)
    assert all(isinstance(counts[element], int) for element in "CHNOS")
    assert counts["C"] > counts["S"] > 0
    assert composition["total_atoms"] == sum(counts.values())


def test_the_molecular_formula_spells_out_the_atom_counts(protein):
    """The formula string and the counts are two views of one calculation."""

    _, _, properties = protein
    composition = properties["atomic_composition"]
    counts = composition["counts"]
    expected = "".join(
        f"{element}{counts[element]}" for element in "CHNOS" if counts[element]
    )
    assert composition["formula"] == expected


def test_the_atom_counts_are_consistent_with_the_mass(protein):
    """Carbon alone is ~53% of a protein's mass, so a wrong formula shows up.

    Nitrogen is the tighter check: protein nitrogen content is close to 16%,
    which is why the Kjeldahl factor is 6.25.
    """

    _, _, properties = protein
    counts = properties["atomic_composition"]["counts"]
    mass = properties["molecular_weight_da"]
    nitrogen_fraction = counts["N"] * 14.007 / mass
    assert 0.14 < nitrogen_fraction < 0.19, nitrogen_fraction
