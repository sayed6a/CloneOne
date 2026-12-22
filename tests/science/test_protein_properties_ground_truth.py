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
from itertools import pairwise

import pytest
from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint

from cloneone.services.protein_analysis import (
    CHARGE_CURVE_PH_MAX,
    CHARGE_CURVE_PH_MIN,
    CHARGE_CURVE_PH_STEP,
    calculate_protein_properties,
    property_rows,
)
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


# CIAAW/IUPAC monoisotopic (lightest-isotope) atomic masses, in daltons. These
# are physical constants, not a biology table transcribed from a method paper,
# which is why they can anchor Biopython's monoisotopic mass without the
# circularity that blocks the pI and the instability index: the expected value
# below is built from the molecular formula and these five numbers, and
# Biopython is not consulted for it.
MONOISOTOPIC_ATOMIC_MASS = {
    "C": 12.0,
    "H": 1.00782503207,
    "N": 14.0030740048,
    "O": 15.9949146196,
    "S": 31.97207100,
}


def test_the_monoisotopic_mass_is_the_molecular_formula_weighed(protein):
    """Anchored against the formula, which the atomic-composition tests anchor.

    A monoisotopic mass and a molecular formula are two statements about one
    molecule. Computing the first from the second catches a wrong residue in
    either: Biopython sums per-residue masses, `_atomic_composition` sums
    per-residue atoms, and the two agreeing to a millidalton over a 600-residue
    protein is not something a transcription error survives.
    """

    _, _, properties = protein
    counts = properties["atomic_composition"]["counts"]
    expected = sum(
        MONOISOTOPIC_ATOMIC_MASS[element] * count for element, count in counts.items()
    )
    assert properties["molecular_weight_monoisotopic_da"] == pytest.approx(
        expected, abs=0.01
    ), f"formula {properties['atomic_composition']['formula']} weighs {expected} Da"


def test_the_monoisotopic_mass_is_below_the_average_mass(protein):
    """Always, and by a fraction that grows with the number of carbons.

    Carbon-13 is 1.1% of natural carbon, so the two masses separate by roughly
    0.05% -- about 30 Da for a 60 kDa protein. A test that only asserted
    `mono < average` would pass if the gap were a thousandfold wrong.
    """

    _, _, properties = protein
    average = properties["molecular_weight_da"]
    monoisotopic = properties["molecular_weight_monoisotopic_da"]
    assert monoisotopic < average
    assert 0.0003 < (average - monoisotopic) / average < 0.0009


def test_the_monoisotopic_kilodalton_mass_is_the_dalton_mass(protein):
    _, _, properties = protein
    assert properties["molecular_weight_monoisotopic_kda"] == pytest.approx(
        properties["molecular_weight_monoisotopic_da"] / 1000, abs=1e-6
    )


def test_the_absorbance_is_the_molar_coefficient_over_the_average_mass(protein):
    """ProtParam's "Abs 0.1%": A280 of 1 g/L down a 1 cm path.

    The average mass is the correct divisor because the quantity is per gram
    of bulk protein. Dividing by the monoisotopic mass instead would be wrong
    by the same 0.05% the test above measures -- for lysozyme, about 1e-3 on a
    value of 2.3 -- so a tolerance at the stored resolution tells the two
    apart with three orders of magnitude to spare.

    The tolerance is 1e-6 and not tighter because the field is rounded to six
    decimals: the first version of this test asserted `rel=1e-9` and failed on
    all four proteins against a value that was correct (2.30748 against
    2.3074800200989083). Asserting past the precision a field is stored at
    tests the rounding, not the science.
    """

    _, _, properties = protein
    mass = properties["molecular_weight_da"]
    for state in ("reduced", "disulfide"):
        molar = properties[f"extinction_coefficient_{state}_molar"]
        assert properties[f"absorbance_0_1_percent_{state}"] == pytest.approx(
            molar / mass, abs=1e-6
        )


def test_the_charge_curve_crosses_zero_at_the_reported_pi(protein):
    """The curve and the pI must be one model, not two that agree in testing.

    Checked by bracketing rather than by evaluating the model again: the
    reported pI has to fall between the last positive point of the exported
    curve and the first negative one. Evaluating `charge_at_pH` here would
    re-test `test_the_net_charge_is_zero_at_the_reported_pi` and say nothing
    about the exported points.
    """

    _, _, properties = protein
    curve = properties["net_charge_curve"]
    pi = properties["theoretical_pi"]
    positive = [point["ph"] for point in curve if point["net_charge"] > 0]
    negative = [point["ph"] for point in curve if point["net_charge"] < 0]
    assert positive and negative, "a titration curve must change sign"
    assert max(positive) <= pi <= min(negative), (
        f"pI {pi} is outside the curve's sign change "
        f"({max(positive)} to {min(negative)})"
    )


def test_the_charge_curve_falls_monotonically(protein):
    """Net charge cannot rise with pH: every group deprotonates as pH climbs.

    This is the property that makes the pI a single root, so it is also what
    makes the bracketing above a complete statement rather than a partial one.
    """

    _, _, properties = protein
    charges = [point["net_charge"] for point in properties["net_charge_curve"]]
    pairs = list(pairwise(charges))
    assert len(pairs) == len(charges) - 1
    assert all(later <= earlier for earlier, later in pairs)


def test_the_charge_curve_is_the_declared_grid(protein):
    """Fixed range and step, so two exports of one protein compare equal."""

    _, _, properties = protein
    phs = [point["ph"] for point in properties["net_charge_curve"]]
    assert phs[0] == CHARGE_CURVE_PH_MIN
    assert phs[-1] == CHARGE_CURVE_PH_MAX
    assert len(phs) == 1 + round(
        (CHARGE_CURVE_PH_MAX - CHARGE_CURVE_PH_MIN) / CHARGE_CURVE_PH_STEP
    )
    assert phs == sorted(phs)
    assert len(set(phs)) == len(phs)


def test_the_charge_at_ph_7_is_the_curve_at_ph_7(protein):
    """The convenience scalar is not a second calculation."""

    _, _, properties = protein
    at_seven = next(
        point for point in properties["net_charge_curve"] if point["ph"] == 7.0
    )
    assert properties["net_charge_at_ph_7"] == pytest.approx(
        at_seven["net_charge"], abs=1e-6
    )


def test_the_partial_branch_reports_every_key_the_calculated_branch_does():
    """An ambiguous residue must leave fields `None`, never missing.

    `calculate_protein_properties` returns from two places: one for a sequence
    it can weigh and one for a sequence carrying an unknown symbol. The second
    enumerates its keys by hand, so adding a field to the first and forgetting
    the second turns a `None` into a `KeyError` in whichever screen reads it.

    The distinction matters for the same reason `reproducibility.py` separates
    `null` from `{}`: a field that is absent says nobody computed it, while a
    field that is present and `None` says it was deliberately not computed
    from an incomplete sequence -- which is what the status line says too.
    """

    calculated = calculate_protein_properties("MKWVTFISLLFLFSSAYSRGVFRR")
    partial = calculate_protein_properties("MKWVTFISLLXFLFSSAYSRGVFRR")
    assert partial["status"].startswith("Partial")
    assert partial["unknown_symbols"] == ["X"]

    missing = {
        key
        for key in calculated
        if key not in partial
        # These three are the calculated branch's own extras: a partial result
        # has no half-life table and no interpretations to offer.
        and key not in {
            "estimated_half_life_all_contexts",
            "n_terminal_residue",
            "value_interpretations",
            "assumptions",
        }
    }
    assert not missing, f"the partial branch omits {sorted(missing)}"

    for key in (
        "molecular_weight_monoisotopic_da",
        "molecular_weight_monoisotopic_kda",
        "net_charge_curve",
        "net_charge_at_ph_7",
        "absorbance_0_1_percent_reduced",
        "absorbance_0_1_percent_disulfide",
    ):
        assert partial[key] is None, f"{key} should be None, not {partial[key]!r}"


def test_the_new_properties_reach_the_shared_display_rows(protein):
    """The web and desktop screens both render `property_rows`.

    A number that exists only in the JSON export is not reported to the person
    reading the screen, which is where these three were asked for.
    """

    _, _, properties = protein
    rows = {row["Property"]: row["Value"] for row in property_rows(properties)}
    assert rows["Molecular weight — monoisotopic"] == str(
        properties["molecular_weight_monoisotopic_da"]
    )
    assert rows["Net charge at pH 7.0"] == str(properties["net_charge_at_ph_7"])
    assert rows["Abs 0.1% — reduced"] == str(
        properties["absorbance_0_1_percent_reduced"]
    )
    assert rows["Abs 0.1% — disulfides"] == str(
        properties["absorbance_0_1_percent_disulfide"]
    )
