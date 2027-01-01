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

* *Theoretical pI* is now `cross-checked` against ExPASy's Compute pI/Mw,
  added 1 January 2027. Not `externally-anchored`: this file's own vocabulary
  reserves that for values the project did not compute, and says in as many
  words that "a second implementation of the same formula does not qualify".
  ExPASy is exactly that — the reference implementation, by the group that
  produced the pKa set, but still the same calculation over the same sequence.
  A pKa value wrong in both would pass.
  The gap was recorded as unanchorable, and the reason was half right: Biopython's
  own pKa table cannot check Biopython, and transcribing the Bjellqvist set
  from memory would invent the ground truth the test exists to supply. What
  that argument missed is that the set is published *with an implementation* —
  ExPASy's tool, from the group that produced the pKa values — which can simply
  be asked. The four answers are vendored in ``reference_data.EXPASY_PI`` with
  the date they were retrieved, and agree with CloneOne to better than ExPASy's
  printed precision. What would lift this to an anchor is a *different* method:
  a second pKa set, or a measured isoelectric-focusing value. Both are still
  absent and still recorded in the gap matrix.
* *Monoisotopic mass* gains a second `cross-checked` route, from the same
  ExPASy queries — the tool reports pI and mass together. It stays checked
  against CloneOne's own molecular formula as well: the formula check catches a
  bad formula, the ExPASy check catches CloneOne and that formula agreeing on a
  misread ProtParam convention. Still not an anchor, for the same reason as the
  pI, and the gap matrix still asks for a published mass.

* *Instability index*, *aliphatic index* and *GRAVY* against ExPASy's
  ProtParam, added 1 January 2027 by the same move. The instability index had
  no outside comparison of any kind, and the reason first given for that was
  wrong: it said Guruprasad's DIWV matrix is "not published in a form this
  repository holds", when Biopython ships it as
  ``Bio.SeqUtils.ProtParamData.DIWV``. The true obstacle was narrower —
  Biopython computes the index from that matrix, so nothing built *here* can
  check it — and ProtParam is not here. It also prints CloneOne's own stability
  threshold as a word, which serum albumin makes worth testing: at 40.28 it
  falls a quarter of a unit on the unstable side of 40.
  All three are `cross-checked` for the pI's reason. ProtParam sums the same
  DIWV matrix and the same two formulae, so a wrong matrix would pass.
  The index remains covered as a delegation in ``test_protein_delegation.py``
  as well: this file checks the number, that one checks who computed it.

**What is not anchored, and is labelled as such**

* *Everything above that says `cross-checked`.* The distinction is worth
  restating because this module is where it is easiest to lose: every ExPASy
  comparison here is one implementation of a published method against another
  implementation of the same method. They catch transcription, wiring and
  misapplication. None of them catches the method being wrong, and none is
  evidence that a number describes a real protein in a real buffer.

What is left -- a second pKa set, a method-to-method delta, a published
monoisotopic mass, a measured value of any kind -- is recorded in
``docs/protein_production/feature_gap_matrix.csv``.

Sources
-------
- Gill SC, von Hippel PH. Calculation of protein extinction coefficients from
  amino acid sequence data. Anal Biochem 182:319-326 (1989).
- Kyte J, Doolittle RF. A simple method for displaying the hydropathic
  character of a protein. J Mol Biol 157:105-132 (1982).
- Ikai A. Thermostability and aliphatic index of globular proteins.
  J Biochem 88:1895-1898 (1980).
- UniProt Consortium. UniProt: the Universal Protein Knowledgebase.
- Bjellqvist B, Hughes GJ, Pasquali C, et al. The focusing positions of
  polypeptides in immobilized pH gradients can be predicted from their amino
  acid sequences. Electrophoresis 14:1023-1031 (1993). PMID 8125050.
- Gasteiger E, Hoogland C, Gattiker A, et al. Protein identification and
  analysis tools on the ExPASy server. In: The Proteomics Protocols Handbook,
  Humana Press (2005). The tool itself is at
  https://web.expasy.org/compute_pi/ and ProtParam at
  https://web.expasy.org/protparam/; their answers for this panel are vendored
  in ``reference_data`` as ``EXPASY_*`` and ``PROTPARAM_*``. The chapter's page
  range is not quoted here because it could not be resolved through an index,
  only recalled.
- Guruprasad K, Reddy BVB, Pandit MW. Correlation between stability of a
  protein and its dipeptide composition. Protein Eng 4:155-161 (1990). The
  instability index and the DIWV matrix ProtParam and Biopython both sum.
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
    """Self-consistency: the pI is a root of the charge equation.

    Kept now that an external anchor exists, because the two say different
    things. This one would still catch a pI that is not a root at all, which
    the ExPASy comparison below would only catch to two decimals.
    """

    _, sequence, properties = protein
    charge = IsoelectricPoint(sequence).charge_at_pH(properties["theoretical_pi"])
    assert charge == pytest.approx(0.0, abs=1e-3)


def test_the_theoretical_pi_is_the_pi_expasy_computes(protein):
    """The first outside check on the pI, which until now had none.

    ExPASy's Compute pI/Mw implements the Bjellqvist pKa set that CloneOne
    reaches through Biopython, so this checks one implementation of the method
    against the other. It does not check the method: a pKa value wrong in both
    would pass, which is why the state this supports is `cross-checked` and
    not `externally-anchored`. The matrix still records the rest.
    """

    accession, _, properties = protein
    expected = rd.expasy_pi(accession)
    assert properties["theoretical_pi"] == pytest.approx(expected, abs=rd.PI_TOLERANCE), (
        f"{rd.PROTEIN_NAMES[accession]}: ExPASy Compute pI/Mw gives {expected}, "
        f"CloneOne {properties['theoretical_pi']}"
    )


def test_the_monoisotopic_mass_is_the_mass_expasy_computes(protein):
    """The same two queries report the mass; this checks it outside the repo.

    ``test_the_monoisotopic_mass_is_the_molecular_formula_weighed`` stays as
    well. It weighs CloneOne's own formula, so it catches a wrong formula but
    not CloneOne and that formula agreeing on a misread ProtParam convention.
    Only an outside implementation catches the second.
    """

    accession, _, properties = protein
    expected = rd.expasy_monoisotopic_da(accession)
    assert properties["molecular_weight_monoisotopic_da"] == pytest.approx(
        expected, abs=rd.MONOISOTOPIC_TOLERANCE_DA
    ), (
        f"{rd.PROTEIN_NAMES[accession]}: ExPASy gives {expected} Da, CloneOne "
        f"{properties['molecular_weight_monoisotopic_da']} Da"
    )


def test_the_instability_index_is_the_index_protparam_computes(protein):
    """The index had no outside comparison at all; now it has one.

    VALIDATION_STATUS.md called an outside value impossible here, and that was
    true of anything built in this repository: Biopython computes the index
    from Biopython's DIWV matrix, so neither can check the other. ExPASy's
    ProtParam computes it independently and prints it, which is a third party
    to ask. Both sum Guruprasad's matrix, so this catches a misapplied formula
    or a mistransposed matrix, not a wrong one: `cross-checked`, not an anchor.
    """

    accession, _, properties = protein
    expected = rd.PROTPARAM_INSTABILITY_INDEX[accession]
    assert properties["instability_index"] == pytest.approx(
        expected, abs=rd.INSTABILITY_TOLERANCE
    ), (
        f"{rd.PROTEIN_NAMES[accession]}: ProtParam gives {expected}, CloneOne "
        f"{properties['instability_index']}"
    )


def test_the_stability_call_agrees_with_protparam(protein):
    """CloneOne's threshold of 40, checked against ProtParam's on real proteins.

    The threshold itself is CloneOne's, and was tested with homopolymers
    chosen by measurement. Serum albumin is the case those cannot supply: at
    40.28 it sits a quarter of a unit above the line, so an off-by-one-side
    reading of "unstable" shows up here and nowhere else in this file.
    """

    accession, _, properties = protein
    expected = rd.PROTPARAM_STABILITY_CLASS[accession]
    interpretation = properties["instability_interpretation"].lower()
    if expected == "stable":
        assert "predicted stable" in interpretation, interpretation
    else:
        assert "potentially unstable" in interpretation, interpretation


def test_the_aliphatic_index_is_the_index_protparam_computes(protein):
    """Ikai's formula recomputed here, and now also read off ProtParam."""

    accession, _, properties = protein
    expected = rd.PROTPARAM_ALIPHATIC_INDEX[accession]
    assert properties["aliphatic_index"] == pytest.approx(expected, abs=rd.ALIPHATIC_TOLERANCE), (
        f"{rd.PROTEIN_NAMES[accession]}: ProtParam gives {expected}"
    )


def test_the_gravy_is_the_gravy_protparam_computes(protein):
    """The second Kyte-Doolittle table in this repository, and now a third
    opinion from outside it. ProtParam prints three decimals."""

    accession, _, properties = protein
    expected = rd.PROTPARAM_GRAVY[accession]
    assert properties["gravy"] == pytest.approx(expected, abs=rd.GRAVY_TOLERANCE), (
        f"{rd.PROTEIN_NAMES[accession]}: ProtParam gives {expected}"
    )


def test_protparam_and_compute_pi_agree_on_the_pi(protein):
    """Corroboration of the vendored pI, not a second check on CloneOne.

    ProtParam reprints the pI, and its four values match the ones taken from
    Compute pI/Mw. One server and one implementation asked twice cannot
    confirm itself -- what this rules out is a transcription error on the way
    into ``EXPASY_PI``, which is the failure a single fetch is exposed to.
    """

    accession, _, _ = protein
    assert rd.PROTPARAM_PI[accession] == rd.EXPASY_PI[accession]


def test_the_second_pka_set_reproduces_its_recorded_pi(protein):
    """The independent implementation, checked against its own vendored values.

    This is the guard on the measurement below: if the bisection or the
    transcribed ``Epk.dat`` values drift, the deltas reported in
    VALIDATION_STATUS.md and the gap matrix would drift with them in silence.
    """

    accession, sequence, _ = protein
    assert rd.emboss_pi(sequence) == pytest.approx(rd.EMBOSS_SET_PI[accession], abs=5e-4)


def test_the_pka_set_moves_the_pi_by_more_than_the_implementations_do(protein):
    """The method-to-method delta, and the point of measuring it.

    CloneOne agrees with ExPASy to 0.005, which is easy to read as the
    precision of the reported pI. It is not: it is the precision of one
    calculation repeated. Swapping Bjellqvist's pKa values for EMBOSS's, with
    the same equation over the same sequence, moves the answer by up to a few
    tenths of a pH unit -- two orders of magnitude more, and in both
    directions. A reported pI is therefore good to a few tenths, whatever the
    decimals suggest, and `protein_analysis.py` says so in its limitations.
    """

    accession, sequence, properties = protein
    delta = rd.emboss_pi(sequence) - properties["theoretical_pi"]
    assert abs(delta) <= rd.PI_METHOD_DELTA_LIMIT, (
        f"{rd.PROTEIN_NAMES[accession]}: the two pKa sets differ by {delta:+.4f}, "
        "further apart than the recorded envelope. That is a finding about the "
        "method, not a failure -- widen the envelope and say so in "
        "VALIDATION_STATUS.md rather than loosening it quietly"
    )
    assert abs(delta) > 10 * rd.PI_TOLERANCE, (
        f"{rd.PROTEIN_NAMES[accession]}: the two pKa sets agree to {delta:+.4f}, "
        "which would mean this test has stopped comparing two different sets"
    )


def test_both_pka_sets_do_not_err_in_the_same_direction():
    """Neither set is uniformly higher, so the spread is not a constant offset.

    If every delta shared a sign, the honest description would be a bias
    between the sets -- correctable, and a different claim from the one the
    documents make.
    """

    deltas = [rd.EMBOSS_SET_PI[accession] - rd.EXPASY_PI[accession] for accession in ACCESSIONS]
    assert any(d > 0 for d in deltas) and any(d < 0 for d in deltas), deltas


def test_every_reference_protein_has_an_expasy_answer():
    """A protein added to the panel must bring its ExPASy values with it.

    Without this, a fifth accession would silently skip both anchors above:
    the fixture would grow, the lookup would raise nothing, and the suite
    would report a pass it had not earned. The same failure was found once
    before, when a newly added UniProt record inherited an attribution
    written for the four already here.
    """

    for table in (
        rd.EXPASY_PI,
        rd.EXPASY_MONOISOTOPIC_DA,
        rd.PROTPARAM_PI,
        rd.PROTPARAM_INSTABILITY_INDEX,
        rd.PROTPARAM_STABILITY_CLASS,
        rd.PROTPARAM_ALIPHATIC_INDEX,
        rd.PROTPARAM_GRAVY,
        rd.EMBOSS_SET_PI,
    ):
        assert set(table) == set(ACCESSIONS)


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
    expected = "".join(f"{element}{counts[element]}" for element in "CHNOS" if counts[element])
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
# circularity that blocks the instability index: the expected value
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
    expected = sum(MONOISOTOPIC_ATOMIC_MASS[element] * count for element, count in counts.items())
    assert properties["molecular_weight_monoisotopic_da"] == pytest.approx(expected, abs=0.01), (
        f"formula {properties['atomic_composition']['formula']} weighs {expected} Da"
    )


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
        f"pI {pi} is outside the curve's sign change ({max(positive)} to {min(negative)})"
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
    assert len(phs) == 1 + round((CHARGE_CURVE_PH_MAX - CHARGE_CURVE_PH_MIN) / CHARGE_CURVE_PH_STEP)
    assert phs == sorted(phs)
    assert len(set(phs)) == len(phs)


def test_the_charge_at_ph_7_is_the_curve_at_ph_7(protein):
    """The convenience scalar is not a second calculation."""

    _, _, properties = protein
    at_seven = next(point for point in properties["net_charge_curve"] if point["ph"] == 7.0)
    assert properties["net_charge_at_ph_7"] == pytest.approx(at_seven["net_charge"], abs=1e-6)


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
        and key
        not in {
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
    assert rows["Abs 0.1% — reduced"] == str(properties["absorbance_0_1_percent_reduced"])
    assert rows["Abs 0.1% — disulfides"] == str(properties["absorbance_0_1_percent_disulfide"])
