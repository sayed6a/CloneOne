"""Regressions for the second scientific review pass over the whole codebase.

Two findings: a restriction digest that split a fragment at a cut its own scan had
marked unsupported, and an aliphatic index derived from display-rounded percentages.
"""
from collections import Counter
from itertools import pairwise

import pytest
from Bio.Restriction import BamHI, BsaI, EcoRI
from Bio.Seq import Seq

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.services.protein_analysis import STANDARD_AMINO_ACIDS, calculate_protein_properties
from cloneone.services.restriction_mapping import digest_sequence, scan_restriction_sites


def reference_fragment_lengths(sequence, enzymes, circular):
    """Fragment lengths implied directly by Biopython's own cut positions."""
    n = len(sequence)
    cuts = set()
    for enzyme in enzymes:
        cuts.update(int(c) - 1 for c in enzyme.search(Seq(sequence), linear=not circular))
    if not circular:
        bounds = sorted({0, n, *(c for c in cuts if 0 < c < n)})
        return sorted(b - a for a, b in pairwise(bounds) if b > a)
    if not cuts:
        return [n]
    ordered = sorted(c % n for c in cuts)
    return sorted((ordered[(i + 1) % len(ordered)] - ordered[i]) % n or n
                  for i in range(len(ordered)))


# --- Digest must not cut where cleavage is unsupported ------------------------------

def test_site_rows_flag_cleavage_support_explicitly():
    # BsaI cuts downstream of its site; with only two bases to the right, the
    # bottom-strand boundary falls outside this molecule.
    sequence = "AAAA" + "GGTCTC" + "AA"
    document = SequenceDocument("edge", sequence, MoleculeType.DNA, topology="linear")
    scan = scan_restriction_sites(document, ["BsaI"], topology="linear")
    rows = scan.results["site_rows"]
    assert len(rows) == 1
    assert rows[0]["cleavage_supported"] is False
    assert rows[0]["cut_bottom_0b"] > len(sequence)
    # The enzyme-level row already reported no usable cut.
    assert scan.results["enzyme_rows"][0]["cut_boundaries_0b"] == []


def test_unsupported_end_proximal_site_does_not_split_a_fragment():
    sequence = "AAAA" + "GGTCTC" + "AA"
    document = SequenceDocument("edge", sequence, MoleculeType.DNA, topology="linear")
    digest = digest_sequence(document, ["BsaI"], topology="linear")
    assert digest.results["fragment_count"] == 1
    assert [f["sequence"] for f in digest.results["fragments"]] == [sequence]
    assert digest.results["cuts"] == []
    assert reference_fragment_lengths(sequence, [BsaI], circular=False) == [len(sequence)]


def test_supported_site_still_cuts():
    sequence = "AAAA" + "GGTCTC" + "A" * 20
    document = SequenceDocument("inner", sequence, MoleculeType.DNA, topology="linear")
    digest = digest_sequence(document, ["BsaI"], topology="linear")
    assert digest.results["fragment_count"] == 2
    assert sorted(f["length"] for f in digest.results["fragments"]) == \
        reference_fragment_lengths(sequence, [BsaI], circular=False)


@pytest.mark.parametrize("names,enzymes", [
    (["EcoRI"], [EcoRI]),
    (["BsaI"], [BsaI]),
    (["EcoRI", "BamHI"], [EcoRI, BamHI]),
    (["EcoRI", "BsaI"], [EcoRI, BsaI]),
])
@pytest.mark.parametrize("topology", ["linear", "circular"])
def test_digest_fragment_lengths_match_biopython_cut_positions(names, enzymes, topology):
    sequence = ("GGTCTC" + "ACGTTGCA" * 6 + "GAATTC" + "TTACGCAT" * 5
                + "GGATCC" + "GTCA" * 7 + "GGTCTC" + "AC")
    document = SequenceDocument("mixed", sequence, MoleculeType.DNA, topology=topology)
    digest = digest_sequence(document, names, topology=topology)
    lengths = sorted(f["length"] for f in digest.results["fragments"])
    assert lengths == reference_fragment_lengths(sequence, enzymes, topology == "circular")
    # Fragments must still account for every base exactly once.
    assert sum(lengths) == len(sequence)


def test_digest_conserves_and_reconstructs_the_sequence():
    sequence = "ACGT" * 30 + "GAATTC" + "TGCA" * 30
    for topology in ("linear", "circular"):
        document = SequenceDocument("c", sequence, MoleculeType.DNA, topology=topology)
        digest = digest_sequence(document, ["EcoRI"], topology=topology)
        assert digest.results["length_conserved"] is True
        assert digest.results["reconstructed_exactly"] is True


# --- Aliphatic index precision -------------------------------------------------------

@pytest.mark.parametrize("sequence", [
    "VRRTWHGTSYGE",
    "SEACVYTWSFHG",
    "MAVILGGAVILK",
    "ACDEFGHIKLMNPQRSTVWY",
])
def test_aliphatic_index_uses_exact_mole_percentages(sequence):
    properties = calculate_protein_properties(sequence)
    counts = Counter(sequence)
    percent = {a: 100 * counts[a] / len(sequence) for a in STANDARD_AMINO_ACIDS}
    expected = percent["A"] + 2.9 * percent["V"] + 3.9 * (percent["I"] + percent["L"])
    # The reported value keeps six decimals; before the fix it was derived from
    # percentages rounded to four, which moved the fourth decimal.
    assert properties["aliphatic_index"] == pytest.approx(round(expected, 6), abs=1e-9)
    assert properties["aliphatic_index"] == pytest.approx(expected, abs=1e-6)


def test_composition_percentages_remain_display_rounded():
    # The composition table keeps its four-decimal display rounding; only the
    # derived index changed.
    properties = calculate_protein_properties("ACDEFGHIKLMNPQRSTVWY")
    percents = [row["percent"] for row in properties["amino_acid_composition"]]
    assert all(round(value, 4) == value for value in percents)
    assert sum(percents) == pytest.approx(100.0, abs=1e-6)
