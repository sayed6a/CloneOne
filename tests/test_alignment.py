"""Aligning sequences: the pair, the guide tree, and the progressive build."""

import pytest

from cloneone.services.alignment import (
    MAX_LENGTH,
    MAX_SEQUENCES,
    PROTEIN,
    _sum_of_pairs,
    align_sequences,
    alignment_clustal,
    alignment_fasta,
    difference_rows,
    neighbour_joining,
    pairwise,
)

GENE = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGG"
    "TATAAATGGGCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATTAA"
)


def test_a_pair_is_aligned_and_counted():
    changed = GENE[:40] + "C" + GENE[41:]
    alignment = pairwise("wild type", GENE, "clone", changed)
    assert alignment.length == len(GENE)
    assert alignment.mismatches == 1
    assert alignment.gaps == 0
    assert alignment.identity == round(100.0 * (len(GENE) - 1) / len(GENE), 2)


def test_a_substitution_an_insertion_and_a_deletion_are_each_named():
    substitution = pairwise("a", "ACGTACGT", "b", "ACGAACGT")
    assert difference_rows(substitution) == [
        {
            "Change": "substitution",
            "Reference position": 4,
            "Query position": 4,
            "In reference": "T",
            "In query": "A",
        }
    ]
    insertion = pairwise("a", "ACGTACGT", "b", "ACGTTTTACGT")
    [row] = difference_rows(insertion)
    assert row["Change"] == "insertion"
    assert row["In query"] == "TTT"
    deletion = pairwise("a", "ACGTTTTACGT", "b", "ACGTACGT")
    [row] = difference_rows(deletion)
    assert row["Change"] == "deletion"
    assert row["In reference"] == "TTT"


def test_a_shorter_read_is_not_charged_for_its_missing_ends():
    """A gap at an end costs nothing: the read stops, the sequence does not."""

    whole = pairwise("full", GENE, "read", GENE[20:100])
    assert whole.mismatches == 0
    assert whole.identity == 100.0


def test_protein_is_scored_with_blosum62():
    protein = "MSHIQRETSCSRPRLNSNMDADLYG"
    conservative = protein.replace("K", "R")  # none here; a like-for-like change
    alignment = pairwise("p1", protein, "p2", conservative, molecule=PROTEIN)
    assert alignment.identity == 100.0
    swapped = protein.replace("D", "E", 1)  # D→E, a conservative change
    scored = pairwise("p1", protein, "p2", swapped, molecule=PROTEIN)
    assert scored.mismatches == 1
    assert scored.score > 0


def test_the_guide_tree_joins_the_closest_pair_first():
    names = ["a", "b", "c", "d"]
    distances = [
        [0.0, 0.02, 0.40, 0.42],
        [0.02, 0.0, 0.41, 0.43],
        [0.40, 0.41, 0.0, 0.05],
        [0.42, 0.43, 0.05, 0.0],
    ]
    tree = neighbour_joining(names, distances)

    def pairs(node):
        if isinstance(node, int):
            return []
        found = pairs(node[0]) + pairs(node[1])
        if isinstance(node[0], int) and isinstance(node[1], int):
            found.append({node[0], node[1]})
        return found

    assert {0, 1} in pairs(tree)
    assert {2, 3} in pairs(tree)


def test_several_sequences_are_aligned_and_the_conserved_columns_counted():
    one = GENE
    two = GENE[:50] + "A" + GENE[51:]
    three = GENE[:30] + GENE[36:]  # six bases gone
    alignment = align_sequences([("one", one), ("two", two), ("three", three)])
    assert alignment.columns >= len(GENE)
    assert len(alignment.rows) == 3
    assert all(len(row) == alignment.columns for row in alignment.rows)
    # Every row holds its own sequence, gaps apart.
    assert alignment.rows[0].replace("-", "") == one
    assert alignment.identity[0][0] == 100.0
    assert alignment.identity[0][1] == alignment.identity[1][0]
    assert 0 < alignment.conserved <= alignment.columns


def test_refinement_never_leaves_the_alignment_worse():
    records = [
        ("one", GENE),
        ("two", GENE[:50] + "A" + GENE[51:]),
        ("three", GENE[:30] + GENE[36:]),
        ("four", "GGGG" + GENE[4:]),
    ]
    plain = align_sequences(records, refine=False)
    refined = align_sequences(records, refine=True)
    assert _sum_of_pairs(refined.rows, "dna") >= _sum_of_pairs(plain.rows, "dna")


def test_the_alignment_is_written_as_fasta_and_as_clustal():
    alignment = align_sequences([("one", GENE), ("two", GENE[:60])])
    fasta = alignment_fasta(alignment)
    assert fasta.startswith(">one\n")
    assert fasta.count(">") == 2
    clustal = alignment_clustal(alignment)
    assert clustal.startswith("CLUSTAL W (CloneOne progressive alignment)")
    assert "one" in clustal and "two" in clustal
    assert "*" in clustal  # the conservation line


def test_what_the_tool_refuses():
    with pytest.raises(ValueError):
        align_sequences([("only", GENE)])
    with pytest.raises(ValueError):
        align_sequences([("one", GENE), ("empty", "")])
    too_many = [(f"s{index}", GENE) for index in range(MAX_SEQUENCES + 1)]
    with pytest.raises(ValueError):
        align_sequences(too_many)
    with pytest.raises(ValueError):
        align_sequences([("one", GENE), ("long", "A" * (MAX_LENGTH + 1))])
