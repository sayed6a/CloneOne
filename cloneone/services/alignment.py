"""Aligning sequences: two of them, or several, with CloneOne's own code.

Two sequences are aligned by Needleman and Wunsch's method with Gotoh's
affine gaps (Needleman & Wunsch, *J Mol Biol* 48:443–453, 1970; Gotoh,
*J Mol Biol* 162:705–708, 1982), through Biopython's ``PairwiseAligner``.

Several sequences are aligned progressively, which is what every standard
program does and what CloneOne does here rather than asking for one to be
installed:

1. every pair is aligned and scored, giving a distance;
2. a guide tree is built from those distances by neighbour-joining
   (Saitou & Nei, *Mol Biol Evol* 4:406–425, 1987);
3. the tree is walked from the closest pair outwards, aligning profile to
   profile with the same affine gaps (Feng & Doolittle, *J Mol Evol*
   25:351–360, 1987; Thompson et al., CLUSTAL W, *Nucleic Acids Res*
   22:4673–4680, 1994);
4. each sequence is then taken out and realigned to the rest, and the
   change is kept only where the sum-of-pairs score improves — the
   refinement MUSCLE is built on (Edgar, *Nucleic Acids Res* 32:1792–1797,
   2004).

What that gives up is stated in the result: a progressive alignment is a
heuristic. A column placed early is not revisited except by the refinement
pass, so an alignment of distant sequences is a hypothesis, not an answer.
Protein is scored with BLOSUM62 (Henikoff & Henikoff, *PNAS* 89:10915,
1992); DNA with a match/mismatch score.
"""

from __future__ import annotations

import io
import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance

DNA = "dna"
PROTEIN = "protein"

# EMBOSS needle's defaults for DNA, and BLAST's for protein.
SCORES = {
    DNA: {"match": 5.0, "mismatch": -4.0, "open": -10.0, "extend": -0.5},
    PROTEIN: {"open": -11.0, "extend": -1.0},
}
DNA_ALPHABET = "ACGTN"
PROTEIN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
GAP = "-"

# A profile alignment is quadratic in the lengths and runs here, not in C.
MAX_SEQUENCES = 20
MAX_LENGTH = 10_000
MAX_CELLS = 6_000_000


@dataclass(frozen=True)
class PairAlignment:
    name_a: str
    name_b: str
    aligned_a: str
    aligned_b: str
    score: float
    identity: float
    matches: int
    mismatches: int
    gaps: int
    length: int

    @property
    def columns(self) -> int:
        return len(self.aligned_a)


@dataclass(frozen=True)
class MultipleAlignment:
    names: list[str]
    rows: list[str]
    molecule: str
    identity: list[list[float]]
    consensus: str
    conserved: int
    guide_order: list[str]
    refined: int = 0
    notes: list[str] = field(default_factory=list)

    @property
    def columns(self) -> int:
        return len(self.rows[0]) if self.rows else 0


def _clean(sequence: str, molecule: str) -> str:
    text = "".join(str(sequence or "").split()).upper()
    if molecule == DNA:
        return text.replace("U", "T")
    return text


def _alphabet(molecule: str) -> str:
    return DNA_ALPHABET if molecule == DNA else PROTEIN_ALPHABET


def _aligner(molecule: str) -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    scores = SCORES[molecule]
    aligner.open_gap_score = scores["open"]
    aligner.extend_gap_score = scores["extend"]
    # A gap at an end costs nothing: a shorter read is not a deletion.
    # Biopython renamed these; the old names still work and warn.
    for attribute in ("end_insertion_score", "end_deletion_score"):
        try:
            setattr(aligner, attribute, 0.0)
        except (AttributeError, ValueError):  # pragma: no cover - older Biopython
            setattr(
                aligner,
                "target_end_gap_score"
                if attribute == "end_insertion_score"
                else "query_end_gap_score",
                0.0,
            )
    if molecule == DNA:
        aligner.match_score = scores["match"]
        aligner.mismatch_score = scores["mismatch"]
    else:
        aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    return aligner


def pairwise(
    name_a: str, sequence_a: str, name_b: str, sequence_b: str, *, molecule: str = DNA
) -> PairAlignment:
    """Align two sequences end to end and report how alike they are."""

    first = _clean(sequence_a, molecule)
    second = _clean(sequence_b, molecule)
    if not first or not second:
        raise ValueError("Both sequences must hold residues to be aligned.")
    alignment = _aligner(molecule).align(first, second)[0]
    top, bottom = str(alignment[0]), str(alignment[1])
    matches = sum(1 for x, y in zip(top, bottom, strict=True) if x == y and x != GAP)
    mismatches = sum(1 for x, y in zip(top, bottom, strict=True) if x != y and GAP not in (x, y))
    gaps = sum(1 for x, y in zip(top, bottom, strict=True) if GAP in (x, y))
    compared = matches + mismatches
    return PairAlignment(
        name_a=name_a,
        name_b=name_b,
        aligned_a=top,
        aligned_b=bottom,
        score=float(alignment.score),
        identity=round(100.0 * matches / compared, 2) if compared else 0.0,
        matches=matches,
        mismatches=mismatches,
        gaps=gaps,
        length=len(top),
    )


def difference_rows(alignment: PairAlignment) -> list[dict]:
    """Every place the two differ, in the first sequence's own numbering."""

    rows: list[dict] = []
    position_a = position_b = 0
    run: dict | None = None
    for top, bottom in zip(alignment.aligned_a, alignment.aligned_b, strict=True):
        if top != GAP:
            position_a += 1
        if bottom != GAP:
            position_b += 1
        if top == bottom:
            run = None
            continue
        kind = (
            "substitution"
            if GAP not in (top, bottom)
            else ("insertion" if top == GAP else "deletion")
        )
        # Neighbouring gaps are one event, not one per base.
        if run is not None and run["Change"] == kind and kind != "substitution":
            run["In reference"] += "" if top == GAP else top
            run["In query"] += "" if bottom == GAP else bottom
            continue
        run = {
            "Change": kind,
            "Reference position": position_a,
            "Query position": position_b,
            "In reference": "" if top == GAP else top,
            "In query": "" if bottom == GAP else bottom,
        }
        rows.append(run)
        if kind == "substitution":
            run = None
    return rows


# -- several sequences ------------------------------------------------------


def _score_matrix(molecule: str) -> tuple[np.ndarray, str]:
    letters = _alphabet(molecule)
    size = len(letters)
    matrix = np.zeros((size, size), dtype=float)
    if molecule == DNA:
        scores = SCORES[DNA]
        for i in range(size):
            for j in range(size):
                matrix[i, j] = scores["match"] if i == j else scores["mismatch"]
        unknown = letters.index("N")
        matrix[unknown, :] = 0.0
        matrix[:, unknown] = 0.0
    else:
        blosum = substitution_matrices.load("BLOSUM62")
        for i, x in enumerate(letters):
            for j, y in enumerate(letters):
                try:
                    matrix[i, j] = float(blosum[x, y])
                except KeyError:
                    matrix[i, j] = 0.0
    return matrix, letters


def _profile(rows: Sequence[str], letters: str) -> np.ndarray:
    """Columns × residues: what share of each column is each residue."""

    index = {letter: position for position, letter in enumerate(letters)}
    columns = len(rows[0])
    profile = np.zeros((columns, len(letters)), dtype=float)
    for row in rows:
        for column, residue in enumerate(row):
            position = index.get(residue)
            if position is not None:
                profile[column, position] += 1.0
    total = len(rows)
    return profile / total if total else profile


def _align_profiles(left: list[str], right: list[str], molecule: str) -> tuple[list[str], float]:
    """Gotoh's affine-gap alignment of one profile against another."""

    matrix, letters = _score_matrix(molecule)
    scores = SCORES[molecule]
    open_gap, extend_gap = scores["open"], scores["extend"]
    first = _profile(left, letters)
    second = _profile(right, letters)
    rows, columns = len(first), len(second)
    if rows * columns > MAX_CELLS:
        raise ValueError(
            "These sequences are too long to align together here: "
            f"{rows:,} × {columns:,} positions is beyond what this tool will attempt."
        )
    # Every column pair's score at once; the rest is the recurrence.
    pair_scores = first @ matrix @ second.T
    # The recurrence runs on plain lists: every cell is a few additions, and
    # reaching into a numpy array for each of them costs more than it saves.
    negative = float("-inf")
    scores_rows = pair_scores.tolist()
    previous = [0.0] + [open_gap + extend_gap * (column - 1) for column in range(1, columns + 1)]
    above_previous = [negative] * (columns + 1)
    trace = [bytearray(columns + 1) for _ in range(rows + 1)]
    for column in range(1, columns + 1):
        trace[0][column] = 1  # from the left
    final = previous
    for row in range(1, rows + 1):
        current = [open_gap + extend_gap * (row - 1)] + [negative] * columns
        left_row = [negative] * (columns + 1)
        above_row = [negative] * (columns + 1)
        scores_row = scores_rows[row - 1]
        trace_row = trace[row]
        trace_row[0] = 2  # from above
        for column in range(1, columns + 1):
            take = previous[column - 1] + scores_row[column - 1]
            which = 0
            gap_left = current[column - 1] + open_gap
            extended = left_row[column - 1] + extend_gap
            if extended > gap_left:  # noqa: PLR1730 - max() per cell costs more here
                gap_left = extended
            left_row[column] = gap_left
            gap_above = previous[column] + open_gap
            extended = above_previous[column] + extend_gap
            if extended > gap_above:  # noqa: PLR1730 - a call per cell is the hot loop
                gap_above = extended
            above_row[column] = gap_above
            if gap_left > take:
                take, which = gap_left, 1
            if gap_above > take:
                take, which = gap_above, 2
            current[column] = take
            trace_row[column] = which
        previous = current
        above_previous = above_row
        final = current
    # Walk the trace back and insert the gaps each step asks for.
    row, column = rows, columns
    merged_left = [[] for _ in left]
    merged_right = [[] for _ in right]
    while row > 0 or column > 0:
        step = trace[row][column] if (row and column) else (1 if row == 0 else 2)
        if step == 0:
            for index, sequence in enumerate(left):
                merged_left[index].append(sequence[row - 1])
            for index, sequence in enumerate(right):
                merged_right[index].append(sequence[column - 1])
            row -= 1
            column -= 1
        elif step == 1:
            for index in range(len(left)):
                merged_left[index].append(GAP)
            for index, sequence in enumerate(right):
                merged_right[index].append(sequence[column - 1])
            column -= 1
        else:
            for index, sequence in enumerate(left):
                merged_left[index].append(sequence[row - 1])
            for index in range(len(right)):
                merged_right[index].append(GAP)
            row -= 1
    rows_out = ["".join(reversed(row_out)) for row_out in merged_left + merged_right]
    return rows_out, float(final[columns])


def distance_matrix(records: Sequence[tuple[str, str]], molecule: str) -> list[list[float]]:
    """One minus the identity of every pair, as a distance."""

    size = len(records)
    distances = [[0.0] * size for _ in range(size)]
    for i in range(size):
        for j in range(i + 1, size):
            alignment = pairwise(
                records[i][0], records[i][1], records[j][0], records[j][1], molecule=molecule
            )
            distance = round(1.0 - alignment.identity / 100.0, 6)
            distances[i][j] = distances[j][i] = distance
    return distances


def neighbour_joining(names: Sequence[str], distances: list[list[float]]):
    """A guide tree as nested pairs of indices (Saitou & Nei 1987)."""

    active = {index: index for index in range(len(names))}
    nodes: dict[int, object] = {index: index for index in range(len(names))}
    matrix = {(i, j): distances[i][j] for i in active for j in active if i != j}
    next_node = len(names)
    while len(active) > 2:
        members = sorted(active)
        # fsum, because sum() rounds differently before Python 3.12 and a tie
        # between pairs would then give another tree for the same sequences.
        totals = {i: math.fsum(matrix[(i, j)] for j in members if j != i) for i in members}
        count = len(members)
        best_pair, best_value = None, None
        for position, i in enumerate(members):
            for j in members[position + 1 :]:
                value = (count - 2) * matrix[(i, j)] - totals[i] - totals[j]
                if best_value is None or value < best_value:
                    best_pair, best_value = (i, j), value
        i, j = best_pair
        nodes[next_node] = (nodes[i], nodes[j])
        for k in members:
            if k in (i, j):
                continue
            joined = 0.5 * (matrix[(i, k)] + matrix[(j, k)] - matrix[(i, j)])
            matrix[(next_node, k)] = matrix[(k, next_node)] = max(0.0, joined)
        del active[i], active[j]
        active[next_node] = next_node
        next_node += 1
    remaining = sorted(active)
    if len(remaining) == 2:
        return (nodes[remaining[0]], nodes[remaining[1]])
    return nodes[remaining[0]]


def _leaves(tree) -> list[int]:
    if isinstance(tree, int):
        return [tree]
    return _leaves(tree[0]) + _leaves(tree[1])


def _sum_of_pairs(rows: Sequence[str], molecule: str) -> float:
    matrix, letters = _score_matrix(molecule)
    index = {letter: position for position, letter in enumerate(letters)}
    scores = SCORES[molecule]
    total = 0.0
    for column in zip(*rows, strict=True):
        residues = [residue for residue in column]
        for i in range(len(residues)):
            for j in range(i + 1, len(residues)):
                x, y = residues[i], residues[j]
                if x == GAP and y == GAP:
                    continue
                if x == GAP or y == GAP:
                    total += scores["extend"]
                    continue
                xi, yi = index.get(x), index.get(y)
                if xi is not None and yi is not None:
                    total += matrix[xi, yi]
    return total


def align_sequences(
    records: Sequence[tuple[str, str]], *, molecule: str = DNA, refine: bool = True
) -> MultipleAlignment:
    """Align several sequences progressively, then refine once through."""

    cleaned = [(str(name), _clean(sequence, molecule)) for name, sequence in records]
    if len(cleaned) < 2:
        raise ValueError("Two sequences at least are needed for an alignment.")
    if len(cleaned) > MAX_SEQUENCES:
        raise ValueError(f"This tool aligns up to {MAX_SEQUENCES} sequences at once.")
    for name, sequence in cleaned:
        if not sequence:
            raise ValueError(f"{name} holds no residues.")
        if len(sequence) > MAX_LENGTH:
            raise ValueError(
                f"{name} is {len(sequence):,} residues: longer than the {MAX_LENGTH:,} "
                "this tool aligns."
            )
    if len(cleaned) == 2:
        pair = pairwise(
            cleaned[0][0], cleaned[0][1], cleaned[1][0], cleaned[1][1], molecule=molecule
        )
        rows = [pair.aligned_a, pair.aligned_b]
        names = [cleaned[0][0], cleaned[1][0]]
        return _finish(names, rows, molecule, names, 0, [])

    distances = distance_matrix(cleaned, molecule)
    tree = neighbour_joining([name for name, _ in cleaned], distances)

    def build(node) -> tuple[list[int], list[str]]:
        if isinstance(node, int):
            return [node], [cleaned[node][1]]
        left_index, left_rows = build(node[0])
        right_index, right_rows = build(node[1])
        merged, _score = _align_profiles(left_rows, right_rows, molecule)
        return left_index + right_index, merged

    order, rows = build(tree)
    refined = 0
    if refine and len(rows) > 2:
        rows, order, refined = _refine(rows, order, molecule)
    # The rows come back in the order they were given, whatever order the
    # tree put them in: the first sequence chosen is the one to read first.
    ordered = sorted(zip(order, rows, strict=True))
    rows = [row for _index, row in ordered]
    names = [cleaned[index][0] for index, _row in ordered]
    guide = [cleaned[index][0] for index in _leaves(tree)]
    return _finish(names, rows, molecule, guide, refined, [])


def _refine(rows: list[str], order: list[int], molecule: str) -> tuple[list[str], list[int], int]:
    """Take each sequence out, realign it, and keep the better arrangement."""

    best_rows, best_order = list(rows), list(order)
    best_score = _sum_of_pairs(best_rows, molecule)
    changed = 0
    for position in range(len(rows)):
        kept = [row for index, row in enumerate(best_rows) if index != position]
        kept_order = [item for index, item in enumerate(best_order) if index != position]
        taken = best_rows[position].replace(GAP, "")
        trimmed = _drop_empty_columns(kept)
        candidate, _score = _align_profiles(trimmed, [taken], molecule)
        value = _sum_of_pairs(candidate, molecule)
        if value > best_score + 1e-9:
            best_rows = candidate
            best_order = kept_order + [best_order[position]]
            best_score = value
            changed += 1
    return best_rows, best_order, changed


def _drop_empty_columns(rows: list[str]) -> list[str]:
    keep = [index for index, column in enumerate(zip(*rows, strict=True)) if set(column) != {GAP}]
    return ["".join(row[index] for index in keep) for row in rows]


def _finish(
    names: list[str],
    rows: list[str],
    molecule: str,
    guide: list[str],
    refined: int,
    notes: list[str],
) -> MultipleAlignment:
    identity = [[0.0] * len(rows) for _ in rows]
    for i in range(len(rows)):
        identity[i][i] = 100.0
        for j in range(i + 1, len(rows)):
            compared = matched = 0
            for x, y in zip(rows[i], rows[j], strict=True):
                if GAP in (x, y):
                    continue
                compared += 1
                matched += x == y
            value = round(100.0 * matched / compared, 2) if compared else 0.0
            identity[i][j] = identity[j][i] = value
    consensus = []
    conserved = 0
    for column in zip(*rows, strict=True):
        residues = [residue for residue in column if residue != GAP]
        if not residues:
            consensus.append(GAP)
            continue
        most = max(set(residues), key=residues.count)
        if len(set(column)) == 1 and column[0] != GAP:
            conserved += 1
            consensus.append(most)
        else:
            consensus.append(most.lower())
    return MultipleAlignment(
        names=names,
        rows=rows,
        molecule=molecule,
        identity=identity,
        consensus="".join(consensus),
        conserved=conserved,
        guide_order=guide,
        refined=refined,
        notes=notes,
    )


# -- writing it out ---------------------------------------------------------


def alignment_fasta(alignment: MultipleAlignment, *, width: int = 60) -> str:
    out = io.StringIO()
    for name, row in zip(alignment.names, alignment.rows, strict=True):
        out.write(f">{name}\n")
        for start in range(0, len(row), width):
            out.write(row[start : start + width] + "\n")
    return out.getvalue()


def alignment_clustal(alignment: MultipleAlignment, *, width: int = 60) -> str:
    """CLUSTAL-format blocks, with the conservation line underneath."""

    out = io.StringIO()
    out.write("CLUSTAL W (CloneOne progressive alignment)\n\n")
    label = max((len(name) for name in alignment.names), default=0) + 2
    for start in range(0, alignment.columns, width):
        for name, row in zip(alignment.names, alignment.rows, strict=True):
            out.write(f"{name:<{label}}{row[start : start + width]}\n")
        marks = []
        for column in zip(*alignment.rows, strict=True):
            marks.append("*" if len(set(column)) == 1 and column[0] != GAP else " ")
        out.write(" " * label + "".join(marks[start : start + width]) + "\n\n")
    return out.getvalue()


def identity_rows(alignment: MultipleAlignment) -> list[dict]:
    """The identity of every pair, as a table."""

    rows = []
    for i, name in enumerate(alignment.names):
        row = {"Sequence": name}
        for j, other in enumerate(alignment.names):
            row[other] = alignment.identity[i][j]
        rows.append(row)
    return rows


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Two sequences were aligned optimally under the stated scores "
                "and affine gap penalties."
            ),
            method="Needleman-Wunsch global alignment with Gotoh affine gaps",
            source_id="needleman_wunsch_1970",
            limitations=(
                "Optimal means optimal for this scoring scheme. A different "
                "matrix or gap penalty can give a different best alignment."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "Several sequences were aligned progressively along a "
                "neighbour-joining guide tree, then refined."
            ),
            method=(
                "Pairwise distances, a neighbour-joining guide tree, "
                "profile-to-profile alignment, then leave-one-out refinement "
                "kept only where the sum-of-pairs score improves"
            ),
            source_id="feng_doolittle_1987",
            limitations=(
                "A progressive alignment is a heuristic, not an optimum. A "
                "column placed early is revisited only by the refinement pass, "
                "so an alignment of distant sequences is a hypothesis."
            ),
        ),
    ),
    source_ids=(
        "needleman_wunsch_1970",
        "gotoh_1982",
        "saitou_nei_1987",
        "feng_doolittle_1987",
        "clustalw_1994",
        "muscle_2004",
        "blosum62_1992",
    ),
)
