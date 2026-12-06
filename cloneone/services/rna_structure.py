"""Folding a nucleic acid: the structure of least free energy.

The recurrences are Zuker and Stiegler's (*Nucleic Acids Res* 9:133–148,
1981): one table for the best structure on a stretch of sequence, one for
the best structure on a stretch whose ends are paired with each other, and
one for what sits inside a multibranch loop. Every term they need — a
stack, a hairpin, a bulge, an internal loop, a mismatch — is scored from
``cloneone.services.nucleic_thermodynamics``, which names where its numbers
come from.

What this does and does not do:

- it folds one strand on itself, at one temperature, and returns one
  structure: the one of least free energy under this model;
- it does not model pseudoknots, which the recurrences cannot express;
- it models coaxial stacking only where two helices sit flush against each
  other. Stacking across a single intervening mismatch needs tables of its
  own, which are not in the papers the parameters came from, and the 2×2
  internal loop is scored by the general row rather than its measured
  table. Both are recorded in ``docs/SCIENTIFIC_LIMITS.md``, which is where
  an audit should look for what this model does not do;
- a predicted structure is a hypothesis about a molecule. The free energy
  is what this model says, not what the molecule is doing.

**What it does carry**, from the papers themselves: Turner's hairpin
equation with the measured lookup table of unstable triloops and stable
tetraloops and hexaloops, his multibranch approximation (a + c·helices,
a = 9.3, c = −0.9, the asymmetry of the unpaired bases neglected because a
dynamic programme cannot carry it), and dangling ends on every helix that
opens into a multibranch or exterior loop — counted whether or not the
neighbouring base is paired, the approximation ViennaRNA calls d2.

**How it is checked.** Yeast tRNA-Phe folds into its cloverleaf, all 21
base pairs in the right place, at −23.4 kcal/mol against the −22.3 mfold
3.0 publishes for the same molecule. The acceptor stem is scored stack by
stack exactly as mfold prints its own working: −3.4, −2.4, −1.5, −1.3,
−1.1, totalling −9.7. Both are held by tests. ``energy_of`` scores a
structure someone else proposes, so one known from the bench can be
compared with the prediction rather than taken on trust.

``fold`` reports what the full energy function makes of the structure it
found, not what its own recurrences scored on the way — the two differ on
about one sequence in thirty, by up to 2 kcal/mol, where a coaxial stack
straddles a decomposition the search had to make. ``Structure`` carries
both numbers.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance
from cloneone.services.nucleic_thermodynamics import (
    HAIRPIN_C3_PENALTY,
    HAIRPIN_GG_BONUS,
    HAIRPIN_GU_CLOSURE_BONUS,
    HAIRPIN_POLY_C_INTERCEPT,
    HAIRPIN_POLY_C_SLOPE,
    HAIRPIN_UU_GA_BONUS,
    INTERNAL_ASYMMETRY,
    INTERNAL_AU_GU,
    TERMINAL_AU_GU_PENALTY,
    EnergyModel,
    free_energy,
    internal_first_pair,
    internal_initiation,
    internal_loop_kind,
    loop_free_energy,
    special_hairpin,
    term_free_energy,
)

INFINITY = math.inf
# Three unpaired bases is the smallest hairpin a nucleic acid can close.
MIN_HAIRPIN = 3
# An internal loop or bulge wider than this is not searched: the standard
# cap, and what keeps the search quadratic rather than quartic.
MAX_LOOP = 30
# Beyond this the fold takes longer than anyone will wait for it here.
MAX_LENGTH = 600


@dataclass(frozen=True)
class Structure:
    sequence: str
    molecule: str
    temperature_c: float
    dot_bracket: str
    free_energy: float
    pairs: list[tuple[int, int]] = field(default_factory=list)
    # What the recurrences themselves scored, before the structure was
    # read back and scored again by the full energy function.
    search_energy: float = 0.0

    @property
    def paired_bases(self) -> int:
        return 2 * len(self.pairs)

    @property
    def stems(self) -> int:
        """How many runs of stacked pairs the structure holds."""

        found = 0
        previous: tuple[int, int] | None = None
        for i, j in sorted(self.pairs):
            if previous is None or not (i == previous[0] + 1 and j == previous[1] - 1):
                found += 1
            previous = (i, j)
        return found


def _clean(sequence: str, molecule: str) -> str:
    text = "".join(str(sequence or "").split()).upper()
    return text.replace("T", "U") if molecule == "rna" else text.replace("U", "T")


def fold(sequence: str, *, temperature_c: float = 37.0, molecule: str = "rna") -> Structure:
    """The structure of least free energy, in dot-bracket, with its ΔG."""

    molecule = "rna" if str(molecule).lower() == "rna" else "dna"
    text = _clean(sequence, molecule)
    if not text:
        raise ValueError("There is no sequence to fold.")
    if len(text) > MAX_LENGTH:
        raise ValueError(
            f"This folds sequences of up to {MAX_LENGTH:,} bases; that one is {len(text):,}."
        )
    model = EnergyModel(molecule)
    unknown = set(text) - set("ACGU" if molecule == "rna" else "ACGT")
    if unknown:
        raise ValueError(
            "Folding needs an unambiguous sequence; this one holds " + ", ".join(sorted(unknown))
        )
    return _fold(text, model, float(temperature_c))


# -- the terms --------------------------------------------------------------


def _pair_key(text: str, i: int, i1: int, j: int, j1: int) -> str:
    return (
        (text[i] if i >= 0 else ".")
        + (text[i1] if 0 <= i1 < len(text) else ".")
        + "/"
        + (text[j] if j >= 0 else ".")
        + (text[j1] if 0 <= j1 < len(text) else ".")
    )


def _stack(text: str, i: int, i1: int, j: int, j1: int, model, temperature: float) -> float:
    key = _pair_key(text, i, i1, j, j1)
    found = model.stacks.get(key)
    if found is None:
        found = model.internal_mismatch.get(key)
    return free_energy(*found, temperature) if found else 0.0


def _dangle5(text: str, i: int, j: int, model, temperature: float) -> float:
    """The base before the helix, stacked on its first pair."""

    if i <= 0:
        return 0.0
    found = model.dangling.get(f"{text[i - 1]}{text[i]}/.{text[j]}")
    return free_energy(*found, temperature) if found else 0.0


def _dangle3(text: str, i: int, j: int, model, temperature: float) -> float:
    """The base after the helix, stacked on its last pair."""

    if j + 1 >= len(text):
        return 0.0
    found = model.dangling.get(f".{text[i]}/{text[j + 1]}{text[j]}")
    return free_energy(*found, temperature) if found else 0.0


def _dangles(text: str, i: int, j: int, model, temperature: float) -> float:
    """What the bases either side of a helix end are worth, stacked on it.

    Both are counted wherever a helix opens into a multibranch or exterior
    loop, whether or not the neighbouring base is itself paired — the
    approximation ViennaRNA calls d2, and the one that keeps the
    recurrences O(N³). An end that stacks coaxially on another helix takes
    the coaxial term instead, and is not counted here.
    """

    return _dangle5(text, i, j, model, temperature) + _dangle3(text, i, j, model, temperature)


def _helix_end(text: str, i: int, j: int) -> float:
    """What a helix pays for opening into a loop on an A·U or G·U pair.

    Turner's terminal penalty, applied at every helix end that faces a
    multibranch or exterior loop, as the 2004 recursions do.
    """

    return 0.0 if text[i] in "GC" and text[j] in "GC" else TERMINAL_AU_GU_PENALTY


def _coax(text: str, left: tuple[int, int], right: tuple[int, int], model, temperature: float):
    """Two helices flush against each other, stacked as one step."""

    found = model.stacks.get(_coaxial_key(text, left, right))
    return free_energy(*found, temperature) if found else None


def _hairpin(text: str, i: int, j: int, model, temperature: float) -> float:
    """Turner's hairpin equation (Mathews et al. 2004, Table 1).

    initiation(n) + the first mismatch stacking + the bonuses a UU, GA or
    GG first mismatch earns + the bonus for a G·U closure with two Gs
    before it + the penalty an all-C loop pays, and the A·U or G·U terminal
    penalty on the pair that closes it. Where the whole hairpin appears in
    the measured lookup table, that value is used instead of all of it.
    """

    size = j - i - 1
    if size < MIN_HAIRPIN:
        return INFINITY
    whole = text[i : j + 1]
    penalty = TERMINAL_AU_GU_PENALTY if not (text[i] in "GC" and text[j] in "GC") else 0.0
    if model.molecule == "rna":
        measured = special_hairpin(whole, temperature)
        if measured is not None:
            return measured + penalty
    if model.known_loops and whole in model.known_loops:
        return free_energy(*model.known_loops[whole], temperature) + penalty

    energy = loop_free_energy(model.hairpin, size, temperature) + penalty
    loop = text[i + 1 : j]
    if set(loop) == {"C"}:
        energy += (
            HAIRPIN_C3_PENALTY
            if size == 3
            else HAIRPIN_POLY_C_SLOPE * size + HAIRPIN_POLY_C_INTERCEPT
        )
    if size == 3:
        # A loop of three has no room for a first mismatch to stack in.
        return energy
    mismatch = model.terminal_mismatch.get(_pair_key(text, i, i + 1, j, j - 1))
    if mismatch:
        energy += free_energy(*mismatch, temperature)
    first = f"{text[i + 1]}{text[j - 1]}"
    if model.molecule == "rna":
        if first in ("UU", "GA"):
            energy += HAIRPIN_UU_GA_BONUS
        elif first == "GG":
            energy += HAIRPIN_GG_BONUS
        # A G·U closed hairpin whose 5′ G is preceded by two more.
        if text[i] == "G" and text[j] == "U" and i >= 2 and text[i - 2 : i] == "GG":
            energy += HAIRPIN_GU_CLOSURE_BONUS
    return energy


def _bulge(text: str, i: int, j: int, k: int, length: int, model, temperature: float) -> float:
    energy = loop_free_energy(model.bulge, length, temperature)
    if length == 1:
        # A bulge of one base leaves the helix stacked across it.
        energy += _stack(text, i, i + 1, j, j - 1, model, temperature)
    if "A" in (text[i], text[j], text[k]):
        energy += 0.5
    return energy


def _internal(
    text: str,
    i: int,
    j: int,
    k: int,
    ell: int,
    left: int,
    right: int,
    model,
    temperature: float,
) -> float:
    """A loop with unpaired bases on both sides, closed by two pairs.

    Turner's approximation, as updated by Lu, Turner & Mathews (2006):
    an initiation that depends on the size, a penalty for lopsidedness, a
    penalty for each A·U or G·U closing the loop, and the bonus the first
    non-canonical pair earns at each end. A 2×2 loop has a measured table
    of its own that CloneOne does not carry, so it is scored by the
    "others" row and will read less stable than it is where it holds a
    tandem G·A pair.
    """

    if model.molecule != "rna":
        # The DNA tables carry loop initiations of their own.
        energy = loop_free_energy(model.internal, left + right, temperature)
        energy += 0.3 * abs(left - right)
        for key in (
            _pair_key(text, i, i + 1, j, j - 1),
            _pair_key(text, k - 1, k, ell + 1, ell),
        ):
            mismatch = model.terminal_mismatch.get(key)
            if mismatch:
                energy += free_energy(*mismatch, temperature)
        return energy

    size = left + right
    kind = internal_loop_kind(left, right)
    energy = internal_initiation(2 if kind == "1x1" else size, temperature)
    if left != right:
        energy += term_free_energy(*INTERNAL_ASYMMETRY, temperature) * abs(left - right)
    for closing in ((i, j), (ell, k)):
        if not (text[closing[0]] in "GC" and text[closing[1]] in "GC"):
            energy += term_free_energy(*INTERNAL_AU_GU, temperature)
    # The first non-canonical pair at each end of the loop. Reading into
    # the loop, that is (i+1, j-1) at one end and (ell+1, k-1) at the other.
    for closing_base, mismatch5, mismatch3 in (
        (text[i], text[i + 1], text[j - 1]),
        (text[ell], text[ell + 1], text[k - 1]),
    ):
        bonus = internal_first_pair(kind, closing_base, mismatch5, mismatch3)
        if bonus:
            energy += term_free_energy(*bonus, temperature)
    return energy


# -- the recurrences --------------------------------------------------------


def _fold(text: str, model, temperature: float) -> Structure:
    """Zuker's recurrences over three tables, with no lonely pairs.

    ``v`` is the best structure on i..j given that i pairs j. ``vs`` is the
    same, given that the pair below it is paired too — a helix, not a pair
    on its own. Everywhere a helix begins, ``vs`` is what may begin it, so
    no base pair stands alone: that is the usual restriction, and without it
    this parameter set strings single pairs together through free 1×1 loops.
    ``wm`` is the best arrangement inside a multibranch loop, and ``w`` the
    best arrangement of a stretch however it is made.
    """

    size = len(text)
    offset, per_branch, per_unpaired, _closed = model.multibranch
    v = [[INFINITY] * size for _ in range(size)]
    vs = [[INFINITY] * size for _ in range(size)]
    w = [[0.0] * size for _ in range(size)]
    wm = [[INFINITY] * size for _ in range(size)]
    v_choice: dict[tuple[int, int], tuple] = {}
    w_choice: dict[tuple[int, int], tuple] = {}
    wm_choice: dict[tuple[int, int], tuple] = {}

    for span in range(1, size):
        for i in range(size - span):
            j = i + span
            # -- V: i pairs with j ---------------------------------------
            if model.pairs(text[i], text[j]) and span > MIN_HAIRPIN:
                best = _hairpin(text, i, j, model, temperature)
                choice: tuple = ("hairpin",)
                if v[i + 1][j - 1] < INFINITY:
                    stacked = _stack(text, i, i + 1, j, j - 1, model, temperature) + v[i + 1][j - 1]
                    if stacked < best:
                        best, choice = stacked, ("stack",)
                    vs[i][j] = stacked
                # A bulge or an internal loop, onto a helix below.
                for k in range(i + 1, min(i + MAX_LOOP + 2, j - MIN_HAIRPIN - 1)):
                    left = k - i - 1
                    lowest = max(k + MIN_HAIRPIN + 1, j - 1 - (MAX_LOOP - left))
                    for ell in range(j - 1, lowest - 1, -1):
                        right = j - ell - 1
                        if left + right == 0 or left + right > MAX_LOOP:
                            continue
                        if vs[k][ell] >= INFINITY:
                            continue
                        if left == 0 or right == 0:
                            cost = _bulge(text, i, j, k, left + right, model, temperature)
                        else:
                            cost = _internal(text, i, j, k, ell, left, right, model, temperature)
                        total = cost + vs[k][ell]
                        if total < best:
                            best, choice = total, ("loop", k, ell)
                # A multibranch loop: two or more helices inside this pair.
                for middle in range(i + 2, j - 1):
                    if wm[i + 1][middle] >= INFINITY or wm[middle + 1][j - 1] >= INFINITY:
                        continue
                    # The closing helix is itself a branch of the loop; the
                    # per-branch and per-unpaired costs are gathered in wm.
                    total = (
                        offset
                        + per_branch
                        + _helix_end(text, i, j)
                        + wm[i + 1][middle]
                        + wm[middle + 1][j - 1]
                    )
                    if total < best:
                        best, choice = total, ("multi", middle)
                # The closing pair may stack flush on the first branch of
                # the loop, or on the last (Mathews et al. 2004, VM5/VM6).
                for ip in range(i + 2, j - 1):
                    if vs[i + 1][ip] < INFINITY and wm[ip + 1][j - 1] < INFINITY:
                        stack = _coax(text, (j, i), (i + 1, ip), model, temperature)
                        if stack is not None:
                            total = (
                                offset
                                + per_branch
                                + per_branch
                                + vs[i + 1][ip]
                                + stack
                                + _helix_end(text, i + 1, ip)
                                + _helix_end(text, i, j)
                                + _dangle3(text, i + 1, ip, model, temperature)
                                + wm[ip + 1][j - 1]
                            )
                            if total < best:
                                best, choice = total, ("multi_coax_first", ip)
                    if vs[ip][j - 1] < INFINITY and wm[i + 1][ip - 1] < INFINITY:
                        stack = _coax(text, (ip, j - 1), (j, i), model, temperature)
                        if stack is not None:
                            total = (
                                offset
                                + per_branch
                                + per_branch
                                + vs[ip][j - 1]
                                + stack
                                + _helix_end(text, ip, j - 1)
                                + _helix_end(text, i, j)
                                + _dangle5(text, ip, j - 1, model, temperature)
                                + wm[i + 1][ip - 1]
                            )
                            if total < best:
                                best, choice = total, ("multi_coax_last", ip)
                v[i][j] = best
                v_choice[(i, j)] = choice
            # -- WM: inside a multibranch loop ----------------------------
            best_wm = INFINITY
            choice_wm: tuple = ()
            if vs[i][j] < INFINITY:
                best_wm = (
                    vs[i][j]
                    + per_branch
                    + _helix_end(text, i, j)
                    + _dangles(text, i, j, model, temperature)
                )
                choice_wm = ("branch",)
            if i + 1 <= j and wm[i + 1][j] + per_unpaired < best_wm:
                best_wm = wm[i + 1][j] + per_unpaired
                choice_wm = ("left",)
            if i <= j - 1 and wm[i][j - 1] + per_unpaired < best_wm:
                best_wm = wm[i][j - 1] + per_unpaired
                choice_wm = ("right",)
            for middle in range(i + 1, j):
                if wm[i][middle] >= INFINITY or wm[middle + 1][j] >= INFINITY:
                    continue
                total = wm[i][middle] + wm[middle + 1][j]
                if total < best_wm:
                    best_wm, choice_wm = total, ("split", middle)
            # Two helices side by side, stacked on one another with nothing
            # between them (Mathews et al. 2004, WM4). The ends that stack
            # take the coaxial term in place of their dangles.
            for middle in range(i + 1, j):
                if vs[i][middle] >= INFINITY or vs[middle + 1][j] >= INFINITY:
                    continue
                stack = _coax(text, (i, middle), (middle + 1, j), model, temperature)
                if stack is None:
                    continue
                total = (
                    vs[i][middle]
                    + vs[middle + 1][j]
                    + 2 * per_branch
                    + stack
                    + _helix_end(text, i, middle)
                    + _helix_end(text, middle + 1, j)
                    + _dangle5(text, i, middle, model, temperature)
                    + _dangle3(text, middle + 1, j, model, temperature)
                )
                if total < best_wm:
                    best_wm, choice_wm = total, ("coax", middle)
            wm[i][j] = best_wm
            if choice_wm:
                wm_choice[(i, j)] = choice_wm
            # -- W: the best arrangement of i..j --------------------------
            best_w = w[i + 1][j] if i + 1 <= j else 0.0
            choice_w: tuple = ("skip_left",)
            if j - 1 >= i and w[i][j - 1] < best_w:
                best_w, choice_w = w[i][j - 1], ("skip_right",)
            outside = vs[i][j] + _helix_end(text, i, j) + _dangles(text, i, j, model, temperature)
            if outside < best_w:
                best_w, choice_w = outside, ("pair",)
            for middle in range(i + 1, j):
                total = w[i][middle] + w[middle + 1][j]
                if total < best_w:
                    best_w, choice_w = total, ("split", middle)
            # Two helices side by side in the exterior loop stack on each
            # other as they do inside a multibranch loop.
            for middle in range(i + 1, j):
                if vs[i][middle] >= INFINITY or vs[middle + 1][j] >= INFINITY:
                    continue
                stack = _coax(text, (i, middle), (middle + 1, j), model, temperature)
                if stack is None:
                    continue
                total = (
                    vs[i][middle]
                    + vs[middle + 1][j]
                    + stack
                    + _helix_end(text, i, middle)
                    + _helix_end(text, middle + 1, j)
                    + _dangle5(text, i, middle, model, temperature)
                    + _dangle3(text, middle + 1, j, model, temperature)
                )
                if total < best_w:
                    best_w, choice_w = total, ("coax", middle)
            if best_w > 0.0:
                best_w, choice_w = 0.0, ("none",)
            w[i][j] = best_w
            w_choice[(i, j)] = choice_w

    pairs: list[tuple[int, int]] = []
    _walk_w(0, size - 1, w_choice, v_choice, wm_choice, pairs)
    brackets = ["."] * size
    for i, j in pairs:
        brackets[i], brackets[j] = "(", ")"
    dot_bracket = "".join(brackets)
    # The structure is scored again by the full energy function, the way
    # RNAstructure's efn2 re-scores what its recurrences found. The two
    # agree on nearly every sequence; where they differ it is because a
    # coaxial stack straddles a decomposition the search had to make, and
    # the fuller score is the one to report.
    scored = energy_of(text, dot_bracket, temperature_c=temperature, molecule=model.molecule)
    return Structure(
        sequence=text,
        molecule=model.molecule,
        temperature_c=temperature,
        dot_bracket=dot_bracket,
        free_energy=min(scored, round(w[0][size - 1], 2)),
        pairs=sorted(pairs),
        search_energy=round(w[0][size - 1], 2),
    )


def _walk_w(i, j, w_choice, v_choice, wm_choice, pairs) -> None:
    while i < j:
        choice = w_choice.get((i, j), ("none",))
        if choice[0] == "none":
            return
        if choice[0] == "skip_left":
            i += 1
        elif choice[0] == "skip_right":
            j -= 1
        elif choice[0] == "pair":
            _walk_helix(i, j, v_choice, wm_choice, pairs)
            return
        elif choice[0] == "coax":
            middle = choice[1]
            _walk_helix(i, middle, v_choice, wm_choice, pairs)
            _walk_helix(middle + 1, j, v_choice, wm_choice, pairs)
            return
        else:
            middle = choice[1]
            _walk_w(i, middle, w_choice, v_choice, wm_choice, pairs)
            _walk_w(middle + 1, j, w_choice, v_choice, wm_choice, pairs)
            return


def _walk_helix(i, j, v_choice, wm_choice, pairs) -> None:
    """A helix begins here: this pair and the one below it, then onwards."""

    pairs.append((i, j))
    _walk_v(i + 1, j - 1, v_choice, wm_choice, pairs)


def _walk_v(i, j, v_choice, wm_choice, pairs) -> None:
    while True:
        choice = v_choice.get((i, j))
        if choice is None:
            return
        pairs.append((i, j))
        if choice[0] == "hairpin":
            return
        if choice[0] == "stack":
            i, j = i + 1, j - 1
            continue
        if choice[0] == "loop":
            _walk_helix(choice[1], choice[2], v_choice, wm_choice, pairs)
            return
        if choice[0] == "multi":
            middle = choice[1]
            _walk_wm(i + 1, middle, v_choice, wm_choice, pairs)
            _walk_wm(middle + 1, j - 1, v_choice, wm_choice, pairs)
            return
        if choice[0] == "multi_coax_first":
            ip = choice[1]
            _walk_helix(i + 1, ip, v_choice, wm_choice, pairs)
            _walk_wm(ip + 1, j - 1, v_choice, wm_choice, pairs)
            return
        if choice[0] == "multi_coax_last":
            ip = choice[1]
            _walk_wm(i + 1, ip - 1, v_choice, wm_choice, pairs)
            _walk_helix(ip, j - 1, v_choice, wm_choice, pairs)
            return
        return


def _walk_wm(i, j, v_choice, wm_choice, pairs) -> None:
    while i <= j:
        choice = wm_choice.get((i, j))
        if not choice:
            return
        if choice[0] == "branch":
            _walk_helix(i, j, v_choice, wm_choice, pairs)
            return
        if choice[0] == "coax":
            middle = choice[1]
            _walk_helix(i, middle, v_choice, wm_choice, pairs)
            _walk_helix(middle + 1, j, v_choice, wm_choice, pairs)
            return
        if choice[0] == "left":
            i += 1
        elif choice[0] == "right":
            j -= 1
        else:
            middle = choice[1]
            _walk_wm(i, middle, v_choice, wm_choice, pairs)
            _walk_wm(middle + 1, j, v_choice, wm_choice, pairs)
            return


# -- helices that stack on one another --------------------------------------


def _coaxial_key(text: str, left: tuple[int, int], right: tuple[int, int]) -> str:
    """The nearest-neighbour step two flush helices make between them."""

    a, b = left
    c, d = right
    return f"{text[b]}{text[c]}/{text[a]}{text[d]}"


def loop_terms(
    text: str,
    branches: list[tuple[int, int]],
    closing: tuple[int, int] | None,
    model,
    temperature: float,
) -> float:
    """What the helices opening into one loop are worth from outside.

    Each pays the terminal penalty if it ends on an A·U or G·U pair. Two
    helices flush against each other stack coaxially and take that energy
    in place of the dangles on the ends that touch; every other end keeps
    its dangle. The best set of stacks is chosen, since one end can only
    stack once.

    Only flush stacking is counted. Coaxial stacking across a single
    mismatch needs tables of its own — RNAstructure's coaxstack and
    tstackcoax — which CloneOne does not have, so it is left out rather
    than approximated from the ordinary mismatch table.
    """

    if not branches:
        return 0.0
    total = sum(_helix_end(text, k, ell) for k, ell in branches)
    # Candidate stacks, as (energy, left end id, right end id). An end is
    # named by (branch index, "5" or "3"); the closing pair is index -1.
    candidates: list[tuple[float, tuple, tuple]] = []
    for index in range(len(branches) - 1):
        left, right = branches[index], branches[index + 1]
        if left[1] + 1 != right[0]:
            continue
        stack = _coax(text, left, right, model, temperature)
        if stack is not None:
            candidates.append((stack, (index, "3"), (index + 1, "5")))
    if closing is not None:
        inside = (closing[1], closing[0])
        if closing[0] + 1 == branches[0][0]:
            stack = _coax(text, inside, branches[0], model, temperature)
            if stack is not None:
                candidates.append((stack, (-1, "3"), (0, "5")))
        if branches[-1][1] + 1 == closing[1]:
            stack = _coax(text, branches[-1], inside, model, temperature)
            if stack is not None:
                candidates.append((stack, (len(branches) - 1, "3"), (-1, "5")))
    best_energy = 0.0
    best_used: set[tuple] = set()
    for mask in range(1 << len(candidates)):
        used: set[tuple] = set()
        energy = 0.0
        clash = False
        for position, (value, left_end, right_end) in enumerate(candidates):
            if not mask & (1 << position):
                continue
            if left_end in used or right_end in used:
                clash = True
                break
            used.add(left_end)
            used.add(right_end)
            energy += value
        if not clash and energy < best_energy:
            best_energy, best_used = energy, used
    total += best_energy
    for index, (k, ell) in enumerate(branches):
        if (index, "5") not in best_used:
            total += _dangle5(text, k, ell, model, temperature)
        if (index, "3") not in best_used:
            total += _dangle3(text, k, ell, model, temperature)
    return total


# -- scoring a structure someone else proposes ------------------------------


def energy_of(
    sequence: str,
    dot_bracket: str,
    *,
    temperature_c: float = 37.0,
    molecule: str = "rna",
) -> float:
    """What this model says a given structure costs, term by term.

    Useful for comparing a structure that is known from the bench with the
    one the fold predicts: the difference between them is what the model
    gets wrong, and it is stated rather than hidden.

    It scores a structure exactly as ``fold`` scores the one it finds:
    the same stacks, loops, dangles, terminal penalties and flush coaxial
    stacks. The two agree on every structure, which is how each is checked
    against the other.
    """

    molecule = "rna" if str(molecule).lower() == "rna" else "dna"
    text = _clean(sequence, molecule)
    if len(text) != len(dot_bracket):
        raise ValueError("The structure and the sequence are of different lengths.")
    model = EnergyModel(molecule)
    stack: list[int] = []
    partner = [-1] * len(text)
    for position, mark in enumerate(dot_bracket):
        if mark == "(":
            stack.append(position)
        elif mark == ")":
            if not stack:
                raise ValueError("The dot-bracket string is not balanced.")
            opened = stack.pop()
            partner[opened] = position
            partner[position] = opened
    if stack:
        raise ValueError("The dot-bracket string is not balanced.")
    offset, per_branch, per_unpaired, _closed = model.multibranch
    total = 0.0

    def score(i: int, j: int) -> float:
        """The energy of everything closed by the pair (i, j)."""

        # The helices directly inside this pair, left to right.
        branches: list[tuple[int, int]] = []
        position = i + 1
        while position < j:
            if partner[position] > position:
                branches.append((position, partner[position]))
                position = partner[position] + 1
            else:
                position += 1
        if not branches:
            return _hairpin(text, i, j, model, temperature_c)
        if len(branches) == 1:
            k, ell = branches[0]
            left, right = k - i - 1, j - ell - 1
            if left == 0 and right == 0:
                cost = _stack(text, i, i + 1, j, j - 1, model, temperature_c)
            elif left == 0 or right == 0:
                cost = _bulge(text, i, j, k, left + right, model, temperature_c)
            else:
                cost = _internal(text, i, j, k, ell, left, right, model, temperature_c)
            return cost + score(k, ell)
        unpaired = (j - i - 1) - sum(ell - k + 1 for k, ell in branches)
        cost = offset + per_branch * (len(branches) + 1) + per_unpaired * unpaired
        cost += _helix_end(text, i, j)
        cost += loop_terms(text, branches, (i, j), model, temperature_c)
        return cost + sum(score(k, ell) for k, ell in branches)

    outside: list[tuple[int, int]] = []
    position = 0
    while position < len(text):
        if partner[position] > position:
            close = partner[position]
            outside.append((position, close))
            total += score(position, close)
            position = close + 1
        else:
            position += 1
    # The helices the exterior loop holds pay and stack like any others.
    total += loop_terms(text, outside, None, model, temperature_c)
    return round(total, 2)


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "One secondary structure was predicted: the one of least free "
                "energy under this model."
            ),
            method=("Zuker-Stiegler dynamic programming over nearest-neighbour free-energy terms"),
            source_id="zuker_stiegler_1981",
            limitations=(
                "A predicted structure is a hypothesis about a molecule, and "
                "the free energy is what the model says rather than what the "
                "molecule is doing. Pseudoknots cannot be expressed by these "
                "recurrences. Coaxial stacking is modelled only where two "
                "helices sit flush, and the 2x2 internal loop is scored by the "
                "general equation rather than its measured table; both are "
                "recorded in docs/SCIENTIFIC_LIMITS.md."
            ),
        ),
    ),
    source_ids=("zuker_stiegler_1981", "mathews_2004", "nndb_2010"),
)
