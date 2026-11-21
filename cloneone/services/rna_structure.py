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
- it does not add a bonus for the stable tetraloops, model coaxial
  stacking, or use the logarithmic multibranch form, because the parameter
  set in hand does not carry those terms;
- a predicted structure is a hypothesis about a molecule. The free energy
  is what this model says, not what the molecule is doing.

**What those missing terms cost, measured.** Folded here, yeast tRNA-Phe
does not come out as its cloverleaf: the long hairpin the model prefers
scores about 8.8 kcal/mol better than the structure the molecule actually
takes. Coaxial stacking between the helices that meet at the junction, and
the bonus the stable tetraloops carry, are worth about that much, and
neither is in this set. A hairpin, a stem-loop and a duplex are scored
well; a multibranch RNA — a tRNA, a riboswitch, an rRNA domain — is not yet
predicted reliably, and ``energy_of`` is there so a structure known from
the bench can be scored against the one predicted rather than taken on
trust.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from cloneone.services.nucleic_thermodynamics import (
    EnergyModel,
    free_energy,
    loop_free_energy,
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


def _hairpin(text: str, i: int, j: int, model, temperature: float) -> float:
    size = j - i - 1
    if size < MIN_HAIRPIN:
        return INFINITY
    energy = loop_free_energy(model.hairpin, size, temperature)
    whole = text[i : j + 1]
    if model.known_loops and whole in model.known_loops:
        energy += free_energy(*model.known_loops[whole], temperature)
    if size > 3:
        key = _pair_key(text, i, i + 1, j, j - 1)
        mismatch = model.terminal_mismatch.get(key)
        if mismatch:
            energy += free_energy(*mismatch, temperature)
    elif text[i] == "A" or text[j] == "A":
        # A helix closed by A·U pays for it (SantaLucia & Hicks 2004).
        energy += 0.5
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
    """A loop with unpaired bases on both sides, closed by two pairs."""

    if left == 1 and right == 1:
        # One base against one base is not a loop but two mismatched stacks.
        return _stack(text, i, i + 1, j, j - 1, model, temperature) + _stack(
            text, k - 1, k, ell + 1, ell, model, temperature
        )
    energy = loop_free_energy(model.internal, left + right, temperature)
    # A lopsided loop pays for its asymmetry (Turner's 0.3 per base).
    energy += 0.3 * abs(left - right)
    # The mismatch where each closing pair meets the loop.
    for key in (
        _pair_key(text, i, i + 1, j, j - 1),
        _pair_key(text, k - 1, k, ell + 1, ell),
    ):
        mismatch = model.terminal_mismatch.get(key)
        if mismatch:
            energy += free_energy(*mismatch, temperature)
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
                    total = offset + per_branch + wm[i + 1][middle] + wm[middle + 1][j - 1]
                    if total < best:
                        best, choice = total, ("multi", middle)
                v[i][j] = best
                v_choice[(i, j)] = choice
            # -- WM: inside a multibranch loop ----------------------------
            best_wm = INFINITY
            choice_wm: tuple = ()
            if vs[i][j] < INFINITY:
                best_wm = vs[i][j] + per_branch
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
            wm[i][j] = best_wm
            if choice_wm:
                wm_choice[(i, j)] = choice_wm
            # -- W: the best arrangement of i..j --------------------------
            best_w = w[i + 1][j] if i + 1 <= j else 0.0
            choice_w: tuple = ("skip_left",)
            if j - 1 >= i and w[i][j - 1] < best_w:
                best_w, choice_w = w[i][j - 1], ("skip_right",)
            if vs[i][j] < best_w:
                best_w, choice_w = vs[i][j], ("pair",)
            for middle in range(i + 1, j):
                total = w[i][middle] + w[middle + 1][j]
                if total < best_w:
                    best_w, choice_w = total, ("split", middle)
            if best_w > 0.0:
                best_w, choice_w = 0.0, ("none",)
            w[i][j] = best_w
            w_choice[(i, j)] = choice_w

    pairs: list[tuple[int, int]] = []
    _walk_w(0, size - 1, w_choice, v_choice, wm_choice, pairs)
    brackets = ["."] * size
    for i, j in pairs:
        brackets[i], brackets[j] = "(", ")"
    return Structure(
        sequence=text,
        molecule=model.molecule,
        temperature_c=temperature,
        dot_bracket="".join(brackets),
        free_energy=round(w[0][size - 1], 2),
        pairs=sorted(pairs),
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
        return


def _walk_wm(i, j, v_choice, wm_choice, pairs) -> None:
    while i <= j:
        choice = wm_choice.get((i, j))
        if not choice:
            return
        if choice[0] == "branch":
            _walk_helix(i, j, v_choice, wm_choice, pairs)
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


# -- scoring a structure someone else proposes ------------------------------


def energy_of(
    sequence: str, dot_bracket: str, *, temperature_c: float = 37.0, molecule: str = "rna"
) -> float:
    """What this model says a given structure costs, term by term.

    Useful for comparing a structure that is known from the bench with the
    one the fold predicts: the difference between them is what the model
    gets wrong, and it is stated rather than hidden.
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
        return cost + sum(score(k, ell) for k, ell in branches)

    position = 0
    while position < len(text):
        if partner[position] > position:
            total += score(position, partner[position])
            position = partner[position] + 1
        else:
            position += 1
    return round(total, 2)
