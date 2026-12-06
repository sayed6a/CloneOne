"""What a sequence is made of, and how that changes along it.

Three things a bench scientist asks of a sequence before anything else: how
much of it is G or C, how that share moves along the molecule, and what it
would melt at.

GC share is counted over the whole length, ambiguous bases included in the
denominator, which is what the rest of CloneOne reports for a record; how
many bases are ambiguous is reported beside it, so a sequence full of N is
never read as a sequence low in GC.

GC skew is (G − C) / (G + C) over a window. In a bacterial chromosome the
cumulative skew turns at the replication origin and again at the terminus
(Lobry, *Mol Biol Evol* 13:660–665, 1996; Grigoriev, *Nucleic Acids Res*
26:2286–2290, 1998). CloneOne reports the curve and where it turns; it does
not call an origin, which needs more than a skew.

Melting temperature is reported under the rule that produced it. The
approximations here are named where they are used:

- Wallace's rule, for an oligo of 14 bases or fewer
  (Wallace et al., *Nucleic Acids Res* 6:3543–3557, 1979);
- the salt-adjusted GC rule for longer duplexes
  (Howley et al., *J Biol Chem* 254:4876–4883, 1979).

Both are approximations. A nearest-neighbour value is given as well
wherever Primer3 is installed, and it is the one to trust.
"""

from __future__ import annotations

import csv
import io
import math
from dataclasses import dataclass

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance

BASES = ("A", "C", "G", "T")
DEFAULT_WINDOW = 100
WALLACE_LIMIT = 14
# Above this length an oligo melting temperature is not a useful number.
TM_LIMIT = 200


def _clean(sequence: str) -> str:
    return "".join(str(sequence or "").split()).upper().replace("U", "T")


@dataclass(frozen=True)
class Composition:
    length: int
    counts: dict[str, int]
    gc_percent: float
    at_percent: float
    gc_skew: float | None
    at_skew: float | None
    ambiguous: int

    @property
    def unambiguous(self) -> int:
        return self.length - self.ambiguous


def composition(sequence: str) -> Composition:
    """The counts, the GC and AT shares, and the skews over the whole thing."""

    text = _clean(sequence)
    counts = {base: text.count(base) for base in BASES}
    length = len(text)
    ambiguous = length - sum(counts.values())
    gc = counts["G"] + counts["C"]
    at = counts["A"] + counts["T"]
    return Composition(
        length=length,
        counts=counts,
        gc_percent=round(100.0 * gc / length, 2) if length else 0.0,
        at_percent=round(100.0 * at / length, 2) if length else 0.0,
        gc_skew=round((counts["G"] - counts["C"]) / gc, 4) if gc else None,
        at_skew=round((counts["A"] - counts["T"]) / at, 4) if at else None,
        ambiguous=ambiguous,
    )


def composition_rows(sequence: str, *, rna: bool = False) -> list[dict]:
    """One row per base, for the results table.

    ``rna`` names the fourth base U rather than T. The counting is the
    same either way: U is counted as T throughout.
    """

    found = composition(sequence)
    rows = [
        {
            "Base": "U" if rna and base == "T" else base,
            "Count": found.counts[base],
            "Share (%)": round(100.0 * found.counts[base] / found.length, 2)
            if found.length
            else 0.0,
        }
        for base in BASES
    ]
    rows.append(
        {
            "Base": "Other (N, IUPAC)",
            "Count": found.ambiguous,
            "Share (%)": round(100.0 * found.ambiguous / found.length, 2) if found.length else 0.0,
        }
    )
    return rows


def _windows(length: int, width: int, step: int) -> list[tuple[int, int]]:
    if length <= 0:
        return []
    width = max(1, min(int(width), length))
    step = max(1, int(step))
    spans = [(start, start + width) for start in range(0, length - width + 1, step)]
    if not spans:
        spans = [(0, length)]
    elif spans[-1][1] < length:
        spans.append((length - width, length))
    return spans


def gc_window(sequence: str, width: int = DEFAULT_WINDOW, step: int | None = None) -> list[tuple]:
    """(centre of the window, 1-based; GC share of that window) along the sequence."""

    text = _clean(sequence)
    step = width // 2 if step is None else step
    points = []
    for start, end in _windows(len(text), width, step):
        piece = text[start:end]
        gc = piece.count("G") + piece.count("C")
        points.append((start + (end - start) // 2 + 1, round(100.0 * gc / len(piece), 3)))
    return points


def gc_skew_window(
    sequence: str, width: int = DEFAULT_WINDOW, step: int | None = None
) -> list[tuple]:
    """(centre, skew) per window. A window with no G and no C has no skew."""

    text = _clean(sequence)
    step = width // 2 if step is None else step
    points = []
    for start, end in _windows(len(text), width, step):
        piece = text[start:end]
        g, c = piece.count("G"), piece.count("C")
        skew = round((g - c) / (g + c), 4) if (g + c) else None
        points.append((start + (end - start) // 2 + 1, skew))
    return points


def cumulative_gc_skew(
    sequence: str, width: int = DEFAULT_WINDOW, step: int | None = None
) -> list[tuple]:
    """The running sum of the skew, whose turns mark the replication origin."""

    running = 0.0
    points = []
    for position, skew in gc_skew_window(sequence, width, step):
        running += 0.0 if skew is None else skew
        points.append((position, round(running, 4)))
    return points


def skew_turning_points(sequence: str, width: int = DEFAULT_WINDOW, step: int | None = None):
    """Where the cumulative skew is lowest and highest, as 1-based positions.

    In a bacterial chromosome these fall near the origin and the terminus.
    They are reported as what they are — the turns of a curve — and not as
    an origin call.
    """

    points = cumulative_gc_skew(sequence, width, step)
    if len(points) < 3:
        return None, None
    lowest = min(points, key=lambda point: point[1])
    highest = max(points, key=lambda point: point[1])
    if abs(highest[1] - lowest[1]) < 1e-9:
        return None, None  # a flat curve has no turn to report
    return lowest[0], highest[0]


# -- melting temperature ----------------------------------------------------


def _check_tm_length(sequence: str) -> None:
    """A duplex this long does not melt as one duplex.

    Both approximations below were established for oligonucleotides. Past
    ``TM_LIMIT`` a single melting temperature is not a meaningful
    description of the molecule, so one is not returned.
    """

    length = len(_clean(sequence))
    if length > TM_LIMIT:
        raise ValueError(
            f"A melting temperature is reported for {TM_LIMIT} bases or fewer; "
            f"that sequence is {length:,}. Longer sequences melt in domains, "
            "not as one duplex."
        )


def wallace_tm(sequence: str) -> float:
    """2 °C per A or T, 4 °C per G or C (Wallace et al. 1979).

    Refused above ``TM_LIMIT``. The rule is a count of bases, so on a
    plasmid it returns a number in the thousands -- obviously wrong, and
    therefore harmless. Its companion below is the dangerous one, and
    both are guarded here rather than only where they are displayed.
    """

    _check_tm_length(sequence)
    found = composition(sequence)
    return float(
        2 * (found.counts["A"] + found.counts["T"]) + 4 * (found.counts["G"] + found.counts["C"])
    )


def salt_adjusted_tm(sequence: str, *, sodium_mm: float = 50.0) -> float:
    """81.5 + 16.6·log10[Na+] + 0.41·GC% − 500/length (Howley et al. 1979).

    Refused above ``TM_LIMIT``. Outside its range this rule does not fail
    loudly: the 500/length term goes to nothing and it keeps returning
    temperatures in the eighties for a whole plasmid, which is why it is
    refused rather than left to be read as a melting temperature.
    """

    _check_tm_length(sequence)
    found = composition(sequence)
    if found.length == 0:
        return 0.0
    sodium = max(float(sodium_mm), 0.001) / 1000.0
    return round(
        81.5 + 16.6 * math.log10(sodium) + 0.41 * found.gc_percent - 500.0 / found.length, 2
    )


def melting_rows(sequence: str, *, sodium_mm: float = 50.0) -> list[dict]:
    """Every melting temperature CloneOne can give, each under its own rule."""

    text = _clean(sequence)
    rows: list[dict] = []
    if not text:
        return rows
    if len(text) > TM_LIMIT:
        return [
            {
                "Rule": "Not calculated",
                "Tm (°C)": "",
                "Note": (
                    f"A melting temperature is reported for {TM_LIMIT} bases or fewer. "
                    "Longer sequences melt in domains, not as one duplex."
                ),
            }
        ]
    if len(text) <= WALLACE_LIMIT:
        rows.append(
            {
                "Rule": "Wallace rule (1979)",
                "Tm (°C)": round(wallace_tm(text), 1),
                "Note": "2 °C per A/T and 4 °C per G/C; for oligos of 14 bases or fewer.",
            }
        )
    rows.append(
        {
            "Rule": "Salt-adjusted GC rule (1979)",
            "Tm (°C)": salt_adjusted_tm(text, sodium_mm=sodium_mm),
            "Note": f"At {sodium_mm:g} mM Na⁺. An approximation, not a nearest-neighbour value.",
        }
    )
    if set(text) <= set(BASES):
        from cloneone.services.nucleic_thermodynamics import melting_temperature

        rows.append(
            {
                "Rule": "Nearest-neighbour (CloneOne)",
                "Tm (°C)": round(
                    melting_temperature(text, molecule="dna", sodium_mm=sodium_mm, strand_nm=250.0),
                    2,
                ),
                "Note": (
                    "SantaLucia & Hicks nearest-neighbour thermodynamics, at 250 nM strand. "
                    "Use this one."
                ),
            }
        )
    else:
        rows.append(
            {
                "Rule": "Nearest-neighbour (CloneOne)",
                "Tm (°C)": "",
                "Note": "Not calculated: nearest-neighbour needs A, C, G and T only.",
            }
        )
    return rows


def composition_csv(sequence: str, *, width: int = DEFAULT_WINDOW, step: int | None = None) -> str:
    """The windows as a table: position, GC share, skew, cumulative skew."""

    gc = gc_window(sequence, width, step)
    skew = gc_skew_window(sequence, width, step)
    cumulative = cumulative_gc_skew(sequence, width, step)
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["Window centre (1-based)", "GC (%)", "GC skew", "Cumulative GC skew"])
    for (position, share), (_p, value), (_q, running) in zip(gc, skew, cumulative, strict=False):
        writer.writerow([position, share, "" if value is None else value, running])
    return buffer.getvalue()


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Base counts, GC share and GC skew were counted directly from the sequence."
            ),
            method="Base counting over the whole length, and over sliding windows",
            limitations=(
                "Ambiguous bases are counted in the denominator and reported "
                "separately, so a sequence full of N reads as low in GC unless "
                "that count is read with it."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "The cumulative GC skew curve and its turning points were "
                "computed from the sequence."
            ),
            method="Cumulative (G - C) / (G + C) over sliding windows",
            source_id="lobry_1996",
            limitations=(
                "A turn in the cumulative skew is where the curve turns. "
                "CloneOne does not call a replication origin or terminus from "
                "it, which needs more than a skew."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Approximate melting temperatures were computed by the rule "
                "named beside each value."
            ),
            method=("Wallace's rule at 14 bases or fewer, the salt-adjusted GC rule above that"),
            source_id="wallace_1979",
            limitations=(
                "Both are approximations that ignore sequence order. Where a "
                "nearest-neighbour value is available it is the one to trust."
            ),
        ),
    ),
    source_ids=("lobry_1996", "grigoriev_1998", "wallace_1979", "howley_1979"),
)
