"""What a sequence is, in the few numbers worth seeing first.

The window that opens on a sequence shows these above everything else: how
long it is, how much of it is G or C, whether it is circular, and how much
of it is annotated. Nothing here is a calculation a tool would do; it is the
record read back.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

BASES = ("A", "C", "G", "T")


def gc_percent(sequence: str) -> float:
    """The share of G and C, as a percentage, counting U as T's partner."""

    text = str(sequence or "").upper()
    if not text:
        return 0.0
    return 100.0 * (text.count("G") + text.count("C")) / len(text)


def base_counts(sequence: str) -> dict[str, int]:
    """How many of each base, and how many are none of the four."""

    text = str(sequence or "").upper().replace("U", "T")
    counts = {base: text.count(base) for base in BASES}
    counts["other"] = len(text) - sum(counts.values())
    return counts


def overview_metrics(
    sequence: str,
    *,
    molecule: str = "DNA",
    topology: str = "linear",
    features: Sequence[Mapping[str, object]] = (),
) -> list[tuple[str, str]]:
    """The headline numbers: length, GC, topology, molecule, annotations."""

    text = str(sequence or "")
    unit = "nt" if str(molecule).upper() == "RNA" else "bp" if text else ""
    rows = [
        ("Length", f"{len(text):,} {unit}".strip()),
        ("GC", f"{gc_percent(text):.1f} %"),
        ("Topology", str(topology or "linear").title()),
        ("Molecule", str(molecule or "DNA")),
        ("Annotations", f"{len(list(features)):,}"),
    ]
    counts = base_counts(text)
    if counts["other"]:
        rows.append(("Other bases", f"{counts['other']:,}"))
    return rows


def composition_rows(sequence: str) -> list[dict[str, str]]:
    """Each base, how many there are of it, and what share of the whole."""

    counts = base_counts(sequence)
    length = max(1, len(str(sequence or "")))
    rows = [
        {
            "Base": base,
            "Count": f"{counts[base]:,}",
            "Share": f"{100.0 * counts[base] / length:.1f} %",
        }
        for base in BASES
    ]
    if counts["other"]:
        rows.append(
            {
                "Base": "Other",
                "Count": f"{counts['other']:,}",
                "Share": f"{100.0 * counts['other'] / length:.1f} %",
            }
        )
    return rows
