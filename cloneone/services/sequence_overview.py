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


def _number(value: float, places: int = 0) -> str:
    return f"{value:,.{places}f}"


def protein_properties(sequence: str) -> dict:
    """The protein calculation, or an empty result where it cannot be made.

    The window opens on whatever the library holds, including a translation
    that still carries an internal stop, so a refusal from the calculation is
    a state to show rather than an error to raise.
    """

    # Imported here because it carries the PDF machinery with it, which a
    # window showing six numbers has no use for.
    from cloneone.services.protein_analysis import calculate_protein_properties

    try:
        return calculate_protein_properties(sequence)
    except ValueError as refusal:
        return {"status": "Not calculated", "reason": str(refusal)}


def protein_metrics(
    sequence: str,
    *,
    features: Sequence[Mapping[str, object]] = (),
    properties: Mapping[str, object] | None = None,
) -> list[tuple[str, str]]:
    """The headline numbers for a protein, in place of the ones for DNA.

    GC content and a count of the four bases say nothing about a protein, so
    the window shows what a protein is measured by instead. The numbers come
    from the same calculation the Protein Analysis tool reports, so the two
    never disagree.
    """

    text = "".join(str(sequence or "").split()).upper()
    found = dict(properties) if properties is not None else protein_properties(text)
    # A stop is not a residue. One at the end is where a translation stops;
    # any other is a second product beginning, which is why the properties
    # below cannot be calculated for such a record.
    body = text.removesuffix("*")
    residues = body.replace("*", "")
    rows = [("Length", f"{len(residues):,} aa")]
    weight = found.get("molecular_weight_kda")
    rows.append(("Molecular weight", f"{_number(float(weight), 1)} kDa" if weight else "—"))
    pi = found.get("theoretical_pi")
    rows.append(("Theoretical pI", f"{float(pi):.2f}" if pi else "—"))
    reduced = found.get("extinction_coefficient_reduced_molar")
    rows.append(("A280 ε, reduced", f"{_number(float(reduced))} M⁻¹cm⁻¹" if reduced else "—"))
    cystines = found.get("extinction_coefficient_disulfide_molar")
    # Only worth a second number where there are cysteines to pair up.
    if cystines and cystines != reduced:
        rows.append(("A280 ε, cystines", f"{_number(float(cystines))} M⁻¹cm⁻¹"))
    cysteines = residues.count("C")
    share = f" ({100.0 * cysteines / len(residues):.1f} %)" if residues else ""
    rows.append(("Cysteines", f"{cysteines:,}{share}"))
    rows.append(("Annotations", f"{len(list(features)):,}"))
    if body.count("*"):
        rows.append(("Internal stops", f"{body.count('*'):,}"))
    unknown = list(found.get("unknown_symbols") or [])
    if unknown:
        rows.append(("Unrecognised residues", ", ".join(unknown)))
    return rows


def protein_composition_rows(
    sequence: str, *, properties: Mapping[str, object] | None = None
) -> list[dict[str, str]]:
    """Each amino acid, how many there are of it, and what share of the whole.

    The order is the one the Protein Analysis tool prints, so a reader
    comparing the two is looking at the same list in the same places.
    """

    text = "".join(str(sequence or "").split()).upper()
    found = dict(properties) if properties is not None else protein_properties(text)
    composition = found.get("amino_acid_composition")
    if not composition:
        # The calculation was refused, so the residues are counted plainly.
        residues = text.removesuffix("*").replace("*", "")
        length = max(1, len(residues))
        return [
            {
                "Residue": residue,
                "Count": f"{residues.count(residue):,}",
                "Share": f"{100.0 * residues.count(residue) / length:.1f} %",
            }
            for residue in sorted(set(residues))
        ]
    return [
        {
            "Residue": str(entry["amino_acid"]),
            "Count": f"{int(entry['count']):,}",
            "Share": f"{float(entry['percent']):.1f} %",
        }
        for entry in composition
    ]
