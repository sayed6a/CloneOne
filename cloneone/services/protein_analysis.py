"""Method-labelled physicochemical protein properties for CloneOne Stage 4."""

from __future__ import annotations

import io
from collections import Counter
from typing import Any
from xml.sax.saxutils import escape

from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from cloneone.core.contracts import EvidenceKind, EvidenceRecord, ReferenceRecord
from cloneone.services.method_sources import MethodProvenance

STANDARD_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
HALF_LIFE_CONTEXTS = (
    "Mammalian reticulocytes (in vitro)",
    "Yeast (in vivo)",
    "E. coli (in vivo)",
)

_HALF_LIFE = {
    "A": ("4.4 hours", ">20 hours", ">10 hours"),
    "R": ("1 hour", "2 minutes", "2 minutes"),
    "N": ("1.4 hours", "3 minutes", ">10 hours"),
    "D": ("1.1 hours", "3 minutes", ">10 hours"),
    "C": ("1.2 hours", ">20 hours", ">10 hours"),
    "Q": ("0.8 hours", "10 minutes", ">10 hours"),
    "E": ("1 hour", "30 minutes", ">10 hours"),
    "G": ("30 hours", ">20 hours", ">10 hours"),
    "H": ("3.5 hours", "10 minutes", ">10 hours"),
    "I": ("20 hours", "30 minutes", ">10 hours"),
    "L": ("5.5 hours", "3 minutes", "2 minutes"),
    "K": ("1.3 hours", "3 minutes", "2 minutes"),
    "M": ("30 hours", ">20 hours", ">10 hours"),
    "F": ("1.1 hours", "3 minutes", "2 minutes"),
    "P": (">20 hours", ">20 hours", "Not determined"),
    "S": ("1.9 hours", ">20 hours", ">10 hours"),
    "T": ("7.2 hours", ">20 hours", ">10 hours"),
    "W": ("2.8 hours", "3 minutes", "2 minutes"),
    "Y": ("2.8 hours", "10 minutes", "2 minutes"),
    "V": ("100 hours", ">20 hours", ">10 hours"),
}

# Elemental composition of residues within a polypeptide chain; terminal H2O is added below.
_RESIDUE_ATOMS = {
    "A": {"C": 3, "H": 5, "N": 1, "O": 1},
    "R": {"C": 6, "H": 12, "N": 4, "O": 1},
    "N": {"C": 4, "H": 6, "N": 2, "O": 2},
    "D": {"C": 4, "H": 5, "N": 1, "O": 3},
    "C": {"C": 3, "H": 5, "N": 1, "O": 1, "S": 1},
    "E": {"C": 5, "H": 7, "N": 1, "O": 3},
    "Q": {"C": 5, "H": 8, "N": 2, "O": 2},
    "G": {"C": 2, "H": 3, "N": 1, "O": 1},
    "H": {"C": 6, "H": 7, "N": 3, "O": 1},
    "I": {"C": 6, "H": 11, "N": 1, "O": 1},
    "L": {"C": 6, "H": 11, "N": 1, "O": 1},
    "K": {"C": 6, "H": 12, "N": 2, "O": 1},
    "M": {"C": 5, "H": 9, "N": 1, "O": 1, "S": 1},
    "F": {"C": 9, "H": 9, "N": 1, "O": 1},
    "P": {"C": 5, "H": 7, "N": 1, "O": 1},
    "S": {"C": 3, "H": 5, "N": 1, "O": 2},
    "T": {"C": 4, "H": 7, "N": 1, "O": 2},
    "W": {"C": 11, "H": 10, "N": 2, "O": 1},
    "Y": {"C": 9, "H": 9, "N": 1, "O": 2},
    "V": {"C": 5, "H": 9, "N": 1, "O": 1},
}


def _pdf_safe_text(value: Any) -> str:
    """Keep report text in ReportLab's built-in Helvetica character set.

    The interactive UI can use typographic symbols, but the standalone PDF
    should never replace units or interpretation text with square glyphs when
    a runtime does not embed a Unicode font.
    """
    replacements = str.maketrans(
        {
            "—": "-",
            "–": "-",
            "−": "-",
            "≥": ">=",
            "≤": "<=",
            "′": "'",
            "″": '"',
            "→": "->",
            "•": "-",
            "·": "-",
            "°": " deg",
        }
    )
    return str(value if value is not None else "").translate(replacements)


def protein_property_references() -> list[ReferenceRecord]:
    return [
        ReferenceRecord(
            source_id="expasy_protparam_2003",
            title="ExPASy: the proteomics server for in-depth protein knowledge and analysis",
            citation="Gasteiger E et al. Nucleic Acids Research 31(13):3784–3788 (2003)",
            doi="10.1093/nar/gkg563",
            url="https://academic.oup.com/nar/article/31/13/3784/2904185",
        ),
        ReferenceRecord(
            source_id="expasy_protparam_docs",
            title="ProtParam documentation",
            citation="SIB Swiss Institute of Bioinformatics",
            url="https://web.expasy.org/protparam/protparam-doc.html",
        ),
    ]


def _atomic_composition(sequence: str) -> dict[str, Any]:
    atoms = Counter({"C": 0, "H": 2, "N": 0, "O": 1, "S": 0})
    for residue in sequence:
        atoms.update(_RESIDUE_ATOMS[residue])
    formula = "".join(
        f"{element}{atoms[element]}"
        for element in ("C", "H", "N", "O", "S")
        if atoms[element]
    )
    return {"counts": dict(atoms), "formula": formula, "total_atoms": sum(atoms.values())}


#: The pH range the net-charge curve is reported over, and its step. Fixed
#: rather than exposed as a parameter: the curve is a property of the sequence,
#: and a caller-chosen grid would make two exports of the same protein
#: incomparable. 0 to 14 covers the aqueous range; 0.25 is fine enough that the
#: zero crossing falls within one step of the reported pI for any standard
#: protein. The step is a power of two, so the grid is exact in binary and the
#: same pH values come out on every platform.
CHARGE_CURVE_PH_MIN = 0.0
CHARGE_CURVE_PH_MAX = 14.0
CHARGE_CURVE_PH_STEP = 0.25


def _net_charge_curve(sequence: str) -> list[dict[str, float]]:
    """Net charge against pH, from the model that produced the reported pI.

    ``IsoelectricPoint`` is the class ``ProteinAnalysis.isoelectric_point()``
    calls, so the curve and the pI cannot disagree: the reported pI is by
    construction a root of this curve, which is what
    ``test_the_net_charge_is_zero_at_the_reported_pi`` already checks. A curve
    derived from a second, independently written ionisation model would allow a
    protein whose plotted curve crosses zero somewhere other than its stated
    pI -- two numbers on one screen contradicting each other, with nothing to
    say which is wrong.
    """
    model = IsoelectricPoint(sequence)
    steps = round((CHARGE_CURVE_PH_MAX - CHARGE_CURVE_PH_MIN) / CHARGE_CURVE_PH_STEP)
    return [
        {"ph": round(ph, 4), "net_charge": round(model.charge_at_pH(ph), 6)}
        for ph in (
            CHARGE_CURVE_PH_MIN + index * CHARGE_CURVE_PH_STEP
            for index in range(steps + 1)
        )
    ]


def _absorbance_0_1_percent(molar: float, molecular_weight_da: float) -> float:
    """A280 of a 1 g/L solution down a 1 cm path -- ProtParam's "Abs 0.1%".

    The molar coefficient divided by the mass. The **average** mass is the
    right one here and the monoisotopic mass is not: the quantity is defined
    per gram of bulk protein, and a gram of protein in a tube is the natural
    isotopic mixture, not the all-light-isotope species.
    """
    return round(molar / molecular_weight_da, 6)


def calculate_protein_properties(
    protein: str,
    *,
    half_life_context: str = "E. coli (in vivo)",
) -> dict[str, Any]:
    """Calculate ProtParam-style properties with explicit assumptions and limitations."""
    if half_life_context not in HALF_LIFE_CONTEXTS:
        raise ValueError(f"Unknown half-life context: {half_life_context}")
    sequence = "".join(str(protein or "").split()).upper().removesuffix("*")
    if "*" in sequence:
        raise ValueError("Internal stop symbols delimit distinct translation products. Select one uninterrupted protein/ORF before property analysis.")
    if not sequence:
        raise ValueError("Protein sequence is empty.")
    counts = Counter(sequence)
    unknown = sorted(set(sequence) - set(STANDARD_AMINO_ACIDS))
    composition = [
        {
            "amino_acid": amino_acid,
            "count": counts.get(amino_acid, 0),
            "percent": round(100 * counts.get(amino_acid, 0) / len(sequence), 4),
        }
        for amino_acid in STANDARD_AMINO_ACIDS
    ]
    if unknown:
        composition.extend(
            {
                "amino_acid": symbol,
                "count": counts[symbol],
                "percent": round(100 * counts[symbol] / len(sequence), 4),
            }
            for symbol in unknown
        )
        return {
            "status": "Partial — ambiguous amino acids present",
            "protein_length_aa": len(sequence),
            "sequence": sequence,
            "unknown_symbols": unknown,
            "amino_acid_composition": composition,
            "molecular_weight_da": None,
            "molecular_weight_kda": None,
            "molecular_weight_monoisotopic_da": None,
            "molecular_weight_monoisotopic_kda": None,
            "theoretical_pi": None,
            "net_charge_curve": None,
            "net_charge_at_ph_7": None,
            "atomic_composition": None,
            "extinction_coefficient_reduced_molar": None,
            "extinction_coefficient_disulfide_molar": None,
            "absorbance_0_1_percent_reduced": None,
            "absorbance_0_1_percent_disulfide": None,
            "estimated_half_life": None,
            "instability_index": None,
            "instability_interpretation": "Not assessable",
            "aliphatic_index": None,
            "gravy": None,
            "half_life_context": half_life_context,
            "limitations": [
                "One or more codons translated to an unknown amino acid. Composition is reported, but formula-dependent properties are not calculated from an incomplete sequence."
            ],
        }

    analysis = ProteinAnalysis(sequence)
    # Mole percentages for the Ikai formula, taken from exact counts rather than the
    # display-rounded composition above, so the reported index is exact.
    percentages = {
        amino_acid: 100 * counts.get(amino_acid, 0) / len(sequence)
        for amino_acid in STANDARD_AMINO_ACIDS
    }
    instability = analysis.instability_index()
    extinction_reduced, extinction_disulfide = analysis.molar_extinction_coefficient()
    average_mass = analysis.molecular_weight()
    monoisotopic_mass = ProteinAnalysis(sequence, monoisotopic=True).molecular_weight()
    charge_curve = _net_charge_curve(sequence)
    half_life_values = dict(zip(HALF_LIFE_CONTEXTS, _HALF_LIFE[sequence[0]], strict=True))
    return {
        "status": "Calculated",
        "protein_length_aa": len(sequence),
        "sequence": sequence,
        "unknown_symbols": [],
        "molecular_weight_da": round(average_mass, 6),
        "molecular_weight_kda": round(average_mass / 1000, 6),
        "molecular_weight_monoisotopic_da": round(monoisotopic_mass, 6),
        "molecular_weight_monoisotopic_kda": round(monoisotopic_mass / 1000, 6),
        "theoretical_pi": round(analysis.isoelectric_point(), 6),
        "net_charge_curve": charge_curve,
        "net_charge_at_ph_7": round(IsoelectricPoint(sequence).charge_at_pH(7.0), 6),
        "amino_acid_composition": composition,
        "atomic_composition": _atomic_composition(sequence),
        "extinction_coefficient_reduced_molar": extinction_reduced,
        "extinction_coefficient_disulfide_molar": extinction_disulfide,
        "absorbance_0_1_percent_reduced": _absorbance_0_1_percent(
            extinction_reduced, average_mass
        ),
        "absorbance_0_1_percent_disulfide": _absorbance_0_1_percent(
            extinction_disulfide, average_mass
        ),
        "estimated_half_life": half_life_values[half_life_context],
        "estimated_half_life_all_contexts": half_life_values,
        "half_life_context": half_life_context,
        "n_terminal_residue": sequence[0],
        "instability_index": round(instability, 6),
        "instability_interpretation": (
            "Predicted stable by the instability-index threshold (<40)"
            if instability < 40
            else "Predicted potentially unstable by the instability-index threshold (≥40)"
        ),
        "aliphatic_index": round(
            percentages["A"]
            + 2.9 * percentages["V"]
            + 3.9 * (percentages["I"] + percentages["L"]),
            6,
        ),
        "gravy": round(analysis.gravy(), 6),
        "value_interpretations": {
            "theoretical_pi": "Acidic pI (<7)" if analysis.isoelectric_point()<7 else "Basic pI (>7)" if analysis.isoelectric_point()>7 else "Neutral pI (7)",
            "gravy": "Hydrophilic average (GRAVY <0)" if analysis.gravy()<0 else "Hydrophobic average (GRAVY >0)" if analysis.gravy()>0 else "Balanced average (GRAVY =0)",
            "ranges": "GRAVY is an average on the Kyte–Doolittle scale (−4.5 to +4.5). Neither GRAVY nor pI has a universal good/optimal range for expression. Instability index <40 versus ≥40 is a sequence heuristic, not a shelf-life measurement.",
        },
        "assumptions": {
            "molecular_weight": "Average isotopic residue masses; unmodified single polypeptide.",
            "molecular_weight_monoisotopic": "Lightest isotope of each element; the species a high-resolution mass spectrometer resolves, not the bulk average.",
            "extinction_coefficient": "Water at 280 nm; reduced and all-paired-cystine limits; no other chromophores.",
            "absorbance_0_1_percent": "The molar coefficient per gram of bulk protein, so the average mass is used and not the monoisotopic mass. A 1 g/L solution down a 1 cm path.",
            "net_charge_curve": "The ionisation model that produced the reported pI, evaluated across pH 0-14; the curve crosses zero at that pI by construction.",
            "half_life": "N-end-rule estimate for the selected model context; not applicable to N-terminally modified proteins.",
            "instability_index": "Dipeptide-composition estimate; threshold 40 is predictive, not an experimental measurement.",
            "aliphatic_index": "Ikai composition formula using Ala, Val, Ile and Leu mole percentages.",
            "gravy": "Kyte–Doolittle hydropathy values averaged across residues.",
        },
        "limitations": [
            "Post-translational modifications, cofactors, oligomerization and experimental conditions are not modelled.",
            "Estimated half-life is context-dependent and is not a direct measurement of intracellular stability.",
            "The net-charge curve shares the pI's pKa set, so it inherits the pI's accuracy rather than confirming it. Side-chain pKa values shift in a folded protein; the curve is a sequence-derived estimate, not a titration.",
            "The theoretical pI depends on which published pKa set is used. Running the same equation over the same sequence with the EMBOSS set instead of the Bjellqvist set reported here moves the answer by up to a few tenths of a pH unit, in either direction, so treat the pI as good to a few tenths whatever its decimals suggest.",
            "The monoisotopic mass assumes no modification and no incomplete labelling; an observed mass that differs by a discrete amount is evidence of a modification, not of an error in this number.",
        ],
    }


def protein_analysis_pdf(
    sequence_name: str,
    protein: str,
    properties: dict[str, Any],
) -> bytes:
    """Create the standalone protein report with sequence-first ordering."""
    buffer = io.BytesIO()
    document = SimpleDocTemplate(
        buffer,
        pagesize=letter,
        pageCompression=0,
        rightMargin=0.55 * inch,
        leftMargin=0.55 * inch,
        topMargin=0.55 * inch,
        bottomMargin=0.55 * inch,
        title=f"{sequence_name} protein analysis",
        author="CloneOne",
    )
    styles = getSampleStyleSheet()
    styles.add(
        ParagraphStyle(
            name="CloneOneTitle",
            parent=styles["Title"],
            alignment=TA_CENTER,
            textColor=colors.HexColor("#145DA0"),
            spaceAfter=12,
        )
    )
    styles.add(
        ParagraphStyle(
            name="CloneOneSection",
            parent=styles["Heading2"],
            textColor=colors.HexColor("#145DA0"),
            spaceBefore=10,
            spaceAfter=6,
        )
    )
    story = [
        Paragraph(
            f"{escape(_pdf_safe_text(sequence_name or 'Protein'))} - Protein Sequence Analysis",
            styles["CloneOneTitle"],
        ),
        Paragraph("Protein sequence", styles["CloneOneSection"]),
        Preformatted(
            "\n".join(
                str(protein or "")[index : index + 80]
                for index in range(0, len(str(protein or "")), 80)
            ),
            styles["Code"],
        ),
        Spacer(1, 8),
        Paragraph("Length and properties", styles["CloneOneSection"]),
    ]
    rows = [
        ["Property", "Value", "Interpretation"],
        ["Protein length", properties.get("protein_length_aa", ""), "amino acids"],
        ["Status", properties.get("status", ""), "calculation status"],
        ["Molecular weight", properties.get("molecular_weight_kda", ""), "kDa; average isotopic masses"],
        ["Molecular weight - monoisotopic", properties.get("molecular_weight_monoisotopic_da", ""), "Da; lightest isotopes, for mass spectrometry"],
        ["Theoretical pI", properties.get("theoretical_pi", ""), "sequence-derived"],
        ["Net charge at pH 7.0", properties.get("net_charge_at_ph_7", ""), "e; from the pI's own ionisation model"],
        ["Atomic formula", (properties.get("atomic_composition") or {}).get("formula", ""), "unmodified polypeptide"],
        ["Extinction coefficient - reduced", properties.get("extinction_coefficient_reduced_molar", ""), "M^-1 cm^-1 at 280 nm"],
        ["Extinction coefficient - disulfides", properties.get("extinction_coefficient_disulfide_molar", ""), "M^-1 cm^-1 at 280 nm"],
        ["Abs 0.1% - reduced", properties.get("absorbance_0_1_percent_reduced", ""), "A280 of 1 g/L, 1 cm path"],
        ["Abs 0.1% - disulfides", properties.get("absorbance_0_1_percent_disulfide", ""), "A280 of 1 g/L, 1 cm path"],
        ["Estimated half-life", properties.get("estimated_half_life", ""), properties.get("half_life_context", "")],
        ["Instability index", properties.get("instability_index", ""), properties.get("instability_interpretation", "")],
        ["Aliphatic index", properties.get("aliphatic_index", ""), "Ikai composition formula"],
        ["GRAVY", properties.get("gravy", ""), "Kyte-Doolittle average"],
    ]
    rows = [[_pdf_safe_text(value) for value in row] for row in rows]
    table = Table(rows, colWidths=(1.75 * inch, 1.45 * inch, 4.55 * inch), repeatRows=1)
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#145DA0")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#CBD5E1")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F5F9FD")]),
                ("FONTSIZE", (0, 0), (-1, -1), 8),
                ("LEFTPADDING", (0, 0), (-1, -1), 5),
                ("RIGHTPADDING", (0, 0), (-1, -1), 5),
            ]
        )
    )
    story.append(table)
    story.append(Paragraph("Amino-acid composition", styles["CloneOneSection"]))
    composition = [["Residue", "Count", "Percent"]]
    composition.extend(
        [
            _pdf_safe_text(row.get("amino_acid", "")),
            _pdf_safe_text(row.get("count", "")),
            _pdf_safe_text(f"{row.get('percent', '')}%"),
        ]
        for row in properties.get("amino_acid_composition", [])
    )
    composition_table = Table(composition, colWidths=(1.5 * inch, 1.25 * inch, 1.25 * inch), repeatRows=1)
    composition_table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#145DA0")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#CBD5E1")),
                ("FONTSIZE", (0, 0), (-1, -1), 8),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F5F9FD")]),
            ]
        )
    )
    story.append(composition_table)
    atomic = properties.get("atomic_composition") or {}
    if atomic:
        story.append(Paragraph("Atomic composition report", styles["CloneOneSection"]))
        story.append(
            Paragraph(
                escape(
                    _pdf_safe_text(
                        f"Formula: {atomic.get('formula', '')}; total atoms: {atomic.get('total_atoms', '')}"
                    )
                ),
                styles["BodyText"],
            )
        )
    limitations = properties.get("limitations") or []
    assumptions = properties.get("assumptions") or {}
    story.append(Paragraph("Assumptions and limitations", styles["CloneOneSection"]))
    for value in [*assumptions.values(), *limitations]:
        story.append(Paragraph(f"- {escape(_pdf_safe_text(value))}", styles["BodyText"]))
    document.build(story)
    return buffer.getvalue()


def property_rows(properties: dict) -> list[dict]:
    atomic = properties.get("atomic_composition") or {}
    rows = [
        {"Property": "Protein length", "Value": properties.get("protein_length_aa"), "Unit / interpretation": "aa"},
        {"Property": "Molecular weight", "Value": properties.get("molecular_weight_kda"), "Unit / interpretation": "kDa; average isotopic masses"},
        {"Property": "Molecular weight — monoisotopic", "Value": properties.get("molecular_weight_monoisotopic_da"), "Unit / interpretation": "Da; lightest isotopes, for mass spectrometry"},
        {"Property": "Theoretical pI", "Value": properties.get("theoretical_pi"), "Unit / interpretation": "Sequence-derived"},
        {"Property": "Net charge at pH 7.0", "Value": properties.get("net_charge_at_ph_7"), "Unit / interpretation": "e; from the pI's own ionisation model"},
        {"Property": "Atomic formula", "Value": atomic.get("formula"), "Unit / interpretation": "Unmodified polypeptide"},
        {"Property": "Extinction coefficient — reduced", "Value": properties.get("extinction_coefficient_reduced_molar"), "Unit / interpretation": "M^-1 cm^-1 at 280 nm"},
        {"Property": "Extinction coefficient — disulfides", "Value": properties.get("extinction_coefficient_disulfide_molar"), "Unit / interpretation": "M^-1 cm^-1 at 280 nm"},
        {"Property": "Abs 0.1% — reduced", "Value": properties.get("absorbance_0_1_percent_reduced"), "Unit / interpretation": "A280 of 1 g/L, 1 cm path"},
        {"Property": "Abs 0.1% — disulfides", "Value": properties.get("absorbance_0_1_percent_disulfide"), "Unit / interpretation": "A280 of 1 g/L, 1 cm path"},
        {"Property": "Estimated half-life", "Value": properties.get("estimated_half_life"), "Unit / interpretation": properties.get("half_life_context")},
        {"Property": "Instability index", "Value": properties.get("instability_index"), "Unit / interpretation": properties.get("instability_interpretation")},
        {"Property": "Aliphatic index", "Value": properties.get("aliphatic_index"), "Unit / interpretation": "Ikai composition formula"},
        {"Property": "GRAVY", "Value": properties.get("gravy"), "Unit / interpretation": "Kyte–Doolittle average"},
    ]
    for row in rows:
        row["Value"] = "" if row["Value"] is None else str(row["Value"])
        interpretations=properties.get('value_interpretations',{})
        if row['Property']=='Theoretical pI': row['Unit / interpretation']=interpretations.get('theoretical_pi','Sequence-derived')
        if row['Property']=='GRAVY': row['Unit / interpretation']=interpretations.get('gravy','Kyte–Doolittle average')
    return rows


def atomic_rows(properties: dict) -> list[dict]:
    """Present elemental counts as a table rather than a JSON widget."""
    atomic = properties.get("atomic_composition") or {}
    counts = atomic.get("counts") or {}
    return [
        {"Element": element, "Count": counts[element]}
        for element in ("C", "H", "N", "O", "S")
        if element in counts
    ]


# -- what this module can say about its own method --------------------------
#
# Six numbers of four different kinds come back from one call, and the
# result labelled all of them "Calculated". A molecular weight is exact
# arithmetic; a half-life is somebody else's measurement of a different
# protein in a model system, looked up by one residue. Those are not the
# same claim and they are no longer labelled as though they were.
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Molecular weight, amino-acid composition, atomic composition "
                "and GRAVY were computed from the sequence."
            ),
            method=(
                "Residue and atom counts; GRAVY is the mean Kyte-Doolittle "
                "hydropathy over the whole sequence, and the aliphatic index "
                "is Ikai's composition formula"
            ),
            source_id="kyte_doolittle_1982",
            limitations=(
                "Exact for the sequence as given. The protein in a tube may "
                "carry modifications, cofactors or a cleaved signal peptide "
                "that the sequence does not show."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement="A theoretical isoelectric point was computed.",
            method="Titration of the ionisable groups using a published pKa set",
            source_id="expasy_protparam_2003",
            limitations=(
                "Theoretical: it assumes a pKa for each ionisable group and a "
                "fully unfolded chain. A measured pI commonly differs, because "
                "structure and modifications shift the real pKa values."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Molar extinction coefficients were computed, with and without "
                "disulfide bonds."
            ),
            method="Tryptophan, tyrosine and cystine counts at their published molar absorptivities",
            source_id="pace_1995",
            limitations=(
                "Assumes the protein is in water at 280 nm. The disulfide value "
                "assumes every cysteine is paired, which the sequence cannot "
                "establish."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement="An instability index was computed from dipeptide composition.",
            method="Guruprasad dipeptide instability weights, with the published threshold of 40",
            source_id="guruprasad_1990",
            limitations=(
                "An empirical index fitted to a small set of proteins of known "
                "stability. It is not a half-life, a melting temperature or a "
                "measure of how the protein behaves in any particular buffer."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "An estimated half-life was read from the N-end rule table for "
                "the protein's first residue."
            ),
            method=(
                "Table lookup keyed on the N-terminal residue alone, in "
                "mammalian reticulocytes, yeast and E. coli"
            ),
            source_id="bachmair_1986",
            limitations=(
                "This is a measurement of other proteins in three specific "
                "systems, not a measurement or a calculation of this one. It "
                "depends on one residue and ignores the rest of the sequence, "
                "and it only applies at all if that residue is really the "
                "protein's N-terminus after processing."
            ),
        ),
    ),
    source_ids=(
        "expasy_protparam_2003",
        "kyte_doolittle_1982",
        "ikai_1980",
        "pace_1995",
        "guruprasad_1990",
        "bachmair_1986",
        "gonda_1989",
    ),
)
