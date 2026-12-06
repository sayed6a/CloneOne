"""Sequence-based solubility indicators for recombinant expression in E. coli.

Only published, closed-form models are implemented here, each with the source
that fixes its coefficients. Nothing in this module is a probability of soluble
expression, and nothing here reproduces a web service's own score.

Wilkinson-Harrison
------------------
Wilkinson and Harrison (1991) separated 81 proteins expressed in E. coli at
37 C by discriminant analysis and found two composition parameters carried the
separation: the turn-forming residue fraction (N, G, P, S) and the deviation of
the approximate charge average from 0.03. Their canonical variable is
``CV = sum(lambda_i * x_i)``, and a protein is called insoluble when CV exceeds
the discriminant CV'.

The revision by Davis, Elisee, Newham and Harrison (1999) fixes the
coefficients and the discriminant. Idicula-Thomas and Balaji (2005) restate it
as:

    CV  = 15.43 * (N + G + P + S) / n  -  29.56 * | ((R + K) - (D + E)) / n - 0.03 |
    CV' = 1.71

``CV - CV'`` positive predicts insoluble, negative predicts soluble.

The 1991 paper reads its *probability* of solubility off a figure, not a
formula, so no probability is reported here: the margin and the call are.

Solubility-Weighted Index
-------------------------
Bhandari, Gardner and Lim (2020) refined per-residue weights (starting from
normalized B-factors) against the solubility of 12 216 proteins expressed in
E. coli, and showed that the arithmetic mean of those weights predicts
solubility. Their own reference implementation also fits a logistic curve to
turn that index into a probability of solubility.

    SWI  = mean(weight[residue] for residue in sequence)
    P    = 1 / (1 + exp(-(81.0581 * SWI - 62.7775)))

Sources
-------
- Wilkinson DL, Harrison RG. Predicting the solubility of recombinant proteins
  in Escherichia coli. Bio/Technology 1991;9:443-448. (Original model, CV' = 1.15,
  charge parameter |approximate charge average - 0.03|; probability from Figure 2.)
- Davis GD, Elisee C, Newham DM, Harrison RG. New fusion protein systems designed
  to give soluble expression in Escherichia coli. Biotechnol Bioeng 1999;65:382-388.
  (Revised coefficients and CV' = 1.71.)
- Idicula-Thomas S, Balaji PV. Understanding the relationship between the primary
  structure of proteins and its propensity to be soluble on overexpression in
  Escherichia coli. Protein Sci 2005;14:582-592. (Restates the revised model with
  its coefficients, as used here.)
"""

from __future__ import annotations

from dataclasses import dataclass

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance

TURN_FORMING = ("N", "G", "P", "S")
POSITIVE = ("R", "K")
NEGATIVE = ("D", "E")
TURN_COEFFICIENT = 15.43
CHARGE_COEFFICIENT = 29.56
CHARGE_OFFSET = 0.03
DISCRIMINANT_1999 = 1.71
DISCRIMINANT_1991 = 1.15

CITATIONS = (
    "Wilkinson DL, Harrison RG. Bio/Technology 1991;9:443-448.",
    "Davis GD, Elisee C, Newham DM, Harrison RG. Biotechnol Bioeng 1999;65:382-388.",
    "Idicula-Thomas S, Balaji PV. Protein Sci 2005;14:582-592.",
)
LIMITATIONS = (
    (
        "Two composition parameters only: turn-forming residue fraction and charge average. "
        "The model carries no structural, host, vector, temperature or induction information."
    ),
    (
        "It was fitted to proteins expressed in Escherichia coli at 37 C. Another host, a lower "
        "temperature, a fusion partner or a chaperone changes the outcome and is not modelled."
    ),
    (
        "The 1991 paper reads its probability off a figure rather than a formula, so CloneOne "
        "reports the canonical variable and the resulting call, never a percentage."
    ),
)


# Bhandari BK, Gardner PP, Lim CS. Solubility-Weighted Index: fast and accurate
# prediction of protein solubility. Bioinformatics 2020;36(18):4691-4698.
# Values and logistic constants from the authors' reference implementation,
# SWI/swi.py in github.com/Gardner-BinfLab/SoDoPE_paper_2020.
SWI_WEIGHTS = {
    "A": 0.8356471476582918,
    "C": 0.5208088354857734,
    "D": 0.9079044671339564,
    "E": 0.9876987431418378,
    "F": 0.5849790194237692,
    "G": 0.7997168496420723,
    "H": 0.8947913996466419,
    "I": 0.6784124413866582,
    "K": 0.9267104557513497,
    "L": 0.6554221515081433,
    "M": 0.6296623675420369,
    "N": 0.8597433107431216,
    "P": 0.8235328714705341,
    "Q": 0.789434648348208,
    "R": 0.7712466317693457,
    "S": 0.7440908318492778,
    "T": 0.8096922697856334,
    "V": 0.7357837119163659,
    "W": 0.6374678690957594,
    "Y": 0.6112801822947587,
}
SWI_LOGISTIC_A = 81.0581
SWI_LOGISTIC_B = -62.7775
SWI_CITATIONS = (
    "Bhandari BK, Gardner PP, Lim CS. Bioinformatics 2020;36(18):4691-4698.",
    (
        "Reference implementation: SWI/swi.py in "
        "github.com/Gardner-BinfLab/SoDoPE_paper_2020 (weights and logistic constants)."
    ),
)
SWI_LIMITATIONS = (
    (
        "The index is the mean of per-residue weights: it has no structure, no host and no "
        "expression conditions in it, and it cannot say where in the sequence a problem lies."
    ),
    (
        "The weights were fitted to proteins expressed in Escherichia coli through the "
        "PSI:Biology pipeline; another host or protocol is outside the fit."
    ),
    (
        "The probability is the authors' logistic fit to that dataset, not a measured chance of "
        "soluble expression for your construct."
    ),
)


@dataclass(frozen=True)
class SolubilityIndex:
    """The Solubility-Weighted Index and the authors' logistic probability."""

    length: int
    index: float
    probability: float

    def rows(self) -> list[dict]:
        return [
            {
                "Measure": "Solubility-Weighted Index (SWI)",
                "Value": round(self.index, 4),
                "Basis": "Mean of the published per-residue weights",
            },
            {
                "Measure": "Probability of solubility",
                "Value": round(self.probability, 4),
                "Basis": (f"1 / (1 + exp(-({SWI_LOGISTIC_A} x SWI {SWI_LOGISTIC_B:+})))"),
            },
        ]


def solubility_weighted_index(sequence: str) -> SolubilityIndex:
    """The Solubility-Weighted Index of one protein sequence.

    Selenocysteine (U) is read as cysteine, as the reference implementation does.
    """
    import math

    cleaned = "".join(str(sequence or "").split()).upper().rstrip("*").replace("U", "C")
    if not cleaned:
        raise ValueError("Enter a protein sequence before calculating its solubility index.")
    unknown = sorted({residue for residue in cleaned if residue not in SWI_WEIGHTS})
    if unknown:
        raise ValueError(
            "The Solubility-Weighted Index is defined for the 20 standard amino acids; this "
            "sequence also contains " + ", ".join(unknown) + "."
        )
    index = sum(SWI_WEIGHTS[residue] for residue in cleaned) / len(cleaned)
    probability = 1 / (1 + math.exp(-(SWI_LOGISTIC_A * index + SWI_LOGISTIC_B)))
    return SolubilityIndex(length=len(cleaned), index=index, probability=probability)


@dataclass(frozen=True)
class SolubilityCall:
    """The revised Wilkinson-Harrison canonical variable and what it predicts."""

    length: int
    turn_fraction: float
    charge_average: float
    charge_term: float
    turn_term: float
    canonical_variable: float
    discriminant: float
    margin: float
    prediction: str

    def rows(self) -> list[dict]:
        """The calculation as a table, every term visible."""
        return [
            {
                "Term": "Turn-forming residues (N, G, P, S)",
                "Value": round(self.turn_fraction, 4),
                "Contribution": round(self.turn_term, 3),
                "Basis": f"{TURN_COEFFICIENT} x fraction of the sequence",
            },
            {
                "Term": "Charge average ((R+K) - (D+E)) / n",
                "Value": round(self.charge_average, 4),
                "Contribution": round(-self.charge_term, 3),
                "Basis": f"-{CHARGE_COEFFICIENT} x |charge average - {CHARGE_OFFSET}|",
            },
            {
                "Term": "Canonical variable (CV)",
                "Value": round(self.canonical_variable, 3),
                "Contribution": "",
                "Basis": "Sum of the two terms above",
            },
            {
                "Term": "CV - discriminant",
                "Value": round(self.margin, 3),
                "Contribution": "",
                "Basis": f"Discriminant CV' = {self.discriminant} (Davis et al. 1999)",
            },
        ]


def _fraction(sequence: str, residues) -> float:
    return sum(sequence.count(residue) for residue in residues) / len(sequence)


def wilkinson_harrison(sequence: str, *, discriminant: float = DISCRIMINANT_1999) -> SolubilityCall:
    """The revised Wilkinson-Harrison call for one protein sequence.

    ``sequence`` is one-letter amino acids; a terminal stop symbol is ignored.
    Raises ValueError for an empty sequence, because the model is a composition
    fraction and has nothing to divide by.
    """
    cleaned = "".join(str(sequence or "").split()).upper().rstrip("*")
    if not cleaned:
        raise ValueError("Enter a protein sequence before calculating its solubility call.")
    if any(residue not in "ACDEFGHIKLMNPQRSTVWY" for residue in cleaned):
        raise ValueError(
            "The Wilkinson-Harrison model is defined for the 20 standard amino acids; "
            "resolve ambiguous or non-standard symbols first."
        )
    turn_fraction = _fraction(cleaned, TURN_FORMING)
    charge_average = _fraction(cleaned, POSITIVE) - _fraction(cleaned, NEGATIVE)
    turn_term = TURN_COEFFICIENT * turn_fraction
    charge_term = CHARGE_COEFFICIENT * abs(charge_average - CHARGE_OFFSET)
    canonical = turn_term - charge_term
    margin = canonical - discriminant
    return SolubilityCall(
        length=len(cleaned),
        turn_fraction=turn_fraction,
        charge_average=charge_average,
        charge_term=charge_term,
        turn_term=turn_term,
        canonical_variable=canonical,
        discriminant=discriminant,
        margin=margin,
        prediction="Predicted insoluble" if margin > 0 else "Predicted soluble",
    )


def composition_indicators(sequence: str) -> list[dict]:
    """Composition and charge measures that solubility models are built from.

    These are the ten features the Protein-Sol model combines (Hebditch et al.
    2017): H, L and V composition, K-R, D+E, F+W+Y, length, absolute charge,
    fold propensity and sequence entropy. CloneOne reports the composition
    measures themselves. It does not reproduce Protein-Sol's score, because the
    paper gives the feature list and the fitting procedure but not the weights.
    """
    cleaned = "".join(str(sequence or "").split()).upper().rstrip("*")
    if not cleaned:
        return []
    import math

    counts = {residue: cleaned.count(residue) for residue in set(cleaned)}
    length = len(cleaned)
    entropy = -sum(
        (count / length) * math.log(count / length, 20) for count in counts.values() if count
    )
    rows = [
        {"Feature": "Length", "Value": length, "Note": "Residues, stop symbol excluded"},
        {
            "Feature": "Histidine (H)",
            "Value": round(_fraction(cleaned, "H"), 4),
            "Note": "Fraction of the sequence",
        },
        {
            "Feature": "Leucine (L)",
            "Value": round(_fraction(cleaned, "L"), 4),
            "Note": "Fraction of the sequence",
        },
        {
            "Feature": "Valine (V)",
            "Value": round(_fraction(cleaned, "V"), 4),
            "Note": "Fraction of the sequence",
        },
        {
            "Feature": "K - R",
            "Value": round(_fraction(cleaned, "K") - _fraction(cleaned, "R"), 4),
            "Note": "Lysine minus arginine fraction",
        },
        {
            "Feature": "D + E",
            "Value": round(_fraction(cleaned, NEGATIVE), 4),
            "Note": "Acidic fraction",
        },
        {
            "Feature": "F + W + Y",
            "Value": round(_fraction(cleaned, "FWY"), 4),
            "Note": "Aromatic fraction",
        },
        {
            "Feature": "Absolute charge average",
            "Value": round(abs(_fraction(cleaned, POSITIVE) - _fraction(cleaned, NEGATIVE)), 4),
            "Note": "|(R+K) - (D+E)| / n",
        },
        {
            "Feature": "Sequence entropy",
            "Value": round(entropy, 4),
            "Note": "Shannon entropy over the 20 amino acids, 0 to 1",
        },
    ]
    return rows


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "A solubility call was derived from amino-acid composition by "
                "the revised Wilkinson-Harrison discriminant."
            ),
            method=(
                "Canonical variable from the turn-forming fraction and the "
                "charge-average deviation, against the discriminant CV' = 1.71"
            ),
            source_id="davis_1999",
            limitations=(
                "Fitted to 81 proteins expressed in E. coli at 37 C. The margin "
                "and the call are reported; no probability is, because the "
                "original paper reads its probability off a figure rather than "
                "a formula. Outside recombinant E. coli expression the "
                "discriminant has no established meaning."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "A Solubility-Weighted Index and its logistic probability were "
                "computed from per-residue weights."
            ),
            method="Mean of per-residue SWI weights, then the published logistic curve",
            source_id="swi_2020",
            limitations=(
                "Weights were fitted against the solubility of 12,216 proteins "
                "expressed in E. coli. The probability is the model's, for that "
                "population, and is not a probability of soluble expression in "
                "any particular experiment."
            ),
        ),
    ),
    source_ids=(
        "wilkinson_harrison_1991",
        "davis_1999",
        "idicula_thomas_2005",
        "swi_2020",
    ),
)
