"""AGGRESCAN aggregation profiles, as the method's own papers define them.

The per-residue aggregation-propensity values (a3v) are the experimental scale
of de Groot et al. (2005), published as Additional File 1 of the AGGRESCAN
paper. The profile, the window rule, the virtual terminal residues, the hot-spot
definition and the derived areas are as described in Conchillo-Sole et al.
(2007) and the server's help file.

Nothing here predicts a yield or a probability: an aggregation "hot spot" is a
sequence-derived flag, to be confirmed experimentally.

Sources
-------
- Conchillo-Sole O, de Groot NS, Aviles FX, Vendrell J, Daura X, Ventura S.
  AGGRESCAN: a server for the prediction and evaluation of "hot spots" of
  aggregation in polypeptides. BMC Bioinformatics 2007;8:65.
  Additional File 1 holds the a3v scale; the help file fixes HST = -0.02.
- de Groot NS, Aviles FX, Vendrell J, Ventura S. Prediction of "hot spots" of
  aggregation in disease-linked polypeptides. BMC Structural Biology 2005;5:18.
  (The experimental scale the a3v values come from.)
"""

from __future__ import annotations

from dataclasses import dataclass, field

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance

# Additional File 1: relative experimental aggregation propensities of the 20
# natural amino acids, from mutants at the central position of the Central
# Hydrophobic Cluster of the amyloid-beta protein.
A3V = {
    "I": 1.822,
    "F": 1.754,
    "V": 1.594,
    "L": 1.380,
    "Y": 1.159,
    "W": 1.037,
    "M": 0.910,
    "C": 0.604,
    "A": -0.036,
    "T": -0.159,
    "S": -0.294,
    "P": -0.334,
    "G": -0.535,
    "K": -0.931,
    "H": -1.033,
    "Q": -1.231,
    "R": -1.240,
    "N": -1.302,
    "E": -1.412,
    "D": -1.836,
}
# The server's help file: the a3v of each amino acid weighted by its SwissProt
# frequency, averaged. Its current value is -0.02.
HOT_SPOT_THRESHOLD = -0.02
AGGREGATION_BREAKER = "P"
MINIMUM_HOT_SPOT = 5

CITATIONS = (
    (
        "Conchillo-Sole O, de Groot NS, Aviles FX, Vendrell J, Daura X, Ventura S. "
        "BMC Bioinformatics 2007;8:65."
    ),
    "de Groot NS, Aviles FX, Vendrell J, Ventura S. BMC Structural Biology 2005;5:18.",
)
LIMITATIONS = (
    (
        "The scale is experimental aggregation propensity measured at one position of one "
        "peptide; it carries no structure, no folding kinetics and no expression conditions."
    ),
    (
        "A hot spot is a sequence-derived flag for a region worth testing, not a prediction that "
        "the protein will aggregate, and not a yield."
    ),
    "Proline is treated as an aggregation breaker, so a hot spot never spans one.",
)


def window_size(length: int) -> int:
    """The window AGGRESCAN uses for a sequence of this length (paper, Processing)."""
    if length <= 75:
        return 5
    if length <= 175:
        return 7
    if length <= 300:
        return 9
    return 11


@dataclass(frozen=True)
class HotSpot:
    start: int  # 1-based, inclusive
    end: int  # 1-based, inclusive
    sequence: str
    a4v_average: float
    area: float  # HSA: area of the profile above HST inside the hot spot


@dataclass(frozen=True)
class AggregationProfile:
    sequence: str
    window: int
    a3v: list[float]
    a4v: list[float]
    hot_spots: list[HotSpot]
    a3v_sequence_average: float
    a4v_sequence_sum: float
    normalized_a4v_sequence_sum: float
    total_area: float
    area_above_threshold: float
    area_above_threshold_per_residue: float
    total_hot_spot_area: float
    total_hot_spot_area_per_residue: float
    normalized_hot_spots: float
    threshold: float = HOT_SPOT_THRESHOLD
    warnings: tuple[str, ...] = field(default=())

    def hot_spot_rows(self) -> list[dict]:
        return [
            {
                "Hot spot": index,
                "Start (1-based)": spot.start,
                "End (inclusive)": spot.end,
                "Residues": spot.end - spot.start + 1,
                "Sequence": spot.sequence,
                "a4v average": round(spot.a4v_average, 3),
                "Hot-spot area (HSA)": round(spot.area, 3),
            }
            for index, spot in enumerate(self.hot_spots, start=1)
        ]

    def summary_rows(self) -> list[dict]:
        return [
            {"Measure": "Number of hot spots (nHS)", "Value": len(self.hot_spots)},
            {
                "Measure": "Hot spots per 100 residues (NnHS)",
                "Value": round(self.normalized_hot_spots, 3),
            },
            {
                "Measure": "a3v sequence average (a3vSA)",
                "Value": round(self.a3v_sequence_average, 3),
            },
            {"Measure": "a4v sequence sum (a4vSS)", "Value": round(self.a4v_sequence_sum, 3)},
            {
                "Measure": "Normalized a4vSS per 100 residues (Na4vSS)",
                "Value": round(self.normalized_a4v_sequence_sum, 3),
            },
            {"Measure": "Total area of the profile (TA)", "Value": round(self.total_area, 3)},
            {
                "Measure": "Area above the threshold (AAT)",
                "Value": round(self.area_above_threshold, 3),
            },
            {
                "Measure": "AAT per residue (AATr)",
                "Value": round(self.area_above_threshold_per_residue, 4),
            },
            {"Measure": "Total hot-spot area (THSA)", "Value": round(self.total_hot_spot_area, 3)},
            {
                "Measure": "THSA per residue (THSAr)",
                "Value": round(self.total_hot_spot_area_per_residue, 4),
            },
        ]


def _trapezoid(values: list[float]) -> float:
    """Trapezoidal integration over unit residue spacing."""
    if len(values) < 2:
        return 0.0
    return sum((values[index] + values[index + 1]) / 2 for index in range(len(values) - 1))


def aggrescan(sequence: str) -> AggregationProfile:
    """The AGGRESCAN profile of one protein sequence.

    Raises ValueError for an empty sequence or a symbol outside the 20 natural
    amino acids, because the scale is defined for those only.
    """
    cleaned = "".join(str(sequence or "").split()).upper().rstrip("*")
    if not cleaned:
        raise ValueError("Enter a protein sequence before calculating its aggregation profile.")
    unknown = sorted({residue for residue in cleaned if residue not in A3V})
    if unknown:
        raise ValueError(
            "AGGRESCAN's scale covers the 20 natural amino acids; this sequence also contains "
            + ", ".join(unknown)
            + "."
        )

    length = len(cleaned)
    window = window_size(length)
    half = window // 2
    a3v = [A3V[residue] for residue in cleaned]

    # A virtual residue at each end carries the terminal charge: the N-terminal
    # one is the average a3v of the basic residues, the C-terminal one that of
    # the acidic residues.
    n_terminal = (A3V["K"] + A3V["R"]) / 2
    c_terminal = (A3V["D"] + A3V["E"]) / 2
    extended = [n_terminal, *a3v, c_terminal]

    # A window centred on each position that fits; the off-centre residues at
    # both ends take the first and last computed centre value.
    centres: dict[int, float] = {}
    for centre in range(half, len(extended) - half):
        values = extended[centre - half : centre + half + 1]
        residue_index = centre - 1  # back to 0-based indices of the real sequence
        if 0 <= residue_index < length:
            centres[residue_index] = sum(values) / window
    if not centres:  # a sequence shorter than the window still gets one value
        centres = {index: sum(extended) / len(extended) for index in range(length)}
    first = centres[min(centres)]
    last = centres[max(centres)]
    a4v = [centres.get(index, first if index < min(centres) else last) for index in range(length)]

    above = [value - HOT_SPOT_THRESHOLD for value in a4v]
    hot_spots: list[HotSpot] = []
    run: list[int] = []

    def close_run() -> None:
        if len(run) >= MINIMUM_HOT_SPOT:
            start, end = run[0], run[-1]
            inside = above[start : end + 1]
            hot_spots.append(
                HotSpot(
                    start=start + 1,
                    end=end + 1,
                    sequence=cleaned[start : end + 1],
                    a4v_average=sum(a4v[start : end + 1]) / (end - start + 1),
                    area=_trapezoid(inside),
                )
            )
        run.clear()

    for index, residue in enumerate(cleaned):
        if a4v[index] > HOT_SPOT_THRESHOLD and residue != AGGREGATION_BREAKER:
            run.append(index)
        else:
            close_run()
    close_run()

    total_hot_spot_area = sum(spot.area for spot in hot_spots)
    return AggregationProfile(
        sequence=cleaned,
        window=window,
        a3v=a3v,
        a4v=a4v,
        hot_spots=hot_spots,
        a3v_sequence_average=sum(a3v) / length,
        a4v_sequence_sum=sum(a4v),
        normalized_a4v_sequence_sum=sum(a4v) / length * 100,
        total_area=_trapezoid(above),
        area_above_threshold=_trapezoid([max(0.0, value) for value in above]),
        area_above_threshold_per_residue=_trapezoid([max(0.0, value) for value in above]) / length,
        total_hot_spot_area=total_hot_spot_area,
        total_hot_spot_area_per_residue=total_hot_spot_area / length,
        normalized_hot_spots=len(hot_spots) / length * 100,
    )


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "An aggregation profile and its hot spots were computed from "
                "the AGGRESCAN per-residue propensity scale."
            ),
            method=(
                "AGGRESCAN a3v scale, the published window rule, virtual "
                "terminal residues and the HST hot-spot threshold"
            ),
            source_id="aggrescan_2007",
            limitations=(
                "The scale is experimental, measured on mutants at the central "
                "position of one hydrophobic cluster. A hot spot is a "
                "sequence-derived flag, not a yield and not a probability, and "
                "has to be confirmed experimentally."
            ),
        ),
    ),
    source_ids=("aggrescan_2007", "de_groot_2005"),
)
