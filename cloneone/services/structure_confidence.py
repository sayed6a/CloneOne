"""What AlphaFold's per-residue confidence says about a construct, and what it does not.

AlphaFold reports a per-residue confidence, pLDDT, on a 0-100 scale. AlphaFold
DB stores it in the B-factor column of the model it serves, so reading a model
file gives one number per residue without any model being run here.

Two facts make that number useful to someone about to clone a construct, and a
third limits what may be said about it.

1. The AlphaFold paper bands pLDDT at 90, 70 and 50: above 90 the backbone and
   side chains are expected to be right, 70 to 90 the backbone is expected to be
   right, 50 to 70 is low confidence, and below 50 the authors warn the region
   "should not be interpreted" as structure.

2. Regions below 50 overlap strongly with intrinsic disorder. Ruff and Pappu
   (2021) set out both halves of that: the overlap is real and useful, and the
   predicted *coordinates* of such a region are not a conformation the protein
   adopts. A disordered terminus is the classic thing to truncate before
   expressing a protein in E. coli, and the classic substrate for host
   proteases, which is why it belongs in front of someone designing primers.

3. **pLDDT is not a solubility prediction and is not an expression yield.** It
   is a model's confidence in its own output. Nothing here converts it into a
   probability of anything, and no published coefficient is applied to it,
   because there is none to apply.

The segmentation thresholds below -- how long an ordered run has to be before
it is called a segment, and how short a dip may be before it stops breaking one
-- are **CloneOne's own display choices, not values from a paper**. They decide
where a reported boundary falls, so they are named here, reported beside the
result, and adjustable by the caller. The bands at 90, 70 and 50 are
AlphaFold's; everything else in this module is presentation.

Sources
-------
- Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure
  prediction with AlphaFold. Nature 2021;596(7873):583-589. (pLDDT and the
  confidence bands at 90, 70 and 50.)
- Varadi M, Anyango S, Deshpande M, et al. AlphaFold Protein Structure
  Database. Nucleic Acids Res 2022;50(D1):D439-D444. (Per-residue confidence
  served in the model's B-factor column.)
- Ruff KM, Pappu RV. AlphaFold and Implications for Intrinsically Disordered
  Proteins. J Mol Biol 2021;433(20):167208. (Low-confidence regions overlap
  disorder; their coordinates are not an adopted conformation.)
"""

from __future__ import annotations

from dataclasses import dataclass, field
from statistics import median

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance

#: AlphaFold's own bands, in descending order: the lower bound of each, and the
#: name AlphaFold DB gives it. These four are not CloneOne's to change.
CONFIDENCE_BANDS: tuple[tuple[float, str], ...] = (
    (90.0, "very high"),
    (70.0, "confident"),
    (50.0, "low"),
    (0.0, "very low"),
)
BAND_NAMES: tuple[str, ...] = tuple(name for _, name in CONFIDENCE_BANDS)

#: CloneOne's display choices for turning a per-residue profile into segments.
#: Not from a paper. Reported with every result and overridable per call.
ORDER_THRESHOLD = 70.0
MINIMUM_SEGMENT = 20
BRIDGE_GAP = 5

CITATIONS = (
    "Jumper J, Evans R, Pritzel A, et al. Nature 2021;596(7873):583-589.",
    "Varadi M, Anyango S, Deshpande M, et al. Nucleic Acids Res 2022;50(D1):D439-D444.",
    "Ruff KM, Pappu RV. J Mol Biol 2021;433(20):167208.",
)
LIMITATIONS = (
    (
        "pLDDT is AlphaFold's confidence in its own prediction. It is not a solubility "
        "prediction, not an aggregation prediction and not an expression yield, and no "
        "published coefficient turns it into one."
    ),
    (
        "A region below 50 is reported as probably disordered because low confidence and "
        "intrinsic disorder overlap; the predicted coordinates of such a region are not a "
        "conformation the protein adopts (Ruff and Pappu 2021)."
    ),
    (
        "The segment length, bridging gap and order threshold are CloneOne's display "
        "choices, not published values. They move the reported boundaries, so they travel "
        "with the result."
    ),
    (
        "A model covers the sequence it was built for. Affinity tags, linkers and cloning "
        "scars in your construct are not in it, and a boundary read off it is a starting "
        "point for design, not a validated construct."
    ),
)


def band_for(value: float) -> str:
    """The AlphaFold confidence band one pLDDT value falls in."""

    for lower, name in CONFIDENCE_BANDS:
        if value >= lower:
            return name
    return CONFIDENCE_BANDS[-1][1]


@dataclass(frozen=True)
class ResidueConfidence:
    """One residue of a model: where it sits in the sequence, and how sure the model is."""

    position: int
    residue: str
    confidence: float

    @property
    def band(self) -> str:
        return band_for(self.confidence)


@dataclass(frozen=True)
class OrderedSegment:
    """A run of residues the model is confident about. Positions are 1-based, inclusive."""

    start: int
    end: int
    mean_confidence: float

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def as_row(self) -> dict:
        return {
            "Segment": f"{self.start}-{self.end}",
            "Residues": self.length,
            "Mean pLDDT": round(self.mean_confidence, 1),
            "Band of the mean": band_for(self.mean_confidence),
        }


@dataclass(frozen=True)
class ConfidenceProfile:
    """A model's per-residue confidence, banded, segmented and summarised.

    Every threshold that produced the segments is carried in ``settings`` so
    that a result can be read, and disagreed with, without reading this file.
    """

    length: int
    mean_confidence: float
    median_confidence: float
    band_counts: dict[str, int]
    ordered_segments: tuple[OrderedSegment, ...]
    leading_low: int
    trailing_low: int
    settings: dict[str, float | int] = field(default_factory=dict)

    @property
    def band_fractions(self) -> dict[str, float]:
        if not self.length:
            return {name: 0.0 for name in BAND_NAMES}
        return {name: self.band_counts.get(name, 0) / self.length for name in BAND_NAMES}

    @property
    def ordered_span(self) -> tuple[int, int] | None:
        """First and last residue of the confident part, or None if there is none."""

        if not self.ordered_segments:
            return None
        return (self.ordered_segments[0].start, self.ordered_segments[-1].end)

    def band_rows(self) -> list[dict]:
        """The banding as a table, in AlphaFold's own order."""

        fractions = self.band_fractions
        return [
            {
                "Confidence band": name,
                "Residues": self.band_counts.get(name, 0),
                "Share of the model": f"{fractions[name] * 100:.1f}%",
            }
            for name in BAND_NAMES
        ]

    def notes(self) -> list[str]:
        """What a person designing a construct would want said out loud.

        Each line is an observation about the model with the threshold that
        produced it named. None of them is a recommendation to cut anything.
        """

        threshold = self.settings.get("order_threshold", ORDER_THRESHOLD)
        lines: list[str] = []
        if not self.length:
            return ["The model carries no per-residue confidence."]
        if not self.ordered_segments:
            lines.append(
                f"No run of at least {self.settings.get('minimum_segment', MINIMUM_SEGMENT)} "
                f"residues stays at or above pLDDT {threshold:g}. AlphaFold is not confident "
                "about any part of this model, so nothing here supports a boundary choice."
            )
            return lines
        if self.leading_low:
            lines.append(
                f"The first {self.leading_low} residues sit below pLDDT {threshold:g}. "
                "A low-confidence N-terminal stretch is often disordered, and disordered "
                "termini are a common target for truncation and a common substrate for host "
                "proteases. Whether to truncate is your call and needs testing."
            )
        if self.trailing_low:
            lines.append(
                f"The last {self.trailing_low} residues sit below pLDDT {threshold:g}. "
                "The same reading applies at the C-terminus, where it also bears on where a "
                "tag can be placed without sitting inside a folded region."
            )
        if len(self.ordered_segments) > 1:
            spans = ", ".join(f"{s.start}-{s.end}" for s in self.ordered_segments)
            lines.append(
                f"The confident part falls in {len(self.ordered_segments)} separate runs "
                f"({spans}), so this model does not describe one compact unit. Expressing a "
                "single domain is a different construct from expressing all of them."
            )
        span = self.ordered_span
        if span:
            lines.append(
                f"Residues {span[0]}-{span[1]} are the confident extent of the model. "
                "This is an observation about AlphaFold's confidence, not a validated "
                "construct boundary: it carries no tag, linker or cloning scar, and no "
                "experiment."
            )
        return lines


def profile_confidence(
    residues,
    *,
    order_threshold: float = ORDER_THRESHOLD,
    minimum_segment: int = MINIMUM_SEGMENT,
    bridge_gap: int = BRIDGE_GAP,
) -> ConfidenceProfile:
    """Band and segment a model's per-residue confidence.

    ``residues`` is a sequence of :class:`ResidueConfidence`, in the order the
    model reports them. The return carries the thresholds that produced it.

    A run of residues at or above ``order_threshold`` is a candidate segment.
    Two candidates separated by fewer than ``bridge_gap`` low residues are
    joined, so that a single dip does not split a domain in two. A candidate
    shorter than ``minimum_segment`` is dropped, so that a brief confident
    flicker inside a disordered tail is not reported as structure.
    """

    items = tuple(residues)
    for item in items:
        if not isinstance(item, ResidueConfidence):
            raise TypeError("profile_confidence takes ResidueConfidence records.")
        if not 0.0 <= item.confidence <= 100.0:
            raise ValueError(
                f"pLDDT is a 0-100 scale; residue {item.position} carries "
                f"{item.confidence}. A model whose B-factor column is not pLDDT "
                "must not be read as though it were."
            )
    if minimum_segment < 1:
        raise ValueError("A segment has to be at least one residue long.")
    if bridge_gap < 0:
        raise ValueError("A bridging gap cannot be negative.")

    settings: dict[str, float | int] = {
        "order_threshold": float(order_threshold),
        "minimum_segment": int(minimum_segment),
        "bridge_gap": int(bridge_gap),
    }
    if not items:
        return ConfidenceProfile(
            length=0,
            mean_confidence=0.0,
            median_confidence=0.0,
            band_counts={name: 0 for name in BAND_NAMES},
            ordered_segments=(),
            leading_low=0,
            trailing_low=0,
            settings=settings,
        )

    values = [item.confidence for item in items]
    band_counts = {name: 0 for name in BAND_NAMES}
    for item in items:
        band_counts[item.band] += 1

    # Index-space runs first, then bridge, then filter, then translate back to
    # the positions the model itself uses.
    ordered = [index for index, item in enumerate(items) if item.confidence >= order_threshold]
    runs: list[list[int]] = []
    for index in ordered:
        if runs and index == runs[-1][-1] + 1:
            runs[-1].append(index)
        else:
            runs.append([index])

    bridged: list[list[int]] = []
    for run in runs:
        if bridged and run[0] - bridged[-1][-1] - 1 < bridge_gap:
            bridged[-1] = list(range(bridged[-1][0], run[-1] + 1))
        else:
            bridged.append(run)

    segments = tuple(
        OrderedSegment(
            start=items[run[0]].position,
            end=items[run[-1]].position,
            mean_confidence=sum(items[i].confidence for i in run) / len(run),
        )
        for run in bridged
        if len(run) >= minimum_segment
    )

    leading_low = 0
    trailing_low = 0
    if segments:
        first = next(i for i, item in enumerate(items) if item.position == segments[0].start)
        last = next(i for i, item in enumerate(items) if item.position == segments[-1].end)
        leading_low = first
        trailing_low = len(items) - last - 1

    return ConfidenceProfile(
        length=len(items),
        mean_confidence=sum(values) / len(values),
        median_confidence=float(median(values)),
        band_counts=band_counts,
        ordered_segments=segments,
        leading_low=leading_low,
        trailing_low=trailing_low,
        settings=settings,
    )


PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "Per-residue confidence from an AlphaFold model was banded at "
                "AlphaFold's own thresholds of 90, 70 and 50."
            ),
            method="pLDDT bands as published with AlphaFold",
            source_id="jumper_2021",
            limitations=(
                "pLDDT is the model's confidence in its own prediction. It is not a "
                "solubility prediction, an aggregation prediction or an expression "
                "yield, and CloneOne applies no coefficient that would make it one."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MODEL_PREDICTION,
            statement=(
                "Low-confidence regions were reported as candidate disordered "
                "regions, and confident runs as the model's ordered extent."
            ),
            method=(
                "Runs at or above a stated pLDDT threshold, bridged across short dips "
                "and filtered by a stated minimum length"
            ),
            source_id="ruff_pappu_2021",
            limitations=(
                "The overlap between low confidence and intrinsic disorder is the "
                "published observation; the threshold, bridging gap and minimum length "
                "are CloneOne's display choices and travel with the result. The "
                "coordinates of a low-confidence region are not a conformation the "
                "protein adopts, and a boundary read off a model is not a validated "
                "construct."
            ),
        ),
    ),
    source_ids=("jumper_2021", "varadi_2022", "ruff_pappu_2021"),
)
