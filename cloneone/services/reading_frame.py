"""Does the cloned gene stay in frame with what the vector already encodes?

A restriction site is a sequence, not a boundary: cloning into one can add or
remove bases between an upstream leader and the gene. NcoI is the common
example — its CCATGG carries an ATG of its own, and in a vector that already
has a signal peptide, such as pET-26b(+)'s pelB, the gene can land one or two
bases out of frame.

This module reads a predicted construct and reports, in bases:

* which element drives translation (a signal peptide, a leader, a tag, or the
  gene's own start codon);
* where the first ATG after the ribosome binding site actually is, and whether
  it is the gene's;
* whether the gene is in that element's reading frame, and how many bases must
  be added at the junction if it is not;
* whether a stop codon falls between the start and the gene.

It calculates; it decides nothing. Adding the bases is the person's choice,
and the report says what each choice means.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field

START_CODON = "ATG"
STOPS = ("TAA", "TAG", "TGA")
# How far upstream of the gene an element may sit and still drive its frame.
DRIVER_WINDOW = 120
# How far upstream of a start codon a ribosome binding site may sit.
RBS_WINDOW = 40
DRIVER_TYPES = ("sig_peptide", "cds", "gene")
DRIVER_WORDS = ("signal", "leader", "pelb", "ompa", "tag", "fusion", "his", "thioredoxin", "mbp")
RBS_TYPES = ("rbs", "ribosome_binding_site")

IN_FRAME = "in frame"
SHIFTED = "frame shifted"
NO_DRIVER = "gene supplies its own start"
UNVERIFIED = "unverified"

FRAME_OK = "The gene continues the reading frame of {driver}."
FRAME_SHIFTED = (
    "The gene is {shift} base(s) out of {driver}'s reading frame. Adding {add} base(s) at the "
    "junction puts it back in frame."
)
NO_DRIVER_NOTE = (
    "No upstream coding element was found next to the junction, so the gene's own ATG is the "
    "start codon. Check that the ribosome binding site is at a workable distance from it."
)
ATG_NOT_GOI = (
    "The first ATG after the ribosome binding site is not the gene's: it is at {where}. "
    "Translation would begin there."
)
ATG_IN_SITE = (
    "That ATG is inside the {enzyme} recognition sequence added at the junction, not in the gene."
)
STOP_BETWEEN = (
    "A stop codon at base {position} falls between the start codon and the gene, in the same "
    "frame. Translation would end before the gene begins."
)
UNVERIFIED_NOTE = (
    "CloneOne could not place the gene in the predicted construct, so the reading frame was not "
    "checked. Review the junction by hand."
)
FRAME_SCOPE_NOTE = (
    "The reading-frame check reads the predicted construct: the element that drives translation, "
    "the first ATG after the ribosome binding site, and whether the gene continues that frame. "
    "It does not establish expression, folding or secretion."
)
PRIMER_ROUTE = (
    "The forward cloning primer carries them, between the recognition site and the annealing "
    "region, so the amplified product is already in frame."
)
INSERT_ROUTE = (
    "The insert you supply carries them, so the primer does not add a tail. Use this when the "
    "gene is synthesised or already has the bases. Either way the construct is the same."
)


@dataclass(frozen=True)
class FrameCheck:
    """What the junction does to the reading frame."""

    status: str
    bases_to_add: int = 0
    shift: int = 0
    driver_label: str = ""
    driver_start_1b: int | None = None
    rbs_label: str = ""
    rbs_start_1b: int | None = None
    first_atg_1b: int | None = None
    first_atg_is_gene: bool = False
    first_atg_note: str = ""
    stop_between_1b: int | None = None
    strand: int = 1
    messages: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        """True when nothing stands between the start codon and the gene."""

        return (
            self.status in {IN_FRAME, NO_DRIVER}
            and self.bases_to_add == 0
            and self.stop_between_1b is None
        )


def _reading_view(sequence: str, strand: int) -> tuple[str, Callable[[int], int]]:
    """The sequence as the ribosome reads it, and a map back to 1-based positions."""

    length = len(sequence)
    if strand >= 0:
        return sequence, lambda index: index + 1
    from sequence_utils import reverse_complement

    return reverse_complement(sequence), lambda index: length - index


def _feature_text(feature: Mapping[str, object]) -> str:
    return f"{feature.get('type', '')} {feature.get('label', '')}".casefold()


def _is_driver(feature: Mapping[str, object]) -> bool:
    kind = str(feature.get("type", "")).casefold()
    if kind in DRIVER_TYPES:
        return True
    return any(word in _feature_text(feature) for word in DRIVER_WORDS)


def _is_rbs(feature: Mapping[str, object]) -> bool:
    kind = str(feature.get("type", "")).casefold()
    return kind in RBS_TYPES or "ribosome binding" in _feature_text(feature)


def _reading_bounds(feature: Mapping[str, object], length: int, strand: int) -> tuple[int, int]:
    """A feature's start and end as offsets along the reading strand."""

    start = int(feature.get("start", 0) or 0)
    end = int(feature.get("end", 0) or 0)
    if strand >= 0:
        return start, end
    return length - end, length - start


def check_reading_frame(
    sequence: str,
    features: Sequence[Mapping[str, object]],
    *,
    insert_start: int | None,
    insert_end: int | None,
    junction_enzyme: str = "",
    gene_sequence: str = "",
) -> FrameCheck:
    """Report what the junction does to the gene's reading frame.

    ``insert_start`` and ``insert_end`` are the bounds of the whole inserted
    fragment, as the assembly engines report them. That fragment begins with
    whatever the digest left of the recognition site, so ``gene_sequence`` is
    used to find the gene's own first base inside it — the base whose frame
    actually matters.
    """

    sequence = str(sequence or "").upper()
    if not sequence or insert_start is None or insert_end is None:
        return FrameCheck(status=UNVERIFIED, messages=[UNVERIFIED_NOTE])
    if not 0 <= insert_start < insert_end <= len(sequence):
        return FrameCheck(status=UNVERIFIED, messages=[UNVERIFIED_NOTE])

    gene_begin = _locate_gene(sequence, insert_start, insert_end, gene_sequence)
    driver, strand = _find_driver(features, gene_begin, len(sequence))
    reading, to_1b = _reading_view(sequence, strand)
    length = len(sequence)
    gene_start, _gene_end = _reading_bounds(
        {"start": gene_begin, "end": insert_end}, length, strand
    )
    rbs = _find_rbs(features, driver, gene_start, length, strand)

    if driver is None:
        return _without_driver(reading, to_1b, gene_start, rbs, strand, length, junction_enzyme)

    driver_start, _driver_end = _reading_bounds(driver, length, strand)
    offset = gene_start - driver_start
    shift = offset % 3
    add = (3 - shift) % 3
    label = str(driver.get("label") or driver.get("type") or "the upstream element")
    messages = []
    if shift:
        messages.append(FRAME_SHIFTED.format(shift=shift, driver=label, add=add))
    else:
        messages.append(FRAME_OK.format(driver=label))

    first_atg, atg_note, is_gene = _first_start_codon(
        reading, rbs, driver_start, gene_start, junction_enzyme
    )
    if first_atg is not None and not is_gene and first_atg != driver_start:
        messages.append(ATG_NOT_GOI.format(where=f"base {to_1b(first_atg)}"))
        if atg_note:
            messages.append(atg_note)
    stop = _stop_between(reading, driver_start, gene_start)
    if stop is not None:
        messages.append(STOP_BETWEEN.format(position=to_1b(stop)))

    return FrameCheck(
        status=IN_FRAME if shift == 0 else SHIFTED,
        bases_to_add=add,
        shift=shift,
        driver_label=label,
        driver_start_1b=to_1b(driver_start),
        rbs_label=str((rbs or {}).get("label") or (rbs or {}).get("type") or ""),
        rbs_start_1b=to_1b(_reading_bounds(rbs, length, strand)[0]) if rbs else None,
        first_atg_1b=to_1b(first_atg) if first_atg is not None else None,
        first_atg_is_gene=is_gene,
        first_atg_note=atg_note,
        stop_between_1b=to_1b(stop) if stop is not None else None,
        strand=strand,
        messages=messages,
    )


def _locate_gene(sequence: str, insert_start: int, insert_end: int, gene: str) -> int:
    """Where the gene itself begins inside the inserted fragment.

    The fragment starts with the part of the recognition site the digest left
    behind, so its first base is usually not the gene's first base.
    """

    gene = str(gene or "").upper()
    if len(gene) >= 12:
        found = sequence.find(gene[:30], insert_start, insert_end + 30)
        if found >= 0:
            return found
    return insert_start


def _find_driver(
    features: Sequence[Mapping[str, object]], insert_start: int, length: int
) -> tuple[Mapping[str, object] | None, int]:
    """The coding element immediately upstream of the gene, and its strand."""

    best: Mapping[str, object] | None = None
    best_gap = DRIVER_WINDOW + 1
    best_strand = 1
    for feature in features:
        if not _is_driver(feature):
            continue
        strand = int(feature.get("strand", 1) or 1)
        start, end = _reading_bounds(feature, length, strand)
        gene_start, _ = _reading_bounds(
            {"start": insert_start, "end": insert_start}, length, strand
        )
        gap = gene_start - end
        if -DRIVER_WINDOW <= gap <= DRIVER_WINDOW and abs(gap) < best_gap and start < gene_start:
            best, best_gap, best_strand = feature, abs(gap), strand
    return best, best_strand


# The Shine-Dalgarno cores a bacterial ribosome binds, longest first, as they
# are written on the coding strand upstream of the start codon.
SHINE_DALGARNO = ("AGGAGGT", "AAGGAGG", "AGGAGG", "AAGGAG", "AGGAG", "GAGG", "AGGA")
# How far upstream of a start codon the binding site is looked for.
SD_WINDOW = 25


def ribosome_binding_site(
    sequence: str,
    features: Sequence[Mapping[str, object]] = (),
    *,
    before: int | None = None,
) -> tuple[int, int, str] | None:
    """Where the ribosome binds ahead of ``before``, and what says so.

    An annotated ribosome binding site is taken as given. Where there is
    none, a Shine-Dalgarno core is looked for in the bases just upstream of
    the start codon, which is what the frame of a bacterial construct turns
    on. Returns its half-open bounds and a label, or None.
    """

    text = str(sequence or "").upper()
    anchor = len(text) if before is None else max(0, min(int(before), len(text)))
    best = None
    for feature in features:
        if not _is_rbs(feature):
            continue
        start = int(feature.get("start") or 0)
        end = int(feature.get("end") or start)
        if end > anchor:
            continue
        if best is None or end > best[1]:
            label = str(feature.get("label") or "RBS")
            best = (start, end, label)
    if best is not None:
        return best
    window_from = max(0, anchor - SD_WINDOW)
    window = text[window_from:anchor]
    for core in SHINE_DALGARNO:
        found = window.rfind(core)
        if found >= 0:
            start = window_from + found
            return start, start + len(core), f"RBS {core}"
    return None


def _find_rbs(
    features: Sequence[Mapping[str, object]],
    driver: Mapping[str, object] | None,
    gene_start: int,
    length: int,
    strand: int,
) -> Mapping[str, object] | None:
    """The ribosome binding site that serves this start codon."""

    anchor = gene_start
    if driver is not None:
        anchor = _reading_bounds(driver, length, strand)[0]
    best = None
    best_gap = RBS_WINDOW + 1
    for feature in features:
        if not _is_rbs(feature):
            continue
        _start, end = _reading_bounds(feature, length, strand)
        gap = anchor - end
        if 0 <= gap <= RBS_WINDOW and gap < best_gap:
            best, best_gap = feature, gap
    return best


def _first_start_codon(
    reading: str,
    rbs: Mapping[str, object] | None,
    driver_start: int,
    gene_start: int,
    junction_enzyme: str,
) -> tuple[int | None, str, bool]:
    """The first ATG a ribosome meets after the binding site, and where it is."""

    begin = 0 if rbs is None else max(0, driver_start - RBS_WINDOW)
    index = reading.find(START_CODON, begin, gene_start + 3)
    if index < 0:
        return None, "", False
    if index == gene_start:
        return index, "", True
    note = ""
    if junction_enzyme and driver_start <= index < gene_start:
        from enzyme_data import ENZYMES

        site = str(ENZYMES.get(junction_enzyme, {}).get("site", "")).upper()
        if START_CODON in site and reading[index - 1 : index + 5].find(site) >= 0:
            note = ATG_IN_SITE.format(enzyme=junction_enzyme)
    return index, note, False


def _stop_between(reading: str, start: int, gene_start: int) -> int | None:
    """A stop codon in the driver's frame before the gene begins."""

    for position in range(start, gene_start - 2, 3):
        if reading[position : position + 3] in STOPS:
            return position
    return None


def _without_driver(
    reading: str,
    to_1b: Callable[[int], int],
    gene_start: int,
    rbs: Mapping[str, object] | None,
    strand: int,
    length: int,
    junction_enzyme: str,
) -> FrameCheck:
    """No upstream element: the gene's own ATG should be the first one."""

    first_atg, note, is_gene = _first_start_codon(
        reading, rbs, max(0, gene_start - RBS_WINDOW), gene_start, junction_enzyme
    )
    messages = [NO_DRIVER_NOTE]
    if first_atg is not None and not is_gene:
        messages.append(ATG_NOT_GOI.format(where=f"base {to_1b(first_atg)}"))
        if note:
            messages.append(note)
    return FrameCheck(
        status=NO_DRIVER,
        rbs_label=str((rbs or {}).get("label") or (rbs or {}).get("type") or ""),
        first_atg_1b=to_1b(first_atg) if first_atg is not None else None,
        first_atg_is_gene=is_gene,
        first_atg_note=note,
        strand=strand,
        messages=messages,
    )


def frame_rows(check: FrameCheck) -> list[dict[str, object]]:
    """The reading-frame finding as display rows."""

    rows = [
        {"Check": "Reading frame", "Finding": check.status},
        {
            "Check": "Translation driven by",
            "Finding": check.driver_label or "the gene's own start codon",
        },
        {
            "Check": "Ribosome binding site",
            "Finding": (
                f"{check.rbs_label} at base {check.rbs_start_1b}"
                if check.rbs_start_1b
                else "not annotated"
            ),
        },
        {
            "Check": "First ATG after the site",
            "Finding": (
                "the gene's own"
                if check.first_atg_is_gene
                else f"base {check.first_atg_1b}"
                if check.first_atg_1b
                else "none found"
            ),
        },
        {"Check": "Bases to add at the junction", "Finding": check.bases_to_add},
    ]
    if check.stop_between_1b is not None:
        rows.append(
            {"Check": "Stop codon before the gene", "Finding": f"base {check.stop_between_1b}"}
        )
    return rows


def frame_bases(count: int) -> str:
    """Filler bases that add no stop codon and keep the junction simple."""

    return {0: "", 1: "A", 2: "AA"}[int(count)]
