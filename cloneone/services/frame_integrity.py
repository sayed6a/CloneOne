"""Is the gene in the finished construct actually translated as intended?

This runs **after** ligation, on the construct that exists, and it changes
nothing: no base is added to it or taken from it. It reads the construct the
way a ribosome would and reports what it finds.

What is checked, in the order a ribosome meets it:

1. **The ribosome binding site.** The annotated site, or the Shine-Dalgarno
   core found upstream. Its distance to the start codon is reported: the
   spacing that works in *E. coli* is about 5-13 bases (Ringquist et al.,
   *Mol. Microbiol.* 6:1219, 1992; Chen et al., *Nucleic Acids Res.* 22:4953,
   1994), and anything outside that is said so rather than silently accepted.
2. **The start codon translation begins at.** The first initiator after the
   binding site — ATG, or GTG/TTG, which *E. coli* also initiates at. This is
   what makes two cloning sites differ: NdeI's CATATG supplies the ATG itself,
   while NcoI's CCATGG lands an ATG inside the site, ahead of the gene.
3. **Everything between that start codon and the gene**: the vector's own
   signal peptide or tag (pelB, OmpA, DsbA, His, GST, MBP, Strep, FLAG, …),
   each read in the frame the start codon sets, and any in-frame stop codon
   that would end translation before the gene begins.
4. **The gene itself**: whether its first base continues that frame, and
   whether the protein read from the construct contains the protein of the
   gene that was cloned. That last comparison is the end-to-end check — it
   passes only when every base between the start codon and the gene is in
   frame and stop-free.
5. **What follows the gene**: a C-terminal tag is only translated when the
   gene's own stop codon is not in the way and the tag continues the frame.

The result says what is wrong and what would fix it. Applying a fix is the
person's work, at the primer or insert stage, on a new construct.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.keyword_match import matches_keyword
from cloneone.services.method_sources import MethodProvenance

# Initiators E. coli uses, in the order they are preferred.
INITIATORS = ("ATG", "GTG", "TTG")
STOPS = ("TAA", "TAG", "TGA")
# How far ahead of the gene a start codon is looked for when no binding site
# was found: beyond this, an ATG is somewhere else's, not this gene's.
START_WINDOW = 300
# The Shine-Dalgarno to start-codon spacing that works in E. coli.
SPACING_MIN = 4
SPACING_MAX = 14

INTACT = "in frame"
SHIFTED = "frame shifted"
STOP_BEFORE_GENE = "stop codon before the gene"
NO_START = "no start codon"
GENE_NOT_FOUND = "gene not found"

# Vector elements worth naming, by what their annotation is called and by the
# protein they encode. The protein motifs are what the construct is read for
# when the vector's own annotations did not come with it.
SIGNAL_PEPTIDES = {
    "pelB": "MKYLLPTAAAGLLLLAAQPAMA",
    "OmpA": "MKKTAIAIAVALAGFATVAQA",
    "DsbA": "MKKIWLALAGLVLAFSASA",
    "PhoA": "MKQSTIALALLPLLFTPVTKA",
    "MalE": "MKIKTGARILALSALTTMMFSASALA",
    "STII": "MKKNIAFLLASMFVFSIATNAYA",
}
AFFINITY_TAGS = {
    "His6": "HHHHHH",
    "Strep-II": "WSHPQFEK",
    "FLAG": "DYKDDDDK",
    "Myc": "EQKLISEEDL",
    "HA": "YPYDVPDYA",
    "S-tag": "KETAAAKFERQHMDS",
    "T7-tag": "MASMTGGQQMG",
}
# Annotation words that name a fusion partner too long to match by motif.
PARTNER_WORDS = ("gst", "mbp", "maltose", "thioredoxin", "trx", "sumo", "nusa", "halotag")
# Tag names as vectors actually spell them. Keywords match at word edges, so
# "tag" alone misses pET-26b(+)'s own "6xHis" annotation - and that tag is the
# whole point of cloning into a pET vector's C-terminal end.
TAG_NAMES = (
    "his6",
    "6xhis",
    "8xhis",
    "10xhis",
    "hexahistidine",
    "polyhistidine",
    "his-tag",
    "histag",
    "strep",
    "strep-ii",
    "flag",
    "myc",
    "c-myc",
    "s-tag",
    "t7-tag",
    "avitag",
    "softag",
)
ELEMENT_WORDS = (
    *TAG_NAMES,
    "signal",
    "leader",
    "peptide",
    "tag",
    "fusion",
    "linker",
    "protease",
    "cleavage",
    "thrombin",
    "tev",
    "enterokinase",
    *PARTNER_WORDS,
)

SPACING_NOTE = (
    "The ribosome binding site is {spacing} bases from the start codon. In E. coli the spacing "
    "that works is about {low}-{high} bases."
)
NO_RBS_NOTE = (
    "No ribosome binding site was found upstream of the start codon: neither an annotated site "
    "nor a Shine-Dalgarno core. Translation initiation cannot be checked from the sequence alone."
)
NO_START_NOTE = (
    "No start codon was found between the ribosome binding site and the gene, so nothing "
    "initiates translation of this construct."
)
ALT_START_NOTE = (
    "Translation begins at {codon} at base {where}, not ATG. E. coli initiates at GTG and TTG, "
    "less efficiently than at ATG."
)
START_IN_GENE = "Translation begins at the gene's own start codon, at base {where}."
START_UPSTREAM = (
    "Translation begins at base {where}, {distance} bases before the gene: what is encoded "
    "between them is translated as part of the same protein."
)
SHIFT_NOTE = (
    "The gene is {shift} base(s) out of the frame translation begins in. It is not translated as "
    "the gene that was cloned."
)
SHIFT_ADVICE = (
    "Clone it again with {add} base(s) between the cloning site and the gene's first base — "
    "carried by the forward primer's tail, or by a synthesised insert. Nothing is changed in "
    "this construct."
)
SITE_ADVICE = (
    "A cloning site that supplies the start codon itself, such as NdeI's CATATG, avoids the "
    "shift that a site carrying its own ATG ahead of the gene creates, such as NcoI's CCATGG."
)
STOP_NOTE = (
    "A stop codon at base {where} falls in frame between the start codon and the gene. "
    "Translation ends before the gene begins."
)
ELEMENT_IN_FRAME = "{name} is translated in frame, {residues} residues before the gene."
ELEMENT_SHIFTED = "{name} is {shift} base(s) out of the frame translation begins in."
PROTEIN_MATCHES = "The protein read from the construct contains the cloned gene's protein in full."
PROTEIN_DIFFERS = (
    "The protein read from the construct does not contain the cloned gene's protein: {reason}"
)
GENE_NOT_FOUND_NOTE = (
    "The cloned gene was not found in this construct, so nothing could be checked. Supply the "
    "gene that went in, or check that the ligation produced what was intended."
)
C_TAG_STOPPED = (
    "{name} follows the gene, but the gene's own stop codon at base {where} ends translation "
    "before it. Remove the gene's terminal stop codon to translate into the tag."
)
C_TAG_IN_FRAME = "{name} follows the gene in frame and is translated with it."
C_TAG_SHIFTED = "{name} follows the gene but is {shift} base(s) out of its frame."
INTEGRITY_SCOPE = (
    "The integrity check reads this construct as a ribosome would: binding site, start codon, "
    "what is encoded before the gene, the gene's frame, and what follows it. It establishes "
    "neither expression nor secretion, and it changes nothing in the construct."
)

RBS_TYPES = ("rbs", "ribosome_binding_site")


def _is_rbs(feature: Mapping[str, object]) -> bool:
    text = f"{feature.get('label', '')} {feature.get('type', '')}".casefold()
    return str(feature.get("type", "")).casefold() in RBS_TYPES or "ribosome binding" in text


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


_COMPLEMENT = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")


def _reverse_complement(sequence: str) -> str:
    return sequence.upper().translate(_COMPLEMENT)[::-1]


def _translate(dna: str) -> str:
    """The protein of this DNA, read from its first base, stops as ``*``."""

    from Bio.Data import CodonTable

    table = CodonTable.unambiguous_dna_by_id[1]
    residues = []
    for index in range(0, len(dna) - 2, 3):
        codon = dna[index : index + 3]
        residues.append("*" if codon in table.stop_codons else table.forward_table.get(codon, "X"))
    return "".join(residues)


@dataclass(frozen=True)
class Element:
    """Something encoded between the start codon and the gene, or after it."""

    name: str
    start: int
    end: int
    in_frame: bool
    shift: int
    after_gene: bool = False
    source: str = "annotation"


@dataclass
class FrameIntegrity:
    """What a ribosome would make of this construct."""

    status: str
    strand: int = 1
    rbs: tuple[int, int, str] | None = None
    spacing: int | None = None
    start: int | None = None
    start_codon: str = ""
    gene_start: int | None = None
    gene_end: int | None = None
    shift: int = 0
    bases_to_add: int = 0
    filler: str = ""
    gene_keeps_stop: bool = False
    stop_before_gene: int | None = None
    elements: list[Element] = field(default_factory=list)
    protein: str = ""
    gene_protein_found: bool = False
    findings: list[str] = field(default_factory=list)
    advice: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        """True when the gene is translated as the gene that was cloned."""

        return self.status == INTACT and self.gene_protein_found


def _element_name(feature: Mapping[str, object]) -> str:
    label = str(feature.get("label") or feature.get("type") or "").strip()
    return label or "annotated element"


def _is_element(feature: Mapping[str, object]) -> bool:
    """Is this annotation a tag, a signal peptide or another coding element?

    The words are matched as words: "tag" names a tag, not the middle of
    "vintage", and "TAG" in a stop-codon note is not a fusion partner.
    """

    text = f"{feature.get('label', '')} {feature.get('type', '')}"
    if str(feature.get("type", "")).lower() == "sig_peptide":
        return True
    return matches_keyword(text, ELEMENT_WORDS)


def _find_gene(sequence: str, gene: str, features: Sequence[Mapping[str, object]]) -> tuple:
    """Where the cloned gene sits in this construct, and on which strand."""

    text = sequence.upper()
    gene = str(gene or "").upper()
    if gene:
        probe = gene[: min(len(gene), 45)]
        found = text.find(probe)
        if found >= 0:
            return found, found + len(gene), 1
        found = text.find(_reverse_complement(gene)[: min(len(gene), 45)])
        if found >= 0:
            return found, found + len(gene), -1
    marked = next((f for f in features if f.get("cloneone_goi")), None)
    if marked is not None:
        start = int(marked.get("start") or 0)
        return start, int(marked.get("end") or start), int(marked.get("strand") or 1)
    return None, None, 1


def _start_codon(reading: str, rbs_end: int | None, gene_start: int) -> tuple[int | None, str]:
    """The first initiator a ribosome meets before the gene begins."""

    begin = max(0, gene_start - START_WINDOW) if rbs_end is None else rbs_end
    # Translation begins at or before the gene's own first codon, never after.
    window_end = min(len(reading), gene_start + 3)
    if begin >= window_end:
        begin = max(0, window_end - 3)
    best: tuple[int, str] | None = None
    for codon in INITIATORS:
        index = reading.find(codon, begin, window_end)
        if index >= 0 and (best is None or index < best[0]):
            best = (index, codon)
    if best is None:
        index = reading.find("ATG", 0, gene_start + 3)
        return (index, "ATG") if index >= 0 else (None, "")
    return best


def _stop_between(reading: str, start: int, gene_start: int) -> int | None:
    """An in-frame stop codon between the start codon and the gene."""

    for index in range(start, gene_start - 2, 3):
        if reading[index : index + 3] in STOPS:
            return index
    return None


def _motif_elements(
    protein: str, start: int, gene_start: int, gene_end: int | None = None
) -> list[Element]:
    """Tags and signal peptides read from the protein, not from annotations.

    Looked for on both sides of the payload. A C-terminal tag the vector file
    never annotated is still a tag, and whether it is reached is exactly what
    the person cloning into a tagging vector wants to know.
    """

    found: list[Element] = []
    for name, motif in {**SIGNAL_PEPTIDES, **AFFINITY_TAGS}.items():
        at = protein.find(motif)
        if at < 0:
            continue
        element_start = start + at * 3
        element_end = element_start + len(motif) * 3
        if element_end <= gene_start:
            found.append(Element(name, element_start, element_end, True, 0, source="translation"))
        elif gene_end is not None and element_start >= gene_end:
            found.append(
                Element(name, element_start, element_end, True, 0, True, source="translation")
            )
    return found


def check_frame_integrity(
    sequence: str,
    features: Sequence[Mapping[str, object]] = (),
    *,
    gene_sequence: str = "",
    gene_protein: str = "",
) -> FrameIntegrity:
    """Read the finished construct and report what is translated, and how.

    ``sequence`` is the ligated construct, ``features`` its annotations and
    ``gene_sequence`` the gene that was cloned into it. Nothing is changed:
    the result says what is wrong and what would fix it next time.
    """

    text = str(sequence or "").upper()
    gene_start, gene_end, strand = _find_gene(text, gene_sequence, features)
    if gene_start is None:
        return FrameIntegrity(
            status=GENE_NOT_FOUND, findings=[GENE_NOT_FOUND_NOTE], advice=[INTEGRITY_SCOPE]
        )

    # Everything is read on the strand the gene is on, so one arithmetic serves
    # both: a minus-strand cassette is read from its own 5' end.
    reading = text if strand == 1 else _reverse_complement(text)
    length = len(text)

    def to_construct(index: int) -> int:
        return index if strand == 1 else length - index

    read_gene_start = gene_start if strand == 1 else length - gene_end
    read_gene_end = gene_end if strand == 1 else length - gene_start

    read_features = []
    for feature in features:
        f_start = int(feature.get("start") or 0)
        f_end = int(feature.get("end") or f_start)
        if strand == -1:
            f_start, f_end = length - f_end, length - f_start
        read_features.append((f_start, f_end, feature))

    result = FrameIntegrity(status=INTACT, strand=strand)
    result.gene_start, result.gene_end = gene_start, gene_end

    # The features are handed over with the coordinates they were mapped into,
    # not the construct's own: ``before`` is a reading-frame index, so a
    # minus-strand cassette would otherwise be measured against the wrong end
    # and pick up a site thousands of bases away.
    rbs = ribosome_binding_site(
        reading,
        [dict(feature, start=begin, end=finish) for begin, finish, feature in read_features],
        before=read_gene_start,
    )
    if rbs is not None:
        result.rbs = (to_construct(rbs[0]), to_construct(rbs[1]), rbs[2])
    else:
        result.findings.append(NO_RBS_NOTE)

    start, codon = _start_codon(reading, rbs[1] if rbs else None, read_gene_start)
    if start is None:
        result.status = NO_START
        result.findings.append(NO_START_NOTE)
        result.advice.append(INTEGRITY_SCOPE)
        return result
    result.start = to_construct(start)
    result.start_codon = codon
    if rbs is not None:
        result.spacing = start - rbs[1]
        if not SPACING_MIN <= result.spacing <= SPACING_MAX:
            result.findings.append(
                SPACING_NOTE.format(spacing=result.spacing, low=SPACING_MIN, high=SPACING_MAX)
            )
    if codon != "ATG":
        result.findings.append(ALT_START_NOTE.format(codon=codon, where=result.start + 1))
    if start == read_gene_start:
        result.findings.append(START_IN_GENE.format(where=result.start + 1))
    else:
        result.findings.append(
            START_UPSTREAM.format(where=result.start + 1, distance=read_gene_start - start)
        )

    # The frame the gene lands in, measured from the start codon itself.
    result.shift = (read_gene_start - start) % 3
    result.bases_to_add = (3 - result.shift) % 3
    if result.shift:
        result.status = SHIFTED
        result.findings.append(SHIFT_NOTE.format(shift=result.shift))
        filler = suggested_filler(reading, read_gene_start, result.bases_to_add)
        result.filler = filler
        result.advice.append(
            SHIFT_ADVICE.format(add=result.bases_to_add)
            + (f" {filler} would do, and makes no stop codon." if filler else "")
        )
        result.advice.append(SITE_ADVICE)

    stop = _stop_between(reading, start, read_gene_start)
    if stop is not None:
        result.stop_before_gene = to_construct(stop) + 1
        result.status = STOP_BEFORE_GENE
        result.findings.append(STOP_NOTE.format(where=result.stop_before_gene))

    # What is encoded between the start codon and the gene, and after it.
    protein = _translate(reading[start:])
    result.protein = protein.split("*", 1)[0] if "*" in protein else protein
    for f_start, f_end, feature in read_features:
        if not _is_element(feature):
            continue
        if f_end <= start or f_start >= read_gene_end:
            continue
        if start < f_start < read_gene_start or (f_start <= start and f_end > start):
            shift = (f_start - start) % 3
            result.elements.append(
                Element(
                    _element_name(feature),
                    to_construct(f_start),
                    to_construct(f_end),
                    shift == 0,
                    shift,
                )
            )
    for element in _motif_elements(result.protein, start, read_gene_start, read_gene_end):
        # An element the annotations already named is not named twice.
        if not any(
            element.name.lower() in known.name.lower()
            or known.name.lower() in element.name.lower()
            or (known.start < element.end and element.start < known.end)
            for known in result.elements
        ):
            result.elements.append(
                Element(
                    element.name,
                    to_construct(element.start),
                    to_construct(element.end),
                    True,
                    0,
                    # Which side of the payload it was found on, which is the
                    # whole difference between a fusion partner ahead of the
                    # gene and a tag after it.
                    element.after_gene,
                    source="translation",
                )
            )
    for element in result.elements:
        if element.in_frame:
            residues = max(0, (read_gene_start - start) // 3)
            result.findings.append(ELEMENT_IN_FRAME.format(name=element.name, residues=residues))
        else:
            result.findings.append(ELEMENT_SHIFTED.format(name=element.name, shift=element.shift))

    # Anything the vector encodes after the gene is only reached when the
    # gene's own stop codon is out of the way.
    gene_stop = reading[read_gene_end - 3 : read_gene_end] in STOPS
    result.gene_keeps_stop = gene_stop
    for f_start, f_end, feature in read_features:
        if not _is_element(feature) or f_start < read_gene_end:
            continue
        shift = (f_start - start) % 3
        name = _element_name(feature)
        result.elements.append(
            Element(name, to_construct(f_start), to_construct(f_end), shift == 0, shift, True)
        )
        if gene_stop:
            result.findings.append(C_TAG_STOPPED.format(name=name, where=read_gene_end - 2))
        elif shift:
            result.findings.append(C_TAG_SHIFTED.format(name=name, shift=shift))
        else:
            result.findings.append(C_TAG_IN_FRAME.format(name=name))

    # The end-to-end check: the gene's own protein, inside what is translated.
    wanted = str(gene_protein or "")
    if not wanted and gene_sequence:
        gene_dna = str(gene_sequence).upper()
        wanted = _translate(gene_dna).rstrip("*").split("*", 1)[0]
    if wanted:
        result.gene_protein_found = wanted in result.protein
        if result.gene_protein_found:
            result.findings.append(PROTEIN_MATCHES)
        else:
            reason = (
                "translation ends before it"
                if result.stop_before_gene
                else "the gene is read in another frame"
                if result.shift
                else "the translated protein differs from the gene's"
            )
            result.findings.append(PROTEIN_DIFFERS.format(reason=reason))
            if result.status == INTACT:
                result.status = SHIFTED
    result.advice.append(INTEGRITY_SCOPE)
    return result


def suggested_filler(sequence: str, gene_start: int, count: int) -> str:
    """Bases that would put the gene back in frame without making a stop.

    Nothing is added to the construct here: this is what to put between the
    cloning site and the gene when the construct is made again.
    """

    count = max(0, min(int(count), 2))
    if not count:
        return ""
    text = str(sequence or "").upper()
    before = text[max(0, gene_start - 2) : gene_start]
    after = text[gene_start : gene_start + 3]
    for candidate in _filler_candidates(count):
        joined = before + candidate + after
        if not any(joined[i : i + 3] in STOPS for i in range(len(joined) - 2)):
            return candidate
    return "G" * count


def _filler_candidates(count: int) -> list[str]:
    bases = "GCAT"
    if count == 1:
        return list(bases)
    return [first + second for first in bases for second in bases]


def integrity_rows(check: FrameIntegrity) -> list[dict]:
    """The findings as a table: what was read, and where."""

    def place(value: int | None) -> str:
        return f"base {value + 1:,}" if isinstance(value, int) else "—"

    rows = [
        {
            "What": "Ribosome binding site",
            "Where": f"{check.rbs[0] + 1:,}–{check.rbs[1]:,}" if check.rbs else "not found",
            "Reading": check.rbs[2] if check.rbs else "—",
        },
        {
            "What": "Start codon",
            "Where": place(check.start),
            "Reading": (
                f"{check.start_codon}"
                + (f" · {check.spacing} bases after the site" if check.spacing is not None else "")
            ),
        },
    ]
    for element in check.elements:
        rows.append(
            {
                "What": ("After the gene: " if element.after_gene else "") + element.name,
                "Where": f"{element.start + 1:,}–{element.end:,}",
                "Reading": "in frame" if element.in_frame else f"{element.shift} base(s) out",
            }
        )
    rows.append(
        {
            "What": "Cloned gene",
            "Where": (
                f"{check.gene_start + 1:,}–{check.gene_end:,}"
                if check.gene_start is not None
                else "not found"
            ),
            "Reading": "in frame" if not check.shift else f"{check.shift} base(s) out",
        }
    )
    rows.append(
        {
            "What": "Protein from the start codon",
            "Where": f"{len(check.protein):,} residues",
            "Reading": (
                "contains the cloned gene's protein"
                if check.gene_protein_found
                else "does not contain the cloned gene's protein"
            ),
        }
    )
    return rows


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "The finished construct was read in frame from its start codon "
                "and the translated product compared with the cloned gene."
            ),
            method=(
                "Reading-frame continuity, in-frame stop detection and "
                "end-to-end protein comparison on the construct as it exists"
            ),
            limitations=(
                "Nothing is added to or removed from the construct. A passing "
                "check says the sequence would be translated as intended, not "
                "that the protein is expressed or soluble."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.MOTIF_PREDICTION,
            statement=(
                "A ribosome binding site was located and its spacing to the start codon reported."
            ),
            method="Annotated site, or a Shine-Dalgarno core found upstream",
            source_id="chen_1994",
            limitations=(
                "Spacing of roughly 5-13 bases is what works in E. coli; a "
                "motif match is not evidence of translation-initiation "
                "activity."
            ),
        ),
    ),
    source_ids=("ringquist_1992", "chen_1994"),
)
