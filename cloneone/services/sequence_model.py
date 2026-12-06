"""One sequence, its annotations, and the edits that change them.

Every view of a construct in CloneOne — the ring, the line, the bases — reads
this one record, so there is nothing to keep in step: an edit here is the edit
all three see. The model holds no Qt, so the coordinate arithmetic that matters
scientifically can be tested without a window.

Coordinates are CloneOne's own throughout: zero-based, end exclusive, on the
plus strand. A feature that crosses the origin of a circular molecule is held
as two parts, which is how the parsers deliver it and how GenBank writes it.
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any

from cloneone.core.contracts import MoleculeType, SequenceDocument

# Edits worth keeping; beyond this the oldest is dropped rather than letting a
# long session grow without bound.
MAX_HISTORY = 200
IUPAC_DNA = "ACGTUNRYSWKMBDHV"
_COMPLEMENT = str.maketrans("ACGTUNRYSWKMBDHVacgtunryswkmbdhv", "TGCAANYRSWMKVHDBtgcaanyrswmkvhdb")


def clean_bases(text: str) -> str:
    """The IUPAC bases in ``text``, upper case, with everything else dropped.

    Sequence arrives pasted from papers, spreadsheets and FASTA records, so
    digits, spaces and record headers are common. Dropping them is safe;
    silently accepting a letter that is not a base is not.
    """

    lines = [
        line
        for line in str(text or "").upper().splitlines()
        if not line.lstrip().startswith((">", ";"))
    ]
    return "".join(c for line in lines for c in line if c in IUPAC_DNA)


def reverse_complement(sequence: str) -> str:
    return str(sequence or "").translate(_COMPLEMENT)[::-1]


# The genetic codes a cloning bench actually reaches for, by NCBI number.
GENETIC_CODES = {
    1: "Standard",
    2: "Vertebrate mitochondrial",
    3: "Yeast mitochondrial",
    4: "Mould, protozoan and coelenterate mitochondrial",
    5: "Invertebrate mitochondrial",
    11: "Bacterial, archaeal and plant plastid",
    12: "Alternative yeast nuclear",
}


def translate(sequence: str, code: int = 1) -> str:
    """One residue per codon, through the NCBI table asked for.

    Which code applies is a property of where the DNA is expressed, not of the
    DNA, so it is given here rather than guessed. Table 1 is the standard code.

    An ambiguity code is resolved where it can only mean one residue and
    reported as X where it cannot. Leucine is CTN for every N, so CTN is
    L; TAR is a stop whichever base R stands for; NNN could be anything
    and is X. Reporting X for all of them was safe but wrong: it threw
    away a residue the sequence determines, and it disagreed with the two
    other translators in the project, which resolve them.
    """

    from Bio.Data import CodonTable

    try:
        CodonTable.unambiguous_dna_by_id[int(code)]
    except KeyError as problem:
        raise ValueError(f"There is no NCBI genetic code numbered {code}.") from problem
    # The ambiguous table of the same code. It carries identical entries for
    # all sixty-four plain codons and adds the ambiguous ones it can resolve,
    # stops included.
    table = CodonTable.ambiguous_dna_by_id[int(code)]
    text = str(sequence or "").upper().replace("U", "T")
    residues = []
    for index in range(0, len(text) - 2, 3):
        codon = text[index : index + 3]
        if codon in table.stop_codons:
            residues.append("*")
            continue
        try:
            residues.append(table.forward_table[codon])
        except (KeyError, CodonTable.TranslationError):
            # Either an ambiguity code spanning more than one residue, or
            # a character that is not a base at all.
            residues.append("X")
    return "".join(residues)


def _parts_of(feature: dict, length: int) -> list[dict]:
    """The feature's parts, clamped into the record, as plain dictionaries."""

    raw = feature.get("parts") or [{"start": feature.get("start", 0), "end": feature.get("end", 0)}]
    parts = []
    for part in raw:
        start = max(0, min(int(part.get("start", 0) or 0), length))
        end = max(start, min(int(part.get("end", 0) or 0), length))
        if end > start:
            parts.append({"start": start, "end": end})
    if not parts:
        start = max(0, min(int(feature.get("start", 0) or 0), length))
        parts = [{"start": start, "end": min(length, start + 1)}]
    return parts


def _bounds(parts: list[dict]) -> tuple[int, int]:
    return min(part["start"] for part in parts), max(part["end"] for part in parts)


def _order_parts(parts: list[dict], length: int, strand: int) -> list[dict]:
    """Sort, join what is now contiguous, and put a wrapped feature in reading order."""

    ordered = sorted(parts, key=lambda part: part["start"])
    merged: list[dict] = []
    for part in ordered:
        if merged and merged[-1]["end"] == part["start"]:
            merged[-1]["end"] = part["end"]
        else:
            merged.append(dict(part))
    wraps = len(merged) > 1 and merged[0]["start"] == 0 and merged[-1]["end"] == length
    if wraps:
        # The piece that runs up to the origin is read first on the plus
        # strand and last on the minus strand, which is the order the parsers
        # and GenBank both use.
        merged = [merged[-1], *merged[:-1]] if strand != -1 else merged
    return merged


class SequenceModel:
    """A construct that can be edited, with its annotations kept in step.

    The record it was opened from is never touched: ``document`` builds a new
    one from the current state, and ``original_sequence`` is kept so a session
    can always be compared with, or returned to, what was read from disk.
    """

    def __init__(self, document: SequenceDocument):
        self.name = str(document.name or "")
        self.genetic_code = 1
        self.molecule_type = document.molecule_type
        self.description = str(document.description or "")
        self.topology = "circular" if str(document.topology).lower() == "circular" else "linear"
        self.sequence = str(document.sequence or "").upper()
        self.original_sequence = self.sequence
        self.origin_offset = 0
        self._record_id = document.record_id
        self._source = document.source
        self._annotations = dict(document.annotations or {})
        self.features = self._normalise(document.features)
        self._original_features = deepcopy(self.features)
        self._undo: list[dict] = []
        self._redo: list[dict] = []
        self.edits: list[str] = []

    # -- the record --------------------------------------------------------

    def _normalise(self, features: Any) -> list[dict]:
        length = len(self.sequence)
        kept = []
        for feature in features or []:
            if str(feature.get("type") or "").lower() == "source":
                continue
            item = deepcopy(dict(feature))
            parts = _parts_of(item, length)
            strand = item.get("strand")
            item["strand"] = strand if strand in (1, -1) else 0
            item["parts"] = _order_parts(parts, length, item["strand"])
            item["start"], item["end"] = _bounds(item["parts"])
            kept.append(item)
        return kept

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def is_circular(self) -> bool:
        return self.topology == "circular"

    @property
    def is_modified(self) -> bool:
        return self.sequence != self.original_sequence or self.features != self._original_features

    def document(self) -> SequenceDocument:
        """A record of the construct as it stands, ready to save or export."""

        return SequenceDocument(
            name=self.name,
            sequence=self.sequence,
            molecule_type=self.molecule_type,
            topology=self.topology,
            source=self._source,
            record_id=self._record_id,
            description=self.description,
            features=deepcopy(self.features),
            annotations=dict(self._annotations),
        )

    def summary(self) -> str:
        unit = "aa" if self.molecule_type is MoleculeType.PROTEIN else "bp"
        parts = [f"{self.length:,} {unit}", self.topology]
        if self.origin_offset:
            parts.append(f"origin moved {self.origin_offset:,} {unit}")
        if self.is_modified:
            parts.append("edited")
        return " · ".join(parts)

    # -- history -----------------------------------------------------------

    def _state(self) -> dict:
        return {
            "sequence": self.sequence,
            "features": deepcopy(self.features),
            "topology": self.topology,
            "origin_offset": self.origin_offset,
        }

    def _restore(self, state: dict) -> None:
        self.sequence = state["sequence"]
        self.features = deepcopy(state["features"])
        self.topology = state["topology"]
        self.origin_offset = state["origin_offset"]

    def _push(self, what: str) -> None:
        self._undo.append(self._state())
        del self._undo[:-MAX_HISTORY]
        self._redo.clear()
        self.edits.append(what)
        del self.edits[:-MAX_HISTORY]

    @property
    def can_undo(self) -> bool:
        return bool(self._undo)

    @property
    def can_redo(self) -> bool:
        return bool(self._redo)

    def undo(self) -> bool:
        if not self._undo:
            return False
        self._redo.append(self._state())
        self._restore(self._undo.pop())
        if self.edits:
            self.edits.pop()
        return True

    def redo(self) -> bool:
        if not self._redo:
            return False
        self._undo.append(self._state())
        self._restore(self._redo.pop())
        return True

    # -- editing the sequence ---------------------------------------------

    def _clamp(self, position: int) -> int:
        return max(0, min(int(position), self.length))

    def insert(self, at: int, text: str) -> int:
        """Put bases in at ``at``; annotations move or grow with them.

        A feature that starts at or after the point moves along by the number
        of bases inserted. A feature the bases land inside grows by that many:
        the insertion is within it, so its end has moved.
        """

        bases = clean_bases(text)
        if not bases:
            return 0
        at = self._clamp(at)
        count = len(bases)
        self._push(f"Inserted {count:,} bp at {at + 1:,}")
        self.sequence = self.sequence[:at] + bases + self.sequence[at:]
        for feature in self.features:
            parts = []
            for part in feature["parts"]:
                start, end = part["start"], part["end"]
                if end <= at:
                    parts.append({"start": start, "end": end})
                elif start >= at:
                    parts.append({"start": start + count, "end": end + count})
                else:
                    parts.append({"start": start, "end": end + count})
            feature["parts"] = _order_parts(parts, self.length, feature["strand"])
            feature["start"], feature["end"] = _bounds(feature["parts"])
        return count

    def delete(self, start: int, end: int) -> int:
        """Take the bases from ``start`` to ``end`` out, and remap annotations.

        A feature left with nothing is removed rather than kept at coordinates
        that no longer describe anything.
        """

        start, end = sorted((self._clamp(start), self._clamp(end)))
        count = end - start
        if not count:
            return 0
        self._push(f"Deleted {count:,} bp at {start + 1:,}")
        self.sequence = self.sequence[:start] + self.sequence[end:]

        def shift(position: int) -> int:
            return position - min(max(position - start, 0), count)

        kept = []
        for feature in self.features:
            parts = []
            for part in feature["parts"]:
                low, high = shift(part["start"]), shift(part["end"])
                if high > low:
                    parts.append({"start": low, "end": high})
            if not parts:
                continue
            feature["parts"] = _order_parts(parts, self.length, feature["strand"])
            feature["start"], feature["end"] = _bounds(feature["parts"])
            kept.append(feature)
        self.features = kept
        return count

    def replace(self, start: int, end: int, text: str) -> int:
        """Swap the bases from ``start`` to ``end`` for ``text``, as one edit.

        A replacement is a deletion and an insertion, but it is one thing the
        reader did, so it is one step to undo and reads as one line of history.
        """

        start, end = sorted((self._clamp(start), self._clamp(end)))
        bases = clean_bases(text)
        depth = len(self._undo)
        self.delete(start, end)
        self.insert(start, bases)
        steps = len(self._undo) - depth
        if steps:
            # Keep the state from before the first of the two, drop the rest,
            # and say what happened once.
            del self._undo[depth + 1 :]
            del self.edits[-steps:]
            self.edits.append(
                f"Replaced {end - start:,} bp at {start + 1:,} with {len(bases):,} bp"
            )
        self._redo.clear()
        return len(bases)

    def set_genetic_code(self, code: int) -> None:
        """Which NCBI table the translations are read with.

        Nothing about the DNA changes, so this is not an edit; what it changes
        is what the frames and the coding checks say about it.
        """

        if int(code) not in GENETIC_CODES:
            raise ValueError(f"CloneOne does not offer the genetic code numbered {code}.")
        self.genetic_code = int(code)

    def set_topology(self, topology: str) -> None:
        wanted = "circular" if str(topology).lower() == "circular" else "linear"
        if wanted == self.topology:
            return
        self._push(f"Set topology to {wanted}")
        self.topology = wanted

    def set_origin(self, index: int) -> None:
        """Turn a circular molecule so that base ``index`` becomes base 1.

        The DNA is unchanged — a circle has no first base — but the numbering
        everything is reported in does change, so this is an edit like any
        other and can be undone.
        """

        if not self.is_circular:
            raise ValueError("Only a circular molecule has an origin to move.")
        length = self.length
        if not length:
            return
        index = int(index) % length
        if index == 0:
            return
        self._push(f"Moved the origin to base {index + 1:,}")
        self.sequence = self.sequence[index:] + self.sequence[:index]
        for feature in self.features:
            parts = []
            for part in feature["parts"]:
                start = (part["start"] - index) % length
                end = start + (part["end"] - part["start"])
                if end > length:
                    parts.append({"start": start, "end": length})
                    parts.append({"start": 0, "end": end - length})
                else:
                    parts.append({"start": start, "end": end})
            feature["parts"] = _order_parts(parts, length, feature["strand"])
            feature["start"], feature["end"] = _bounds(feature["parts"])
        self.origin_offset = (self.origin_offset + index) % length

    # -- annotations -------------------------------------------------------

    def add_feature(
        self,
        start: int,
        end: int,
        *,
        label: str = "",
        type: str = "misc_feature",  # GenBank's own word; noqa: A002 is for shadowing
        strand: int = 1,
        colour: str = "",
        description: str = "",
    ) -> int:
        """Annotate the region from ``start`` to ``end``; returns its index."""

        start, end = sorted((self._clamp(start), self._clamp(end)))
        if end == start:
            raise ValueError("An annotation needs at least one base.")
        self._push(f"Added {label or type} at {start + 1:,}–{end:,}")
        feature = {
            "type": str(type or "misc_feature"),
            "label": str(label or type or "feature"),
            "start": start,
            "end": end,
            "strand": strand if strand in (1, -1) else 0,
            "parts": [{"start": start, "end": end}],
            "qualifiers": {"label": [str(label)]} if label else {},
            "created_by": "cloneone",
        }
        if colour:
            feature["colour"] = str(colour)
        if description:
            feature["description"] = str(description)
        self.features.append(feature)
        return len(self.features) - 1

    def remove_feature(self, index: int) -> None:
        if not 0 <= index < len(self.features):
            raise IndexError("No annotation at that position in the list.")
        feature = self.features[index]
        self._push(f"Deleted {feature.get('label') or feature.get('type') or 'annotation'}")
        del self.features[index]

    def update_feature(self, index: int, **changes: Any) -> None:
        """Change a feature's name, type, colour, strand or coordinates."""

        if not 0 <= index < len(self.features):
            raise IndexError("No annotation at that position in the list.")
        feature = self.features[index]
        self._push(f"Edited {feature.get('label') or feature.get('type') or 'annotation'}")
        for key in ("label", "type", "colour", "description"):
            if key in changes:
                feature[key] = str(changes[key])
        if changes.get("label"):
            feature.setdefault("qualifiers", {})["label"] = [str(changes["label"])]
        if "strand" in changes:
            strand = changes["strand"]
            feature["strand"] = strand if strand in (1, -1) else 0
            feature["parts"] = _order_parts(feature["parts"], self.length, feature["strand"])
        if "start" in changes or "end" in changes:
            start = self._clamp(changes.get("start", feature["start"]))
            end = self._clamp(changes.get("end", feature["end"]))
            start, end = sorted((start, end))
            if end == start:
                raise ValueError("An annotation needs at least one base.")
            feature["parts"] = [{"start": start, "end": end}]
        feature["start"], feature["end"] = _bounds(feature["parts"])

    def feature_sequence(self, index: int) -> str:
        """The bases of a feature, read on its own strand and joined in order."""

        if not 0 <= index < len(self.features):
            return ""
        feature = self.features[index]
        pieces = [self.sequence[part["start"] : part["end"]] for part in feature["parts"]]
        if feature["strand"] == -1:
            return reverse_complement("".join(pieces))
        return "".join(pieces)

    def features_at(self, position: int) -> list[int]:
        """Which annotations cover this base, innermost first."""

        position = self._clamp(position)
        hits = [
            index
            for index, feature in enumerate(self.features)
            if any(part["start"] <= position < part["end"] for part in feature["parts"])
        ]
        return sorted(
            hits, key=lambda index: self.features[index]["end"] - self.features[index]["start"]
        )

    # -- reading it --------------------------------------------------------

    def region(self, start: int, end: int) -> str:
        start, end = sorted((self._clamp(start), self._clamp(end)))
        return self.sequence[start:end]

    def find(self, query: str) -> list[dict]:
        """Where a motif sits, on either strand, wrapping the origin if circular."""

        from cloneone.services.feature_coordinates import sequence_occurrences

        bases = clean_bases(query)
        if not bases:
            return []
        return sequence_occurrences(self.sequence, bases, circular=self.is_circular)

    def six_frames(self, start: int | None = None, end: int | None = None) -> list[dict]:
        """The six reading frames of the whole construct or of one region.

        ``offset`` is where the frame's first codon begins in plus-strand
        coordinates, so a residue can always be put back onto the sequence.
        """

        low = 0 if start is None else self._clamp(start)
        high = self.length if end is None else self._clamp(end)
        low, high = sorted((low, high))
        window = self.sequence[low:high]
        rows = []
        for frame in (1, 2, 3):
            offset = frame - 1
            rows.append(
                {
                    "frame": f"+{frame}",
                    "strand": 1,
                    "offset": low + offset,
                    "protein": translate(window[offset:], self.genetic_code),
                }
            )
        reverse = reverse_complement(window)
        for frame in (1, 2, 3):
            offset = frame - 1
            rows.append(
                {
                    "frame": f"-{frame}",
                    "strand": -1,
                    "offset": low + offset,
                    "protein": translate(reverse[offset:], self.genetic_code),
                }
            )
        return rows

    def cds_checks(self) -> list[dict]:
        """What editing has done to the coding features, stated plainly.

        A coding sequence whose length is no longer a multiple of three has had
        its reading frame shifted, and one that has gained a stop codon part
        way through no longer makes the protein it is named for. Both are
        reported rather than left for the reader to notice.
        """

        rows = []
        for index, feature in enumerate(self.features):
            if str(feature.get("type") or "").lower() not in ("cds", "gene"):
                continue
            bases = self.feature_sequence(index)
            protein = translate(bases, self.genetic_code)
            internal = protein[:-1].count("*") if protein.endswith("*") else protein.count("*")
            rows.append(
                {
                    "index": index,
                    "label": feature.get("label") or feature.get("type"),
                    "length": len(bases),
                    "in_frame": len(bases) % 3 == 0,
                    "internal_stops": internal,
                    "protein": protein,
                }
            )
        return rows

    def warnings(self) -> list[str]:
        """One sentence for each coding feature an edit has broken."""

        messages = []
        for row in self.cds_checks():
            if not row["in_frame"]:
                messages.append(
                    f"{row['label']} is {row['length']:,} bp, which is not a whole number of "
                    "codons: its reading frame has shifted."
                )
            elif row["internal_stops"]:
                stops = row["internal_stops"]
                messages.append(
                    f"{row['label']} now has {stops} stop codon{'s' if stops > 1 else ''} "
                    "before its end."
                )
        return messages
