"""Sequence helpers in the shared vocabulary layer.

These agree with ``cloneone.services`` on what an ambiguous base is and
what to do with it. They did not, and the disagreement was the dangerous
kind: an ambiguity code was deleted rather than refused, so the sequence
came back shorter than it went in and every coordinate after the deleted
base moved. Nothing in the application called these -- the desktop and
the web interface each have their own helpers -- but they are exported
from ``cloneone.core``, so the next caller would have inherited it.
"""

from __future__ import annotations

import re

from Bio.Seq import Seq

from .coordinates import from_ui_interval, to_ui_interval

__all__ = [
    "IUPAC_DNA",
    "clean_dna",
    "from_ui_interval",
    "gc_percent",
    "reverse_complement",
    "to_ui_interval",
    "translate_dna",
]

#: Every nucleotide code a DNA record may legitimately carry: the four
#: bases, the ten two- and three-way ambiguity codes, and N.
IUPAC_DNA = "ACGTRYKMSWBDHVN"

_NOT_DNA = re.compile(f"[^{IUPAC_DNA}]")


def clean_dna(seq: str) -> str:
    """Whitespace and anything that is not a nucleotide code, removed.

    Ambiguity codes are kept. Dropping them would shorten the sequence,
    and a sequence that changes length under cleaning takes every
    coordinate after the dropped base with it.
    """

    return _NOT_DNA.sub("", (seq or "").upper())


def gc_percent(seq: str) -> float:
    """The share of the sequence that is G or C, as a percentage.

    Ambiguous bases are counted in the denominator, which is the
    convention ``cloneone.services.sequence_composition`` documents and
    reports for a record. On a sequence that is half N this gives a lower
    bound rather than the GC of the part that happens to be known: GGGGNNNN
    reads as 50%, not 100%. Report the ambiguous count beside it, as
    ``composition`` does, so the number can be read for what it is.
    """

    seq = clean_dna(seq)
    if not seq:
        return 0.0
    return 100.0 * (seq.count("G") + seq.count("C")) / len(seq)


def reverse_complement(seq: str) -> str:
    """The reverse complement, ambiguity codes included.

    R and Y swap, as do K and M, B and V, D and H; S, W and N are their
    own complements. The length is always preserved.
    """

    return str(Seq(clean_dna(seq)).reverse_complement())


def translate_dna(seq: str, *, trim_partial: bool = True) -> str:
    """One residue per codon; an unresolvable codon becomes X.

    An ambiguous base is translated in place, never removed. Removing one
    would shift the reading frame and produce a protein for a sequence
    nobody supplied -- deleting the N from ATG-N-AAACCCGGG turns it into
    ATGAAACCCGGG and reads MKPG, where the sequence given actually reads
    MXTR.
    """

    seq = clean_dna(seq)
    if trim_partial:
        seq = seq[: len(seq) - (len(seq) % 3)]
    if not seq:
        return ""
    return str(Seq(seq).translate())
