from __future__ import annotations

import re

from Bio.Seq import Seq

from .coordinates import from_ui_interval, to_ui_interval

__all__ = [
    "clean_dna",
    "from_ui_interval",
    "gc_percent",
    "reverse_complement",
    "to_ui_interval",
    "translate_dna",
]


def clean_dna(seq: str) -> str:
    return re.sub(r"[^ACGTN]", "", (seq or "").upper())


def gc_percent(seq: str) -> float:
    seq=clean_dna(seq).replace("N","")
    if not seq:
        return 0.0
    return 100.0*(seq.count("G")+seq.count("C"))/len(seq)


def reverse_complement(seq: str) -> str:
    return str(Seq(clean_dna(seq)).reverse_complement())


def translate_dna(seq: str, *, trim_partial: bool=True) -> str:
    seq=clean_dna(seq).replace("N","")
    if trim_partial:
        seq=seq[:len(seq)-(len(seq)%3)]
    if not seq:
        return ""
    return str(Seq(seq).translate())
