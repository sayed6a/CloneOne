from __future__ import annotations
import re
from Bio.Seq import Seq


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


def to_ui_interval(start: int, end: int) -> tuple[int,int]:
    """Convert internal 0-based half-open [start,end) to 1-based inclusive."""
    if start < 0 or end < start:
        raise ValueError("Invalid interval")
    return start+1, end


def from_ui_interval(start_1based: int, end_1based: int) -> tuple[int,int]:
    if start_1based < 1 or end_1based < start_1based:
        raise ValueError("Invalid interval")
    return start_1based-1, end_1based
