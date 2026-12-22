from cloneone.core.models import SequenceChange, SequenceRecord
from cloneone.core.sequence import (
    clean_dna,
    from_ui_interval,
    gc_percent,
    reverse_complement,
    to_ui_interval,
)


def test_sequence_core():
    assert clean_dna("atg ccc\n") == "ATGCCC"
    assert round(gc_percent("ATGC"),1) == 50.0
    assert reverse_complement("ATGC") == "GCAT"
    assert to_ui_interval(0,3)==(1,3)
    assert from_ui_interval(1,3)==(0,3)


def test_non_destructive_child():
    src=SequenceRecord("source","ATGAAA")
    ch=SequenceChange(3,6,"AAA","AAG","codon_optimization","host adaptation")
    dst=src.child(name="optimized",sequence="ATGAAG",changes=[ch])
    assert src.sequence=="ATGAAA"
    assert dst.parent_id==src.record_id
