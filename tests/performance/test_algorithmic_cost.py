"""How much work does a calculation do, and does it grow with the input?

CloneOne had no performance measurement of any kind until December 2026, and
the cost of that shows in one place in particular: translation and ORF
analysis ask Biopython to translate **one codon at a time**. There are only 64
codons in unambiguous DNA, so nearly every one of those calls re-derives an
answer the program has already worked out, and the cost grows with the length
of the sequence rather than with the number of distinct codons in it.

The audit measured a 72x saving from memoising the per-codon call, with
byte-identical output. The register entry is C-01 in
``docs/audit/MASTER_AUDIT_REGISTER.md``; the measured baseline is in
``docs/benchmarks/PERFORMANCE_REPORT.md``.

These tests do not time anything they then assert on. Two of them count calls
into Biopython, which gives the same number on every machine. One pins peak
allocation. One compares a cost per base at two sizes, which cancels out the
speed of whatever is running it. That is deliberate: a performance test that
asserts "under 200 milliseconds" fails on a loaded runner and passes on a
quiet one, which makes it worse than no test.

**What these tests do not establish.** Nothing here says a result is correct.
The equivalence of the output is held by the science tests; if a change makes
these tests pass by computing something cheaper and wrong, those are what
catch it. These only answer "how much work", never "which answer".
"""

from __future__ import annotations

import pytest
from Bio.Seq import Seq

from cloneone.services import codon_translation, orf_analysis, translation
from cloneone.services.restriction_mapping import scan_restriction_sites

from . import workloads as wl

# A bound on the distinct work there is to do. Unambiguous DNA has 64 codons;
# the headroom covers partial trailing codons, ambiguity codes in other inputs
# and per-frame or per-genetic-code bookkeeping. Anything that caches by codon
# lands far under this. Anything that calls per codon blows straight past it.
DISTINCT_CODON_WORK = 200

# Length used by the call-counting tests. Big enough that a per-codon
# implementation is unmistakable -- 6 kb is about 12,000 codons across six
# frames -- and small enough to stay well under a second.
CALL_COUNT_LENGTH = 6_000


# -- cost that grows with length rather than with distinct work --------------


def test_six_frame_translation_does_not_translate_codon_by_codon():
    """Six-frame translation should cost the distinct codons, not the length.

    Before C-01 was fixed: 11,996 calls for 6,000 bases -- exactly one per
    codon per frame, with no reuse between frames or within one. After:
    64, the number of codons random unambiguous DNA actually contains.
    """

    document = wl.document(CALL_COUNT_LENGTH)

    wl.clear_codon_cache()
    with wl.count_translate_calls() as calls:
        translation.six_frame_translation_result(document)

    assert calls[0] <= DISTINCT_CODON_WORK, (
        f"{calls[0]} Biopython translate calls for {CALL_COUNT_LENGTH} bases: "
        "the cost is growing with sequence length, not with distinct codons."
    )


def test_orf_analysis_does_not_translate_codon_by_codon():
    """ORF analysis should not re-translate shared codons for each candidate.

    Before C-01 was fixed: 39,744 calls for 6,000 bases -- 6.6 calls per
    base, because overlapping candidates each translated the bases they
    share.
    """

    document = wl.document(CALL_COUNT_LENGTH)

    wl.clear_codon_cache()
    with wl.count_translate_calls() as calls:
        orf_analysis.analyze_orfs(document)

    assert calls[0] <= DISTINCT_CODON_WORK, (
        f"{calls[0]} Biopython translate calls for {CALL_COUNT_LENGTH} bases: "
        "overlapping candidates are re-translating the bases they share."
    )


def test_codon_work_does_not_grow_with_sequence_length():
    """Four times the sequence should not mean four times the translating.

    The two tests above would each pass on a cold cache even if the cost had
    merely been halved. This one pins the shape of the cost rather than its
    size: translating a 24 kb sequence must not cost materially more distinct
    work than a 6 kb one, because both contain the same 64 codons.
    """

    counts = []
    for length in (CALL_COUNT_LENGTH, CALL_COUNT_LENGTH * 4):
        document = wl.document(length)
        wl.clear_codon_cache()
        with wl.count_translate_calls() as calls:
            translation.six_frame_translation_result(document)
        counts.append(calls[0])

    short, long_ = counts
    assert long_ <= short + 16, (
        f"{short} translate calls for {CALL_COUNT_LENGTH:,} bases but {long_} "
        f"for {CALL_COUNT_LENGTH * 4:,}: cost is scaling with length again."
    )


# -- the instrument itself ---------------------------------------------------


def test_the_call_counter_counts_and_restores():
    """A miscounting instrument would make the tests above meaningless.

    Checks the three things it has to get right: that it sees calls made
    through any import path, that it still returns Biopython's own answer
    rather than swallowing it, and that it puts the original method back --
    including when the body raises, since leaving a counting wrapper installed
    would corrupt every test that ran afterwards.
    """

    before = Seq.translate

    with wl.count_translate_calls() as calls:
        assert Seq.translate is not before
        # Reached through a module's own import, not through the name above.
        assert str(Seq("ATGAAATAG").translate(table=11)) == "MK*"
        assert codon_translation.translate_codon.__wrapped__("ATG", 11) == "M"

    assert calls[0] == 2
    assert Seq.translate is before

    with pytest.raises(RuntimeError), wl.count_translate_calls():
        raise RuntimeError("the method must come back anyway")

    assert Seq.translate is before


# -- bounds that hold today and must keep holding ----------------------------


def test_orf_analysis_allocation_stays_proportional_to_length():
    """Peak allocation should stay near 0.5 kB per base.

    Measured: 4.18 MB for 8,000 bases, 522 bytes per base, and stable to
    within 3% across 2 kb, 4 kb, 8 kb and 16 kb. The ceiling here is roughly
    double that, which leaves room for interpreter differences while still
    catching anything that starts holding the whole analysis in memory at
    once.

    This is the quantity behind C-02: at the per-base rate measured for large
    inputs, the 25 Mbp ceiling the public deployment declares for this
    operation needs gigabytes for a single request.
    """

    length = 8_000
    document = wl.document(length)

    peak = wl.peak_bytes(lambda: orf_analysis.analyze_orfs(document))
    per_base = peak / length

    assert per_base <= 1_200, (
        f"{per_base:.0f} bytes allocated per base, against about 520 measured. "
        "Peak allocation is no longer proportional to the input."
    )


def test_restriction_scanning_stays_linear_in_length():
    """A 4x longer sequence should cost about 4x, not 16x.

    Restriction scanning is the one hot path that is already fast, because
    Biopython does the matching in C: about 0.49 microseconds per base, and
    sub-linear in practice as fixed costs are amortised. Nothing asserts an
    absolute duration here -- the assertion is the ratio between two per-base
    costs measured seconds apart in the same process, so a slow machine slows
    both sides equally and the ratio is unchanged.

    Both sizes are large enough that the measurement is not dominated by
    timer granularity, which is why the smaller one is 50 kb and not 1 kb.
    """

    small, large = 50_000, 200_000
    small_document = wl.document(small)
    large_document = wl.document(large)

    small_per_base = (
        wl.best_seconds(lambda: scan_restriction_sites(small_document, wl.ENZYMES)) / small
    )
    large_per_base = (
        wl.best_seconds(lambda: scan_restriction_sites(large_document, wl.ENZYMES)) / large
    )

    assert large_per_base <= small_per_base * 3, (
        f"per-base cost rose from {small_per_base * 1e6:.3f} to "
        f"{large_per_base * 1e6:.3f} microseconds between {small:,} and "
        f"{large:,} bases: scanning is no longer linear in length."
    )
