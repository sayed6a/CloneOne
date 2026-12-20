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

from cloneone.services import orf_analysis, translation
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


@pytest.mark.xfail(
    strict=True,
    reason=(
        "C-01: six-frame translation calls Biopython once per codon. "
        "When C-01 is fixed this test will pass; remove this marker in the "
        "same commit rather than relaxing the bound."
    ),
)
def test_six_frame_translation_does_not_translate_codon_by_codon():
    """Six-frame translation should cost the distinct codons, not the length.

    Measured before the fix: 11,996 calls for 6,000 bases -- exactly one per
    codon per frame, with no reuse at all between frames or within one.
    """

    document = wl.document(CALL_COUNT_LENGTH)

    with wl.count_translate_calls(translation) as calls:
        translation.six_frame_translation_result(document)

    assert calls[0] <= DISTINCT_CODON_WORK, (
        f"{calls[0]} Biopython translate calls for {CALL_COUNT_LENGTH} bases: "
        "the cost is growing with sequence length, not with distinct codons."
    )


@pytest.mark.xfail(
    strict=True,
    reason=(
        "C-01: ORF analysis calls Biopython once per codon, and more than "
        "once per base overall because candidates overlap. When C-01 is "
        "fixed this test will pass; remove this marker in the same commit."
    ),
)
def test_orf_analysis_does_not_translate_codon_by_codon():
    """ORF analysis should not re-translate shared codons for each candidate.

    Measured before the fix: 39,744 calls for 6,000 bases -- 6.6 calls per
    base, because overlapping candidates each translate the bases they share.
    """

    document = wl.document(CALL_COUNT_LENGTH)

    with wl.count_translate_calls(orf_analysis) as calls:
        orf_analysis.analyze_orfs(document)

    assert calls[0] <= DISTINCT_CODON_WORK, (
        f"{calls[0]} Biopython translate calls for {CALL_COUNT_LENGTH} bases: "
        "overlapping candidates are re-translating the bases they share."
    )


# -- the instrument itself ---------------------------------------------------


def test_the_call_counter_counts_and_restores():
    """A miscounting instrument would make the tests above meaningless.

    Checks the two things the instrument has to get right: that it sees calls
    at all and that it puts Biopython's own class back afterwards, including
    when the body raises.
    """

    before = translation.Seq

    with wl.count_translate_calls(translation) as calls:
        assert translation.Seq is not before
        translation.Seq("ATGAAATAG").translate(table=11)
        translation.Seq("ATG").translate(table=11)

    assert calls[0] == 2
    assert translation.Seq is before

    with pytest.raises(RuntimeError), wl.count_translate_calls(translation):
        raise RuntimeError("the class must come back anyway")

    assert translation.Seq is before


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
