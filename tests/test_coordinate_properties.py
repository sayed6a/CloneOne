"""Generative properties of the coordinate conversions.

CloneOne keeps two coordinate systems on purpose: 0-based half-open
internally, because that is what slicing and interval arithmetic want, and
1-based inclusive in the interface, because that is what a molecular biologist
reads. Every position the program reports has crossed that boundary. An
off-by-one here is not a cosmetic defect -- it moves a reported ORF, a
restriction site or a variant by one base, in a direction nothing downstream
can detect.

``tests/test_coordinates_v2136.py`` checks worked examples. This file states
the conversions as properties over the whole range, which is the part of H-02
concerning ``cloneone/core/coordinates.py``.

One boundary is recorded here as a strict ``xfail`` rather than asserted: the
two representations are not isomorphic, because 1-based inclusive has no way
to write an empty interval. See ``TestTheEmptyInterval``.
"""

from __future__ import annotations

import pytest
from hypothesis import given
from hypothesis import strategies as st

from cloneone.core.coordinates import SequenceInterval, from_ui_interval, to_ui_interval

positions = st.integers(min_value=0, max_value=10_000)
lengths = st.integers(min_value=1, max_value=10_000)


@st.composite
def non_empty_internal(draw):
    """A 0-based half-open interval containing at least one base."""
    start = draw(positions)
    end = draw(st.integers(min_value=start + 1, max_value=start + 5_000))
    return start, end


@st.composite
def bounded_interval(draw):
    """A non-wrapping interval and a sequence long enough to hold it."""
    start, end = draw(non_empty_internal())
    length = draw(st.integers(min_value=end, max_value=end + 1_000))
    return start, end, length


@st.composite
def wrapping_interval(draw):
    """An interval that runs off the end of a circular sequence and back."""
    length = draw(st.integers(min_value=2, max_value=5_000))
    start = draw(st.integers(min_value=1, max_value=length - 1))
    end = draw(st.integers(min_value=0, max_value=start))
    return start, end, length


class TestTheRoundTripIsTheIdentity:
    @given(non_empty_internal())
    def test_internal_to_ui_and_back(self, interval):
        start, end = interval
        assert from_ui_interval(*to_ui_interval(start, end)) == (start, end)

    @given(st.integers(min_value=1, max_value=10_000), st.integers(min_value=0, max_value=5_000))
    def test_ui_to_internal_and_back(self, start_1based, extra):
        end_1based = start_1based + extra
        assert to_ui_interval(*from_ui_interval(start_1based, end_1based)) == (
            start_1based,
            end_1based,
        )

    @given(non_empty_internal())
    def test_the_number_of_bases_is_the_same_in_both_systems(self, interval):
        start, end = interval
        ui_start, ui_end = to_ui_interval(start, end)
        assert (end - start) == (ui_end - ui_start + 1)

    @given(non_empty_internal())
    def test_the_first_base_keeps_its_identity(self, interval):
        # Base at internal index `start` is base number `start + 1`. The whole
        # convention is this one sentence; it is worth asserting directly.
        start, end = interval
        assert to_ui_interval(start, end)[0] == start + 1


class TestInvalidIntervalsAreRefused:
    @given(st.integers(min_value=-10_000, max_value=-1), positions)
    def test_a_negative_start_is_refused(self, start, end):
        with pytest.raises(ValueError):
            to_ui_interval(start, end)

    @given(non_empty_internal())
    def test_an_inverted_internal_interval_is_refused(self, interval):
        start, end = interval
        with pytest.raises(ValueError):
            to_ui_interval(end, start)

    @given(st.integers(min_value=-10_000, max_value=0), positions)
    def test_a_ui_interval_starting_below_one_is_refused(self, start, end):
        with pytest.raises(ValueError):
            from_ui_interval(start, end)

    @given(st.integers(min_value=2, max_value=10_000))
    def test_an_inverted_ui_interval_is_refused(self, start_1based):
        with pytest.raises(ValueError):
            from_ui_interval(start_1based, start_1based - 1)


class TestReversingOntoTheOtherStrand:
    @given(bounded_interval(), st.sampled_from([-1, 0, 1]))
    def test_reversing_twice_returns_the_original(self, bounds, strand):
        start, end, length = bounds
        interval = SequenceInterval(start=start, end=end, strand=strand, sequence_length=length)
        there_and_back = interval.reverse_on().reverse_on()

        assert (there_and_back.start, there_and_back.end) == (start, end)
        assert there_and_back.strand == strand

    @given(bounded_interval(), st.sampled_from([-1, 0, 1]))
    def test_reversing_preserves_length(self, bounds, strand):
        start, end, length = bounds
        interval = SequenceInterval(start=start, end=end, strand=strand, sequence_length=length)
        assert interval.reverse_on().length == interval.length

    @given(bounded_interval(), st.sampled_from([-1, 1]))
    def test_a_stranded_interval_changes_strand(self, bounds, strand):
        start, end, length = bounds
        interval = SequenceInterval(start=start, end=end, strand=strand, sequence_length=length)
        assert interval.reverse_on().strand == -strand

    @given(bounded_interval())
    def test_an_unstranded_interval_stays_unstranded(self, bounds):
        # Strand 0 means "not on a strand", which has no opposite; negating it
        # would silently invent an orientation.
        start, end, length = bounds
        interval = SequenceInterval(start=start, end=end, strand=0, sequence_length=length)
        assert interval.reverse_on().strand == 0

    @given(bounded_interval())
    def test_the_distance_to_the_far_end_becomes_the_distance_to_the_near_one(self, bounds):
        start, end, length = bounds
        interval = SequenceInterval(start=start, end=end, sequence_length=length)
        reversed_interval = interval.reverse_on()
        # What was `length - end` from the origin is now `start` from it.
        assert reversed_interval.start == length - end
        assert reversed_interval.end == length - start


class TestLengthAndSegmentsAgree:
    @given(bounded_interval())
    def test_a_plain_interval_is_one_segment_of_its_own_length(self, bounds):
        start, end, length = bounds
        interval = SequenceInterval(start=start, end=end, sequence_length=length)
        segments = interval.ui_segments()

        assert len(segments) == 1
        assert sum(b - a + 1 for a, b in segments) == interval.length

    @given(wrapping_interval())
    def test_a_wrapping_interval_covers_exactly_its_own_length(self, bounds):
        start, end, length = bounds
        interval = SequenceInterval(
            start=start, end=end, wraps_origin=True, sequence_length=length
        )
        segments = interval.ui_segments()

        assert sum(b - a + 1 for a, b in segments) == interval.length
        assert interval.length == (length - start) + end

    @given(wrapping_interval())
    def test_a_wrapping_interval_runs_to_the_end_and_resumes_at_one(self, bounds):
        start, end, length = bounds
        interval = SequenceInterval(
            start=start, end=end, wraps_origin=True, sequence_length=length
        )
        segments = interval.ui_segments()

        assert segments[0] == (start + 1, length)
        if end:
            assert segments[1] == (1, end)
        else:
            # Nothing past the origin means nothing to show past the origin.
            assert len(segments) == 1

    @given(wrapping_interval())
    def test_every_reported_position_is_inside_the_sequence(self, bounds):
        start, end, length = bounds
        interval = SequenceInterval(
            start=start, end=end, wraps_origin=True, sequence_length=length
        )
        for first, last in interval.ui_segments():
            assert 1 <= first <= length
            assert 1 <= last <= length
            assert first <= last


class TestConstructionIsValidated:
    @given(st.integers(min_value=-10_000, max_value=-1), positions)
    def test_negative_coordinates_are_refused(self, start, end):
        with pytest.raises(ValueError):
            SequenceInterval(start=start, end=end)

    @given(st.integers().filter(lambda value: value not in {-1, 0, 1}))
    def test_a_strand_that_is_not_minus_one_zero_or_one_is_refused(self, strand):
        with pytest.raises(ValueError):
            SequenceInterval(start=0, end=1, strand=strand)

    @given(non_empty_internal())
    def test_a_wrapping_interval_without_a_sequence_length_is_refused(self, interval):
        start, end = interval
        with pytest.raises(ValueError):
            SequenceInterval(start=start, end=end, wraps_origin=True)

    @given(bounded_interval())
    def test_an_interval_past_the_end_of_the_sequence_is_refused(self, bounds):
        start, _end, length = bounds
        with pytest.raises(ValueError):
            SequenceInterval(start=start, end=length + 1, sequence_length=length)

    @given(non_empty_internal())
    def test_a_non_wrapping_interval_may_not_end_before_it_starts(self, interval):
        start, end = interval
        with pytest.raises(ValueError):
            SequenceInterval(start=end, end=start)


class TestTheEmptyInterval:
    """The two systems are not isomorphic, and the gap is not handled.

    In 0-based half-open, ``[n, n)`` is the empty interval -- a legitimate
    value meaning "here, containing nothing", which is how an insertion point
    is expressed. 1-based inclusive has no way to write it: every pair with
    ``start <= end`` contains at least one base.

    So the failure below is not an off-by-one. It is that ``to_ui_interval``
    validates its input and not its output: handed an empty interval it
    returns ``(n + 1, n)``, a pair with the start past the end, which
    ``from_ui_interval`` then refuses as invalid. One half of the module
    produces a value the other half rejects.
    """

    @given(positions)
    def test_an_empty_interval_is_accepted_and_produces_an_inverted_pair(self, position):
        # Current behaviour, asserted so the xfail below cannot be mistaken
        # for a crash.
        start, end = to_ui_interval(position, position)
        assert (start, end) == (position + 1, position)
        assert start > end

    @pytest.mark.xfail(
        strict=True,
        reason=(
            "Latent defect: to_ui_interval accepts an empty 0-based half-open "
            "interval and returns an inverted 1-based pair rather than "
            "refusing it, so from_ui_interval rejects what to_ui_interval "
            "produced. Not reachable through either shipped caller -- an ORF "
            "is at least three bases, and an empty sequence is refused before "
            "the coordinate transform -- so it is an exported-API defect and "
            "not a live one. Recorded under H-02 in "
            "docs/audit/MASTER_AUDIT_REGISTER.md."
        ),
    )
    @given(positions)
    def test_an_empty_interval_should_round_trip_or_be_refused(self, position):
        converted = to_ui_interval(position, position)
        assert from_ui_interval(*converted) == (position, position)

    def test_an_empty_sequence_interval_reports_a_malformed_segment(self):
        # The same gap reached through the dataclass: length 0, and a segment
        # whose first position is past its last.
        interval = SequenceInterval(start=5, end=5, sequence_length=10)
        assert interval.length == 0
        assert interval.ui_segments() == [(6, 5)]
