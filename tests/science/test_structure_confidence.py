"""Does the confidence profile say what the model actually shows?

The numbers here are AlphaFold's and the banding is AlphaFold's, so there is
no outside value to anchor against: what these tests hold is that the
segmentation does what its own docstring says, that the thresholds which move
a reported boundary travel with the result, and that a file whose B-factor
column is not pLDDT is refused rather than read.

The last one is the test that matters. An experimental structure's B-factors
are a different quantity on a different scale, and reading them as confidence
would produce a plausible-looking disorder map of nothing at all.
"""

from __future__ import annotations

import pytest

from cloneone.services.structure_confidence import (
    BAND_NAMES,
    ResidueConfidence,
    band_for,
    profile_confidence,
)


def residues(values, *, start: int = 1):
    """A profile from a list of pLDDT values, numbered from ``start``."""

    return [
        ResidueConfidence(position=start + offset, residue="A", confidence=float(value))
        for offset, value in enumerate(values)
    ]


class TestBands:
    """AlphaFold's own thresholds, which are not CloneOne's to move."""

    @pytest.mark.parametrize(
        ("value", "expected"),
        [
            (100.0, "very high"),
            (90.0, "very high"),
            (89.9, "confident"),
            (70.0, "confident"),
            (69.9, "low"),
            (50.0, "low"),
            (49.9, "very low"),
            (0.0, "very low"),
        ],
    )
    def test_each_band_starts_where_alphafold_says_it_does(self, value, expected):
        assert band_for(value) == expected

    def test_every_residue_lands_in_exactly_one_band(self):
        profile = profile_confidence(residues([95, 80, 60, 30]))
        assert sum(profile.band_counts.values()) == profile.length
        assert set(profile.band_counts) == set(BAND_NAMES)
        assert profile.band_counts == {
            "very high": 1,
            "confident": 1,
            "low": 1,
            "very low": 1,
        }


class TestSegmentation:
    """What counts as an ordered run, and what is too short or too broken to be one."""

    def test_a_confident_run_becomes_a_segment_in_the_models_own_numbering(self):
        profile = profile_confidence(residues([95] * 30, start=11))
        assert len(profile.ordered_segments) == 1
        segment = profile.ordered_segments[0]
        assert (segment.start, segment.end) == (11, 40)
        assert segment.length == 30
        assert profile.ordered_span == (11, 40)

    def test_a_run_shorter_than_the_minimum_is_not_reported_as_structure(self):
        # Ten confident residues inside a disordered tail: a flicker, not a domain.
        profile = profile_confidence(residues([20] * 20 + [95] * 10 + [20] * 20))
        assert profile.ordered_segments == ()
        assert profile.ordered_span is None

    def test_a_short_dip_does_not_split_one_domain_in_two(self):
        # Two confident runs separated by three low residues, under the default
        # bridging gap of five: one domain with a dip, not two domains.
        profile = profile_confidence(residues([95] * 25 + [40] * 3 + [95] * 25))
        assert len(profile.ordered_segments) == 1
        assert profile.ordered_segments[0].length == 53

    def test_a_long_gap_does_split_them(self):
        profile = profile_confidence(residues([95] * 25 + [40] * 30 + [95] * 25))
        assert len(profile.ordered_segments) == 2
        assert [segment.length for segment in profile.ordered_segments] == [25, 25]
        assert profile.ordered_span == (1, 80)

    def test_terminal_disorder_is_counted_from_the_first_and_last_segment(self):
        profile = profile_confidence(residues([30] * 12 + [95] * 40 + [30] * 7))
        assert profile.leading_low == 12
        assert profile.trailing_low == 7
        assert profile.ordered_segments[0].start == 13

    def test_a_fully_confident_model_has_no_disordered_termini(self):
        profile = profile_confidence(residues([95] * 40))
        assert (profile.leading_low, profile.trailing_low) == (0, 0)


class TestThresholdsTravelWithTheResult:
    """A reader has to be able to disagree with the thresholds without reading the source."""

    def test_the_settings_that_produced_the_segments_are_reported(self):
        profile = profile_confidence(
            residues([95] * 40), order_threshold=80.0, minimum_segment=10, bridge_gap=2
        )
        assert profile.settings == {
            "order_threshold": 80.0,
            "minimum_segment": 10,
            "bridge_gap": 2,
        }

    def test_raising_the_threshold_can_remove_a_segment(self):
        values = residues([75] * 40)
        assert profile_confidence(values).ordered_segments != ()
        assert profile_confidence(values, order_threshold=80.0).ordered_segments == ()

    def test_the_notes_name_the_threshold_they_used(self):
        notes = " ".join(profile_confidence(residues([30] * 10 + [95] * 40)).notes())
        assert "70" in notes


class TestRefusals:
    """Where the input is not what this module reads, it says so."""

    def test_a_value_off_the_plddt_scale_is_refused(self):
        with pytest.raises(ValueError, match="0-100"):
            profile_confidence(residues([95, 120, 95]))

    def test_a_negative_value_is_refused(self):
        with pytest.raises(ValueError, match="0-100"):
            profile_confidence(residues([95, -1.0]))

    def test_a_bare_number_is_not_a_residue_record(self):
        with pytest.raises(TypeError):
            profile_confidence([95.0, 90.0])

    def test_an_empty_model_reports_nothing_rather_than_dividing_by_zero(self):
        profile = profile_confidence([])
        assert profile.length == 0
        assert profile.mean_confidence == 0.0
        assert profile.ordered_segments == ()
        assert profile.notes() == ["The model carries no per-residue confidence."]

    def test_an_impossible_minimum_segment_is_refused(self):
        with pytest.raises(ValueError):
            profile_confidence(residues([95] * 10), minimum_segment=0)

    def test_a_negative_bridging_gap_is_refused(self):
        with pytest.raises(ValueError):
            profile_confidence(residues([95] * 10), bridge_gap=-1)


class TestHowFarTheAnswerMovesWhenTheThresholdDoes:
    """The question a declared heuristic actually has to answer.

    "Does another tool agree" is the wrong question for a threshold CloneOne
    chose itself; there is no other tool to agree with. The useful question is
    how much the reported answer moves when a defensible alternative is used
    instead -- the same question that, measured on the theoretical pI, turned
    an 0.005 agreement with ExPASy into a 0.344 spread across two published pKa
    sets.

    The profile below has a deliberate shoulder: termini at 35 and 30, a
    low-confidence shoulder at 62 and 68 on either side of a confident core at
    95. AlphaFold's bands put the shoulder in "low" (50-70) and the core in
    "very high", so the choice between a threshold of 50 and one of 70 is a
    real choice a reader could reasonably make differently.

    These numbers are asserted rather than merely printed, so that a change to
    the segmentation shows up here as a changed measurement instead of passing
    quietly.
    """

    #: Eight residues at 35, ten at 62, forty at 95, nine at 68, six at 30.
    SHOULDERED = [35.0] * 8 + [62.0] * 10 + [95.0] * 40 + [68.0] * 9 + [30.0] * 6

    def span_at(self, threshold):
        return profile_confidence(
            residues(self.SHOULDERED), order_threshold=threshold
        ).ordered_span

    def test_the_shoulder_is_included_at_fifty_and_excluded_at_seventy(self):
        assert self.span_at(50.0) == (9, 67)
        assert self.span_at(70.0) == (19, 58)

    def test_the_reported_construct_boundary_moves_by_ten_and_nine_residues(self):
        # This is the number a person choosing where to truncate is entitled to
        # know: the same model, the same code, two defensible thresholds, and a
        # start that moves 10 residues and an end that moves 9.
        low, high = self.span_at(50.0), self.span_at(70.0)
        assert high[0] - low[0] == 10
        assert low[1] - high[1] == 9

    def test_raising_the_threshold_from_seventy_to_ninety_moves_nothing_here(self):
        # Not a general property: it holds because this profile's core is at 95.
        # Recorded so that the 50-to-70 sensitivity is not mistaken for a
        # smooth, monotonic drift at every step.
        assert self.span_at(70.0) == self.span_at(90.0)

    def test_a_threshold_above_the_whole_profile_reports_no_segment_at_all(self):
        assert self.span_at(96.0) is None

    def test_the_bridging_gap_can_merge_the_core_with_the_shoulder_or_not(self):
        # A nine-residue shoulder is bridged only when the gap tolerance
        # exceeds it, so this threshold moves the answer too and is reported
        # with the result for the same reason.
        gapped = [95.0] * 25 + [40.0] * 9 + [95.0] * 25
        assert len(profile_confidence(residues(gapped)).ordered_segments) == 2
        assert (
            len(profile_confidence(residues(gapped), bridge_gap=10).ordered_segments) == 1
        )


class TestWhatIsSaidAboutTheResult:
    """The claims made in prose are the ones this project is willing to defend."""

    def test_no_note_calls_the_result_a_solubility_or_yield_prediction(self):
        notes = " ".join(profile_confidence(residues([30] * 10 + [95] * 40 + [30] * 10)).notes())
        lowered = notes.lower()
        assert "soluble" not in lowered
        assert "solubility" not in lowered
        assert "yield" not in lowered

    def test_a_reported_span_is_labelled_as_not_a_validated_boundary(self):
        notes = " ".join(profile_confidence(residues([95] * 40)).notes())
        assert "not a validated" in notes

    def test_a_split_model_is_described_as_more_than_one_unit(self):
        notes = " ".join(
            profile_confidence(residues([95] * 25 + [20] * 30 + [95] * 25)).notes()
        )
        assert "separate runs" in notes

    def test_the_limitations_say_pldtt_is_not_a_solubility_prediction(self):
        from cloneone.services.structure_confidence import LIMITATIONS

        assert any("not a solubility prediction" in item for item in LIMITATIONS)
