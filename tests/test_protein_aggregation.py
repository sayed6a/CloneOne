"""AGGRESCAN as its papers define it."""

import pytest

from cloneone.services.protein_aggregation import (
    A3V,
    HOT_SPOT_THRESHOLD,
    aggrescan,
    window_size,
)


def test_the_scale_is_the_published_one():
    # Additional File 1 of the AGGRESCAN paper, all 20 values.
    assert len(A3V) == 20
    assert A3V["I"] == 1.822 and A3V["D"] == -1.836
    assert A3V["A"] == -0.036 and A3V["P"] == -0.334
    assert sorted(A3V, key=A3V.get, reverse=True)[:3] == ["I", "F", "V"]
    assert HOT_SPOT_THRESHOLD == -0.02


def test_the_window_follows_the_sequence_length():
    assert window_size(60) == 5
    assert window_size(75) == 5
    assert window_size(76) == 7
    assert window_size(175) == 7
    assert window_size(176) == 9
    assert window_size(300) == 9
    assert window_size(301) == 11


def test_a_hydrophobic_stretch_is_one_hot_spot():
    profile = aggrescan("D" * 10 + "IFVLIFVLIF" + "D" * 10)
    assert profile.window == 5
    assert len(profile.hot_spots) == 1
    spot = profile.hot_spots[0]
    assert spot.sequence in "IFVLIFVLIF"
    assert spot.a4v_average > HOT_SPOT_THRESHOLD
    assert spot.area > 0


def test_an_acidic_sequence_has_no_hot_spot():
    profile = aggrescan("DDDEEEDDDEEEDDDEEEDDDEEE")
    assert profile.hot_spots == []
    assert profile.total_hot_spot_area == 0
    assert profile.a3v_sequence_average < HOT_SPOT_THRESHOLD


def test_proline_breaks_a_hot_spot():
    without = aggrescan("D" * 6 + "IFVLIFVLIFVL" + "D" * 6)
    with_proline = aggrescan("D" * 6 + "IFVLIF" + "P" + "VLIFVL" + "D" * 6)
    assert len(without.hot_spots) == 1
    assert all(spot.end - spot.start + 1 >= 5 for spot in with_proline.hot_spots)
    assert all("P" not in spot.sequence for spot in with_proline.hot_spots)
    assert len(with_proline.hot_spots) != 1 or with_proline.hot_spots[0].sequence != without.hot_spots[0].sequence


def test_a_run_shorter_than_five_residues_is_not_a_hot_spot():
    profile = aggrescan("DDDDDDDDDD" + "IFVL" + "DDDDDDDDDD")
    assert profile.hot_spots == []


def test_the_derived_measures_agree_with_each_other():
    profile = aggrescan("MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVK")
    assert profile.total_hot_spot_area == pytest.approx(
        sum(spot.area for spot in profile.hot_spots)
    )
    assert profile.normalized_hot_spots == pytest.approx(
        len(profile.hot_spots) / len(profile.sequence) * 100
    )
    assert profile.a4v_sequence_sum == pytest.approx(sum(profile.a4v))
    assert profile.a3v_sequence_average == pytest.approx(
        sum(profile.a3v) / len(profile.sequence)
    )
    assert profile.area_above_threshold >= profile.total_hot_spot_area
    rows = profile.summary_rows()
    assert [row["Measure"] for row in rows][:2] == [
        "Number of hot spots (nHS)",
        "Hot spots per 100 residues (NnHS)",
    ]


def test_every_residue_has_a_profile_value():
    sequence = "MKWVTFISLLFLFSSAYSR"
    profile = aggrescan(sequence)
    assert len(profile.a4v) == len(sequence) == len(profile.a3v)
    assert profile.a3v[0] == A3V["M"]


def test_a_sequence_it_cannot_judge_is_refused():
    with pytest.raises(ValueError, match="Enter a protein sequence"):
        aggrescan("")
    with pytest.raises(ValueError, match="20 natural amino acids"):
        aggrescan("MKWVTX")
    assert aggrescan("MKWVTFISLLFLFSSAYSR*").sequence.endswith("R")
