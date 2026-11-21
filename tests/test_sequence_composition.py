"""What a sequence is made of: counts, GC, skew and the melting rules."""

import math

from cloneone.services.sequence_composition import (
    composition,
    composition_csv,
    composition_rows,
    cumulative_gc_skew,
    gc_skew_window,
    gc_window,
    melting_rows,
    salt_adjusted_tm,
    skew_turning_points,
    wallace_tm,
)


def test_counts_and_shares_count_ambiguous_bases_in_the_length():
    """A sequence full of N is not a sequence low in GC; it is unknown."""

    found = composition("GGCCNNNN")
    assert found.counts == {"A": 0, "C": 2, "G": 2, "T": 0}
    assert found.length == 8
    assert found.ambiguous == 4
    assert found.gc_percent == 50.0  # 4 of 8 bases are known to be G or C
    assert found.unambiguous == 4
    rows = composition_rows("GGCCNNNN")
    assert rows[-1] == {"Base": "Other (N, IUPAC)", "Count": 4, "Share (%)": 50.0}


def test_u_is_counted_as_t_so_rna_is_read_as_rna():
    assert composition("AUGC").counts == {"A": 1, "C": 1, "G": 1, "T": 1}


def test_a_window_reaches_the_end_of_the_sequence():
    """The last window is pulled back to the end rather than left off."""

    points = gc_window("A" * 25, width=10, step=10)
    assert points[-1][0] == 21  # centre of bases 16–25
    assert [value for _position, value in points] == [0.0, 0.0, 0.0]
    assert gc_window("", 10) == []


def test_a_window_with_no_g_and_no_c_has_no_skew():
    points = dict(gc_skew_window("AAAAAAAAAAGGGGGGGGGG", width=10, step=10))
    assert points[6] is None  # the A half
    assert points[16] == 1.0  # the G half


def test_the_cumulative_skew_turns_where_the_strands_change():
    sequence = "G" * 600 + "C" * 600
    low, high = skew_turning_points(sequence, width=100, step=50)
    assert high is not None and 550 <= high <= 650  # the switch is at 600
    assert low == cumulative_gc_skew(sequence, 100, 50)[-1][0]


def test_a_flat_curve_has_no_turn_to_report():
    assert skew_turning_points("GC" * 400, width=100, step=50) == (None, None)


def test_the_melting_rules_are_named_and_computed():
    """Wallace by hand: 2 per A/T, 4 per G/C."""

    assert wallace_tm("ATGCGCGCATAT") == 36.0
    expected = 81.5 + 16.6 * math.log10(0.05) + 0.41 * 50.0 - 500.0 / 12
    assert salt_adjusted_tm("ATGCGCGCATAT", sodium_mm=50) == round(expected, 2)
    rules = [row["Rule"] for row in melting_rows("ATGCGCGCATAT")]
    assert rules[0] == "Wallace rule (1979)"
    assert "Salt-adjusted GC rule (1979)" in rules
    assert any(rule.startswith("Nearest-neighbour") for rule in rules)


def test_a_long_sequence_is_refused_a_melting_temperature():
    rows = melting_rows("ATGC" * 100)
    assert rows == [
        {
            "Rule": "Not calculated",
            "Tm (°C)": "",
            "Note": (
                "A melting temperature is reported for 200 bases or fewer. "
                "Longer sequences melt in domains, not as one duplex."
            ),
        }
    ]


def test_an_oligo_longer_than_fourteen_bases_gets_no_wallace_value():
    rules = [row["Rule"] for row in melting_rows("ATGCGCGCATATGCGC")]
    assert "Wallace rule (1979)" not in rules


def test_the_csv_holds_one_row_per_window():
    text = composition_csv("ATGCGCGCATATGGGCCC", width=6, step=6)
    lines = [line for line in text.splitlines() if line]
    assert lines[0] == "Window centre (1-based),GC (%),GC skew,Cumulative GC skew"
    assert len(lines) - 1 == len(gc_window("ATGCGCGCATATGGGCCC", 6, 6))
