import time

from cloneone.desktop.sequence_format import format_sequence_lines, line_count

EGFP_120 = (
    "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGAC"
    "GGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTAC"
)


def test_line_count():
    assert line_count(0) == 0
    assert line_count(60) == 1
    assert line_count(61) == 2


def test_first_line_format():
    (line,) = format_sequence_lines(EGFP_120, 0, 1)
    assert line == ("        1  ATGGTGAGCA AGGGCGAGGA GCTGTTCACC GGGGTGGTGC CCATCCTGGT CGAGCTGGAC")


def test_second_line_starts_at_61():
    (line,) = format_sequence_lines(EGFP_120, 1, 1)
    assert line.startswith("       61  GGCGACGTAA")


def test_last_partial_line():
    lines = format_sequence_lines(EGFP_120 + "TAA", 0, 5)
    assert len(lines) == 3
    assert lines[-1] == "      121  TAA"


def test_custom_width_and_block():
    assert format_sequence_lines("ABCDEFGH", 0, 2, per_line=4, block=2) == [
        "        1  AB CD",
        "        5  EF GH",
    ]


def test_only_requested_lines_are_formatted():
    sequence = "ACGT" * (25 * 2**20 // 4)
    start = time.perf_counter()
    lines = format_sequence_lines(sequence, 1000, 40)
    assert time.perf_counter() - start < 0.05
    assert len(lines) == 40
    assert lines[0].startswith("    60001  ")
