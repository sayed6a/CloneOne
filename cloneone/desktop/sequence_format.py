"""Sequence text for the Sequence tab: numbered lines, formatted only when visible."""

from __future__ import annotations


def line_count(length: int, per_line: int = 60) -> int:
    return -(-max(0, length) // per_line)


def format_sequence_lines(
    sequence: str, first_line: int, count: int, *, per_line: int = 60, block: int = 10
) -> list[str]:
    """Lines ``first_line`` to ``first_line + count - 1`` (0-based).

    Each line is the 1-based position of its first letter, right-aligned in 9
    characters, two spaces, then the letters in blocks of ``block``.
    """
    lines = []
    last_line = min(line_count(len(sequence), per_line), first_line + count)
    for line in range(max(0, first_line), last_line):
        start = line * per_line
        chunk = sequence[start : start + per_line]
        blocks = " ".join(chunk[i : i + block] for i in range(0, len(chunk), block))
        lines.append(f"{start + 1:>9}  {blocks}")
    return lines
