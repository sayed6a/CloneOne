"""Canonical coordinate utilities for CloneOne scientific services."""

from __future__ import annotations

from dataclasses import dataclass


def to_ui_interval(start: int, end: int) -> tuple[int, int]:
    """Convert an internal 0-based half-open interval to 1-based inclusive."""
    if start < 0 or end < start:
        raise ValueError("Invalid interval")
    return start + 1, end


def from_ui_interval(start_1based: int, end_1based: int) -> tuple[int, int]:
    """Convert a 1-based inclusive interval to internal 0-based half-open form."""
    if start_1based < 1 or end_1based < start_1based:
        raise ValueError("Invalid interval")
    return start_1based - 1, end_1based


@dataclass(frozen=True)
class SequenceInterval:
    start: int
    end: int
    strand: int = 1
    wraps_origin: bool = False
    sequence_length: int | None = None

    def __post_init__(self) -> None:
        if self.start < 0 or self.end < 0:
            raise ValueError("Interval coordinates cannot be negative.")
        if self.strand not in {-1, 0, 1}:
            raise ValueError("Strand must be -1, 0 or 1.")
        if self.wraps_origin:
            if not self.sequence_length or self.sequence_length < 1:
                raise ValueError("Origin-spanning intervals require sequence_length.")
            if self.start >= self.sequence_length or self.end > self.sequence_length:
                raise ValueError("Interval exceeds sequence_length.")
        elif self.end < self.start:
            raise ValueError("Non-wrapping intervals require end >= start.")
        elif self.sequence_length is not None and self.end > self.sequence_length:
            raise ValueError("Interval exceeds sequence_length.")

    @property
    def length(self) -> int:
        if not self.wraps_origin:
            return self.end - self.start
        assert self.sequence_length is not None
        return (self.sequence_length - self.start) + self.end

    def ui_segments(self) -> list[tuple[int, int]]:
        if not self.wraps_origin:
            return [to_ui_interval(self.start, self.end)]
        assert self.sequence_length is not None
        segments = [(self.start + 1, self.sequence_length)]
        if self.end:
            segments.append((1, self.end))
        return segments

    def reverse_on(self, sequence_length: int | None = None) -> SequenceInterval:
        length = sequence_length or self.sequence_length
        if not length or length < 1:
            raise ValueError("sequence_length is required for reverse-coordinate mapping.")
        strand = -self.strand if self.strand else 0
        return SequenceInterval(
            start=length - self.end,
            end=length - self.start,
            strand=strand,
            wraps_origin=self.wraps_origin,
            sequence_length=length,
        )
