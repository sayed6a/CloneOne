import pytest

from cloneone.core.coordinates import SequenceInterval, from_ui_interval, to_ui_interval
from cloneone.core.sequence import (
    from_ui_interval as compatibility_from_ui_interval,
)
from cloneone.core.sequence import (
    to_ui_interval as compatibility_to_ui_interval,
)


def test_coordinate_service_preserves_existing_conversion_api():
    assert to_ui_interval(0, 3) == (1, 3)
    assert from_ui_interval(1, 3) == (0, 3)
    assert compatibility_to_ui_interval(4, 9) == to_ui_interval(4, 9)
    assert compatibility_from_ui_interval(5, 9) == from_ui_interval(5, 9)


def test_linear_interval_reverse_mapping_is_half_open_and_strand_aware():
    interval = SequenceInterval(start=10, end=20, strand=1, sequence_length=100)
    reversed_interval = interval.reverse_on()
    assert reversed_interval == SequenceInterval(
        start=80,
        end=90,
        strand=-1,
        sequence_length=100,
    )
    assert reversed_interval.reverse_on() == interval


def test_origin_spanning_interval_reports_two_ui_segments():
    interval = SequenceInterval(
        start=90,
        end=10,
        strand=-1,
        wraps_origin=True,
        sequence_length=100,
    )
    assert interval.length == 20
    assert interval.ui_segments() == [(91, 100), (1, 10)]
    assert interval.reverse_on() == SequenceInterval(
        start=90,
        end=10,
        strand=1,
        wraps_origin=True,
        sequence_length=100,
    )


@pytest.mark.parametrize("start,end", [(-1, 4), (5, 4)])
def test_invalid_coordinate_conversion_fails_explicitly(start, end):
    with pytest.raises(ValueError):
        to_ui_interval(start, end)
