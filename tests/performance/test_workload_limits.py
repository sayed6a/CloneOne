"""Can the hosted app survive a request at the size it says it accepts?

Until December 2026 it could not. The ORF and translation ceilings were
25,000,000 bp, which is roughly what the 25 MB upload cap admits -- so the
limit described what could be *uploaded*, not what could be *computed*. One
ORF request at that size needed about 7.5 GB and over two hours. It would
never have returned; it would have exhausted the single process that serves
every session and taken all of them down with it. The bounded semaphores in
``cloneone.security`` cap how many operations run at once and say nothing
about the cost of one, which was the gap.

These tests hold the ceilings to the measurements they were derived from, so
that raising one without re-measuring fails here rather than in production.
They are arithmetic over recorded constants, not benchmarks: nothing is timed
and nothing large is allocated, so they are fast and cannot flake.

**What they cannot check** is whether the recorded rate is still true. A
change that made ORF analysis allocate twice as much per base would leave
these passing, because they compare the ceiling against the *stored* rate.
That is what ``test_algorithmic_cost.py`` is for, and why the per-base
allocation test there matters. The figures themselves come from
``docs/benchmarks/PERFORMANCE_REPORT.md``.
"""

from __future__ import annotations

import pytest

from cloneone import security
from cloneone.desktop.app import DESKTOP_MEMORY_BUDGET_MB
from cloneone.security import (
    HEAVY_OPERATION_THRESHOLD_BP,
    MEASURED_BASELINE_MB,
    MEASURED_MB_PER_MBP,
    PUBLIC_MEMORY_BUDGET_MB,
    assess_workload,
    heavy_operation_memory_allowance_mb,
    operation_limit,
)


@pytest.mark.parametrize("operation", sorted(MEASURED_MB_PER_MBP))
def test_a_request_at_the_ceiling_fits_the_memory_allowance(operation):
    """The whole point: the largest accepted request must be survivable.

    This is the test that would have failed on the old 25,000,000 ceiling --
    about 7,575 MB against an allowance of 350.
    """

    ceiling = operation_limit(operation)
    needed = ceiling / 1_000_000 * MEASURED_MB_PER_MBP[operation]
    allowance = heavy_operation_memory_allowance_mb()

    assert needed <= allowance, (
        f"{operation} accepts {ceiling:,} bases, which needs about "
        f"{needed:,.0f} MB against an allowance of {allowance:,.0f} MB. "
        "Either lower the ceiling or re-measure and raise the allowance."
    )


@pytest.mark.parametrize("operation", sorted(MEASURED_MB_PER_MBP))
def test_every_measured_operation_is_actually_guarded(operation):
    """A recorded rate for an operation nothing limits would mislead."""

    assert operation_limit(operation) > 0


def test_the_allowance_leaves_room_for_the_other_slots():
    """One heavy operation must not be able to claim the whole budget.

    Eight operations can run at once and only one of them may be heavy, so
    the heavy one taking everything would still starve the other seven.
    """

    allowance = heavy_operation_memory_allowance_mb()
    available = PUBLIC_MEMORY_BUDGET_MB - MEASURED_BASELINE_MB

    assert 0 < allowance < available, "the allowance must be a share, not the lot"
    assert MEASURED_BASELINE_MB < PUBLIC_MEMORY_BUDGET_MB, (
        "the process does not fit its own budget before doing any work"
    )


def test_the_orf_ceiling_is_not_above_the_heavy_threshold():
    """An ORF request at its ceiling should be classed heavy, not slip under.

    If the ceiling rose above the threshold, the largest permitted request
    would take a general slot without taking the heavy one, and several could
    then run together -- which is the multiplication the semaphores exist to
    prevent.
    """

    assert operation_limit("orf_analysis") <= HEAVY_OPERATION_THRESHOLD_BP


# -- the refusal itself ------------------------------------------------------


def test_an_oversized_request_is_refused_and_says_why():
    """A refusal has to name the limit and the reason, not just decline.

    The project treats a refusal as part of a method's validity rather than a
    failure of it -- the same position the melting-temperature rules take --
    and that only holds if the person is told what the bound is and where it
    does not apply.
    """

    ceiling = operation_limit("orf_analysis")

    with pytest.raises(ValueError) as refusal:
        assess_workload("orf_analysis", ceiling + 1)

    message = str(refusal.value)
    assert f"{ceiling:,}" in message, "the refusal should name the limit"
    assert "MB" in message, "the refusal should say what the bound is made of"
    assert f"{security.memory_budget_mb():,} MB process" in message, (
        "the refusal should name the budget the limit came from, since the "
        "same operation is allowed more in a larger one"
    )


def test_a_request_at_exactly_the_ceiling_is_accepted():
    """Off-by-one in the other direction: the ceiling itself is allowed."""

    ceiling = operation_limit("orf_analysis")
    workload = assess_workload("orf_analysis", ceiling)

    assert workload.total_bases == ceiling
    assert workload.heavy is True


# -- the hosted ceilings must not follow the desktop app home ----------------


@pytest.fixture
def restore_budget():
    """Put the process budget back, so one test cannot leak into the next."""

    original = security.memory_budget_mb()
    yield
    security.set_memory_budget_mb(original)


def test_the_default_budget_is_the_hosted_one():
    """A process that has not declared a budget gets the restrictive figure.

    This is the direction that fails safe: forgetting to call
    `set_memory_budget_mb` leaves the hosted ceilings in place rather than
    handing a shared server the desktop's allowance.
    """

    assert security.memory_budget_mb() == security.PUBLIC_MEMORY_BUDGET_MB
    assert operation_limit("orf_analysis") == 1_000_000


def test_a_larger_budget_raises_the_measured_ceilings(restore_budget):
    """The desktop application is not a 1 GB shared server and is not held to one.

    Both ran the same ceilings until December 2026, so lowering the hosted ORF
    limit to something the server could survive would have refused a bacterial
    genome on the user's own machine, for a reason that applied to a server it
    was not running on.
    """

    hosted = operation_limit("orf_analysis")
    security.set_memory_budget_mb(DESKTOP_MEMORY_BUDGET_MB)
    desktop = operation_limit("orf_analysis")

    assert desktop > hosted
    # A complete bacterial genome has to fit, which is what chose the figure:
    # E. coli K-12 is 4,641,652 bp, and a 4 GB budget would refuse it by 3%.
    assert desktop >= 4_641_652, "the desktop ceiling should admit E. coli K-12"


def test_a_larger_budget_does_not_move_an_unmeasured_ceiling(restore_budget):
    """Scaling a number nobody measured would only make it wrong differently."""

    before = operation_limit("plasmid_design")
    security.set_memory_budget_mb(DESKTOP_MEMORY_BUDGET_MB)

    assert operation_limit("plasmid_design") == before


def test_a_budget_below_the_floor_is_refused(restore_budget):
    """A budget the process does not even start in is a mistake, not a setting."""

    with pytest.raises(ValueError, match="leaves nothing"):
        security.set_memory_budget_mb(security.MEASURED_BASELINE_MB)


def test_an_unmeasured_operation_still_refuses_without_the_memory_sentence():
    """Operations with no recorded rate keep the plain refusal.

    `plasmid_design` has no entry in MEASURED_MB_PER_MBP, so inventing a
    megabyte figure for it would be fabricating a measurement. It must still
    refuse, just without claiming to know the cost.
    """

    ceiling = operation_limit("plasmid_design")

    with pytest.raises(ValueError) as refusal:
        assess_workload("plasmid_design", ceiling + 1)

    message = str(refusal.value)
    assert f"{ceiling:,}" in message
    assert "MB" not in message, "no memory claim without a measurement behind it"
