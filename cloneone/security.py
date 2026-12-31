"""Privacy-safe runtime security and overload controls for public deployments.

The module deliberately accepts only coarse operational metadata. Sequence
content, filenames, display names, email addresses, IP addresses, comments and
other user-provided values must never be passed to :func:`security_event`.
"""

from __future__ import annotations

import json
import logging
import threading
import time
from collections.abc import Iterator, Mapping, MutableMapping
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Any

LOGGER = logging.getLogger("cloneone.security")

RATE_STATE_KEY = "cloneone_security_rate_windows_v2162"
SESSION_EVENT_KEY = "cloneone_session_event_logged_v2170"
MAX_PUBLIC_SESSION_UPLOAD_BYTES = 30 * 1024 * 1024
HEAVY_OPERATION_THRESHOLD_BP = 1_000_000

# What one visitor may send from the public Support page, and the backstop that
# holds a flood back across the whole deployment. The three count one browser
# session: a visitor writing a comment and two replies must not stop anybody
# else from writing. The backstop is deliberately far above that, because
# session state resets with a new browser session and is no obstacle on its own.
COMMENT_SESSION_LIMIT = 3
COMMENT_GLOBAL_LIMIT = 60
COMMENT_WINDOW_SECONDS = 600
_GLOBAL_RATE_WINDOWS: dict[str, list[float]] = {}
_RATE_LOCK = threading.Lock()
# Highest TOTP counter already accepted, process-wide. Session state would be
# the wrong scope: a replayed code arrives in a *different* browser session than
# the one that spent it, so a per-session record would never see it.
_LAST_ACCEPTED_TOTP_COUNTER: dict[str, int] = {}
_TOTP_LOCK = threading.Lock()

# One Community Cloud process serves all sessions. Keep enough capacity for
# small interactive calculations while ensuring one genome-scale operation
# cannot be multiplied into an avoidable memory/CPU spike.
_ALL_OPERATION_SLOTS = threading.BoundedSemaphore(8)
_HEAVY_OPERATION_SLOTS = threading.BoundedSemaphore(1)

# --- How the memory-derived ceilings below were arrived at -------------------
#
# The semaphores above bound how many operations run at once. They place no
# bound on the cost of a single one, and until December 2026 nothing did: the
# ORF and translation ceilings were 25,000,000 bp, which is roughly what the
# 25 MB upload cap admits. That made them an *upload* bound wearing a
# *compute* bound's clothes. One request at that size needed about 7.5 GB and
# over two hours, so it could not complete on this host -- it would exhaust
# memory and take every other session down with the process.
#
# The ceilings are now derived from measurement instead. Peak process RSS,
# each operation in a fresh process, the marginal cost taken as the slope
# between 200 kb and 1 Mbp so that fixed import cost cancels:
#
#   budget                    1,024 MB   Community Cloud, conservative figure
#   measured floor              147 MB   streamlit + pandas + Biopython +
#                                        numpy + cloneone, before user work
#   available                   877 MB
#   one heavy operation's share 350 MB   40%, leaving the rest for the seven
#                                        other slots and for fragmentation
#
# Full method and figures: docs/benchmarks/PERFORMANCE_REPORT.md.
# The hosted figure, and the default: a process that has not said otherwise is
# assumed to be the shared one, because that is the assumption that fails safe.
PUBLIC_MEMORY_BUDGET_MB = 1024
MEASURED_BASELINE_MB = 147
HEAVY_OPERATION_MEMORY_SHARE = 0.4

#: Overridden by the desktop application, which is not the shared 1 GB process
#: and should not inherit its ceilings. See `set_memory_budget_mb`.
_memory_budget_mb = PUBLIC_MEMORY_BUDGET_MB


def set_memory_budget_mb(budget_mb: int) -> None:
    """Declare how much memory this process may use for one calculation.

    The ceilings below exist because one Streamlit process serves every
    hosted session, so a single large request takes everyone down with it.
    None of that is true of the desktop application: it is one person's own
    machine, usually with more memory than the hosted app has in total, and
    an ORF scan there is the user's own resource to spend.

    Both ran the same ceilings until December 2026, which meant the desktop
    app refused a bacterial genome for a reason that only applied to a server
    it was not running on. The desktop entry point now says what it has.

    The default is the hosted figure deliberately. A process that forgets to
    call this is treated as the shared one and gets the restrictive limits,
    which is the direction that fails safe.
    """

    global _memory_budget_mb
    budget = int(budget_mb)
    if budget < MEASURED_BASELINE_MB * 2:
        raise ValueError(
            f"A memory budget of {budget} MB leaves nothing for a calculation "
            f"above the measured {MEASURED_BASELINE_MB} MB floor."
        )
    _memory_budget_mb = budget


def memory_budget_mb() -> int:
    """The budget this process is working to."""

    return _memory_budget_mb

#: Marginal peak RSS in MB per Mbp of input. Measured, not estimated; an entry
#: here is what justifies the matching ceiling, and `tests/performance/
#: test_workload_limits.py` holds the two together.
MEASURED_MB_PER_MBP = {
    "orf_analysis": 303.0,
    "translation": 59.0,
    "restriction_mapping": 25.0,
}


def heavy_operation_memory_allowance_mb() -> float:
    """How much memory one heavy operation may claim, from the figures above."""

    return (_memory_budget_mb - MEASURED_BASELINE_MB) * HEAVY_OPERATION_MEMORY_SHARE


def _budget_scale() -> float:
    """This process's allowance as a multiple of the hosted one."""

    hosted = (PUBLIC_MEMORY_BUDGET_MB - MEASURED_BASELINE_MB) * HEAVY_OPERATION_MEMORY_SHARE
    return heavy_operation_memory_allowance_mb() / hosted


def operation_limit(operation: str) -> int:
    """The ceiling in bases for one guarded operation, in this process.

    Exists so that a caller -- a test, usually -- can ask what the limit is
    instead of writing the number down a second time. One test did write it
    down, and lowering the ORF ceiling to something the host can survive
    failed there rather than in the code that was wrong.

    For an operation whose memory cost has been measured, the ceiling scales
    with whatever budget this process declared, so the desktop application is
    not held to a figure derived from a 1 GB shared server. An operation with
    no measurement keeps its fixed ceiling, because scaling a number nobody
    measured would only make it wrong in a new way.
    """

    key = str(operation or "").strip()
    try:
        base = _OPERATION_LIMITS_BP[key]
    except KeyError:
        raise ValueError("Unknown guarded scientific operation.") from None
    if key not in MEASURED_MB_PER_MBP:
        return base
    return int(base * _budget_scale())


_OPERATION_LIMITS_BP = {
    "read_verification": 420_000,
    "sequence_comparison": 200_000,
    # Derived: 350 MB / 303 MB per Mbp = 1.15 Mbp, taken down to a round
    # 1,000,000, which is also where HEAVY_OPERATION_THRESHOLD_BP sits -- so
    # an ORF request at its ceiling is exactly one heavy operation.
    "orf_analysis": 1_000_000,
    # Derived: 350 MB / 59 MB per Mbp = 5.9 Mbp. Translation holds far less
    # than ORF analysis because it keeps no candidate set.
    "translation": 5_000_000,
    "protein_analysis": 1_000_000,
    "protein_expression": 20000,
    "protein_dna_design": 5000,
    "rna_analysis": 1000000,
    "rna_folding": 1500,
    # The next three are far larger than anything their service will accept,
    # and are deliberately left that way. They are NOT dead numbers to be
    # tidied down to the service's cap, because the two guard different
    # quantities: these count the whole document and its background records,
    # while `crispr_design.MAX_TARGET_REGION_BP` (100,000) and
    # `primer_design.MAX_DESIGN_TEMPLATE_BP` (200,000) cap the selected
    # *region*. A 150 kb document with a 50 kb target region is legitimate
    # work today; aligning these to the region caps would refuse it.
    # Measuring them properly means measuring per region, which has not been
    # done -- recorded as unmeasured rather than quietly assumed safe.
    "primer_design": 30_000_000,
    "crispr_discovery": 25_000_000,
    "crispr_off_targets": 30_000_000,
    "restriction_mapping": 1_100_000,
    "plasmid_design": 2_200_000,
    # Likewise bounded inside the service for the path that needs it:
    # `eukaryotic_analysis.RAW_SPLICE_MAX_SEQUENCE_NT` (250,000) applies to
    # raw splice input, not to the cheap coding-sequence path measured at
    # 1.8 MB for 200 kb.
    "eukaryotic_sequence": 25_000_000,
    "protein_targeting": 1_000_000,
    "eukaryotic_cassette": 2_200_000,
}

_ALLOWED_EVENTS = frozenset(
    {
        "admin_login",
        "admin_session",
        "application_session",
        "comment_moderation",
        "comment_submission",
        "comments_service",
        "heavy_workload_capacity",
        "scientific_operation",
        "session_rate_limit",
        "upload_validation",
        "workload_capacity",
        "workload_validation",
    }
)
_ALLOWED_OUTCOMES = frozenset(
    {
        "accepted",
        "blocked",
        "completed",
        "expired",
        "failed",
        "rejected",
        "rejected_file_count",
        "rejected_file_size",
        "rejected_filename",
        "rejected_session_count",
        "rejected_session_size",
        "saved",
        "signed_out",
        "started",
    }
)
_ALLOWED_OPERATIONS = frozenset(
    {
        "",
        *_OPERATION_LIMITS_BP,
        "admin_login_attempt",
        "get",
        "patch",
        "post",
        "public_comment_submission",
    }
)
_ALLOWED_ROLES = frozenset({"", "administrator", "genome", "insert", "plasmid", "public"})


class RateLimitExceeded(RuntimeError):
    """The current browser session exceeded a bounded public action rate."""


class WorkloadBusy(RuntimeError):
    """The hosted process is already at its safe concurrent-work limit."""


@dataclass(frozen=True)
class Workload:
    operation: str
    total_bases: int
    heavy: bool


def _size_bucket(value: int) -> str:
    value = max(0, int(value))
    if value == 0:
        return "none"
    if value <= 10_000:
        return "up_to_10kb"
    if value <= 100_000:
        return "up_to_100kb"
    if value <= 1_000_000:
        return "up_to_1mbp"
    if value <= 5_000_000:
        return "up_to_5mbp"
    return "over_5mbp"


def _duration_bucket(seconds: float) -> str:
    if seconds < 0.25:
        return "under_250ms"
    if seconds < 1:
        return "under_1s"
    if seconds < 5:
        return "under_5s"
    if seconds < 30:
        return "under_30s"
    return "30s_or_more"


def security_event(
    event: str,
    *,
    outcome: str,
    operation: str = "",
    role: str = "",
    size: int = 0,
    duration_seconds: float | None = None,
) -> None:
    """Log an allowlisted, content-free operational event.

    Values are reduced to bounded labels and buckets. This function has no
    parameter for user content or network identifiers by design.
    """
    record = {
        "event": event if event in _ALLOWED_EVENTS else "other",
        "outcome": outcome if outcome in _ALLOWED_OUTCOMES else "other",
        "operation": operation if operation in _ALLOWED_OPERATIONS else "other",
        "role": role if role in _ALLOWED_ROLES else "other",
        "size_bucket": _size_bucket(size),
    }
    if duration_seconds is not None:
        record["duration_bucket"] = _duration_bucket(max(0.0, float(duration_seconds)))
    LOGGER.info("cloneone_security_event %s", json.dumps(record, sort_keys=True))


def enforce_session_rate_limit(
    state: MutableMapping[str, Any],
    action: str,
    *,
    limit: int,
    window_seconds: int,
    global_limit: int | None = None,
    now: float | None = None,
) -> None:
    """Apply a fixed-window limit without storing identity or input content.

    ``limit`` counts one browser session. ``global_limit`` counts every session
    the process is serving and is only applied when a caller asks for one, which
    it must be larger than ``limit`` to mean anything: the two were once the same
    number, so three comments from one visitor closed the form for everybody.

    A caller wants a global cap when a fresh browser session must not be a way
    around the limit -- the administrator sign-in, where it is the retry count
    that matters, not who is retrying -- or as a backstop against a flood on a
    public form, set far above any legitimate use.
    """
    if limit < 1 or window_seconds < 1:
        raise ValueError("Rate-limit settings must be positive.")
    if global_limit is not None and global_limit < limit:
        raise ValueError("A global rate limit cannot be smaller than the session limit.")
    action_key = str(action or "").strip()
    if not action_key or len(action_key) > 64:
        raise ValueError("A bounded rate-limit action is required.")
    timestamp = float(time.monotonic() if now is None else now)

    windows = dict(state.get(RATE_STATE_KEY, {}))
    previous = windows.get(action_key, ())
    session_recent = [float(item) for item in previous if timestamp - float(item) < window_seconds]
    if len(session_recent) >= limit:
        security_event("session_rate_limit", outcome="blocked", operation=action_key)
        raise RateLimitExceeded(
            "Too many requests from this browser session. Please wait and try again."
        )
    session_recent.append(timestamp)
    windows[action_key] = session_recent
    state[RATE_STATE_KEY] = windows

    if global_limit is None:
        return

    with _RATE_LOCK:
        global_windows = {key: list(values) for key, values in _GLOBAL_RATE_WINDOWS.items()}
        global_previous = global_windows.get(action_key, [])
        global_recent = [
            float(item) for item in global_previous if timestamp - float(item) < window_seconds
        ]
        if len(global_recent) >= global_limit:
            security_event("session_rate_limit", outcome="blocked", operation=action_key)
            raise RateLimitExceeded(
                "Too many requests across this deployment. Please wait and try again."
            )
        global_recent.append(timestamp)
        global_windows[action_key] = global_recent
        _GLOBAL_RATE_WINDOWS.clear()
        _GLOBAL_RATE_WINDOWS.update(global_windows)


def session_rate_attempts(
    state: Mapping[str, Any],
    action: str,
    *,
    window_seconds: int,
    now: float | None = None,
) -> int:
    """How many attempts this browser session has already made in the window.

    Read-only: it records nothing. A caller uses it to make the *next* attempt
    slower rather than to decide whether to allow it, which is
    :func:`enforce_session_rate_limit`'s job.
    """
    if window_seconds < 1:
        raise ValueError("Rate-limit settings must be positive.")
    timestamp = float(time.monotonic() if now is None else now)
    windows = state.get(RATE_STATE_KEY, {}) or {}
    previous = windows.get(str(action or "").strip(), ())
    return sum(1 for item in previous if timestamp - float(item) < window_seconds)


def clear_session_rate_window(state: MutableMapping[str, Any], action: str) -> None:
    """Forget this session's attempts for one action, after it succeeded.

    The limiter spends a slot before the caller can know whether the attempt
    was valid, which is the right order -- otherwise an invalid attempt would
    cost nothing. The consequence is that a legitimate sign-in also spends one,
    so an administrator who mistypes a few times and then succeeds would keep
    paying for the mistakes. Calling this on success returns the slots.
    """
    action_key = str(action or "").strip()
    if not action_key:
        return
    windows = dict(state.get(RATE_STATE_KEY, {}) or {})
    if windows.pop(action_key, None) is not None:
        state[RATE_STATE_KEY] = windows


def totp_counter_is_unused(scope: str, counter: int) -> bool:
    """Whether this TOTP counter is newer than any already accepted, recording it.

    A time-based code stays valid for the whole of its window and, with the
    conventional one-step tolerance either side, for up to ninety seconds. For
    that long a code seen over a shoulder, left in a screenshot or carried by a
    clipboard sync can be presented again. Refusing any counter at or below the
    last one accepted spends each code exactly once.

    The record is per process. A deployment running more than one administrator
    process would need shared storage for this to hold across all of them; the
    administrator portal is a single small process, so this is noted rather
    than solved.
    """
    scope_key = str(scope or "").strip() or "default"
    with _TOTP_LOCK:
        if counter <= _LAST_ACCEPTED_TOTP_COUNTER.get(scope_key, -1):
            return False
        _LAST_ACCEPTED_TOTP_COUNTER[scope_key] = counter
        return True


def reset_totp_counters() -> None:
    """Forget every accepted-counter record. For tests, which share one process."""
    with _TOTP_LOCK:
        _LAST_ACCEPTED_TOTP_COUNTER.clear()


def reset_global_rate_windows() -> None:
    """Forget every process-global window. For tests, which share one process."""
    with _RATE_LOCK:
        _GLOBAL_RATE_WINDOWS.clear()


def record_application_session(state: MutableMapping[str, Any]) -> None:
    """Record one anonymous application-start event per Streamlit session."""
    if state.get(SESSION_EVENT_KEY):
        return
    state[SESSION_EVENT_KEY] = True
    security_event("application_session", outcome="started", role="public")


def assess_workload(operation: str, total_bases: int) -> Workload:
    """Validate a scientific workload before allocating calculation results."""
    operation_key = str(operation or "").strip()
    if operation_key not in _OPERATION_LIMITS_BP:
        raise ValueError("Unknown guarded scientific operation.")
    bases = int(total_bases)
    if bases < 0:
        raise ValueError("Workload size cannot be negative.")
    maximum = operation_limit(operation_key)
    if bases > maximum:
        security_event(
            "workload_validation", outcome="rejected", operation=operation_key, size=bases
        )
        message = (
            f"This {operation_key.replace('_', ' ')} request exceeds its limit "
            f"of {maximum:,} bases. Reduce the selected region or background data."
        )
        if operation_key in MEASURED_MB_PER_MBP:
            needed = bases / 1_000_000 * MEASURED_MB_PER_MBP[operation_key]
            message += (
                f" At {bases:,} bases this calculation needs about {needed:,.0f} MB, "
                f"against the {heavy_operation_memory_allowance_mb():,.0f} MB one "
                f"calculation may use in a {_memory_budget_mb:,} MB process."
            )
        raise ValueError(message)
    return Workload(
        operation=operation_key,
        total_bases=bases,
        heavy=bases >= HEAVY_OPERATION_THRESHOLD_BP,
    )


@contextmanager
def guarded_operation(operation: str, total_bases: int) -> Iterator[Workload]:
    """Bound concurrent scientific work and always release acquired slots."""
    workload = assess_workload(operation, total_bases)
    if not _ALL_OPERATION_SLOTS.acquire(blocking=False):
        security_event(
            "workload_capacity", outcome="blocked", operation=operation, size=total_bases
        )
        raise WorkloadBusy("CloneOne is processing several requests. Please retry shortly.")
    heavy_acquired = False
    try:
        if workload.heavy:
            heavy_acquired = _HEAVY_OPERATION_SLOTS.acquire(blocking=False)
            if not heavy_acquired:
                security_event(
                    "heavy_workload_capacity",
                    outcome="blocked",
                    operation=operation,
                    size=total_bases,
                )
                raise WorkloadBusy(
                    "A genome-scale calculation is already running. Please retry when it finishes."
                )
        started = time.monotonic()
        security_event(
            "scientific_operation", outcome="started", operation=operation, size=total_bases
        )
        try:
            yield workload
        except Exception:
            security_event(
                "scientific_operation",
                outcome="failed",
                operation=operation,
                size=total_bases,
                duration_seconds=time.monotonic() - started,
            )
            raise
        else:
            security_event(
                "scientific_operation",
                outcome="completed",
                operation=operation,
                size=total_bases,
                duration_seconds=time.monotonic() - started,
            )
    finally:
        if heavy_acquired:
            _HEAVY_OPERATION_SLOTS.release()
        _ALL_OPERATION_SLOTS.release()
