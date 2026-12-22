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
from collections.abc import Iterator, MutableMapping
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

# One Community Cloud process serves all sessions. Keep enough capacity for
# small interactive calculations while ensuring one genome-scale operation
# cannot be multiplied into an avoidable memory/CPU spike.
_ALL_OPERATION_SLOTS = threading.BoundedSemaphore(8)
_HEAVY_OPERATION_SLOTS = threading.BoundedSemaphore(1)

_OPERATION_LIMITS_BP = {
    "read_verification": 420_000,
    "sequence_comparison": 200_000,
    "orf_analysis": 25_000_000,
    "translation": 25_000_000,
    "protein_analysis": 1_000_000,
    "protein_expression": 20000,
    "protein_dna_design": 5000,
    "rna_analysis": 1000000,
    "rna_folding": 1500,
    "primer_design": 30_000_000,
    "crispr_discovery": 25_000_000,
    "crispr_off_targets": 30_000_000,
    "restriction_mapping": 1_100_000,
    "plasmid_design": 2_200_000,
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
    maximum = _OPERATION_LIMITS_BP[operation_key]
    if bases > maximum:
        security_event(
            "workload_validation", outcome="rejected", operation=operation_key, size=bases
        )
        raise ValueError(
            f"This {operation_key.replace('_', ' ')} request exceeds its hosted beta limit "
            f"of {maximum:,} bases. Reduce the selected region or background data."
        )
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
