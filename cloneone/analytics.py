"""Disabled-by-default, content-free public route analytics boundary."""

from __future__ import annotations

import json
import logging
import os
from collections.abc import MutableMapping
from typing import Any

from cloneone import __version__
from cloneone.public_tools import public_tool_by_id

LOGGER = logging.getLogger("cloneone.analytics")
PUBLIC_EVENT_MARKER = "cloneone_public_event "
_ALLOWED_EVENTS = frozenset({"direct_tool_view"})
_STATE_PREFIX = "cloneone_public_event_recorded_v2180_"


def analytics_enabled(environment: dict[str, str] | None = None) -> bool:
    env = os.environ if environment is None else environment
    return str(env.get("CLONEONE_PUBLIC_ANALYTICS_ENABLED", "") or "").strip().casefold() in {
        "1",
        "true",
        "yes",
        "on",
    }


def record_public_tool_event(
    event: str,
    *,
    tool_id: str,
    state: MutableMapping[str, Any],
    environment: dict[str, str] | None = None,
) -> bool:
    """Record one allowlisted tool-view event without user or scientific data."""
    if event not in _ALLOWED_EVENTS:
        raise ValueError("Unsupported public analytics event.")
    public_tool_by_id(tool_id)  # Reject arbitrary labels before any log write.
    if not analytics_enabled(environment):
        return False
    state_key = f"{_STATE_PREFIX}{event}_{tool_id}"
    if state.get(state_key):
        return False
    payload = {"event": event, "tool_id": tool_id, "version": __version__}
    LOGGER.info("%s%s", PUBLIC_EVENT_MARKER, json.dumps(payload, sort_keys=True))
    state[state_key] = True
    return True
