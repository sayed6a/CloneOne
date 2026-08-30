"""Minimal, privacy-conscious comments service for the public Support page.

Scientific inputs never pass through this module.  Persistent comments require
an explicitly configured Supabase/PostgREST database; without that configuration
the public UI stays read-only and directs users to the support email.
"""

from __future__ import annotations

import json
import os
from datetime import UTC, datetime
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from typing import Any

PUBLIC_KEY = "CLONEONE_COMMENTS_ANON_KEY"
ADMIN_KEY = "CLONEONE_COMMENTS_SERVICE_ROLE_KEY"
URL_KEY = "CLONEONE_COMMENTS_URL"
TABLE = "cloneone_comments"


class CommentServiceError(RuntimeError):
    """Safe, user-facing comments service failure."""


@dataclass(frozen=True)
class PublicComment:
    comment_id: str
    display_name: str
    body: str
    admin_reply: str
    published_at: str


def _setting(name: str) -> str:
    return str(os.getenv(name, "") or "").strip()


def is_configured() -> bool:
    return bool(_setting(URL_KEY) and _setting(PUBLIC_KEY))


def _clean_text(value: str, *, limit: int, field: str) -> str:
    cleaned = " ".join(str(value or "").split())
    if not cleaned:
        raise ValueError(f"{field} is required.")
    if len(cleaned) > limit:
        raise ValueError(f"{field} must be {limit} characters or fewer.")
    return cleaned


def normalise_submission(display_name: str, body: str) -> dict[str, str]:
    name = " ".join(str(display_name or "").split()) or "Anonymous"
    if len(name) > 60:
        raise ValueError("Display name must be 60 characters or fewer.")
    return {"display_name": name, "body": _clean_text(body, limit=1200, field="Comment")}


def _request(method: str, path: str, *, key: str, payload: Any | None = None) -> Any:
    url = _setting(URL_KEY).rstrip("/") + "/rest/v1/" + path.lstrip("/")
    data = None if payload is None else json.dumps(payload).encode("utf-8")
    request = urllib.request.Request(
        url, data=data, method=method,
        headers={"apikey": key, "Authorization": f"Bearer {key}", "Content-Type": "application/json"},
    )
    try:
        with urllib.request.urlopen(request, timeout=8) as response:  # noqa: S310 - fixed configured HTTPS endpoint
            raw = response.read().decode("utf-8")
            return json.loads(raw) if raw else None
    except (urllib.error.URLError, urllib.error.HTTPError, json.JSONDecodeError) as exc:
        raise CommentServiceError("Comments are temporarily unavailable. Please try again later.") from exc


def submit_comment(display_name: str, body: str) -> None:
    if not is_configured():
        raise CommentServiceError("Online comments are not configured yet.")
    payload = normalise_submission(display_name, body)
    # Status is set server-side by the database default/RLS policy; clients may never publish themselves.
    _request("POST", TABLE, key=_setting(PUBLIC_KEY), payload=payload)


def published_comments(limit: int = 50) -> tuple[PublicComment, ...]:
    if not is_configured():
        return ()
    query = urllib.parse.urlencode({"select": "id,display_name,body,admin_reply,published_at", "status": "eq.approved", "order": "published_at.desc", "limit": str(max(1, min(limit, 50)))})
    rows = _request("GET", f"{TABLE}?{query}", key=_setting(PUBLIC_KEY)) or []
    return tuple(PublicComment(str(row.get("id", "")), str(row.get("display_name", "Anonymous")), str(row.get("body", "")), str(row.get("admin_reply") or ""), str(row.get("published_at") or "")) for row in rows)


def admin_comments(limit: int = 100) -> tuple[dict[str, Any], ...]:
    key = _setting(ADMIN_KEY)
    if not key:
        raise CommentServiceError("The admin comments key is not configured.")
    query = urllib.parse.urlencode({"select": "id,display_name,body,status,admin_reply,created_at,published_at", "order": "created_at.desc", "limit": str(max(1, min(limit, 100)))})
    return tuple(_request("GET", f"{TABLE}?{query}", key=key) or [])


def moderate_comment(comment_id: str, *, status: str, admin_reply: str = "") -> None:
    if status not in {"pending", "approved", "hidden", "deleted"}:
        raise ValueError("Unknown moderation status.")
    key = _setting(ADMIN_KEY)
    if not key:
        raise CommentServiceError("The admin comments key is not configured.")
    reply = " ".join(str(admin_reply or "").split())
    if len(reply) > 1200:
        raise ValueError("Admin reply must be 1200 characters or fewer.")
    payload: dict[str, Any] = {"status": status, "admin_reply": reply or None}
    if status == "approved":
        payload["published_at"] = datetime.now(UTC).isoformat()
    _request("PATCH", f"{TABLE}?id=eq.{urllib.parse.quote(str(comment_id), safe='')}", key=key, payload=payload)
