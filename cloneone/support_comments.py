"""Privacy-conscious moderated comments for the public Support page.

Scientific inputs never pass through this module. Persistent comments require
an explicitly enabled Supabase/PostgREST service; otherwise the public UI stays
read-only and directs visitors to the support email.
"""

from __future__ import annotations

import ipaddress
import json
import os
import urllib.error
import urllib.parse
import urllib.request
import uuid
from dataclasses import dataclass
from datetime import UTC, datetime
from typing import Any

from cloneone.security import security_event

PUBLIC_KEY = "CLONEONE_COMMENTS_ANON_KEY"
ADMIN_KEY = "CLONEONE_COMMENTS_SERVICE_ROLE_KEY"
URL_KEY = "CLONEONE_COMMENTS_URL"
ENABLED_KEY = "CLONEONE_COMMENTS_ENABLED"
ALLOWED_HOST_KEY = "CLONEONE_COMMENTS_ALLOWED_HOST"
TABLE = "cloneone_comments"
MAX_RESPONSE_BYTES = 1024 * 1024


class CommentServiceError(RuntimeError):
    """Safe, user-facing comments service failure."""


@dataclass(frozen=True)
class PublicComment:
    comment_id: str
    display_name: str
    body: str
    admin_reply: str
    published_at: str


class _NoRedirects(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, request, file_pointer, code, message, headers, new_url):
        return None


def _setting(name: str) -> str:
    return str(os.getenv(name, "") or "").strip()


def _enabled() -> bool:
    return _setting(ENABLED_KEY).casefold() in {"1", "true", "yes", "on"}


def _validated_base_url() -> str:
    value = _setting(URL_KEY).rstrip("/")
    parsed = urllib.parse.urlsplit(value)
    if (
        parsed.scheme != "https"
        or not parsed.hostname
        or parsed.username
        or parsed.password
        or parsed.query
        or parsed.fragment
    ):
        raise CommentServiceError("The comments service endpoint is not configured safely.")
    host = parsed.hostname.casefold().rstrip(".")
    try:
        address = ipaddress.ip_address(host)
    except ValueError:
        address = None
    if address and (not address.is_global or address.is_private):
        raise CommentServiceError("The comments service endpoint is not configured safely.")
    allowed_host = _setting(ALLOWED_HOST_KEY).casefold().rstrip(".")
    if allowed_host:
        if host != allowed_host:
            raise CommentServiceError("The comments service endpoint is not on the allowed host.")
    elif not host.endswith(".supabase.co"):
        raise CommentServiceError(
            "Set CLONEONE_COMMENTS_ALLOWED_HOST for a reviewed non-Supabase endpoint."
        )
    return value


def is_configured() -> bool:
    if not (_enabled() and _setting(URL_KEY) and _setting(PUBLIC_KEY)):
        return False
    try:
        _validated_base_url()
    except CommentServiceError:
        return False
    return True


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
    url = _validated_base_url() + "/rest/v1/" + path.lstrip("/")
    data = None if payload is None else json.dumps(payload).encode("utf-8")
    headers = {
        "Accept": "application/json",
        "apikey": key,
        "Authorization": f"Bearer {key}",
        "Content-Type": "application/json",
    }
    if payload is not None:
        headers["Prefer"] = "return=minimal"
    request = urllib.request.Request(url, data=data, method=method, headers=headers)
    try:
        opener = urllib.request.build_opener(_NoRedirects)
        with opener.open(request, timeout=8) as response:
            raw = response.read(MAX_RESPONSE_BYTES + 1)
            if len(raw) > MAX_RESPONSE_BYTES:
                raise CommentServiceError("The comments service returned an invalid response.")
            return json.loads(raw.decode("utf-8")) if raw else None
    except CommentServiceError:
        raise
    except (urllib.error.URLError, urllib.error.HTTPError, json.JSONDecodeError) as exc:
        security_event("comments_service", outcome="failed", operation=method.casefold())
        raise CommentServiceError(
            "Comments are temporarily unavailable. Please try again later."
        ) from exc


def submit_comment(display_name: str, body: str) -> None:
    if not is_configured():
        raise CommentServiceError("Online comments are not configured yet.")
    payload = normalise_submission(display_name, body)
    _request("POST", TABLE, key=_setting(PUBLIC_KEY), payload=payload)
    security_event("comment_submission", outcome="accepted")


def published_comments(limit: int = 50) -> tuple[PublicComment, ...]:
    if not is_configured():
        return ()
    query = urllib.parse.urlencode(
        {
            "select": "id,display_name,body,admin_reply,published_at",
            "status": "eq.approved",
            "order": "published_at.desc",
            "limit": str(max(1, min(limit, 50))),
        }
    )
    rows = _request("GET", f"{TABLE}?{query}", key=_setting(PUBLIC_KEY)) or []
    return tuple(
        PublicComment(
            str(row.get("id", "")),
            str(row.get("display_name", "Anonymous")),
            str(row.get("body", "")),
            str(row.get("admin_reply") or ""),
            str(row.get("published_at") or ""),
        )
        for row in rows
    )


def admin_comments(limit: int = 100) -> tuple[dict[str, Any], ...]:
    key = _setting(ADMIN_KEY)
    if not key:
        raise CommentServiceError("The admin comments key is not configured.")
    query = urllib.parse.urlencode(
        {
            "select": "id,display_name,body,status,admin_reply,created_at,published_at",
            "order": "created_at.desc",
            "limit": str(max(1, min(limit, 100))),
        }
    )
    return tuple(_request("GET", f"{TABLE}?{query}", key=key) or [])


def moderate_comment(comment_id: str, *, status: str, admin_reply: str = "") -> None:
    if status not in {"pending", "approved", "hidden", "deleted"}:
        raise ValueError("Unknown moderation status.")
    try:
        comment_uuid = str(uuid.UUID(str(comment_id)))
    except (ValueError, AttributeError) as exc:
        raise ValueError("The comment identifier is invalid.") from exc
    key = _setting(ADMIN_KEY)
    if not key:
        raise CommentServiceError("The admin comments key is not configured.")
    reply = " ".join(str(admin_reply or "").split())
    if len(reply) > 1200:
        raise ValueError("Admin reply must be 1200 characters or fewer.")
    payload: dict[str, Any] = {"status": status, "admin_reply": reply or None}
    if status == "approved":
        payload["published_at"] = datetime.now(UTC).isoformat()
    identifier = urllib.parse.quote(comment_uuid, safe="")
    _request("PATCH", f"{TABLE}?id=eq.{identifier}", key=key, payload=payload)
    security_event("comment_moderation", outcome="saved", role="administrator")
