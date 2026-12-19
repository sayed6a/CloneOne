"""Privacy-conscious moderated comments for the public Support page.

Scientific inputs never pass through this module. Persistent comments require
an explicitly enabled Supabase/PostgREST service or private Git repository; otherwise the public UI stays
read-only and directs visitors to the support email.
"""

from __future__ import annotations

import ipaddress
import base64
import re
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
    institution: str = ""
    parent_id: str = ""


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
    if _use_git():
        return bool(_enabled() and _setting('CLONEONE_COMMENTS_GITHUB_TOKEN') and
                    re.fullmatch(r'[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+', _setting('CLONEONE_COMMENTS_GITHUB_REPOSITORY')))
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


def normalise_submission(display_name: str, body: str, institution: str = "", parent_id: str = "") -> dict[str, str]:
    name = " ".join(str(display_name or "").split()) or "Anonymous"
    if len(name) > 60:
        raise ValueError("Display name must be 60 characters or fewer.")
    data = {"display_name": name, "body": _clean_text(body, limit=1200, field="Comment")}
    if institution: data['institution']=_clean_text(institution,limit=160,field='Institution')
    if parent_id:
        try: data['parent_id']=str(uuid.UUID(str(parent_id)))
        except ValueError as exc: raise ValueError('Select a published comment to reply to.') from exc
    return data


def _request(method: str, path: str, *, key: str, payload: Any | None = None) -> Any:
    url = _validated_base_url() + "/rest/v1/" + path.lstrip("/")
    data = None if payload is None else json.dumps(payload).encode("utf-8")
    headers = {
        "Accept": "application/json",
        "apikey": key,
        "Authorization": f"Bearer {key}",
        "Content-Type": "application/json",
    }
    if method == "HEAD":
        headers["Prefer"] = "count=exact"
    elif payload is not None:
        headers["Prefer"] = "return=minimal"
    request = urllib.request.Request(url, data=data, method=method, headers=headers)
    try:
        opener = urllib.request.build_opener(_NoRedirects)
        with opener.open(request, timeout=8) as response:
            if method == "HEAD":
                total = response.headers.get("Content-Range", "").split("/")[-1]
                if not total.isdecimal():
                    raise CommentServiceError("Comment count unavailable.")
                return int(total)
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


def submit_comment(display_name: str, body: str, institution: str = "", parent_id: str = "") -> None:
    if not is_configured():
        raise CommentServiceError("Online comments are not configured yet.")
    payload = normalise_submission(display_name, body, institution, parent_id)
    if _use_git():
        identifier=str(uuid.uuid4())
        def append(rows):
            if payload.get('parent_id') and not _published_chain(payload['parent_id'],rows):
                raise ValueError('The parent comment is no longer published.')
            if any(r.get('id')==identifier for r in rows): return rows
            return rows+[dict(payload,id=identifier,status='pending',admin_reply='',published_at='',created_at=datetime.now(UTC).isoformat())]
        _git_update(append,'Add comment for moderation')
    else:
        _request("POST", TABLE, key=_setting(PUBLIC_KEY), payload=payload)
    security_event("comment_submission", outcome="accepted")


def published_comments(limit: int = 50) -> tuple[PublicComment, ...]:
    if not is_configured():
        return ()
    if _use_git():
        rows,_=_git_read()
        rows=[r for r in rows if _published_chain(r.get('id',''),rows)]
        rows=sorted(rows,key=lambda r:r.get('published_at',''))[-max(1,min(limit,50)):]
        return tuple(PublicComment(str(r['id']),str(r.get('display_name','Anonymous')),str(r.get('body','')),
            str(r.get('admin_reply','')),str(r.get('published_at','')),str(r.get('institution','')),str(r.get('parent_id',''))) for r in rows)
    query = urllib.parse.urlencode(
        {
            "select": "id,display_name,body,admin_reply,published_at,institution,parent_id",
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
            str(row.get("institution") or ""),
            str(row.get("parent_id") or ""),
        )
        for row in rows
    )


def pending_count() -> int:
    if _use_git():
        rows, _ = _git_read()
        return sum(row["status"] == "pending" for row in rows)
    key = _setting(ADMIN_KEY)
    if not key:
        raise CommentServiceError("The admin comments key is not configured.")
    return _request("HEAD", f"{TABLE}?select=id&status=eq.pending&limit=1", key=key)


def admin_comments(limit: int = 100, *, offset: int = 0) -> tuple[dict[str, Any], ...]:
    if _use_git():
        rows, _ = _git_read()
        rows.sort(key=lambda row: (row.get("created_at", ""), row["id"]), reverse=True)
        return tuple(rows[offset:offset + max(1, min(limit, 500))])
    key = _setting(ADMIN_KEY)
    if not key:
        raise CommentServiceError("The admin comments key is not configured.")
    query = urllib.parse.urlencode(
        {
            "select": "id,display_name,body,status,admin_reply,created_at,published_at,institution,parent_id",
            "order": "created_at.desc,id.desc",
            "offset": str(offset),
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
    redaction = {}
    if status == "deleted":
        admin_reply = ""
        redaction = dict(display_name="[deleted]", body="[deleted]", institution="", published_at=None)
    if _use_git():
        reply=' '.join(str(admin_reply or '').split())
        if len(reply)>1200: raise ValueError('Admin reply must be 1200 characters or fewer.')
        def update(rows):
            row=next((r for r in rows if r.get('id')==comment_uuid),None)
            if row is None: raise ValueError('Comment was not found.')
            row.update(status=status, admin_reply=reply, **redaction)
            if status=='approved': row['published_at']=datetime.now(UTC).isoformat()
            return rows
        _git_update(update,'Moderate support comment')
        return
    key = _setting(ADMIN_KEY)
    if not key:
        raise CommentServiceError("The admin comments key is not configured.")
    reply = " ".join(str(admin_reply or "").split())
    if len(reply) > 1200:
        raise ValueError("Admin reply must be 1200 characters or fewer.")
    payload: dict[str, Any] = {"status": status, "admin_reply": reply or None, **redaction}
    if status == "approved":
        payload["published_at"] = datetime.now(UTC).isoformat()
    identifier = urllib.parse.quote(comment_uuid, safe="")
    _request("PATCH", f"{TABLE}?id=eq.{identifier}", key=key, payload=payload)
    security_event("comment_moderation", outcome="saved", role="administrator")


def _use_git():
    return _setting('CLONEONE_COMMENTS_BACKEND').casefold()=='github'


def _git_request(method, suffix, payload=None, *, missing_ok=False):
    if not is_configured(): raise CommentServiceError('Git comments are not configured.')
    repository=_setting('CLONEONE_COMMENTS_GITHUB_REPOSITORY')
    request=urllib.request.Request('https://api.github.com/repos/'+repository+suffix,
        data=json.dumps(payload).encode() if payload is not None else None,method=method,
        headers={'Accept':'application/vnd.github+json','Content-Type':'application/json',
                 'Authorization':'Bearer '+_setting('CLONEONE_COMMENTS_GITHUB_TOKEN'),
                 'X-GitHub-Api-Version':'2022-11-28','User-Agent':'CloneOne-support-comments'})
    try:
        with urllib.request.build_opener(_NoRedirects).open(request,timeout=10) as response:
            raw=response.read(MAX_RESPONSE_BYTES+1)
            if len(raw)>MAX_RESPONSE_BYTES: raise CommentServiceError('Comments storage has reached its response limit.')
            return json.loads(raw)
    except urllib.error.HTTPError as exc:
        if exc.code==404 and missing_ok: return None
        if exc.code==409: raise _CommentConflict() from exc
        raise CommentServiceError('Git comments are temporarily unavailable; no success was recorded.') from exc
    except (urllib.error.URLError,ValueError,TimeoutError,OSError,UnicodeError) as exc:
        raise CommentServiceError('Git comments are temporarily unavailable; no success was recorded.') from exc


class _CommentConflict(CommentServiceError):
    pass


def _git_read():
    repo=_git_request('GET','')
    if not repo.get('private'):
        raise CommentServiceError('Use a private comments repository so pending comments are not publicly exposed through Git history.')
    branch=_setting('CLONEONE_COMMENTS_GITHUB_BRANCH') or repo.get('default_branch','main')
    item=_git_request('GET','/contents/comments.json?'+urllib.parse.urlencode({'ref':branch}),missing_ok=True)
    if item is None: return [],{'branch':branch}
    try:
        if item.get('type')!='file' or item.get('encoding')!='base64': raise ValueError()
        raw=base64.b64decode(item['content'])
        rows=json.loads(raw)
        if not isinstance(rows,list) or len(rows)>500 or any(not isinstance(r,dict) for r in rows): raise ValueError()
        ids=set()
        for row in rows:
            ident=str(uuid.UUID(row['id']))
            if ident in ids or row.get('status') not in {'pending','approved','hidden','deleted'}: raise ValueError()
            ids.add(ident)
            if not isinstance(row.get('body'),str) or not isinstance(row.get('display_name'),str): raise ValueError()
            if row.get('parent_id'): uuid.UUID(row['parent_id'])
        return rows,{'branch':branch,'sha':item['sha']}
    except (ValueError,KeyError,TypeError) as exc:
        raise CommentServiceError('Comments storage has an invalid format; existing data was not overwritten.') from exc


def _git_update(transform, message):
    # SHA compare-and-swap prevents one user's submission overwriting another.
    for attempt in range(3):
        rows,metadata=_git_read()
        updated=transform(rows)
        raw=json.dumps(updated,ensure_ascii=False,indent=2).encode()
        # Keep space for moderation decisions and replies.
        if len(updated) > len(rows) and (len(updated) > 475 or len(raw) > 600_000):
            raise CommentServiceError("Archive older discussions before accepting more comments.")
        if len(updated)>500 or len(raw)>650_000:
            raise CommentServiceError('The comments store is full. Contact support to archive existing discussions.')
        try:
            _git_request('PUT','/contents/comments.json',dict(metadata,message=message,content=base64.b64encode(raw).decode()))
            return
        except _CommentConflict:
            if attempt==2: raise CommentServiceError('Another comment changed the store. Please submit again.')


def _published_chain(identifier, rows):
    index={r.get('id'):r for r in rows}; seen=set()
    while identifier:
        if identifier in seen or len(seen)>=20: return False
        seen.add(identifier); row=index.get(identifier)
        if not row or row.get('status')!='approved': return False
        identifier=row.get('parent_id')
    return bool(seen)
