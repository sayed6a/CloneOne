"""Local, auditable storage for CloneOne comments and support drafts."""

from __future__ import annotations

import re
from datetime import UTC, datetime
from pathlib import Path


def _support_root(workspace_root: str | Path) -> Path:
    root = Path(workspace_root).expanduser().resolve() / ".cloneone_support"
    root.mkdir(parents=True, exist_ok=True)
    return root


def _safe_slug(text: str, fallback: str = "entry") -> str:
    value = re.sub(r"[^A-Za-z0-9._-]+", "_", (text or "").strip()).strip("._-")
    return value[:60] or fallback


def _timestamp() -> tuple[str, str]:
    now = datetime.now(UTC)
    return now.strftime("%Y%m%dT%H%M%SZ"), now.isoformat(timespec="seconds")


def _unique_text_path(folder: Path, stamp: str, slug: str) -> Path:
    path = folder / f"{stamp}_{slug}.txt"
    counter = 1
    while path.exists():
        path = folder / f"{stamp}_{slug}_{counter}.txt"
        counter += 1
    return path


def save_comment(
    workspace_root: str | Path,
    *,
    title: str,
    message: str,
    rating: int | None = None,
) -> Path:
    message = (message or "").strip()
    if not message:
        raise ValueError("Comment or question cannot be empty.")
    folder = _support_root(workspace_root) / "comments"
    folder.mkdir(parents=True, exist_ok=True)
    stamp, submitted_at = _timestamp()
    path = _unique_text_path(folder, stamp, _safe_slug(title, "comment"))
    body = [
        "CloneOne user comment / question",
        f"Submitted (UTC): {submitted_at}",
        f"Title: {(title or 'Untitled comment').strip()}",
    ]
    if rating is not None:
        body.append(f"Review rating: {int(rating)}/5")
    body.extend(["", message, ""])
    path.write_text("\n".join(body), encoding="utf-8")
    return path


def load_comments(workspace_root: str | Path) -> list[dict[str, str]]:
    folder = _support_root(workspace_root) / "comments"
    if not folder.exists():
        return []
    rows: list[dict[str, str]] = []
    for path in sorted(folder.glob("*.txt"), reverse=True):
        try:
            text = path.read_text(encoding="utf-8")
        except OSError:
            continue
        title = path.stem
        for line in text.splitlines():
            if line.startswith("Title: "):
                title = line[7:].strip() or title
                break
        rows.append({"name": path.name, "title": title, "text": text})
    return rows


def save_support_request(
    workspace_root: str | Path,
    *,
    subject: str,
    message: str,
    contact: str = "",
) -> Path:
    subject = (subject or "").strip()
    message = (message or "").strip()
    if not subject or not message:
        raise ValueError("Support subject and message are required.")
    folder = _support_root(workspace_root) / "support_requests"
    folder.mkdir(parents=True, exist_ok=True)
    stamp, submitted_at = _timestamp()
    path = _unique_text_path(folder, stamp, _safe_slug(subject, "support"))
    body = [
        "CloneOne support request",
        f"Prepared (UTC): {submitted_at}",
        f"Subject: {subject}",
        f"Reply contact: {(contact or 'Not provided').strip()}",
        "",
        message,
        "",
    ]
    path.write_text("\n".join(body), encoding="utf-8")
    return path


def save_bug_report(
    workspace_root: str | Path,
    *,
    summary: str,
    description: str,
    steps: str = "",
    window: str = "",
) -> Path:
    summary = (summary or "").strip()
    description = (description or "").strip()
    if not summary or not description:
        raise ValueError("Bug summary and description are required.")
    folder = _support_root(workspace_root) / "Bugs reported by users"
    folder.mkdir(parents=True, exist_ok=True)
    stamp, submitted_at = _timestamp()
    path = _unique_text_path(folder, stamp, _safe_slug(summary, "bug"))
    body = [
        "CloneOne bug report",
        f"Prepared (UTC): {submitted_at}",
        f"Summary: {summary}",
        f"Window/tool: {(window or 'Not specified').strip()}",
        "",
        "Description",
        "-----------",
        description,
        "",
        "Steps to reproduce",
        "------------------",
        (steps or "Not provided").strip(),
        "",
    ]
    path.write_text("\n".join(body), encoding="utf-8")
    return path


def developer_bug_directory(workspace_root: str | Path) -> Path:
    return _support_root(workspace_root) / "Bugs reported by users"
