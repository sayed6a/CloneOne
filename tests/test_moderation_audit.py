import uuid

import pytest

from cloneone import support_comments as comments


def test_pending_outside_first_page(monkeypatch):
    rows = [dict(id=str(i), created_at=f"{i:03}", status="approved") for i in range(101)]
    rows[0]["status"] = "pending"
    monkeypatch.setattr(comments, "_use_git", lambda: True)
    monkeypatch.setattr(comments, "_git_read", lambda: (rows, {}))
    assert len(comments.admin_comments()) == 100
    assert comments.pending_count() == 1
    assert comments.admin_comments(offset=100)[0]["id"] == "0"


@pytest.mark.parametrize("git", [True, False])
def test_delete_redacts_current_content(monkeypatch, git):
    row = dict(id=str(uuid.uuid4()), display_name="Name", body="Text", institution="Lab",
               published_at="2025", admin_reply="Reply")
    monkeypatch.setattr(comments, "_use_git", lambda: git)
    monkeypatch.setattr(comments, "_setting", lambda key: "test")
    monkeypatch.setattr(comments, "_git_update", lambda transform, message: transform([row]))

    def patch(method, path, *, key, payload):
        assert method == "PATCH" and row["id"] in path
        row.update(payload)

    monkeypatch.setattr(comments, "_request", patch)
    comments.moderate_comment(row["id"], status="deleted", admin_reply="Reply")
    assert row["display_name"] == row["body"] == "[deleted]"
    assert not any(row[k] for k in ("admin_reply", "institution", "published_at"))
    assert row["status"] == "deleted"


def test_supabase_count_and_page(monkeypatch):
    def request(method, path, *, key):
        if method == "HEAD":
            assert "status=eq.pending" in path
            return 101
        assert "offset=100" in path and "limit=50" in path
        return []

    monkeypatch.setattr(comments, "_request", request)
    monkeypatch.setattr(comments, "_use_git", lambda: False)
    monkeypatch.setattr(comments, "_setting", lambda key: "test")
    assert comments.pending_count() == 101
    assert comments.admin_comments(50, offset=100) == ()
