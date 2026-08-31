from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_public_support_does_not_write_local_drafts():
    showcase = (ROOT / "cloneone" / "ui" / "showcase.py").read_text(encoding="utf-8")
    workbench = (ROOT / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert "save_support_request" not in showcase + workbench
    assert "save_bug_report" not in showcase + workbench
    assert "save_comment" not in showcase + workbench
    assert "mailto:" in showcase
    assert not (ROOT / "cloneone" / "support_feedback.py").exists()


def test_public_support_uses_moderated_comments_service_without_local_storage():
    showcase = (ROOT / "cloneone" / "ui" / "showcase.py").read_text(encoding="utf-8")
    service = (ROOT / "cloneone" / "support_comments.py").read_text(encoding="utf-8")
    assert "## Comments" in showcase
    assert "## Previous Comments" in showcase
    assert "status\": \"eq.approved\"" in service
    assert "filesystem" not in service.lower()
