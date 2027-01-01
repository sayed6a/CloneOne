from pathlib import Path

from cloneone.support_comments import normalise_submission

# Paths resolved from this file, not from the working directory. A relative
# path here only finds anything when pytest happens to be started at the
# repository root, which every other test in the suite avoids relying on.
ROOT = Path(__file__).resolve().parents[1]


def test_comment_submission_is_anonymous_by_default_and_bounded():
    assert normalise_submission("", "Useful tool") == {"display_name": "Anonymous", "body": "Useful tool"}


def test_admin_portal_is_separate_and_requires_mfa_configuration():
    source = (ROOT / "admin_app.py").read_text(encoding="utf-8")
    assert "CLONEONE_ADMIN_TOTP_SECRET" in source
    assert "CLONEONE_COMMENTS_SERVICE_ROLE_KEY" in source
    assert "admin.cloneone.de" in source


def test_security_workflow_runs_dependency_and_static_scans():
    source = (ROOT / ".github" / "workflows" / "security.yml").read_text(encoding="utf-8")
    assert "pip-audit" in source
    assert "bandit" in source
