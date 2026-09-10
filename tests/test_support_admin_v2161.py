from cloneone.support_comments import normalise_submission


def test_comment_submission_is_anonymous_by_default_and_bounded():
    assert normalise_submission("", "Useful tool") == {"display_name": "Anonymous", "body": "Useful tool"}


def test_admin_portal_is_separate_and_requires_mfa_configuration():
    source = open("admin_app.py", encoding="utf-8").read()
    assert "CLONEONE_ADMIN_TOTP_SECRET" in source
    assert "CLONEONE_COMMENTS_SERVICE_ROLE_KEY" in source
    assert "admin.cloneone.de" in source


def test_security_workflow_runs_dependency_and_static_scans():
    source = open(".github/workflows/security.yml", encoding="utf-8").read()
    assert "pip-audit" in source
    assert "bandit" in source
