import json
import logging
from pathlib import Path

import pytest

from cloneone import __version__
from cloneone.deployment import clear_all_session_data
from cloneone.operations import (
    deployment_readiness,
    safe_dashboard_links,
    summarize_security_events,
)
from cloneone.security import (
    RATE_STATE_KEY,
    SESSION_EVENT_KEY,
    record_application_session,
)

ROOT = Path(__file__).resolve().parents[1]


def _public_environment(**updates):
    environment = {
        "CLONEONE_DEPLOYMENT_ROLE": "public",
        "CLONEONE_EXPECTED_VERSION": __version__,
        "CLONEONE_DEPLOYMENT_SHA": "0123456789" * 4,
        "CLONEONE_PUBLIC_APP_URL": "https://cloneone.streamlit.app",
        "CLONEONE_COMMENTS_ENABLED": "false",
    }
    environment.update(updates)
    return environment


def test_public_deployment_readiness_accepts_safe_minimal_configuration():
    report = deployment_readiness(_public_environment())
    assert report["ready"] is True
    assert report["role"] == "public"
    assert all("0123456789abcdef" not in item["detail"] for item in report["checks"])


@pytest.mark.parametrize(
    "secret_name",
    (
        "CLONEONE_ADMIN_PASSWORD_HASH",
        "CLONEONE_ADMIN_TOTP_SECRET",
        "CLONEONE_COMMENTS_SERVICE_ROLE_KEY",
    ),
)
def test_public_deployment_rejects_admin_or_service_role_secrets(secret_name):
    report = deployment_readiness(_public_environment(**{secret_name: "synthetic-secret"}))
    assert report["ready"] is False
    rendered = json.dumps(report)
    assert "synthetic-secret" not in rendered


def test_public_comments_must_be_explicit_and_safely_configured():
    enabled = _public_environment(
        CLONEONE_COMMENTS_ENABLED="true",
        CLONEONE_COMMENTS_URL="https://project.supabase.co",
        CLONEONE_COMMENTS_ANON_KEY="synthetic-public-key",
    )
    assert deployment_readiness(enabled)["ready"] is True
    enabled["CLONEONE_COMMENTS_URL"] = "http://127.0.0.1"
    assert deployment_readiness(enabled)["ready"] is False


def test_admin_readiness_does_not_require_comments_to_be_enabled():
    report = deployment_readiness(
        {
            "CLONEONE_ADMIN_EMAIL": "admin@example.invalid",
            "CLONEONE_ADMIN_PASSWORD_HASH": "configured",
            "CLONEONE_ADMIN_TOTP_SECRET": "configured",
        },
        role="admin",
    )
    assert report["ready"] is True


def test_dashboard_links_allow_https_and_drop_unsafe_endpoints():
    links = safe_dashboard_links(
        {
            "CLONEONE_STREAMLIT_ANALYTICS_URL": "https://share.streamlit.io/workspace",
            "CLONEONE_GITHUB_ACTIONS_URL": "http://github.example.invalid/actions",
            "CLONEONE_SUPABASE_DASHBOARD_URL": "https://127.0.0.1/project",
        }
    )
    assert links == (("Streamlit app analytics", "https://share.streamlit.io/workspace"),)


def test_session_event_is_anonymous_once_and_survives_data_clear(caplog):
    state = {RATE_STATE_KEY: {"public_comment_submission": [1.0]}}
    with caplog.at_level(logging.INFO, logger="cloneone.security"):
        record_application_session(state)
        record_application_session(state)
    assert caplog.text.count('"event": "application_session"') == 1
    clear_all_session_data(state, preserve_navigation=False)
    assert state[SESSION_EVENT_KEY] is True
    assert state[RATE_STATE_KEY] == {"public_comment_submission": [1.0]}


def test_log_summary_aggregates_allowlisted_buckets_without_repeating_other_text():
    lines = [
        "prefix cloneone_security_event "
        + json.dumps(
            {
                "event": "application_session",
                "outcome": "started",
                "operation": "",
                "role": "public",
                "size_bucket": "none",
            }
        ),
        "prefix cloneone_security_event "
        + json.dumps(
            {
                "event": "scientific_operation",
                "outcome": "completed",
                "operation": "orf_analysis",
                "role": "",
                "size_bucket": "up_to_10kb",
                "duration_bucket": "under_1s",
            }
        ),
        "private@example.invalid ATGCGT should never be copied",
        "prefix cloneone_security_event "
        + json.dumps(
            {
                "event": "private@example.invalid",
                "outcome": "ATGCGT",
                "operation": "patient-sequence",
                "size_bucket": "private",
            }
        ),
    ]
    summary = summarize_security_events(lines)
    rendered = json.dumps(summary)
    assert summary["events_seen"] == 3
    assert summary["application_sessions"] == 1
    assert summary["operations"]["orf_analysis"]["completed"] == 1
    assert summary["operations"]["other"]["other"] == 1
    assert "private@example.invalid" not in rendered
    assert "ATGCGT" not in rendered


def test_operations_workflows_and_verification_controls_are_shipped():
    health = (ROOT / ".github" / "workflows" / "deployment-health.yml").read_text(encoding="utf-8")
    release = (ROOT / ".github" / "workflows" / "release-evidence.yml").read_text(encoding="utf-8")
    verifier = (ROOT / "deployment" / "verify_comments_permissions.sql").read_text(encoding="utf-8")
    assert "/_stcore/health" in health
    assert "CLONEONE_PUBLIC_APP_URL" in health
    assert "python -m pytest -q" in release
    assert "git archive" not in release
    assert "CloneOne-source.zip" not in release
    assert not any(
        word in verifier.casefold() for word in ("insert into", "update ", "delete from")
    )


def test_deployment_readiness_rejects_abbreviated_sha():
    report = deployment_readiness(_public_environment(CLONEONE_DEPLOYMENT_SHA="abcdef1"))
    assert not report["ready"]
