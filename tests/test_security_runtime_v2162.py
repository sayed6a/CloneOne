import hashlib
import importlib.util
import logging
import tomllib
from pathlib import Path
from types import SimpleNamespace

import pytest

from cloneone.deployment import (
    MAX_UPLOAD_FILENAME_CHARACTERS,
    MAX_UPLOAD_FILES_PER_SESSION,
    MAX_UPLOAD_FILES_PER_SLOT,
    register_uploads,
    validate_uploads,
)
from cloneone.security import (
    RateLimitExceeded,
    WorkloadBusy,
    assess_workload,
    enforce_session_rate_limit,
    guarded_operation,
    operation_limit,
    security_event,
)
from cloneone.support_comments import is_configured

ROOT = Path(__file__).resolve().parents[1]


def _upload(name: str = "input.fa", size: int = 4):
    return SimpleNamespace(name=name, size=size)


def test_upload_counts_and_filenames_are_bounded_before_parsing():
    with pytest.raises(ValueError, match=str(MAX_UPLOAD_FILES_PER_SLOT)):
        validate_uploads(
            [_upload(name=f"{index}.fa") for index in range(MAX_UPLOAD_FILES_PER_SLOT + 1)],
            role="insert",
        )
    with pytest.raises(ValueError, match="invalid or too long"):
        validate_uploads(
            _upload(name="x" * (MAX_UPLOAD_FILENAME_CHARACTERS + 1)),
            role="insert",
        )
    with pytest.raises(ValueError, match="invalid or too long"):
        validate_uploads(_upload(name="bad\nname.fa"), role="insert")

    state = {}
    for index in range(MAX_UPLOAD_FILES_PER_SESSION):
        register_uploads(
            state,
            slot=f"slot-{index}",
            uploaded=_upload(),
            role="insert",
        )
    with pytest.raises(ValueError, match=str(MAX_UPLOAD_FILES_PER_SESSION)):
        register_uploads(state, slot="one-too-many", uploaded=_upload(), role="insert")


def test_session_rate_limiter_is_bounded_and_clears_by_window():
    state = {}
    enforce_session_rate_limit(
        state, "public_comment_submission", limit=2, window_seconds=60, now=0
    )
    enforce_session_rate_limit(
        state, "public_comment_submission", limit=2, window_seconds=60, now=1
    )
    with pytest.raises(RateLimitExceeded):
        enforce_session_rate_limit(
            state,
            "public_comment_submission",
            limit=2,
            window_seconds=60,
            now=2,
        )
    enforce_session_rate_limit(
        state,
        "public_comment_submission",
        limit=2,
        window_seconds=60,
        now=61,
    )


def test_admin_login_rate_limit_is_not_reset_by_new_sessions():
    """A deployment-wide cap is asked for by name; sign-in asks for one.

    Public comments ask for a much larger one, so that three comments from one
    visitor no longer close the form for everybody: see
    tests/test_comment_rate_limit_per_session.py, which also checks that
    _login() really passes a cap.
    """
    first_session = {}
    second_session = {}
    enforce_session_rate_limit(
        first_session,
        "admin_login_attempt",
        limit=2,
        global_limit=2,
        window_seconds=60,
        now=0,
    )
    enforce_session_rate_limit(
        first_session,
        "admin_login_attempt",
        limit=2,
        global_limit=2,
        window_seconds=60,
        now=1,
    )
    with pytest.raises(RateLimitExceeded):
        enforce_session_rate_limit(
            second_session,
            "admin_login_attempt",
            limit=2,
            global_limit=2,
            window_seconds=60,
            now=2,
        )


def test_workload_limits_and_heavy_capacity_gate():
    # The ceiling is read from the module rather than written in here. It used
    # to be spelled "25,000,000" in this assertion, so lowering it to a figure
    # the host can actually survive (C-02) failed here rather than in the code
    # that was wrong -- a test pinning a number it does not own.
    ceiling = operation_limit("orf_analysis")
    assert assess_workload("orf_analysis", ceiling).heavy is True
    with pytest.raises(ValueError, match=f"{ceiling:,}"):
        assess_workload("orf_analysis", ceiling + 1)
    with (
        guarded_operation("orf_analysis", 1_000_000),
        pytest.raises(WorkloadBusy, match="genome-scale"),
        guarded_operation("translation", 1_000_000),
    ):
        pass


def test_security_logger_allowlist_drops_arbitrary_sensitive_labels(caplog):
    secret = "private@example.invalid-ATGCGT"
    with caplog.at_level(logging.INFO, logger="cloneone.security"):
        security_event(secret, outcome=secret, operation=secret, role=secret, size=42)
    assert secret not in caplog.text
    assert '"event": "other"' in caplog.text
    assert '"operation": "other"' in caplog.text


def test_comments_require_explicit_enablement_and_a_reviewed_https_host(monkeypatch):
    monkeypatch.setenv("CLONEONE_COMMENTS_URL", "https://project.supabase.co")
    monkeypatch.setenv("CLONEONE_COMMENTS_ANON_KEY", "public-test-key")
    monkeypatch.delenv("CLONEONE_COMMENTS_ENABLED", raising=False)
    assert is_configured() is False
    monkeypatch.setenv("CLONEONE_COMMENTS_ENABLED", "true")
    assert is_configured() is True
    monkeypatch.setenv("CLONEONE_COMMENTS_URL", "http://project.supabase.co")
    assert is_configured() is False
    monkeypatch.setenv("CLONEONE_COMMENTS_URL", "https://127.0.0.1")
    monkeypatch.setenv("CLONEONE_COMMENTS_ALLOWED_HOST", "127.0.0.1")
    assert is_configured() is False


def test_admin_password_format_requires_strong_bounded_pbkdf2():
    spec = importlib.util.spec_from_file_location("cloneone_admin_app_test", ROOT / "admin_app.py")
    module_under_test = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module_under_test)
    salt = "0123456789abcdef"
    password = "synthetic-test-password"
    digest = hashlib.pbkdf2_hmac(
        "sha256",
        password.encode(),
        salt.encode(),
        module_under_test.MINIMUM_PBKDF2_ROUNDS,
    ).hex()
    encoded = "sha256$" + str(module_under_test.MINIMUM_PBKDF2_ROUNDS) + "$" + salt + "$" + digest
    assert module_under_test._password_ok(password, encoded) is True
    assert module_under_test._password_ok("wrong", encoded) is False
    assert module_under_test._password_ok(password, "sha1$600000$" + salt + "$" + digest) is False


def test_database_and_repository_security_controls_are_present():
    sql = (ROOT / "deployment" / "supabase_comments.sql").read_text(encoding="utf-8")
    assert "revoke all on table public.cloneone_comments from anon, authenticated" in sql
    assert "grant insert (display_name, body)" in sql
    assert "where status = 'pending'" in sql
    assert ">= 1000" in sql
    assert (ROOT / ".github" / "workflows" / "codeql.yml").exists()
    assert (ROOT / ".github" / "workflows" / "security.yml").exists()
    assert (ROOT / ".github" / "dependabot.yml").exists()
    assert not (ROOT / "cloneone" / "ui" / "auth_ui.py").exists()
    with (ROOT / ".streamlit" / "config.toml").open("rb") as handle:
        config = tomllib.load(handle)
    assert config["server"]["enableXsrfProtection"] is True
    assert config["server"]["enableCORS"] is True
    assert config["server"]["enableWebsocketCompression"] is False


@pytest.mark.parametrize(
    ("relative_path", "operation"),
    (
        ("cloneone/ui/orf_finder.py", "orf_analysis"),
        ("cloneone/ui/translate.py", "translation"),
        ("cloneone/ui/design_primers.py", "primer_design"),
        ("cloneone/ui/crispr_guide_finder.py", "crispr_discovery"),
        ("cloneone/ui/crispr_guide_finder.py", "crispr_off_targets"),
        ("cloneone/ui/restriction_mapper.py", "restriction_mapping"),
        ("cloneone/ui/design_plasmid.py", "plasmid_design"),
    ),
)
def test_expensive_ui_operations_use_capacity_gates(relative_path, operation):
    source = (ROOT / relative_path).read_text(encoding="utf-8")
    assert f'guarded_operation("{operation}"' in source
