"""Privacy-safe deployment readiness and aggregate operations helpers."""

from __future__ import annotations

import ipaddress
import json
import os
import re
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass
from pathlib import Path
from urllib.parse import urlsplit

from cloneone import __version__
from cloneone.preflight import python_gate

MAX_SECURITY_LOG_BYTES = 50 * 1024 * 1024
SECURITY_EVENT_MARKER = "cloneone_security_event "
DEPLOYMENT_ROLES = frozenset({"local", "public", "admin"})

# A process that has not declared its role is assumed to be the public one.
#
# The alternative default, "local", is the assumption that fails open: a public
# deployment that simply forgot to set CLONEONE_DEPLOYMENT_ROLE would skip the
# public-only checks below -- including public secret isolation -- and report
# them as passed. A missing variable would then produce a pass rather than a
# failure, which is the wrong direction for the one control standing between a
# configuration slip and an unprotected comments store.
#
# This is the same argument already accepted for the per-operation memory
# ceiling in cloneone/security.py: a process that has not said otherwise is
# assumed to be the shared one, because that is the assumption that fails safe.
# Local development and the desktop build therefore declare themselves with
# CLONEONE_DEPLOYMENT_ROLE=local; see DEVELOPMENT.md.
DEFAULT_DEPLOYMENT_ROLE = "public"

PUBLIC_FORBIDDEN_KEYS = (
    "CLONEONE_ADMIN_EMAIL",
    "CLONEONE_ADMIN_PASSWORD_HASH",
    "CLONEONE_ADMIN_TOTP_SECRET",
    "CLONEONE_COMMENTS_SERVICE_ROLE_KEY",
)
ADMIN_REQUIRED_KEYS = (
    "CLONEONE_ADMIN_EMAIL",
    "CLONEONE_ADMIN_PASSWORD_HASH",
    "CLONEONE_ADMIN_TOTP_SECRET",
)
DASHBOARD_LINKS = (
    ("CLONEONE_ANALYTICS_DASHBOARD_URL", "Aggregate analytics dashboard"),
    ("CLONEONE_STREAMLIT_ANALYTICS_URL", "Streamlit app analytics"),
    ("CLONEONE_STREAMLIT_LOGS_URL", "Streamlit cloud logs"),
    ("CLONEONE_GITHUB_ACTIONS_URL", "GitHub deployment checks"),
    ("CLONEONE_GITHUB_SECURITY_URL", "GitHub security results"),
    ("CLONEONE_SUPABASE_DASHBOARD_URL", "Comments database dashboard"),
)

_KNOWN_EVENTS = frozenset(
    {
        "admin_login",
        "admin_session",
        "application_session",
        "comment_moderation",
        "comment_submission",
        "comments_service",
        "heavy_workload_capacity",
        "scientific_operation",
        "session_rate_limit",
        "upload_validation",
        "workload_capacity",
        "workload_validation",
        "other",
    }
)
_KNOWN_OUTCOMES = frozenset(
    {
        "accepted",
        "blocked",
        "completed",
        "expired",
        "failed",
        "rejected",
        "rejected_file_count",
        "rejected_file_size",
        "rejected_filename",
        "rejected_session_count",
        "rejected_session_size",
        "saved",
        "signed_out",
        "started",
        "other",
    }
)
_KNOWN_OPERATIONS = frozenset(
    {
        "",
        "admin_login_attempt",
        "crispr_discovery",
        "crispr_off_targets",
        "eukaryotic_cassette",
        "eukaryotic_sequence",
        "get",
        "orf_analysis",
        "patch",
        "plasmid_design",
        "protein_analysis",
        "protein_targeting",
        "post",
        "primer_design",
        "public_comment_submission",
        "restriction_mapping",
        "translation",
        "other",
    }
)
_KNOWN_SIZE_BUCKETS = frozenset(
    {"none", "up_to_10kb", "up_to_100kb", "up_to_1mbp", "up_to_5mbp", "over_5mbp"}
)
_KNOWN_DURATION_BUCKETS = frozenset(
    {"under_250ms", "under_1s", "under_5s", "under_30s", "30s_or_more"}
)


@dataclass(frozen=True)
class DeploymentCheck:
    name: str
    status: str
    detail: str


def _value(environment: Mapping[str, str], name: str) -> str:
    return str(environment.get(name, "") or "").strip()


def _truthy(value: str) -> bool:
    return str(value or "").strip().casefold() in {"1", "true", "yes", "on"}


def _safe_https_url(
    value: str,
    *,
    allowed_host: str = "",
    allowed_suffix: str = "",
) -> str:
    parsed = urlsplit(str(value or "").strip())
    if parsed.scheme != "https" or not parsed.hostname or parsed.username or parsed.password:
        raise ValueError("A credential-free HTTPS URL is required.")
    host = parsed.hostname.casefold().rstrip(".")
    if host in {"localhost", "localhost.localdomain"}:
        raise ValueError("A public HTTPS host is required.")
    try:
        address = ipaddress.ip_address(host)
    except ValueError:
        address = None
    if address and not address.is_global:
        raise ValueError("A public HTTPS host is required.")
    exact = str(allowed_host or "").casefold().rstrip(".")
    suffix = str(allowed_suffix or "").casefold().rstrip(".")
    if exact and host != exact:
        raise ValueError("The URL host does not match the configured allowed host.")
    if suffix and host != suffix and not host.endswith("." + suffix):
        raise ValueError("The URL host is outside the supported provider domain.")
    return parsed.geturl()


def safe_dashboard_links(
    environment: Mapping[str, str] | None = None,
) -> tuple[tuple[str, str], ...]:
    """Return configured admin links only when they are safe HTTPS URLs."""
    env = os.environ if environment is None else environment
    links: list[tuple[str, str]] = []
    for key, label in DASHBOARD_LINKS:
        value = _value(env, key)
        if not value:
            continue
        try:
            safe_url = _safe_https_url(value)
        except ValueError:
            continue
        links.append((label, safe_url))
    return tuple(links)


def resolved_deployment_role(
    environment: Mapping[str, str] | None = None,
    *,
    role: str | None = None,
) -> str:
    """Return the deployment role this process should be treated as holding.

    An unrecognised value is reported as ``"invalid"`` rather than silently
    falling back, so a typo is never read as a quieter role than was intended.
    """
    env = os.environ if environment is None else environment
    resolved = str(
        role or _value(env, "CLONEONE_DEPLOYMENT_ROLE") or DEFAULT_DEPLOYMENT_ROLE
    ).casefold()
    return resolved if resolved in DEPLOYMENT_ROLES else "invalid"


def public_secret_leaks(
    environment: Mapping[str, str] | None = None,
) -> tuple[str, ...]:
    """Names of administrator or service-role secrets visible to this process.

    Only the names are returned, never the values: the result is written to
    logs and shown to operators. ``CLONEONE_COMMENTS_SERVICE_ROLE_KEY`` in
    particular bypasses row-level security on the comments store altogether,
    so a process that can read it can read, rewrite and delete every comment
    including those moderated as deleted.
    """
    env = os.environ if environment is None else environment
    return tuple(key for key in PUBLIC_FORBIDDEN_KEYS if _value(env, key))


def public_process_is_safe_to_serve(
    environment: Mapping[str, str] | None = None,
    *,
    role: str | None = None,
) -> tuple[bool, tuple[str, ...]]:
    """Whether a public-facing process may serve, and what disqualifies it.

    Returns ``(True, ())`` for any process that is not the public one -- the
    administrator portal is *expected* to hold these values, and local
    development and the desktop build routinely do. For a public process,
    returns ``(False, names)`` when administrator or service-role secrets are
    readable.

    This is the enforcement counterpart to the ``public_secret_isolation``
    check in :func:`deployment_readiness`. That check reports; this one is
    meant to be consulted by the public entry point before it serves, because
    a report is only as good as whoever remembers to read it.
    """
    if resolved_deployment_role(environment, role=role) != "public":
        return True, ()
    leaks = public_secret_leaks(environment)
    return (not leaks), leaks


def deployment_readiness(
    environment: Mapping[str, str] | None = None,
    *,
    role: str | None = None,
) -> dict:
    """Evaluate deployment configuration without returning secret values."""
    env = os.environ if environment is None else environment
    # Resolved through the shared helper so that the role this report
    # describes and the role the runtime guard enforces cannot drift apart.
    resolved_role = resolved_deployment_role(env, role=role)
    checks: list[DeploymentCheck] = []
    if resolved_role == "invalid":
        checks.append(
            DeploymentCheck(
                "deployment_role",
                "fail",
                "CLONEONE_DEPLOYMENT_ROLE must be local, public or admin.",
            )
        )
    else:
        checks.append(DeploymentCheck("deployment_role", "pass", resolved_role))

    # The interpreter is a deployment property, not a local one, and on
    # Streamlit Community Cloud it is chosen once in the app's Advanced
    # settings and cannot be changed afterwards -- the platform reads neither
    # runtime.txt nor pyproject.toml, so requires-python is not enforced
    # there by anything except this check. A deployment that landed on an
    # unsupported interpreter should say so rather than fail obscurely later
    # in a dependency.
    gate = python_gate()
    if not gate["supported"]:
        checks.append(
            DeploymentCheck(
                "python_version",
                "fail",
                f"Python {gate['version']} is outside the supported range {gate['supported_range']}.",
            )
        )
    elif not gate["preferred"]:
        checks.append(
            DeploymentCheck(
                "python_version",
                "warn",
                f"Python {gate['version']} is supported; {gate['recommended']} is the tested version.",
            )
        )
    else:
        checks.append(DeploymentCheck("python_version", "pass", f"Python {gate['version']}"))

    expected_version = _value(env, "CLONEONE_EXPECTED_VERSION")
    if expected_version:
        status = "pass" if expected_version == __version__ else "fail"
        detail = "matches running package" if status == "pass" else "does not match running package"
        checks.append(DeploymentCheck("expected_version", status, detail))
    else:
        checks.append(
            DeploymentCheck(
                "expected_version",
                "warn",
                "Set CLONEONE_EXPECTED_VERSION to detect a wrong deployed release.",
            )
        )

    deployment_sha = _value(env, "CLONEONE_DEPLOYMENT_SHA")
    if not deployment_sha:
        checks.append(
            DeploymentCheck(
                "deployment_sha",
                "warn",
                "Set CLONEONE_DEPLOYMENT_SHA to the deployed Git commit.",
            )
        )
    elif re.fullmatch(r"[0-9a-fA-F]{40}", deployment_sha):
        checks.append(DeploymentCheck("deployment_sha", "pass", "valid Git SHA format"))
    else:
        checks.append(DeploymentCheck("deployment_sha", "fail", "expected a full 40-character Git SHA"))

    public_url = _value(env, "CLONEONE_PUBLIC_APP_URL")
    if not public_url:
        checks.append(
            DeploymentCheck(
                "public_app_url",
                "warn",
                "Set CLONEONE_PUBLIC_APP_URL for scheduled health checks.",
            )
        )
    else:
        custom_host = _value(env, "CLONEONE_PUBLIC_APP_ALLOWED_HOST")
        try:
            _safe_https_url(
                public_url,
                allowed_host=custom_host,
                allowed_suffix="" if custom_host else "streamlit.app",
            )
        except ValueError as exc:
            checks.append(DeploymentCheck("public_app_url", "fail", str(exc)))
        else:
            checks.append(DeploymentCheck("public_app_url", "pass", "validated HTTPS host"))

    if resolved_role == "public":
        present = [key for key in PUBLIC_FORBIDDEN_KEYS if _value(env, key)]
        checks.append(
            DeploymentCheck(
                "public_secret_isolation",
                "fail" if present else "pass",
                (
                    "Remove administrator/service-role secrets from the public deployment."
                    if present
                    else "administrator/service-role secrets absent"
                ),
            )
        )
        comments_enabled = _truthy(_value(env, "CLONEONE_COMMENTS_ENABLED"))
        if comments_enabled:
            comments_url = _value(env, "CLONEONE_COMMENTS_URL")
            comments_key = _value(env, "CLONEONE_COMMENTS_ANON_KEY")
            allowed_host = _value(env, "CLONEONE_COMMENTS_ALLOWED_HOST")
            try:
                _safe_https_url(
                    comments_url,
                    allowed_host=allowed_host,
                    allowed_suffix="" if allowed_host else "supabase.co",
                )
            except ValueError:
                comments_ok = False
            else:
                comments_ok = bool(comments_key)
            checks.append(
                DeploymentCheck(
                    "public_comments",
                    "pass" if comments_ok else "fail",
                    (
                        "explicitly enabled with a validated endpoint"
                        if comments_ok
                        else "enabled but URL/key configuration is incomplete or unsafe"
                    ),
                )
            )
        else:
            checks.append(DeploymentCheck("public_comments", "pass", "disabled"))

    if resolved_role == "admin":
        missing = [key for key in ADMIN_REQUIRED_KEYS if not _value(env, key)]
        checks.append(
            DeploymentCheck(
                "admin_authentication",
                "fail" if missing else "pass",
                "required authentication values missing" if missing else "required values present",
            )
        )
        checks.append(
            DeploymentCheck(
                "admin_dashboard_links",
                "pass" if safe_dashboard_links(env) else "warn",
                (
                    "one or more safe dashboard links configured"
                    if safe_dashboard_links(env)
                    else "configure provider dashboard links for operational access"
                ),
            )
        )

    payload = [asdict(check) for check in checks]
    return {
        "schema_version": 1,
        "cloneone_version": __version__,
        "role": resolved_role,
        "ready": not any(check.status == "fail" for check in checks),
        "checks": payload,
    }


def format_deployment_readiness(report: Mapping) -> str:
    lines = [f"CloneOne {report['cloneone_version']} Deployment Readiness", "=" * 40]
    for check in report["checks"]:
        marker = {"pass": "PASS", "warn": "WARN", "fail": "FAIL"}[check["status"]]  # nosec B105
        lines.append(f"[{marker}] {check['name']}: {check['detail']}")
    lines.append("")
    lines.append("RESULT: READY" if report["ready"] else "RESULT: NOT READY")
    return "\n".join(lines) + "\n"


def summarize_security_events(lines: Iterable[str]) -> dict:
    """Aggregate only allowlisted fields from CloneOne security-event lines."""
    events: Counter[str] = Counter()
    outcomes: Counter[str] = Counter()
    sizes: Counter[str] = Counter()
    durations: Counter[str] = Counter()
    operations: dict[str, Counter[str]] = defaultdict(Counter)
    parsed = 0
    for line in lines:
        if SECURITY_EVENT_MARKER not in line or len(line) > 4096:
            continue
        candidate = line.split(SECURITY_EVENT_MARKER, 1)[1].strip()
        try:
            record = json.loads(candidate)
        except (json.JSONDecodeError, TypeError):
            continue
        if not isinstance(record, dict):
            continue
        event = record.get("event")
        outcome = record.get("outcome")
        operation = record.get("operation")
        size_bucket = record.get("size_bucket")
        duration_bucket = record.get("duration_bucket")
        event = event if event in _KNOWN_EVENTS else "other"
        outcome = outcome if outcome in _KNOWN_OUTCOMES else "other"
        operation = operation if operation in _KNOWN_OPERATIONS else "other"
        size_bucket = size_bucket if size_bucket in _KNOWN_SIZE_BUCKETS else "other"
        parsed += 1
        events[event] += 1
        outcomes[outcome] += 1
        sizes[size_bucket] += 1
        if operation:
            operations[operation][outcome] += 1
        if duration_bucket in _KNOWN_DURATION_BUCKETS:
            durations[duration_bucket] += 1
    return {
        "schema_version": 1,
        "cloneone_version": __version__,
        "events_seen": parsed,
        "application_sessions": events["application_session"],
        "events": dict(sorted(events.items())),
        "outcomes": dict(sorted(outcomes.items())),
        "operations": {
            key: dict(sorted(value.items())) for key, value in sorted(operations.items())
        },
        "size_buckets": dict(sorted(sizes.items())),
        "duration_buckets": dict(sorted(durations.items())),
    }


def summarize_security_log(path: str | Path) -> dict:
    """Summarize a downloaded log without echoing unrelated log content."""
    source = Path(path)
    if not source.is_file():
        raise ValueError("The security log file does not exist.")
    if source.stat().st_size > MAX_SECURITY_LOG_BYTES:
        raise ValueError("Security log files are limited to 50 MB.")
    with source.open("r", encoding="utf-8", errors="replace") as handle:
        return summarize_security_events(handle)
