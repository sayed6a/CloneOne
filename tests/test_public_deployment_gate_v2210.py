"""The public deployment refuses to serve while it can read admin secrets.

``deployment_readiness`` already *reported* a public process holding
administrator or service-role secrets. These tests cover the two things that
stopped that report from protecting anything: the role defaulting to ``local``
when the variable was unset, so the check was skipped rather than failed, and
nothing consulting the result before the public app served.
"""

import json

import pytest

from cloneone.operations import (
    DEFAULT_DEPLOYMENT_ROLE,
    PUBLIC_FORBIDDEN_KEYS,
    deployment_readiness,
    public_process_is_safe_to_serve,
    public_secret_leaks,
    resolved_deployment_role,
)

SYNTHETIC_SECRET = "synthetic-secret-value-never-a-real-credential"  # nosec B105 - test fixture


class TestRoleResolutionFailsSafe:
    def test_an_unset_role_is_treated_as_the_public_one(self):
        """A forgotten variable must not buy a quieter set of checks."""
        assert resolved_deployment_role({}) == "public"
        assert DEFAULT_DEPLOYMENT_ROLE == "public"

    def test_an_unset_role_still_runs_the_public_secret_isolation_check(self):
        report = deployment_readiness({"CLONEONE_COMMENTS_SERVICE_ROLE_KEY": SYNTHETIC_SECRET})
        names = [check["name"] for check in report["checks"]]
        assert "public_secret_isolation" in names
        assert report["ready"] is False

    @pytest.mark.parametrize("declared", ("local", "admin"))
    def test_a_declared_role_is_respected(self, declared):
        assert resolved_deployment_role({"CLONEONE_DEPLOYMENT_ROLE": declared}) == declared

    def test_an_unrecognised_role_is_invalid_rather_than_defaulted(self):
        """A typo must not resolve to the default and pass quietly."""
        assert resolved_deployment_role({"CLONEONE_DEPLOYMENT_ROLE": "publik"}) == "invalid"
        assert resolved_deployment_role({"CLONEONE_DEPLOYMENT_ROLE": "PUBLIC"}) == "public"

    def test_an_explicit_role_argument_overrides_the_environment(self):
        environment = {"CLONEONE_DEPLOYMENT_ROLE": "public"}
        assert resolved_deployment_role(environment, role="admin") == "admin"


class TestPublicProcessRefusesToServe:
    @pytest.mark.parametrize("secret_name", PUBLIC_FORBIDDEN_KEYS)
    def test_each_forbidden_secret_stops_a_public_process(self, secret_name):
        safe, leaks = public_process_is_safe_to_serve(
            {"CLONEONE_DEPLOYMENT_ROLE": "public", secret_name: SYNTHETIC_SECRET}
        )
        assert safe is False
        assert secret_name in leaks

    @pytest.mark.parametrize("secret_name", PUBLIC_FORBIDDEN_KEYS)
    def test_each_forbidden_secret_stops_a_process_with_no_declared_role(self, secret_name):
        """The case the original defect allowed: role unset, secret present."""
        safe, leaks = public_process_is_safe_to_serve({secret_name: SYNTHETIC_SECRET})
        assert safe is False
        assert secret_name in leaks

    @pytest.mark.parametrize("declared", ("local", "admin"))
    def test_other_roles_are_expected_to_hold_these_values(self, declared):
        environment = {"CLONEONE_DEPLOYMENT_ROLE": declared}
        environment.update({key: SYNTHETIC_SECRET for key in PUBLIC_FORBIDDEN_KEYS})
        assert public_process_is_safe_to_serve(environment) == (True, ())

    def test_a_cleanly_configured_public_process_serves(self):
        safe, leaks = public_process_is_safe_to_serve(
            {
                "CLONEONE_DEPLOYMENT_ROLE": "public",
                "CLONEONE_COMMENTS_ANON_KEY": "synthetic-public-key",
            }
        )
        assert safe is True
        assert leaks == ()

    def test_a_blank_or_whitespace_value_does_not_count_as_present(self):
        for blank in ("", "   ", "\n"):
            environment = {"CLONEONE_COMMENTS_SERVICE_ROLE_KEY": blank}
            assert public_process_is_safe_to_serve(environment) == (True, ())


class TestNoSecretValuesEscape:
    def test_only_names_are_returned(self):
        environment = {key: SYNTHETIC_SECRET for key in PUBLIC_FORBIDDEN_KEYS}
        leaks = public_secret_leaks(environment)
        assert set(leaks) == set(PUBLIC_FORBIDDEN_KEYS)
        assert SYNTHETIC_SECRET not in json.dumps(leaks)

    def test_the_readiness_report_still_withholds_values(self):
        environment = {key: SYNTHETIC_SECRET for key in PUBLIC_FORBIDDEN_KEYS}
        environment["CLONEONE_DEPLOYMENT_ROLE"] = "public"
        assert SYNTHETIC_SECRET not in json.dumps(deployment_readiness(environment))


class TestThePublicEntryPointConsultsTheGuard:
    """The report existed before; what was missing was anyone reading it.

    Asserted against the source rather than by importing, because importing
    ``cloneone.ui.application`` executes Streamlit page setup.
    """

    def test_application_calls_the_guard_before_recording_a_session(self):
        from pathlib import Path

        source = (
            Path(__file__).resolve().parents[1] / "cloneone" / "ui" / "application.py"
        ).read_text(encoding="utf-8")
        assert "public_process_is_safe_to_serve()" in source
        assert source.index("public_process_is_safe_to_serve()") < source.index(
            "record_application_session(st.session_state)"
        )

    def test_application_does_not_render_which_secret_was_found(self):
        from pathlib import Path

        source = (
            Path(__file__).resolve().parents[1] / "cloneone" / "ui" / "application.py"
        ).read_text(encoding="utf-8")
        gate = source.split("public_process_is_safe_to_serve()", 1)[1].split("st.stop()", 1)[0]
        for key in PUBLIC_FORBIDDEN_KEYS:
            assert key not in gate
