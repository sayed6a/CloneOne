from pathlib import Path

from cloneone.auth import auth_mode, configured_auth_provider, development_auth_bypass


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def _showcase_source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"showcase.py").read_text(encoding="utf-8")


def test_authentication_is_required_by_default_and_bypass_is_explicit():
    assert auth_mode({})=="required"
    assert development_auth_bypass({}) is False
    assert development_auth_bypass({"CLONEONE_AUTH_MODE":"development"}) is True
    assert configured_auth_provider({}) is None
    assert configured_auth_provider({"CLONEONE_AUTH_PROVIDER":"google"})=="google"


def test_login_gate_precedes_sidebar_navigation_and_project_operations():
    source=_source()
    gate=source.index('if not _is_authenticated():')
    navigation=source.index('active_workflow_tab=_workflow_nav()')
    project=source.index('if active_workflow_tab==TAB_PROJECTS:')
    assert gate<navigation<project
    assert 'st.stop()' in source[gate:navigation]
    assert 'Free use — login required' in source
    assert 'st.login(' in source
    assert 'st.logout()' in source


def test_stage2_showcase_navigation_is_present():
    source=_showcase_source()
    assert 'TOP_NAVIGATION = ("Home", "Tools", "Resources", "Support")' in source
    assert '(("overview", "CloneOne Overview"), ("about", "About"))' in source
    assert '"Basic Tools"' in source
    assert '"Cloning Tools"' in source
    assert '(("tutorial", "Tutorial"), ("downloads", "Downloads"))' in source
    assert '(("contact", "Contact & Support"), ("faq", "FAQ & Comments"))' in source


def test_tutorial_uses_a_non_overlapping_right_column_for_ad_and_blog_spaces():
    source=_showcase_source()
    tutorial=source[source.index('def _render_tutorial()'):source.index('def _render_install_guide()')]
    assert 'tutorial_main, tutorial_side = st.columns([3.7, 1.15], gap="large")' in tutorial
    assert 'Google Ads' in tutorial
    assert 'Newsletter & blog' in tutorial


def test_sidebar_has_no_active_project_selector_or_global_new_analysis_button():
    source=_source()
    account=source[source.index('if not _is_authenticated():'):source.index('if st.session_state.get("workflow_tabs")')]
    assert 'st.selectbox(' not in account
    assert '"Start new analysis"' not in source


def test_logo_is_smaller_and_has_safe_top_spacing():
    source=_showcase_source()
    assert 'cloneone_logo_svg(width=205)' in source
    assert 'padding-top: 1.35rem !important;' in source
