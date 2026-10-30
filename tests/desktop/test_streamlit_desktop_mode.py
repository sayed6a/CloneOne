"""Desktop mode in CloneOne's Streamlit app, and the guard that the web app is unchanged."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge

ROOT = Path(__file__).resolve().parents[2]
APPLICATION = ROOT / "cloneone" / "ui" / "application.py"
DIRECT_APP = ROOT / "tests" / "direct_route_app.py"
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
CDS_STAGES = [
    "GOI Optimization Tool",
    "GOI Cloning Tool",
    "Final Construct Validation",
    "Suggested Cloning Primers",
    "AI Review",
]


@pytest.fixture
def web(monkeypatch):
    for name in (bridge.ENV_DESKTOP, bridge.ENV_TOKEN, bridge.ENV_ROOT):
        monkeypatch.delenv(name, raising=False)


@pytest.fixture
def desktop(monkeypatch, library):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


def _text(app) -> str:
    parts = [*app.title, *app.header, *app.subheader, *app.markdown, *app.caption, *app.info]
    return " ".join(str(item.value) for item in parts)


def _desktop_route(route: str, *, token: str | None = TOKEN) -> AppTest:
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=60)
    app.session_state["desktop_route_fixture"] = route
    if token:
        app.query_params["token"] = token
    return app.run()


def test_web_direct_page_unchanged_without_env(web):
    app = AppTest.from_file(str(DIRECT_APP), default_timeout=60)
    app.session_state["direct_route_slug_v2180"] = "orf-finder"
    app.run()
    assert not app.exception
    links = [link.label for link in app.get("page_link")]
    assert "Back to Home" in links and "All Basic Tools" in links
    assert "Related CloneOne tools" in _text(app)


def test_web_application_runs_without_env(web):
    app = AppTest.from_file(str(APPLICATION), default_timeout=60).run()
    assert not app.exception
    assert "Open this page from the CloneOne app." not in _text(app)


def test_desktop_without_token_shows_only_notice(desktop):
    app = AppTest.from_file(str(APPLICATION), default_timeout=60).run()
    assert not app.exception
    assert "Open this page from the CloneOne app." in _text(app)
    assert len(app.button) == 0
    assert len(app.get("page_link")) == 0


def test_desktop_wrong_token_is_refused(desktop):
    app = _desktop_route("orf-finder", token="wrong")
    assert "Open this page from the CloneOne app." in _text(app)
    assert len(app.button) == 0


def test_desktop_tool_page_has_no_sidebar_or_related_tools(desktop):
    app = _desktop_route("orf-finder")
    assert not app.exception
    assert app.get("page_link") == []
    assert len(app.sidebar.children) == 0 or not any(True for _ in app.sidebar.button)
    text = _text(app)
    assert "Related CloneOne tools" not in text
    assert "Direct access" not in text
    assert app.session_state[bridge.SESSION_ROUTE_KEY] == "orf-finder"


def test_desktop_cds_route_shows_only_cds_stages(desktop):
    app = _desktop_route("cds-expression-cloning")
    assert not app.exception
    labels = [button.label for button in app.button]
    assert [label for label in labels if label in CDS_STAGES] == CDS_STAGES
    for hidden in ("Tutorial", "Premium & Pricing", "Back to Tools", "RNA Expression Cloning"):
        assert hidden not in labels
    assert app.session_state["workflow_tabs"] == "GOI Optimization Tool"


def test_desktop_verify_route_opens_sequenced_construct_validation(desktop):
    app = _desktop_route("sequenced-construct-validation")
    assert not app.exception
    assert app.session_state["workflow_tabs"] == "Sequenced Construct Validation"
    text = _text(app)
    assert "Sequenced Construct Validation" in text
    assert "Configure the GOI optimization settings first" not in text
    assert not any(button.label in CDS_STAGES for button in app.button)


@pytest.mark.parametrize(
    "route", ["guide-cloning-strategy", "guide-genome-integration", "guide-crispr-systems"]
)
def test_guide_routes_render(desktop, route):
    app = _desktop_route(route)
    assert not app.exception
    assert _text(app)
