"""Verify Home-first navigation through the real Streamlit application."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

APP = Path(__file__).resolve().parents[1] / "cloneone/ui/application.py"


@pytest.mark.parametrize("saved_route", [None, "Workspace", "unknown navigation value"])
def test_home_is_default_and_recovers_obsolete_routes(saved_route):
    app = AppTest.from_file(APP, default_timeout=30)
    if saved_route is not None:
        app.session_state["showcase_top_nav_v2137"] = saved_route
    app.run()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == "Home"
    navigation = [button.key for button in app.button if button.key.startswith("showcase_top_")]
    assert navigation == [f"showcase_top_{name}_v2137" for name in ("home", "tools", "resources", "support")]
    assert not any(button.key.startswith("workspace_start_") for button in app.button)
    app.button(key="showcase_top_resources_v2137").click().run()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == "Resources"
    app.button(key="showcase_top_home_v2137").click().run()
    assert not app.exception
    assert app.session_state["showcase_top_nav_v2137"] == "Home"
