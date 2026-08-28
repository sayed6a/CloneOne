from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _read(relative: str) -> str:
    return (ROOT / relative).read_text(encoding="utf-8")


def test_public_router_has_no_authentication_gate_or_secret_template():
    source = _read("cloneone/ui/application.py")
    assert 'if surface == "showcase":' in source
    assert 'elif surface == "basic":' in source
    assert "is_authenticated" not in source
    assert "st.login(" not in source
    assert "st.logout(" not in source
    assert not (ROOT / "cloneone" / "auth.py").exists()
    assert not (ROOT / ".streamlit" / "secrets.toml.example").exists()


def test_showcase_navigation_is_public_ad_free_and_has_legal_pages():
    source = _read("cloneone/ui/showcase.py")
    assert 'TOP_NAVIGATION = ("Home", "Tools", "Resources", "Support")' in source
    assert '(("overview", "CloneOne Overview"), ("about", "About"))' in source
    assert '(("tutorial", "Tutorial"), ("downloads", "Downloads"))' in source
    assert '("legal", "Legal & Privacy")' in source
    assert "Google Ads" not in source
    assert "Newsletter & blog" not in source
    assert "no login, user account, payment or advertising system" in source


def test_logo_is_smaller_and_has_safe_top_spacing():
    source = _read("cloneone/ui/showcase.py")
    assert "cloneone_logo_svg(width=205)" in source
    assert "padding-top: 1.35rem !important;" in source
