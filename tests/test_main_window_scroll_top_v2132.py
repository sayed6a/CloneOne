from pathlib import Path


def _source():
    root = Path(__file__).resolve().parents[1]
    return (root / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")


def test_main_window_navigation_scrolls_actual_streamlit_viewport_to_top():
    source = (Path(__file__).resolve().parents[1]/'cloneone/ui/navigation_state.py').read_text(encoding='utf-8')
    assert 'scroll_top_requested_v2101' in source
    assert 'cloneoneMainScrollTopV2132' in source
    assert '[data-testid="stMain"]' in source
    assert '[data-testid="stAppViewContainer"]' in source
    assert 'w.requestAnimationFrame(scrollTop)' in source
    assert 'w.setTimeout(scrollTop, delay)' in source


def test_cloneone_header_is_compact_and_logo_is_smaller():
    source = _source()
    assert 'cloneone_logo_svg(width=260)' in source
    assert 'cloneone-compact-header-v2135' in source
    assert '[data-testid="stMainBlockContainer"]' in source
    assert 'padding-top: 1.05rem' in source
