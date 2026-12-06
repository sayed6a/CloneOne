from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_about_cloneone_is_main_left_navigation_workspace():
    source=_source()
    assert 'TAB_ABOUT="About CloneOne"' in source
    assert 'TAB_TUTORIAL="Tutorial"' in source
    assert 'TAB_AI_REVIEW="AI Review"' in source
    assert 'elif active_workflow_tab==TAB_ABOUT:' in source


def test_about_page_separates_deterministic_science_from_optional_ai_review():
    source=_source()
    about=source[source.index('elif active_workflow_tab==TAB_ABOUT:'):]
    assert 'same input sequence and settings are intended to produce the same computational result' in about
    assert 'AI Review is separate, optional and manual' in about
    assert 'cannot modify or approve a sequence automatically' in about
    # Public About copy should describe behavior, not reveal dependency or module implementation details.
    for internal in ('Biopython + CloneOne sequence modules','primer3-py / Primer3','sgffp + CloneOne binary validation','TensorFlow, PyTorch'):
        assert internal not in about


def test_about_page_has_reliability_performance_without_competitors_or_wide_dataframes():
    source=_source()
    about=source[source.index('elif active_workflow_tab==TAB_ABOUT:'):]
    assert 'Scientific reliability' in about
    assert 'claim a single universal accuracy percentage' in about
    assert 'Performance' in about
    about=about[:about.index('elif active_workflow_tab==TAB_PRICING:')]
    for other_tool in ('Benchling','Geneious','UGENE','established platforms'):
        assert other_tool not in about
    assert 'st.dataframe' not in about


def test_runtime_dependencies_do_not_require_ai_ml_frameworks():
    import tomllib
    root=Path(__file__).resolve().parents[1]
    with (root/"pyproject.toml").open("rb") as handle:
        metadata=tomllib.load(handle)
    deps=" ".join(metadata["project"]["dependencies"]).lower()
    for forbidden in ("tensorflow","torch","pytorch","scikit-learn","sklearn","transformers","openai","anthropic"):
        assert forbidden not in deps
