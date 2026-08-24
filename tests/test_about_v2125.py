from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text()


def test_about_cloneone_is_main_left_navigation_workspace():
    source=_source()
    assert 'TAB_ABOUT="About CloneOne"' in source
    assert 'WORKFLOW_TABS=[TAB_PROJECTS,TAB_EXPRESSION,TAB_INPUTS,TAB_CONSTRUCT,TAB_VERIFICATION,TAB_ABOUT]' in source
    assert 'elif active_workflow_tab==TAB_ABOUT:' in source


def test_about_page_is_explicit_about_no_runtime_ai_or_machine_learning():
    source=_source()
    assert 'AI and machine learning' in source
    assert 'does not use a large language model' in source
    assert 'TensorFlow, PyTorch, scikit-learn, transformers' in source
    assert 'same sequence and settings are intended to produce the' in source
    assert 'same result.' in source


def test_about_page_has_accuracy_performance_and_fair_competitor_scope():
    source=_source()
    assert 'Accuracy and scientific limits' in source
    assert "does not claim one universal 'accuracy percentage'" in source
    assert 'Performance' in source
    assert 'Benchling' in source and 'Geneious Prime' in source
    assert 'not a claim that one product is universally superior' in source


def test_runtime_dependencies_do_not_include_ai_ml_frameworks():
    import tomllib
    root=Path(__file__).resolve().parents[1]
    with (root/"pyproject.toml").open("rb") as handle:
        metadata=tomllib.load(handle)
    deps=" ".join(metadata["project"]["dependencies"]).lower()
    for forbidden in ("tensorflow","torch","pytorch","scikit-learn","sklearn","transformers","openai","anthropic"):
        assert forbidden not in deps
