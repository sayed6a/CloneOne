from pathlib import Path


def test_workbench_uses_updated_tab_labels():
    path = Path('cloneone/ui/workbench.py')
    text = path.read_text(encoding='utf-8')
    for label in [
        'GOI Optimization Tool',
        'GOI Cloning Tool',
        'Final Construct Validation',
        'Suggested Cloning Primers',
        'Sequenced Construct Validation',
    ]:
        assert label in text
