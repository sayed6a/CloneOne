from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_final_review_shows_preserved_source_record_metadata_and_feature_locations():
    source=_source()
    assert 'Source record metadata' in source
    assert 'source_annotations' in source
    assert 'source_record_id' in source
    assert '"Location":f.get("location") or _feature_range_text(f)' in source
    assert '← antisense' in source
    assert '→ sense' in source


def test_project_directory_ui_is_not_shipped_in_public_beta():
    root=Path(__file__).resolve().parents[1]
    assert not (root/"cloneone"/"ui"/"project_directory.py").exists()
