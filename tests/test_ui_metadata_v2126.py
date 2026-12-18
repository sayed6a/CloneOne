from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_final_review_shows_preserved_source_record_metadata_and_feature_locations():
    source=_source()
    root=Path(__file__).resolve().parents[1]
    panel=(root/'cloneone/ui/final_construct_validation.py').read_text(encoding="utf-8")
    # The feature table's own wording now lives in the shared service, so the
    # web panel and CloneOne for Mac's review screen cannot drift apart.
    rows=(root/'cloneone/services/construct_validation.py').read_text(encoding="utf-8")
    assert 'Source metadata' in panel
    assert 'source_annotations' in source
    assert 'source_record_id' in source
    assert 'Coordinates (1-based)' in rows
    assert 'Qualifiers' in rows and 'Unmapped — review required' in rows


def test_project_directory_ui_is_not_shipped_in_public_beta():
    root=Path(__file__).resolve().parents[1]
    assert not (root/"cloneone"/"ui"/"project_directory.py").exists()
