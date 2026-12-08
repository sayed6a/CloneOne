from pathlib import Path

from cloneone.distribution import configured_downloads


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_unconfigured_downloads_are_listed_but_unavailable(monkeypatch):
    for name in (
        "CLONEONE_DOWNLOAD_MAC_APPLE_URL",
        "CLONEONE_DOWNLOAD_WINDOWS_URL",
        "CLONEONE_DOWNLOAD_WINDOWS_ZIP_URL",
    ):
        monkeypatch.delenv(name,raising=False)
    rows=configured_downloads()
    assert set(rows) == {"mac","windows","windows-portable"}
    assert not any(row["available"] or row["url"] for row in rows.values())


def test_only_http_release_links_are_enabled(monkeypatch):
    monkeypatch.setenv("CLONEONE_DOWNLOAD_WINDOWS_URL","https://example.org/CloneOne.exe")
    monkeypatch.setenv("CLONEONE_DOWNLOAD_MAC_APPLE_URL","file:///tmp/CloneOne.zip")
    rows=configured_downloads()
    assert rows["windows"]["available"] is True
    assert rows["windows"]["url"] == "https://example.org/CloneOne.exe"
    assert rows["mac"]["available"] is False
    assert rows["mac"]["url"] == ""


def test_public_resources_no_longer_exposes_cloneone_download_or_installation():
    source=_source()
    tutorial=source[source.index('elif active_workflow_tab==TAB_TUTORIAL:'):source.index('elif active_workflow_tab==TAB_FAQ:')]
    assert '_render_install_guide()' not in tutorial
    assert '_render_download_panel()' not in tutorial
    assert 'configured_downloads()' not in tutorial
    assert 'TAB_DOWNLOAD=' not in source
    assert 'How to install CloneOne' not in source


def test_ai_ui_has_no_defaults_and_no_provider_execution():
    source=_source()
    ai=source[source.index('elif active_workflow_tab==TAB_AI_REVIEW:'):source.index('elif active_workflow_tab==TAB_TUTORIAL:')]
    assert ai.count('default=[]') >= 3
    assert 'index=None' in ai
    assert 'Create request preview' in ai
    assert 'has not been sent' in ai


def _code_file(tmp_path, code, **terms):
    """A one-code trial_codes.json signed with a test key, and that key's public half."""
    import json
    from datetime import date

    from cloneone.licensing import ed25519
    from cloneone.licensing.keys import TrialTerms, code_hash, make_key
    seed=bytes(range(32))
    values={"key_id":"test-shared","issued":date(2026,12,1),"activate_by":date(2027,1,3),
            "hard_end":date(2028,1,3),"days":365,"name":""}
    values.update(terms)
    path=tmp_path/"trial_codes.json"
    path.write_text(json.dumps({"codes":{code_hash(code):make_key(seed,TrialTerms(**values))}}),encoding="utf-8")
    return path, ed25519.public_key(seed)


def _use_codes(monkeypatch, path, public):
    from cloneone import distribution
    from cloneone.licensing.keys import load_codes
    monkeypatch.setattr(distribution,"load_codes",lambda:load_codes(path))
    monkeypatch.setattr(distribution,"load_public_key",lambda:public)


def test_shared_trial_code_is_shown_grouped_while_it_can_be_activated(monkeypatch, tmp_path):
    from datetime import date

    from cloneone.distribution import shared_trial_code
    _use_codes(monkeypatch,*_code_file(tmp_path,"ABCDEFGHJKLMNPQR"))
    monkeypatch.setenv("CLONEONE_TRIAL_CODE","abcd efgh-jklm-npqr")
    trial=shared_trial_code(today=date(2027,1,3))
    assert trial is not None
    assert trial.code == "ABCD-EFGH-JKLM-NPQR"
    assert trial.days == 365 and trial.activate_by == date(2027,1,3)
    assert shared_trial_code(today=date(2027,1,4)) is None


def test_shared_trial_code_is_hidden_unless_the_app_would_accept_it(monkeypatch, tmp_path):
    from cloneone.distribution import shared_trial_code
    from cloneone.licensing import ed25519
    path,public=_code_file(tmp_path,"ABCDEFGHJKLMNPQR")
    _use_codes(monkeypatch,path,public)
    monkeypatch.delenv("CLONEONE_TRIAL_CODE",raising=False)
    assert shared_trial_code() is None
    monkeypatch.setenv("CLONEONE_TRIAL_CODE","ZZZZ-ZZZZ-ZZZZ-ZZZZ")
    assert shared_trial_code() is None
    monkeypatch.setenv("CLONEONE_TRIAL_CODE","ABCD-EFGH-JKLM-NPQR")
    _use_codes(monkeypatch,path,ed25519.public_key(bytes(32)))
    assert shared_trial_code() is None


def test_every_licence_text_offered_on_home_is_present_and_shipped_with_the_apps():
    from cloneone.distribution import LICENCE_FILES
    root=Path(__file__).resolve().parents[1]
    for spec in ("CloneOne.spec","CloneOne-windows.spec"):
        text=(root/"packaging"/spec).read_text(encoding="utf-8")
        assert 'ROOT / "LICENSE"' in text and "THIRD_PARTY_NOTICES.md" in text, spec
        for licence in LICENCE_FILES:
            assert licence.path.is_file() and licence.path.stat().st_size > 0
            if licence.path.parent.name == "licenses":
                assert f'"{licence.path.name}"' in text, (spec, licence.path.name)
    assert "Proprietary" in (root/"pyproject.toml").read_text(encoding="utf-8")
    assert (root/"LICENSE").read_text(encoding="utf-8").startswith("CloneOne Licence")


def test_home_says_proprietary_and_offers_the_licence_texts(monkeypatch):
    from streamlit.testing.v1 import AppTest
    app_path=str(Path(__file__).resolve().parents[1]/"cloneone"/"ui"/"application.py")
    app=AppTest.from_file(app_path,default_timeout=30).run()
    assert not app.exception
    assert "### Licence" in [item.value for item in app.markdown]
    assert any("CloneOne is proprietary software" in item.value for item in app.markdown)
    labels=[button.label for button in app.get("download_button")]
    assert labels[0] == "CloneOne Licence" and "Third-party notices" in labels
    assert not any("source" in label.casefold() for label in labels)
    assert not any("GPL v2" in label for label in labels)
