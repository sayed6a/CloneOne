from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def test_public_orf_finder_to_translate_handoff():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key=f"showcase_basic_{_stable_key('ORF Finder')}_v2160").click().run(timeout=30)
    app.text_area(key="orf_finder_v2139_paste_text").input("ATGAAATAG").run(timeout=30)
    app.button(key="orf_finder_v2139_load_paste").click().run(timeout=30)
    assert not app.button(key="run_orf_finder_v2139").disabled
    app.button(key="run_orf_finder_v2139").click().run(timeout=30)
    assert not app.exception
    assert [button.label for button in app.get("download_button")] == [
        "Download ORF candidates as CSV",
        "Download selected ORF DNA as FASTA",
        "Download provenance record (JSON)",
    ]
    app.button(key="orf_send_translate_v2139").click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "Translate"
    assert any("transferred" in message.value for message in app.success)
    assert not app.get("download_button")
    assert not app.button(key="run_translate_v2183").disabled

    app.button(key="run_translate_v2183").click().run(timeout=30)

    assert not app.exception
    assert [button.label for button in app.get("download_button")] == [
        "Download all six-frame protein sequences as CSV",
        "Download selected frame protein as FASTA",
        "Download provenance record (JSON)",
    ]
