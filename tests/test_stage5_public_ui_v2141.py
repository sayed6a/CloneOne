from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.ui.basic_tools import _tool_key
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def _open_basic_tools():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    return app.button(key=f"showcase_basic_{_stable_key('ORF Finder')}_v2160").click().run(timeout=30)


def test_public_restriction_mapper_scan_digest_and_downloads():
    app = _open_basic_tools()
    app.button(key=f"basic_tool_nav_{_tool_key('Find Restriction Sites & Map')}_v2137").click().run(timeout=30)
    assert app.subheader[0].value == "Find Restriction Sites & Map"
    app.text_area(key="restriction_mapper_v2141_paste_text").input(
        "AAAAGAATTCAAAAGGATCCAAAA"
    ).run(timeout=30)
    app.button(key="restriction_mapper_v2141_load_paste").click().run(timeout=30)
    assert not app.button(key="run_restriction_mapper_v2141").disabled
    app.button(key="run_restriction_mapper_v2141").click().run(timeout=30)
    assert not app.exception
    assert any(metric.label == "Cut sites" for metric in app.metric)
    assert not app.button(key="run_restriction_digest_v2141").disabled
    app.button(key="run_restriction_digest_v2141").click().run(timeout=30)
    assert not app.exception
    assert any("Fragment conservation passed" in message.value for message in app.success)
    labels = [button.label for button in app.get("download_button")]
    assert labels == [
        "Download enzyme site table as CSV",
        "Download restriction map as PNG",
        "Download fragments as CSV",
        "Download provenance record (JSON)",
    ]


def test_public_plasmid_mapper_adds_feature_and_exposes_validated_exports():
    app = _open_basic_tools()
    label = "Illustrate Plasmid/Vector/Multiple CDS"
    app.button(key=f"basic_tool_nav_{_tool_key(label)}_v2137").click().run(timeout=30)
    assert app.subheader[0].value == label
    assert not any("### 4. Sequence map" in item.value for item in app.markdown)
    assert not any("Circular plasmid map" in item.value for item in app.markdown)
    app.text_area(key="plasmid_mapper_v2141_paste_text").input("ATGC" * 80).run(timeout=30)
    app.button(key="plasmid_mapper_v2141_load_paste").click().run(timeout=30)
    assert not app.exception
    assert any("### 4. Sequence map" in item.value for item in app.markdown)
    assert any("No source feature metadata" in message.value for message in app.warning)
    app.button(key="plasmid_mapper_add_feature_v2141").click().run(timeout=30)
    assert not app.exception
    labels = [button.label for button in app.get("download_button")]
    assert labels == [
        "Download plasmid map as PNG (300 dpi)",
        "Download annotated plasmid map as GenBank",
        "Download provenance record (JSON)",
    ]
