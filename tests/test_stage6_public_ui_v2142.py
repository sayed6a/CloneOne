import random
from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.ui.basic_tools import _tool_key

ROOT = Path(__file__).resolve().parents[1]


def _sequence(length: int = 1_000) -> str:
    generator = random.Random(271828)
    return "".join(generator.choice("ACGT") for _ in range(length))


def _open_design_primers():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key="showcase_open_basic_v2137").click().run(timeout=30)
    return (
        app.button(key=f"basic_tool_nav_{_tool_key('Design Primers')}_v2137")
        .click()
        .run(timeout=30)
    )


def test_public_design_primers_detection_workflow_and_memory_only_exports():
    app = _open_design_primers()
    assert not app.exception
    assert app.subheader[0].value == "Design Primers"
    assert not any("Save to project" in button.label for button in app.button)

    app.text_area(key="primer_design_v2142_paste_text").input(_sequence()).run(timeout=30)
    app.button(key="primer_design_v2142_load_paste").click().run(timeout=30)
    assert any(widget.label == "For off-target search" for widget in app.get("file_uploader"))
    assert not app.button(key="run_primer_design_v2142").disabled
    app.button(key="run_primer_design_v2142").click().run(timeout=30)

    assert not app.exception
    assert any("No relevant off-target binding site" in item.value for item in app.info)
    assert any("genome-wide specificity was not assessed" in item.value for item in app.info)
    assert [button.label for button in app.get("download_button")] == [
        "Primer FASTA",
        "Primer table CSV",
        "Design report JSON",
        "Expanded Excel workbook",
    ]
