"""Importing another program's result as evidence, in a native tool screen."""

import json

import pytest

from cloneone.desktop.tools.evidence_panel import JSON_FORMAT, EvidencePanel
from cloneone.services.scientific_evidence import evidence_template

PROTEIN = "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVNEVTEFAK"


@pytest.fixture
def panel(qtbot):
    widget = EvidencePanel("protein")
    qtbot.addWidget(widget)
    widget.set_sequence(PROTEIN)
    return widget


def test_it_offers_the_protein_formats(panel):
    listed = [panel.format_box.itemText(i) for i in range(panel.format_box.count())]
    assert listed[0] == JSON_FORMAT
    assert "SignalP 6 summary" in listed
    assert "InterProScan 5 TSV" in listed


def test_the_form_asks_only_for_what_the_chosen_format_needs(panel):
    assert panel._visible_rows() == set()
    panel.format_box.setCurrentText("SignalP 6 summary")
    rows = panel._visible_rows()
    assert {"sequence_id", "version", "organism_mode", "original"} <= rows
    assert "database_release" not in rows  # SignalP has none
    panel.format_box.setCurrentText("InterProScan 5 TSV")
    rows = panel._visible_rows()
    assert "original" not in rows  # InterProScan carries its own identifiers
    assert "database_release" in rows


def test_a_cloneone_evidence_file_is_imported(panel, qtbot):
    package = evidence_template(PROTEIN, "protein", "SignalP")
    package["method_version"] = "6.0"
    package["run_status"] = "completed"
    package["hits"] = [
        {
            "type": "signal_peptide",
            "start": 0,
            "end": 19,
            "label": "Signal peptide",
            "method": "SignalP",
            "method_version": "6.0",
        }
    ]
    panel.set_file("evidence", "signalp.json", json.dumps(package).encode())
    assert panel.import_button.isEnabled()
    with qtbot.waitSignal(panel.evidenceChanged):
        panel.import_button.click()
    assert panel.notice.level() == "info"
    assert panel.packages() and panel.packages()[0]["hits"][0]["label"] == "Signal peptide"


def test_evidence_for_another_sequence_is_refused(panel, qtbot):
    package = evidence_template("MKV", "protein", "SignalP")
    panel.set_file("evidence", "other.json", json.dumps(package).encode())
    panel.import_button.click()
    assert panel.notice.level() == "error"
    assert panel.packages() == []


def test_a_native_format_insists_on_its_identifiers(panel):
    panel.format_box.setCurrentText("InterProScan 5 TSV")
    panel.set_file("evidence", "scan.tsv", b"not\tenough\tcolumns\n")
    panel.import_button.click()
    assert panel.notice.level() == "error"
    assert "sequence ID" in panel.notice.text()


def test_the_template_is_offered_for_this_sequence(panel):
    template = json.loads(panel.template_text(PROTEIN))
    assert template["molecule_type"] == "protein"
    assert (
        template["sequence_sha256"]
        == evidence_template(PROTEIN, "protein", "SignalP")["sequence_sha256"]
    )


def test_it_asks_for_the_right_file_types(panel):
    assert panel.wanted_extensions("evidence") == (".json",)
    panel.format_box.setCurrentText("HMMER 3 hmmscan domtblout")
    assert ".domtblout" in panel.wanted_extensions("evidence")
    assert ".fasta" in panel.wanted_extensions("original")
