import csv
import io
from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.deployment import clear_all_session_data
from cloneone.public_tools import basic_tool_domains, public_tools
from cloneone.services.eukaryotic_analysis import (
    analyze_protein_targeting,
    eukaryotic_cassette_csv,
    eukaryotic_sequence_csv,
    inspect_eukaryotic_sequence,
    protein_fasta,
    protein_targeting_csv,
    translate_eukaryotic_candidate,
    validate_eukaryotic_cassette,
)
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]
DIRECT_APP = ROOT / "tests" / "direct_route_app.py"


def _document(
    sequence: str,
    *,
    name: str = "fixture",
    molecule: MoleculeType = MoleculeType.DNA,
    features: list[dict] | None = None,
    topology: str = "linear",
) -> SequenceDocument:
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=molecule,
        topology=topology,
        source=SourceProvenance(method="test fixture"),
        features=features or [],
    )


def test_basic_tools_have_separate_biological_groups_and_shared_engines():
    domains = dict(basic_tool_domains())
    assert tuple(domains) == ("Prokaryotic Analysis", "Eukaryotic Analysis")

    prokaryotic = {
        tool.display_name for _, tools in domains["Prokaryotic Analysis"] for tool in tools
    }
    eukaryotic = {
        tool.display_name for _, tools in domains["Eukaryotic Analysis"] for tool in tools
    }
    assert "ORF Finder" in prokaryotic
    assert "ORF Finder" not in eukaryotic
    assert "Eukaryotic CDS & Transcript Analysis" in eukaryotic
    assert "Eukaryotic CDS & Transcript Analysis" not in prokaryotic
    assert {
        "Protein Sequence Analysis",
        "Design Primers",
        "Find Restriction Sites & Map",
        "Illustrate Plasmid/Vector/Multiple CDS",
        "Design and Generate Plasmid/Vector",
        "CRISPR-Cas Guide RNA and PAM Finder",
    } <= prokaryotic & eukaryotic
    assert prokaryotic | eukaryotic == {
        tool.display_name for tool in public_tools() if tool.kind == "basic"
    }


def test_transcript_analysis_requires_an_explicit_translation_action():
    document = _document("CCCGCCATGGGGTAAATTAAA", molecule=MoleculeType.RNA)
    envelope = inspect_eukaryotic_sequence(
        document,
        input_type="Transcript or mRNA",
        host_profile="HEK293",
        genetic_code=1,
    )

    candidates = envelope.results["cds_candidates"]
    assert len(candidates) == 1
    assert candidates[0]["kozak_class"] == "Strong core context"
    assert "protein_sequence" not in envelope.results
    assert document.sequence not in eukaryotic_sequence_csv(envelope)

    protein = translate_eukaryotic_candidate(document, candidates[0], genetic_code=1)
    assert protein.molecule_type is MoleculeType.PROTEIN
    assert protein.sequence == "MG*"
    assert protein_fasta(protein).endswith("MG*\n")


def test_unannotated_genomic_dna_is_not_presented_as_a_confirmed_cds():
    document = _document("ATG" + "AAA" * 20 + "TAA")
    envelope = inspect_eukaryotic_sequence(
        document,
        input_type="Unannotated genomic DNA",
        host_profile="Saccharomyces cerevisiae",
    )

    assert envelope.results["cds_candidates"] == []
    assert any("not translated automatically" in warning for warning in envelope.warnings)


def test_targeting_analysis_reports_transparent_motifs_and_csv_only():
    sequence = "MLLLLLLLLLLLLLLLLLLLLAAANNSTKKRRKKKDEL"
    document = _document(sequence, molecule=MoleculeType.PROTEIN)
    envelope = analyze_protein_targeting(document, host_profile="HEK293")
    finding_types = {finding["type"] for finding in envelope.results["findings"]}

    assert "N-terminal hydrophobic region" in finding_types
    assert "N-linked glycosylation sequon" in finding_types
    assert "Basic-cluster/NLS-like motif" in finding_types
    assert "ER-retention-like motif" in finding_types
    assert envelope.export_targets == ["CSV"]
    rows = list(csv.DictReader(io.StringIO(protein_targeting_csv(envelope))))
    assert rows
    assert sequence not in protein_targeting_csv(envelope)


def test_cassette_validation_is_purpose_aware_and_does_not_require_an_mcs():
    features = [
        {
            "feature_id": "p",
            "type": "promoter",
            "label": "CMV promoter",
            "start": 0,
            "end": 10,
            "strand": 1,
        },
        {"feature_id": "c", "type": "CDS", "label": "GOI CDS", "start": 10, "end": 30, "strand": 1},
        {
            "feature_id": "a",
            "type": "poly_a_signal",
            "label": "bGH polyA",
            "start": 30,
            "end": 40,
            "strand": 1,
        },
        {
            "feature_id": "o",
            "type": "rep_origin",
            "label": "ColE1 ori",
            "start": 40,
            "end": 50,
            "strand": 1,
        },
        {
            "feature_id": "m",
            "type": "CDS",
            "label": "AmpR marker",
            "start": 50,
            "end": 70,
            "strand": 1,
        },
    ]
    document = _document("A" * 100, name="integrating_vector", features=features)
    envelope = validate_eukaryotic_cassette(
        document,
        host_profile="HEK293",
        expression_mode="Stable/integrating construct",
        require_bacterial_propagation=True,
        require_target_selection=False,
    )
    checks = {row["check"]: row["status"] for row in envelope.results["checks"]}

    assert checks["Bacterial propagation origin"] == "Pass"
    assert checks["Bacterial propagation marker"] == "Pass"
    assert checks["Final-host replication origin"] == "Not required"
    assert checks["Classical multiple-cloning site"] == "Optional"
    assert envelope.results["summary"]["missing_check_count"] == 0
    assert document.sequence not in eukaryotic_cassette_csv(envelope)


def test_eukaryotic_sequence_ui_offers_fasta_only_after_manual_translation():
    app = AppTest.from_file(str(DIRECT_APP))
    app.session_state["direct_route_slug_v2180"] = "eukaryotic-sequence-analysis"
    app.run(timeout=30)
    app.text_area(key="eukaryotic_sequence_input_v2190_paste_text").set_value("ATGAAATAA")
    app.button(key="eukaryotic_sequence_input_v2190_load_paste").click().run(timeout=30)
    app.button(key="eukaryotic_sequence_run_v2190").click().run(timeout=30)

    assert not app.exception
    assert "eukaryotic_sequence_protein_v2190" not in app.session_state
    assert [item.label for item in app.get("download_button")] == [
        "Download sequence analysis as CSV"
    ]

    app.button(key="eukaryotic_sequence_translate_v2190").click().run(timeout=30)
    assert not app.exception
    assert app.session_state["eukaryotic_sequence_protein_v2190"].sequence == "MK*"
    assert [item.label for item in app.get("download_button")] == [
        "Download sequence analysis as CSV",
        "Download generated protein as FASTA",
    ]


def test_tools_landing_opens_the_selected_eukaryotic_group():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.get("button_group")[0].set_value("Eukaryotic Analysis").run(timeout=30)

    eukaryotic_label = "Eukaryotic CDS & Transcript Analysis"
    labels = {button.label for button in app.button}
    assert eukaryotic_label in labels
    assert "ORF Finder" not in labels
    app.button(key=f"showcase_basic_{_stable_key(eukaryotic_label)}_v2160").click().run(timeout=30)

    assert not app.exception
    assert app.session_state["basic_tools_domain_v2190"] == "Eukaryotic Analysis"
    assert app.subheader[0].value == eukaryotic_label


def test_clear_all_preserves_selected_biological_group_and_source_mode():
    state = {
        "basic_tools_domain_v2190": "Eukaryotic Analysis",
        "basic_tools_active_v2137": "Eukaryotic CDS & Transcript Analysis",
        "eukaryotic_sequence_input_v2190_source_method": "Upload file",
        "eukaryotic_sequence_result_v2190": {"user": "result"},
    }
    clear_all_session_data(state, preserve_navigation=True, show_empty_uploader=True)

    assert state["basic_tools_domain_v2190"] == "Eukaryotic Analysis"
    assert state["basic_tools_active_v2137"] == "Eukaryotic CDS & Transcript Analysis"
    assert state["eukaryotic_sequence_input_v2190_source_method"] == "Upload file"
    assert "eukaryotic_sequence_result_v2190" not in state
