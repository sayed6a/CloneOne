from io import StringIO
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from streamlit.testing.v1 import AppTest

from cloneone.core.contracts import FindingSeverity
from cloneone.services.parts_catalog import (
    CATALOG_RELEASE,
    REFERENCE_ONLY,
    catalog_manifest,
    get_part,
    search_parts,
)
from cloneone.services.plasmid_design import (
    assemble_plasmid,
    compatible_vector_types,
    component_from_part,
    custom_component,
    reference_vector_document,
)
from cloneone.services.plasmid_mapping import genbank_export
from cloneone.services.reference_vectors import validate_reference_vectors
from cloneone.ui.basic_tools import _tool_key
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def test_bundled_reference_vectors_reconstruct_to_expected_hashes():
    assert validate_reference_vectors() == {
        "J01749.1": {
            "name": "pBR322",
            "length": 4361,
            "sha256": "536042a7485bdabdf49c4d21a306213a098d77d19bdba57a1c6adc76ce2b8372",
        },
        "L09137.2": {
            "name": "pUC19",
            "length": 2686,
            "sha256": "8a205af08518dae1b0045c7b098986dca18824ef654e75233603602ab89cad04",
        },
    }


def test_catalog_is_versioned_searchable_and_enforces_redistribution_status():
    manifest = catalog_manifest()
    assert manifest["release"] == CATALOG_RELEASE
    assert manifest["review_status"] == "pending independent curator approval"
    assert manifest["record_count"] >= 16
    assert search_parts("beta-lactamase", host="Bacterium")[0].part_id == "pbr322-bla-cds"
    plant = search_parts(host="Plant")
    assert len(plant) >= 2
    assert all(record.redistribution_status == REFERENCE_ONLY for record in plant)
    with pytest.raises(ValueError, match="citation-only"):
        component_from_part(plant[0])


def test_host_vector_compatibility_is_explicit_and_rejects_unknown_hosts():
    assert "Phagemid" in compatible_vector_types("Bacterium")
    assert "Shuttle vector" in compatible_vector_types("Yeast")
    assert "Viral vector" in compatible_vector_types("Mammalian cell line")
    with pytest.raises(ValueError, match="Unknown host"):
        compatible_vector_types("imaginary host")


def test_plasmid_assembly_is_exact_and_maps_reverse_component_coordinates():
    backbone = reference_vector_document("J01749.1")
    component = custom_component(
        name="reverse test CDS",
        category="CDS",
        sequence="ATGAAATAG",
        orientation="reverse",
        hosts=("Bacterium",),
        source="synthetic test fixture",
    )
    design = assemble_plasmid(
        backbone,
        design_name="exact_boundary",
        host="Bacterium",
        vector_type="Plasmid",
        insertion_position=100,
        components=[component],
    )
    expected_insert = str(Seq(component.sequence).reverse_complement())
    assert design.document.sequence == backbone.sequence[:100] + expected_insert + backbone.sequence[100:]
    inserted = next(feature for feature in design.features if feature["label"] == component.name)
    assert (inserted["start"], inserted["end"], inserted["strand"]) == (100, 109, -1)
    assert design.envelope.settings["insertion_position_0b"] == 100
    assert design.envelope.results["assembled_sha256"] == design.document.source.sha256


def test_validation_blocks_missing_expression_components_and_host_mismatch():
    backbone = reference_vector_document("J01749.1")
    incompatible = custom_component(
        name="plant-only CDS",
        category="CDS",
        sequence="ATGAAATAG",
        hosts=("Plant",),
    )
    design = assemble_plasmid(
        backbone,
        design_name="blocked",
        host="Bacterium",
        vector_type="Expression plasmid",
        insertion_position=backbone.length,
        components=[incompatible],
    )
    codes = {issue.code for issue in design.issues if issue.severity is FindingSeverity.ERROR}
    assert {"missing-essential-component", "host-incompatibility"} <= codes
    assert design.envelope.results["status"] == "blocked"


def test_annotated_design_genbank_round_trip_preserves_length_and_insert_label():
    backbone = reference_vector_document("J01749.1")
    component = component_from_part(get_part("pbr322-rop-cds"))
    design = assemble_plasmid(
        backbone,
        design_name="roundtrip",
        host="Bacterium",
        vector_type="Plasmid",
        insertion_position=backbone.length,
        components=[component],
    )
    exported = genbank_export(design.document, design.features, name="roundtrip", topology="circular")
    parsed = SeqIO.read(StringIO(exported), "genbank")
    assert len(parsed.seq) == design.document.length
    labels = [feature.qualifiers.get("label", [""])[0] for feature in parsed.features]
    assert component.name in labels
    assert parsed.annotations["topology"] == "circular"


def _open_basic_tools():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    return app.button(key=f"showcase_basic_{_stable_key('ORF Finder')}_v2160").click().run(timeout=30)


def test_parts_database_and_design_plasmid_open_and_run_without_storage_controls():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_resources_v2137").click().run(timeout=30)
    app.button(
        key=f"showcase_resource_{_stable_key('Vectors & Biological Parts Database')}_v2162"
    ).click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "Vectors & Biological Parts Database"
    assert any(metric.label == "Catalog release" for metric in app.metric)

    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key=f"showcase_basic_{_stable_key('Design Plasmid')}_v2160").click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "Design Plasmid"
    app.radio(key="design_plasmid_mode_v2160").set_value("Manual assembly").run(timeout=30)
    app.multiselect(key="design_plasmid_catalog_parts_v2143").select(
        "pBR322 ROP protein CDS · copy-number control"
    ).run(timeout=30)
    assert not app.button(key="design_plasmid_run_v2143").disabled
    app.button(key="design_plasmid_run_v2143").click().run(timeout=30)
    assert not app.exception
    labels = [button.label for button in app.get("download_button")]
    assert {"Annotated GenBank", "FASTA", "Feature CSV", "Audit JSON"} <= set(labels)
    assert not any("Save" in button.label and "project" in button.label.lower() for button in app.button)
    assert any("Project saving is unavailable" in item.value for item in app.info)
