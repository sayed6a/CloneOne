from io import StringIO
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from streamlit.testing.v1 import AppTest

from cloneone.core.contracts import (
    FindingSeverity,
    MoleculeType,
    SequenceDocument,
    SourceProvenance,
)
from cloneone.services.plasmid_design import (
    HOST_CATEGORIES,
    PART_CATEGORIES,
    assemble_plasmid,
    compatible_vector_types,
    custom_component,
)
from cloneone.services.plasmid_mapping import genbank_export
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def _backbone() -> SequenceDocument:
    return SequenceDocument(
        name="user_backbone",
        sequence="ACGT" * 300,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        source=SourceProvenance(method="user_upload", filename="backbone.fasta"),
        features=[],
    )


def test_no_bundled_parts_or_reference_vector_modules_are_shipped():
    assert not (ROOT / "cloneone" / "services" / "parts_catalog.py").exists()
    assert not (ROOT / "cloneone" / "services" / "reference_vectors.py").exists()
    assert not (ROOT / "cloneone" / "ui" / "biological_parts_database.py").exists()


def test_user_supplied_component_categories_and_host_rules_are_explicit():
    assert "CDS" in PART_CATEGORIES
    assert "origin" in PART_CATEGORIES
    assert "Bacterium" in HOST_CATEGORIES
    assert "Phagemid" in compatible_vector_types("Bacterium")
    assert "Shuttle vector" in compatible_vector_types("Yeast")
    with pytest.raises(ValueError, match="Unknown host"):
        compatible_vector_types("imaginary host")


def test_plasmid_assembly_is_exact_and_maps_reverse_component_coordinates():
    backbone = _backbone()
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
    assert design.envelope.settings["component_source_policy"] == "user-supplied-only"
    assert design.document.source.metadata["component_source_policy"] == "user-supplied-only"


def test_validation_blocks_missing_expression_components_and_declared_host_mismatch():
    incompatible = custom_component(
        name="plant-only CDS",
        category="CDS",
        sequence="ATGAAATAG",
        hosts=("Plant",),
    )
    design = assemble_plasmid(
        _backbone(),
        design_name="blocked",
        host="Bacterium",
        vector_type="Expression plasmid",
        insertion_position=1200,
        components=[incompatible],
    )
    codes = {issue.code for issue in design.issues if issue.severity is FindingSeverity.ERROR}
    assert {"missing-essential-component", "host-incompatibility"} <= codes
    assert design.envelope.results["status"] == "blocked"


def test_annotated_design_genbank_round_trip_preserves_length_and_insert_label():
    component = custom_component(
        name="user insert",
        category="user-defined",
        sequence="ATGAAATAG",
        source="user-designed test fixture",
    )
    design = assemble_plasmid(
        _backbone(),
        design_name="roundtrip",
        host="Bacterium",
        vector_type="Plasmid",
        insertion_position=1200,
        components=[component],
    )
    exported = genbank_export(design.document, design.features, name="roundtrip", topology="circular")
    parsed = SeqIO.read(StringIO(exported), "genbank")
    assert len(parsed.seq) == design.document.length
    labels = [feature.qualifiers.get("label", [""])[0] for feature in parsed.features]
    assert component.name in labels
    assert parsed.annotations["topology"] == "circular"


def test_design_plasmid_opens_as_user_supplied_only():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    label = "Design and Generate Plasmid/Vector"
    app.button(key=f"showcase_basic_{_stable_key(label)}_v2160").click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == label
    visible = " ".join(
        item.value for item in (*app.warning, *app.info, *app.caption, *app.markdown)
    )
    assert "no biological-parts database" in visible.casefold()
    assert "Bundled checksum-verified reference" not in [item.label for item in app.radio]
