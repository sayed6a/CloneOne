from io import BytesIO, StringIO
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from PIL import Image
from streamlit.testing.v1 import AppTest

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.deployment import UPLOAD_EPOCH_KEY, UPLOAD_RESET_MODE_KEY, clear_all_session_data
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    analyze_orfs,
    build_orf_selection_handoff,
)
from cloneone.services.plasmid_design import (
    PART_CATEGORIES,
    assemble_plasmid,
    component_from_detected_module,
    custom_component,
    detect_plasmid_modules,
    intended_component_host,
    normalized_plasmid_features,
)
from cloneone.services.protein_analysis import calculate_protein_properties, protein_analysis_pdf
from cloneone.services.restriction_mapping import restriction_map_png, scan_restriction_sites
from cloneone.services.sequence_io import parse_uploaded_sequences
from cloneone.ui.orf_common import six_frame_translation_rows
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


class Upload(BytesIO):
    def __init__(self, name: str, content: str | bytes):
        super().__init__(content.encode("utf-8") if isinstance(content, str) else content)
        self.name = name


def test_clear_all_session_data_rotates_upload_widget_generation_and_removes_stale_input():
    state = {
        "basic_tools_active_v2137": "ORF Finder",
        "orf_finder_v2139_source_method_epoch_0": "Upload file",
        "orf_finder_v2139_upload_epoch_0": "old upload",
        "shared_sequence_documents_v2138": ["old document"],
        "cloneone_public_upload_registry_v2140": {"orf": [{"size": 4}]},
        UPLOAD_EPOCH_KEY: 4,
    }

    clear_all_session_data(state, preserve_navigation=True, show_empty_uploader=True)

    assert state[UPLOAD_EPOCH_KEY] == 5
    assert state["basic_tools_active_v2137"] == "ORF Finder"
    assert UPLOAD_RESET_MODE_KEY in state
    assert all(
        "old upload" not in str(value).casefold()
        for key, value in state.items()
        if key != UPLOAD_RESET_MODE_KEY
    )
    assert "shared_sequence_documents_v2138" not in state


def test_orf_upload_is_empty_after_clear_and_after_paste_to_upload_switch():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key=f"showcase_basic_{_stable_key('ORF Finder')}_v2160").click().run(timeout=30)

    app.radio(key="orf_finder_v2139_source_method").set_value("Upload file").run(timeout=30)
    uploader = next(item for item in app.get("file_uploader") if item.label == "Upload a sequence file")
    uploader.set_value(("old.fasta", b">old\nATGAAATAG\n", "text/plain"))
    app.button(key="basic_tools_clear_session_v2140").click().run(timeout=30)

    assert not app.exception
    assert app.radio(key="orf_finder_v2139_source_method").value == "Upload file"
    uploader = next(item for item in app.get("file_uploader") if item.label == "Upload a sequence file")
    assert uploader.value is None

    app.radio(key="orf_finder_v2139_source_method").set_value("Paste sequence").run(timeout=30)
    app.radio(key="orf_finder_v2139_source_method").set_value("Upload file").run(timeout=30)
    uploader = next(item for item in app.get("file_uploader") if item.label == "Upload a sequence file")
    assert uploader.value is None


def test_protein_fasta_and_multi_record_content_are_supported_independently_of_extension():
    documents = parse_uploaded_sequences(
        Upload("renamed.data", ">alpha\nMKWVTFIS\n>beta\nACDEFGHIK\n")
    )

    assert [document.name for document in documents] == ["alpha", "beta"]
    assert all(document.molecule_type is MoleculeType.PROTEIN for document in documents)
    assert all(document.source.format == "FASTA/text" for document in documents)

    bare = parse_uploaded_sequences(Upload("translated.faa", "MKWVTFISLLFLFSSAYSR"))[0]
    assert bare.molecule_type is MoleculeType.PROTEIN
    assert bare.sequence.startswith("MKWV")

    nucleotide_named_as_protein = parse_uploaded_sequences(
        Upload("nucleotide.faa", ">dna\nATGCGTATGCGT\n")
    )[0]
    assert nucleotide_named_as_protein.molecule_type is MoleculeType.DNA

    separate_files = parse_uploaded_sequences(
        [
            Upload("first.fasta", ">first\nMKWVTFIS\n"),
            Upload("second.fasta", ">second\nACDEFGHIK\n"),
        ]
    )
    assert [document.name for document in separate_files] == ["first", "second"]


def test_regulatory_context_contains_only_identified_coordinate_assigned_features():
    document = SequenceDocument(
        name="orf_input",
        sequence="CCCATGAAACCCTAAAGG",
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(method="test"),
        features=[
            {"type": "promoter", "label": "test promoter", "start": 0, "end": 3, "strand": 1},
            {"type": "misc_feature", "label": "unidentified region", "start": 3, "end": 6, "strand": None},
        ],
    )
    envelope = analyze_orfs(
        document,
        OrfSettings(
            sequence_class=SequenceClass.PROKARYOTIC,
            include_partial_orfs=False,
            minimum_protein_length=1,
        ),
    )

    features = [
        feature
        for candidate in envelope.results["candidates"]
        for feature in candidate["regulatory_features"]
    ]
    assert features
    assert all(feature["feature"] and feature["evidence_label"] for feature in features)
    assert all(feature["start"] < feature["end"] for feature in features)
    assert all(feature["strand"] in {-1, 1} for feature in features)
    assert all(
        feature["evidence_label"] != "Not assessable from the supplied sequence"
        for feature in features
    )


def test_orf_handoff_retains_the_original_analysis_and_selected_dna_metadata():
    document = SequenceDocument(
        name="orf_input",
        sequence="CCCATGAAACCCTAAAGG",
        molecule_type=MoleculeType.DNA,
    )
    envelope = analyze_orfs(
        document,
        OrfSettings(
            sequence_class=SequenceClass.PROKARYOTIC,
            include_partial_orfs=False,
            minimum_protein_length=1,
        ),
    )
    candidate = envelope.results["candidates"][0]
    handoff = build_orf_selection_handoff(
        document,
        envelope,
        candidate["candidate_id"],
        target_tool="Translate",
    )

    assert handoff.analysis is envelope
    assert handoff.document.sequence == document.sequence
    assert handoff.candidate["dna_sequence"] == candidate["dna_sequence"]
    assert handoff.candidate["frame"] == candidate["frame"]
    assert handoff.candidate["ui_start"] == candidate["ui_start"]


def test_translate_frame_comparison_keeps_all_six_frames_and_labels_complete_cds():
    document = SequenceDocument(
        name="orf_input",
        sequence="CCCATGAAACCCTAAAGG",
        molecule_type=MoleculeType.DNA,
    )
    envelope = analyze_orfs(
        document,
        OrfSettings(
            sequence_class=SequenceClass.PROKARYOTIC,
            include_partial_orfs=False,
            minimum_protein_length=1,
        ),
    )

    rows = six_frame_translation_rows(envelope)

    assert [row["Frame"] for row in rows] == ["+1", "+2", "+3", "-1", "-2", "-3"]
    assert rows[0]["Translation label"] == "Methionine start → TAA stop codon"
    assert rows[0]["CDS labels"] == "CDS 1: Methionine start → TAA stop codon"
    assert all(
        row["Translation label"] == "No complete methionine-start-to-stop CDS"
        for row in rows[1:]
    )


def test_protein_analysis_pdf_is_sequence_first_and_contains_report_sections():
    sequence = "MKWVTFISLLFLFSSAYSR"
    properties = calculate_protein_properties(sequence)
    report = protein_analysis_pdf("alpha", sequence, properties)

    assert report.startswith(b"%PDF")
    assert report.index(b"Protein sequence") < report.index(b"Length and properties")
    assert b"Amino-acid composition" in report
    assert b"Atomic composition report" in report


def test_protein_analysis_ui_uses_tabular_composition_and_has_no_json_widget():
    source = (ROOT / "cloneone" / "ui" / "protein_analysis.py").read_text(encoding="utf-8")
    assert "st.json(" not in source
    # The rows moved into the service so the Mac app builds the same table.
    assert "atomic_rows(" in source
    from cloneone.services.protein_analysis import atomic_rows, calculate_protein_properties

    rows = atomic_rows(calculate_protein_properties("MKWVTFISLLFLFSSAYSR"))
    assert [row["Element"] for row in rows][:3] == ["C", "H", "N"]


def test_restriction_map_png_covers_the_complete_sequence_and_sites():
    document = SequenceDocument(
        name="map_input",
        sequence="A" * 498 + "GAATTC" + "C" * 996 + "GAATTC" + "G" * 500,
        molecule_type=MoleculeType.DNA,
    )
    envelope = scan_restriction_sites(document, ["EcoRI"], topology="linear")
    image_bytes = restriction_map_png(
        document.length,
        envelope.results["site_rows"],
        topology="linear",
        title="map_input restriction map",
    )

    with Image.open(BytesIO(image_bytes)) as image:
        assert image.format == "PNG"
        assert image.width > 1000
        assert image.height > 200


def test_plasmid_module_detection_uses_annotated_misc_features_and_multiple_hosts():
    document = SequenceDocument(
        name="annotated_backbone",
        sequence="ACGT" * 400,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        source=SourceProvenance(method="upload", filename="snapgene_export.dna"),
        features=[
            {"type": "misc_feature", "label": "p15A origin", "start": 0, "end": 100, "strand": 1},
            {"type": "misc_feature", "label": "CEN/ARS", "start": 120, "end": 240, "strand": 1},
            {"type": "misc_feature", "label": "CMV promoter", "start": 260, "end": 360, "strand": 1},
            {"type": "misc_feature", "label": "bGH polyA", "start": 380, "end": 450, "strand": 1},
            {"type": "misc_feature", "label": "AmpR", "start": 500, "end": 700, "strand": -1},
            {"type": "misc_feature", "label": "MCS", "start": 720, "end": 760, "strand": 1},
            {"type": "misc_feature", "label": "left border (T-DNA)", "start": 800, "end": 840, "strand": 1},
        ],
    )

    modules = detect_plasmid_modules(document)
    categories = {(module["label"], module["category"]) for module in modules}
    assert ("p15A origin", "origin") in categories
    assert ("CEN/ARS", "origin") in categories
    assert ("AmpR", "marker") in categories
    assert ("MCS", "MCS/assembly") in categories
    assert ("left border (T-DNA)", "T-DNA border") in categories
    p15a = next(module for module in modules if module["label"] == "p15A origin")
    cen_ars = next(module for module in modules if module["label"] == "CEN/ARS")
    assert "Bacterium" in p15a["host_hints"]
    assert "Yeast" in cen_ars["host_hints"]
    assert p15a["source_filename"] == "snapgene_export.dna"
    assert {"evidence", "confidence", "strand", "ui_start", "ui_end"} <= p15a.keys()
    normalized = normalized_plasmid_features(document)
    assert {feature.get("category") for feature in normalized} >= {"origin", "marker", "promoter", "polyA", "MCS/assembly"}


def test_genbank_misc_feature_qualifiers_feed_module_detection():
    record = SeqRecord(Seq("ACGT" * 300), id="known_vector", name="known_vector")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "circular"
    record.features = [
        SeqFeature(
            FeatureLocation(20, 120, strand=1),
            type="misc_feature",
            qualifiers={"label": ["CEN/ARS origin"]},
        ),
        SeqFeature(
            FeatureLocation(200, 350, strand=-1),
            type="misc_feature",
            qualifiers={"note": ["kanamycin resistance marker"]},
        ),
    ]
    text = StringIO()
    SeqIO.write(record, text, "genbank")
    document = parse_uploaded_sequences(Upload("known_vector.gb", text.getvalue()))[0]
    modules = detect_plasmid_modules(document)
    assert any(module["category"] == "origin" for module in modules)
    assert any(module["category"] == "marker" for module in modules)
    assert all(module["source_filename"] == "known_vector.gb" for module in modules)


def test_restriction_mcs_mode_blocks_an_assembly_without_an_acceptor_region():
    backbone = SequenceDocument(
        name="backbone",
        sequence="ACGT" * 200,
        molecule_type=MoleculeType.DNA,
    )
    components = [
        custom_component(name="ori", category="origin", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="marker", category="marker", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="promoter", category="promoter", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="terminator", category="terminator", sequence="ATGC", hosts=("Bacterium",)),
    ]
    design = assemble_plasmid(
        backbone,
        design_name="missing_mcs",
        host="Bacterium",
        vector_type="Expression plasmid",
        insertion_position=backbone.length,
        components=components,
        design_context={
            "assembly_method": "Restriction / MCS",
            "cargo_mode": "GOI coding sequence",
            "require_cds": False,
        },
    )

    missing = [issue for issue in design.issues if issue.code == "missing-essential-component"]
    assert any("MCS/assembly" in issue.message for issue in missing)


def test_expression_design_requires_mcs_and_linker_even_when_the_goi_is_optional():
    backbone = SequenceDocument(
        name="backbone",
        sequence="ACGT" * 200,
        molecule_type=MoleculeType.DNA,
    )
    components = [
        custom_component(name="ori", category="origin", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="marker", category="marker", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="promoter", category="promoter", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="terminator", category="terminator", sequence="ATGC", hosts=("Bacterium",)),
    ]
    design = assemble_plasmid(
        backbone,
        design_name="missing_required_acceptor",
        host="Bacterium",
        vector_type="Expression plasmid",
        insertion_position=backbone.length,
        components=components,
        design_context={"require_linker": True, "require_cds": False},
    )

    messages = " ".join(issue.message for issue in design.issues)
    assert "MCS/assembly" in messages
    assert "assembly linker" in messages


def test_imported_module_host_hints_are_preserved_for_compatibility_validation():
    document = SequenceDocument(
        name="annotated_backbone",
        sequence="ACGT" * 100,
        molecule_type=MoleculeType.DNA,
        features=[
            {"type": "misc_feature", "label": "p15A origin", "start": 0, "end": 40, "strand": 1}
        ],
    )
    module = next(item for item in detect_plasmid_modules(document) if item["category"] == "origin")
    imported = component_from_detected_module(
        document,
        module,
        host="Yeast",
    )

    assert imported.hosts == ("Bacterium",)
    assert any("host-incompatibility" == issue.code for issue in assemble_plasmid(
        document,
        design_name="host_mismatch",
        host="Yeast",
        vector_type="Plasmid",
        insertion_position=document.length,
        components=[imported],
    ).issues)


def test_shuttle_roles_can_assign_bacterial_and_yeast_origins_to_their_matching_hosts():
    backbone = SequenceDocument(
        name="bacterial_backbone",
        sequence="ACGT" * 100,
        molecule_type=MoleculeType.DNA,
        features=[
            {"type": "misc_feature", "label": "p15A origin", "start": 0, "end": 40, "strand": 1},
        ],
    )
    yeast_source = SequenceDocument(
        name="yeast_backbone",
        sequence="TGCA" * 100,
        molecule_type=MoleculeType.DNA,
        features=[
            {"type": "misc_feature", "label": "CEN/ARS origin", "start": 0, "end": 40, "strand": 1},
        ],
    )
    module = next(item for item in detect_plasmid_modules(yeast_source) if item["category"] == "origin")
    yeast_origin = component_from_detected_module(yeast_source, module, host="Yeast")
    assert intended_component_host(
        yeast_origin,
        propagation_host="Bacterium",
        expression_host="Yeast",
    ) == "Yeast"

    # The bacterial half, which this test built a backbone for and then never
    # checked. "bacterial and yeast origins" is the claim in the name; before
    # the audit of 31 December 2026 only the yeast one was asserted, and the
    # unused `backbone` was the only trace of the omission.
    bacterial_module = next(
        item for item in detect_plasmid_modules(backbone) if item["category"] == "origin"
    )
    bacterial_origin = component_from_detected_module(backbone, bacterial_module, host="Bacterium")
    assert intended_component_host(
        bacterial_origin,
        propagation_host="Bacterium",
        expression_host="Yeast",
    ) == "Bacterium"


def test_expression_cassette_requires_promoter_before_cds_and_termination_afterwards():
    backbone = SequenceDocument(
        name="backbone",
        sequence="ACGT" * 200,
        molecule_type=MoleculeType.DNA,
    )
    common = [
        custom_component(name="ori", category="origin", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="marker", category="marker", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="terminator", category="terminator", sequence="ATGC", hosts=("Bacterium",)),
        custom_component(name="cds", category="CDS", sequence="ATGAAATAG", hosts=("Bacterium",)),
        custom_component(name="promoter", category="promoter", sequence="ATGC", hosts=("Bacterium",)),
    ]
    design = assemble_plasmid(
        backbone,
        design_name="misordered_expression",
        host="Bacterium",
        vector_type="Expression plasmid",
        insertion_position=backbone.length,
        components=common,
        design_context={"assembly_method": "Gibson Assembly", "overlap_length": 25},
    )
    codes = {issue.code for issue in design.issues}
    assert {"expression-order-promoter", "expression-order-terminator"} <= codes


def test_basic_tool_sources_use_shared_export_output_heading_and_hide_old_frame_toggle():
    tool_sources = (
        "cloneone/ui/orf_finder.py",
        "cloneone/ui/translate.py",
        "cloneone/ui/protein_analysis.py",
        "cloneone/ui/complement_reverse.py",
        "cloneone/ui/design_primers.py",
        "cloneone/ui/restriction_mapper.py",
        "cloneone/ui/plasmid_mapper.py",
        "cloneone/ui/design_plasmid.py",
        "cloneone/ui/crispr_guide_finder.py",
    )
    for relative in tool_sources:
        source = (ROOT / relative).read_text(encoding="utf-8")
        assert "Export Output" in source
    assert "Show all six frames" not in (ROOT / "cloneone/ui/orf_finder.py").read_text(encoding="utf-8")
    assert "Show all six frames" not in (ROOT / "cloneone/ui/translate.py").read_text(encoding="utf-8")
