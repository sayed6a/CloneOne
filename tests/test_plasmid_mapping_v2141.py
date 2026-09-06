from io import BytesIO

from PIL import Image

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.services.plasmid_mapping import (
    add_user_feature,
    apply_feature_edits,
    build_plasmid_map,
    feature_table_csv,
    genbank_export,
    map_png,
    map_svg,
    normalise_features,
)
from cloneone.services.sequence_io import parse_uploaded_sequences


class Upload(BytesIO):
    def __init__(self, name: str, data: bytes):
        super().__init__(data)
        self.name = name

    def getvalue(self):
        return super().getvalue()


def _complex_document() -> SequenceDocument:
    sequence = "ATGC" * 250
    features = [
        {
            "type": "CDS",
            "start": 0,
            "end": 1000,
            "strand": -1,
            "label": "origin_spanning_cds",
            "parts": [
                {"start": 900, "end": 1000, "strand": -1, "location": "[900:1000](-)"},
                {"start": 0, "end": 120, "strand": -1, "location": "[0:120](-)"},
            ],
            "qualifiers": {
                "label": ["origin_spanning_cds"],
                "gene": ["demoA"],
                "note": ["compound reverse feature"],
            },
            "operator": "join",
            "is_compound": True,
            "location": "join{[900:1000](-), [0:120](-)}",
        },
        {
            "type": "promoter",
            "start": 150,
            "end": 220,
            "strand": 1,
            "label": "P_demo",
            "parts": [{"start": 150, "end": 220, "strand": 1}],
            "qualifiers": {"label": ["P_demo"]},
            "operator": None,
            "is_compound": False,
        },
    ]
    return SequenceDocument(
        name="pStage5",
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        source=SourceProvenance(
            method="upload",
            filename="pStage5.gb",
            format="GenBank",
            parser="fixture",
        ),
        description="Stage 5 compound-feature fixture",
        features=features,
        annotations={
            "molecule_type": "DNA",
            "topology": "circular",
            "organism": "synthetic construct",
            "taxonomy": "other sequences; synthetic sequences",
            "date": "28-AUG-2026",
        },
        dbxrefs=["Project:stage5"],
    )


def test_metadata_absence_is_explicit_and_not_predicted():
    document = SequenceDocument(
        name="plain",
        sequence="ATGC" * 20,
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(method="paste"),
    )
    result = build_plasmid_map(document)
    assert result.results["metadata_status"] == "absent"
    assert result.results["features"] == []
    assert any("No source feature annotations" in warning for warning in result.warnings)


def test_compound_reverse_origin_feature_round_trips_through_genbank():
    document = _complex_document()
    features = normalise_features(document)
    genbank = genbank_export(document, features, topology="circular")
    parsed = parse_uploaded_sequences(Upload("roundtrip.gb", genbank.encode("utf-8")))[0]
    assert parsed.sequence == document.sequence
    assert parsed.topology == "circular"
    assert parsed.description == document.description
    assert parsed.dbxrefs == document.dbxrefs
    assert parsed.annotations["organism"] == "synthetic construct"
    compound = next(feature for feature in parsed.features if feature["label"] == "origin_spanning_cds")
    assert compound["strand"] == -1
    assert compound["operator"] == "join"
    assert compound["is_compound"] is True
    assert [(part["start"], part["end"], part["strand"]) for part in compound["parts"]] == [
        (900, 1000, -1),
        (0, 120, -1),
    ]
    assert compound["qualifiers"]["gene"] == ["demoA"]
    assert compound["qualifiers"]["note"] == ["compound reverse feature"]


def test_compound_coordinates_are_preserved_until_user_explicitly_changes_them():
    document = _complex_document()
    features = normalise_features(document)
    unchanged, warnings = apply_feature_edits(
        features,
        [
            {
                "feature_id": "feature_1",
                "label": "renamed",
                "category": "CDS",
                "color": "#123ABC",
                "strand": -1,
                "start_0b": 0,
                "end_0b": 1000,
            }
        ],
        sequence_length=document.length,
    )
    assert warnings == []
    assert len(unchanged[0]["parts"]) == 2
    assert unchanged[0]["color"] == "#123ABC"

    simplified, warnings = apply_feature_edits(
        unchanged,
        [
            {
                "feature_id": "feature_1",
                "start_0b": 10,
                "end_0b": 500,
                "strand": 1,
                "label": "simple edit",
                "category": "CDS",
                "color": "#123ABC",
            }
        ],
        sequence_length=document.length,
    )
    assert simplified[0]["parts"] == [
        {"start": 10, "end": 500, "strand": 1, "ref": None, "ref_db": None, "location": ""}
    ]
    assert simplified[0]["is_compound"] is False
    assert any("replaced the original compound location" in warning for warning in warnings)


def test_user_feature_category_colour_and_feature_table_are_exported():
    document = _complex_document()
    features = add_user_feature(
        normalise_features(document),
        sequence_length=document.length,
        label="custom marker",
        start_1b=301,
        end_1b=450,
        strand=1,
        category="marker",
        color="#ABCDEF",
    )
    custom = features[-1]
    assert custom["start"] == 300 and custom["end"] == 450
    assert custom["category"] == "marker"
    assert custom["color"] == "#ABCDEF"
    table = feature_table_csv(features)
    assert "custom marker" in table
    assert "#ABCDEF" in table
    assert "parts_0b_half_open" in table


def test_circular_and_linear_image_exports_include_custom_colours_and_dpi():
    document = _complex_document()
    features = normalise_features(document)
    features[0]["color"] = "#123ABC"
    circular_svg = map_svg(document, features, topology="circular", title="circular fixture")
    linear_svg = map_svg(document, features, topology="linear", title="linear fixture")
    assert "#123ABC" in circular_svg and "circular fixture" in circular_svg
    assert "#123ABC" in linear_svg and "linear fixture" in linear_svg

    png_300 = map_png(document, features, topology="circular", dpi=300)
    png_600 = map_png(document, features, topology="linear", dpi=600)
    with Image.open(BytesIO(png_300)) as image_300:
        assert image_300.format == "PNG"
        assert image_300.info["dpi"][0] >= 299
        size_300 = image_300.size
    with Image.open(BytesIO(png_600)) as image_600:
        assert image_600.format == "PNG"
        assert image_600.info["dpi"][0] >= 599
        size_600 = image_600.size
    # Dense external labels may expand the map canvas; it must never shrink
    # below the historical 760 x 620 logical-pixel export surface.
    assert size_300[0] >= 2280
    assert size_300[1] >= 1860
    assert size_600 == (6600, 1800)
