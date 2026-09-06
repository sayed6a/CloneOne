from cloneone.core.contracts import MoleculeType
from cloneone.services.restriction_mapping import (
    digest_sequence,
    enzyme_rows_csv,
    filter_enzyme_rows,
    fragment_rows_csv,
    fragments_fasta,
    restriction_map_svg,
    scan_restriction_sites,
)
from cloneone.services.sequence_io import document_from_sequence


def _document(sequence: str, topology: str = "linear"):
    return document_from_sequence(
        sequence,
        name="restriction_fixture",
        molecule_type=MoleculeType.DNA,
        topology=topology,
    )


def test_restriction_scan_reports_cutters_non_cutters_coordinates_and_sources():
    document = _document("AAAAGAATTCAAAAGGATCCAAAA")
    result = scan_restriction_sites(document, ["EcoRI", "BamHI", "HindIII"])
    rows = {row["enzyme"]: row for row in result.results["enzyme_rows"]}
    assert rows["EcoRI"]["recognition_positions_1b"] == [5]
    assert rows["EcoRI"]["cut_boundaries_0b"] == [5]
    assert rows["EcoRI"]["cut_boundary_labels"] == ["after base 5"]
    assert rows["BamHI"]["cutting_class"] == "unique cutter"
    assert rows["HindIII"]["cutting_class"] == "non-cutter"
    assert rows["EcoRI"]["reference_url"].startswith("https://")
    assert result.results["counts"] == {
        "all": 3,
        "unique": 2,
        "multiple": 0,
        "non_cutters": 1,
        "sites": 2,
    }
    assert {item.kind.value for item in result.evidence} == {
        "direct_sequence_calculation",
        "database_annotation",
    }


def test_restriction_filters_cover_unique_multiple_noncutters_and_end_types():
    document = _document("GAATTC" + "A" * 10 + "GAATTC" + "A" * 10)
    result = scan_restriction_sites(document, ["EcoRI", "SmaI", "HindIII"])
    rows = result.results["enzyme_rows"]
    assert [row["enzyme"] for row in filter_enzyme_rows(rows, cutting_classes=["multiple cutter"])] == [
        "EcoRI"
    ]
    blunt = filter_enzyme_rows(rows, end_types=["blunt"])
    assert [row["enzyme"] for row in blunt] == ["SmaI"]
    noncutters = filter_enzyme_rows(rows, cutting_classes=["non-cutter"])
    assert {row["enzyme"] for row in noncutters} == {"SmaI", "HindIII"}


def test_linear_digest_conserves_and_reconstructs_every_base():
    document = _document("AAAAGAATTCAAAAGGATCCAAAA")
    digest = digest_sequence(document, ["EcoRI", "BamHI"])
    fragments = digest.results["fragments"]
    assert [fragment["length"] for fragment in fragments] == [5, 10, 9]
    assert sum(fragment["length"] for fragment in fragments) == document.length
    assert "".join(fragment["sequence"] for fragment in fragments) == document.sequence
    assert digest.results["length_conserved"] is True
    assert digest.results["reconstructed_exactly"] is True
    assert fragments[0]["right_terminal"]["label"] == "EcoRI"
    assert fragments[1]["left_terminal"]["label"] == "EcoRI"
    assert fragments[1]["right_terminal"]["label"] == "BamHI"


def test_circular_digest_wraps_origin_and_reconstructs_rotated_sequence():
    document = _document("GAATTC" + "A" * 12 + "GGATCC" + "T" * 8, topology="circular")
    digest = digest_sequence(document, ["EcoRI", "BamHI"])
    fragments = digest.results["fragments"]
    assert len(fragments) == 2
    assert sum(fragment["length"] for fragment in fragments) == document.length
    assert any(fragment["wraps_origin"] for fragment in fragments)
    origin = digest.results["reconstruction_origin_0b"]
    reconstructed = "".join(fragment["sequence"] for fragment in fragments)
    assert reconstructed == document.sequence[origin:] + document.sequence[:origin]


def test_uncut_sequence_is_one_conserved_fragment_and_exports_are_complete():
    document = _document("A" * 100)
    digest = digest_sequence(document, ["EcoRI"])
    assert digest.results["fragment_count"] == 1
    assert digest.results["fragments"][0]["sequence"] == document.sequence
    scan = scan_restriction_sites(document, ["EcoRI"])
    assert "EcoRI" in enzyme_rows_csv(scan.results["enzyme_rows"])
    assert "fragment_1" in fragment_rows_csv(digest.results["fragments"])
    fasta = fragments_fasta(document.name, digest.results["fragments"])
    assert fasta.startswith(">restriction_fixture_fragment_1")
    assert "".join(fasta.splitlines()[1:]) == document.sequence


def test_restriction_maps_export_linear_and_circular_svg():
    document = _document("AAAAGAATTCAAAA")
    scan = scan_restriction_sites(document, ["EcoRI"])
    linear = restriction_map_svg(
        document.length,
        scan.results["site_rows"],
        topology="linear",
        title="linear map",
        selected_enzymes=["EcoRI"],
    )
    circular = restriction_map_svg(
        document.length,
        scan.results["site_rows"],
        topology="circular",
        title="circular map",
        selected_enzymes=["EcoRI"],
    )
    assert linear.startswith("<svg") and "linear map" in linear and "EcoRI" in linear
    assert circular.startswith("<svg") and "circular map" in circular and "<circle" in circular
