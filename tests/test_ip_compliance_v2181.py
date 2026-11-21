import re
from pathlib import Path

from cloneone import __version__
from cloneone.legal import OPERATOR_NAME

ROOT = Path(__file__).resolve().parents[1]


def _read(relative: str) -> str:
    return (ROOT / relative).read_text(encoding="utf-8")


def test_version_operator_and_legal_notices_are_consistent():
    """One version, declared in one shape, and said the same everywhere.

    The number itself is a release decision; that the declarations agree is
    not, so this checks the agreement rather than the number.
    """

    assert re.fullmatch(r"\d+\.\d+\.\d+", __version__), __version__
    assert f'version = "{__version__}"' in _read("pyproject.toml")
    assert f'version = "{__version__}"' in _read("uv.lock")
    assert _read("README.md").startswith(f"# CloneOne {__version__}\n")
    assert f"## {__version__} —" in _read("CHANGELOG.md")
    assert OPERATOR_NAME == "Hizbullah Khan"
    for relative in (
        "LICENSE",
        "COPYRIGHT.md",
        "THIRD_PARTY_NOTICES.md",
        "TRADEMARKS.md",
        "ASSET_PROVENANCE.md",
    ):
        assert (ROOT / relative).is_file()
        assert (ROOT / relative).stat().st_size > 100


def test_database_and_bundled_sequence_sources_are_absent():
    for relative in (
        "cloneone/services/parts_catalog.py",
        "cloneone/services/reference_vectors.py",
        "cloneone/ui/biological_parts_database.py",
        "example_insert.fasta",
        "example_vector.fasta",
    ):
        assert not (ROOT / relative).exists()
    production = "\n".join(
        path.read_text(encoding="utf-8", errors="ignore")
        for path in (ROOT / "cloneone").rglob("*.py")
    )
    assert "Vectors & Biological Parts Database" not in production
    assert "J01749.1" not in production
    assert "L09137.2" not in production


def test_design_plasmid_uses_user_supplied_sequences_only():
    service = _read("cloneone/services/plasmid_design.py")
    interface = _read("cloneone/ui/design_plasmid.py")
    assert '"component_source_policy": "user-supplied-only"' in service
    assert "from cloneone.services.parts_catalog" not in service + interface
    assert "from cloneone.services.reference_vectors" not in service + interface
    assert "Bundled checksum-verified reference" not in interface


def test_release_workflow_does_not_package_source_or_binaries():
    workflow = _read(".github/workflows/release-evidence.yml")
    assert "python -m pytest -q" in workflow
    assert "git archive" not in workflow
    assert "upload-artifact" not in workflow
    assert "CloneOne-source.zip" not in workflow


def test_third_party_and_asset_provenance_risks_are_recorded():
    notices = _read("THIRD_PARTY_NOTICES.md")
    provenance = _read("ASSET_PROVENANCE.md")
    assert "primer3-py" in notices
    assert "GNU GPL v2" in notices
    assert "cloneone/assets/cloneone_logo.png" in provenance
    assert "d72139396a3bc7f4415d03896eaed33e327d8ccf5a2f295c085786caf415a98f" in provenance


def test_map_docstrings_do_not_claim_vendor_inspiration():
    visualization = _read("visualization.py")
    assert "SnapGene-inspired" not in visualization
    assert "NCBI-inspired" not in visualization
