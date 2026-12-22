import re
from pathlib import Path

from cloneone import __version__
from cloneone.legal import OPERATOR_NAME

ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DATA_HEADING = (
    "### Reference data in the repository, not in the application"
)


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


def _notice_reference_data_rows() -> list[tuple[str, str]]:
    """Every `tests/science/data` file the notices name, with the terms beside it.

    The notices name each record in full. A wildcard would read as covering a
    record added later, under a row written for the ones already there, and
    that is the one mistake this test exists to catch, so a wildcard in the
    table is itself a failure rather than something to expand.
    """

    notices = _read("THIRD_PARTY_NOTICES.md")
    assert REFERENCE_DATA_HEADING in notices, REFERENCE_DATA_HEADING
    section = notices.split(REFERENCE_DATA_HEADING, 1)[1].split("\n## ", 1)[0]
    rows: list[tuple[str, str]] = []
    for line in section.splitlines():
        if not line.startswith("|"):
            continue
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) != 3:
            continue
        for match in re.finditer(r"`(tests/science/data/[^`]+)`", cells[1]):
            rows.append((match.group(1), cells[2]))
    return rows


def test_every_vendored_reference_record_is_attributed():
    """Nothing enters `tests/science/data` without a notice naming its terms.

    The UniProtKB records were committed on 18 December 2026 and attributed on
    the 19th. For a day the repository redistributed CC BY 4.0 data without the
    attribution that licence asks for, and nothing here would have said so: the
    obligation arrived with a test, not with a change to the licensing. This
    makes the next one structural instead of remembered.
    """

    rows = _notice_reference_data_rows()
    assert rows, "THIRD_PARTY_NOTICES.md names no file in tests/science/data"

    attributed: set[Path] = set()
    for named, terms in rows:
        assert "*" not in named and "?" not in named, (
            f"{named} in THIRD_PARTY_NOTICES.md is a wildcard. Name each record "
            "in full, so that a record added later cannot inherit terms and a "
            "retrieval date recorded for the ones already here."
        )
        path = ROOT / named
        assert path.is_file(), (
            f"{named} is attributed in THIRD_PARTY_NOTICES.md but is not in the "
            "repository. If the record was removed, remove its attribution too."
        )
        assert len(terms) > 40, (
            f"{named} is named in THIRD_PARTY_NOTICES.md without stating the "
            "licence or terms it is redistributed under."
        )
        attributed.add(path)

    present = {
        path
        for path in (ROOT / "tests" / "science" / "data").rglob("*")
        if path.is_file() and "__pycache__" not in path.parts
    }
    unattributed = sorted(str(path.relative_to(ROOT)) for path in present - attributed)
    assert not unattributed, (
        "reference data the repository redistributes with no line in "
        f"THIRD_PARTY_NOTICES.md: {', '.join(unattributed)}. Add a row to the "
        f"table under '{REFERENCE_DATA_HEADING.lstrip('# ')}' naming the file, "
        "the licence or stated terms, and the date it was retrieved."
    )


def test_reference_data_stays_out_of_the_distributed_package():
    """The notices rest the whole section on this, so it is worth holding.

    The records are attributed because the repository redistributes them; the
    claim that they go no further is what keeps them out of the Mac app's and
    the Windows installer's own notices.
    """

    pyproject = _read("pyproject.toml")
    assert "[tool.setuptools.packages.find]" in pyproject
    assert 'include = ["cloneone*"]' in pyproject


def test_map_docstrings_do_not_claim_vendor_inspiration():
    visualization = _read("cloneone/legacy/visualization.py")
    assert "SnapGene-inspired" not in visualization
    assert "NCBI-inspired" not in visualization
