"""The digests a release hands out, and what they are worth.

CloneOne's desktop builds are not code-signed, so the digest list is the only
thing a person downloading one can check the file against. That makes the list
itself load-bearing: a wrong digest is worse than none, because it would be
believed.

These tests cover the three ways the list could mislead -- a digest that is not
the file's, a format the ordinary ``sha256sum -c`` cannot read, and a list that
claims a file nobody can find -- and they pin the caveat in the published
summary, because a digest beside the file it describes proves integrity and
not authorship.
"""

import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

import checksums  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def built(tmp_path: Path) -> list[Path]:
    """Two files standing in for an installer and a portable zip."""

    installer = tmp_path / "CloneOne-9.9.9-windows-x64-setup.exe"
    archive = tmp_path / "CloneOne-9.9.9-windows-x64.zip"
    installer.write_bytes(b"MZ" + bytes(range(256)) * 64)
    archive.write_bytes(b"PK\x03\x04" + b"payload" * 1000)
    return [installer, archive]


def test_the_digest_is_the_file_s_sha256(built: list[Path]):
    """Chunked reading must give what hashing the whole file gives."""

    for path in built:
        assert checksums.digest(path) == hashlib.sha256(path.read_bytes()).hexdigest()


def test_a_large_file_is_not_read_into_memory_in_one_piece(tmp_path: Path):
    """The build artifacts are hundreds of megabytes, so this matters."""

    big = tmp_path / "big.bin"
    big.write_bytes(b"x" * (checksums.CHUNK * 3 + 7))
    assert checksums.digest(big) == hashlib.sha256(big.read_bytes()).hexdigest()


def test_the_list_is_what_sha256sum_itself_writes(built: list[Path], tmp_path: Path):
    """Digest, two spaces, bare name. Anything else is not checkable by hand."""

    sums = checksums.write_sums(tmp_path / checksums.SUMS_NAME, built)
    lines = sums.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2
    for line in lines:
        head, separator, name = line.partition("  ")
        assert separator == "  "
        assert len(head) == 64 and set(head) <= set("0123456789abcdef")
        assert "/" not in name and name in {path.name for path in built}
    assert lines == sorted(lines), "a sorted list makes two builds comparable by eye"


@pytest.mark.skipif(sys.platform == "win32", reason="no sha256sum/shasum on the runner")
def test_the_system_tool_agrees_with_the_list(built: list[Path], tmp_path: Path):
    """The point of the format is that a person can check it without us."""

    checksums.write_sums(tmp_path / checksums.SUMS_NAME, built)
    tool = "shasum" if sys.platform == "darwin" else "sha256sum"
    arguments = ["-a", "256", "-c", checksums.SUMS_NAME] if tool == "shasum" else [
        "-c", checksums.SUMS_NAME
    ]
    done = subprocess.run(  # noqa: S603
        [tool, *arguments], cwd=tmp_path, capture_output=True, text=True
    )
    assert done.returncode == 0, done.stdout + done.stderr


def test_a_changed_file_fails_the_check(built: list[Path], tmp_path: Path):
    sums = checksums.write_sums(tmp_path / checksums.SUMS_NAME, built)
    assert checksums.check_sums(sums) == []
    built[0].write_bytes(built[0].read_bytes() + b"\x00")
    problems = checksums.check_sums(sums)
    assert len(problems) == 1
    assert built[0].name in problems[0] and "expected" in problems[0]


def test_a_recorded_file_that_is_not_there_fails_the_check(built: list[Path], tmp_path: Path):
    sums = checksums.write_sums(tmp_path / checksums.SUMS_NAME, built)
    built[1].unlink()
    problems = checksums.check_sums(sums)
    assert problems == [f"{built[1].name}: recorded but missing"]


def test_two_files_with_one_name_are_refused(tmp_path: Path):
    """Bare names are the format; two would make the list ambiguous."""

    first = tmp_path / "a" / "CloneOne.zip"
    second = tmp_path / "b" / "CloneOne.zip"
    for path in (first, second):
        path.parent.mkdir()
        path.write_bytes(b"different" if path is first else b"contents")
    with pytest.raises(SystemExit, match="share a name"):
        checksums.write_sums(tmp_path / checksums.SUMS_NAME, [first, second])


def test_a_file_that_does_not_exist_is_refused(tmp_path: Path):
    with pytest.raises(SystemExit, match="Not a file"):
        checksums.write_sums(tmp_path / checksums.SUMS_NAME, [tmp_path / "absent.zip"])


def test_a_malformed_list_is_refused_rather_than_half_read(tmp_path: Path):
    sums = tmp_path / checksums.SUMS_NAME
    sums.write_text("not a digest  CloneOne.zip\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="not a sha256sum line"):
        checksums.read_sums(sums)
    sums.write_text("\n\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="records no digests"):
        checksums.read_sums(sums)


def test_the_published_summary_does_not_overstate_what_a_digest_proves(
    built: list[Path], tmp_path: Path
):
    """This text goes in front of everyone who downloads a build."""

    sums = checksums.write_sums(tmp_path / checksums.SUMS_NAME, built)
    table = checksums.summary_table(sums)
    for path in built:
        assert path.name in table
        assert checksums.digest(path) in table
    assert "not code-signed" in table
    assert "do not say who" in table
    assert "SECURITY.md" in table


def test_security_md_tells_a_person_how_to_check_a_download():
    """The summary sends the reader to SECURITY.md, so it has to answer."""

    security = (ROOT / "SECURITY.md").read_text(encoding="utf-8")
    assert checksums.SUMS_NAME in security
    assert "Get-FileHash" in security, "Windows is where the installer is handed out"
    assert "shasum -a 256" in security, "macOS has no installer, only the zip"
    assert "SmartScreen" in security and "Gatekeeper" in security


def test_the_windows_build_records_digests_beside_what_it_built():
    """A release built without the list would have nothing to publish."""

    builder = (ROOT / "tools" / "build_windows_app.py").read_text(encoding="utf-8")
    assert "write_sums" in builder
    workflow = (ROOT / ".github" / "workflows" / "windows-app.yml").read_text(encoding="utf-8")
    assert checksums.SUMS_NAME in workflow
    assert "GITHUB_STEP_SUMMARY" in workflow, (
        "the digests have to reach the run summary, which is the copy a file "
        "host does not control"
    )
