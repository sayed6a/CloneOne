"""The workflows added for H-04, H-01's coverage artifact and M-05's SBOM.

These are checked as text, on any system, because that is all that can be
checked without GitHub: a workflow is only ever really exercised by running it.
What the assertions are for is the decisions inside these files that are easy to
undo by accident -- that the macOS build stays unsigned until there is an Apple
identity to sign with, that coverage is published without a pass mark, and that
the bill of materials stays out of the one workflow which promises to upload
nothing.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / ".github" / "workflows"
MACOS = WORKFLOWS / "macos-app.yml"
TESTS = WORKFLOWS / "tests.yml"
SBOM = WORKFLOWS / "sbom.yml"
RELEASE = WORKFLOWS / "release-evidence.yml"


def _read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


# --- H-04: the macOS app is built and started in CI ------------------------


def test_the_macos_workflow_builds_and_starts_the_app():
    text = _read(MACOS)
    assert "runs-on: macos-latest" in text
    assert "tools/build_macos_app.py" in text
    assert "--self-test" in text
    assert "contents: read" in text
    assert "dist/CloneOne-macos-arm64.zip" in text
    assert "SHA256SUMS.txt" in text
    assert "GITHUB_STEP_SUMMARY" in text, (
        "the digests have to reach the run summary, which is the copy a file "
        "host does not control"
    )


def test_the_macos_workflow_signs_nothing_and_reads_no_secret():
    """Signing and notarising wait for H-05, and a CI build is not a release.

    An ad-hoc build proves the bundle assembles and starts. The moment this
    workflow grows a Developer ID it starts producing something that looks
    distributable, which is a release decision and not a CI one.
    """
    text = _read(MACOS)
    assert "secrets." not in text
    assert "--notarize" not in text
    assert "--sign-identity" not in text
    assert "CLONEONE_SIGN_IDENTITY" not in text
    assert "CLONEONE_NOTARY_PROFILE" not in text


def test_the_macos_workflow_checks_primer3_and_its_source_are_in_the_bundle():
    """Presence alone can pass for the wrong reason; the source check cannot.

    `cloneone/extras.py` puts the person's own extras folder on the import
    path, so on a machine where someone installed primer3-py themselves the app
    reports a working Primer3 whether or not the bundle holds one. That is
    exactly what happened on the machine this workflow was written on, before
    the bundle carried Primer3 at all. A runner has no such folder, but the
    workflow does not rest on that: it also checks `libprimer3.c` is inside the
    app, which no import path can fake.
    """
    text = _read(MACOS)
    assert "'^primer3 [0-9]'" in text, "the self-test must require a working Primer3"
    assert "libprimer3.c" in text, (
        "presence of the module is not presence of the source the GPL asks for"
    )
    for name in ("GPL-2.0.txt", "GPL-3.0.txt", "LGPL-3.0.txt", "SOURCE.txt"):
        assert name in text, f"{name} must be checked into the bundle"
    spec = _read(ROOT / "packaging" / "CloneOne.spec")
    excluded = spec[spec.index("EXCLUDED = [") : spec.index("]", spec.index("EXCLUDED = ["))]
    assert '"primer3"' not in excluded, (
        "the workflow checks the bundle carries Primer3, so the spec must not "
        "exclude it; if the Mac app ever stops bundling it, both change"
    )


def test_the_macos_workflow_checks_the_runner_architecture():
    """packaging/CloneOne.spec builds arm64 only."""
    assert 'target_arch="arm64"' in _read(ROOT / "packaging" / "CloneOne.spec")
    text = _read(MACOS)
    assert "uname -m" in text and "arm64" in text


# --- H-01: coverage is published, and is not a gate ------------------------


def test_coverage_is_measured_and_published():
    text = _read(TESTS)
    assert "coverage:" in text
    assert "--cov" in text
    assert "coverage-report" in text
    assert "htmlcov" in text and "coverage.xml" in text
    assert "upload-artifact" in text


@pytest.mark.parametrize("workflow", [TESTS, SBOM, MACOS])
def test_no_workflow_turns_coverage_into_a_pass_mark(workflow: Path):
    """A `fail_under` would make the number a target rather than a measurement.

    `tests/test_coverage_scope.py` holds that absence in `pyproject.toml`. It
    cannot see a threshold passed on a command line in CI, which is the other
    place one could appear.
    """
    # Comments are stripped first: these workflows explain in prose why there
    # is no threshold, and that explanation must not read as one.
    lines = [line for line in _read(workflow).splitlines() if not line.lstrip().startswith("#")]
    text = "\n".join(lines)
    assert not re.search(r"--cov-fail-under|fail[-_]under", text), (
        f"{workflow.name} sets a coverage threshold; the measurement is "
        f"published to be read, not to be passed"
    )


# --- M-05: the bill of materials -------------------------------------------


def test_the_sbom_workflow_builds_a_reproducible_cyclonedx_document():
    text = _read(SBOM)
    assert "cyclonedx" in text
    assert "--output-reproducible" in text, (
        "without it the document carries a fresh serial number each run and the "
        "recorded digest means nothing"
    )
    assert "--validate" in text
    assert "cloneone.cdx.json" in text
    assert "GITHUB_STEP_SUMMARY" in text


def test_the_sbom_describes_what_ships_and_not_the_test_chain():
    text = _read(SBOM)
    assert '".[desktop]"' in text
    assert '"[dev' not in text and "[dev," not in text, (
        "an SBOM generated from an environment carrying pytest, ruff and "
        "hypothesis describes the test chain, not the product"
    )


def test_the_sbom_artifact_explains_the_primer3_licence_entry():
    """The document records GPL-2.0-only for primer3-py, which is not its licence.

    The generator reads packaging metadata rather than the source headers. An
    SBOM that contradicts THIRD_PARTY_NOTICES.md without saying why would send
    the next reader to re-derive H-08 from scratch.
    """
    text = _read(SBOM)
    assert "GPL-2.0-only" in text
    assert "THIRD_PARTY_NOTICES.md" in text
    assert "libprimer3.c" in text
    assert "metadata mismatch, not a licence conflict" in text


def test_the_bill_of_materials_stays_out_of_the_release_evidence_workflow():
    """release-evidence.yml promises to upload nothing, and that promise is kept.

    The audit register proposed putting the SBOM there. Doing so would have
    broken `test_release_workflow_does_not_package_source_or_binaries` in
    `tests/test_ip_compliance_v2181.py`, which bans `upload-artifact` in that
    file outright. The ban is an intellectual-property control; the right move
    was a separate workflow rather than a looser control.
    """
    release = _read(RELEASE)
    assert "upload-artifact" not in release
    assert "cyclonedx" not in release
    assert "upload-artifact" in _read(SBOM)


# --- shared: supply chain ---------------------------------------------------


@pytest.mark.parametrize("workflow", [MACOS, SBOM, TESTS])
def test_every_action_is_pinned_to_a_commit(workflow: Path):
    """A moving tag is a third party's right to change what runs here later."""
    uses = re.findall(r"uses:\s*(\S+)", _read(workflow))
    assert uses, f"{workflow.name} uses no actions at all"
    for ref in uses:
        _, _, version = ref.partition("@")
        assert re.fullmatch(r"[0-9a-f]{40}", version), (
            f"{ref} in {workflow.name} is not pinned to a full commit SHA"
        )


# --- CI load: one run per change -------------------------------------------


def _trigger(text: str, name: str) -> list[str] | None:
    """The lines under one trigger in a workflow's `on:` block, or None.

    Parsed as text rather than with PyYAML, which is installed here only as
    something else's dependency and is declared nowhere in pyproject.toml.
    Returns an empty list for a trigger written bare, as `push:` with nothing
    under it -- which is the shape this file exists to catch.
    """
    lines = text.splitlines()
    try:
        start = lines.index("on:")
    except ValueError:
        return None
    block: list[str] = []
    for line in lines[start + 1 :]:
        if line and not line.startswith(" "):
            break
        block.append(line)
    for index, line in enumerate(block):
        if line.strip().rstrip(":") == name and line.startswith("  ") and not line.startswith("   "):
            under: list[str] = []
            for following in block[index + 1 :]:
                if following.strip() and not following.startswith("    "):
                    break
                under.append(following)
            return under
    return None


@pytest.mark.parametrize("workflow", sorted(WORKFLOWS.glob("*.yml")), ids=lambda path: path.name)
def test_a_workflow_does_not_run_twice_for_one_change(workflow: Path):
    """A `push` with no branches beside a `pull_request` runs everything twice.

    GitHub treats the two events as unrelated, so a push to a branch that has
    an open pull request starts the whole workflow once for each, and the
    second copy is not a retry -- it competes with the first for runners. That
    cost tests.yml a required macOS check: the push copy of the job passed and
    the pull request copy was cancelled, having never been given a runner.
    """
    text = _read(workflow)
    push = _trigger(text, "push")
    if push is None or _trigger(text, "pull_request") is None:
        pytest.skip(f"{workflow.name} does not answer to both events")
    branches = [line for line in push if line.strip().startswith("branches:")]
    assert branches, (
        f"{workflow.name} answers to every push and to pull requests, so every "
        f"push to a branch with an open pull request runs it twice"
    )
    assert '"**"' not in branches[0] and "'**'" not in branches[0], (
        f"{workflow.name} filters push to every branch, which is no filter"
    )


def test_the_test_workflow_still_runs_for_a_pull_request_into_any_base():
    """Narrowing `push` puts pull requests in sole charge of branch coverage.

    codeql.yml and security.yml filter `pull_request` to develop and main as
    well, and so run on no stacked pull request at all. tests.yml must not copy
    that half: a pull request based on another branch is exactly where the
    suite still has to run, and it is the only thing left that runs it there.
    """
    under = _trigger(_read(TESTS), "pull_request")
    assert under is not None
    assert not [line for line in under if line.strip().startswith("branches:")], (
        "a base-branch filter here would leave a stacked pull request untested"
    )


def test_the_test_workflow_cancels_superseded_runs_except_on_main():
    """Cancel work a later push has replaced, but never a commit's only run.

    Keyed on the ref: a force-push leaves the previous run going, holding a
    place in the runner queue for a commit nobody will merge. main is excluded
    because a run there is the record for a commit that has landed, not a
    draft, and the next push must not take it away.
    """
    text = _read(TESTS)
    assert "\nconcurrency:\n" in text
    block = text.split("\nconcurrency:\n", 1)[1].split("\n\n", 1)[0]
    # The ref has to be in the group line itself. Looking for it anywhere in
    # the block passes on the `cancel-in-progress` condition below, which was
    # how the first version of this test let a group of `${{ github.workflow }}`
    # through -- one bucket for the whole repository, where a push to any
    # branch cancels every other branch's run.
    group = [line for line in block.splitlines() if line.strip().startswith("group:")]
    assert len(group) == 1, block
    assert "github.ref" in group[0], "a group that ignores the ref cancels other branches' runs"
    assert "cancel-in-progress:" in block
    assert "refs/heads/main" in block, (
        "cancel-in-progress must be conditioned, or a push to main can cancel "
        "the only run the commit before it will ever have"
    )
