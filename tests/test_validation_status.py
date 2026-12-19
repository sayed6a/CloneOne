"""Does VALIDATION_STATUS.md still describe the tools that actually exist?

The file states, per tool, how far its outputs are checked against values
CloneOne did not produce. That is the strongest scientific claim the project
makes in public, and it is hand-written, so it drifts the moment a tool is
added, renamed or retired and nobody remembers this file.

The same gap let the vendored UniProtKB records go a day without the
attribution CC BY asks for, which is held structurally now by
``test_every_vendored_reference_record_is_attributed``. These tests do the
same job for the validation claims: the registry and the document have to
agree, every state has to be one the document itself defines, and every test
named as evidence has to exist.

What they deliberately do not check is whether a state is *deserved*. No test
can decide that ``externally-anchored`` is the right word for a particular
tool; a reader has to. What these catch is the claim that has quietly stopped
corresponding to anything.
"""

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATUS = ROOT / "VALIDATION_STATUS.md"
REGISTRY = ROOT / "cloneone" / "data" / "public_tools.json"

TOOL_SECTION = "## 1. Tools"
STATE_SECTION = "## How to read the states"


def _read_status() -> str:
    return STATUS.read_text(encoding="utf-8")


def _section(heading: str) -> str:
    text = _read_status()
    assert heading in text, f"{heading} is missing from VALIDATION_STATUS.md"
    return text.split(heading, 1)[1].split("\n## ", 1)[0]


def _rows(section: str, width: int) -> list[list[str]]:
    """The body rows of a markdown table with `width` columns."""

    rows = []
    for line in section.splitlines():
        if not line.startswith("|"):
            continue
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) != width or set("".join(cells)) <= set("- "):
            continue
        rows.append(cells)
    return rows


def defined_states() -> set[str]:
    return {
        match.group(1)
        for cells in _rows(_section(STATE_SECTION), 2)
        for match in [re.fullmatch(r"`([a-z-]+)`", cells[0])]
        if match
    }


def tool_rows() -> dict[str, list[str]]:
    """Each tool id in section 1, with the cells of its row."""

    rows = {}
    for cells in _rows(_section(TOOL_SECTION), 4):
        match = re.fullmatch(r"`([a-z_]+)`", cells[0])
        if match:
            rows[match.group(1)] = cells
    return rows


def registered_tool_ids() -> set[str]:
    return {tool["id"] for tool in json.loads(REGISTRY.read_text(encoding="utf-8"))}


def test_every_registered_tool_states_its_validation():
    """A tool reachable at /tools/<slug> has a row, and nothing else does."""

    documented = set(tool_rows())
    registered = registered_tool_ids()
    assert documented, "VALIDATION_STATUS.md section 1 lists no tools"

    undocumented = sorted(registered - documented)
    assert not undocumented, (
        "tools in cloneone/data/public_tools.json with no row in "
        f"VALIDATION_STATUS.md: {', '.join(undocumented)}. A tool reachable at "
        "/tools/<slug> has to say what its validation consists of, even if the "
        "answer is that it has none."
    )

    stale = sorted(documented - registered)
    assert not stale, (
        "VALIDATION_STATUS.md describes tools that are not in the registry: "
        f"{', '.join(stale)}. If a tool was renamed or retired, its row has to "
        "follow, or the file keeps making a claim about nothing."
    )


def test_every_tool_claims_a_state_the_file_defines():
    """A row has to use the vocabulary the file sets out, not invent one."""

    defined = defined_states()
    assert defined, "VALIDATION_STATUS.md defines no states"

    for tool_id, cells in sorted(tool_rows().items()):
        claimed = set(re.findall(r"`([a-z-]+)`", cells[1]))
        assert claimed, (
            f"{tool_id} has a row in VALIDATION_STATUS.md with no state in its "
            "State column."
        )
        unknown = sorted(claimed - defined)
        assert not unknown, (
            f"{tool_id} claims {', '.join(unknown)}, which "
            f"'{STATE_SECTION.lstrip('# ')}' does not define. Either define the "
            "state there or use one that exists."
        )


def test_no_state_is_defined_and_never_used():
    """A vocabulary that outgrows the table is a sign the table went stale."""

    used = {
        state
        for cells in tool_rows().values()
        for state in re.findall(r"`([a-z-]+)`", cells[1])
    }
    unused = sorted(defined_states() - used)
    assert not unused, (
        f"VALIDATION_STATUS.md defines states no tool claims: {', '.join(unused)}. "
        "Either a tool lost its row, or the definition outlived what it described."
    )


def test_every_test_named_as_evidence_exists():
    """The evidence is the tests. A row citing a deleted file proves nothing."""

    cited = sorted(set(re.findall(r"`(tests/[\w/]+\.py)`", _read_status())))
    assert cited, "VALIDATION_STATUS.md cites no test files"

    missing = sorted(path for path in cited if not (ROOT / path).is_file())
    assert not missing, (
        "VALIDATION_STATUS.md names test files that do not exist: "
        f"{', '.join(missing)}. The rows citing them are claiming evidence the "
        "repository no longer holds."
    )


def test_the_tool_table_is_not_quietly_truncated():
    """The prose counts the tools. If it disagrees with the table, one is wrong."""

    text = _read_status()
    match = re.search(r"The (\w+) tools below are the ones registered", text)
    assert match, "VALIDATION_STATUS.md no longer says how many tools it covers"
    words = {
        "ten": 10, "eleven": 11, "twelve": 12, "thirteen": 13, "fourteen": 14,
        "fifteen": 15, "sixteen": 16, "seventeen": 17, "eighteen": 18,
        "nineteen": 19, "twenty": 20,
    }
    claimed = words.get(match.group(1))
    assert claimed is not None, (
        f"VALIDATION_STATUS.md says '{match.group(1)} tools'; add that number to "
        "the words mapping in this test so the count stays checkable."
    )
    assert claimed == len(tool_rows()) == len(registered_tool_ids()), (
        f"VALIDATION_STATUS.md says {claimed} tools, its table has "
        f"{len(tool_rows())} rows, and the registry holds "
        f"{len(registered_tool_ids())}."
    )
