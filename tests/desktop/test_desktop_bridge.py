import json
import subprocess
import sys

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.library_index import ItemRecord

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


@pytest.fixture
def env(library):
    return {
        bridge.ENV_DESKTOP: "1",
        bridge.ENV_TOKEN: "s3cret-token",
        bridge.ENV_ROOT: str(library.root),
    }


@pytest.fixture
def items(library):
    project = library.create_project("GFP expression in E. coli")
    vectors = library.create_folder(project, "Vectors")
    inserts = library.create_folder(project, "Inserts")
    vector = library.new_sequence(vectors, "pET-28a(+)", EGFP * 3, topology="circular")
    insert = library.new_sequence(inserts, "EGFP", EGFP)
    protein = library.new_sequence(inserts, "EGFP protein", ">p\nMVSKGEELFTGVVPILVELDGDVNGHKFSV")
    trashed = library.new_sequence(inserts, "old", EGFP)
    library.trash_items([trashed.item_id])
    return {"vector": vector, "insert": insert, "protein": protein, "trashed": trashed}


def test_desktop_mode_only_with_env():
    assert bridge.desktop_mode({bridge.ENV_DESKTOP: "1"}) is True
    assert bridge.desktop_mode({}) is False
    assert bridge.desktop_mode({bridge.ENV_DESKTOP: "0"}) is False


def test_token_check_and_memory(env):
    session = {}
    assert bridge.check_token(None, session, env) is False
    assert bridge.check_token("wrong", session, env) is False
    assert bridge.check_token("s3cret-token", session, env) is True
    assert bridge.check_token(None, session, env) is True
    assert bridge.check_token("anything", {}, {bridge.ENV_TOKEN: ""}) is False


def test_picker_filters_by_extension_and_skips_trash(env, items):
    labels = [item.label for item in bridge.picker_items(["gb"], env)]
    assert labels == [
        "EGFP — GFP expression in E. coli › Inserts",
        "pET-28a(+) — GFP expression in E. coli › Vectors",
    ]
    fasta = bridge.picker_items([".fasta", "fa"], env)
    assert [item.label for item in fasta] == ["EGFP protein — GFP expression in E. coli › Inserts"]
    assert len(bridge.picker_items(None, env)) == 3


def test_open_library_item_returns_upload_like_file(env, items, library):
    upload = bridge.open_library_item(items["insert"].item_id, env)
    assert upload.name == "EGFP.gb"
    assert upload.read() == library.path_of(items["insert"].item_id).read_bytes()


def test_open_library_item_refuses_paths_outside_root(env, library, tmp_path):
    outside = tmp_path / "secret.gb"
    outside.write_text("LOCUS x", encoding="utf-8")
    library.index.upsert_item(ItemRecord(item_id="evil", rel_path="../secret.gb", name="secret"))
    with pytest.raises(PermissionError):
        bridge.open_library_item("evil", env)


def test_open_trashed_or_unknown_item_is_refused(env, items):
    with pytest.raises(FileNotFoundError):
        bridge.open_library_item(items["trashed"].item_id, env)
    with pytest.raises(FileNotFoundError):
        bridge.open_library_item("no-such-item", env)


def test_inputs_are_noted_per_route():
    session = {}
    bridge.set_current_route(session, "primer-design")
    bridge.note_inputs(session, ["a", "b", "a"], slot="template")
    bridge.set_current_route(session, "orf-finder")
    bridge.note_inputs(session, ["c"], slot="template")
    assert bridge.inputs_for(session) == ["c"]
    bridge.set_current_route(session, "primer-design")
    assert bridge.inputs_for(session) == ["a", "b"]


def test_each_input_keeps_only_its_latest_items():
    session = {}
    bridge.set_current_route(session, "cds-expression-cloning")
    bridge.note_inputs(session, ["egfp"], slot="insert")
    bridge.note_inputs(session, ["pet28"], slot="vector")
    bridge.note_inputs(session, ["mcherry"], slot="insert")
    assert bridge.inputs_for(session) == ["mcherry", "pet28"]
    bridge.note_inputs(session, [], slot="vector")
    assert bridge.inputs_for(session) == ["mcherry"]


def test_pending_result_manifest_round_trip(env, library):
    result = bridge.write_pending_result(
        data=b">F\nACGT\n",
        file_name="../primers.fasta",
        mime="text/plain",
        tool_route="primer-design",
        tool_title="Design Primers",
        input_ids=["x1"],
        environ=env,
        now="2026-10-30T12:00:00+00:00",
    )
    assert result.path.read_bytes() == b">F\nACGT\n"
    assert result.file_name == "primers.fasta"
    manifest = json.loads((result.directory / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["tool_title"] == "Design Primers"
    assert manifest["input_ids"] == ["x1"]
    assert bridge.list_pending(library.root) == [result]
    bridge.discard_pending(result)
    assert bridge.list_pending(library.root) == []


def test_half_written_result_is_not_listed(library):
    folder = library.root / ".cloneone" / "pending" / "abc"
    folder.mkdir(parents=True)
    (folder / "data.fasta").write_text(">x\nA\n", encoding="utf-8")
    assert bridge.list_pending(library.root) == []


def test_bridge_imports_without_pyside():
    code = "import sys; sys.modules['PySide6'] = None; import cloneone.desktop_bridge; print('ok')"
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "ok"
