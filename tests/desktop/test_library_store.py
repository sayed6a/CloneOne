import os
import shutil
import sys

import pytest
from Bio import SeqIO

from cloneone.desktop.library_store import ADDED_OUTSIDE, LibraryStore

# chmod(0) takes read access away on macOS and Linux, except from root; on
# Windows it only sets the read-only flag, and the file can still be read.
CANNOT_REVOKE_READ = sys.platform == "win32" or os.geteuid() == 0

EGFP_START = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


def _project(library):
    project = library.create_project("GFP expression in E. coli")
    vectors = library.create_folder(project, "Vectors")
    inserts = library.create_folder(project, "Inserts")
    return project, vectors, inserts


def test_open_creates_layout(tmp_path):
    store = LibraryStore.open(tmp_path / "Lib")
    assert (tmp_path / "Lib" / ".cloneone" / "library.sqlite").is_file()
    assert (tmp_path / "Lib" / "Trash").is_dir()
    store.index.close()


def test_create_project_and_folder(library):
    """A project is made in the Sequence Library and appears in both."""

    project, vectors, _ = _project(library)
    assert project == "Sequence Library/GFP expression in E. coli"
    assert vectors == "Sequence Library/GFP expression in E. coli/Vectors"
    assert (library.root / vectors).is_dir()
    assert (library.root / "Annotation Library/GFP expression in E. coli").is_dir()
    with pytest.raises(FileExistsError):
        library.create_folder(project, "Vectors")
    with pytest.raises(ValueError):
        library.create_project("bad/name")


def test_import_copies_and_never_moves(library, tmp_path, write_genbank):
    _, vectors, _ = _project(library)
    source = write_genbank(tmp_path / "outside" / "pUC19.gb", "ATGC" * 100, topology="circular")
    before = source.read_bytes()
    (record,) = library.import_files([source], vectors)
    assert source.read_bytes() == before
    assert (library.root / record.rel_path).read_bytes() == before
    assert record.rel_path == f"{vectors}/pUC19.gb"
    assert record.type_label == "Circular DNA"


def test_import_same_name_twice_keeps_both(library, tmp_path, write_genbank):
    _, vectors, _ = _project(library)
    source = write_genbank(tmp_path / "outside" / "pUC19.gb", "ATGC" * 100)
    first = library.import_files([source], vectors)[0]
    second = library.import_files([source], vectors)[0]
    assert (first.name, second.name) == ("pUC19", "pUC19 2")
    assert [r.name for r in library.items_in(vectors)] == ["pUC19", "pUC19 2"]


def test_new_dna_sequence_saves_genbank_with_topology(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP start", EGFP_START, topology="circular")
    path = library.path_of(record.item_id)
    assert path.suffix == ".gb"
    parsed = SeqIO.read(path, "genbank")
    assert str(parsed.seq) == EGFP_START
    assert parsed.annotations["topology"] == "circular"
    assert parsed.annotations["molecule_type"] == "DNA"
    assert record.name == "EGFP start"


def test_new_protein_sequence_saves_fasta(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP protein", ">EGFP\nMVSKGEELFTGVVPILVELDGDVNGHKFSV")
    path = library.path_of(record.item_id)
    assert path.suffix == ".fasta"
    assert record.type_label == "Protein"


def test_new_sequence_rejects_empty_text(library):
    _, _, inserts = _project(library)
    with pytest.raises(ValueError):
        library.new_sequence(inserts, "empty", "   ")


def test_rename_renames_file_and_keeps_id(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    renamed = library.rename_item(record.item_id, "EGFP CDS")
    assert renamed.item_id == record.item_id
    assert renamed.rel_path == f"{inserts}/EGFP CDS.gb"
    assert library.path_of(record.item_id).is_file()
    assert not (library.root / record.rel_path).exists()


def test_rename_rejects_illegal_name(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    with pytest.raises(ValueError):
        library.rename_item(record.item_id, "EGFP/CDS")
    assert library.path_of(record.item_id).name == "EGFP.gb"


def test_rename_refuses_existing_name(library):
    _, _, inserts = _project(library)
    first = library.new_sequence(inserts, "A", EGFP_START)
    library.new_sequence(inserts, "B", EGFP_START)
    with pytest.raises(FileExistsError):
        library.rename_item(first.item_id, "B")


def test_move_and_duplicate(library):
    _, vectors, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    (moved,) = library.move_items([record.item_id], vectors)
    assert moved.rel_path == f"{vectors}/EGFP.gb" and moved.item_id == record.item_id
    copy = library.duplicate_item(record.item_id)
    assert copy.item_id != record.item_id and copy.name == "EGFP 2"
    assert library.index.history_for(copy.item_id)[-1].text == "Duplicated from EGFP"


def test_trash_and_put_back_restore_original_folder(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    library.trash_items([record.item_id])
    assert library.items_in(inserts) == []
    assert [r.item_id for r in library.trashed()] == [record.item_id]
    assert (library.root / "Trash" / "EGFP.gb").is_file()
    (back,) = library.put_back([record.item_id])
    assert back.rel_path == f"{inserts}/EGFP.gb" and back.status == "ok"
    assert library.trashed() == []


def test_empty_trash_deletes_only_trash(library):
    _, _, inserts = _project(library)
    keep = library.new_sequence(inserts, "keep", EGFP_START)
    gone = library.new_sequence(inserts, "gone", EGFP_START)
    library.trash_items([gone.item_id])
    assert library.empty_trash() == 1
    assert library.index.get(gone.item_id) is None
    assert library.path_of(keep.item_id).is_file()
    assert list((library.root / "Trash").iterdir()) == []


def test_empty_trash_leaves_files_it_does_not_list(library):
    _, _, inserts = _project(library)
    gone = library.new_sequence(inserts, "gone", EGFP_START)
    library.trash_items([gone.item_id])
    stranger = library.root / "Trash" / "lab notebook.docx"
    stranger.write_text("not a CloneOne item", encoding="utf-8")
    (library.root / "Trash" / "Old scans").mkdir()
    assert library.empty_trash() == 1
    assert library.index.get(gone.item_id) is None
    assert not (library.root / "Trash" / "gone.gb").exists()
    assert stranger.exists()
    assert (library.root / "Trash" / "Old scans").is_dir()


def test_replacing_a_file_the_index_has_not_seen_lists_it_in_trash(library, tmp_path):
    _, _, inserts = _project(library)
    unseen = library.root / inserts / "EGFP.fasta"
    unseen.write_text(f">EGFP\n{EGFP_START}\n", encoding="utf-8")
    result_dir = tmp_path / "pending"
    result_dir.mkdir()
    (result_dir / "EGFP.fasta").write_text(f">EGFP\n{EGFP_START}ATG\n", encoding="utf-8")

    class Result:
        directory = result_dir
        path = result_dir / "EGFP.fasta"
        tool_title = "Design Primers"
        input_ids = ()

    library.save_pending_result(Result(), inserts, "EGFP", collision="replace")
    assert [r.name for r in library.trashed()] == ["EGFP"]
    assert library.empty_trash() == 1
    assert list((library.root / "Trash").iterdir()) == []


def test_scan_picks_up_file_added_in_finder(library, write_genbank):
    _, vectors, _ = _project(library)
    write_genbank(library.root / vectors / "pBR322.gb", "ATGC" * 50, topology="circular")
    report = library.scan()
    assert report.added == 1
    (record,) = library.items_in(vectors)
    assert record.name == "pBR322"
    assert library.index.history_for(record.item_id)[0].text == ADDED_OUTSIDE
    assert ADDED_OUTSIDE in ("Added in Finder", "Added in File Explorer")


def test_scan_keeps_id_after_finder_rename(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    library.index.set_star(record.item_id, True)
    path = library.path_of(record.item_id)
    path.rename(path.with_name("EGFP renamed.gb"))
    report = library.scan()
    assert report.moved == 1 and report.missing == 0
    after = library.index.get(record.item_id)
    assert (after.name, after.starred) == ("EGFP renamed", True)
    assert library.index.history_for(record.item_id)[-1].text == "Renamed from EGFP"


def test_scan_keeps_id_after_finder_move_to_other_folder(library):
    _, vectors, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    shutil.move(library.path_of(record.item_id), library.root / vectors / "EGFP.gb")
    library.scan()
    after = library.index.get(record.item_id)
    assert after.rel_path == f"{vectors}/EGFP.gb"
    assert library.index.history_for(record.item_id)[-1].text == (
        "Moved from GFP expression in E. coli › Inserts"
    )


def test_scan_marks_deleted_file_missing(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    library.path_of(record.item_id).unlink()
    report = library.scan()
    assert report.missing == 1
    assert library.index.get(record.item_id).status == "missing"
    assert library.items_in(inserts) == []


def test_name_of_a_file_deleted_in_finder_can_be_used_again(library, tmp_path, write_genbank):
    _, vectors, _ = _project(library)
    first = write_genbank(tmp_path / "first" / "pUC19.gb", "ATGC" * 100)
    (old,) = library.import_files([first], vectors)
    library.index.set_notes(old.item_id, "colony 3, box 12")
    library.path_of(old.item_id).unlink()
    library.scan()
    second = write_genbank(tmp_path / "second" / "pUC19.gb", "GGCC" * 100)
    (new,) = library.import_files([second], vectors)
    assert new.item_id != old.item_id and new.rel_path == f"{vectors}/pUC19.gb"
    library.scan()
    assert [r.item_id for r in library.items_in(vectors)] == [new.item_id]
    assert library.index.get(new.item_id).notes == ""
    assert [h.text for h in library.index.history_for(new.item_id)] == ["Imported from pUC19.gb"]
    assert library.index.get(old.item_id).status == "missing"


def test_name_used_again_before_the_rescan_marks_the_old_item_missing(
    library, tmp_path, write_genbank
):
    _, vectors, _ = _project(library)
    first = write_genbank(tmp_path / "first" / "pUC19.gb", "ATGC" * 100)
    (old,) = library.import_files([first], vectors)
    library.path_of(old.item_id).unlink()
    second = write_genbank(tmp_path / "second" / "pUC19.gb", "GGCC" * 100)
    (new,) = library.import_files([second], vectors)
    assert library.index.get(old.item_id).status == "missing"
    assert [r.item_id for r in library.items_in(vectors)] == [new.item_id]


def test_rename_to_a_name_freed_in_finder_keeps_the_items_identity(library):
    _, _, inserts = _project(library)
    a = library.new_sequence(inserts, "A", EGFP_START)
    b = library.new_sequence(inserts, "B", ">B\n" + "ATGC" * 30)
    library.index.set_notes(b.item_id, "colony 3, box 12")
    library.path_of(a.item_id).unlink()
    library.scan()
    library.rename_item(b.item_id, "A")
    library.scan()
    after = library.index.get(b.item_id)
    assert (after.rel_path, after.status, after.notes) == (
        f"{inserts}/A.gb",
        "ok",
        "colony 3, box 12",
    )
    assert library.index.get(a.item_id).status == "missing"


def test_put_back_to_a_name_freed_in_finder(library):
    _, _, inserts = _project(library)
    trashed = library.new_sequence(inserts, "A", EGFP_START)
    library.trash_items([trashed.item_id])
    other = library.new_sequence(inserts, "A", ">A\n" + "ATGC" * 30)
    library.path_of(other.item_id).unlink()
    library.scan()
    (back,) = library.put_back([trashed.item_id])
    assert (back.rel_path, back.status) == (f"{inserts}/A.gb", "ok")


def test_file_put_back_in_finder_gets_its_identity_back(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    library.index.set_notes(record.item_id, "box 12")
    path = library.path_of(record.item_id)
    saved = path.read_bytes()
    path.unlink()
    library.scan()
    path.write_bytes(saved)
    report = library.scan()
    assert report.added == 0
    after = library.index.get(record.item_id)
    assert (after.status, after.notes) == ("ok", "box 12")


def test_different_file_at_a_missing_items_path_is_a_new_item(library, write_genbank):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    library.index.set_notes(record.item_id, "box 12")
    path = library.path_of(record.item_id)
    path.unlink()
    library.scan()
    write_genbank(path, "GGCC" * 100)
    report = library.scan()
    assert report.added == 1
    (current,) = library.items_in(inserts)
    assert current.item_id != record.item_id and current.notes == ""
    assert library.index.get(record.item_id).status == "missing"


def test_scan_updates_changed_file(library, write_genbank):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "seq", ">seq\n" + "A" * 200)
    path = library.path_of(record.item_id)
    write_genbank(path, "A" * 300)
    report = library.scan()
    assert report.updated == 1
    assert library.index.get(record.item_id).length == 300


def test_scan_lists_corrupt_file_with_error_status(library):
    _, vectors, _ = _project(library)
    (library.root / vectors / "broken.gb").write_text("LOCUS nonsense\n", encoding="utf-8")
    library.scan()
    (record,) = library.items_in(vectors)
    assert record.status == "error" and record.description


@pytest.mark.skipif(CANNOT_REVOKE_READ, reason="root, or Windows, may read every file")
def test_scan_lists_a_file_it_may_not_read_and_reads_it_once_allowed(library, write_genbank):
    _, vectors, _ = _project(library)
    path = write_genbank(library.root / vectors / "locked.gb", "ATGC" * 50)
    path.chmod(0)
    try:
        library.scan()
        (record,) = library.items_in(vectors)
        assert record.status == "error"
        assert "not allowed to read" in record.error
        assert record.description == record.error
    finally:
        path.chmod(0o644)
    library.scan()
    (record,) = library.items_in(vectors)
    assert (record.status, record.length) == ("ok", 200)


def test_scan_skips_broken_links(library, write_genbank):
    _, vectors, _ = _project(library)
    try:
        (library.root / vectors / "gone.gb").symlink_to(library.root / "nowhere.gb")
    except OSError:
        pytest.skip("this system needs extra rights to make a symbolic link")
    write_genbank(library.root / vectors / "real.gb", "ATGC" * 50)
    library.scan()
    assert [r.name for r in library.items_in(vectors)] == ["real"]


def test_scan_carries_on_when_a_file_vanishes_midway(library, write_genbank, monkeypatch):
    from cloneone.desktop import library_store

    _, vectors, _ = _project(library)
    write_genbank(library.root / vectors / "a.gb", "ATGC" * 50)
    write_genbank(library.root / vectors / "b.gb", "GGCC" * 50)
    real_sha256 = library_store._sha256

    def vanishing(path):
        if path.name == "a.gb":
            raise FileNotFoundError(2, "No such file or directory")
        return real_sha256(path)

    monkeypatch.setattr(library_store, "_sha256", vanishing)
    library.scan()
    assert [r.name for r in library.items_in(vectors)] == ["b"]


@pytest.mark.skipif(
    sys.platform == "win32", reason="Windows will not rename a folder whose index is open"
)
def test_scan_refuses_while_the_library_folder_is_unavailable(library, tmp_path):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    library.root.rename(tmp_path / "unplugged")
    try:
        with pytest.raises(FileNotFoundError, match="not available"):
            library.scan()
    finally:
        (tmp_path / "unplugged").rename(library.root)
    assert library.index.get(record.item_id).status == "ok"


@pytest.mark.skipif(CANNOT_REVOKE_READ, reason="root, or Windows, may read every folder")
def test_folder_tree_survives_a_folder_it_may_not_read(library):
    _, vectors, _ = _project(library)
    locked = library.root / vectors
    locked.chmod(0)
    try:
        tree = library.folder_tree()
    finally:
        locked.chmod(0o755)
    sequences = tree.children[0]
    assert [c.name for c in sequences.children[0].children] == ["Inserts", "Vectors"]


def test_history_written_for_import_rename_move_trash(library, tmp_path):
    _, vectors, inserts = _project(library)
    source = tmp_path / "EGFP.fasta"
    source.write_text(">EGFP\n" + EGFP_START + "\n", encoding="utf-8")
    (record,) = library.import_files([source], inserts)
    library.rename_item(record.item_id, "EGFP CDS")
    library.move_items([record.item_id], vectors)
    library.trash_items([record.item_id])
    assert [h.text for h in library.index.history_for(record.item_id)] == [
        "Imported from EGFP.fasta",
        "Renamed from EGFP",
        "Moved from GFP expression in E. coli › Inserts",
        "Moved to Trash",
    ]


def test_folder_tree_counts_and_skips_hidden_and_trash(library):
    project, vectors, inserts = _project(library)
    library.create_folder(vectors, "Old")
    library.new_sequence(inserts, "EGFP", EGFP_START)
    (library.root / ".hidden").mkdir()
    tree = library.folder_tree()
    assert [child.name for child in tree.children] == ["Sequence Library", "Annotation Library"]
    sequences, annotations = tree.children
    assert sequences.is_library and annotations.is_library
    (project_node,) = sequences.children
    assert project_node.is_project
    assert project_node.rel_path == project
    assert [(c.name, c.item_count) for c in project_node.children] == [
        ("Inserts", 1),
        ("Vectors", 0),
    ]
    assert [c.name for c in project_node.children[1].children] == ["Old"]


def test_search_and_starred(library):
    _, _, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    library.index.set_star(record.item_id, True)
    assert [r.item_id for r in library.search("egfp")] == [record.item_id]
    assert [r.item_id for r in library.starred()] == [record.item_id]


def test_read_only_store_refuses_changes(tmp_path):
    writer = LibraryStore.open(tmp_path / "Lib")
    project = writer.create_project("P")
    reader = LibraryStore.open(tmp_path / "Lib", read_only=True)
    try:
        with pytest.raises(PermissionError):
            reader.create_folder(project, "Vectors")
        with pytest.raises(PermissionError):
            reader.scan()
    finally:
        reader.index.close()
        writer.index.close()


def test_a_folder_is_renamed_by_its_case_alone(library):
    """This disk does not tell "Inserts" from "inserts"; CloneOne must."""

    _top, _vectors, inserts = _project(library)
    record = library.new_sequence(inserts, "EGFP", EGFP_START)
    renamed = library.rename_folder(inserts, "INSERTS")
    assert renamed.endswith("/INSERTS")
    assert (library.root / renamed).is_dir()
    # Everything inside keeps its place and its identity.
    assert [item.item_id for item in library.items_in(renamed)] == [record.item_id]
    assert library.index.get(record.item_id).rel_path.startswith(renamed)


# -- the two libraries ------------------------------------------------------


def test_a_sequence_goes_left_and_a_result_goes_right(library, tmp_path):
    """The kind of file decides the library, whatever folder was chosen."""

    _top, _vectors, inserts = _project(library)
    sequence = tmp_path / "EGFP.fasta"
    sequence.write_text(">EGFP\n" + EGFP_START + "\n", encoding="utf-8")
    picture = tmp_path / "map.png"
    picture.write_bytes(b"\x89PNG\r\n\x1a\n" + b"0" * 40)
    [kept] = library.import_files([sequence], inserts)
    [drawn] = library.import_files([picture], inserts)
    assert kept.rel_path == f"{inserts}/EGFP.fasta"
    assert drawn.rel_path == "Annotation Library/GFP expression in E. coli/Inserts/map.png"


def test_a_project_is_renamed_and_trashed_on_both_sides(library):
    project, _vectors, inserts = _project(library)
    library.new_sequence(inserts, "EGFP", EGFP_START)
    renamed = library.rename_folder(project, "GFP in BL21")
    assert renamed == "Sequence Library/GFP in BL21"
    assert (library.root / "Annotation Library/GFP in BL21").is_dir()
    library.trash_folder(renamed)
    assert not (library.root / renamed).exists()
    assert not (library.root / "Annotation Library/GFP in BL21").exists()


def test_neither_library_can_be_renamed_duplicated_or_trashed(library):
    for name in ("Sequence Library", "Annotation Library"):
        with pytest.raises(ValueError):
            library.rename_folder(name, "Something else")
        with pytest.raises(ValueError):
            library.duplicate_folder(name)
        with pytest.raises(ValueError):
            library.trash_folder(name)
        assert (library.root / name).is_dir()


def test_a_library_from_before_the_split_is_moved_into_it(tmp_path):
    """Projects go left, results go right, and a copy is kept first."""

    from cloneone.desktop.library_store import LibraryStore

    root = tmp_path / "Old library"
    (root / "CloneOne" / "DNA seq").mkdir(parents=True)
    (root / "CloneOne" / "DNA seq" / "fimH.fna").write_text(">fimH\n" + EGFP_START + "\n", encoding="utf-8")
    (root / "CloneOne" / "DNA seq" / "map.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"0" * 40)
    store = LibraryStore.open(root)
    try:
        assert (root / "Sequence Library/CloneOne/DNA seq/fimH.fna").is_file()
        assert (root / "Annotation Library/CloneOne/DNA seq/map.png").is_file()
        assert not (root / "CloneOne").exists()
        # Everything that was there is kept, out of the way, until it is not wanted.
        [backup] = list(root.glob(".before-library-split-*"))
        assert (backup / "CloneOne" / "DNA seq" / "fimH.fna").is_file()
        paths = {record.rel_path for record in store.index.all_items()}
        assert paths == {
            "Sequence Library/CloneOne/DNA seq/fimH.fna",
            "Annotation Library/CloneOne/DNA seq/map.png",
        }
        # Running it again moves nothing.
        assert store.split_into_libraries() == {"projects": 0, "results": 0, "backup": ""}
    finally:
        store.index.close()


def test_a_file_that_failed_to_read_is_tried_again_on_the_next_scan(library, monkeypatch):
    """A cached parse failure is a file lost from the library.

    The file does not change, so nothing prompts another try: it stays
    listed and unreadable even after the reader that rejected it is fixed.
    """

    from cloneone.desktop import library_store
    from cloneone.desktop.item_reader import ItemContent

    project = library.create_project("P")
    folder = library.create_folder(project, "Plasmids")
    (library.root / folder / "pUC19.dna").write_bytes(b"\x09\x00\x00\x00\x0eSnapGene nonsense")

    real_read = library_store.read_item
    broken = {"on": True}

    def read(path):
        if broken["on"] and str(path).endswith(".dna"):
            return ItemContent(error="CloneOne could not read this file: no.")
        return real_read(path)

    monkeypatch.setattr(library_store, "read_item", read)
    library.scan()
    record = library.index.by_path(f"{folder}/pUC19.dna")
    assert record.status == "error"

    # The reader is fixed; the file on disk is untouched.
    broken["on"] = False
    monkeypatch.setattr(
        library_store,
        "read_item",
        lambda path: ItemContent(documents=[_doc()]) if str(path).endswith(".dna") else read(path),
    )
    library.scan()
    assert library.index.by_path(f"{folder}/pUC19.dna").status == "ok"


def _doc():
    from cloneone.core.contracts import MoleculeType, SequenceDocument

    return SequenceDocument(
        name="pUC19", sequence="ACGTACGTAC", molecule_type=MoleculeType.DNA, topology="circular"
    )
