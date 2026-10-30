import pytest
from Bio import SeqIO

from cloneone import desktop_bridge as bridge
from cloneone.desktop.library_store import LibraryStore

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"
PRIMERS = (
    b">EGFP_NdeI_F\nCCGCATATGGTGAGCAAGGGCGAGGAG\n>EGFP_XhoI_R\nCCGCTCGAGTTACTTGTACAGCTCGTCCATGCC\n"
)


@pytest.fixture
def setup(library):
    project = library.create_project("GFP expression in E. coli")
    inserts = library.create_folder(project, "Inserts")
    primers = library.create_folder(project, "Primers")
    insert = library.new_sequence(inserts, "EGFP CDS", EGFP)
    env = {bridge.ENV_ROOT: str(library.root)}
    return library, inserts, primers, insert, env


def _pending(env, insert, *, data=PRIMERS, file_name="primers.fasta"):
    return bridge.write_pending_result(
        data=data,
        file_name=file_name,
        mime="text/plain",
        tool_route="primer-design",
        tool_title="Design Primers",
        input_ids=[insert.item_id],
        environ=env,
    )


def test_save_creates_item_links_and_history(setup):
    library, _inserts, primers, insert, env = setup
    result = _pending(env, insert)
    record = library.save_pending_result(
        result, primers, "EGFP cloning primers", tags=["primer"], notes="Order from IDT"
    )
    assert record.rel_path == f"{primers}/EGFP cloning primers.fasta"
    assert library.path_of(record.item_id).read_bytes() == PRIMERS
    assert (record.tags, record.notes, record.created_by) == (
        ("primer",),
        "Order from IDT",
        "Design Primers",
    )
    links = library.index.links_for(record.item_id)
    assert [(link.from_id, link.to_id, link.relation) for link in links] == [
        (record.item_id, insert.item_id, "made from")
    ]
    assert library.index.history_for(record.item_id)[0].text == "Made by Design Primers"
    assert library.index.history_for(insert.item_id)[-1].text == (
        "Used by Design Primers to make EGFP cloning primers"
    )
    assert bridge.list_pending(library.root) == []


def test_save_without_links(setup):
    library, _inserts, primers, insert, env = setup
    record = library.save_pending_result(_pending(env, insert), primers, "p", link_inputs=False)
    assert library.index.links_for(record.item_id) == []


def test_save_ask_raises_on_clash(setup):
    library, _inserts, primers, insert, env = setup
    library.save_pending_result(_pending(env, insert), primers, "primers")
    second = _pending(env, insert)
    with pytest.raises(FileExistsError):
        library.save_pending_result(second, primers, "primers")
    assert second.path.exists()
    kept = library.save_pending_result(second, primers, "primers", collision="keep_both")
    assert kept.name == "primers 2"


def test_save_replace_moves_old_file_to_trash(setup):
    library, _inserts, primers, insert, env = setup
    old = library.save_pending_result(
        _pending(env, insert, data=b">old\nAAAA\n"), primers, "primers"
    )
    new = library.save_pending_result(
        _pending(env, insert), primers, "primers", collision="replace"
    )
    assert library.path_of(new.item_id).read_bytes() == PRIMERS
    assert library.index.get(old.item_id).status == "trashed"
    assert (library.root / "Trash" / "primers.fasta").read_bytes() == b">old\nAAAA\n"


def test_save_genbank_as_fasta_converts(setup, write_genbank, tmp_path):
    library, inserts, _primers, insert, env = setup
    genbank = write_genbank(tmp_path / "construct.gb", EGFP * 2, topology="circular")
    result = _pending(env, insert, data=genbank.read_bytes(), file_name="construct.gb")
    record = library.save_pending_result(result, inserts, "construct", save_as="fasta")
    assert record.rel_path.endswith("construct.fasta")
    (converted,) = SeqIO.parse(library.path_of(record.item_id), "fasta")
    assert str(converted.seq) == EGFP * 2


def test_save_rejects_illegal_name_and_keeps_pending(setup):
    library, _inserts, primers, insert, env = setup
    result = _pending(env, insert)
    with pytest.raises(ValueError):
        library.save_pending_result(result, primers, "bad/name")
    assert result.path.exists()


def test_pending_survives_restart(setup):
    library, _inserts, _primers, insert, env = setup
    result = _pending(env, insert)
    library.index.close()
    reopened = LibraryStore.open(library.root)
    try:
        assert bridge.list_pending(reopened.root) == [result]
    finally:
        reopened.index.close()
        library.index = LibraryStore.open(library.root).index


def test_pending_folder_is_not_scanned_as_items(setup):
    library, _inserts, _primers, insert, env = setup
    _pending(env, insert)
    library.scan()
    assert not any(".cloneone" in record.rel_path for record in library.index.all_items())
