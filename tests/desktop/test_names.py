import pytest

from cloneone.desktop.names import MAX_NAME_LENGTH, clean_name, unique_path


def test_clean_name_accepts_long_project_names():
    assert clean_name("  GFP expression in E. coli ") == "GFP expression in E. coli"


def test_clean_name_allows_exactly_the_limit():
    assert MAX_NAME_LENGTH == 100
    assert clean_name("x" * 100) == "x" * 100


@pytest.mark.parametrize(
    "bad", ["", "   ", "a/b", "x" * 101, ".hidden", "ends.", "tab\tname", "q?"]
)
def test_clean_name_rejects(bad):
    with pytest.raises(ValueError):
        clean_name(bad)


def test_unique_path_returns_free_path_unchanged(tmp_path):
    assert unique_path(tmp_path / "pUC19.gb") == tmp_path / "pUC19.gb"


def test_unique_path_numbers_from_two(tmp_path):
    (tmp_path / "pUC19.gb").write_text("x", encoding="utf-8")
    (tmp_path / "pUC19 2.gb").write_text("x", encoding="utf-8")
    assert unique_path(tmp_path / "pUC19.gb") == tmp_path / "pUC19 3.gb"


def test_unique_path_for_folders(tmp_path):
    (tmp_path / "Vectors").mkdir()
    assert unique_path(tmp_path / "Vectors") == tmp_path / "Vectors 2"
