import tomllib
from pathlib import Path
from types import SimpleNamespace

import pytest

from cloneone.deployment import (
    GENOME_FILE_LIMIT_BYTES,
    INSERT_FILE_LIMIT_BYTES,
    MEBIBYTE,
    PLASMID_FILE_LIMIT_BYTES,
    SESSION_FILE_LIMIT_BYTES,
    UPLOAD_REGISTRY_KEY,
    clear_all_session_data,
    register_uploads,
    session_upload_bytes,
    validate_uploads,
)
from cloneone.legal import (
    ADMIN_EMAIL,
    CONTACT_EMAIL,
    OPERATOR_ADDRESS,
    OPERATOR_NAME,
    PRIVACY_EMAIL,
    SUPPORT_EMAIL,
)

ROOT = Path(__file__).resolve().parents[1]


def _upload(name: str, size: int) -> SimpleNamespace:
    return SimpleNamespace(name=name, size=size)


def test_exact_public_upload_limits():
    assert PLASMID_FILE_LIMIT_BYTES == MEBIBYTE
    assert INSERT_FILE_LIMIT_BYTES == MEBIBYTE
    assert GENOME_FILE_LIMIT_BYTES == 25 * MEBIBYTE
    assert SESSION_FILE_LIMIT_BYTES == 30 * MEBIBYTE


@pytest.mark.parametrize("role", ["plasmid", "insert"])
def test_one_megabyte_roles_accept_boundary_and_reject_one_extra_byte(role):
    assert validate_uploads(_upload("boundary.fa", MEBIBYTE), role=role)
    with pytest.raises(ValueError, match="limited to 1 MB"):
        validate_uploads(_upload("too-large.fa", MEBIBYTE + 1), role=role)


def test_genome_limit_and_thirty_megabyte_session_total():
    assert validate_uploads(_upload("genome.gb", 25 * MEBIBYTE), role="genome")
    with pytest.raises(ValueError, match="limited to 25 MB"):
        validate_uploads(_upload("genome.gb", 25 * MEBIBYTE + 1), role="genome")
    with pytest.raises(ValueError, match="30 MB in total"):
        validate_uploads(
            _upload("genome.gb", 25 * MEBIBYTE),
            role="genome",
            existing_session_bytes=5 * MEBIBYTE + 1,
        )


def test_upload_registry_keeps_metadata_only_and_replaces_a_widget_slot():
    state = {}
    register_uploads(state, slot="a", uploaded=_upload("one.fa", MEBIBYTE), role="insert")
    assert session_upload_bytes(state) == MEBIBYTE
    assert state[UPLOAD_REGISTRY_KEY]["a"] == [
        {"name": "one.fa", "size": MEBIBYTE, "role": "insert"}
    ]
    register_uploads(state, slot="a", uploaded=_upload("two.fa", 10), role="insert")
    assert session_upload_bytes(state) == 10
    assert "contents" not in state[UPLOAD_REGISTRY_KEY]["a"][0]


def test_clear_all_session_data_removes_sequence_values():
    state = {
        "cloneone_surface_v2137": "basic",
        "sequence": "ATGC",
        "result": "TACG",
        UPLOAD_REGISTRY_KEY: {"a": [{"name": "x", "size": 4, "role": "insert"}]},
    }
    clear_all_session_data(state, preserve_navigation=True)
    assert state["cloneone_surface_v2137"] == "basic"
    assert "sequence" not in state
    assert "result" not in state
    assert UPLOAD_REGISTRY_KEY not in state


def test_streamlit_public_hardening_configuration():
    with (ROOT / ".streamlit" / "config.toml").open("rb") as handle:
        config = tomllib.load(handle)
    assert config["server"]["maxUploadSize"] == 25
    assert config["server"]["maxMessageSize"] == 30
    assert config["server"]["disconnectedSessionTTL"] == 60
    assert config["server"]["enableXsrfProtection"] is True
    assert config["client"]["showErrorDetails"] == "none"
    assert config["browser"]["gatherUsageStats"] is False


def test_public_operator_and_prelaunch_address_guard_are_explicit():
    assert OPERATOR_NAME == "Hizbullah Khan"
    assert ADMIN_EMAIL == "admin@cloneone.de"
    assert CONTACT_EMAIL == "contact@cloneone.de"
    assert PRIVACY_EMAIL == "privacy@cloneone.de"
    assert SUPPORT_EMAIL == "support@cloneone.de"
    assert OPERATOR_ADDRESS
    for document in ("PRIVACY.md", "TERMS.md"):
        assert OPERATOR_ADDRESS in (ROOT / document).read_text(encoding="utf-8")
    showcase = (ROOT / "cloneone" / "ui" / "showcase.py").read_text(encoding="utf-8")
    assert "must be confirmed and added before" in showcase


def test_only_upload_wrapper_calls_streamlit_file_uploader():
    call_sites = []
    for path in (ROOT / "cloneone").rglob("*.py"):
        source = path.read_text(encoding="utf-8")
        if "st.file_uploader(" in source:
            call_sites.append(path.relative_to(ROOT).as_posix())
    assert call_sites == ["cloneone/ui/upload_controls.py"]
