"""Shared fixtures for the CloneOne for Mac tests."""

from __future__ import annotations

import gc
import os
from pathlib import Path

import pytest

# Qt widgets are tested without a visible window.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

# The desktop build is an optional extra ("pip install -e .[desktop]"). Without
# it every module in this directory failed at collection rather than skipping,
# so a contributor working on the Streamlit app saw a wall of errors that were
# not failures. collect_ignore_glob makes the whole directory skip instead.
try:  # pragma: no cover - exercised by the absence of the extra
    import PySide6  # noqa: F401
except ImportError:  # pragma: no cover
    collect_ignore_glob = ["*.py"]


@pytest.fixture(autouse=True)
def _isolated_home(tmp_path_factory, monkeypatch):
    """No desktop test may touch the owner's real home, Documents, Library or AppData.

    Windows finds the home folder through USERPROFILE, not HOME, and keeps
    settings under APPDATA, so all three point at the same empty folder.
    """
    home = tmp_path_factory.mktemp("home")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    monkeypatch.setenv("APPDATA", str(home / "AppData" / "Roaming"))
    for name in ("OneDrive", "OneDriveConsumer", "OneDriveCommercial"):
        monkeypatch.delenv(name, raising=False)


@pytest.fixture(autouse=True)
def _release_qt_objects_on_main_thread():
    """Destroy each test's Qt objects on the main thread.

    Otherwise Python's garbage collector may free them later on a Streamlit
    script thread (AppTest), and destroying Qt objects off the main thread crashes.
    """
    yield
    try:
        from PySide6.QtCore import QCoreApplication, QEvent
    except ImportError:
        return
    if QCoreApplication.instance() is not None:
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    gc.collect()


def _write_genbank(path: Path, sequence: str, *, topology: str = "linear", features=()) -> Path:
    """Write a GenBank file; features are (type, start0, end_exclusive, strand, label)."""
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    record = SeqRecord(
        Seq(sequence),
        id=path.stem[:16] or "seq",
        name=path.stem[:16] or "seq",
        description=path.stem,
    )
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = topology
    for feature_type, start, end, strand, label in features:
        record.features.append(
            SeqFeature(
                FeatureLocation(start, end, strand=strand),
                type=feature_type,
                qualifiers={"label": [label]},
            )
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, path, "genbank")
    return path


@pytest.fixture
def write_genbank():
    return _write_genbank


@pytest.fixture
def library(tmp_path):
    from cloneone.desktop.library_store import LibraryStore

    store = LibraryStore.open(tmp_path / "Lib")
    yield store
    store.index.close()
