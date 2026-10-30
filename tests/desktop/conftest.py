"""Shared fixtures for the CloneOne for Mac tests."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

# Qt widgets are tested without a visible window.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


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
