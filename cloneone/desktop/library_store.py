"""The CloneOne library: ordinary folders and files, kept in step with the index."""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import uuid
from dataclasses import dataclass, replace
from datetime import datetime, timedelta
from pathlib import Path, PurePosixPath
from typing import Sequence

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from cloneone.core.contracts import MoleculeType
from cloneone.desktop import host
from cloneone.desktop.item_reader import (
    SEQUENCE_EXTENSIONS,
    TRACE_EXTENSIONS,
    ItemContent,
    item_kind,
    read_item,
    summarize,
)
from cloneone.desktop.library_index import (
    ACTIVE_STATUSES,
    INDEX_DIR,
    ItemRecord,
    LibraryIndex,
    utc_now,
)
from cloneone.desktop.names import clean_name, unique_path
from cloneone.services import sequence_io

#: The history line of a file that appeared in the library from outside CloneOne.
ADDED_OUTSIDE = f"Added in {host.FILE_MANAGER}"


@dataclass(frozen=True)
class FolderNode:
    name: str
    rel_path: str
    children: tuple[FolderNode, ...]
    item_count: int
    is_project: bool
    is_library: bool = False


@dataclass(frozen=True)
class ScanReport:
    added: int = 0
    updated: int = 0
    moved: int = 0
    missing: int = 0


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parent(rel_path: str) -> str:
    return rel_path.rsplit("/", 1)[0] if "/" in rel_path else ""


def folder_label(rel_folder: str) -> str:
    """'Sequence Library/GFP/Inserts' -> 'GFP › Inserts'.

    The library a folder is in is left out: a path is read to find a place,
    and which half of the library it is in is already plain from the kind of
    thing being looked for.
    """

    parts = [part for part in str(rel_folder or "").split("/") if part]
    if parts and parts[0] in LibraryStore.LIBRARIES:
        parts = parts[1:] or [parts[0]]
    return " › ".join(parts) if parts else "the library"


class LibraryStore:
    TRASH_DIR = "Trash"
    # The library is in two halves. A sequence — FASTA, GenBank, .dna, a
    # trace — belongs in one; what a tool drew, tabulated or reported
    # belongs in the other. Every project appears under both, so a result
    # is found under the name of the project it came from.
    SEQUENCE_LIBRARY = "Sequence Library"
    ANNOTATION_LIBRARY = "Annotation Library"
    LIBRARIES = (SEQUENCE_LIBRARY, ANNOTATION_LIBRARY)
    BACKUP_PREFIX = ".before-library-split-"

    def __init__(self, root: Path, index: LibraryIndex, read_only: bool):
        self.root = root
        self.index = index
        self.read_only = read_only

    @classmethod
    def open(cls, root: Path, *, read_only: bool = False) -> LibraryStore:
        root = Path(root).expanduser()
        if not read_only:
            (root / INDEX_DIR).mkdir(parents=True, exist_ok=True)
            (root / cls.TRASH_DIR).mkdir(exist_ok=True)
            for library in cls.LIBRARIES:
                (root / library).mkdir(exist_ok=True)
        store = cls(root, LibraryIndex(root, read_only=read_only), read_only)
        if not read_only:
            store.split_into_libraries()
        return store

    # -- the two libraries -------------------------------------------------

    @classmethod
    def library_of(cls, rel_folder: str) -> str:
        """Which library this path is in, or an empty string for neither."""

        top = str(rel_folder or "").split("/", 1)[0]
        return top if top in cls.LIBRARIES else ""

    @classmethod
    def is_library(cls, rel_folder: str) -> bool:
        return str(rel_folder or "") in cls.LIBRARIES

    @classmethod
    def other_side(cls, rel_folder: str) -> str:
        """The same project and folder, in the other library."""

        library = cls.library_of(rel_folder)
        if not library:
            return ""
        other = cls.ANNOTATION_LIBRARY if library == cls.SEQUENCE_LIBRARY else cls.SEQUENCE_LIBRARY
        return other + str(rel_folder)[len(library) :]

    @classmethod
    def library_for_file(cls, file_name: str) -> str:
        """Where a file of this kind belongs, by what it holds."""

        suffix = Path(str(file_name)).suffix.lower()
        if suffix in SEQUENCE_EXTENSIONS or suffix in TRACE_EXTENSIONS:
            return cls.SEQUENCE_LIBRARY
        return cls.ANNOTATION_LIBRARY

    def folder_for_file(self, rel_folder: str, file_name: str) -> str:
        """The folder this file belongs in: the one given, or its twin.

        A map saved into a folder of sequences lands in the same project on
        the annotation side, in a folder of the same name, made if needed.
        """

        library = self.library_of(rel_folder)
        wanted = self.library_for_file(file_name)
        if not library or library == wanted:
            return rel_folder
        target = self.other_side(rel_folder)
        (self.root / target).mkdir(parents=True, exist_ok=True)
        return target

    def _loose_projects(self) -> list[Path]:
        """Project folders still sitting at the top, from before the split."""

        skip = {*self.LIBRARIES, self.TRASH_DIR, INDEX_DIR}
        return sorted(
            path
            for path in self.root.iterdir()
            if path.is_dir()
            and not path.is_symlink()
            and path.name not in skip
            and not path.name.startswith(".")
        )

    def split_into_libraries(self, *, today: str = "") -> dict:
        """Move a library made before the split into its two halves.

        Projects go under the Sequence Library; a file that is not a
        sequence goes to the same project and folder under the Annotation
        Library. A copy of everything is kept in a hidden folder first, and
        the scan that follows matches files by their content, so every item
        keeps its identity, its stars and its history.
        """

        self._writable()
        loose = self._loose_projects()
        if not loose:
            return {"projects": 0, "results": 0, "backup": ""}
        stamp = today or datetime.now().astimezone().strftime("%Y-%m-%d")
        backup = unique_path(self.root / f"{self.BACKUP_PREFIX}{stamp}")
        backup.mkdir(parents=True)
        for project in loose:
            shutil.copytree(project, backup / project.name)
        sequences = self.root / self.SEQUENCE_LIBRARY
        annotations = self.root / self.ANNOTATION_LIBRARY
        sequences.mkdir(exist_ok=True)
        annotations.mkdir(exist_ok=True)
        results = 0
        for project in loose:
            moved_project = unique_path(sequences / project.name)
            shutil.move(str(project), str(moved_project))
            results += self.sort_project_files(self._rel(moved_project))
        self.scan()
        return {
            "projects": len(loose),
            "results": results,
            "backup": self._rel(backup),
        }

    def sort_project_files(self, rel_project: str) -> int:
        """Move what is not a sequence to the same place on the other side.

        Returns how many files were moved. The project's twin is made if it
        is not there yet, so the two sides stay in step.
        """

        self._writable()
        project = self.root / rel_project
        twin = self.root / self.other_side(rel_project)
        twin.mkdir(parents=True, exist_ok=True)
        moved = 0
        for path in sorted(project.rglob("*")):
            if not path.is_file() or path.name.startswith("."):
                continue
            if self.library_for_file(path.name) == self.library_of(rel_project):
                continue
            target_folder = twin / path.relative_to(project).parent
            target_folder.mkdir(parents=True, exist_ok=True)
            shutil.move(str(path), str(unique_path(target_folder / path.name)))
            moved += 1
        return moved

    def is_project(self, rel_folder: str) -> bool:
        """A folder directly inside a library is a project."""

        parts = str(rel_folder or "").split("/")
        return len(parts) == 2 and parts[0] in self.LIBRARIES

    # -- paths -------------------------------------------------------------

    def _writable(self) -> None:
        if self.read_only:
            raise PermissionError("This library is open read-only.")

    def _rel(self, path: Path) -> str:
        return Path(path).relative_to(self.root).as_posix()

    def _folder(self, rel_folder: str) -> Path:
        folder = (self.root / rel_folder) if rel_folder else self.root
        resolved = folder.resolve()
        root = self.root.resolve()
        if resolved != root and root not in resolved.parents:
            raise PermissionError("That folder is outside the CloneOne library.")
        top = rel_folder.split("/", 1)[0]
        if top == self.TRASH_DIR or top.startswith("."):
            raise ValueError("Choose a project folder, not Trash or a hidden folder.")
        if not folder.is_dir():
            raise FileNotFoundError(f"The folder {folder_label(rel_folder)} no longer exists.")
        return folder

    def item_path(self, rel_path: str) -> Path:
        """Join an indexed path to the root, refusing anything outside the library.

        The index is a file on disk. It can be edited in a SQLite browser,
        corrupted, or carried in a library folder shared between machines, so a
        record's path is input, not something CloneOne wrote and can trust. A
        record holding ``..`` segments or an absolute path would otherwise reach
        a file the library does not own: ``root / "/etc/passwd"`` is
        ``/etc/passwd``, and ``Trash/../../x`` escaped the Trash check in
        ``empty_trash`` because only the first segment was examined.

        Containment is judged on the path itself and on the folder holding it,
        not on the final name. A library may legitimately hold a symbolic link
        to a file kept elsewhere -- ``scan`` indexes one, because it tests
        ``is_file()`` -- and opening that item keeps working. Walking *into* a
        linked folder is a different matter and cannot arise: ``os.walk`` does
        not follow directory links, so no indexed item sits behind one.
        """
        if not rel_path:
            raise PermissionError("That library item has no path.")
        candidate = PurePosixPath(rel_path)
        if candidate.is_absolute() or Path(rel_path).is_absolute():
            raise PermissionError("That library item is outside the CloneOne library.")
        if any(part in ("..", "") for part in candidate.parts):
            raise PermissionError("That library item is outside the CloneOne library.")
        path = self.root / rel_path
        root = self.root.resolve()
        holder = path.parent.resolve()
        if holder != root and root not in holder.parents:
            raise PermissionError("That library item is outside the CloneOne library.")
        return path

    def path_of(self, item_id: str) -> Path:
        record = self._get(item_id)
        return self.item_path(record.rel_path)

    def _get(self, item_id: str) -> ItemRecord:
        record = self.index.get(item_id)
        if record is None:
            raise KeyError(f"Unknown library item: {item_id}")
        return record

    # -- records -----------------------------------------------------------

    def _build_record(
        self,
        path: Path,
        *,
        item_id: str,
        created_by: str,
        base: ItemRecord | None = None,
        sha256: str | None = None,
    ) -> ItemRecord:
        content = read_item(path)
        summary = summarize(path, content)
        stat = path.stat()
        status = "too_large" if content.too_large else ("error" if content.error else "ok")
        values = dict(
            item_id=item_id,
            rel_path=self._rel(path),
            name=path.stem,
            kind=item_kind(path),
            size=stat.st_size,
            mtime=stat.st_mtime,
            sha256=sha256 or _sha256(path),
            type_label=summary.type_label,
            length=summary.length,
            unit=summary.unit,
            topology=summary.topology,
            description=summary.description,
            search_text=summary.search_text,
            status=status,
            error=content.error,
            original_rel_path="",
        )
        if base is not None:
            return replace(base, **values)
        return ItemRecord(created_at=utc_now(), created_by=created_by, **values)

    def _save(self, record: ItemRecord) -> None:
        """Write a record at its path.

        CloneOne only writes files to free paths, so another record still holding
        this path lost its file in Finder: it becomes missing (or, in Trash, goes).
        """
        holder = self.index.by_path(record.rel_path)
        if holder is not None and holder.item_id != record.item_id:
            if holder.status == "trashed":
                self.index.delete(holder.item_id)
            else:
                self.index.upsert_item(replace(holder, status="missing"))
        self.index.upsert_item(record)

    def _add(self, path: Path, *, created_by: str, history: str) -> ItemRecord:
        record = self._build_record(path, item_id=uuid.uuid4().hex, created_by=created_by)
        self._save(record)
        self.index.add_history(record.item_id, history)
        return record

    # -- folders -----------------------------------------------------------

    def create_project(self, name: str) -> str:
        """Make a project. It appears in both libraries, under one name."""

        created = self._create_directory(self.SEQUENCE_LIBRARY, name, "project")
        (self.root / self.other_side(created)).mkdir(parents=True, exist_ok=True)
        return created

    def create_folder(self, parent_rel: str, name: str) -> str:
        created = self._create_directory(parent_rel, name, "folder")
        if self.is_project(created):
            (self.root / self.other_side(created)).mkdir(parents=True, exist_ok=True)
        return created

    def _create_directory(self, parent_rel: str, name: str, noun: str) -> str:
        self._writable()
        clean = clean_name(name)
        if not parent_rel:
            raise ValueError("Choose a library: a project belongs in one of the two.")
        if clean == self.TRASH_DIR:
            raise ValueError("Trash is reserved for deleted items.")
        target = self._folder(parent_rel) / clean
        if target.exists():
            raise FileExistsError(f"A {noun} named {clean} already exists here.")
        target.mkdir()
        return self._rel(target)

    # -- what can be done to a folder --------------------------------------

    def rename_folder(self, rel_folder: str, new_name: str) -> str:
        """Rename a project or folder, keeping everything inside it."""

        self._writable()
        self._not_a_library(rel_folder, "renamed")
        folder = self._folder(rel_folder)
        clean = clean_name(new_name)
        if clean == folder.name:
            return rel_folder
        target = folder.parent / clean
        # This disk does not tell "Inserts" from "inserts", so a change of
        # case finds the folder itself where it looks for another one. It is
        # renamed in two steps, through a name nothing else can hold.
        same_folder = target.exists() and target.samefile(folder)
        if target.exists() and not same_folder:
            raise FileExistsError(f"A folder named {clean} already exists here.")
        if same_folder:
            interim = unique_path(folder.parent / f".{clean}.renaming")
            folder.rename(interim)
            interim.rename(target)
        else:
            folder.rename(target)
        if self.is_project(rel_folder):
            # The project is one project, whichever side it is renamed from.
            twin = self.root / self.other_side(rel_folder)
            if twin.is_dir():
                twin.rename(twin.parent / clean)
        # The scanner matches the files by their content, so every item keeps
        # its identity, its links and its history at the new path.
        self.scan()
        return self._rel(target)

    def _not_a_library(self, rel_folder: str, verb: str) -> None:
        if self.is_library(rel_folder):
            raise ValueError(f"The {rel_folder} is part of CloneOne and cannot be {verb}.")

    def duplicate_folder(self, rel_folder: str) -> str:
        """Copy a folder and everything in it, beside the original."""

        self._writable()
        self._not_a_library(rel_folder, "duplicated")
        folder = self._folder(rel_folder)
        target = unique_path(folder.parent / f"{folder.name} copy")
        shutil.copytree(folder, target)
        self.scan()
        return self._rel(target)

    def items_under(self, rel_folder: str) -> list[ItemRecord]:
        """Every item in this folder and in the folders inside it."""

        prefix = f"{rel_folder}/" if rel_folder else ""
        return [
            record
            for record in self.index.all_items()
            if record.status == "ok" and record.rel_path.startswith(prefix)
        ]

    def trash_folder(self, rel_folder: str) -> int:
        """Move a folder's items to Trash, then take the empty folders away.

        Each item is trashed in its own right, so each remembers the folder it
        came from and Put back returns it there — the folder is made again if
        it has to be. Returns how many items were moved.
        """

        self._writable()
        self._not_a_library(rel_folder, "moved to Trash")
        # A project is one project: trashing it on one side trashes what it
        # holds on the other, or its results would outlive it.
        sides = [rel_folder]
        if self.is_project(rel_folder) and (self.root / self.other_side(rel_folder)).is_dir():
            sides.append(self.other_side(rel_folder))
        moved = 0
        for side in sides:
            folder = self._folder(side)
            items = self.items_under(side)
            self.trash_items([record.item_id for record in items])
            moved += len(items)
            for path in sorted(folder.rglob("*"), key=lambda p: len(p.parts), reverse=True):
                if path.is_dir() and not any(path.iterdir()):
                    path.rmdir()
            if not any(folder.iterdir()):
                folder.rmdir()
        self.scan()
        return moved

    def folder_tree(self) -> FolderNode:
        def node(folder: Path, depth: int) -> FolderNode:
            rel = "" if folder == self.root else self._rel(folder)
            children = []
            try:
                entries = sorted(folder.iterdir(), key=lambda p: p.name.casefold())
            except OSError:
                entries = []  # a folder CloneOne may not open is shown without subfolders
            for child in entries:
                if not child.is_dir() or child.is_symlink() or child.name.startswith("."):
                    continue
                if depth == 0 and child.name == self.TRASH_DIR:
                    continue
                children.append(node(child, depth + 1))
            if depth == 0:
                # The two libraries stay in the order they are named in, with
                # whatever else the folder holds after them.
                order = {name: index for index, name in enumerate(self.LIBRARIES)}
                children.sort(key=lambda child: order.get(child.name, len(order)))
            return FolderNode(
                name=folder.name,
                rel_path=rel,
                children=tuple(children),
                item_count=len(self.index.in_folder(rel)),
                is_project=depth == 2,
                is_library=depth == 1 and folder.name in self.LIBRARIES,
            )

        return node(self.root, 0)

    def items_in(self, rel_folder: str) -> list[ItemRecord]:
        return self.index.in_folder(rel_folder)

    # -- adding items ------------------------------------------------------

    def import_files(self, paths: Sequence[Path], dest_rel: str) -> list[ItemRecord]:
        """Copy files into a folder. The originals are never moved or changed."""
        self._writable()
        self._folder(dest_rel)
        records = []
        for source in paths:
            source = Path(source)
            if not source.is_file():
                raise FileNotFoundError(f"{source.name} is not a file.")
            # A sequence goes to the sequence side whichever folder was
            # chosen, and everything else to the annotation side.
            folder = self._folder(self.folder_for_file(dest_rel, source.name))
            target = unique_path(folder / source.name.lstrip("."))
            shutil.copy2(source, target)
            records.append(
                self._add(target, created_by="Imported", history=f"Imported from {source.name}")
            )
        return records

    def new_sequence(
        self, dest_rel: str, name: str, text: str, *, topology: str = "linear"
    ) -> ItemRecord:
        """Save pasted sequence text: DNA and RNA as GenBank, protein as FASTA."""
        self._writable()
        clean = clean_name(name)
        folder = self._folder(self.folder_for_file(dest_rel, f"{clean}.gb"))
        documents = sequence_io.parse_pasted_sequences(text, name=clean)
        if not documents:
            raise ValueError("CloneOne found no sequence in the pasted text.")
        if documents[0].molecule_type is MoleculeType.PROTEIN:
            target = unique_path(folder / f"{clean}.fasta")
            lines = []
            for document in documents:
                lines.append(f">{document.name}")
                sequence = document.sequence
                lines.extend(sequence[i : i + 60] for i in range(0, len(sequence), 60))
            target.write_text("\n".join(lines) + "\n", encoding="utf-8")
        else:
            target = unique_path(folder / f"{clean}.gb")
            records = []
            for document in documents:
                locus = re.sub(r"[^A-Za-z0-9_]", "_", document.name)[:16] or "sequence"
                record = SeqRecord(
                    Seq(document.sequence), id=locus, name=locus, description=document.name
                )
                record.annotations = {
                    "molecule_type": "RNA" if document.molecule_type is MoleculeType.RNA else "DNA",
                    "topology": "circular" if topology == "circular" else "linear",
                }
                records.append(record)
            SeqIO.write(records, target, "genbank")
        return self._add(target, created_by="New sequence", history="Created as a new sequence")

    # -- changing items ----------------------------------------------------

    def rename_item(self, item_id: str, new_name: str) -> ItemRecord:
        self._writable()
        record = self._get(item_id)
        clean = clean_name(new_name)
        path = self.item_path(record.rel_path)
        target = path.with_name(clean + path.suffix)
        if target == path:
            return record
        if target.exists():
            raise FileExistsError(f"An item named {clean} already exists in this folder.")
        path.rename(target)
        updated = replace(
            record, rel_path=self._rel(target), name=target.stem, mtime=target.stat().st_mtime
        )
        self._save(updated)
        self.index.add_history(item_id, f"Renamed from {record.name}")
        return updated

    def move_items(self, item_ids: Sequence[str], dest_rel: str) -> list[ItemRecord]:
        self._writable()
        folder = self._folder(dest_rel)
        moved = []
        for item_id in item_ids:
            record = self._get(item_id)
            source = self.item_path(record.rel_path)
            if source.parent == folder:
                moved.append(record)
                continue
            target = unique_path(folder / source.name)
            shutil.move(source, target)
            updated = replace(record, rel_path=self._rel(target), name=target.stem)
            self._save(updated)
            self.index.add_history(item_id, f"Moved from {folder_label(_parent(record.rel_path))}")
            moved.append(updated)
        return moved

    def duplicate_item(self, item_id: str) -> ItemRecord:
        self._writable()
        record = self._get(item_id)
        source = self.item_path(record.rel_path)
        target = unique_path(source)
        shutil.copy2(source, target)
        return self._add(target, created_by="Duplicated", history=f"Duplicated from {record.name}")

    # -- tool results ------------------------------------------------------

    GENBANK_SUFFIXES = (".gb", ".gbk", ".genbank")

    def save_pending_result(
        self,
        result,
        dest_rel: str,
        name: str,
        *,
        collision: str = "ask",
        tags: Sequence[str] = (),
        notes: str = "",
        link_inputs: bool = True,
        save_as: str | None = None,
    ) -> ItemRecord:
        """Store a tool's pending result in a folder, linked to the items it was made from.

        ``collision`` is "ask" (raise FileExistsError), "keep_both" ("name 2") or
        "replace" (the old file goes to Trash first). ``save_as="fasta"`` converts a
        GenBank result to FASTA.
        """
        self._writable()
        clean = clean_name(name)
        source = result.path
        suffix = source.suffix.lower()
        convert = save_as == "fasta" and suffix in self.GENBANK_SUFFIXES
        file_name = f"{clean}{'.fasta' if convert else source.suffix}"
        # The kind of file decides the library, whatever folder was chosen.
        dest_rel = self.folder_for_file(dest_rel, file_name)
        folder = self._folder(dest_rel)
        target = folder / file_name
        if target.exists():
            if collision == "keep_both":
                target = unique_path(target)
            elif collision == "replace":
                existing = self.index.by_path(self._rel(target))
                if existing is None:
                    # Not indexed yet: list it first, so Trash shows what Empty Trash deletes.
                    existing = self._add(target, created_by=ADDED_OUTSIDE, history=ADDED_OUTSIDE)
                self.trash_items([existing.item_id])
            else:
                raise FileExistsError(
                    f"An item named {clean} already exists in {folder_label(dest_rel)}."
                )
        if convert:
            records = list(SeqIO.parse(source, "genbank"))
            SeqIO.write(records, target, "fasta")
        else:
            shutil.copy2(source, target)
        record = self._add(
            target, created_by=result.tool_title, history=f"Made by {result.tool_title}"
        )
        if tags:
            self.index.set_tags(record.item_id, tags)
        if notes:
            self.index.set_notes(record.item_id, notes)
        if link_inputs:
            for input_id in result.input_ids:
                if self.index.get(input_id) is None:
                    continue
                self.index.add_link(record.item_id, input_id, "made from")
                self.index.add_history(
                    input_id, f"Used by {result.tool_title} to make {record.name}"
                )
        shutil.rmtree(result.directory, ignore_errors=True)
        return self.index.get(record.item_id)

    # -- trash -------------------------------------------------------------

    def trash_items(self, item_ids: Sequence[str]) -> None:
        self._writable()
        trash = self.root / self.TRASH_DIR
        trash.mkdir(exist_ok=True)
        for item_id in item_ids:
            record = self._get(item_id)
            if record.status == "trashed":
                continue
            source = self.item_path(record.rel_path)
            target = unique_path(trash / source.name)
            shutil.move(source, target)
            self._save(
                replace(
                    record,
                    rel_path=self._rel(target),
                    status="trashed",
                    original_rel_path=record.rel_path,
                )
            )
            self.index.add_history(item_id, "Moved to Trash")

    def put_back(self, item_ids: Sequence[str]) -> list[ItemRecord]:
        self._writable()
        restored = []
        for item_id in item_ids:
            record = self._get(item_id)
            if record.status != "trashed":
                continue
            source = self.item_path(record.rel_path)
            original = self.item_path(record.original_rel_path)
            original.parent.mkdir(parents=True, exist_ok=True)
            target = unique_path(original)
            shutil.move(source, target)
            updated = self._build_record(
                target,
                item_id=item_id,
                created_by=record.created_by,
                base=record,
                sha256=record.sha256,
            )
            self._save(updated)
            self.index.add_history(
                item_id, f"Put back to {folder_label(_parent(updated.rel_path))}"
            )
            restored.append(updated)
        return restored

    def trashed(self) -> list[ItemRecord]:
        return [record for record in self.index.all_items() if record.status == "trashed"]

    def empty_trash(self) -> int:
        """Delete the items listed in Trash permanently. Returns how many were deleted.

        Only those items: anything else in the Trash folder (put there in Finder, or
        there before the folder became a library) was never shown, so it stays.
        """
        self._writable()
        records = self.trashed()
        for record in records:
            path = self.item_path(record.rel_path)
            if record.rel_path.split("/", 1)[0] == self.TRASH_DIR:
                if path.is_dir() and not path.is_symlink():
                    shutil.rmtree(path)
                else:
                    path.unlink(missing_ok=True)
            self.index.delete(record.item_id)
        return len(records)

    # -- finding items -----------------------------------------------------

    def recent(self, now: datetime | None = None) -> list[ItemRecord]:
        now = now or datetime.now().astimezone()
        return self.index.recent((now - timedelta(days=7)).isoformat())

    def starred(self) -> list[ItemRecord]:
        return self.index.starred()

    def search(self, text: str) -> list[ItemRecord]:
        return self.index.search(text)

    # -- following Finder --------------------------------------------------

    def _current_files(self) -> dict[str, Path]:
        files = {}
        for directory, dirnames, filenames in os.walk(self.root):
            rel_dir = Path(directory).relative_to(self.root).as_posix()
            rel_dir = "" if rel_dir == "." else rel_dir
            dirnames[:] = sorted(
                name
                for name in dirnames
                if not name.startswith(".") and not (rel_dir == "" and name == self.TRASH_DIR)
            )
            for filename in filenames:
                path = Path(directory) / filename
                # Broken links and other non-files have nothing to read.
                if filename.startswith(".") or not path.is_file():
                    continue
                rel = f"{rel_dir}/{filename}" if rel_dir else filename
                files[rel] = path
        return files

    def scan(self, now: str | None = None) -> ScanReport:
        """Bring the index in line with the files on disk."""
        self._writable()
        if not self.root.is_dir():
            # An unplugged drive must not turn every item into a missing one.
            raise FileNotFoundError(
                f"The library folder {self.root} is not available. Is its drive connected?"
            )
        current = self._current_files()
        # Missing items hold no path: a file that appears where one was is matched
        # by its content below, like a file moved back from elsewhere.
        existing = {
            record.rel_path: record
            for record in self.index.all_items()
            if record.status != "missing"
        }
        counts = {"added": 0, "updated": 0, "moved": 0}
        moved_ids: set[str] = set()
        for rel, path in sorted(current.items()):
            record = existing.get(rel)
            try:
                outcome = self._scan_file(rel, path, record, current, moved_ids, now)
            except FileNotFoundError:
                continue  # it went away during the scan; the next scan catches up
            except OSError as exc:
                outcome = self._list_unreadable(path, record, exc, now)
            if outcome:
                counts[outcome] += 1
        missing = 0
        for rel, record in existing.items():
            if rel in current or record.item_id in moved_ids:
                continue
            if record.status == "trashed":
                if not (self.root / rel).exists():
                    self.index.delete(record.item_id)
            elif record.status in ACTIVE_STATUSES:
                self.index.upsert_item(replace(record, status="missing"))
                missing += 1
        return ScanReport(missing=missing, **counts)

    def _scan_file(
        self,
        rel: str,
        path: Path,
        record: ItemRecord | None,
        current: dict[str, Path],
        moved_ids: set[str],
        now: str | None,
    ) -> str | None:
        """Index one file found on disk; returns "added", "updated", "moved" or None."""
        stat = path.stat()
        # A record without a checksum belongs to a file that could not be read; try again.
        # So does one whose last read failed. The file will not change to prompt
        # another try, and the reader may read it now where it could not before:
        # a parser gained a format, or an extra CloneOne does not carry was
        # installed. A failure that is cached for good is a file lost from the
        # library — it is listed, but no tool is ever offered it.
        if (
            record is not None
            and record.sha256
            and record.status != "error"
            and record.size == stat.st_size
            and record.mtime == stat.st_mtime
        ):
            return None
        sha256 = _sha256(path)
        if record is not None:
            self._save(
                self._build_record(
                    path,
                    item_id=record.item_id,
                    created_by=record.created_by,
                    base=record,
                    sha256=sha256,
                )
            )
            return "updated"
        candidates = [
            other
            for other in self.index.by_hash(sha256)
            if (other.status == "missing" or other.rel_path not in current)
            and other.status != "trashed"
            and other.item_id not in moved_ids
        ]
        if candidates:
            previous = candidates[0]
            self._save(
                self._build_record(
                    path,
                    item_id=previous.item_id,
                    created_by=previous.created_by,
                    base=previous,
                    sha256=sha256,
                )
            )
            if previous.rel_path == rel:
                self.index.add_history(previous.item_id, f"Found again in {host.FILE_MANAGER}", now)
            elif _parent(previous.rel_path) == _parent(rel):
                self.index.add_history(previous.item_id, f"Renamed from {previous.name}", now)
            else:
                self.index.add_history(
                    previous.item_id,
                    f"Moved from {folder_label(_parent(previous.rel_path))}",
                    now,
                )
            moved_ids.add(previous.item_id)
            return "moved"
        record = self._build_record(
            path, item_id=uuid.uuid4().hex, created_by=ADDED_OUTSIDE, sha256=sha256
        )
        self._save(record)
        self.index.add_history(record.item_id, ADDED_OUTSIDE, now)
        return "added"

    def _list_unreadable(
        self, path: Path, record: ItemRecord | None, exc: OSError, now: str | None
    ) -> str:
        """A file CloneOne cannot read is still listed, with the reason."""
        if isinstance(exc, PermissionError):
            reason = "CloneOne is not allowed to read this file. " + (
                "Check its permissions in File Explorer (right-click › Properties › Security)."
                if host.IS_WINDOWS
                else "Check its permissions in Finder (File › Get Info)."
            )
        else:
            reason = f"CloneOne could not read this file: {exc.strerror or exc}."
        try:
            stat = path.stat()
            size, mtime = stat.st_size, stat.st_mtime
        except OSError:
            size, mtime = 0, 0.0
        summary = summarize(path, ItemContent(error=reason))
        values = {
            "rel_path": self._rel(path),
            "name": path.stem,
            "kind": item_kind(path),
            "size": size,
            "mtime": mtime,
            "sha256": "",
            "type_label": summary.type_label,
            "length": None,
            "unit": "",
            "topology": "",
            "description": reason,
            "search_text": "",
            "status": "error",
            "error": reason,
            "original_rel_path": "",
        }
        if record is not None:
            self._save(replace(record, **values))
            return "updated"
        record = ItemRecord(
            item_id=uuid.uuid4().hex, created_at=utc_now(), created_by=ADDED_OUTSIDE, **values
        )
        self._save(record)
        self.index.add_history(record.item_id, ADDED_OUTSIDE, now)
        return "added"
