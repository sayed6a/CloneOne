from __future__ import annotations

from dataclasses import dataclass
from io import BytesIO
from pathlib import Path
import json
import re
import shutil
from datetime import datetime, timezone

PROJECT_SUBFOLDERS = (
    "goi_sequences_files",
    "vectors_sequences_files",
    "cloned_sequences_files",
    "sequenced_data_files",
)

CATEGORY_LABELS = {
    "goi_sequences_files": "GOI sequence files",
    "vectors_sequences_files": "Vector sequence files",
    "cloned_sequences_files": "Cloned sequence files",
    "sequenced_data_files": "Sequenced data files",
}

_FASTA_SUFFIXES = {".fasta", ".fa", ".fas", ".fna", ".ffn"}


@dataclass(frozen=True)
class ProjectInfo:
    name: str
    path: Path
    folders: dict[str, Path]


class LocalProjectFile(BytesIO):
    """Upload-like in-memory object for reusing CloneOne's existing parsers."""

    def __init__(self, path: Path):
        self.path = Path(path)
        super().__init__(self.path.read_bytes())
        self.name = self.path.name


def default_workspace_root() -> Path:
    return Path.home() / "CloneOne_projects"


def _clean_project_name(name: str) -> str:
    value = str(name or "").strip()
    if not value:
        raise ValueError("Enter a project name.")
    if value in {".", ".."} or re.search(r'[<>:"/\\|?*]', value):
        raise ValueError("Project names cannot contain characters reserved by Windows/macOS/Linux filesystems.")
    value = re.sub(r"[\x00-\x1f]", "", value).strip()
    if value.endswith("."):
        raise ValueError("Project names cannot end with a period.")
    if not value:
        raise ValueError("Enter a valid project name.")
    return value


def _safe_filename_stem(value: str, fallback: str = "cloneone_sequence") -> str:
    stem = Path(str(value or "")).stem.strip()
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", stem).strip("._")
    return stem or fallback


def ensure_workspace(root: str | Path | None = None) -> Path:
    path = Path(root).expanduser().resolve() if root else default_workspace_root().expanduser().resolve()
    path.mkdir(parents=True, exist_ok=True)
    return path


def project_path(root: str | Path, project_name: str) -> Path:
    root_path = ensure_workspace(root)
    name = _clean_project_name(project_name)
    return root_path / name


def project_info(root: str | Path, project_name: str, create_missing: bool = False) -> ProjectInfo:
    path = project_path(root, project_name)
    if not path.exists():
        if not create_missing:
            raise FileNotFoundError(f"Project '{project_name}' does not exist.")
        path.mkdir(parents=True, exist_ok=True)
    folders = {}
    for folder in PROJECT_SUBFOLDERS:
        fpath = path / folder
        if create_missing:
            fpath.mkdir(parents=True, exist_ok=True)
        folders[folder] = fpath
    return ProjectInfo(name=path.name, path=path, folders=folders)


def _write_metadata(info: ProjectInfo) -> None:
    meta_path = info.path / ".cloneone_project.json"
    now = datetime.now(timezone.utc).isoformat()
    existing = {}
    if meta_path.exists():
        try:
            existing = json.loads(meta_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}
    data = {
        "format": "CloneOne local project",
        "project_name": info.name,
        "created_at": existing.get("created_at", now),
        "updated_at": now,
        "fixed_subfolders": list(PROJECT_SUBFOLDERS),
    }
    meta_path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def create_project(root: str | Path, project_name: str) -> ProjectInfo:
    root_path = ensure_workspace(root)
    name = _clean_project_name(project_name)
    path = root_path / name
    if path.exists():
        raise FileExistsError(f"A project named '{name}' already exists.")
    info = project_info(root_path, name, create_missing=True)
    _write_metadata(info)
    return info


def repair_project(root: str | Path, project_name: str) -> ProjectInfo:
    info = project_info(root, project_name, create_missing=True)
    _write_metadata(info)
    return info


def list_projects(root: str | Path) -> list[ProjectInfo]:
    root_path = ensure_workspace(root)
    projects = []
    for path in sorted((p for p in root_path.iterdir() if p.is_dir()), key=lambda p: p.name.lower()):
        try:
            info = project_info(root_path, path.name, create_missing=True)
            _write_metadata(info)
            projects.append(info)
        except Exception:
            continue
    return projects


def rename_project(root: str | Path, old_name: str, new_name: str) -> ProjectInfo:
    root_path = ensure_workspace(root)
    old = project_path(root_path, old_name)
    if not old.exists():
        raise FileNotFoundError(f"Project '{old_name}' does not exist.")
    new_clean = _clean_project_name(new_name)
    new = root_path / new_clean
    if new.exists():
        raise FileExistsError(f"A project named '{new_clean}' already exists.")
    old.rename(new)
    info = project_info(root_path, new_clean, create_missing=True)
    _write_metadata(info)
    return info


def folder_path(root: str | Path, project_name: str, category: str) -> Path:
    if category not in PROJECT_SUBFOLDERS:
        raise ValueError(f"Unknown project folder: {category}")
    info = project_info(root, project_name, create_missing=True)
    return info.folders[category]


def list_files(root: str | Path, project_name: str, category: str, fasta_only: bool = False) -> list[Path]:
    folder = folder_path(root, project_name, category)
    files = [p for p in folder.iterdir() if p.is_file() and not p.name.startswith(".")]
    if fasta_only:
        files = [p for p in files if p.suffix.lower() in _FASTA_SUFFIXES]
    return sorted(files, key=lambda p: (p.name.lower(), p.stat().st_mtime), reverse=False)


def upload_like(path: str | Path) -> LocalProjectFile:
    return LocalProjectFile(Path(path))


def fasta_text(sequence: str, header: str) -> str:
    seq = "".join(str(sequence or "").split()).upper()
    if not seq or any(base not in "ACGT" for base in seq):
        raise ValueError("Only non-empty A/T/G/C DNA sequences can be saved to a CloneOne project.")
    clean_header = str(header or "CloneOne_sequence").strip().replace("\n", " ") or "CloneOne_sequence"
    lines = [seq[i:i+80] for i in range(0, len(seq), 80)]
    return f">{clean_header}\n" + "\n".join(lines) + "\n"


def proposed_fasta_path(root: str | Path, project_name: str, category: str, filename: str) -> Path:
    folder = folder_path(root, project_name, category)
    stem = _safe_filename_stem(filename)
    return folder / f"{stem}.fasta"


def copy_number_path(path: Path) -> Path:
    base = path.stem
    suffix = path.suffix or ".fasta"
    index = 1
    while True:
        candidate = path.with_name(f"{base}_{index}{suffix}")
        if not candidate.exists():
            return candidate
        index += 1


def save_fasta(
    root: str | Path,
    project_name: str,
    category: str,
    filename: str,
    sequence: str,
    header: str | None = None,
    collision: str = "error",
) -> Path:
    target = proposed_fasta_path(root, project_name, category, filename)
    if target.exists():
        if collision == "replace":
            pass
        elif collision == "copy":
            target = copy_number_path(target)
        else:
            raise FileExistsError(target.name)
    target.write_text(fasta_text(sequence, header or target.stem), encoding="utf-8")
    info = project_info(root, project_name, create_missing=True)
    _write_metadata(info)
    return target


def project_summary(root: str | Path, project_name: str) -> list[dict]:
    info = project_info(root, project_name, create_missing=True)
    rows = []
    for category in PROJECT_SUBFOLDERS:
        files = [p for p in info.folders[category].iterdir() if p.is_file() and not p.name.startswith(".")]
        rows.append({
            "Folder": category,
            "Purpose": CATEGORY_LABELS[category],
            "Files": len(files),
            "Path": str(info.folders[category]),
        })
    return rows
