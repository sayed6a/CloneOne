from __future__ import annotations

import json
import zipfile
from pathlib import Path


def save_project_bundle(project: dict, output: str | Path) -> Path:
    output=Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(output,"w",zipfile.ZIP_DEFLATED) as z:
        z.writestr("project.json",json.dumps(project,indent=2,ensure_ascii=False))
    return output


def load_project_bundle(path: str | Path) -> dict:
    with zipfile.ZipFile(Path(path),"r") as z:
        return json.loads(z.read("project.json").decode("utf-8"))
