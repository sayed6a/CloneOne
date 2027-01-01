from __future__ import annotations

import platform
import shutil
import sys
from pathlib import Path

OPTIONAL_TOOLS=("minimap2","samtools","mafft","blastn","foldseek")


def executable_available(name: str) -> bool:
    return shutil.which(name) is not None


def capability_report() -> dict:
    return {
        "python": sys.version.split()[0],
        "os": platform.system(),
        "os_release": platform.release(),
        "architecture": platform.machine(),
        "optional_tools": {name: executable_available(name) for name in OPTIONAL_TOOLS},
        "cwd": str(Path.cwd()),
    }
