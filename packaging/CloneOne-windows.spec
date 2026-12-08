# PyInstaller spec for CloneOne for Windows (x64, one-folder build).
# Build with: python tools/build_windows_app.py   (on Windows)
# One-folder mode keeps Qt as separate, replaceable DLLs (LGPLv3).

import os
import re
import tomllib
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, collect_submodules

ROOT = Path(SPECPATH).resolve().parent
pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
root_modules = pyproject["tool"]["setuptools"]["py-modules"]
version = re.search(
    r'__version__\s*=\s*"([^"]+)"', (ROOT / "cloneone" / "__init__.py").read_text(encoding="utf-8")
).group(1)

# Every tool is a native Qt screen, so the app ships no web server and no
# browser: Streamlit, its data files and QtWebEngine stay out of the bundle.
datas = collect_data_files("cloneone")
# The licences that travel with the program: CloneOne's own, Qt's (LGPL v3,
# which is written on top of the GPL v3 text) and the MIT notice for the
# seqfold tables.
datas += [
    (str(ROOT / "licenses" / name), "licenses")
    for name in ("LGPL-3.0.txt", "GPL-3.0.txt", "MIT-seqfold.txt", "README.md")
]
datas.append((str(ROOT / "LICENSE"), "licenses"))
datas.append((str(ROOT / "THIRD_PARTY_NOTICES.md"), "licenses"))
for package in ("Bio", "sgffp", "reportlab", "pypdf", "xlsxwriter"):
    try:
        datas += collect_data_files(package)
    except Exception:  # an optional package that is not installed
        pass

hiddenimports = [*collect_submodules("cloneone"), *root_modules]

# Primer3 (GPL v2) is left out, as on the Mac: CloneOne is proprietary, and
# the tools that need it ask the person to install it (cloneone/extras.py).
# pandas is left out because nothing in the app uses it (see CloneOne.spec);
# pandas 3 would bring 111 MB of pyarrow with it.
EXCLUDED = [
    "primer3",
    "pandas",
    "pyarrow",
    "tkinter",
    "pytest",
    "pytestqt",
    "PyInstaller",
    "streamlit",
    "altair",
    "pydeck",
    "cloneone.ui",
    "admin_app",
    "PySide6.QtWebEngineCore",
    "PySide6.QtWebEngineWidgets",
    "PySide6.QtWebEngineQuick",
    "PySide6.QtWebChannel",
    "PySide6.QtQuick",
    "PySide6.QtQml",
]

a = Analysis(
    [str(ROOT / "packaging" / "cloneone_launcher.py")],
    pathex=[str(ROOT)],
    datas=datas,
    hiddenimports=hiddenimports,
    excludes=EXCLUDED,
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="CloneOne",
    console=False,
    icon=os.environ.get("CLONEONE_ICON"),
    version=os.environ.get("CLONEONE_VERSION_FILE"),
    upx=False,
)
coll = COLLECT(exe, a.binaries, a.datas, name="CloneOne", upx=False)
