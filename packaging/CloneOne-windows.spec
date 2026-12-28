# PyInstaller spec for CloneOne for Windows (x64, one-folder build).
# Build with: python tools/build_windows_app.py   (on Windows)
# One-folder mode keeps Qt as separate, replaceable DLLs (LGPLv3).

import os
import re
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, collect_submodules

ROOT = Path(SPECPATH).resolve().parent
version = re.search(
    r'__version__\s*=\s*"([^"]+)"', (ROOT / "cloneone" / "__init__.py").read_text(encoding="utf-8")
).group(1)

# Every tool is a native Qt screen, so the app ships no web server and no
# browser: Streamlit, its data files and QtWebEngine stay out of the bundle.
datas = collect_data_files("cloneone")
# The licences CloneOne passes on travel with it: its own (GPL v3), Qt's
# (LGPL v3), Primer3's (GPL v2) and the MIT notice for the seqfold tables.
datas += [
    (str(ROOT / "licenses" / name), "licenses")
    for name in ("LGPL-3.0.txt", "GPL-3.0.txt", "GPL-2.0.txt", "MIT-seqfold.txt", "README.md")
]
datas.append((str(ROOT / "THIRD_PARTY_NOTICES.md"), "licenses"))
source_note = os.environ.get("CLONEONE_SOURCE_NOTE")
if source_note:
    datas.append((source_note, "licenses"))
for package in ("Bio", "sgffp", "reportlab", "pypdf", "xlsxwriter"):
    try:
        datas += collect_data_files(package)
    except Exception:  # an optional package that is not installed
        pass

# Primer3 is carried on Windows. CloneOne is GPL v3 and Primer3 GPL v2 or
# later, so the two may travel together. Its wheel holds the C and Cython
# source of libprimer3 and of the bindings beside the compiled modules;
# collecting its data files ships that source with the program, as the GPL
# asks, and the thermodynamic parameter files it reads at run time.
datas += collect_data_files("primer3", include_py_files=True)
# The 26 modules that once sat at the repository root now live in
# cloneone/legacy/, so collect_submodules("cloneone") reaches them. This list
# used to read [tool.setuptools] py-modules as well; that key went when they
# moved, and the read stayed, so every Windows build since then has died on a
# KeyError before PyInstaller got as far as a bundle.
hiddenimports = [*collect_submodules("cloneone"), *collect_submodules("primer3")]

# pandas is left out because nothing in the app uses it (see CloneOne.spec);
# pandas 3 would bring 111 MB of pyarrow with it.
EXCLUDED = [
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
