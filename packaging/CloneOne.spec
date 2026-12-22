# PyInstaller spec for CloneOne.app (Apple silicon, one-folder bundle).
# Build with: .venv/bin/python tools/build_macos_app.py
# One-folder mode keeps Qt as separate, replaceable libraries (LGPLv3).

import os
import re
import tomllib
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, collect_submodules

ROOT = Path(SPECPATH).resolve().parent
pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
version = re.search(
    r'__version__\s*=\s*"([^"]+)"', (ROOT / "cloneone" / "__init__.py").read_text(encoding="utf-8")
).group(1)

# Every tool is a native Qt screen, so the app ships no web server and no
# browser: Streamlit, its data files and QtWebEngine stay out of the bundle.
datas = collect_data_files("cloneone")
# Qt is used under the LGPL v3, which asks that the licence text travel with
# the program. The PySide6 wheels ship no copy, so CloneOne carries one.
datas += [
    (str(ROOT / "licenses" / name), "licenses")
    for name in ("LGPL-3.0.txt", "GPL-3.0.txt", "GPL-2.0.txt", "MIT-seqfold.txt", "README.md")
]
datas.append((str(ROOT / "THIRD_PARTY_NOTICES.md"), "licenses"))
# Where the source of this exact build is, as the GPL asks a binary to say.
# tools/build_macos_app.py writes it and points this at it.
source_note = os.environ.get("CLONEONE_SOURCE_NOTE")
if source_note:
    datas.append((source_note, "licenses"))
for package in ("Bio", "sgffp", "reportlab", "pypdf", "xlsxwriter"):
    try:
        datas += collect_data_files(package)
    except Exception:  # an optional package that is not installed
        pass

# Primer3 (primer3-py) is carried, as it is on Windows. It was left out for
# years because CloneOne was not GPL-licensed and could not carry Primer3's
# GPL v2 code; that reason ended when CloneOne became GPL-3.0-or-later.
# Primer3 and its bindings grant version 2 "or (at your option) any later
# version" in their own source headers -- not in the LICENSE file, whose
# or-later sentence belongs to the GPL v2 appendix template -- so the two may
# travel together under GPL v3. THIRD_PARTY_NOTICES.md quotes that grant and
# names the files it was read from, and tests/test_third_party_licences.py
# checks it against the installed package.
#
# Collecting its data files with include_py_files ships the C and Cython
# source of libprimer3 and of the bindings beside the compiled modules, which
# is what the GPL asks a binary to carry, along with the thermodynamic
# parameter files it reads at run time.
#
# cloneone/extras.py still puts the person's own extras folder at the FRONT of
# the import path, so a newer Primer3 they install themselves still wins over
# the bundled one.
datas += collect_data_files("primer3", include_py_files=True)
# `collect_submodules("cloneone")` now covers the legacy modules too: they moved
# into `cloneone/legacy/`, so there is no separate list of root modules to add.
hiddenimports = [*collect_submodules("cloneone"), *collect_submodules("primer3")]

# The web application stays in the repository; it is simply not shipped here.
#
# pandas is left out because nothing in the app uses it. The web pages do, and
# it stays a dependency of the project for them, but the two export functions
# that once reached for it write their CSV and their workbook with the standard
# library and xlsxwriter instead. It matters because pandas 3 requires pyarrow,
# and pyarrow is 111 MB of Arrow, Parquet, Flight, Gandiva, Substrait and three
# cloud filesystems, none of which a sequence tool has any use for. Dropping
# both takes the app from 280 MB to the size it ought to be. Nothing bundled
# may import pandas again without bringing all of that back, which
# tests/desktop/test_build_script.py checks.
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
    target_arch="arm64",
    codesign_identity=None,
    argv_emulation=False,
)
coll = COLLECT(exe, a.binaries, a.datas, name="CloneOne")
app = BUNDLE(
    coll,
    name="CloneOne.app",
    icon=os.environ.get("CLONEONE_ICON"),
    bundle_identifier="org.cloneone.desktop",
    info_plist={
        "CFBundleName": "CloneOne",
        "CFBundleDisplayName": "CloneOne",
        "CFBundleShortVersionString": version,
        "CFBundleVersion": version,
        "NSHighResolutionCapable": True,
        "LSMinimumSystemVersion": "13.0",
        # A trial key file opens in CloneOne when it is double-clicked.
        "UTExportedTypeDeclarations": [
            {
                "UTTypeIdentifier": "org.cloneone.trial-key",
                "UTTypeDescription": "CloneOne Trial Key",
                "UTTypeConformsTo": ["public.plain-text"],
                "UTTypeTagSpecification": {"public.filename-extension": ["cloneonekey"]},
            }
        ],
        "CFBundleDocumentTypes": [
            {
                "CFBundleTypeName": "CloneOne Trial Key",
                "CFBundleTypeRole": "Viewer",
                "LSHandlerRank": "Owner",
                "LSItemContentTypes": ["org.cloneone.trial-key"],
            }
        ],
    },
)
