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
root_modules = pyproject["tool"]["setuptools"]["py-modules"]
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

# The web application stays in the repository; it is simply not shipped here.
#
# Primer3 (primer3-py) is left out on purpose. It is published under the GNU
# General Public Licence version 2, which asks that software distributed with
# it be distributed under the same terms, and CloneOne is not. The tools that
# use it say what to install and where, and work the moment it is there:
# cloneone/extras.py puts the person's own extras folder on the import path.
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
