# PyInstaller spec for CloneOne.app (Apple silicon, one-folder bundle).
# Build with: .venv/bin/python tools/build_macos_app.py
# One-folder mode keeps Qt as separate, replaceable libraries (LGPLv3).

import os
import re
import tomllib
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, collect_submodules, copy_metadata

ROOT = Path(SPECPATH).resolve().parent
pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
root_modules = pyproject["tool"]["setuptools"]["py-modules"]
version = re.search(
    r'__version__\s*=\s*"([^"]+)"', (ROOT / "cloneone" / "__init__.py").read_text(encoding="utf-8")
).group(1)

# Streamlit runs these two files by path, so they are bundled as plain files too.
datas = [
    (str(ROOT / "cloneone/ui/application.py"), "cloneone/ui"),
    (str(ROOT / "cloneone/ui/workbench.py"), "cloneone/ui"),
]
datas += collect_data_files("cloneone")
datas += collect_data_files("streamlit")
datas += copy_metadata("streamlit")
for package in ("Bio", "sgffp", "primer3", "reportlab", "pypdf", "xlsxwriter", "altair", "pydeck"):
    try:
        datas += collect_data_files(package)
    except Exception:  # an optional package that is not installed
        pass

hiddenimports = [
    *collect_submodules("cloneone"),
    *collect_submodules("streamlit"),
    *root_modules,
]

a = Analysis(
    [str(ROOT / "packaging" / "cloneone_launcher.py")],
    pathex=[str(ROOT)],
    datas=datas,
    hiddenimports=hiddenimports,
    excludes=["tkinter", "pytest", "pytestqt", "PyInstaller"],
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
    },
)
