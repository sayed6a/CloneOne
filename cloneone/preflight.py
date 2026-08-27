from __future__ import annotations

import importlib.util
import json
import platform
import subprocess
import sys
from pathlib import Path

SUPPORTED_MIN = (3, 11)
SUPPORTED_MAX_EXCLUSIVE = (3, 14)
RECOMMENDED = (3, 12)

PACKAGE_SMOKE_TESTS = {
    "streamlit": ("streamlit", "import streamlit as st; print(st.__version__)"),
    "authlib": ("authlib", "import authlib; print(authlib.__version__)"),
    "numpy": ("numpy", "import numpy as np; a=np.array([1,2,3]); assert int(a.sum())==6; print(np.__version__)"),
    "pandas": ("pandas", "import pandas as pd; df=pd.DataFrame({'x':[1,2]}); assert int(df['x'].sum())==3; print(pd.__version__)"),
    "biopython": ("Bio", "import Bio; from Bio.Seq import Seq; assert str(Seq('ATG').translate())=='M'; print(Bio.__version__)"),
    "primer3-py": ("primer3", "import primer3; print(getattr(primer3,'__version__','installed'))"),
    "reportlab": ("reportlab", "import reportlab; from reportlab.lib import colors; assert hasattr(colors,'black'); print(reportlab.Version)"),
    "xlsxwriter": ("xlsxwriter", "import xlsxwriter; print(xlsxwriter.__version__)"),
    "pillow": ("PIL", "from PIL import Image; print(Image.__version__)"),
    "sgffp": ("sgffp", "import sgffp; print(getattr(sgffp,'__version__','installed'))"),
}


def python_gate() -> dict:
    vi = sys.version_info
    supported = SUPPORTED_MIN <= (vi.major, vi.minor) < SUPPORTED_MAX_EXCLUSIVE
    preferred = (vi.major, vi.minor) == RECOMMENDED
    return {
        "version": f"{vi.major}.{vi.minor}.{vi.micro}",
        "executable": sys.executable,
        "platform": platform.platform(),
        "supported": supported,
        "preferred": preferred,
        "recommended": ".".join(map(str, RECOMMENDED)),
        "supported_range": ">=3.11,<3.14",
    }


def _probe(module_name: str, code: str) -> dict:
    spec_present = importlib.util.find_spec(module_name) is not None
    result = {"present": spec_present, "ok": False, "detail": "not installed"}
    if not spec_present:
        return result
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        timeout=45,
    )
    ok = proc.returncode == 0
    detail = (proc.stdout or proc.stderr or "").strip()
    if proc.returncode < 0:
        detail = f"Python subprocess crashed with signal {-proc.returncode}. " + (detail or "Compiled dependency may be incompatible with this Python build.")
    result.update({"ok": ok, "detail": detail or ("ok" if ok else f"failed with exit code {proc.returncode}")})
    return result


def package_gate() -> dict:
    out = {}
    for package_name, (module_name, code) in PACKAGE_SMOKE_TESTS.items():
        out[package_name] = _probe(module_name, code)
    return out


def package_summary(packages: dict) -> dict:
    failed = [name for name, info in packages.items() if not info.get("ok")]
    return {"all_ok": not failed, "failed": failed}


def environment_report() -> dict:
    py = python_gate()
    packages = package_gate()
    summary = package_summary(packages)
    try:
        pip_check = subprocess.run([sys.executable, "-m", "pip", "check"], capture_output=True, text=True, timeout=45)
        pip_ok = pip_check.returncode == 0
        pip_detail = (pip_check.stdout or pip_check.stderr or "").strip() or ("ok" if pip_ok else "failed")
    except Exception as exc:
        pip_ok = False
        pip_detail = f"pip check failed to run: {exc}"
    return {
        "runtime": py,
        "packages": packages,
        "summary": summary,
        "pip_check": {"ok": pip_ok, "detail": pip_detail},
    }


def format_environment_report(report: dict) -> str:
    lines = []
    lines.append("CloneOne Environment Verification")
    lines.append("=" * 34)
    rt = report["runtime"]
    lines.append("")
    lines.append("Runtime")
    lines.append(f"{'✓' if rt['supported'] else '✗'} Python {rt['version']} ({rt['supported_range']} supported; {rt['recommended']} recommended)")
    lines.append(f"Executable: {rt['executable']}")
    lines.append(f"Platform:   {rt['platform']}")
    lines.append("")
    lines.append("Scientific dependencies")
    for name, info in report["packages"].items():
        status = '✓' if info.get('ok') else '✗'
        present = '' if info.get('present') else ' (missing)'
        detail = str(info.get('detail','')).strip()
        if len(detail) > 120:
            detail = detail[:117] + '...'
        lines.append(f"{status} {name}{present} — {detail or 'ok'}")
    lines.append("")
    pip_check = report["pip_check"]
    lines.append(f"{'✓' if pip_check['ok'] else '✗'} pip check — {pip_check['detail']}")
    lines.append("")
    if rt['supported'] and report['summary']['all_ok'] and pip_check['ok']:
        lines.append("RESULT: READY TO RUN")
    else:
        lines.append("RESULT: NOT READY")
        lines.append("")
        lines.append("Recommended repairs")
        if not rt['supported']:
            lines.append("- Use Python 3.11–3.13. Python 3.12 is recommended.")
        for name in report['summary']['failed']:
            pkg = {
                'numpy': 'numpy', 'pandas': 'pandas', 'biopython': 'biopython',
                'streamlit': 'streamlit', 'primer3-py': 'primer3-py',
                'authlib': 'authlib',
                'reportlab': 'reportlab', 'xlsxwriter': 'XlsxWriter',
                'pillow': 'pillow', 'sgffp': 'sgffp',
            }.get(name, name)
            lines.append(f"- Reinstall {name}: {sys.executable} -m pip install --upgrade --force-reinstall {pkg}")
        if not pip_check['ok']:
            lines.append(f"- Review package conflicts: {sys.executable} -m pip check")
    return "\n".join(lines) + "\n"


def ensure_cloneone_ready() -> None:
    report = environment_report()
    if report['runtime']['supported'] and report['summary']['all_ok'] and report['pip_check']['ok']:
        return
    message = format_environment_report(report)
    raise SystemExit(message)


def write_report(path: str | Path = 'CloneOne_environment_report.txt') -> Path:
    report = environment_report()
    out = Path(path)
    out.write_text(format_environment_report(report), encoding='utf-8')
    return out
