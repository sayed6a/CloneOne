"""Legacy-style source launcher for CloneOne v2.2.

Prefer ``cloneone`` after installing the project in a virtual environment.
"""

from pathlib import Path
import runpy


workbench = Path(__file__).resolve().parent / "cloneone" / "ui" / "workbench.py"
runpy.run_path(str(workbench), run_name="__main__")
