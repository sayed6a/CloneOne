"""Source-tree compatibility launcher for CloneOne.

Preferred commands after installation are ``cloneone`` or ``python -m cloneone``.
This file remains useful for ``streamlit run app.py`` during development.
"""

from pathlib import Path
import runpy


application = Path(__file__).resolve().parent / "cloneone" / "ui" / "application.py"
runpy.run_path(str(application), run_name="__main__")
