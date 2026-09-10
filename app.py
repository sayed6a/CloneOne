"""Source-tree compatibility launcher for CloneOne.

Preferred commands after installation are ``cloneone`` or ``python -m cloneone``.
This file remains useful for ``streamlit run app.py`` during development.
"""

import sys
from pathlib import Path
import runpy


PROJECT_ROOT = Path(__file__).resolve().parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

# Ensure the project root is ahead of any sibling directory such as the parent
# Downloads folder that contains a different visualization.py module.
for index, entry in enumerate(list(sys.path)):
    if entry and Path(entry).resolve() == PROJECT_ROOT.parent.resolve() and entry != str(PROJECT_ROOT):
        sys.path.pop(index)
        break
sys.path.insert(0, str(PROJECT_ROOT))

application = PROJECT_ROOT / "cloneone" / "ui" / "application.py"
runpy.run_path(str(application), run_name="__main__")
