"""Each module imports cleanly on its own, with nothing else loaded first.

A circular import does not necessarily fail. It fails only when the cycle is
*entered* at the wrong point, so whether it raises depends on which module
happened to be imported first -- and under pytest something almost always
loaded the rest of the package already. That makes this class of defect
invisible to a green suite and visible to whoever imports the module directly:
a script, a notebook, `python -c`, or a test file whose imports are sorted
differently tomorrow.

That is not hypothetical here. `cloneone/legacy/expression_architecture.py`
needs `HOST_CATALOG`, which lives in `cloneone/services/expression_hosts.py`,
and reaching that submodule executes `cloneone/services/__init__.py`, which
imports `cloneone/services/expression.py`, which used to import
`expression_architecture` at module level -- while it was still half-executed.
The cycle predated the move of the legacy modules into the package. What the
move changed is that it stopped being hidden: renaming the import and
re-sorting it put `cloneone.legacy.expression_architecture` ahead of whichever
`cloneone` import had been loading the services package first, and
`import tests.test_web_discoverability_v2180` began raising ImportError while
the whole suite still passed.

So each module here is imported in a **subprocess with nothing else loaded**,
which is the only way to ask the question honestly. The fix was to defer the
three legacy imports in `services/expression.py` into the two functions that
use them; this file is what stops them drifting back to module level.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

#: The modules on the cycle that was found, plus the entry points a person is
#: most likely to import directly. Not every module in the project: a full
#: sweep costs a subprocess each and this is a regression guard, not a survey.
ENTRY_POINTS = [
    "cloneone.legacy.expression_architecture",
    "cloneone.legacy.expression_tools",
    "cloneone.services.expression",
    "cloneone.services.expression_hosts",
    "cloneone.services",
    "cloneone.services.compatibility",
    "cloneone.services.reproducibility",
    "cloneone.legacy.sequence_utils",
    "cloneone.legacy.primer_tools",
]


def _import_alone(module: str) -> subprocess.CompletedProcess:
    """Import `module` in a fresh interpreter, with nothing else imported."""
    return subprocess.run(
        [sys.executable, "-c", f"import {module}"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_the_module_imports_with_nothing_else_loaded(module: str):
    done = _import_alone(module)
    assert done.returncode == 0, (
        f"`import {module}` fails in a fresh interpreter, though the suite "
        f"passes -- which means something else normally imports first and "
        f"hides it:\n{done.stderr.strip()[-900:]}"
    )


def test_the_deferred_imports_have_not_drifted_back_to_module_level():
    """The specific fix, held in place.

    Moving these back to the top of `services/expression.py` restores the
    cycle, and the suite would still pass, so the test above would be the only
    thing that noticed. This says why, where someone would read it.
    """
    source = (ROOT / "cloneone" / "services" / "expression.py").read_text(encoding="utf-8")
    head = source.split("def ", 1)[0]
    for name in ("design_expression_construct", "donor_expression_transition",
                 "resolve_component"):
        assert name not in head, (
            f"{name} is imported at module level in services/expression.py "
            "again, which re-creates the import cycle with "
            "cloneone.legacy.expression_architecture. Import it inside the "
            "function that uses it."
        )
