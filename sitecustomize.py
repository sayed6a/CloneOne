"""Ask child processes for UTF-8 mode. Imported by Python at startup.

Python imports ``sitecustomize`` automatically if it is importable, and the
script directory is on ``sys.path`` -- so every interpreter started in this
repository runs this file, ``pytest``, ``pip`` and ``ruff`` included. That is a
good reason to keep it as small as possible and to do nothing global in it.

It used to rebind ``locale.getpreferredencoding`` for the lifetime of the
process. Setting ``PYTHONUTF8`` has no effect on an interpreter that has already
started, so the rebinding was the part that did the work -- silently, for
pandas, reportlab, Biopython and every other library in the process, invisibly
at each call site, and only when the code happened to be running from this
directory. A test could pass here and fail from an installed wheel, or the
reverse, with nothing in the traceback to say why.

What the rebinding was actually covering has been fixed where it occurred:
every file read in the package names ``encoding="utf-8"``, every pipe to a
worker names it too, and the folding and matching workers are started with
``-X utf8`` so the child's own streams match what the parent decodes. Those
properties are held by ``tests/test_windows_utf8_default_v2200.py``.

What is left is this: the environment variable is inherited by child processes,
so a subprocess added later that forgets to name an encoding gets UTF-8 anyway
on a machine whose codepage is not UTF-8. Nothing in CloneOne depends on that
today. It is a floor, not a mechanism.
"""

import locale
import os

if locale.getpreferredencoding(False).lower() not in {"utf-8", "utf_8"}:
    os.environ.setdefault("PYTHONUTF8", "1")
