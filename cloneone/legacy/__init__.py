"""The modules CloneOne grew before it had a service layer.

These were top-level modules installed alongside the ``cloneone`` package
(``[tool.setuptools] py-modules``). That arrangement had two costs. It put
twenty-six common names -- ``visualization``, ``branding``, ``report_tools`` --
into the installed top-level namespace, where anything else on ``sys.path``
could shadow them or be shadowed by them; ``app.py`` still carries a
workaround written for exactly that collision. And it meant coverage had to be
told about each module by name, so a new one could ship unmeasured while the
overall percentage went up.

Moving them inside the package fixes both: ``cloneone*`` finds them, coverage
measures them as part of the package, and the names stop being global.

This is not an archive of dead code. ``cloneone.services`` and both interfaces
import from these modules, and they carry real science --
:mod:`~cloneone.legacy.sequence_utils` parses every upload the program reads,
:mod:`~cloneone.legacy.primer_tools` computes primer thermodynamics. The name
records where they sit in the architecture, not whether they run: they predate
the ``ResultEnvelope`` boundary and do not return one. New work belongs in
``cloneone/services/``; these are moved, not frozen.
"""
