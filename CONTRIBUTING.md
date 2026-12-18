# Contributing to CloneOne

Thank you for looking at CloneOne. It is a tool scientists plan real
experiments with, so the bar for a change is that it is correct, and that
somebody reading the code later can see why it is correct.

## Before you start

- **Setting up** is covered in [DEVELOPMENT.md](DEVELOPMENT.md): the working
  directory, the virtual environment, installing for development, VS Code and
  how to run the app. This file covers only how to propose a change.
- **Open an issue first** for anything beyond a small fix. A change to how a
  tool calculates something is a scientific decision as much as a coding one,
  and it is cheaper to agree on the approach than to rework a pull request.
- **Security problems do not go in an issue.** Follow
  [SECURITY.md](SECURITY.md).

## Licence of what you contribute

CloneOne is free software under the GNU General Public License, version 3 or
later. By opening a pull request you agree that your contribution is licensed
under those same terms. There is no separate contributor licence agreement.

If you add a third-party component, say so in the pull request and add it to
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) with its licence. A component
whose licence cannot travel with GPL v3 cannot be bundled; Primer3 is handled
through `cloneone/extras.py`, which is the pattern to follow.

## Running the tests

Install the development and desktop extras together. `[dev]` brings pytest and
pytest-qt, but pytest-qt needs a Qt binding, which comes from `[desktop]`:

```bash
python -m pip install -e ".[dev,desktop]"
python -m pytest -q
```

The suite is around 2,350 tests and takes roughly six minutes. Qt tests run
without a visible window — `tests/desktop/conftest.py` sets
`QT_QPA_PLATFORM=offscreen` for you, and gives every desktop test an isolated
`HOME`, so no test can touch your real library or settings.

To run one area while you work:

```bash
python -m pytest tests/desktop/test_tool_plasmid_design.py -q
```

Continuous integration runs `python -m pip check`, `compileall`,
`python -m pytest -q` on Ubuntu, Windows and macOS, and `python -m build`.

## What a change should come with

- **Tests.** A fix comes with a test that fails before it and passes after. A
  new behaviour comes with tests for what it does and for what it refuses to
  do. Test names in this project are sentences —
  `test_several_cloning_sites_are_a_caution_not_a_blocker` rather than
  `test_mcs_2`.
- **A reason in the code.** Comments and docstrings here say *why*, not
  *what* — particularly where a scientific rule is encoded, so the next person
  can check the rule rather than guess at it.
- **Both front ends, when the science is shared.** A rule that belongs to the
  science goes in `cloneone/services/` and is used by the native screen in
  `cloneone/desktop/` and the Streamlit page in `cloneone/ui/` alike. Fixing
  one and leaving the other is how the two drift apart.
- **A CHANGELOG entry** in [CHANGELOG.md](CHANGELOG.md), in the style of the
  entries already there: what was wrong, and what it does now.

## Style

Ruff is configured in `pyproject.toml` with `line-length = 100` and
`target-version = "py311"`. Your editor may default to 79 columns and flag
lines this project considers fine; 100 is the project's width.

Ruff is **not** a CI gate, and the existing code carries a few hundred
findings, mostly unused imports in the older top-level modules. So:

```bash
python -m ruff check <the files you changed>
```

Leave the files you touch no worse than you found them, and do not take a
sweep through unrelated files as part of a feature — a cleanup is welcome, as
its own pull request.

## Pull requests

Keep one concern to one pull request. If you find a second thing worth fixing,
say so in the pull request and open a separate one; a reviewer can judge a
focused change properly and cannot judge a mixed one.

Write the description for somebody who has not read the issue: what was wrong,
what you changed, and how you know it works.
