# What this changes

<!-- Write for somebody who has not read the issue: what was wrong, and what it
does now. If it changes a calculation or a scientific rule, say what the rule is
and what it is based on. -->

Fixes #

## How I know it works

<!-- The tests you added, and what you ran. Paste the result line, e.g.
"2352 passed, 1 skipped". If you checked it in the running app, say so and how. -->

## Checklist

- [ ] Tests added: a fix has a test that failed before it and passes after
- [ ] `python -m pytest -q` passes locally (`pip install -e ".[dev,desktop]"`)
- [ ] `python -m ruff check <files I changed>` is no worse than before
- [ ] An entry added to `CHANGELOG.md`
- [ ] If the science is shared, both `cloneone/desktop/` and `cloneone/ui/`
      were updated, with the rule itself in `cloneone/services/`
- [ ] Any new third-party component is listed in `THIRD_PARTY_NOTICES.md`,
      and its licence can travel with GPL v3
- [ ] No real patient, clinical or confidential sequence data in the diff,
      the tests or this description

<!-- By opening this pull request you agree that your contribution is licensed
under the GNU General Public License, version 3 or later. -->
