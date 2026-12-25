# Lint snapshot

Measured **22 December 2026** with **ruff 0.16.6**, configured by
`[tool.ruff]` in `pyproject.toml` (line length 100).

    python -m ruff check . --statistics

**The ruff version is part of the measurement, not a footnote.** These counts
are only reproducible against the version named above, so `pyproject.toml`
pins ruff exactly rather than flooring it. The first CI run of this snapshot
reported 230 where this file records 235, on identical code, because
`ruff>=0.6` had resolved to 0.17.8 on the runner and 0.16.6 locally.
`tests/test_lint_snapshot.py` now checks the pin, this file and the installed
ruff against each other, and reports a version mismatch as such. Bumping the
pin means re-measuring every figure below.

**The figures are a POSIX measurement.** The same commit and the same ruff
0.16.6 report 235 findings on macOS and on the Ubuntu runners and **233 on the
Windows runner**. `.gitattributes` pins `eol=lf` for `.py`, so line endings are
not the explanation, and the set of files ruff checks is the same on each. The
cause has not been established, and it is written down here as an observation
rather than explained away. The whole-project assertion is therefore skipped on
Windows: a gate that fails for a platform reason is one nobody keeps.

This file exists because `docs/AUDIT_2026-11-21.md` §6 made a claim about where
the findings are and the claim drifted out of date without anything noticing
(M-01). An audit document that has stopped corresponding to the code is the
failure `VALIDATION_STATUS.md` guards against with a test; the audit files had
no such guard. `tests/test_lint_snapshot.py` now holds the one claim here that
can be wrong in a way that matters — which areas are clean.

## What the November audit said, and what is true

`docs/AUDIT_2026-11-21.md:200-201` states: *"The newer `cloneone/desktop`,
`cloneone/services` and test modules are clean."* **None of the three is
clean**, and two are among the worst areas in the repository. The repository
total it gave, 378, has barely moved — so the headline number was right and the
distribution claim was wrong, which is the harder kind of error to notice.

## By area

| Area | Findings |
|---|---|
| `cloneone/ui` | 59 |
| `cloneone/legacy` | 52 |
| `tests` | 43 |
| `cloneone/services` | 28 |
| `cloneone/desktop` | 23 |
| `cloneone/core` | 3 |
| `packaging` and `tools` | 3 |
| `cloneone/storage` | 2 |
| `cloneone/platform` | 2 |
| `cloneone/licensing` | 0 |
| `cloneone/ai` | 0 |
| **Whole project** | **235** |

**Re-measured 22 December 2026, after H-01's dead-code removal: 373 → 372.**
Six unreferenced scientific functions were deleted (124 lines), which orphaned
four imports — `gzip` and `struct` in `sequence_utils.py`, `Image` and
`ImageDraw` in `cloneone/services/plasmid_mapping.py` — all four removed with
them. The net movement is −1 rather than 0 because the same pass also cleared a
stale `from difflib import SequenceMatcher` in
`cloneone/services/eukaryotic_analysis.py` that was already dead at HEAD: the
matching it was imported for now lives in `transcript_matching.py`, which still
uses it, so the module's `alignment_method` claim remains accurate. Only
`cloneone/services` moved, 45 → 44.

**Re-measured again 22 December 2026, after M-02's relocation: 372 → 237**, and
the row `root legacy modules (./*.py)` is now `cloneone/legacy`. Most of that
drop is one rule. M-02 moved twenty-six top-level modules into the package,
which rewrote the import statement itself at 276 sites in 100 files; those
imports then genuinely were unsorted, so `I001` rose 135 → 170 and had to be
re-sorted in exactly the files the move had touched. Running
`ruff check --select I001 --fix` over the repository cleared all 170, the 135
that predated the move included. `I001` is now **0** and has left the rule
table.

**That reverses the position this file takes in "Why they are not fixed", and
it should be read as a decision rather than as tidying.** The stated risk was
that reformatting `cloneone/ui/workbench.py` would churn 328 lines and that 33
web tests read that source for wording. The churn was real — `workbench.py`
shows 209 insertions and 69 deletions — but the full suite stayed green, so the
wording tests did not in fact depend on import order. The argument for *not
mass-fixing the rest* is weaker now than it was, because the thing it warned
about has been tried once and cost nothing; that is evidence, not a licence,
and the remaining 237 are still recorded rather than fixed. Reverting just the
sort is a single `git revert` away if the churn proves unwelcome in future
diffs.

The other 35 of the drop is spread across rules the move removed outright:
imports that were unused only because a module was imported two ways, and
`RUF100` directives that stopped applying once the import line changed.

Two areas genuinely are clean: `cloneone/licensing` and `cloneone/ai`. They are
also the two newest and smallest, so this says less than it appears to.

`tests` no longer leads the table — it fell 93 → 43 with the sort — and it
matters less than it looks in any case: test code is not shipped, and 43
findings across a suite of 2,810 tests is thin. **`cloneone/ui` now leads
outright**, and it also trails the coverage table in
`COVERAGE_REPORT.md` at 68.7%, the worst-covered area. The same directory being
worst on both measures is a stronger signal than either measure alone, and it is
the same directory M-06 raises for bypassing the service layer. Three findings
pointing at one place.

## By rule

The twelve commonest, of 43 rules in all. `I001` led this table with 135
until M-02; it is now 0 and gone from it. "auto" marks what
`ruff check --fix` would correct without a judgement call.

| Count | Rule | | Fixable |
|---|---|---|---|
| 80 | `F401` | unused-import | — |
| 25 | `C408` | unnecessary-collection-call | — |
| 23 | `BLE001` | blind-except | — |
| 22 | `RUF100` | unused-noqa | auto |
| 7 | `RUF010` | explicit-f-string-type-conversion | auto |
| 6 | `B023` | function-uses-loop-variable | — |
| 6 | `FURB167` | regex-flag-alias | auto |
| 5 | `PLW1510` | subprocess-run-without-check | — |
| 4 | `SIM114` | if-with-same-arms | auto |
| 3 | `UP017` | datetime-timezone-utc | auto |
| 3 | `ISC004` | implicit-string-concatenation-in-collection-literal | — |
| 3 | `SIM118` | in-dict-keys | — |

Two mechanical rules — unused imports and stale `noqa` directives — account for
**102 of the 235**, or 43%. That share was 64% before M-02 cleared the unsorted
imports, so what is left is proportionally less formatting than it was. Ruff's
own summary reports **132 fixable with `--fix`**, with 49 further fixes
available behind `--unsafe-fixes`. (The per-rule markers above and that 132 do
not add up to each other: the markers say whether a rule *has* a fix, the
summary counts individual fixable findings.)

The findings that are *not* mechanical are the ones worth reading: 23 blind
`except Exception` handlers (`BLE001`) and 6 closures capturing a loop
variable (`B023`). Those are the only two rules here that can hide a defect
rather than an untidiness, and `B023` in particular has a history of producing
real bugs. Neither is addressed by this snapshot; both are recorded by it.

## Why they are not fixed

`docs/AUDIT_2026-11-21.md` gives the reason and it still holds: reformatting
`cloneone/ui/workbench.py` alone churns 328 lines, and 33 web tests read that
source for wording, so the churn would be larger than the benefit and would
hide real changes in future diffs. **That is an argument for not mass-fixing,
not an argument for not knowing.** Hence this file.

The one place lint was fixed rather than recorded was `mutation_tools.py`
during H-11, where an `I001` was corrected because the module was being edited
anyway — which took the project total from 374 to 373. The second was M-02's sort,
described above, which took it from 372 to 237. The third was
`cloneone/ui/protein_analysis.py`, edited to carry M-09's provenance download
and tidied while it was open: 237 to 235, `cloneone/ui` 61 to 59.
