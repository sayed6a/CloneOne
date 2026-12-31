# Lint snapshot

Measured **22 December 2026** with **ruff 0.16.6**, configured by
`[tool.ruff]` in `pyproject.toml` (line length 100), and **re-measured
31 December 2026** with the same ruff after the pre-launch audit's low-severity
pass. The figures below are the 31 December ones; the movement from each
earlier measurement is recorded under "By area" rather than overwritten.

    python -m ruff check . --statistics

**The ruff version is part of the measurement, not a footnote.** These counts
are only reproducible against the version named above, so `pyproject.toml`
pins ruff exactly rather than flooring it. The first CI run of this snapshot
reported 230 where this file records 235, on identical code, because
`ruff>=0.6` had resolved to 0.17.8 on the runner and 0.16.6 locally.
`tests/test_lint_snapshot.py` now checks the pin, this file and the installed
ruff against each other, and reports a version mismatch as such. Bumping the
pin means re-measuring every figure below.

**The figures are a POSIX measurement.** On 22 December the same commit and the
same ruff 0.16.6 reported 235 findings on macOS and on the Ubuntu runners and
**233 on the Windows runner**. `.gitattributes` pins `eol=lf` for `.py`, so line
endings are not the explanation, and the set of files ruff checks is the same on
each. The cause has not been established, and it is written down here as an
observation rather than explained away. **The two-finding Windows delta has not
been re-measured against the current total of 196**: the 31 December pass was
run on Linux only, so whether the gap is still two, or still there at all, is
not known. The skip below is kept for that reason rather than on the strength of
a figure nobody has checked. The whole-project assertion is therefore skipped on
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
| `cloneone/ui` | 58 |
| `cloneone/legacy` | 51 |
| `tests` | 35 |
| `cloneone/services` | 25 |
| `cloneone/core` | 3 |
| `cloneone/desktop` | 3 |
| `cloneone/storage` | 2 |
| `cloneone/platform` | 2 |
| `packaging` | 0 |
| `tools` | 0 |
| `cloneone/licensing` | 0 |
| `cloneone/ai` | 0 |
| **Whole project** | **196** |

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

`tests` no longer leads the table — it fell 93 → 43 with the sort, and to 35 on
31 December — and it matters less than it looks in any case: test code is not
shipped, and 35 findings across a suite of this size is thin. **`cloneone/ui` now leads
outright**, and it also trails the coverage table in
`COVERAGE_REPORT.md` at 68.7%, the worst-covered area. The same directory being
worst on both measures is a stronger signal than either measure alone, and it is
the same directory M-06 raises for bypassing the service layer. Three findings
pointing at one place.

**Re-measured 31 December 2026, after the pre-launch audit's low-severity pass:
235 → 196.** Four rules went to zero and the shape of the table changed more
than the total does.

`RUF100` (22 → 0) was the largest single drop. Eighteen of those were
`# noqa: N802` on Qt method overrides, the rest `E402` and `S603`. Before
deleting them, the alternative was measured: enabling `N802`, `E402` and `S603`
so the directives would do their job adds **108 findings** (235 → 343), because
the directives cover 22 of 130 violations. Activating them is therefore a
project of its own, and the directives were removed rather than left asserting
something the configuration does not check.

`B023` (6 → 0) is described above. `DTZ` (5 → 0) and the unused-variable rules
`F841`/`RUF059` (5 → 0) were corrected rather than recorded, for the same
reason M-02's sort was: the files were open anyway.

Two of those corrections were defects rather than untidiness, and they are the
argument for having looked. `cloneone/services/expression_host_analysis.py`
assigned `seq=profile['sequence']` and never read it — harmless, but it is what
`F841` is for. `tests/test_prompt_improvements_v2182.py:391` is the one that
mattered: `test_shuttle_roles_can_assign_bacterial_and_yeast_origins_to_their_matching_hosts`
built a bacterial backbone, asserted only the yeast half, and left the unused
`backbone` as the single trace of a test that did not do what its name says.
The bacterial half has been written and passes. **A lint finding pointed at a
test that was silently half a test**, which is a better argument for this
snapshot than any count in it.

The `DTZ` corrections changed no behaviour. All three shipped sites wanted
local time and were right to — a library item's modification time is shown in
the viewer's own zone, as every file browser shows it, and a backup is named
for the day the person made it. What they did not do was *say* so, which is
what the rule is about; they now call `.astimezone()` explicitly. The pre-launch
audit's own claim that these "shift with the machine's zone" and would "read as
data corruption to a user who travels" was overstated.

Areas: `cloneone/desktop` 23 → 3, almost all of it the `N802` directives;
`tests` 43 → 35; `cloneone/services` 28 → 25; `cloneone/ui` 59 → 58;
`cloneone/legacy` 52 → 51. `packaging` and `tools` split into separate rows
because both are now 0, which `tests/test_lint_snapshot.py` gates as a claim
rather than a count.

**Bandit was re-measured in the same pass and is unchanged at 0 findings**, but
one thing about it is worth recording here because it looks like lint and is
not. Bandit prints `nosec encountered (Bxxx), but no failed test on file
X:line` for eight markers in this tree, which reads like eight stale
suppressions. Removing them one file at a time and re-scanning shows that six
are carrying their findings: deleting the three `B105` markers raises 3
findings and the three `B608` markers in `library_index.py` raise 4. Only the
`B110` and `B112` markers were genuinely stale, and those two have been
removed. The measurement is recorded in `[tool.bandit]` in `pyproject.toml` so
the next person to tidy them does not quietly reintroduce seven findings.

## By rule

The twelve commonest, of 33 rules in all. `I001` led this table with 135
until M-02; it is now 0 and gone from it. `RUF100` and `B023` left it on
31 December 2026, both at 0. "auto" marks what `ruff check --fix` would
correct without a judgement call.

| Count | Rule | | Fixable |
|---|---|---|---|
| 80 | `F401` | unused-import | — |
| 25 | `C408` | unnecessary-collection-call | — |
| 23 | `BLE001` | blind-except | — |
| 7 | `RUF010` | explicit-f-string-type-conversion | auto |
| 6 | `FURB167` | regex-flag-alias | auto |
| 5 | `PLW1510` | subprocess-run-without-check | — |
| 4 | `SIM114` | if-with-same-arms | auto |
| 3 | `ISC004` | implicit-string-concatenation-in-collection-literal | — |
| 3 | `SIM118` | in-dict-keys | — |
| 3 | `FURB192` | sorted-min-max | — |
| 3 | `UP012` | unnecessary-encode-utf8 | auto |
| 3 | `RUF007` | zip-instead-of-pairwise | — |

One mechanical rule — unused imports — now accounts for **80 of the 196**, or
41%; stale `noqa` directives were the other half of this pair until 31 December
2026 and are now 0. That share was 64% before M-02 cleared the unsorted imports.
Ruff's own summary reports **112 fixable with `--fix`**, with 44 further fixes
available behind `--unsafe-fixes`. (The per-rule markers above and that 132 do
not add up to each other: the markers say whether a rule *has* a fix, the
summary counts individual fixable findings.)

The findings that are *not* mechanical are the ones worth reading. Two rules
here could hide a defect rather than an untidiness: 23 blind `except Exception`
handlers (`BLE001`), and `B023`, closures capturing a loop variable, which has
a history of producing real bugs. `B023` stood at 6 and is now **0** — the
pre-launch audit of 31 December 2026 checked all six, found every one safe today
because the closure is consumed inside the same iteration, and bound the
variables explicitly anyway, since what makes them safe is not visible at the
call site. `BLE001` is still recorded rather than addressed.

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
and tidied while it was open: 237 to 235, `cloneone/ui` 61 to 59. The fourth
was the pre-launch audit's low-severity pass of 31 December 2026, 235 to 196,
described under "By area" — four rules to zero, chosen because each was either
mechanical with no churn (`RUF100`) or capable of hiding a defect (`B023`,
`F841`/`RUF059`), and one of them was.

The argument above still holds for what remains. `F401` at 80 and `BLE001` at
23 are the two largest, and neither is a formatting question: an unused import
is a one-line deletion that still has to be checked for a side effect, and a
blind `except Exception` has to be read before it can be narrowed. Both are
still recorded rather than fixed.
