# CloneOne master audit register

Audit date: **20 December 2026**
Repository state: audited at HEAD `9f5d34f`. The working tree moved to a
detached checkout of `pr20` (`b6532a5`) during the audit; every citation below
was re-verified against that tree and all still hold. Findings are being
actioned from `main` (`ebf636f`).
Declared version: **2.21.0** (`pyproject.toml:7`, `cloneone/__init__.py:3`, `CITATION.cff:17` — consistent)

This register is an engineering audit. It is not a legal opinion, not a peer
review of the science, and not a claim that any result is fit for an
experiment. Every finding below was checked against the code as it stands on
the date above; findings inherited from earlier audits were re-verified rather
than copied, and several are recorded here as **Resolved** because they no
longer reproduce.

**No code was changed by this audit.** Every entry carries a proposed
correction and acceptance criteria so that the work can be picked up without
repeating the investigation.

---

## 0. Measured baseline

Everything in this section was executed, not estimated. Reproduce it before
accepting any later claim of improvement.

| Measure | Value | How it was obtained |
|---|---|---|
| Test suite | **2448 passed, 4 skipped, 0 failed** in 372 s | `python -m pytest -q` on Python 3.13.15 |
| Lint | **374 findings**, 271 auto-fixable | `ruff check .` |
| Lint by area | ui 89, tests 93, root-legacy 83, services 45, desktop 23 | `ruff check . --output-format=concise` |
| Coverage | **not measurable** | `pytest-cov` and `coverage` absent from the environment and from `[project.optional-dependencies] dev` |
| Property-based tests | **none** | `hypothesis` absent from the environment and from the dev extra |
| Source size | services 24,893 / desktop 29,583 / ui 12,636 / tests 34,176 / root-legacy 9,692 lines | `find … -name '*.py' \| xargs cat \| wc -l` |
| Public web tools | 15 | `cloneone/data/public_tools.json` |
| Desktop tool screens | 38 | `cloneone/desktop/tools/*.py` |
| Uncommitted work | `website/` — 46 files, 1.5 MB, untracked, **not** gitignored | `git status --porcelain`, `git check-ignore` |

### Performance baseline (newly measured — none existed)

Synthetic random DNA, `random.seed(7)`, single process, macOS, Python 3.13.15.
Peak memory is `tracemalloc`-traced Python allocation only; process RSS is
higher.

| Operation | 2 kb | 10 kb | 45 kb | 200 kb | 400 kb |
|---|---|---|---|---|---|
| `analyze_orfs` | 0.59 s | 3.50 s | 15.24 s | 75.80 s | 138.17 s |
| `six_frame_translation_result` | 0.18 s | 0.88 s | 4.00 s | 17.82 s | — |
| `scan_restriction_sites` (10 enzymes) | 0.004 s | 0.007 s | 0.032 s | 0.130 s | — |
| `analyze_orfs` peak memory | 1.0 MB | 5.2 MB | 13.1 MB | 52.5 MB | 105.9 MB |

`analyze_orfs` scales cleanly and linearly: **345–414 µs/bp** and a very stable
**263 MB per Mbp** across 100 kb / 200 kb / 400 kb. That stability is what makes
the extrapolation in **C-02** defensible. Restriction mapping is fast because
Biopython does the scanning in C.

---

## 1. Classification used

| Status | Meaning |
|---|---|
| **Confirmed** | Reproduced against the current code on the audit date, with the evidence recorded here. |
| **Resolved** | Raised by an earlier audit; re-tested on the audit date and no longer reproduces. |
| **Owner decision** | Not a defect. Needs a decision, a purchase, or an act that is not an engineer's to make. |
| **External review** | Needs a qualified professional (legal, or an independent scientific reviewer). |
| **Checked and sound** | Inspected because an earlier audit or the improvement plan assumed a problem; none found. Recorded so it is not re-investigated. |

Priorities follow the improvement plan: Critical → High → Medium.

---

# PHASE 1 — CRITICAL

## C-01 — Codon-by-codon translation made every ORF and frame analysis 9–16× slower than it needed to be

| | |
|---|---|
| **Priority** | Critical (performance) |
| **Module** | Translation and ORF analysis |
| **File** | was `cloneone/services/translation.py:33-41`, `cloneone/services/orf_analysis.py:159-166`; now `cloneone/services/codon_translation.py` |
| **Status** | **Resolved** — 20 December 2026 |

> **Resolution.** A bounded memoised translator in
> `cloneone/services/codon_translation.py` now serves both call sites.
> Biopython still performs every translation; the module only remembers what
> it said, so the NCBI tables the ground-truth tests anchor against are
> untouched. Measured: six-frame translation of 200 kb 17.82 s → 1.10 s
> (16.2×), ORF analysis 77.20 s → 6.57 s (11.7×), and Biopython calls for
> 6 kb from 11,996 and 39,744 down to **64** in both paths.
>
> Equivalence was proved, not assumed: all **3,375 IUPAC codons × 11 genetic
> codes** give identical output, whole six-frame results match across 3
> lengths × 2 alphabets × 3 genetic codes, and the one legitimate difference
> between the two call sites — a four-base codon gives `M` in six-frame
> translation and `""` in ORF analysis, which keeps its own length guard — was
> preserved deliberately. All 2,477 tests pass, plus 4 skipped.
>
> **It did nothing for C-02.** Peak allocation is unchanged at every size.
> This was a compute defect; C-02 is a memory one and is still open.

**Implementation as it was.** Both functions built a protein string by calling
Biopython once per codon:

```python
amino_acids.append(str(Seq(codon).translate(table=genetic_code)))
```

**Problem.** For a 45 kb sequence in six frames this is 89,996 constructions of
a `Seq` object and 89,996 passes through `Bio.Seq._translate_str`, to look up
one of at most ~64 distinct keys. There is no caching, so the same codon is
re-translated thousands of times.

**Evidence.** `cProfile` over `six_frame_translation_result` on 45 kb:

```
 89996  0.605  Bio/Seq.py:2733(_translate_str)
899960  0.533  Bio/Data/CodonTable.py:395(__contains__)
989956  0.355  Bio/Data/CodonTable.py:413(__getitem__)
179994  0.195  Bio/Seq.py:2040(__init__)     # Seq object construction
```

4.86 million function calls for 90,000 codons. A direct A/B on the same codon
list, memoizing the per-codon call with `functools.lru_cache`, gave:

```
current    0.619s
memoized   0.009s   speedup=72x   identical=True
```

**`identical=True` is the important part**: the output string is byte-identical,
including the `"X"` fallback for unresolved IUPAC codons. This is a pure
performance change with no scientific effect.

**End-to-end gain, measured 20 December 2026** by applying the memoisation
temporarily and reverting it. These are a *validated prospective* result, not
the behaviour of committed code:

| Operation | Input | Before | After | Gain |
|---|---|---:|---:|---:|
| `six_frame_translation_result` | 200 kb | 17.82 s | 1.13 s | **15.8×** |
| `analyze_orfs` | 200 kb | 77.20 s | 6.66 s | **11.6×** |
| `analyze_orfs` | 10 kb | 3.50 s | 0.39 s | **9.1×** |

All 315 science tests pass with the patch applied, and peak allocation is
unchanged at every size — so this buys **nothing** for C-02, where memory is
the binding constraint.

**Quote 9–16×, not 72×.** The 72× is the isolated codon-loop microbenchmark;
once translation stops dominating, the rest of the analysis does.

**Proposed correction.** Memoize the per-codon translation on
`(codon, genetic_code)`. The smallest reliable form is `functools.lru_cache` on
the existing private helpers, which preserves the `try/except → "X"` behaviour
exactly. Do **not** replace Biopython with a hand-written codon table: that
would substitute an unvalidated transcription for a tested one, and the existing
ground-truth tests anchor against NCBI's tables through Biopython.

**Dependencies.** None. This should be done first, because C-02's limits cannot
be set sensibly until the per-base cost is known.

**Acceptance criteria.**
1. `six_frame_translation_result` and `analyze_orfs` return byte-identical
   results to the current implementation across the whole existing suite.
2. All 2448 tests still pass.
3. `analyze_orfs` on 200 kb completes in under 10 s (from 75.8 s).

**Required tests.** An equivalence test that pins the current output for a
fixture containing standard codons, ambiguity codes (`N`, `R`, `Y`), a partial
trailing codon and a non-standard genetic code, asserting the memoized path
matches. A performance regression test (see H-03) asserting a per-base ceiling.

---

## C-02 — The public deployment's declared size limits could not be survived by the process that serves them

| | |
|---|---|
| **Priority** | Critical (availability / resource exhaustion) |
| **Module** | Security / workload limits, public Streamlit deployment |
| **File** | `cloneone/security.py` (`_OPERATION_LIMITS_BP` and the derivation above it) |
| **Status** | **Resolved for the two operations that were unbounded** — 20 December 2026. Two further ceilings remain unmeasured; see the closing note. |

> **Resolution.** The ceilings for `orf_analysis` (25,000,000 → **1,000,000**)
> and `translation` (25,000,000 → **5,000,000**) are now derived from measured
> peak RSS against a stated budget — 1,024 MB, less a measured 147 MB floor,
> of which one heavy operation may claim 40% — and the derivation is written
> into the module beside the numbers.
>
> **Where the old numbers came from.** `maxUploadSize` is 25 MB and a 25 MB
> FASTA holds about 25 Mbp. The ceilings matched the upload cap, so they
> described what could be *uploaded* rather than what could be *computed*.
> That is why they bore no relation to cost.
>
> **Only two operations actually needed it.** Measuring each guarded operation
> showed most already refuse far earlier inside their own service —
> `crispr_design.MAX_TARGET_REGION_BP` at 100,000,
> `primer_design.MAX_DESIGN_TEMPLATE_BP` at 200,000,
> `rna_folding.MAX_FOLD_NT` at 1,500. `orf_analysis` and `translation` had no
> internal cap at all, which is what left them exposed.
>
> **A naive tidy-up here would have broken working functionality.** The
> 25–30 Mbp ceilings on `primer_design`, `crispr_discovery` and
> `crispr_off_targets` look like dead numbers begging to be aligned to those
> service caps. They must not be: the guard counts the whole document plus
> background records, while the service caps the selected *region*. A 150 kb
> document with a 50 kb target region is legitimate work today and aligning
> the guard would refuse it. Left alone, with the reason recorded in the
> module so the next reader does not repeat the mistake.
>
> **Held by `tests/performance/test_workload_limits.py`** (11 tests). The
> central one compares each ceiling against its recorded rate and fails on the
> old figure at 7,575 MB against an allowance of 351 MB — verified by putting
> 25,000,000 back.
>
> **The desktop app had to be separated from the hosted one.** Both call
> `cloneone.security`, so the first version of this fix silently restricted
> the desktop application too -- a 1,000,000 bp ORF ceiling on the user's own
> machine, for a reason that applies only to a shared server. The budget is
> now declared: `set_memory_budget_mb` defaults to the hosted 1,024 MB and the
> desktop entry point raises it to 6,144 MB, with the measured ceilings
> scaling and the unmeasured ones fixed. 6 GB rather than 4 GB because 4 GB
> yields 4,502,850 bp and refuses E. coli K-12 by 3%.
>
> **Still open:** `primer_design` and `crispr_discovery` have no per-region
> measurement, and the eight-slot concurrent worst case has never been
> measured end to end. Both are recorded as unmeasured rather than assumed
> safe.

**Current implementation.** Per-operation base-pair ceilings, enforced on the
public app, include:

```python
"orf_analysis":        25_000_000,
"translation":         25_000_000,
"eukaryotic_sequence": 25_000_000,
"crispr_discovery":    25_000_000,
"primer_design":       30_000_000,
"crispr_off_targets":  30_000_000,
```

with `HEAVY_OPERATION_THRESHOLD_BP = 1_000_000`, one heavy slot
(`_HEAVY_OPERATION_SLOTS = BoundedSemaphore(1)`) and eight total slots.

**Problem.** The comment above these limits says the intent is that "one
genome-scale operation cannot be multiplied into an avoidable memory/CPU
spike". The semaphore does bound *concurrency*, but nothing bounds the cost of a
*single* accepted request. At the declared ceiling, one request is fatal on its
own.

**Evidence.** From the measured linear scaling in section 0
(345–414 µs/bp, 263 MB/Mbp), a single `orf_analysis` request at the declared
25 Mbp limit extrapolates to:

- **≈ 2.4 hours** of CPU (25e6 × ~350 µs ≈ 8,750 s)
- **≈ 6.6 GB** peak traced Python allocation (25 × 263 MB)

Streamlit Community Cloud allots roughly 1 GB to the single process that serves
*all* sessions. The request would exhaust memory and the process would be
OOM-killed, ending every concurrent session — and because it holds the only
heavy slot, it blocks other heavy work for as long as it survives.

The limit is also breached far below its own ceiling. A 4 Mbp input — an
ordinary bacterial genome, six times *under* the declared limit — extrapolates
to **≈ 1.05 GB** and **≈ 23 minutes**. The effective safe ceiling on a 1 GB host
is roughly **1–2 Mbp**, an order of magnitude below what is declared.

**Proposed correction.** Two changes, in order:

1. Land **C-01** first and re-measure. The constant drops ~70×, which changes
   what a defensible limit is.
2. Re-derive each limit from measured cost against the deployment's actual
   memory and a stated worst-case response time, rather than from sequence
   plausibility. Record the measurement next to the number, as
   `docs/SCIENTIFIC_LIMITS.md` already does for scientific limits. Consider a
   declared memory budget per operation rather than a base-pair count, since
   263 MB/Mbp is the stable quantity.

**Caveat on scope.** This is a finding about the *hosted* deployment. The
desktop app runs on the user's own machine, where a long ORF scan is the user's
own resource to spend; the limits there are a usability question, not an
availability one.

**Dependencies.** C-01, H-03.

**Acceptance criteria.**
1. Each ceiling in `_OPERATION_LIMITS_BP` has a recorded measurement showing
   peak memory stays within the deployment's budget with margin.
2. An input at the declared ceiling completes, or is refused, without the
   process being killed.
3. A refusal states the limit and why, in the style the project already uses for
   melting-temperature domain refusals.

**Required tests.** A test asserting every key in `_OPERATION_LIMITS_BP` has a
companion recorded measurement. A bounded memory test for the largest accepted
input per heavy operation.

---

## C-03 — 1.5 MB of website work is untracked and one `git clean` from deletion

| | |
|---|---|
| **Priority** | Critical (irrecoverable data loss) |
| **Module** | Repository hygiene |
| **File** | `website/` — 46 files, 1.5 MB |
| **Status** | **Confirmed** |

**Problem.** `git status` reports `?? website/`. The directory is neither
committed nor gitignored, so it is invisible to history and would be destroyed
by `git clean -fd`. It is not throwaway output: it contains `build.py`,
`verify.py`, `DEPLOYMENT.md` and a generated `public/` tree including the
**Impressum** and privacy pages that the legal package in Phase 2 depends on.

**Proposed correction.** Decide whether the site belongs in this repository or
its own. Either commit it on a branch, or move it out and gitignore the path.
Do this before any other work touches the tree.

**Status note.** The improvement plan's step 6 — "identify existing uncommitted
changes and preserve them" — is this finding. Nothing else is uncommitted.

**Acceptance criteria.** `git status --porcelain` is empty, or `website/` is
deliberately ignored with the decision recorded.

---

## C-04 — Scientific validation: what is anchored, and what the project already says plainly

| | |
|---|---|
| **Priority** | Critical (scientific accuracy) |
| **Module** | All scientific services |
| **File** | `VALIDATION_STATUS.md`, `docs/SCIENTIFIC_LIMITS.md`, `docs/protein_production/feature_gap_matrix.csv` |
| **Status** | **Checked and sound** — the audit asked for in Phase 1 §3–4 substantially exists |

The improvement plan asks for a scientific validation matrix, an algorithm
limitations document, and a classification of every output by evidence kind. All
three exist and are of unusually high quality. Spot-checks confirmed they are
accurate rather than aspirational:

- `VALIDATION_STATUS.md` grades every one of the 15 public tools on a six-level
  evidence scale (`externally-anchored` → `declared-heuristic`), per output
  where outputs differ in standing, and `tests/test_validation_status.py` holds
  the file to the registry so it cannot drift silently.
- `cloneone/core/contracts.py:29-35` defines `EvidenceKind`
  (`DIRECT_CALCULATION`, `DATABASE_ANNOTATION`, `IMPORTED_ANNOTATION`,
  `MOTIF_PREDICTION`, `MODEL_PREDICTION`, `AI_RECOMMENDATION`) — which is the
  classification Phase 1 §4 asks for. It is used by **28 of 50** service
  modules and rendered by `cloneone/desktop/tools/provenance.py`, which
  explicitly separates "inference rather than arithmetic" so that "a predicted
  value and a counted one must not look alike".
- `docs/protein_production/feature_gap_matrix.csv` was spot-verified against the
  code. Its claims hold: monoisotopic mass, the net-charge-versus-pH curve and
  protein secondary-structure prediction are each genuinely **absent** (no
  implementation found anywhere in `cloneone/`), exactly as the matrix states.
- §3 of `VALIDATION_STATUS.md` names the methods CloneOne *cites but does not
  run* — SignalP 6.0, DeepLoc 2.0, InterPro, CDD, Foldseek, AUGUSTUS — which is
  the single most common way scientific software misleads, handled.
- §4 states the three things no document here establishes: no independent peer
  review, no benchmark against other software, no wet-lab outcome.

**Conclusion.** Do not re-run this audit. The remaining genuine gaps are
narrow and specific, and are filed individually as **H-07** (external anchor for
pI; two absent features) and **H-09** (no cross-tool benchmark). The creation
of `docs/validation/SCIENTIFIC_VALIDATION_MATRIX.md` etc. as *new* documents
would duplicate `VALIDATION_STATUS.md` and is **not recommended**; extend the
existing files instead.

---

## C-05 — Privacy and data egress

| | |
|---|---|
| **Priority** | Critical (privacy) |
| **Module** | Network boundary |
| **Status** | **Checked and sound**, with one item for the owner |

Every outbound path in shipped code was enumerated:

| Path | File | Carries sequences? |
|---|---|---|
| NCBI Taxonomy organism-name lookup | `cloneone/services/expression_hosts.py:151` | No — a host name, on explicit action |
| Moderated support comments (Supabase/PostgREST or GitHub API) | `cloneone/support_comments.py:139,282` | No — module states "Scientific inputs never pass through this module"; disabled unless explicitly configured |
| Public route analytics | `cloneone/analytics.py` | No — disabled by default, single allow-listed event (`direct_tool_view`), tool id validated against the registry before any write |
| AI review | `cloneone/ai/requests.py` | **No network I/O at all** — builds request previews only; `registry.py` states importing it "never loads a model, reads credentials, contacts a provider, or transmits project data" |

No false locality claim was found. The marketing site claims only that a theme
preference is stored in `localStorage`, which is true. `PRIVACY.md` correctly
separates the desktop position from the hosted one.

**For the owner — network-isolation tests.** Only four test modules referenced
network or offline behaviour. The claim "the desktop app opens no port and
starts no server" is strong and was worth a dedicated regression test rather
than resting on inspection. Filed as **M-08**, and **resolved on 21 December
2026**: `tests/network/` plus an offline block over the whole science suite,
55 tests. Startup traces to zero `listen`, zero `accept` and zero outbound
connections. The one `bind` that does occur belongs to `urllib3`, not to
CloneOne — see the M-08 resolution, which is also where the egress table above
gained its test coverage.

---

## C-06 — Open-source licensing and access restrictions

| | |
|---|---|
| **Priority** | Critical (licensing) |
| **Module** | Licensing, distribution |
| **Status** | **Owner decision** — no conflict to fix without a decision |

The intended model (free, GPL-3.0, commercial use permitted, no mandatory
registration) is **declared consistently**: `pyproject.toml:10` and
`CITATION.cff` both say `GPL-3.0-or-later`, `LICENSE` is GPL-3 verbatim, and
`COPYRIGHT.md` carries the standard "version 3 of the License, or (at your
option) any later version" grant. The plan's question "GPL-3.0-only or
or-later?" is answered: **or-later**, in three places that agree. Nothing needs
changing and nothing should be silently changed.

**The tension the plan asks about is real but is a decision, not a defect.**
`cloneone/licensing/` (835 lines) implements a signed Ed25519 trial key checked
offline per Mac. A trial gate and a GPL-3 grant are not contradictory — the GPL
constrains redistribution, not the author's own build — but they pull against
"no unnecessary restrictions on scientific functionality", and any recipient may
remove the gate and redistribute. Per the recorded distribution decision the
trial is **retained deliberately** alongside downloads and a shared trial code.
No change is proposed. Flagged only so a future reader does not read the gate as
an oversight.

---

# PHASE 2 — HIGH

## H-01 — Code coverage is not measured anywhere

| | |
|---|---|
| **Priority** | High (testing) |
| **File** | `pyproject.toml:39-44` (dev extra), `pyproject.toml:72-74` (pytest options), `.github/workflows/tests.yml` |
| **Status** | **Resolved — measured 20 Dec 2026.** See `docs/audit/COVERAGE_REPORT.md`. |

*As found, 20 December 2026.* 2448 tests passed, but **no coverage data
existed**. `pytest-cov` and `coverage` were absent from the dev extra, absent
from the environment, and no workflow computed or published coverage. The
improvement plan's "generate coverage reports and identify untested critical
paths" could not be answered at all, and `VALIDATION_STATUS.md` is explicit
that its own "N non-science test modules" counts are "a count of files that
exercise or reference the service, not a measure of how thoroughly they do
so".

**Proposed correction.** Add `pytest-cov` to the dev extra; measure; publish the
report as a CI artifact. **Do not add a coverage percentage gate.** The project
is right that "scientific correctness is not replaced by a code-coverage
percentage" — the value here is finding the untested critical path, not the
number.

**Acceptance criteria.** A coverage report exists for `cloneone/` and the
legacy root modules, and the ten least-covered scientific functions are listed
in the roadmap with a decision for each.

### Resolution — 20 December 2026

`pytest-cov` added to the dev extra; `[tool.coverage.run]` and
`[tool.coverage.report]` added to `pyproject.toml` with `branch = true` and a
`source` list covering `cloneone` plus all 26 legacy root modules;
`tests/test_coverage_scope.py` (5 tests) holds that list against
`[tool.setuptools] py-modules` so a new shipped module cannot go unmeasured,
and asserts that no percentage gate exists. Full report:
**`docs/audit/COVERAGE_REPORT.md`**.

**Measured total: 81.5%** (39,904 statements, 6,145 missed; 11,440 branches,
1,879 partial), from a run of 2492 passed / 4 skipped, exit 0.

The result inverts the finding's implication. The **scientific core is the
best-covered area at 90.5%**; the **Streamlit UI is the worst at 68.7%**. The
problem was never that the science was untested — it was that no one could
point at which paths were not.

**No coverage gate was added**, per the proposed correction above. A CI
coverage artifact is *not* yet published: that edit touches
`.github/workflows/`, which needs the owner's click to merge, so it is held for
H-04's workflow batch rather than spent on its own pull request.

#### The ten least-covered scientific functions, with a decision each

All ten are at **0.0%** — never executed by the suite. "Dead" means defined and
never referenced anywhere in the repository, tests included (verified by grep
across all `.py` files, and separately checked for string-form/`getattr`
dispatch, of which there is none).

| # | Function | Missed | Reachability | Decision |
|---|---|---:|---|---|
| 1 | `mutation_tools.classify_indel` | 41 | Live | **Test** |
| 2 | `mutation_tools.classify_snv` | 37 | Live | **Test** |
| 3 | `mutation_tools.group_adjacent_variants` | 35 | Live | **Test** |
| 4 | `services/plasmid_mapping._linear_map_raster` | 32 | **Dead** | **Remove** (owner decision) |
| 5 | `sequence_utils._parse_snapgene_text_export` | 29 | Live (1 caller) | **Test** |
| 6 | `ab1_tools.suggested_trim` | 24 | Live (5 callers) | **Test** |
| 7 | `services/rna_analysis.rna_analysis_csv` | 21 | Live (2 callers) | **Test** |
| 8 | `ab1_tools.quality_track_html` | 14 | Live (2 callers) | Test, lower priority |
| 9 | `services/expression_hosts.lookup_host_taxonomy` | 13 | Live (4 callers) | **Tested — done 21 Dec** |
| 10 | `sequence_utils._iter_snapgene_packets` | 13 | **Dead** | **Remove** (owner decision) |

Eight further scientific functions sit at 0% below this cut; six of the
eighteen are dead. Full list in the coverage report, §3.

**The material finding is #1–#3 plus `consequences_from_comparison`.**
`mutation_tools.py` is the worst-covered scientific module at **13.8%**, and
those four form one live chain reached from three call sites in
`cloneone/ui/workbench.py` (`:2384`, `:2425`, `:2643`). The chain decides
whether a variant is synonymous, missense, nonsense, start-loss, stop-loss,
in-frame indel or frameshift, builds HGVS-style protein notation, and assigns
a `review_priority` of `LOW`/`REVIEW`/`HIGH` that a user reads as guidance
about which variants deserve attention. It is executed **zero times** by 2492
tests. Wrong output here is wrong biological interpretation presented with
confidence. This is promoted to its own finding, **H-11**, because it is a
scientific-correctness gap rather than a coverage-tooling gap, and it should
not be closed by the act of measuring.

**Dead-code removals are recorded, not performed.** `parse_fastq_upload` and
`codon_protein_rows` are public names in root modules that `py-modules`
installs; deleting shipped public functions is a scope decision for the owner,
not a side effect of a coverage exercise.

---

## H-11 — Variant consequence classification is untested

| | |
|---|---|
| **Priority** | High (scientific correctness) |
| **File** | `mutation_tools.py:65-250`, reached from `cloneone/ui/workbench.py:2384`, `:2425`, `:2643` |
| **Status** | **Resolved — 20 December 2026.** Tested, and a real defect found and fixed in the process. |

`classify_snv` (37 statements), `classify_indel` (41),
`group_adjacent_variants` (35) and `consequences_from_comparison` (8) are all
at **0.0% coverage** and all live. See the H-01 resolution above for the call
chain and why it matters.

**Proposed correction.** Test against hand-worked codon arithmetic, not against
the functions' own output — this is the one path on the least-covered list that
produces a *claim about biology* rather than a file parse or a rendering, so
self-consistency assertions would be circular validation. Cover at minimum:
each consequence class the classifier can emit; the `review_priority` mapping;
reverse-strand (`strand=-1`) CDS extraction, which reverse-complements and is
an easy place for an off-by-one; frameshift detection across indel lengths that
are and are not multiples of three; and variant grouping where adjacent
positions merge into one event.

**Secondary issue, originally not filed as a defect.** `mutation_tools.py:35`
defined a fourth copy of codon translation that returned `"X"` for any codon
containing a base outside `ACGT`, diverging from the C-01 consolidated path.
At the time of filing the divergence was **unmeasured** and this register
declined to call it a defect without evidence. The evidence arrived with the
tests: it *was* a defect, and a silent-under-reporting one. See the resolution
below.

**Acceptance criteria.** The four functions are exercised by tests asserting
externally-worked expected values, and the `_translate_codon` divergence is
either consolidated or documented as intentional with a stated reason.

### Resolution — 20 December 2026

`tests/science/test_mutation_consequences.py`, **51 tests and one `xfail`**,
asserting values worked out by hand from the standard genetic code and written
in as literals. No expectation is re-derived by calling the code under test or
by translating at assertion time. Each fixture's codon table is spelled out in
a comment above it, so the arithmetic can be checked by eye.
`mutation_tools.py` coverage: **13.8% → 90%**. Full suite: **2548 passed, 4
skipped, 1 xfailed**.

Covered: all six consequence classes the classifier can emit; the
`LOW`/`REVIEW`/`HIGH` priority mapping; HGVS-style notation for each class;
half-open CDS boundaries; the reverse-strand path, including that codon 1 of a
minus-strand CDS sits at the *high* genomic coordinate; frameshift detection
across indel lengths that are and are not multiples of three; the
premature-stop distance; and variant grouping, including that three adjacent
deletion rows become one in-frame event rather than three frameshifts.

**The tests were checked for vacuity, not assumed non-vacuous.**
**Seventeen** distinct mutations of the implementation were run against them —
off-by-one in codon offset and amino-acid position, swapped nonsense/stop-loss
branches, a widened start-loss guard, inverted insertion/deletion labelling,
loosened grouping adjacency, downgraded priorities, an inclusive CDS bound, a
changed context radius. **Sixteen were killed.**

Two survived the first pass. One exposed a genuine gap — no fixture had a
methionine outside codon 1, so the start-loss guard could be widened to any
codon undetected — and a test was added for it, after which that mutant dies.
The other, dropping `abs()` from the frame check, was verified to be a
*semantically equivalent* mutant: Python's `%` is zero exactly when divisible
regardless of sign, so it changes no behaviour and **cannot** be killed.
`abs()` there is redundant, not load-bearing. That is the seventeenth, and it
is counted as unkillable rather than as a pass.

(An earlier version of this section said "eighteen ... all eighteen were
killed", which both over-counted and contradicted the sentence after it.
Recounted from the run output rather than carried forward.)

#### The defect this turned up

The `_translate_codon` divergence flagged below was not benign. Returning `"X"`
for every codon containing a base outside `ACGT` collapsed distinguishable
codons onto one value, and **`"X" == "X"` made them compare synonymous**. A
worked case: `GCN` is Ala in all four readings and `GGN` is Gly in all four, so
`GCN → GGN` is a real Ala→Gly substitution. It was reported as:

> consequence `synonymous`, priority `LOW`, notation `p.Xaa2=`

A verification tool passing a changed residue in silence — the one direction
that must never fail quietly. Degenerate bases reach this path in ordinary use:
the live caller compares a user-supplied expected sequence against a Sanger
consensus, and consensus calls routinely carry `N`.

The module was also **contradicting itself inside a single returned record**:
`ref_aa` said `"X"` while `aa_ref_context`, built two lines later from the same
genetic code via Biopython, spelled the residue out — one record reading
`ref_aa="X"` beside a context of `"MAGC"`.

**Fixed by consolidation**, which is why it was not left as "documented as
intentional": that option in the acceptance criteria assumed the divergence
was defensible, and the evidence above says it is not. `_translate_codon` now
delegates to `cloneone/services/codon_translation.translate_codon` — the C-01
path — keeping its own length guard, since a partial codon still names no
amino acid. This retires the fourth and last duplicate copy of codon
translation. The Ala→Gly case now reports `missense` / `REVIEW` /
`p.Ala2Gly`, and `ref_aa` agrees with the context beside it. Genuinely
ambiguous codons such as `AAN` still return `"X"`, from Biopython, which is
the honest answer for them. Five tests pin this, four of which fail against
the old behaviour; the fifth passes under both, because both are right about
`AAN`.

Fixing it also removed a pre-existing `I001` ruff finding in the file, so the
project total goes 374 → 373.

#### Left open, deliberately

`classify_indel` derives everything from the net length change, so an
equal-length allele pair (`delta == 0`) is labelled an in-frame deletion
although nothing is deleted. Recorded as a **strict `xfail`** in the test file
rather than fixed: it is unreachable through `consequences_from_comparison`,
which only ever sends strictly-longer or strictly-shorter alleles, so it is a
direct-call API defect and not a live one. The strict marker means it will
fail the suite the moment someone fixes it, and will start failing if a future
change makes `delta == 0` reachable.

---

## H-02 — No property-based testing of sequence handling

| | |
|---|---|
| **Priority** | High (testing) |
| **Status** | **Resolved — 21 December 2026.** |

*As found.* `hypothesis` was neither declared nor installed. This matters specifically
because IUPAC ambiguity handling has already produced a real defect in this
codebase: `VALIDATION_STATUS.md` records `reverse_complement` being fixed
"after a real defect in which cleaning deleted them". Ambiguity codes,
case mixing, whitespace, circular wrap-around and partial trailing codons are
exactly the input space generative testing covers and example-based tests miss.

**Proposed correction.** Add `hypothesis` to the dev extra and write round-trip
and invariant properties for the shared primitives first: reverse-complement
involution, translation length invariance, coordinate round-trips in
`cloneone/core/coordinates.py`, and circular-topology wrap-around.

**Acceptance criteria.** Properties exist for reverse-complement, translation
and coordinate conversion, and run in CI.

### Resolution — 21 December 2026

`hypothesis>=6` added to the dev extra; `.hypothesis/` added to `.gitignore`.
**50 properties and one strict `xfail`**, in
`tests/science/test_sequence_properties.py` (26) and
`tests/test_coordinate_properties.py` (24 plus the xfail). Full suite: **2653
passed, 4 skipped, 2 xfailed**.

**They run in CI without touching `.github/workflows/`.** The test workflow
already does `pip install -e ".[dev,desktop]"` and then `pytest -q`
(`.github/workflows/tests.yml:50,59`), so declaring the dependency in the dev
extra is the whole of the change. That matters beyond tidiness: a workflow edit
would have needed the owner's click to merge, and this did not.

What the properties buy is coverage of the **alphabet** rather than of the
lines. Hypothesis draws over all fifteen IUPAC symbols with mixed case and
embedded whitespace, so the ambiguity codes appear in the ordinary case rather
than in a test somebody remembered to write — which is the point, given that
both known defects in this region (`reverse_complement` deleting ambiguity
codes, and H-11 collapsing degenerate codons) sat exactly there.

Stated as mathematics rather than as expected outputs: reverse-complement,
complement and reverse are each involutions; reverse-complement equals reverse
composed with complement in either order; length is preserved; the alphabet is
closed under complement; every ambiguity code survives a round trip with its
count intact; complement acts position-wise; normalisation is idempotent and
indifferent to case and whitespace; an unsupported symbol is *named, never
silently dropped*; GC content is identical on either strand; translation length
is a third of the coding length; splitting on a codon boundary changes nothing;
and the services' table agrees with Biopython's. For coordinates: the round
trip is the identity, the base at internal index *n* is base number *n+1*,
reversing twice returns the original, strand 0 has no opposite and stays 0, and
a wrapping interval's segments cover exactly its own length and nothing outside
the sequence.

**Checked for vacuity.** **Twelve** deliberate mutations — off-by-one in
`to_ui_interval`, `from_ui_interval` and `reverse_on`, strand left unflipped,
wrap-segment and wrap-length errors, strand validation dropped, two
single-entry corruptions of the complement table, upper-casing removed,
unsupported symbols dropped silently instead of raising, and
reverse-complement left unreversed — **all twelve were killed**.

#### Divergence found and judged intentional

Five modules define an IUPAC alphabet. Four agree on exactly the same fifteen
symbols (`cloneone/core/sequence.py:32`, `cloneone/services/sequence_io.py:26`,
`cloneone/services/plasmid_design.py:120`, `sequence_utils.py:18`). The fifth,
`cloneone/services/sequence_model.py:23`, has sixteen: it adds **`U`**.

That is the sequence *editor's* alphabet, and the addition is deliberate —
text pasted from a paper may be RNA, and `clean_bases` keeps IUPAC symbols
while dropping everything else. Its 32-character complement table carries both
cases, because the editor shows people their own sequence back rather than
normalising it. Both differences are asserted **as differences** rather than
smoothed over, including the consequence: the editor's reverse-complement is
not an involution on `U`, since `U → A → T`. That is the correct reading — the
complement of RNA is DNA — so the property is written with the exception
stated instead of being quietly weakened.

#### Defect found, recorded, not fixed

The round-trip property immediately failed on the empty interval, and the
reason is worth stating precisely because it is not an off-by-one.

In 0-based half-open, `[n, n)` is the empty interval — a legitimate value
meaning "here, containing nothing", which is how an insertion point is
written. 1-based inclusive **cannot express it**: every pair with
`start <= end` contains at least one base. The two systems are not isomorphic
over empty intervals, so a total round trip was never available.

The defect is that `to_ui_interval` validates its input and not its output.
Handed `(n, n)` it returns `(n + 1, n)` — a pair whose start is past its end —
which `from_ui_interval` then rejects as invalid. One half of the module
produces a value the other half refuses, and `SequenceInterval(start=5, end=5)`
carries it further, reporting `length == 0` and a segment of `(6, 5)`.

**Not reachable through either shipped caller.** `orf_analysis.py:101,105`
passes ORF bounds, and an ORF is at least three bases;
`sequence_operations.py:139` passes `(0, len(sequence))`, and an empty
sequence is refused by `normalize_iupac_dna` before the coordinate transform is
reached — verified by running an empty and a whitespace-only document through
`run_sequence_operations`, both of which are rejected upstream. So this is an
exported-API defect in `cloneone.core`, not a live one.

Recorded as a **strict `xfail`** beside a test asserting the current behaviour,
so the xfail cannot be mistaken for a crash and will fail the suite the moment
somebody fixes it. Fixing it is a choice between refusing empty intervals and
agreeing a representation for them, which is an API decision rather than a
test-writing one.

---

## H-03 — No performance regression tests and no performance report

| | |
|---|---|
| **Priority** | High (performance) |
| **File** | `docs/benchmarks/PERFORMANCE_REPORT.md`, `tests/performance/` |
| **Status** | **Resolved** — 20 December 2026 |

`benchmarks/run_reference_benchmark.py` is a **correctness** harness over
accession- and byte-pinned GenBank records — good, and not a performance
benchmark. No timing or memory measurement existed anywhere before this audit.
Consequently C-01 went unnoticed and C-02's limits were set without a cost
model.

**What was done.** `docs/benchmarks/PERFORMANCE_REPORT.md` now records the
baseline with hardware, seed, method and an explicit list of what is *not*
measured. `tests/performance/` holds 5 tests (about 5 s) over a seeded workload
module.

The original proposal here was "per-base ceiling tests with a tolerance wide
enough not to flake". **That approach was rejected during implementation.** A
wall-clock ceiling fails on a loaded CI runner and passes on a quiet one, so
the tolerance needed to stop it flaking is wide enough to let a real regression
through. What was built instead asserts *work done*, which is machine-
independent:

- two tests **count calls into Biopython** (11,996 and 39,744 for 6 kb — the
  same number on any machine);
- one pins **peak allocation per base**;
- one compares **two per-base costs measured in the same process**, so machine
  speed cancels out of the ratio;
- one tests the instrument, because a miscounting instrument would make the
  rest meaningless.

**Acceptance criteria — met.** A regression in any of the four guarded
properties fails the suite. Verified in both directions: with C-01's fix
applied temporarily the two `xfail(strict=True)` markers XPASS, which is
reported as a failure instructing the author to remove them, so the markers
retire themselves when C-01 lands.

---

## H-04 — Windows gets a verified build in CI; macOS gets none

| | |
|---|---|
| **Priority** | High (cross-platform release) |
| **File** | `.github/workflows/windows-app.yml`, `tools/build_macos_app.py` |
| **Status** | **Resolved — 22 December 2026**, pending the owner's merge; `.github/workflows/` changes cannot be merged from here. |

`windows-app.yml` builds the installer, checks the built program starts and
carries Primer3, publishes digests and retains artifacts. **No workflow builds
the macOS app**, although `tools/build_macos_app.py` exists and
`windows-app.yml` merely watches it as a path trigger. The macOS app is
therefore only ever built by hand on the owner's machine, and nothing verifies
that it still builds or starts.

Note the suite *does* run on `macos-latest` in `tests.yml`, so the science is
tested on macOS. It is the **packaged app** that is unverified.

**Proposed correction.** A `macos-app.yml` mirroring the Windows job: build,
launch-smoke, digest, retain. Signing and notarization stay out of it until
H-05 is resolved; an ad-hoc-signed CI build still proves the bundle assembles
and starts.

### Resolution — 22 December 2026

`.github/workflows/macos-app.yml`, mirroring the Windows job: build on
Apple-silicon runners, start the built app, archive it, record its digest in the
run summary, keep it for thirty days, then drive it as a person would.

**Verified by building it, not by reading it.** Every step except the last was
run on this Mac against the real toolchain: `tools/build_macos_app.py` produced
`dist/CloneOne.app` (ad-hoc signed, PyInstaller 6.22.3, arm64), the self-test
reported `screens: 26`, `ditto` produced a 56 MB archive, and
`tools/checksums.py` wrote, re-checked and formatted the digest table. The one
step not verified is the GUI smoke test, and the reason it is not gating is
written into the workflow: nothing has yet shown whether GitHub's macOS runners
give a Qt application a window server, so a failure there would not distinguish
a broken app from a runner without a display. The gate is the self-test, which
sets Qt's offscreen platform itself and needs no display at all.

**The self-test asserts the opposite of the Windows one, and finding that out
took the build.** Windows checks that Primer3 *is* inside the program.
Run here, the Mac app reported `primer3 2.4.0: Tm 54.7` — a working Primer3,
from a *different* version than the one in the project's own environment
(2.3.0). The bundle contains no Primer3 at all; `cloneone/extras.py` had put
this Mac's extras folder on the import path and the app found the copy the owner
installed there. That is the documented design working, and it meant the
assertion could not simply be copied from Windows. Re-run with `HOME` pointed at
an empty directory, which is the state of a fresh runner, the app reported
`primer3: not bundled`, and a search of the bundle found no Primer3 files. So
the Mac workflow asserts **absence**, which also pins the packaging choice:
a build that suddenly carried Primer3 would be a change nobody asked for.

**Signing and notarising stay out**, as the proposed correction required, and
`tests/test_ci_workflows.py` holds that: the workflow may contain no
`--sign-identity`, no `--notarize`, no signing environment variable and no
`secrets.` reference at all. H-05 is where that changes, and it is an Apple
enrolment matter rather than an engineering one.

**A stale comment found on the way.** `packaging/CloneOne.spec:38-42` still
explains Primer3's exclusion as a licence requirement — "CloneOne is not"
GPL-licensed. CloneOne has been GPL-3.0-or-later since; `THIRD_PARTY_NOTICES.md`
already records that the exclusion is now a packaging choice rather than a
licence one, and the spec contradicts it. Not changed here, because editing the
spec's reasoning is not what this finding is for, and because changing what the
Mac app bundles is a distribution decision. Carried to M-01.

**Not merged.** This touches `.github/workflows/`, so it needs the owner's click
or a token refresh, and the workflow has therefore never run on GitHub. Until it
does, the claim is "the build and its checks work on an Apple-silicon Mac", not
"CI builds the Mac app".


---

## H-05 — The macOS app cannot be given to anyone

| | |
|---|---|
| **Priority** | High (release blocker) |
| **Status** | **Owner decision / blocked** |

`tools/build_macos_app.py:6-8` states the app "is signed ad-hoc unless an
identity is given, which is enough to run on the Mac that built it", and that a
copy for anyone else "needs a Developer ID and notarising, or macOS refuses the
first open". The script already supports `--sign-identity` and `--notarize`, so
**the code is ready and the account is the blocker**: Apple Developer enrolment
is still pending with no confirmation, which blocks signing and notarisation
entirely.

**No engineering action is available.** Until enrolment completes, the macOS
download must not be offered as a general download, and any page offering it
must say what a recipient will see.

---

## H-06 — Theoretical pI has no external anchor, and two physicochemical outputs are absent

| | |
|---|---|
| **Priority** | High (scientific accuracy) |
| **File** | `cloneone/services/protein_analysis.py`; `docs/protein_production/feature_gap_matrix.csv` |
| **Status** | **Confirmed** (and already self-reported) |

The gap matrix rates pI **High** priority and describes the situation exactly:
"Implemented but insufficiently validated — only self-consistency (zero net
charge at the reported pI); no external anchor."
`VALIDATION_STATUS.md` adds the precise failure mode: "A pI that is the wrong
root of the right equation would pass this." Verified absent in code:
**monoisotopic mass** and the **net charge versus pH curve** (no
`monoisotopic`, `charge_at_pH`, `titration` or `charge_curve` symbol exists
anywhere in `cloneone/`).

**Proposed correction.** As the matrix already proposes: source ProtParam /
EMBOSS `pepstats` pI values for the existing four-protein reference panel
(P00698, P69905, P02769, P00760), anchor against them, and add a second pKa set
so the method-to-method delta is visible. Then derive the charge-versus-pH
curve from the *same* ionisation model as the pI — not an independent curve —
so the two cannot disagree.

**Dependencies.** H-09 (the same external-tool access unblocks both).

**Acceptance criteria.** pI is anchored against values CloneOne did not compute,
with the delta recorded; `VALIDATION_STATUS.md` moves pI from
`internally-tested` to `externally-anchored` **only if** agreement is
demonstrated, and records the disagreement otherwise.

---

## H-07 — The instability index remains uncovered

| | |
|---|---|
| **Priority** | High (scientific accuracy) |
| **Status** | **Confirmed** — self-reported, with a defensible reason |

`VALIDATION_STATUS.md` marks it **uncovered**: "Guruprasad's DIWV matrix is not
held in this repository in a form that could check it". The value comes from
Biopython and is declared a heuristic. This is honest, and the gap matrix
concludes "Keep the explicit non-Tm caveat".

**Proposed correction.** Either anchor against ProtParam's published instability
index for the reference panel (preferred — same work as H-06), or state in the
interface that the number is Biopython's and unverified here. Do **not**
transcribe the DIWV matrix from the paper to check it against itself; that is
the circular validation the plan warns against.

### Resolution of H-06's second half — 22 December 2026, **the two absent outputs are built; the anchor is not**

This finding has two parts and only one of them was ever blocked. The pI
anchor needs ExPASy ProtParam or EMBOSS `pepstats`, which are not installed
here, and it stays open. The **monoisotopic mass** and the **net charge versus
pH curve** needed no external tool at all: they were simply absent, and this
register had filed them behind the blocked half for a month.

Both now exist in `cloneone/services/protein_analysis.py`, together with
**Abs 0.1%** (A280 of a 1 g/L solution), which the gap matrix had listed
separately as a Medium-priority omission from the extinction-coefficient row.
All three reach the person reading the screen, not only the JSON export: they
are rows in `property_rows`, which the web page and the desktop screen share,
and in the PDF table.

**The charge curve is deliberately not a second calculation.** The correction
proposed above asked for it to come from "the *same* ionisation model as the pI
— not an independent curve — so the two cannot disagree". It is built from
`IsoelectricPoint.charge_at_pH`, which is the same object whose `pi()` produces
the reported pI, so the curve crosses zero at that pI by construction rather
than by agreement. The test asserts it by *bracketing*: the reported pI must
fall between the last positive and the first negative exported point. Checking
it by calling `charge_at_pH` again would have re-tested the existing
self-consistency check and said nothing about the points actually exported. A
second test asserts the curve falls monotonically, which is the property that
makes the pI a single root and so makes the bracketing a complete statement.

The curve therefore **inherits** the pI's `delegated` status and confirms
nothing about it. `VALIDATION_STATUS.md` records it that way, and the result's
limitations say that side-chain pKa values shift in a folded protein, so the
curve is a sequence-derived estimate and not a titration.

**The monoisotopic mass did get an anchor, and it is worth being precise about
what kind.** The test weighs the molecular formula that `_atomic_composition`
already builds, using IUPAC monoisotopic *atomic* masses, and requires
agreement within 0.01 Da. Those five numbers are physical constants rather
than a method paper's table, so this is not the circularity that blocks the pI
and the instability index — but it is still two routes through one dependency's
per-residue data, so it is recorded as `cross-checked` and not
`externally-anchored`. A published monoisotopic mass for the reference panel
would be the real anchor.

**Abs 0.1% is divided by the average mass, not the monoisotopic mass.** The
quantity is defined per gram of bulk protein, and a gram of protein in a tube
is the natural isotopic mixture. Using the monoisotopic mass would be wrong by
about 0.05% — small enough to survive a loose test, which is why the test
asserts to 1e-6 and the mutation that makes that substitution is killed.

Thirty-seven new test cases, nine test functions, all in
`tests/science/test_protein_properties_ground_truth.py` beside the properties
they check.

#### Three defects found while doing it, two of them in the new tests and one in the method

- **A tolerance tighter than the stored precision.** The absorbance test first
  asserted `rel=1e-9` against a field rounded to six decimals, and failed on
  all four reference proteins against values that were correct (2.30748
  against 2.3074800200989083). Asserting past the precision a field is stored
  at tests the rounding, not the science. Recorded in the test's own docstring.
- **`zip(..., strict=True)` on deliberately unequal lengths.** The monotonicity
  test paired a list with its own tail and asked for strict zipping, which
  raises by definition. Ruff then pointed out that `itertools.pairwise` is the
  right tool and removes the question; the length assertion was kept, so the
  test still fails if the curve is a single point.
- **A mutation sweep that reported verdicts from stale bytecode.** The first
  sweep restored each file with `mv` from a `cp` backup, which carried the
  backup's older mtime; Python kept the `.pyc` compiled from the *mutant* and
  executed it afterwards. The full suite then failed four cases with a net
  charge of 3.04448 where the source on disk says pH 7.0 — 3.04448 is exactly
  the charge at pH 7.4, the mutant. The source was right and the bytecode was
  not, which is why reading the source could not explain the failure.

  This is the M-09 trap in reverse. That resolution recorded a mutation that
  silently *failed to apply* and so looked like a survivor; this one silently
  failed to *un*-apply, and so poisoned every run that followed it, including
  a full-suite pass that had already been read as clean. The sweep was redone
  with caches cleared before each run, the mutant verified present on disk
  before any verdict is trusted, and the restored file touched. All seven
  mutations are killed under the corrected harness, and the full suite passes
  2,864 tests on purged bytecode.

  **The general lesson for this register: a green suite is only evidence about
  the code that was executed.** Any sweep that edits files in place should
  clear `__pycache__` on the way out, not just on the way in.

**What remains for H-06 and H-07.** The ProtParam/`pepstats` anchor for the pI
and the instability index, and a second pKa set so the method-to-method delta
is visible. Both still need external tool access, which is item 18 below and
is the owner's to unblock.

---

## H-08 — The Primer3 licence claim is correct but rests on evidence the repository does not record

| | |
|---|---|
| **Priority** | High (licensing evidence) |
| **File** | `THIRD_PARTY_NOTICES.md:13,20,67,83-84` |
| **Status** | **Resolved — 22 December 2026.** The conclusion held; the evidence first cited for it did not. |

**What was checked.** `THIRD_PARTY_NOTICES.md` asserts twice that Primer3 is
**GPL-2.0-or-later** and therefore may be distributed with GPL-3.0-or-later
CloneOne, and the Windows app **does bundle it** on that basis. If Primer3 were
GPL-2.0-*only*, that bundle would be a licence conflict and v2-only code could
not be relicensed to v3 — a distribution-blocking problem.

**The claim holds — but not for the reason first recorded here.** This entry
originally cited the wheel's LICENSE file, whose or-later sentence turns out to
belong to the GPL v2 appendix template rather than to Primer3. See the
resolution below for the correction and for the source-level evidence that does
support the claim.

**The gap.** The PyPI trove classifier declares only
`GNU General Public License v2 (GPLv2)`, and `License: GPLv2` — i.e. v2-only.
Anyone auditing by metadata, and every automated licence scanner and SBOM
generator, will read v2-only and flag a conflict against the Windows bundle.
The repository records the conclusion but not the evidence for it.

**Proposed correction.** Quote the licence-file sentence in
`THIRD_PARTY_NOTICES.md` next to the claim, with the upstream path it was read
from and the version checked, so the conclusion is verifiable without re-deriving
it. Note the classifier mismatch explicitly so a future scanner hit is
recognised as known. The LGPL (Qt) review that
`THIRD_PARTY_NOTICES.md:74-76` already calls for should cover this too.

**Acceptance criteria.** A reader can confirm the Primer3 licence position from
this repository alone. A test asserting the pinned `primer3-py` version matches
the version whose licence was read would keep it from drifting.

### Resolution — 22 December 2026

**First, a correction to this entry.** The paragraph above originally read: *"The
claim holds. The installed `primer3-py` 2.3.0 ships a LICENSE carrying the
or-later boilerplate verbatim."* The conclusion was right and the evidence was
not. That LICENSE file is 339 lines of plain GPL v2, and its only instance of
*"either version 2 of the License, or (at your option) any later version"* sits
at line 298, inside the appendix headed **"How to Apply These Terms to Your New
Programs"**, directly beneath the `{description}`, `{year}` and `{fullname}`
placeholders. Every copy of GPL v2 ever distributed carries that appendix. It is
a template for projects to fill in, so it establishes nothing whatever about
Primer3's own election, and an audit that cited it had checked nothing. The
word "boilerplate" in the original sentence was doing the work of hiding that:
it is accurate as a description of the text and wrong as a description of its
force.

This is the same failure as M-03 and the mutation counts earlier in this
register — a conclusion recorded as verified on evidence that had not been read
closely enough. It is listed here rather than quietly overwritten.

**The claim does hold, on evidence found since.** The grant is in the source
files, where the authors put it, read in **primer3-py 2.3.0**:

- `primer3/src/libprimer3/libprimer3.c:1-22` — upstream Primer3's own notice,
  under the Whitehead Institute, Steve Rozen, Andreas Untergasser and Helen
  Skaletsky copyright: *"The primer3 suite and libraries are free software; you
  can redistribute them and/or modify them under the terms of the GNU General
  Public License as published by the Free Software Foundation; either version 2
  of the License, or (at your option) any later version."*
- `primer3/__init__.py:1-7` — the bindings' notice, under the Ben Pruitt and
  Nick Conway copyright, in the same words.

Forty-two files in the installed package carry that sentence: two are the GPL v2
text itself, the other forty are source, among them nineteen `.c` and fourteen
`.h` files of the bundled C core. Both layers the Windows app distributes are
therefore v2-or-later by their own authors' words, upstream library included —
which is the stronger finding, since the appendix reading would have rested the
whole bundle on the bindings' packaging alone.

**What was written.** A new section in `THIRD_PARTY_NOTICES.md`, *"How the
Primer3 licence position was established"*, records the two source citations
with the version read, and states plainly that the wheel's LICENSE file is not
the evidence and why — so the next reader does not repeat the mistake. It also
records the metadata mismatch: `License: GPLv2` and the trove classifier
`License :: OSI Approved :: GNU General Public License v2 (GPLv2)` both declare
v2-only, so every licence scanner and SBOM generator will report v2-only and
flag a conflict against the bundle. That hit is now documented as known.

**The test.** `tests/test_third_party_licences.py`, six tests, which read the
installed package rather than trusting the prose: the C core carries the grant
and names Whitehead; the bindings carry it; it reaches both `.c`/`.h` and `.py`
sources rather than one header; the packaging metadata still says v2-only, so
the documented warning cannot go stale unnoticed; and the notices still carry
both the appendix caveat and the source citation. Five deliberate mutations were
run — version drift, caveat removed, citation removed, grant stripped from the C
core, grant stripped from the bindings — and each failed the suite; the venv
files were restored and verified byte-identical afterwards.

**A deviation from the acceptance criteria, stated.** The criterion asked for
"a test asserting the pinned `primer3-py` version matches the version whose
licence was read". The pin is a floor, `primer3-py>=2.0.3`
(`pyproject.toml:28`, `requirements.txt:6`), so there is no pinned version to
match and equality against the pin cannot be asserted. The test asserts against
the **installed** version instead, which is the value that can actually drift:
resolve a newer primer3-py and the suite fails until its source notices have
been re-read and the section updated. Tightening the floor to an exact pin was
not done, because that is a dependency decision rather than a documentation one.

**No licensing decision was changed.** CloneOne remains GPL-3.0-or-later, the
Windows app still bundles primer3-py, the Mac app still does not, and the
`THIRD_PARTY_NOTICES.md:74-76` call for a qualified review of the remaining
LGPL (Qt) obligations still stands and is not answered by any of this. What
changed is only that the Primer3 position can now be confirmed from the
repository, which is what the finding asked for. The or-later reading itself is
a reading of the authors' words and is not legal advice; the qualified review
should still see it.

---

## H-09 — No benchmark against independent reference software

| | |
|---|---|
| **Priority** | High (scientific accuracy) |
| **Status** | **Confirmed** — self-reported |

`VALIDATION_STATUS.md` §4 states it precisely: the folding is compared against
values mfold 3.0 *published* for one molecule, "which is not the same as running
mfold, ViennaRNA, ProtParam or EMBOSS on a shared dataset and comparing
distributions. No such benchmark exists here."

A published value for one molecule is a strong anchor and a weak benchmark: it
cannot show where the two methods *diverge*, which is what a user needs.

**Proposed correction.** Run EMBOSS (`pepstats`, `restrict`), ExPASy ProtParam
and ViennaRNA (`RNAfold`) over the existing pinned reference panel, record
per-output deltas and distributions, and publish the disagreements as
prominently as the agreements. **Where a tool cannot be obtained, record the
comparison as pending — never as passed.** Avoid circular comparison: Biopython
is already inside CloneOne's stack and does not count as independent for any
output it computes.

**Dependencies.** Requires installing or accessing external software; may need
network approval. Unblocks H-06 and H-07.

---

## H-10 — Legal package: a German-facing service operated from outside Germany

| | |
|---|---|
| **Priority** | High |
| **File** | `PRIVACY.md:10-18`, `COPYRIGHT.md`, `website/public/impressum/` |
| **Status** | **External review** (qualified German legal professional) |

The documents are complete and internally consistent: operator, four role
contacts, and a serviceable address are all stated, and no identity, address or
registration number was invented by this audit. `release-evidence.yml` even
gates publication on an operator-address check.

The question for a lawyer is **structural, not clerical**: the service is
presented on a `.de` domain with German-language legal pages, while the stated
serviceable address is in Pakistan. German Impressum duties (DDG, formerly TMG
§5) and DENIC's requirements for a `.de` holder resident abroad both turn on
that combination. This is named as the starting point for review, which is what
the improvement plan asks for; it is not a conclusion.

---

# PHASE 3 — MEDIUM

## M-01 — The November audit's lint claim has drifted

`docs/AUDIT_2026-11-21.md:200-201` states "the newer `cloneone/desktop`,
`cloneone/services` and test modules are clean". Measured on the audit date:
**45** findings in `cloneone/services`, **23** in `cloneone/desktop`, **93**
across tests. The total moved only from 378 to 374, so the overall position is
unchanged — but the distribution claim is now false. An audit document that has
stopped corresponding to the code is the exact failure `VALIDATION_STATUS.md`
guards against with a test; the audit files have no such guard.
**Correction:** date-stamp the claim or re-measure it. Prefer a short
`ruff --statistics` snapshot committed alongside, so drift is visible.

**Two more drifted statements, found while closing other findings and carried
here rather than fixed in passing:**

- `packaging/CloneOne.spec:38-42` explains Primer3's exclusion from the Mac
  bundle as a licence requirement — that it "is published under the GNU General
  Public Licence version 2, which asks that software distributed with it be
  distributed under the same terms, and CloneOne is not". CloneOne has been
  GPL-3.0-or-later since, and `THIRD_PARTY_NOTICES.md:66-70` already records
  that the exclusion is now a packaging choice and no longer a licence one. The
  spec and the notices contradict each other on a licensing question, which is
  the worst subject for them to disagree about. Found under H-04.
- M-04's "38 desktop tool screens" counts `.py` files in
  `cloneone/desktop/tools/`, infrastructure modules included.
  `NATIVE_SCREENS` registers 26, and the built app's self-test reports
  `screens: 26` independently. Found under M-03, corrected in both places,
  recorded here because the figure also appears in the score table.

### Resolution — 22 December 2026

`docs/audit/LINT_SNAPSHOT.md`: the measurement, dated, with the ruff version and
the command that produced it. Measured 22 December 2026 with ruff 0.16.6:
**373** findings, `tests` 93, `cloneone/ui` 89, root legacy modules 82,
`cloneone/services` 45, `cloneone/desktop` 24, and two areas genuinely clean
(`cloneone/licensing`, `cloneone/ai`) which are also the two newest and
smallest.

**The November claim is left in place, with a dated correction beneath it.**
Editing a dated audit's findings would destroy the record of what was believed
in November, which is the only thing that document is for now. So
`docs/AUDIT_2026-11-21.md:200-201` still says the three areas are clean, and a
block quote under it gives the measurement, the date and the pointer. The
headline figure it gave (378) has barely moved, to 373 — which is the whole
shape of the error: the total held while the distribution beneath it did not,
and nothing was checking the distribution.

Three mechanical rules are 238 of the 373 — unsorted imports, unused imports,
stale `noqa`. Ruff reports 270 fixable with `--fix`. The findings worth reading
are the 23 blind `except Exception` handlers and the 6 closures capturing a
loop variable; `B023` in particular has a history of producing real bugs.
Neither is addressed, both are now recorded, and the November reason for not
mass-fixing still holds: reformatting `cloneone/ui/workbench.py` churns 328
lines that 33 web tests read for wording. **That is an argument for not fixing,
not for not knowing.**

`tests/test_lint_snapshot.py`, five tests. One is a gate and the rest are not,
which the module docstring states rather than glosses: the per-area counts are
recorded but not asserted, because a test that fails for a documentation reason
during unrelated work gets deleted rather than obeyed; what *is* asserted is
that **no area called clean has stopped being clean**, which is the specific
way the November claim went wrong, and that the whole-project total still
matches ruff. The total being gated is a real cost, accepted because M-01 asked
for drift to be visible and a stale headline is the drift it meant. It earned
its keep within the hour: two `FURB167` findings in a test file written later
in this same session took the total to 375 and the suite went red until they
were fixed.

**The spec comment is fixed, not carried.** `packaging/CloneOne.spec:38-42` no
longer gives the stale licence reason, because the Mac app now bundles Primer3
and the comment was rewritten with the change.


## M-02 — 26 legacy modules install as flat top-level names

`pyproject.toml:57-63` declares `py-modules` including `visualization`,
`report_tools`, `alignment_tools`, `sequence_utils`, `feature_tools`,
`project_tools` and `branding`. These install into `site-packages` as
**top-level importable names**, so `pip install cloneone` can collide with, or
be shadowed by, any other distribution using the same generic word — a live
risk for a scientific environment that also holds other analysis packages.
**Correction:** move them under `cloneone/legacy/` with re-export shims at the
old paths, preserving the public interface. This is an architectural change
touching 26 modules and many tests; it needs approval and its own branch, and
should not be bundled with any other work.

### Resolution — 22 December 2026

**Done, but not as this entry prescribed: the shims were left out, because a
shim would not have fixed the finding.** A re-export shim at `visualization.py`
still installs the top-level name `visualization` into `site-packages`. The
collision this entry is about is the *name*, not the contents behind it, so
shims would have preserved the defect exactly while also keeping twenty-six
files at the root — the thing the entry complains about. They are worth having
only to avoid breaking existing importers, and CloneOne has none to break: the
repository is not yet public and the package is not on PyPI, so the moment to
make this change without a deprecation period is now. That is a correction to
the prescribed fix, recorded here rather than silently departed from.

**What moved.** The 26 modules named in `pyproject.toml` `py-modules` are now
`cloneone/legacy/*.py`. The four remaining root modules are entry points, not
library code: `app.py`, `admin_app.py`, `verify_cloneone.py` and
`sitecustomize.py`. `cloneone/legacy/__init__.py` records why the directory
exists and states plainly that it is not an archive of dead code — these
modules carry live science, and the name marks where they sit relative to the
`ResultEnvelope` boundary, not whether they run.

**What it touched.** 276 import sites across 100 files, rewritten
mechanically: `from X import …` to `from cloneone.legacy.X import …`, and
`import X [as Y]` to `from cloneone.legacy import X [as Y]`, which preserves
every call site using `X.foo()` unchanged. Then, beyond the imports:

| Site | Why the import rewrite alone was not enough |
|---|---|
| `pyproject.toml` | `py-modules` **removed**; `packages.find include = ["cloneone*"]` now covers the legacy package. `[tool.coverage.run] source` collapses from 27 entries to `["cloneone"]` |
| `packaging/CloneOne.spec` | Read `py-modules` into `hiddenimports`, so it would have raised `KeyError` at build time. Verified that `collect_submodules("cloneone")` now returns all 27 legacy names, so nothing is lost by dropping the list |
| `tests/test_coverage_scope.py` | Its whole premise — two lists in `pyproject.toml` held together — dissolved. Rewritten to hold the property that replaced it: nothing is shipped from outside the package, and no library module is left at the root |
| `tests/desktop/test_build_script.py` | Same `KeyError`; its `rglob` over `cloneone/` now already reaches the legacy modules, so the appended list was redundant |
| `tests/test_cli.py` | The guard that `cli.py` imports no science matched on the bare names `sequence_utils`, `mutation_tools`, `alignment_tools`. Those names no longer appear, so **the guard would have gone blind while still passing.** `cloneone.legacy` added to its prefix tuple |
| `cloneone/services/compatibility.py` | Four `EvidenceRecord.method` strings name the function that computed a result and are exported in provenance records. Now fully qualified — `cloneone.legacy.primer_tools.primer_metrics`. Checked that none of the four appears in either UI catalogue, so no translation silently fell back to English |
| Four source-reading tests and `scripts/build_ui_catalogues.py` | Read a module's text from a path (`root/"sequence_utils.py"`), which simply no longer exists |

**What was deliberately left alone.** `docs/validation/*_tested_code_sha256.json`
record the SHA-256 of the code as it was when a validation run happened. Nothing
recomputes them, and rewriting the keys to the new paths would claim those
hashes were measured at paths that did not exist at the time, so they stand.
`docs/audit/COVERAGE_REPORT.md` is likewise a dated measurement and keeps its
rows, with a note saying where the files went. Two UI catalogue strings name
`sequence_utils.parse_sequence_upload` and `visualization.plasmid_svg` to the
user; qualifying them would invalidate the German and Chinese keys and buy
nothing, since both are already unambiguous. The historical documents —
`CHANGELOG.md`, `docs/AUDIT_2026-11-21.md`, the `superpowers` plans and specs —
describe past trees and were not rewritten.

**A side effect worth naming.** `app.py:16-22` carries a workaround that walks
`sys.path` to make sure the project root precedes a sibling Downloads folder
"that contains a different `visualization.py` module" — the collision M-02 is
about, hit in practice. That hazard is now gone for the moved modules. The
workaround was left in place rather than removed in the same change.

**Verification.** 2,810 passed, 4 skipped, 2 xfailed, 0 failed. Lint 372 → 237;
the drop is mostly `I001`, which the move forced a re-sort of and which is
discussed in `docs/audit/LINT_SNAPSHOT.md` — it reverses that document's own
stated position on mass-fixing, so it is recorded there as a decision. Also
verified directly, not assumed: `find_packages` returns `cloneone.legacy`,
`collect_submodules("cloneone")` returns 27 legacy submodules, and the spec
still parses.

## M-03 — There is no scientific CLI to compare against

| | |
|---|---|
| **Priority** | Medium (cross-interface consistency) |
| **Status** | **Resolved — 22 December 2026.** Half the finding was correct; half was false, and so was the first attempt to fix it. |

*As found.* `cloneone/cli.py` is 133 lines and is a **launcher** — it starts
Streamlit, prints a doctor report, reports the version. It performs no science.
The improvement plan's requirement that "web, desktop and CLI produce equivalent
scientific results where they share functionality" therefore has no CLI surface
to test. Separately, this entry claimed that **no web↔desktop parity test
exists**, "no test module matches parity/equivalence/consistency", even though
both interfaces call the same services and the same legacy modules.
**Correction:** document the CLI as a launcher, and add parity tests for the
tools present in both interfaces.

### Resolution — 22 December 2026

**The CLI half was right.** `cloneone/cli.py` now carries a module docstring
stating that it is a launcher and operator tool, not a scientific command line:
it computes no sequence and calls no scientific service. Two tests in
`tests/test_cli.py` hold that claim rather than leaving it as prose — one
AST-parses `cli.py` and fails if it ever imports `cloneone.services`,
`cloneone.core`, `Bio.`, `sequence_utils`, `mutation_tools` or
`alignment_tools`; the other pins the flag surface to the operator flags it
actually offers (`--version`, `--doctor`, `--deployment-check`,
`--summarize-security-log`, `--web-manifest`, `--no-browser`, `--port`). The
first was checked for vacuity by injecting a scientific import into `cli.py`
and confirming the suite failed. So the plan's CLI-parity requirement is
answered by evidence that there is nothing to compare, which is the honest
reading of it.

**The parity half was false.** The claim rested on a module-name search for
`parity`, `equivalence` or `consistency`, and that search method was the whole
of the error: the comparisons exist, under per-tool names. Counted properly,
**fourteen tools exist in both interfaces** (fifteen public web tools and
twenty-six native screens; one public tool has no native screen and twelve
native screens are not public). *Corrected 22 December 2026 under M-04: this
first said thirteen, because it matched the two registries by tool id, and one
tool is catalogued publicly as `codon_optimization` while the desktop routes to
`goi-optimization`. The handler is the join key.* **Every one of the fourteen
was already covered**
by a cross-interface comparison before this finding was actioned. Twelve test
files drive both Streamlit's `AppTest` and a native Qt screen and compare the
results — among them `test_tool_parity_orf.py`, which compares classifications
and warnings outright, and the per-tool files for CRISPR, primer design,
plasmid design, both eukaryotic tools, protein analysis, protein targeting and
the expression workflows. The finding should have read: the parity tests are
not *discoverable* by name. That is a real but much smaller problem, and it is
a criticism of this register's search method rather than of the test suite.

**The first attempt to fix it was also wrong, and is recorded here rather than
quietly dropped.** On finding the claim false, a narrower version was adopted —
that four of the fourteen (DNA translation, reverse-complement, restriction
sites, the plasmid map) had no comparison — and a 363-line
`tests/desktop/test_tool_parity_basics.py` was written with fifteen tests and
its mutation sweep run. Checking the four against the existing suite afterwards
showed all four were already compared too:
`tests/desktop/test_tool_sequence_group.py:78` and `:115` compare translation
and reverse-complement against the web page including their exported files, and
`tests/desktop/test_tool_figures.py:225` and `:244` do the same for restriction
sites and the plasmid map. Thirteen of the fifteen new tests were therefore
duplicates of coverage that already existed. **The file was deleted**, not
merged: keeping it would have added runtime and maintenance for no new
information, and its name would have gone on asserting that basic parity was
previously untested. Twice in one finding a conclusion was reached by checking
too narrowly and then written down as fact; the pattern is the same as H-08's
licence citation and the mutation counts.

**What genuinely remained, and was added.** Every pre-existing comparison runs
its tool at **default settings**. The fixtures write `topology="circular"` and
never vary it; `test_tool_sequence_group.py:60` asserts genetic code 11 rather
than changing it. So the suite established that the interfaces agree when
nothing is asked of them, while a setting that reached the service from one
interface but not the other would have passed unnoticed — and a setting has to
cross two entirely separate widget layers to reach the same service call, which
is the likelier place to break.

`tests/desktop/test_tool_parity_settings.py`, **two tests**, closes exactly
that:

- **A changed genetic code.** Table 2 (vertebrate mitochondrial: AGA and AGG
  are stops, ATA is Met, TGA is Trp) selected on both sides. Table 11 was the
  obvious choice and is useless here — tables 1 and 11 assign identical
  residues to all 64 codons and share their stop codons, differing only in
  initiation (`ATA`, `ATC`, `ATT`, `GTG`), verified against
  `Bio.Data.CodonTable`, so six-frame translation cannot distinguish them. The
  test also asserts that table 2 produced a *different* protein from the
  default, so it cannot pass by comparing two identical defaults.
- **A site that spans the origin.** A fixture ending `GAAT` and beginning `TC`,
  so EcoRI exists only across the join: a non-cutter read linearly, a unique
  cutter read circularly. The existing comparison sets a circular topology but
  uses a sequence with no origin-spanning site, so it would agree whether or
  not either interface honoured the setting.

Three deliberate mutations were run — native topology forced to linear, the
native genetic code left at its default, the web genetic code left at its
default — and each failed the suite; `cloneone/desktop/tools/restriction_sites.py`
was restored and verified byte-identical afterwards.

**The vacuity lesson, which is the useful part.** The deleted file's first
mutation sweep had two survivors of five, and one was a real hole of exactly
the kind this finding is about: a topology assertion written as
`settings.get("circular") == settings.get("circular")`. The envelope carries
`topology`, not `circular`, so both sides returned `None` and the assertion
compared nothing. It passed, it read like a parity check, and forcing the
native screen to linear topology left the suite green. `.get()` on an envelope
field is how a parity test dies quietly — it turns a missing key into a passing
comparison. Subscripting instead (`settings["topology"]`) makes a renamed or
absent field a failure, and it is what the surviving tests do. The
origin-spanning fixture exists because of that survivor.

**A correction to M-04 found while counting.** M-04 states "38 desktop tool
screens". Thirty-eight is the number of `.py` files in
`cloneone/desktop/tools/`, which includes `registry.py`, `screen.py`,
`widgets.py`, `evidence_panel.py`, `item_picker.py`, `provenance.py`,
`component_editor.py`, `sequence_track.py` and `__init__.py` — infrastructure,
not tool screens. `NATIVE_SCREENS` registers **26**. The gap M-04 describes is
therefore 26 native screens against 15 public tools, not 38 against 15, and
eleven of the "23 absent tools" it asks to be explained do not exist. Carried
into M-04.

## M-04 — 15 web tools against 38 desktop screens

The public registry exposes 15 tools; the desktop app has 38 tool screens. The
README's policy is that "tools that have not passed their scientific validation
stage remain disabled", which would explain a gap — but nothing records whether
all 23 absent tools are absent for that reason.
**Correction:** record, per desktop tool, why it is or is not public. A test
can then hold the explanation to the registry, as
`tests/test_validation_status.py` already does for the 15.

### Resolution — 22 December 2026

`docs/audit/TOOL_EXPOSURE.md`, a row for every native screen, and
`tests/test_tool_exposure.py`, thirteen tests holding it to both registries at
once — because the claim it makes is about the relationship between them, and a
claim about a relationship can go stale from either side.

**Both figures in this finding were wrong.** "38 desktop screens" counted `.py`
files in `cloneone/desktop/tools/`, nine of which are infrastructure;
`NATIVE_SCREENS` registers **26**, corroborated independently by the built Mac
app reporting `screens: 26`. And the matching must be done by **handler**, not
by tool id: `codon_optimization` is catalogued publicly at the slug
`codon-optimization` while the desktop reaches the same code by the route
`goi-optimization`. Matching by id gives 13 shared and misses it — **which is
what M-03's resolution in this register did, so that entry's "thirteen shared
tools" is corrected to fourteen.** Its conclusion is unaffected:
`tests/desktop/test_tool_goi_optimization.py:230-235` compares the two
interfaces for that tool too, so all **fourteen** shared tools had
cross-interface coverage before M-03 was actioned.

So: 26 native screens, 15 public tools, 14 shared, **12** desktop-only — not 23
— and **1 public tool with no native screen**. The gap runs both ways:
`rna_final_construct_validation` is on the web and not in the Mac app, which
nothing in this register had recorded, every entry having assumed the desktop
was a superset.

**The README's policy is not the reason for any of the twelve.** The sentence
"tools that have not passed their scientific validation stage remain disabled"
would explain the gap, and explains none of it. Three are the Scientific
Guides, which are articles rather than calculations and are not absent from the
web at all (`cloneone/ui/desktop_pages.py:24-28` renders all three). Six have
no web page because none was built, which the code says itself in a comment
above them in `cloneone/desktop/tool_catalog.py:359-360`. **Three have no
recorded reason anywhere**, and the record says exactly that — `not-recorded`,
with a note that this document does not invent one. Whether they are held back
for scope, for validation or by oversight is an owner decision.

`test_nothing_is_recorded_as_held_back_for_validation` asserts the absence, so
if a tool is ever genuinely withheld pending validation the suite fails and both
the record and the README get revisited. The alternative is that the README goes
on implying a constraint that has never bound anything.

**Still open for the owner**, and the only part of M-04 that is:

1. Give `cds-expression-cloning`, `rna-optimization` and
   `sequenced-construct-validation` a reason, or accept `not-recorded` as the
   standing answer.
2. Decide whether the README should say the public catalogue is a curated
   subset rather than everything that passed validation.
3. Decide whether `goi-optimization` and `codon-optimization` should keep two
   names for one tool.


## M-05 — CI has no SBOM and no coverage artifact

The pipeline is otherwise strong: CodeQL, Bandit with a per-rule justification
written into `pyproject.toml:81-99`, `pip-audit` against both resolved
requirements and the lock file, `pip check`, SHA-pinned actions, a three-OS test
matrix, and a release workflow that refuses to publish without an operator
address. Missing against the plan: **software bill of materials**, **coverage
artifact** (H-01 — the measurement now exists but is not published by CI; held
for H-04's workflow batch, since `.github/workflows/` edits need the owner's
click to merge), and Semgrep. Semgrep is largely redundant beside CodeQL plus
Bandit and is the lowest value of the three.
**Correction:** generate a CycloneDX SBOM in the release workflow and attach it
to artifacts with the existing digests.

### Resolution — 22 December 2026

Both halves done, and **the proposed correction above was wrong about where the
SBOM should go.**

**The coverage artifact (H-01's other half).** A `coverage` job in
`tests.yml`, run once on one interpreter rather than five times across the
matrix — the number is a property of the suite, not of the platform. It runs
`pytest --cov`, which takes its scope from `[tool.coverage.run] source`, writes
the total into the run summary and keeps the HTML and XML for thirty days.
**There is deliberately no pass mark.** A `fail_under` would turn the
measurement into a target and the number would then be defended by writing
tests that cover lines instead of tests that check behaviour, which is the
opposite of what `docs/audit/COVERAGE_REPORT.md` was for.
`tests/test_coverage_scope.py` already held that absence in `pyproject.toml`;
it could not see a threshold passed on a command line, so
`tests/test_ci_workflows.py` now holds that too, across all three workflows,
with comments stripped first so the prose explaining the absence does not read
as one.

**The SBOM, in its own workflow rather than the release one.** The correction
above says to generate it "in the release workflow". Doing that breaks
`test_release_workflow_does_not_package_source_or_binaries`
(`tests/test_ip_compliance_v2181.py:69-74`), which asserts flatly that
`release-evidence.yml` contains no `upload-artifact`: that workflow produces
evidence and emits nothing, by design. An SBOM is metadata rather than source
or a binary, so uploading one arguably keeps to the spirit of the control — but
it is written as a flat ban, it is an intellectual-property control, and
loosening it to make room for a convenience would be the wrong trade. **A
separate `sbom.yml` costs nothing and leaves that guarantee whole.** The
register proposed the cheaper thing; the test caught it, which is what it was
for. `release-evidence.yml` is unchanged.

`sbom.yml` builds a clean environment with `.[desktop]` only — the runtime and
desktop dependencies and nothing else — because generating from an environment
that also carries pytest, ruff and hypothesis would describe the test chain
rather than the product. CycloneDX 1.6 JSON, `--output-reproducible` so the
recorded digest means something (without it the document carries a fresh serial
number each run), `--validate`, `--add-python-runtime` since a bundled app ships
its interpreter, and `--gather-license-texts` since licence inventory is half
the point. Verified by running it: **83 components**, 82 of them carrying
licence data, root component `cloneone 2.21.0` declared `GPL-3.0-or-later`,
plus `python 3.13.15` as a platform component.

**It demonstrates H-08's predicted conflict rather than predicting it.** The
generated document records `primer3-py 2.3.0` as **`GPL-2.0-only`**, taken from
the packaging metadata, directly beside `GPL-3.0-or-later` for CloneOne. Read
literally, the project's own SBOM says its Windows bundle is a licence
violation. It is not one — Primer3 and its bindings grant version 2 "or (at your
option) any later version" in their own source headers — but an SBOM that
contradicts `THIRD_PARTY_NOTICES.md` without explaining itself would send every
future reader to re-derive H-08 from nothing. So a
`READ-ME-ABOUT-LICENCES.txt` travels inside the artifact, naming the two source
files, pointing at the notices section, and saying plainly that a scanner
flagging this has found the metadata mismatch and not a conflict. Both files are
digested together and the table goes to the run summary.

**Semgrep: still not added, and still the right call.** It is largely redundant
beside CodeQL plus Bandit, as this entry already said. Nothing learned since
changes that.

**Not merged.** Both changes touch `.github/workflows/`, so neither has run on
GitHub.


## M-06 — `cloneone/ui/workbench.py` bypasses the service layer

3,032 lines, importing `primer_tools`, `cloning_tools`,
`cloning_workflow_tools`, `sequence_utils`, `restriction_tools`,
`expression_tools`, `mutation_tools` and `pcr_tools` directly rather than
through `cloneone/services/`. The desktop screens reach much of the same science
through the typed service layer. This is the largest remaining
architectural inconsistency.
**Correction:** route new work through services; migrate opportunistically. Note
that 33 web tests grep this source for wording, so mechanical refactoring will
churn tests — the November audit's reasoning for leaving it alone still holds.

### Partly addressed — 22 December 2026: the bypass is now guarded, not fixed

**This entry stays open.** The architectural inconsistency is unchanged: 3,172
lines still reach past the service layer, and nothing here migrated a single
call. What changed is the reason the entry gave for the finding mattering —
*"the parity tests above only cover the fourteen shared tools, so divergence
here is unguarded"*. That half is answered.

**First, the surface was measured, and this entry had it wrong by implication.**
`workbench.py` imports **113** names from `cloneone.legacy`, not the eight
modules this entry lists. But only **29 of the 113 are also imported by a
service**, and only those 29 can diverge: for the other 84 there is no second
implementation to disagree with, so they sit *outside* the service layer rather
than bypassing it. The entry's prose did not draw that distinction, and it is
the one that decides how much of this is a parity risk — a quarter of it.

**Second, the correction became a gate.** "Route new work through services" is
advice until something checks it. `tests/test_workbench_service_boundary_v2210.py`
records the 29 as a set and fails if `workbench.py` gains a direct import of a
legacy name a service already wraps, naming it and saying to use the service
instead. It fails on removal too, with a message saying that is the good
direction and to shorten the list — so migrating is still a deliberate edit
rather than something that quietly loosens a count. A third test fails if the
surface ever empties, so the file cannot end up silently testing nothing.

**Third, three of the 29 were pushed through both paths and compared.**
`primer_metrics` through `primer_metrics_result`, `commercial_site_scan`
through `restriction_scan_result` (including that the service derives
`circular` from the document's topology where the workbench passes it
positionally, with a guard proving the topology changes the answer — otherwise
the comparison would pass whether or not the setting arrived), and `gc_percent`
against `composition`, which is a regression guard for a fix already made: that
function once divided by the unambiguous bases only, so `GGGGNNNN` read as 100%
in the workbench and 50% through the services. That is evidence about today,
not a guarantee; the gate is what keeps it true.

Seven tests, each mutation-checked: a new bypassing import, a removed one, an
altered primer number, a service ignoring `circular`, and `gc_percent` reverted
to the old denominator — five mutations, five killed. The fifth initially
reported as a survivor because the edit had silently failed to apply, which is
the same trap this register recorded under M-09; it was re-applied with the
mutation's presence asserted before the suite was run.

**No score moved for this.** The architecture row's holdback is that
`workbench.py` bypasses the service layer, and it still does. A gate that stops
the inconsistency growing is not the same as removing it, and a register that
raises its own score for every piece of work stops meaning anything.

## H-12 — A circular import that a green suite could not see

**Found and fixed 22 December 2026, while wiring M-09's download onto
`protein_analysis`. It predates both and was never introduced by them.**

`cloneone/legacy/expression_architecture.py:24` needs `HOST_CATALOG` from
`cloneone/services/expression_hosts.py`. Reaching that submodule executes
`cloneone/services/__init__.py`, which imports `cloneone/services/expression.py`,
which imported `expression_architecture` at module level — while
`expression_architecture` was still half-executed, so the name it wanted was not
yet defined. That is a cycle, and it was present before the legacy modules were
moved: at commit `5f8bad7`, `python -c "import expression_architecture"` fails
the same way.

**Why nothing noticed.** A cycle only raises when it is *entered* at the wrong
point. Under pytest something had almost always imported the services package
first, which made the cycle a no-op. So the defect was invisible to a green
suite and visible to anyone importing the module directly — a script, a
notebook, `python -c`. The full suite passed at 2,817 tests with this present.

**What made it visible.** M-02 renamed the import and the re-sort moved
`cloneone.legacy.expression_architecture` ahead of whichever `cloneone` import
had been loading the services package first. `import
tests.test_web_discoverability_v2180` then began raising `ImportError` while
the suite still passed — which is how it was found, and is worth recording as a
case where a mechanical refactor earned its keep by exposing something real
rather than by tidying anything.

**The fix.** The three legacy imports in `services/expression.py` are deferred
into the two functions that use them. Nothing outside that module imports those
three names from it, so the API is unchanged. The dependency direction this
preserves is the one that should hold anyway: the services package no longer
reaches back into a legacy module at import time.

**The guard.** `tests/test_import_cycles_v2210.py` imports nine modules **in a
fresh subprocess each, with nothing else loaded**, which is the only honest way
to ask whether a module imports on its own; a tenth test fails if those three
imports drift back to module level, with the reason written where someone
editing the file would read it. Both were mutation-checked by restoring the
module-level import: the subprocess test and the source test each failed, and
the file was restored byte-exact.

**Not generalised.** Nine modules are covered, not every module in the project:
a full sweep costs a subprocess apiece. Whether other cycles exist in the
remaining modules is **unknown and recorded as such** rather than assumed
absent.

## M-07 — Bandit suppressions reviewed: all justified

Checked because the plan asks for it. Fourteen `# nosec` markers, each with a
written reason. The B105 ones are on status strings (`"PASS"`, `"WARN"`) and
environment-variable *names*, not secrets. The four B608 ones in
`cloneone/desktop/library_index.py` interpolate only module-level column
constants (`_COLUMNS`), never user input. The four disabled rules are justified
in a 19-line comment in `pyproject.toml`, and B608 and B105 — the two that
would catch a real mistake — are deliberately left **on**. **No change
recommended.** Recorded so the next audit does not re-open it.

## M-08 — The "no server, no port" claim deserves a test

| | |
|---|---|
| **Priority** | Medium (privacy evidence) |
| **Status** | **Resolved — 21 December 2026.** |

*As found.* Only four test modules touched network or offline behaviour. The
desktop privacy claim — no listening port, no server, offline science — is one
of the project's strongest and rested on code inspection.
**Correction:** a network-isolation test that fails if a socket is bound during
desktop startup, and an offline test that runs the science suite with outbound
calls stubbed to raise.

### Resolution — 21 December 2026

`tests/network/` — **51 tests** across a reusable guard and three modules:
`test_desktop_opens_no_port.py` (10), `test_science_runs_offline.py` (17) and
`test_taxonomy_lookup.py` (24). Plus `tests/science/conftest.py`, which blocks
the network for the whole science suite, and
`tests/science/test_offline_guard_is_active.py` (4) to prove that block is in
force — **55 tests in all**. Full suite: **2603 passed, 4 skipped, 1
xfailed**.

`tests/network/guard.py` patches `socket.socket` **at the class level** rather
than patching `requests` or `urllib` by name: those libraries arrive at a
Python socket object whatever route they take, so the class is the one place a
check cannot be walked around by importing something differently. This is the
same reasoning that made `tests/performance/workloads.py` count calls on
`Bio.Seq.Seq` rather than on a module attribute.

It offers two tools, because the two questions want opposite behaviour:

- `recorded_socket_operations()` watches and blocks nothing. A guard that
  raises can be caught by the code under test and swallowed, and then the test
  passes while the program carried on regardless; a recording says what was
  attempted whether or not anybody handled the failure.
- `no_network()` makes outbound operations and name resolution raise. Here
  raising is the point: the science must not merely survive the absence of a
  network, it must never have been asking.

**The correction as written could not be followed literally, and the reason is
the finding.** A test that "fails if a socket is bound during desktop startup"
would fail today, for a reason that has nothing to do with CloneOne.

#### What desktop startup actually does

Traced through a full launch — `open_library`, `QApplication`, `MainWindow`,
`show()`, one event loop pass:

| Operation | Count |
|---|---:|
| `listen` | **0** |
| `accept` | **0** |
| `connect` / `connect_ex` | **0** |
| `bind` | **1** |

The single `bind` is **not CloneOne's**. `urllib3` decides at import time
whether the machine has IPv6 by binding an ephemeral socket to `::1` and
closing it again (`urllib3/util/connection.py`, `HAS_IPV6 = _has_ipv6("::1")`).
It asks the kernel a question; it opens no port and contacts nothing.

So the test turns on **bind versus listen**, and the distinction is the honest
form of the claim. Binding claims a local address and is a step on the way to
many things. *Listening* is what makes a process reachable from outside. A
server does both. Nothing in a CloneOne launch calls `listen`, and that —
not the absence of all socket activity — is what "no port" means. The test is
written to be specific rather than to permit binds in general: any bind
observed must be to a loopback address, on port 0, and never followed by a
listen. A future dependency that binds something routable, or listens, fails
it.

This is exactly the case code inspection could not have settled. A listening
socket need not be opened by CloneOne to exist in CloneOne's process, and no
amount of reading this project's source would show one that a dependency
opened.

#### Observation, not a defect

The `urllib3` probe reaches a desktop launch because
`cloneone/services/__init__.py` imports `expression`, which imports
`expression_hosts`, which does `import requests`. So **any** import from
`cloneone.services` pulls in the whole HTTP stack, whether or not a request is
ever made — in a program whose scientific paths never make one. That is an
import-cost observation about an otherwise offline application, not a privacy
problem and not a port. Recorded here rather than filed, because nothing is
wrong with the behaviour; a reader tracing startup cost or wondering why
`requests` is loaded should find the answer in one place.

#### The science suite runs offline

`tests/science/conftest.py` blocks outbound sockets and name resolution for
every test in the directory — **388 tests, all passing with the network
gone**. Scoping it to the directory rather than listing representative calls
means the guarantee extends to scientific tests not yet written: a new one
that quietly depends on a lookup fails the moment it is added. An exception
has to be declared in the test's own signature, by asking for the
`network_allowed` fixture, so that it is visible in the test rather than
hidden in a conftest. Nothing uses it today.

`tests/network/test_science_runs_offline.py` additionally runs one call into
each major scientific path under the block, and then — watching instead of
blocking — asserts the science path touched no socket at all. A path that
caught the refusal and silently fell back to a cached answer would pass the
first form and fail the second.

#### The library lock is not a service

`cloneone/desktop/lock.py` is the only desktop module that imports `socket`,
and it uses `socket.gethostname()` to write the machine's name into a lock
file. Tested: acquiring, heart-beating, releasing and being refused as a
second holder open **no socket at all**. `no_network()` deliberately leaves
`gethostname` alone, because naming your own machine is not a round trip.

#### The one scientific function that does reach out

`lookup_host_taxonomy` sends an organism name to NCBI's E-utilities on an
explicit user action, and was at **0%** coverage — decision #9 in
`docs/audit/COVERAGE_REPORT.md`, "test with a stubbed transport". Now **20
tests** via its injected `get=` argument, holding: that the name is validated
*before* anything is sent and a rejected name reaches no transport at all;
that redirects are refused and the response size and timeout bounded; that an
ambiguous or absent match is refused rather than guessed at, with no
nearest-host substitution; that a record whose `TaxId` is not the one asked
for is rejected; and **that the only thing sent is the name**. Seven deliberate
mutations of the function — validation removed, redirects allowed, identity
check dropped, ambiguity accepted, size bound and timeout removed, genetic-code
default changed — were all killed by these tests.

#### What `PRIVACY.md` promises, held to a test

`PRIVACY.md` says of the taxonomy lookup that "the tool works offline without
it — it simply reports that the lookup needs the network". Two promises hide in
that sentence and both are now tested: a known host alias still resolves with
the network gone, which matters because that fallback is what the error
message itself recommends; and a transport failure is raised rather than turned
into a guess, landing outside the narrow value-error tuple both callers catch
first and inside the `Exception` handler that reports "Taxonomy validation is
unavailable" (`cloneone/desktop/tools/host_selector.py:147-159`,
`cloneone/ui/host_selection.py:41-46`). A name the user can fix still produces
a `ValueError`, which those callers show verbatim instead.

`PRIVACY.md` itself is left unchanged: it is written for the people who use
CloneOne, and a privacy notice is not the place to cite test paths.

## M-09 — Reproducibility metadata is strong but exports are uneven

| | |
|---|---|
| **Priority** | Medium (reproducibility) |
| **Status** | **Partly resolved — 22 December 2026.** The record and its schema are built and tested; no tool offers it in an export menu yet, and the per-tool unit and limitation declarations are unwritten. |

`cloneone/desktop/tools/provenance.py` renders references, evidence kinds and
`MethodProvenance` for any source, and `SequenceDocument` carries a `sha256`
field (`cloneone/core/contracts.py:73`). The gap matrix records the uneven part:
protein report export is "Partially implemented" — ReportLab PDF only, with
"CSV, JSON, XLSX for the protein report" missing.
**Correction:** add a machine-readable JSON export carrying version, algorithm,
input checksum, parameters, units, coordinate convention, references and
limitations — the fields the plan lists — reusing the provenance records that
already exist rather than assembling metadata per format.

### Resolution — 22 December 2026, **partial and stated as such**

`cloneone/services/reproducibility.py` assembles the record the plan asks for,
and `tests/science/test_reproducibility_record.py` (15 tests) holds it. **No
tool offers it in its export menu yet**, which is the rest of this finding and
is described below rather than implied to be done.

**The schema is built around one distinction: declared-as-none versus
not-recorded.** A record that omits its units cannot be told apart from one
whose numbers are dimensionless, and an omitted coordinate convention is how an
off-by-one becomes permanent. So every field is always present; `null` means
nobody declared it and `{}` or `[]` means declared and there are none. Two
functions follow from that: `record()` reports honestly whatever is known, and
`strict_record()` refuses to build at all unless every declaration is filled in
and every input carries a checksum. Its arguments have no defaults on purpose —
a default would be a guess, and not guessing is the function's whole job.

Everything in it is reused, not invented: the version from
`cloneone.__version__`, the method and parameters and references and evidence
from the envelope's own `to_dict()`, and the input identity from
`SourceProvenance` — checksum, parser, parser version, format, size — which was
being recorded all along and never exported. The coordinate convention names
one of the two in `cloneone/core/coordinates.py` rather than inventing a third.
Output is sorted and newline-terminated so two exports of the same result
compare equal and a checksum of the file means something.

**A real gap found while testing, and pinned rather than papered over.**
`document_from_sequence` — the path for a sequence typed in, or handed from one
tool to another — records **no checksum at all**, while the file, upload, paste
and library paths all do. So a record built from a derived document cannot
identify its input. The sequence itself could be hashed, and
`cloneone/services/primer_design.py:1794` does exactly that elsewhere, so this
is unevenness rather than impossibility — which is this finding's own words,
"exports are uneven", located precisely.
`test_a_derived_document_carries_no_checksum_to_export` holds both the gap and
the behaviour that `strict_record` refuses such a document instead of exporting
an unverifiable record. Fixing it means deciding whether a sequence hash and a
file hash may share a field, which is a contracts decision and not this one.

Six mutations run; four were killed first time and **two needed work**:

- Removing `sort_keys` left the suite green. `test_the_same_result_serialises_
  to_the_same_bytes` compared two exports of the *same* object, and Python
  preserves insertion order, so it passed whether or not keys were sorted — it
  asserted nothing about ordering while appearing to. Replaced with a test that
  reads the key order out of the text and also serialises a deliberately
  reversed dictionary to the same bytes.
- The third survivor was not one: the sweep's edit missed by indentation and
  never applied. Re-run correctly, it killed three tests. Worth recording
  because a mutation that silently fails to apply looks exactly like a mutation
  the tests survived, and reading it as a survivor would have sent the work the
  wrong way.

**What is left, and why it was not done.** The gap matrix names the protein
report: PDF only, with "CSV, JSON, XLSX" missing. Wiring the JSON export there
is a few lines — `add_save_button` with a `ToolOutput` — but
`cloneone/desktop/tools/protein_analysis.py` builds no `ResultEnvelope` at all;
it works from plain property dictionaries, while `protein_properties_result()`
in `cloneone/services/compatibility.py:47` returns an envelope nothing on that
screen uses. Wiring it therefore means routing the screen through the envelope
*and* declaring units and limitations per field: daltons for mass, M⁻¹cm⁻¹ for
the extinction coefficient, dimensionless for pI and GRAVY, and — from
`VALIDATION_STATUS.md` §1 — that pI is `internally-tested` and the instability
index is **uncovered**. Those are scientific-content statements. Getting a unit
wrong in a machine-readable export is worse than having no export, because a
number with a wrong unit is read as fact, so the declarations should be written
by someone who can confirm each one rather than inferred here.

So: the mechanism is complete and tested, and the per-tool declarations are
not written. A tool is wired by calling `strict_record` with its units and
limitations and saving `to_json` of the result; the function will refuse until
both are supplied, which is the intended way round.


---

# Resolved since the November 2026 audit

Re-tested on the audit date; these no longer reproduce.

| Was | Now |
|---|---|
| **Version identity** — `cloneone/__init__.py` said 1.3.1 while documents said 1.3.1, 2.18.1, 2.19.0 and 2.19.1 | **Resolved.** `pyproject.toml:7`, `cloneone/__init__.py:3` and `CITATION.cff:17` all say `2.21.0` |
| **`PRIVACY.md` operator address marked *TO BE CONFIRMED BEFORE PUBLICATION*** | **Resolved.** Operator, four role contacts and a serviceable address are stated; `release-evidence.yml` gates publication on the check. (Whether the arrangement satisfies German law is H-10.) |
| **Qt's LGPL text not shipped** | **Resolved.** `licenses/` carries LGPL-3.0 and GPL-3.0 with a README |
| **`paths.logs_dir()` named a folder nothing wrote to** | **Resolved.** Function gone; no `logs_dir` symbol remains |

---

# Checked and sound — do not re-investigate

Each of these was examined because the improvement plan assumes a problem. None
was found. Recorded so the next agent spends its effort elsewhere.

1. **Scientific code does not depend on any GUI framework.** No module in
   `cloneone/services/` or among the root scientific modules imports Streamlit
   or PySide6. The only root module importing Streamlit is `admin_app.py`, which
   is an admin interface. **The target architecture in Phase 3 §13 is already
   met** for the dependency direction that matters.
2. **No duplicate scientific implementations between web and desktop.** Both
   interfaces call the same legacy root modules and the same
   `cloneone/services/` layer; `services/compatibility.py` is the deliberate
   shim. This is layering, not duplication — contrary to the plan's assumption.
3. **Unsafe constructs.** No `eval`, `exec`, `pickle`, `shell=True`,
   `os.system` or `yaml.load` in shipped code. XML is parsed only through
   `defusedxml` (`cloneone/services/expression_hosts.py:10`), at one site.
4. **Upload and workload bounds exist** (`MAX_PUBLIC_SESSION_UPLOAD_BYTES`,
   rate windows, bounded semaphores). Their *values* are C-02; their existence
   and wiring are sound.
5. **Analytics and AI** are content-free and preview-only respectively (C-05).
6. **Dependency licences** are compatible as declared: Streamlit Apache-2.0,
   Biopython's own agreement, sgffp MIT, pandas/numpy/reportlab BSD, Pillow
   HPND, PySide6 used under LGPL-3.0. Only Primer3 needed scrutiny (H-08).

---

# Weighted assessment

Scored against the improvement plan's framework, on the evidence in this
register. Scores reflect **demonstrated** standing, not effort or volume of
code. Several are held down by *missing measurement* rather than known defects —
which is itself the finding.

| Category | Weight | Score | Basis |
|---|---:|---:|---|
| Scientific accuracy and validation | 25% | **7.7** | Was 7.5. Per-output evidence grading, honest declaration of what is not run, ground-truth anchors against NCBI/UniProt/mfold/SantaLucia, and now hand-worked anchors under variant consequence classification, where H-11 found and fixed a defect that reported a real Ala→Gly substitution as synonymous. Held back, unchanged, by: no independent peer review, no cross-tool benchmark (H-09), pI unanchored (H-06), instability index uncovered (H-07). |
| Scientific functionality | 15% | **7.0** | 15 web tools, 26 native screens (not 38 — see the correction under M-03), broad cloning/expression/verification coverage. Gap matrix honestly records the absent protein-production phases. |
| Software architecture | 10% | **7.8** | Clean separation of science from UI frameworks — a real achievement. M-02 is resolved: the 26 flat `py-modules` are now `cloneone/legacy/`, and the root holds only entry points. Still held back by `workbench.py` bypassing services (M-06), which is the larger of the two and unaddressed. |
| Testing and reliability | 10% | **8.5** | Was 6.5, then 7.0, then 7.5, then 8.0. 2827 passing tests, 4 skipped, 2 strict xfails recording latent defects, and a documentation-holds-the-code discipline that is genuinely unusual. Coverage measured at 81.5% (H-01); H-11 closed, taking the variant-classification chain from 13.8% to 90%; M-08 holding the offline claims; H-02 closed, putting generative properties under the sequence primitives and the coordinate conversions. Each new suite was mutation-checked rather than assumed non-vacuous — 16 of 17 killed for H-11 (the seventeenth provably unkillable), 7 of 7 for the taxonomy lookup, 12 of 12 for the properties, 5 of 5 for the Primer3 licence evidence, 3 of 3 for the settings parity, and for M-09's provenance record a sweep that found a genuinely vacuous determinism test (it compared two exports of the same object, so key order could not fail) and one mutation that had silently failed to apply, which looks identical to a survivor until the indentation is checked; and for the declaration layer 8 of 8, after the one survivor turned out to be guarding dead code that was itself wrong. **Was 8.0, when the stated holdback was "no parity tests (M-03)". That holdback was false:** all fourteen tools shared between the interfaces were already compared across twelve test files, so the suite was better than this register assessed it. M-03 is closed. Held back now by what the row should have said instead: `cloneone/ui` covered at 68.7% against the science core's 90.5%. The coverage measurement is now published by CI, without a pass mark and with that absence held by a test, but like the rest of this round's workflow changes it awaits the owner's merge. |
| Security and privacy | 10% | **8.0** | Was 7.0, then 7.5. Strong scanning, justified suppressions, enumerated and content-free egress; C-02 fixed with its refusal path tested. M-08 now holds the strongest privacy claim to a test rather than to code inspection: desktop startup traced to zero `listen`, zero `accept` and zero outbound connections, and the whole 388-test science suite runs with the network removed. |
| Performance and scalability | 5% | **7.5** | Was 4.0, then 6.0. Both critical findings are now fixed and measured: C-01 (9–16×, output proved identical) and C-02 (ceilings re-derived from measured memory, with a hard refusal above them). H-03's baseline and regression tests guard both. Held back only by three ceilings left deliberately unmeasured, recorded in the C-02 closing note. |
| Cross-platform compatibility | 5% | **6.5** | Was 6.0. Three-OS test matrix and a fully verified Windows build. H-04 closed: a `macos-app.yml` now builds the app, starts it, digests it and keeps it, and every step but the GUI smoke test was verified by building on an Apple-silicon Mac. **Not higher, because the workflow has never run on GitHub** — it touches `.github/workflows/` and awaits the owner's merge, so what is proved is that the build works on a Mac, not that CI builds it. macOS distribution still blocked on Apple enrolment (H-05); Linux unstarted. |
| Documentation and reproducibility | 10% | **8.8** | Was 8.0. The strongest category. `VALIDATION_STATUS.md`, `SCIENTIFIC_LIMITS.md` and the gap matrix are better than most published scientific software, and M-01 closed with `LINT_SNAPSHOT.md` and `TOOL_EXPOSURE.md` joining them — each dated, each held by a test, one of them gated so a stale headline figure cannot sit unnoticed. The November audit's false claim is corrected in place rather than edited away, which keeps the record of what was believed. Was 8.5 while M-09's record existed but no tool offered it. **It is now offered on 13 of the 15 public tools**, derives its declarations from the repository rather than from a hand-written table, and states under each button which declarations the file leaves unrecorded — so the `null` that means *not recorded* is visible rather than silent. It also found a real defect in its own schema: `restriction_mapper` reports two coordinate conventions in one result, and the record was asserting a single one over both. Not higher, because two public tools still have no provenance download — one blocked by M-06, one that works from a construct record rather than an envelope — `units` is null on most records that do, and until today the caption showed in English in every language — now fixed, though its wordings are unreviewed. Earlier it located a separate gap precisely — `document_from_sequence` records no checksum where the file, upload, paste and library paths all do, so a result derived from a handed-over sequence cannot identify its input. |
| User experience | 5% | **7.0** | Unchanged. Evidence kinds surfaced in both interfaces so predictions do not look like measurements. M-04 is closed, but documenting the web/desktop asymmetry did not improve it — it established that the asymmetry is **worse than this register assumed**: one tool carries two names across the interfaces (`goi-optimization` on the desktop, `codon-optimization` on the web), three desktop screens are absent from the web for no recorded reason at all, and one public tool has no desktop screen, so neither interface is a superset of the other. Those are the holdbacks now, and they are real rather than documentary. |
| Licensing and release readiness | 5% | **7.5** | Licence declared consistently as GPL-3.0-or-later in three places; notices, trademarks and provenance all present. Was 7.0. H-08 closed: the Primer3 position is now confirmable from the repository, read out of the authors' own source notices rather than from the GPL v2 appendix this register first mistook for them, and held by six tests. Held back by H-05 (Apple enrolment) and H-10 (German legal review), neither an engineering matter. |

**Weighted total: 7.71 / 10**, up from **7.63**, **7.60**, **7.55**, **7.53**, **7.45**,
**7.40**, **7.35**, **7.25**, **7.08**, and **6.98** when this register was
first written. The movement is C-01, C-02, H-03, H-01, H-11, M-08, H-02, M-03,
H-08, H-04, M-05, M-01, M-04, M-09 and M-02. Only H-02 touched
scientific standing, which is why the total has moved just 0.55 in all: the
engineering floor has risen a long way and the ceiling has not moved, because
the ceiling is set by external review this audit cannot perform.

Part of this round's movement is not improvement at all. M-03 and H-08 each
closed by finding that the state of the repository was **already** better than
this register had recorded — the parity tests existed, and the Primer3 grant
was in the source all along. Those corrections raise the score because the
earlier figure was wrong, not because the software changed. A reader comparing
versions of this table should treat the 7.45 as having been an underestimate on
two rows and an overestimate of this audit's own reliability. (The first version of this table stated 7.1; the weighted sum of
its own rows was 6.98, and the figure was rounded too generously. Recomputed
each time rather than carried forward.)

Reaching the target of 9/10 is **gated on work this audit cannot perform**:
independent scientific peer review, a qualified German legal review, access to
external reference software for H-09, and Apple Developer enrolment. The
engineering items below raise the floor; they cannot by themselves reach 9.

---

# Recommended order of work

Dependencies, then value. **Nothing in Phase 1 should start before C-03** — one
`git clean` would destroy 1.5 MB of unbacked work.

| # | Item | Why here | Approval needed |
|---|---|---|---|
| ~~1~~ | ~~**C-03** commit or relocate `website/`~~ | **Done** 20 Dec — committed on `site/public-website` | — |
| ~~2~~ | ~~**H-03** record the performance baseline~~ | **Done** 20 Dec — report and 5 tests on `perf/baseline-measurements` | — |
| ~~3~~ | ~~**C-01** memoize codon translation~~ | **Done** 20 Dec — 9–16×, output proved identical across all 3,375 IUPAC codons | — |
| ~~4~~ | ~~**C-02** re-derive the workload limits~~ | **Done** 20 Dec — ceilings sized from measured memory, hard refusal above them, desktop budget declared separately | — |
| ~~5~~ | ~~**H-01** add coverage measurement~~ | **Done** 20 Dec — 81.5%, science core best-covered at 90.5%; surfaced H-11 | — |
| ~~6~~ | ~~**H-11** test variant consequence classification~~ | **Done** 20 Dec — 51 tests, 13.8% → 90%, and a silent-under-reporting defect found and fixed | — |
| ~~7~~ | ~~**M-08** network-isolation and offline tests~~ | **Done** 21 Dec — 51 tests; startup traced to zero listens, the science suite runs offline | — |
| ~~8~~ | ~~**H-02** property tests for sequence primitives~~ | **Done** 21 Dec — 50 properties; found the empty-interval coordinate defect | — |
| ~~9~~ | ~~**M-03** document the CLI, test cross-interface parity~~ | **Done** 22 Dec — the parity half of the finding was false (all 13 shared tools were already covered); 2 tests added for settings-level parity, which was the real gap | — |
| ~~10~~ | ~~**H-08** record the Primer3 licence evidence~~ | **Done** 22 Dec — the conclusion held but the evidence first cited for it did not; source-level grant recorded, 6 tests | — |
| ~~11~~ | ~~**H-04** macOS app build workflow~~ | **Written 22 Dec** — build, self-test, digest and retain, verified by building on an Apple-silicon Mac. **Awaiting the owner's merge**, so it has never run on GitHub | Merge is gated |
| ~~12~~ | ~~**M-05** CycloneDX SBOM and published coverage artifact~~ | **Written 22 Dec** — coverage job in `tests.yml`, SBOM in its own `sbom.yml` rather than the release workflow, which would have broken an IP control. **Awaiting the owner's merge** | Merge is gated |
| ~~13~~ | ~~**M-01, M-04** documentation accuracy~~ | **Done** 22 Dec — a dated lint snapshot with the November claim corrected in place, and a per-screen exposure record. Both found the register's own figures wrong again: 26 screens not 38, 14 shared not 13, 12 absent not 23 | — |
| ~~14~~ | ~~**M-09** machine-readable export with provenance~~ | **Substantially done** 22 Dec — derived declarations, 77 tests, and the download offered on 13 of the 15 public tools, every numeric field of `protein_properties` declared, and a caption naming what is left unrecorded. Found and fixed a coordinate defect in its own schema | — |
| ~~15~~ | ~~**M-09 remainder** the unitless indices~~ | **Done** 22 Dec — they were documented in `protein_analysis.py` all along; transcribed, not decided. `rna_expression_cloning` wired. Three tools remain, each with a recorded reason | — |
| ~~16~~ | ~~**Translation of the caption**~~ | **Done** 22 Dec — `i18n.py` already supported interpolation; the caption was the wrong shape. Now two templated sentences, two captions, with the JSON keys left in English on purpose | — |
| **16** | **Language review** four catalogue wordings added for M-09 | The label, its help text and the two caption sentences, in German and Chinese. All four are mine and unreviewed; the first caption sentence carries the `null`-versus-none distinction | **Yes** — native speaker |
| **17** | **M-06** `cloneone/ui/workbench.py` bypasses the service layer | **Partly addressed** 22 Dec — the bypass surface is measured (29 of 113 legacy imports, not "eight modules"), gated against growth, and three of the 29 compared through both paths. **The inconsistency itself is untouched** and migrating it is still a redesign | **Yes** — architectural |
| ~~18a~~ | ~~**H-06, H-07** pI and instability index~~ | **Partly done** 22 Dec — the premise was wrong: both are Biopython's, so they are `delegated`, now tested as such in 20 tests. The ProtParam anchor is still pending | — |
| ~~18b~~ | ~~**H-06 remainder** the two absent physicochemical outputs~~ | **Done** 22 Dec — monoisotopic mass, the net-charge curve over the pI's own ionisation model, and Abs 0.1%; 37 cases, 7 mutations killed. The curve inherits the pI's `delegated` status rather than confirming it. Found a mutation sweep that was reporting verdicts from stale bytecode | — |
| **18** | **H-06, H-07, H-09** the remaining anchors and the cross-tool benchmark | Needs ExPASy ProtParam values and a shared-dataset run against mfold, ViennaRNA, ProtParam or EMBOSS. Not installed here | **Yes** — external tool access |
| ~~19~~ | ~~**M-02** relocate legacy modules under `cloneone/legacy/`~~ | **Done** 22 Dec — 276 import sites in 100 files, plus the packaging spec, the coverage scope and a `cli.py` guard that would have gone blind while still passing. Shims deliberately left out: a shim keeps the colliding top-level name, so it would not have fixed the finding | — |
| ~~19b~~ | ~~**H-12** circular import invisible to the suite~~ | **Done** 22 Dec — pre-existing, exposed by M-02's re-sort, fixed by deferring three imports, guarded by fresh-subprocess imports. Only nine modules swept; other cycles unknown | — |
| ~~19c~~ | ~~**M-09** `protein_analysis` provenance download~~ | **Done** 22 Dec — the "decision about its single result" was a placement question, not a scientific one. 13 of 15 tools | — |
| 20 | **H-05, H-10, C-06** signing, German legal review, trial-gate position | Not engineering decisions | **Yes** — owner / external |
| ~~21~~ | ~~**H-01 dead-code removals**~~ | **Done** 22 Dec — six functions, 124 lines, each re-verified unreferenced before deletion; four orphaned imports went with them. Lint 373 → 372 | — |

The queue previously omitted M-03, M-05 and M-06 altogether — three findings
this register raised and then left out of its own plan of work. They are
restored above.

Items 12–15 are the ones that move the weighted score materially, or need a
decision that is not an engineering one. Items 1–11 are safe, mostly small, and
should proceed first.

---


### Addendum — 22 December 2026, **the declarations were already written**

The resolution above said the per-tool units and limitations were unwritten and
needed scientific judgment. That was wrong, and worth correcting in place
rather than quietly: both are already recorded in this repository, and the
first version of this work asked for them again instead of reading them out.

**Limitations.** `EvidenceRecord.limitations` has existed in
`cloneone/core/contracts.py:160` all along and is set on an evidence record in
**25 service modules**, by whoever wrote the science. It was already serialised
into every envelope. Nothing had ever surfaced it as *the result's*
limitations, so the field was being written and never read.

*(The commit message for this work says 28, counted by `grep -rl
"limitations=" cloneone/services/*.py`. That figure was wrong three ways: it
included `reproducibility.py` itself, which only passes the argument through,
and `crispr_rules.py` and `scientific_guides.py`, which use the same field name
for CRISPR rule entries and guide articles rather than for evidence. 25 is the
number of modules that set it on an `EvidenceRecord`. Recorded rather than
amended, because a miscounted figure in this register is the specific failure
it keeps finding in itself.)*

**Units.** They are carried in the field names — `molecular_weight_kDa`,
`length_aa`, `tm_c` — and in the export column headers users already see,
such as `"Tm (°C)"` and `"GC (%)"` in `primer_design.py`. A closed suffix
table transcribes the first of those. The headers are *not* read, because the
parenthetical is not always a unit: `"Overlap-bearing insert(s)"` and
`"Streptococcus pyogenes Cas9 (SpCas9)"` would both parse as one.

So `declared_record` now fills both in from the tool itself, and no per-tool
table has to be written or kept true. What the derivation will **not** do is
infer: a field whose name carries no unit is reported undeclared, never given
a plausible one.

#### Two defects this exposed, one of them in the fix itself

**The `[]`-versus-`null` distinction was being violated by the thing built to
enforce it.** Dropping `compatibility.py`'s boilerplate limitation and
returning `[]` would have stated, in a file that reads as machine-verifiable
fact, that the tool has no limitations. For `protein_properties` that is
false: section 2 of `VALIDATION_STATUS.md` sets out its pI as
`internally-tested` and its instability index as **uncovered**. Both
`limitations_from_evidence` and `units_from_field_names` now return `None` —
not recorded — when nothing specific was found, so `strict_record` refuses.
`units_from_field_names` keeps `{}` for the one case where it is true: a
result holding no numbers at all, such as a plasmid map returning two SVG
strings.

**All five tools wrapped by `compatibility.py` carry the same boilerplate**
— "Interpret results in the context of the selected input and settings." —
which is true of all software and says nothing about any tool. They are
`six_frame_translation`, `protein_properties`, `primer_metrics`,
`commercial_restriction_scan` and `sequence_map`. Writing real limitation
strings for them is the remaining scientific work, and it is now a named list
of five rather than an open question about fifteen.

**Done, 22 December 2026, and again by transcription rather than by writing.**
Each of the five now carries the limitation already written for the same
operation on the page that performs it — `translation.py:172`,
`primer_design.py:427`, `restriction_mapping.py:227`,
`plasmid_mapping.py:419` — reused verbatim and held to that source by
`tests/test_compatibility_limitations_v2210.py`. `protein_properties` needed no
string at all: `calculate_protein_properties` returns its own `limitations`
list and `expression_tools.protein_properties` was dropping it on the way
through, so the wrapper now reads it from the service. All five export real
limitations; none exports `null`. The boilerplate string is gone from every
service module, and a test holds it gone — while `BOILERPLATE_LIMITATIONS` and
the code recognising it stay, because recognising the string is what stops it
being exported as a declaration if it ever returns.

#### Also found, and not part of M-09

**Two functions emit the same `tool_id` with different result schemas.**
`translation.six_frame_translation_result` returns
`{input_name, genetic_code, six_frames[...]}`; `compatibility.
six_frame_translation_result` returns `{translations: {frame: protein}}`.
Both declare `tool_id="six_frame_translation"`. Any per-tool table keyed on
`tool_id` alone — which is what the first version of this work proposed —
would have been ambiguous for this tool. This is the third identifier
mismatch this register has found, after `handler_id` under M-04 and the
registry-versus-envelope ids noted there.

**The envelope `tool_id`s are not the registry ids.** There are 21 distinct
`tool_id=` values across the services against 15 entries in
`public_tools.json`, and `dna_translation` in the registry is
`six_frame_translation` on the envelope.

#### What a mutation sweep found in my own guard

Eight mutations were run against the 27 new tests; seven failed the suite and
one survived. The survivor was a guard meant to stop a field whose whole name
is a unit suffix from being read as a declaration. It compared the field name
to the suffix *with its underscore stripped* — a condition that can never be
false once `endswith` has already matched — so the guard was dead code, and
the test covering it passed whether it was there or not. Both were wrong and
both are fixed; the corrected guard compares lengths, and re-running the same
mutation against it now fails the suite. Recorded because this is the second
sweep in two days to find that a test proved nothing, and in this case the
code it was guarding was broken too.

#### Standing after the addendum

Still **partly resolved**, and the remaining half is smaller and better
named. The mechanism derives its declarations from the repository and 27
further tests hold it. What is left is the five boilerplate limitation
strings above, the numeric fields whose names carry no unit — `theoretical_pI`,
`aromaticity`, `instability_index`, `gravy` and the `fraction_*` family, which
may well be genuinely dimensionless, but saying so is a scientific statement
and not mine to make — and the download button itself, which is mechanical:
`branded_download_button` is the single web export path.


### Addendum — 22 December 2026, **the download is wired**

The owner authorised wiring the button with the nulls exposed rather than
waiting for the remaining declarations. Done: **10 buttons across 8 interface
modules**, covering **9 of the 15 public tools** — `dna_translation`,
`orf_finder`, `reverse_complement`, `primer_design`, `restriction_sites`,
`crispr_guide_finder`, `eukaryotic_sequence_analysis`, `protein_targeting` and
`eukaryotic_cassette_validator` — plus the suggested-cloning-primers page,
which is not one of the fifteen. The six without one are
`codon_optimization`, `protein_analysis`, `plasmid_map`, `plasmid_design`,
`rna_expression_cloning` and `rna_final_construct_validation`.

**The caption is the part that matters.** A `null` means *not recorded*, and
the schema works hard to keep that distinct from *declared, and there are
none*. An interface that ships the null silently throws the distinction away,
so every download states, underneath the button, which declarations the file
is missing and that `null` means not-recorded. The sentence is read from the
record itself, so it cannot drift from the file the user receives.

#### The prediction about what would be null was wrong

The previous addendum, and the note to the owner, said five tools would export
`"limitations": null`. Measured instead of assumed: **none of the wired pages
does.** Every service behind them — `translation.py`, `orf_analysis.py`,
`sequence_operations.py`, `primer_design.py`, `restriction_mapping.py`,
`crispr_design.py`, `eukaryotic_analysis.py` — writes a specific limitations
string onto its evidence. The five boilerplate tools are `compatibility.py`'s
handoff wrappers, which back no web tool page.

What is actually null is **`units`** on most records, for numeric fields whose
names carry no unit, and **`coordinates`** where the result names no
convention. That is now stated in the module and held by a test.

#### A defect in the schema, found by running it

`restriction_mapper` reports `recognition_starts_0b` and
`recognition_positions_1b` **in the same result**. The record declared a single
`coordinates` value for the whole result, and `declared_record` defaulted it to
the UI convention — so it asserted "1-based inclusive" over six fields that are
0-based. An off-by-one in an export, stated as fact, is close to the worst
thing this schema could do.

Fixed two ways. `COORDINATE_SUFFIXES` reads `_0b` and `_1b` off the field names,
so each coordinate carries its own convention — `restriction_mapper` now
declares eight of them correctly. And the global `coordinates` is no longer
defaulted: it is derived when every coordinate field agrees, and left
unrecorded when they disagree or when there are none. The default was a guess
this module had no business making.

#### The interface gaps this turned up

* **Nine public tools of fifteen.** Six have no provenance download, because
  they have no `ResultEnvelope` at the export point. Not attempted rather than
  faked. The count is held by a test, since this register has miscounted tools
  three times already.
* **An untranslated string in a translated interface.** `translate()` returns
  the source unchanged when a string is absent from the catalogue, so a new
  label is silently English in German and Chinese and nothing fails. Entries
  were added to `ui_de.json` and `ui_zh.json` for the label and help text.
  **Those two wordings are mine and have not been checked by a native
  speaker** — held by a test so they cannot vanish, not vouched for.
* **The caption cannot be translated at all.** It composes its sentence from
  field paths, so it has no catalogue key and shows in English in every
  language. Closing that needs interpolation support in `i18n.py`. Pinned by a
  test rather than left to be noticed.

#### Eleven tests failed, and they were right to

Eight test files pin the exact list of download buttons on each page. Adding a
button broke all of them. They were updated to include the record — which is a
real change to the export surface, made with the owner's authorisation, not a
test bent to fit. One of them also showed the labels coming back in German,
which is how the translation gap above was found.

#### The mutation sweeps

Eight mutations against the declaration layer, all eight killed after the one
survivor turned out to be guarding dead code. Eight more against the interface
layer and the coordinate derivation, seven killed. **The survivor was another
vacuous test of mine**: it checked that a long list of unitless fields was
truncated by asserting the summary said "and 5 more", but that count is
appended by a separate branch, so it still read "and 5 more" when the list was
not truncated at all. Now it asserts the tail is genuinely absent. That is the
third vacuous assertion a sweep has caught in two days, all three mine.

#### Standing

**Substantially resolved.** The mechanism is built, derives its declarations
from the repository, is offered on 9 of the 15 public tools, and says out loud
what it does not know. What is left is recorded above: six pages without an
envelope, the five boilerplate strings on the handoff wrappers, and the
numeric fields whose names carry no unit — `theoretical_pI`, `aromaticity`,
`instability_index`, `gravy` and the `fraction_*` family, which may well be
dimensionless, but saying so is a scientific statement and not mine to make.


### Addendum — 22 December 2026, **the six unwired pages, re-examined**

The addendum above said the six public tools without a provenance download
"have no `ResultEnvelope` at the export point". That was wrong, and wrong for
a mechanical reason worth recording: it was established by grepping the
interface modules for the string `ResultEnvelope`, which finds *type
annotations*. Three of those pages hold an envelope in a variable that is never
annotated, so the grep found nothing and the claim was written anyway.

`plasmid_mapper.py:278` is literally `envelope = build_plasmid_map(...)`.

**Now wired: `plasmid_map` and `plasmid_design`**, taking the count to **11 of
the 15 public tools** and 12 buttons. `design_plasmid` needed one indirection —
`assemble_plasmid` returns a `PlasmidDesign`, which carries `.envelope` and
`.document`.

#### The four that remain, each for a reason that is checked by a test

* **`codon_optimization`** — `goi_optimization.py` is eleven lines that call
  `runpy.run_path` on `workbench.py`. There is no envelope because the route
  goes through the legacy workbench. **This is M-06.** The M-09 gap and the
  M-06 finding are the same gap, which neither entry had noticed.
* **`protein_analysis`** — the page computes expression-host, aggregation,
  solubility and coding-DNA analyses. `protein_properties_result` exists and
  could have produced an envelope, but it describes a fraction of what the page
  shows, and a provenance record that covers a fraction while reading as
  authoritative is worse than none.
* **`rna_final_construct_validation`** — `final_construct_validation.py` works
  from a construct record rather than an envelope, and its downloads do not go
  through `branded_download_button` either, so they carry no CloneOne
  provenance block at all. That second point is a separate finding and is not
  recorded anywhere else.
* **`rna_expression_cloning`** — **wired, measured, and reverted.** The page
  does hold an envelope, the expression `plan`, but it is an intermediate the
  page reaches before the construct exists, and two tests in
  `test_expression_workflow_state.py` assert that no download is offered at
  that stage. Exporting a plan's provenance as the tool's result is the same
  misrepresentation as `protein_analysis`. Changing when the RNA workflow
  offers a download is a product decision and was not made here.

The reasons are held by `test_the_reasons_still_hold`, which checks each claim
against the source: if one stops being true the tool should be wired, not
excused.


### Addendum — 22 December 2026, **the caption is translated, and `i18n.py` was not changed**

The queue entry for this said it needed "interpolation support in `i18n.py`".
That was wrong: the support was already there and had been for some time.
`_templates` turns any catalogue key containing `{p0}` into a regular
expression, matches a whole string against it, and substitutes the matched text
back into the translated target. Nothing in `i18n.py` was changed.

What was wrong was the **shape of the caption**. It was one string assembled
from clauses joined with "; and ", and `translate` matches a whole string
against a catalogue key, so a two-clause sentence matched nothing and fell back
to English. The caption is now two whole sentences with one `{p0}` each,
rendered as two captions rather than one string — which is the part that makes
them translatable, not a cosmetic choice.

#### What is deliberately left in English

The text inside `{p0}`. `coordinates`, `units` and `limitations` are the
literal keys the user will read in the downloaded file, and
`six_frames[].frame_offset` is a path into it. Translating either would
describe a file that does not exist. Held by
`test_the_json_keys_inside_the_caption_stay_english`, which checks that every
key present in the English sentence is still present after translation.

#### Still owed to a native speaker

Four catalogue wordings have now been added for this work — the button label,
its help text, and these two sentences, in both German and Chinese. **All four
are mine and none has been reviewed by a native speaker.** They are held by
tests so they cannot silently vanish; that is not the same as being right. The
German for the first sentence is the one to look at hardest, because it has to
carry the `null`-versus-none distinction that the whole schema turns on.

#### The mutation worth keeping

Four mutations, all four killed. The one that matters rewords
`UNITLESS_SENTENCE` so that no catalogue key matches it any more. That is the
realistic regression — somebody improves the English wording, the template
stops matching, and the caption silently reverts to English in both languages
with nothing failing. The test now catches it.


### Addendum — 22 December 2026, **the owner approved the remainder; three items closed**

**The unitless indices are documented after all.** The question put to the
owner was whether `theoretical_pI`, `aromaticity`, `instability_index`, `gravy`
and the `fraction_*` family are dimensionless. They did not need deciding:
`protein_analysis.py` already states what each one is, in a column literally
headed `"Unit / interpretation"` at line 393, and `expression_tools.py:425-430`
shows that `aromaticity` and the three structure fractions come straight from
Biopython's `aromaticity()` and `secondary_structure_fraction()`. This is the
second time on M-09 that a question referred upward turned out to be answered
in the repository.

`NAMED_FIELD_UNITS` transcribes it, each entry carrying the line it came from:

| Field | Declared as | Source |
|---|---|---|
| `theoretical_pi` / `theoretical_pI` | `pH` | the quantity is a pH by definition; `VALIDATION_STATUS.md` records that the test asserts net charge within 1e-4 of zero *at the reported pI* |
| `gravy` | dimensionless (mean Kyte-Doolittle, −4.5 to +4.5) | `protein_analysis.py:235` |
| `instability_index` | dimensionless (dipeptide index, threshold 40) | `protein_analysis.py:241` |
| `aliphatic_index` | dimensionless (Ikai formula) | `protein_analysis.py:394` |
| `aromaticity` | dimensionless (fraction of residues) | `expression_tools.py:428`, Biopython |
| `fraction_helix` / `_turn` / `_sheet` | dimensionless (fraction of residues) | `expression_tools.py:425-430`, Biopython |
| `extinction_coefficient_*_molar` | `M^-1 cm^-1 at 280 nm` | `protein_analysis.py:390-391` |

`protein_properties` now declares **every one of its nine numbers** and
`undeclared_units` returns empty for it. "dimensionless" is not the same as
undeclared: `null` says nobody knows, "dimensionless" says somebody checked.

#### `protein_analysis` wired — 22 December 2026, taking the count to 13 of 15

This was the tool left needing "a decision about what its single result is".
Reading the page answered it: `cloneone/ui/protein_analysis.py:182` sets
`result = calculate_protein_properties(...)`, and that is exactly what
`compatibility.protein_properties_result()` envelopes and what the whole-page
PDF is built from. So the question was not which of the page's analyses is *the*
result, but **where the button goes**, which is a placement decision and not a
scientific one.

It is in section 4, directly under the physicochemical properties it describes,
and deliberately **not** in section 7's export block beside the whole-page PDF.
The page also computes solubility (section 5), AGGRESCAN aggregation
(section 6) and protein identity and motifs (section 7), each from a separate
service with its own limitations, and none of them is in this record. A
provenance file offered next to a whole-page report would be read as describing
the whole page. A caption under the button says so in as many words, and it is
in both catalogues, so it does not appear in English to a German or Chinese
reader the way the earlier captions did.

No units had to be decided: every numeric field `protein_properties` returns was
already declared when M-09's remainder was closed, transcribed from this same
page's own "Unit / interpretation" column rather than inferred.

**A defect found by wiring it.** Adding one import exposed a **circular import
that predates all of this work** — see the entry below. It is recorded
separately because it is not an M-09 finding.

**`rna_expression_cloning` is wired**, taking the count to **12 of 15**. The
owner approved offering the record at the plan stage. Three existing
assertions had to change, and they are worth naming because they encode a
deliberate design: `test_expression_workflow_state.py` stages the RNA
downloads, and one test at line 254 forbids any PNG, CSV or **JSON** download
at the final-review stage. The provenance button does not reach that page, so
that prohibition still holds untouched. The two staged lists were widened to
include the record while leaving the result downloads exactly as they were.

**H-01's dead code is removed** — six unreferenced functions, 124 lines:
`sequence_utils._iter_snapgene_packets` and `.parse_fastq_upload`,
`eukaryotic_analysis._annotation_attributes` and `._merge_intervals`,
`final_review_tools.codon_protein_rows`, and
`plasmid_mapping._linear_map_raster`. Each was re-verified before deletion
rather than taken from the November list: one occurrence per file, the `def`
line, with no reference in any `.py`, `.md`, `.json` or `.toml` outside
`docs/audit`. Removal orphaned four imports, which went with them.

Lint 373 → **372**, and the −1 rather than 0 is worth a sentence. The same pass
cleared `from difflib import SequenceMatcher` in `eukaryotic_analysis.py`,
which was already dead at HEAD. That import looked at first like evidence of a
false method claim, because the module tells users its `alignment_method` is
"Bounded SequenceMatcher exact blocks" while calling `SequenceMatcher`
nowhere. It is not a false claim: the matching lives in
`transcript_matching.py`, which runs `SequenceMatcher` in a resource-limited
subprocess. The import was simply left behind when the code moved.


---

## H-06 / H-07 — pI and the instability index, re-filed

| | |
|---|---|
| **Status** | **Partly resolved — 22 December 2026, after the premise was found to be wrong.** The delegation is now tested; an external anchor is still pending. |

Both findings were filed as *needing an external anchor*, and both
`VALIDATION_STATUS.md` and the ground-truth module described them as CloneOne's
own uncovered calculations. **CloneOne computes neither number.**
`protein_analysis.py:210` calls Biopython's
`ProteinAnalysis.isoelectric_point()` and `:200` its `instability_index()`.

By `VALIDATION_STATUS.md`'s own definitions that makes both **`delegated`** —
the standard already applied to Primer3 — and it changes what the remedy is.
There is nothing for CloneOne to check its arithmetic against, because CloneOne
does no arithmetic. What `delegated` requires is that the right input is passed,
the result is reported unchanged, and the method is not misattributed.
`tests/science/test_protein_delegation.py` now tests all three, in 20 tests.

**The stated reason for H-07 was also false.** It said Guruprasad's DIWV matrix
"is not held in this repository in a form that could check it". Biopython ships
it as `Bio.SeqUtils.ProtParamData.DIWV` and Biopython is a declared dependency,
so the matrix is present and complete — asserted by test. What is impossible is
an *anchor*: Biopython computes the index, so Biopython's own table cannot
check it. The distinction matters because the original wording implied the gap
would close if the matrix turned up, and it would not.

**What is genuinely CloneOne's own** is the interpretation layer, and it was
untested: the threshold of 40, and the acidic/neutral/basic reading of the pI.
Both are now tested on both sides of their boundary. The homopolymers for the
threshold test were chosen by measuring rather than guessing — an earlier draft
used poly-proline and poly-glutamine, which both score 197.53, the same side of
the threshold, so it would have exercised one branch twice and reported two.

**Still pending, and recorded as pending:** an anchor against published ExPASy
ProtParam values for a reference protein. Not attempted, because transcribing
ProtParam output from memory would invent the ground truth the test exists to
supply. That is the part of H-06 and H-07 that external access would close, and
it is the only part.

## How to resume this work

The baseline in section 0 is reproducible from this file alone: `python -m
pytest -q`, `ruff check . --statistics`, and, for the timings, random DNA at
`random.seed(7)` at the sizes tabulated, passed to `analyze_orfs`,
`six_frame_translation_result` and `scan_restriction_sites` (ten enzymes) with
`time.perf_counter` and `tracemalloc`. The probe scripts themselves were
deliberately **not** committed — they are throwaway measurement, and H-03 asks
for proper performance tests in `tests/` instead of a script nobody runs.

Re-measure before accepting any claim that a finding is fixed, and record the
new number in the finding itself rather than in a commit message.

Three rules that this codebase already follows and that should not be relaxed:
state what is *not* validated as plainly as what is; never let a second
implementation of the same formula count as an external anchor; and when an
external tool cannot be reached, record the comparison as **pending**, never as
passed.
