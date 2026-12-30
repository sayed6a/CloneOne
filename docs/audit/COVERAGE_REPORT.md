# CloneOne — Code coverage measurement

**Measured:** 20 December 2026, against the working tree of branch
`perf/baseline-measurements`.

> **Paths changed after this measurement (M-02, 22 December 2026).** The
> twenty-six modules named here without a directory — `mutation_tools.py`,
> `ab1_tools.py`, `sequence_utils.py` and the rest — moved from the repository
> root into `cloneone/legacy/`. The percentages below are unaffected: the file
> contents did not change, only where they sit. The rows are left as they were
> measured rather than relabelled, so that this document keeps saying what was
> true when it was run; prefix any bare `*_tools.py` path with
> `cloneone/legacy/` to find the file today.
**Finding this closes:** H-01, "Code coverage is not measured anywhere"
(`docs/audit/MASTER_AUDIT_REGISTER.md`).

This is the first coverage measurement in the project's history. Before it,
`pytest-cov` and `coverage` were absent from the dev extra, absent from the
environment, and no workflow computed coverage.

Read this document for what the measurement *found*. It deliberately does not
propose a coverage percentage gate; see "Why there is no coverage gate" below.

---

## 1. How to reproduce

```bash
pip install -e '.[dev]'
pytest --cov --cov-report=term --cov-report=json:coverage.json
```

Coverage configuration lives in `pyproject.toml` under `[tool.coverage.run]`
and `[tool.coverage.report]`. `branch = true`. The `source` list names
`cloneone` plus all 26 legacy root modules, because the root modules are
shipped code: `pyproject.toml`'s `[tool.setuptools] py-modules` installs them.
`tests/test_coverage_scope.py` holds those two lists against each other, so a
module added to the package without being added to coverage's scope fails the
suite rather than silently going unmeasured.

`--cov` is deliberately **not** in `addopts`: coverage instrumentation roughly
doubles suite runtime, and the ordinary development loop should not pay that.
The measured run took **557.6 s** against **321.8 s** uninstrumented.

**Run of record:** 2492 passed, 4 skipped, exit code 0.

---

## 2. The measurement

**Total: 81.5%** — 39,904 statements, 6,145 missed; 11,440 branches, 1,879
partial. (coverage.py's terminal table rounds this to 82%.)

| Area | Files | Statements | Missed | Line coverage |
|---|---:|---:|---:|---:|
| `cloneone/ui` (Streamlit UI) | 35 | 6,268 | 1,961 | **68.7%** |
| root legacy modules | 26 | 5,205 | 1,034 | 80.1% |
| `cloneone` (other) | 29 | 1,845 | 247 | 86.6% |
| `cloneone/desktop` (Qt UI) | 77 | 17,129 | 2,004 | 88.3% |
| `cloneone/services` (science core) | 51 | 9,203 | 878 | **90.5%** |
| `cloneone/core` | 5 | 254 | 21 | 91.7% |

**The headline result is the ordering.** The scientific core is the
best-covered area in the codebase at 90.5%, and the Streamlit UI is the worst
at 68.7%. That is the correct shape for this project and it is the opposite of
what a "no coverage measurement" finding tends to imply. The audit's concern
was never that the science was untested — `VALIDATION_STATUS.md` already
documents that in detail — it was that nobody could *point* at which paths were
untested. Now they can.

Worst-covered individual modules:

| Module | Statements | Missed | Coverage |
|---|---:|---:|---:|
| `cloneone/ui/workspace.py` | 42 | 42 | **0.0%** |
| `mutation_tools.py` | 194 | 157 | **13.8%** |
| `cloneone/desktop/item_list.py` | 244 | 178 | 23.0% |
| `cloneone/ui/workbench.py` | 1,759 | 1,054 | 37.4% |
| `ab1_tools.py` | 186 | 112 | 39.0% |
| `expression_visualization.py` | 148 | 82 | 43.8% |
| `snapgene_probe.py` | 224 | 105 | 51.7% |
| `sequence_utils.py` | 474 | 142 | 65.5% |

---

## 3. The ten least-covered scientific functions

Ranked by missed statements, counting only scientific functions (not UI
rendering, not Qt plumbing) at 0% coverage. Every one of these is at **0.0%** —
the suite never executes them once.

"Live" means a caller exists in shipped code. "Dead" means the function is
defined and **never referenced anywhere in the repository**, tests included —
verified by grep across all `.py` files, and separately checked for
string-form/`getattr` dispatch, of which there is none.

| # | Function | Missed | Reachability | Decision |
|---|---|---:|---|---|
| 1 | `mutation_tools.classify_indel` | 41 | Live | **Tested — done 20 Dec** |
| 2 | `mutation_tools.classify_snv` | 37 | Live | **Tested — done 20 Dec** |
| 3 | `mutation_tools.group_adjacent_variants` | 35 | Live | **Tested — done 20 Dec** |
| 4 | `cloneone/services/plasmid_mapping._linear_map_raster` | 32 | **Dead** | **Remove** |
| 5 | `sequence_utils._parse_snapgene_text_export` | 29 | Live (1 caller) | **Test** |
| 6 | `ab1_tools.suggested_trim` | 24 | Live (5 callers) | **Test** |
| 7 | `cloneone/services/rna_analysis.rna_analysis_csv` | 21 | Live (2 callers) | **Test** |
| 8 | `ab1_tools.quality_track_html` | 14 | Live (2 callers) | Test, lower priority |
| 9 | `cloneone/services/expression_hosts.lookup_host_taxonomy` | 13 | Live (4 callers) | **Tested with a stubbed transport — done 21 Dec** |
| 10 | `sequence_utils._iter_snapgene_packets` | 13 | **Dead** | **Remove** |

Eight further scientific functions sit at 0% below this cut:
`protein_dna_design.load_codon_frequencies` (12, live, 5 callers — test);
`eukaryotic_analysis._annotation_attributes` (12, **dead** — remove);
`sequence_utils.find_motif` (10, live — test);
`sequence_utils.parse_fastq_upload` (9, **dead** — remove);
`snapgene_probe.extract_with_biopython` (9, live — test);
`final_review_tools.codon_protein_rows` (8, **dead** — remove);
`eukaryotic_analysis._merge_intervals` (8, **dead** — remove);
`mutation_tools.consequences_from_comparison` (8, live, 3 call sites —
**tested, done 20 Dec**).

### 3.1 The one that matters most: variant consequence classification

`mutation_tools.py` is the worst-covered scientific module in the project at
**13.8%**, and the four functions above form a single live chain:

```
cloneone/ui/workbench.py:2384, :2425, :2643
  └─ consequences_from_comparison()
       └─ group_adjacent_variants()
            ├─ classify_snv()
            └─ classify_indel()
```

This code decides whether a variant is synonymous, missense, nonsense,
start-loss, stop-loss, in-frame indel or frameshift; it assembles HGVS-style
protein notation; and it assigns a `review_priority` of `LOW`, `REVIEW` or
`HIGH` that a user will read as guidance about which variants deserve
attention. **It is reached from three live call sites in the Streamlit
workbench and is executed zero times by the test suite.** Of the uncovered
code found by this measurement, this is the material scientific risk: wrong
output here is wrong biological interpretation presented with confidence, not
a cosmetic defect.

It is also the only scientific path on this list that produces a *claim about
biology* rather than a file parse or a rendering. Tests for it should assert
against hand-worked codon arithmetic, not against the function's own output.

**Closed 20 December 2026** as H-11. `tests/science/test_mutation_consequences.py`
takes the module from 13.8% to **90%** with 51 tests and one strict `xfail`,
and the measurement was worth more than the coverage: it exposed a defect that
reported a real Ala→Gly substitution as *synonymous* at `LOW` priority. See
the H-11 resolution in `docs/audit/MASTER_AUDIT_REGISTER.md`.

### 3.2 A fourth copy of codon translation

`mutation_tools.py:35` defines its own `_translate_codon`, which returns `"X"`
for any codon containing a base outside `ACGT`. This diverges from the
consolidated path established by C-01 (`cloneone/services/codon_translation.py`),
where Biopython resolves degenerate IUPAC codons that have an unambiguous
amino acid — `GCN` is unambiguously Ala, for example, and this copy returns
`X` for it.

This was **not** filed as a defect when first written, because the divergence
was unmeasured: no test exercised either behaviour through `mutation_tools`,
so there was no evidence about which inputs reach it. Consolidating blindly
would have been the circular-validation mistake the improvement plan warns
against — aligning two implementations without establishing which one is right.

**Settled 20 December 2026, and it was a defect.** Because every degenerate
codon collapsed to the same `"X"`, two codons specifying *different* amino
acids compared equal: `GCN` (Ala in all four readings) against `GGN` (Gly in
all four) was reported as **synonymous at `LOW` priority**, hiding a real
substitution. The module was also contradicting itself within one record —
`ref_aa` of `"X"` beside an `aa_ref_context` of `"MAGC"`, built from the same
genetic code two lines later. Consolidated onto the C-01 path, retiring the
fourth and last duplicate copy of codon translation. Details under H-11.

### 3.3 Note on the dead code

Six of the eighteen 0% scientific functions are unreferenced. They are
uncovered *because nothing calls them*, which is a different problem from
untested live code and wants a different remedy. The clearest case is #4:
`cloneone/services/plasmid_mapping.py` imports `linear_map_raster` from the
root `visualization` module and its live `map_png` calls that imported
function, while the module-private `_linear_map_raster` defined at line 604 is
a near-duplicate that nothing reaches.

**These removals are recorded, not performed.** Deleting shipped public
functions — `parse_fastq_upload` and `codon_protein_rows` are public names in
root modules that `py-modules` installs — is a scope decision for the owner,
not a side effect of a coverage exercise.

---

## 4. Why there is no coverage gate

No `fail_under` is configured and `--cov` is not in `addopts`;
`tests/test_coverage_scope.py` asserts both of those facts so they cannot drift
in unnoticed.

The project's own position, which this measurement supports rather than
challenges, is that "scientific correctness is not replaced by a code-coverage
percentage". A gate at 81.5% would be satisfied by testing Qt dialog plumbing
and would be equally satisfied by deleting `mutation_tools.py`. The value
delivered here is §3 — the named list of untested scientific paths — not the
number in §2.

---

## 5. What this measurement does not tell you

- **Coverage is not correctness.** `cloneone/services` at 90.5% means the
  suite executes those lines, not that it checks their scientific output.
  `VALIDATION_STATUS.md` remains the authority on what is externally
  validated, and a line can be covered by a test that asserts nothing about
  biology.
- **The UI figure is not directly comparable.** Streamlit modules execute
  under test only as far as the harness drives them; 68.7% there reflects
  how much UI is driven, not how much is correct.
- **Nothing is measured about the desktop app running as an app.** 88.3% for
  `cloneone/desktop` is unit-level execution, not an end-to-end launch.
- **No per-test attribution.** The report says which lines ran, not which
  test ran them, so it cannot say whether a covered line has one assertion
  behind it or twenty.
