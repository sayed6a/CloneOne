# CloneOne performance report

First measured: **20 December 2026**. Before this date CloneOne had no
performance measurement of any kind — no timing, no memory figure, no
regression test. `benchmarks/run_reference_benchmark.py`, despite the name, is
a **correctness** harness over pinned GenBank records and measures nothing
about cost.

That absence is why the defect in section 3 went unnoticed, and why the
deployment limits in section 4 were set without a cost model behind them.

## 1. How to reproduce this

| | |
|---|---|
| Machine | Apple M4, 10 cores, 16 GB, macOS 26.6.2 |
| Python | 3.13.15 |
| Biopython | 1.88 |
| Commit | `ebf636f` (`main`) |
| Input | Pseudo-random unambiguous DNA, `random.Random(7)`, via `tests/performance/workloads.py` |
| Timing | `time.perf_counter`, fastest of repeated runs |
| Memory | `tracemalloc` peak — **traced Python allocation, not process RSS**, which is higher |

Random DNA is used deliberately: it gives a reproducible worst case with codons
and recognition sites spread evenly, and it carries no sequence anyone could
claim. It is not representative of real genome structure, so these numbers
describe cost, never biology.

Single process, no concurrency. Figures for the hosted deployment, which
serves every session from one process, are worse than these by whatever is
running alongside.

## 2. Baseline

Measured before any fix. Section 3 records what C-01's repair moved; the ORF
and translation rows here are now history rather than current behaviour.

| Operation | 2 kb | 10 kb | 45 kb | 200 kb | 400 kb |
|---|---|---|---|---|---|
| `analyze_orfs` | 0.59 s | 3.50 s | 15.24 s | 75.80 s | 138.17 s |
| `six_frame_translation_result` | 0.18 s | 0.88 s | 4.00 s | 17.82 s | — |
| `scan_restriction_sites` (10 enzymes) | 0.004 s | 0.007 s | 0.032 s | 0.130 s | — |
| `analyze_orfs` peak allocation | 1.05 MB | 5.2 MB | 13.1 MB | 52.5 MB | 105.9 MB |

**`analyze_orfs` scales linearly and predictably**, which is what makes the
extrapolation in section 4 defensible:

| Length | µs per base | bytes per base |
|---|---:|---:|
| 2 kb | 293 | 523 |
| 8 kb | 333 | 522 |
| 16 kb | 330 | 506 |
| 100 kb | 414 | 263 |
| 200 kb | 379 | 263 |
| 400 kb | 345 | 265 |

Per-base **allocation halves** between the small and large regimes — roughly
520 bytes per base up to ~16 kb, settling at ~263 above ~100 kb. Any per-base
memory figure therefore belongs to a stated size range. The extrapolation in
section 4 uses the *lower* figure, 263, and is conservative for that reason.

`scan_restriction_sites` is the one hot path that is already fast — about
0.49 µs per base, and mildly sub-linear as fixed costs amortise — because
Biopython does the matching in C.

## 3. The defect the baseline found: C-01

`cloneone/services/translation.py:33-41` and
`cloneone/services/orf_analysis.py:159-166` ask Biopython to translate **one
codon at a time**:

```python
amino_acids.append(str(Seq(codon).translate(table=genetic_code)))
```

There are 64 codons in unambiguous DNA, so almost every one of these calls
re-derives an answer already computed. Counted directly — the count is
identical on any machine:

| Operation | Input | Biopython `translate` calls | Rate |
|---|---|---:|---|
| `six_frame_translation_result` | 6,000 bases | **11,996** | 1.00 per codon |
| `analyze_orfs` | 6,000 bases | **39,744** | 6.62 per **base** |

ORF analysis exceeds one call per base because overlapping candidates each
re-translate the bases they share. A `cProfile` run over 45 kb shows
4.86 million function calls for 90,000 codons, of which 899,960 are
`CodonTable.__contains__` and 179,994 are `Seq.__init__` — object construction
and membership tests, not translation.

### Fixed

`cloneone/services/codon_translation.py` now memoises the per-codon call and
both paths go through it. Biopython still does the translating; the module
only remembers what it said, so the NCBI genetic-code tables the ground-truth
tests anchor against are untouched.

| Operation | Input | Before | After | Gain |
|---|---|---:|---:|---:|
| `six_frame_translation_result` | 200 kb | 17.82 s | **1.10 s** | **16.2×** |
| `analyze_orfs` | 200 kb | 77.20 s | **6.57 s** | **11.7×** |
| `analyze_orfs` | 45 kb | 15.24 s | **1.55 s** | **9.8×** |
| `analyze_orfs` | 10 kb | 3.50 s | **0.39 s** | **9.0×** |

Biopython `translate` calls for 6,000 bases fell from 11,996 to **64** for
six-frame translation, and from 39,744 to **64** for ORF analysis — 64 being
the number of codons unambiguous DNA contains.

Equivalence was proved rather than assumed, against a faithful copy of the
pre-fix helpers:

- **All 3,375 IUPAC codons × 11 genetic codes** produce identical output.
- **Degenerate inputs** match, including the one place the two call sites
  legitimately disagree: a four-base codon translates to `M` in six-frame
  translation and to `""` in ORF analysis, which has its own length guard.
  Both behaviours were preserved exactly.
- **Whole six-frame results** match across 3 lengths × 2 alphabets × 3
  genetic codes.
- **All 2,477 tests pass** (plus 4 skipped), the science tests among them.

**Peak allocation is unchanged** at every size (1.0 / 5.2 / 13.1 / 52.4 MB).
This was a compute defect and the fix buys nothing in memory — which is why it
does not help C-02, where memory is the binding constraint.

**The isolated microbenchmark showed 72×; end-to-end it is 9–16×**, because
once translation stops dominating, the rest of the analysis does. The 72×
figure should not be quoted as an application-level result.

## 4. What this means for the deployment limits: C-02

`cloneone/security.py:34-52` permits **25,000,000 bp** for `orf_analysis` and
`translation`, and 30,000,000 for `primer_design`. Extrapolating the measured
linear rates to that ceiling, for a single request:

| | At 25 Mbp | At 4 Mbp (an ordinary bacterial genome) |
|---|---:|---:|
| CPU, before C-01 | ≈ 2.4 hours | ≈ 23 minutes |
| CPU, now | ≈ 14 minutes | ≈ 2 minutes |
| Peak allocation, before and after | ≈ 6.6 GB | ≈ 1.05 GB |

Streamlit Community Cloud gives roughly 1 GB to the single process serving all
sessions. **Memory, not CPU, is the binding constraint, and C-01's fix did
nothing for it** — allocation is unchanged. A 25 Mbp request still needs
gigabytes and would still take the process down with every session on it. The
effective safe ceiling is around 1–2 Mbp, an order of magnitude below what is
declared, and C-01 has not moved that number at all.

The bounded semaphores in `security.py` cap concurrency but place no bound on
the cost of a single accepted request, which is the gap.

## 5. What is now locked by tests

`tests/performance/test_algorithmic_cost.py`, 5 tests, about 5 s:

| Test | Guards | Form |
|---|---|---|
| `test_six_frame_translation_does_not_translate_codon_by_codon` | C-01 | `xfail(strict)` — call count |
| `test_orf_analysis_does_not_translate_codon_by_codon` | C-01 | `xfail(strict)` — call count |
| `test_the_call_counter_counts_and_restores` | the instrument itself | assertion |
| `test_orf_analysis_allocation_stays_proportional_to_length` | C-02's quantity | allocation per base |
| `test_restriction_scanning_stays_linear_in_length` | future quadratic regression | ratio of per-base costs |

**No test here asserts a wall-clock duration.** Two count calls into Biopython,
one counts allocation, and one compares two per-base costs measured in the same
process so machine speed cancels. A test that asserted "under 200 ms" would
fail on a loaded CI runner and teach nobody anything.

The two `xfail(strict=True)` markers are a defect record, not a disabled test.
They were verified in both directions: they XFAIL on current code, and with the
memoisation applied they XPASS, which under `strict` is reported as a failure
telling the author to remove the marker. **The marker retires itself the moment
C-01 lands** — the one thing a performance test usually fails to do.

## 6. Not measured

Named so that nothing here is mistaken for broader coverage:

- **Application startup, UI responsiveness and report generation.** Nothing is
  measured about either interface.
- **Concurrent web sessions.** All figures are single-process, single-request.
- **Real GenBank files.** Parsing cost for large annotated records is
  unmeasured; the inputs here are bare sequence.
- **Process RSS.** `tracemalloc` counts Python allocations; true resident size
  is higher by the interpreter, Biopython's C extensions and the allocator.
- **Windows and Linux.** Measured on Apple Silicon only.
- **Protein, RNA folding, alignment and CRISPR paths.** Only the three hot
  nucleotide operations were profiled.
