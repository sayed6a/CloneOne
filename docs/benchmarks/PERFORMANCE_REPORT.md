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

## 4. The deployment limits: C-02, fixed

`cloneone/security.py` permitted **25,000,000 bp** for `orf_analysis` and
`translation`. Extrapolating the measured linear rates to that ceiling, for a
single request:

### Where the old ceilings came from

`maxUploadSize` in `.streamlit/config.toml` is 25 MB, and a 25 MB FASTA holds
roughly 25 Mbp of bases. The ORF and translation ceilings were 25,000,000 and
`primer_design` 30,000,000, matching `MAX_PUBLIC_SESSION_UPLOAD_BYTES`. The
limits described **what could be uploaded, not what could be computed** —
which is why they bore no relation to cost.

| | At 25 Mbp | At 4 Mbp (an ordinary bacterial genome) |
|---|---:|---:|
| CPU, before C-01 | ≈ 2.4 hours | ≈ 23 minutes |
| CPU, after C-01 | ≈ 14 minutes | ≈ 2 minutes |
| Peak allocation, before and after C-01 | ≈ 7.5 GB | ≈ 1.2 GB |

**Memory, not CPU, was the binding constraint, and C-01's fix did nothing for
it** — allocation is unchanged. A 25 Mbp request would still have exhausted
the process and taken every session on it down.

### Per-operation measurement, and the ceilings derived from it

Peak process RSS, one operation per fresh process, marginal cost taken as the
slope between 200 kb and 1 Mbp so fixed import cost cancels:

| Operation | MB per Mbp | s per Mbp | Internal cap of its own |
|---|---:|---:|---|
| `orf_analysis` | **303** | 6.0 | none |
| `translation` | **59** | 0.60 | none |
| `restriction_mapping` | **25** | 0.75 | none |
| `eukaryotic_sequence` | ~2 at 200 kb | 0.3 | 250,000 for raw splice input |
| `rna_analysis` | ~2 at 200 kb | 0.4 | — |
| `crispr_discovery` | not measured | — | 100,000 per target region |
| `primer_design` | not measured | — | 200,000 per design region |

The budget the ceilings are sized against:

```
budget                      1,024 MB   Community Cloud, conservative figure
measured floor                147 MB   streamlit + pandas + Biopython +
                                       numpy + cloneone, before user work
available                     877 MB
one heavy operation's share   351 MB   40%, leaving the rest for the seven
                                       other slots and for fragmentation
```

| Operation | Was | Hosted now | At that ceiling |
|---|---:|---:|---:|
| `orf_analysis` | 25,000,000 | **1,000,000** | ≈ 303 MB |
| `translation` | 25,000,000 | **5,000,000** | ≈ 295 MB |

`orf_analysis` lands on 1,000,000 rather than its arithmetic 1.15 Mbp because
that is also `HEAVY_OPERATION_THRESHOLD_BP`, so a request at its ceiling is
exactly one heavy operation and cannot take a general slot without taking the
heavy one too.

### The desktop application is not a 1 GB shared server

The ceilings are enforced by `cloneone.security`, which **both** interfaces
call — `cloneone/desktop/tools/orf_finder.py` and `translate.py` among them.
Sizing them for the hosted app alone would have restricted the desktop app for
a reason that only applies to a server it is not running on: a 1,000,000 bp
ORF ceiling would refuse a bacterial genome on the user's own machine, where
the memory is theirs to spend.

So the budget is declared rather than assumed. `set_memory_budget_mb` defaults
to the hosted 1,024 MB, and the desktop entry point raises it to 6,144 MB; the
measured ceilings scale with it, while an operation with no measurement keeps
its fixed figure, since scaling an unmeasured number only makes it wrong
differently.

| | Hosted | Desktop |
|---|---:|---:|
| Declared budget | 1,024 MB | 6,144 MB |
| One operation's allowance | 351 MB | 2,399 MB |
| `orf_analysis` ceiling | 1,000,000 | **6,838,084** |
| `translation` ceiling | 5,000,000 | 34,190,421 |

6 GB was chosen against a specific case: **4 GB gives an ORF ceiling of
4,502,850, which refuses E. coli K-12 (4,641,652 bp) by 3%**. 6 GB gives
6.84 Mbp, needing about 2,072 MB at the ceiling — a quarter of the 8 GB that
is the practical floor for a machine running a Qt application, for a
whole-genome scan the person asked for explicitly.

**The default is the restrictive figure deliberately.** A process that forgets
to declare a budget is treated as the shared one, which is the direction that
fails safe.

### Three ceilings deliberately left alone

`primer_design`, `crispr_discovery` and `crispr_off_targets` keep their
25–30 Mbp figures even though their services refuse far smaller inputs. They
look like dead numbers and are not safe to tidy: the guard counts the whole
document plus background records, while the service caps the selected
**region**. A 150 kb document with a 50 kb target region is legitimate work
today, and aligning the guard to the region cap would refuse it. Measuring
them means measuring per region, which has not been done, so they are recorded
as unmeasured rather than assumed safe.

### What is still not bounded

The ceilings now hold for a *single* request. Eight operations may still run
at once with one of them heavy, so the worst case is one 351 MB heavy
operation beside seven smaller ones. That total has not been measured end to
end under real concurrency, and nothing here establishes that it fits.

## 5. What is now locked by tests

`tests/performance/test_algorithmic_cost.py`, 6 tests, about 2 s:

| Test | Guards | Form |
|---|---|---|
| `test_six_frame_translation_does_not_translate_codon_by_codon` | C-01 | call count |
| `test_orf_analysis_does_not_translate_codon_by_codon` | C-01 | call count |
| `test_codon_work_does_not_grow_with_sequence_length` | C-01's shape, not just its size | call count at two lengths |
| `test_the_call_counter_counts_and_restores` | the instrument itself | assertion |
| `test_orf_analysis_allocation_stays_proportional_to_length` | C-02's quantity | allocation per base |
| `test_restriction_scanning_stays_linear_in_length` | future quadratic regression | ratio of per-base costs |

**No test here asserts a wall-clock duration.** Three count calls into
Biopython, one counts allocation, and one compares two per-base costs measured
in the same process so machine speed cancels. A test that asserted "under
200 ms" would fail on a loaded CI runner and teach nobody anything.

The call counter patches `Bio.Seq.Seq.translate` on the class rather than a
module's imported name. Patching the name only sees calls made through that
module, so a revert that translated codon by codon through a different import
would have been counted as making no calls at all — and the test guarding
against exactly that would have passed with the defect present.

`tests/performance/test_workload_limits.py`, 11 tests, under 0.1 s:

| Test | Guards |
|---|---|
| `test_a_request_at_the_ceiling_fits_the_memory_allowance` | the ceiling against its measured rate — this is the one that fails on the old 25 Mbp figure, at 7,575 MB against 351 |
| `test_the_orf_ceiling_is_not_above_the_heavy_threshold` | a ceiling above the threshold would let several maximum requests share general slots |
| `test_an_oversized_request_is_refused_and_says_why` | the refusal names the limit, the memory bound, and that the desktop has none |
| `test_an_unmeasured_operation_still_refuses_without_the_memory_sentence` | no megabyte claim for an operation whose cost was never measured |
| `test_a_request_at_exactly_the_ceiling_is_accepted` | off-by-one the other way |
| `test_the_allowance_leaves_room_for_the_other_slots` | one heavy operation cannot claim the whole budget |

These are arithmetic over recorded constants, not benchmarks, so they are
instant and cannot flake. **What they cannot check is whether the recorded
rate is still true** — a change that doubled allocation per base would leave
them passing, because they compare the ceiling against the *stored* rate. That
is what the allocation test in the first file is for.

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
