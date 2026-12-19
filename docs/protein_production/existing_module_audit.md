# CloneOne protein modules — repository audit

Phase 1 of the Protein Characterization and Recombinant Protein Production
Designer programme. Written for the developers and scientists who will build
Phases 2–21.

Audit date: 18 December 2026. Commit: `83a285d`.

Method: every claim below comes from reading the implementation, not the UI
labels or the documentation. Where this document says a value is calculated by
a named algorithm, the coefficients were read in the source.

---

## 1. Headline finding

**The premise that this module may contain placeholder or scientifically
unreliable values is not borne out.** The existing protein code is unusually
disciplined. Published models are implemented with their exact coefficients,
each carrying the paper that fixes them, and the modules refuse to over-claim —
often explicitly, in prose, in their own docstrings.

Three examples, quoted from the source:

- `services/protein_solubility.py`: *"The 1991 paper reads its probability of
  solubility off a figure, not a formula, so no probability is reported here:
  the margin and the call are."*
- `services/protein_aggregation.py`: *"Nothing here predicts a yield or a
  probability: an aggregation 'hot spot' is a sequence-derived flag, to be
  confirmed experimentally."*
- `services/protein_profiling.py`: *"It does not claim to reproduce SignalP,
  DeepTMHMM, InterPro, Pfam, CDD, UniProt, HHpred, PHROGs, or other external
  resources."*

`build_protein_properties` refuses to compute formula-dependent properties at
all when the sequence contains an ambiguous residue, returning composition and
an explicit limitation instead of a number derived from an incomplete sequence.

The practical consequence for this programme: **there is little to correct and
a great deal to extend.** The audit's value is in locating the real gaps, not
in finding bad science.

## 2. What is implemented, and by what method

### 2.1 Deterministic physicochemical properties

`cloneone/services/protein_analysis.py` (508 lines) is the core. It delegates to
Biopython's `Bio.SeqUtils.ProtParam.ProteinAnalysis` for molecular weight,
isoelectric point, instability index, GRAVY and molar extinction coefficient,
and computes the rest itself:

| Property | Source of the number |
| --- | --- |
| Molecular weight | `ProteinAnalysis.molecular_weight()`, average isotopic masses |
| Theoretical pI | `ProteinAnalysis.isoelectric_point()`, Bjellqvist pKa set |
| Instability index | `ProteinAnalysis.instability_index()`, Guruprasad DIWV |
| GRAVY | `ProteinAnalysis.gravy()`, Kyte–Doolittle mean |
| Extinction coefficient | `molar_extinction_coefficient()`, reduced and cystine limits |
| Aliphatic index | Ikai formula written out inline: `A + 2.9V + 3.9(I+L)` |
| Half-life | `_HALF_LIFE` N-end-rule table, selectable model context |
| Atomic composition | `_atomic_composition`, residue formula summation |

Every returned dictionary carries an `assumptions` map and a `limitations`
list. The instability index ships with the caveat that 40 is *"predictive, not
an experimental measurement"*, and `value_interpretations` states that neither
GRAVY nor pI has a universal optimal range for expression.

Mole percentages for the Ikai formula are taken from exact counts rather than
the display-rounded composition, with a comment saying why.

### 2.2 Solubility and aggregation

Three published models, implemented from their papers:

- **Wilkinson–Harrison** (`protein_solubility.py`) — the canonical variable and
  the 1.71 discriminant, with the Davis (1999) coefficient revision and the
  Idicula-Thomas & Balaji (2005) restatement. Reports margin and call, never a
  probability.
- **Solubility-Weighted Index** — Bhandari, Gardner & Lim (2020) per-residue
  weights and their published logistic. The test asserts individual weights to
  sixteen significant figures.
- **AGGRESCAN** (`protein_aggregation.py`) — the de Groot (2005) a3v
  experimental scale, the Conchillo-Solé (2007) window rule, virtual terminal
  residues, `HST = -0.02`, and the derived hot-spot areas.

### 2.3 Evidence and provenance architecture

This is the most consequential finding for Phase 15. **Most of what Phase 15
asks for already exists.**

`cloneone/core/contracts.py` defines `EvidenceKind`:

```python
DIRECT_CALCULATION   = "direct_sequence_calculation"
DATABASE_ANNOTATION  = "database_annotation"
IMPORTED_ANNOTATION  = "imported_annotation"
MOTIF_PREDICTION     = "motif_based_prediction"
MODEL_PREDICTION     = "model_based_prediction"
AI_RECOMMENDATION    = "ai_assisted_recommendation"
```

That enum is, almost exactly, Phase 15's requirement to distinguish measured
from calculated from model-predicted from database-derived results.
`EvidenceRecord` carries `method`, `source_id`, `confidence`, `limitations`;
`ResultEnvelope` carries `tool_id`, `method_version`, `input_ids`.

`cloneone/services/method_sources.py` is the citation catalogue those records
resolve against — one paper, one stable `source_id`, reused across modules so
a result built from two modules cannot carry a dangling reference. Its policy
on unknown fields is already the one this programme demands: *"Where a DOI or a
URL was not already recorded in the project, the field is left empty rather
than guessed at."*

**Phase 15 should extend this, not rebuild it.** What is genuinely missing is
the versioned *rule* object and conflict resolution between disagreeing
predictors.

### 2.4 Scientific reference testing

`tests/science/` already implements Phase 18's "scientific reference tests"
idea, with vendored NCBI GenBank records (pBR322 J01749.1, pUC19 L09137.2) so
the checks run offline. Its stated principle is the right one: *"The point of
these tests is not that the code agrees with itself … but that it agrees with
the literature and with the sequence databases."* Protein translation is
checked against the curator-deposited `/translation` qualifier rather than
against another algorithm's opinion.

### 2.5 Host and construct layer

`expression_hosts.py` holds a curated `HOST_CATALOG` with bounded alias
resolution and per-entry caveats that are careful about exactly the right
thing — Rosetta's entry notes that the preset *"does not model its tRNA
supply"*, and C41/C43's that their phenotype *"is not a separate
codon-frequency table"*. `expression_host_analysis.py` compares nine host and
compartment contexts against five expression goals.

Codon optimisation, CAI, GC and the cloning workflow already exist
(`services/expression.py`, `protein_dna_design.py`, `goi_optimization`) and are
covered by `tests/science/test_codon_tables.py`. **Phase 6.4 should call into
these rather than reimplement them.**

## 3. The real gaps

Of 45 audited features: 16 implemented and validated, 7 partially implemented,
3 implemented but insufficiently validated, 19 missing. Full detail in
`feature_gap_matrix.csv`.

### 3.1 The validation gap — now closed, except for pI

When this audit was written there was no ProtParam ground-truth test, so the
correctness of the deterministic properties rested on trusting Biopython.
`tests/science/test_protein_properties_ground_truth.py` now closes most of it,
over four vendored UniProtKB reference proteins (lysozyme C, haemoglobin alpha,
bovine serum albumin, bovine cationic trypsin):

| Property | Anchored against | Result |
| --- | --- | --- |
| Residue count | UniProt `length` | exact |
| Average mass | UniProt `molWeight` | within 1 Da (their rounding); worst case 0.64 Da |
| Extinction coefficient | Gill & von Hippel constants, recomputed | exact, both limits |
| GRAVY | the second Kyte–Doolittle table in `protein_profiling` | agrees to 1e-6 |
| Aliphatic index | Ikai formula recomputed from composition | agrees to 1e-6 |
| Molecular formula | cross-checked against counts, plus a nitrogen-fraction check | consistent |

**Two things remain uncovered, deliberately rather than by omission.**

*Theoretical pI has no external anchor.* ExPASy publishes the Bjellqvist pKa
set, but transcribing it from memory would invent the ground truth the test
exists to supply, and Biopython's own table cannot be used to check Biopython.
The test verifies the defining property instead — net charge is zero at the
reported pI, to 1e-3. That catches a pI which is not a root of the charge
equation; it would not catch the wrong root of the right equation. Obtaining
real ProtParam or PEPSTATS pI values for this four-protein panel is the
remaining task, and is the last `Implemented but insufficiently validated` row
in the matrix.

*The instability index is not covered.* Guruprasad's DIWV matrix is not held in
this repository in any published form, and the index is already declared a
heuristic rather than a measurement, so no downstream number depends on it.

**One correction to this audit.** It originally recorded the molecular formula
string as missing. It is not: `_atomic_composition` already returns
`formula`, `counts` and `total_atoms`, e.g. `C705H1116N214O204S12` for
lysozyme C. The error was found by the ground-truth test failing against the
shape this document asserted, which is a fair argument for writing the tests
before trusting the audit.

### 3.2 Prediction gaps, in priority order

Correctly labelled as candidates today, but absent as real predictions:

1. **Signal peptide** — no cleavage site, no mature sequence, no Sec/Tat/Lipo
   class. Only a declared hydrophobic-window heuristic and motif matches.
2. **Transmembrane topology** — the same heuristic; no helix count, no in/out.
3. **Functional annotation** — four regex motif candidates in
   `COMMON_MOTIFS`, explicitly not domain calls. No Pfam, no InterPro, no EC.
4. **Secondary structure and disorder** — absent entirely. Note that
   Biopython's `secondary_structure_fraction` is a composition statistic, not a
   prediction, and must not be presented as one.
5. **Structure import and structure-dependent properties** — no PDB/mmCIF
   import, so no solvent accessibility or surface hydrophobicity.

### 3.3 Phases 7–14 are essentially greenfield

Grep confirms no chemical buffer knowledge anywhere — no pKa values, no Tris,
HEPES or imidazole. No chromatography, no resins, no fusion-tag table, no
chaperone plasmids, no mass-balance calculators.

What exists is *educational* text in `cloneone/learning.py` describing
purification and buffer-compatibility concepts, and a single advisory sentence
at `expression_host_analysis.py:216` mentioning MBP and SUMO.
`buffer_guidance_rows` in `services/expression.py` is a table formatter for
culture guidance, not buffer chemistry — the name is misleading.

## 4. Recommendations for sequencing the work

1. ~~**Add the ProtParam ground-truth test first.**~~ Done — see §3.1. The
   remaining piece is an external pI reference for the same four proteins.
2. **Extend `method_sources.py` and `EvidenceRecord` into the Phase 15 rule
   engine.** Do not build a parallel evidence system.
3. ~~**Treat the licence review as a gating task, not a Phase 19 afterthought.**~~
   Done — `third_party_licensing.md`. The answer was worse than assumed:
   SignalP's agreement forbids licensing software that includes it "alone or
   integrated into other software", IUPred2A forbids redistribution outright,
   and PROSITE is CC BY-NC-ND 4.0. Pfam-A is CC0 and PyHMMER is MIT/BSD, so
   recommendation 4 below survives. The one live obligation it found, CC BY
   attribution for the vendored UniProtKB records, is now held by a test rather
   than by memory. Original note follows.

   **Treat the licence review as a gating task, not a Phase 19 afterthought.**
   SignalP, DeepTMHMM, IUPred2A and AlphaFold weights each carry redistribution
   terms that decide whether a feature can be bundled, adapted or only linked.
   CloneOne is now GPL-3.0-or-later and public, which constrains this further
   than when the code was proprietary. **This blocks Phase 4.**
4. **Prefer PyHMMER with Pfam-A** for domain annotation; it is the viable route
   that fits the licence.
5. **Keep the existing refusal-to-over-claim discipline.** It is the most
   valuable property of this codebase and the easiest thing to lose while
   adding recommendation engines.

## 5. Limitations of this audit

- Static reading plus targeted greps; the modules were not executed against a
  benchmark panel. Correctness of individual numbers is inferred from the
  implemented formulae and existing unit tests, not re-derived.
- `expression_tools.py`, `expression_report.py`, `expression_architecture.py`
  and `expression_visualization.py` at the repository root were not read in
  depth; they are legacy top-level modules and may duplicate service logic.
- No licence review was performed. Section 4.3 names it as a gating task; it is
  not itself part of this audit.
- The UI inventory (Phase 16) and export inventory (Phase 17) were surveyed
  only far enough to establish that the protein report exports PDF alone.
