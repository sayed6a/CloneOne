# Independent scientific review packet

**For:** a qualified reviewer in molecular biology or genome editing who has
not worked on CloneOne.

**Asked of you:** confirm, correct or reject the scientific claims in two
catalogues that CloneOne currently publishes as *source-linked; pending
independent scientific review*. Expect two to four hours. Nothing here asks
you to read the program's source code or to endorse the software.

The catalogues under review are release `2026.08.29-r1`:

| Catalogue | Where | Size |
| --- | --- | --- |
| CRISPR effector rules | `cloneone/services/crispr_rules.py` | 4 rules, 6 cited sources |
| Scientific Guides | `cloneone/services/scientific_guides.py` | 29 articles, 30 cited sources |

Both files are plain Python holding only data and citations; they are readable
without running anything. Everything in them is reproduced below in the parts
that matter for review.

## What CloneOne claims, and what it does not

This framing decides what you are checking. CloneOne computes **no activity
score and no efficiency prediction** for any CRISPR effector. Every rule
records `on_target_method` as "not calculated", because no organism-agnostic
validated model is applied. The program enumerates sites that match a PAM and
a spacer length, screens candidate off-targets by mismatch count within the
loaded sequence, and states its limits.

So the question is not whether a scoring algorithm is well chosen. It is
whether **the stated rules are faithful to the cited literature**, and whether
**what the program declines to claim is declined clearly enough** that a
working scientist is not misled.

## Out of scope

- Program code, architecture, interface and tests.
- Every other scientific area: thermodynamics, RNA folding, protein
  properties, codon optimization and the rest each carry their own state in
  `VALIDATION_STATUS.md` and are not part of this review.
- Any judgement about fitness for a particular experiment, or any approval of
  the software as a device. CloneOne is research software; your review does
  not make it more than that.

---

## Part A — the four CRISPR effector rules

Only native DNA-targeting effectors are enabled. Engineered PAM variants, base
editors, prime editors, nickases and RNA-targeting effectors are declared
unsupported and are not inferred.

### A.1 The exact claims

Offsets are counted from the PAM-distal end of the oriented protospacer, and
the seed is the PAM-proximal segment used for off-target screening.

| Field | SpCas9 | SaCas9 | AsCas12a | LbCas12a |
| --- | --- | --- | --- | --- |
| Rule id | `spcas9-native-ngg` | `sacas9-native-nngrrt` | `ascas12a-native-tttv` | `lbcas12a-native-tttv` |
| Organism | *Streptococcus pyogenes* | *Staphylococcus aureus* | *Acidaminococcus* sp. BV3L6 | *Lachnospiraceae* bacterium ND2006 |
| Class / type | Class 2, Type II-A | Class 2, Type II-A | Class 2, Type V-A | Class 2, Type V-A |
| PAM (IUPAC) | NGG | NNGRRT | TTTV | TTTV |
| PAM side | 3' | 3' | 5' | 5' |
| Guide lengths offered | 20 | 21, 22, 23 | 23 | 23 |
| Default guide length | 20 | 21 | 23 | 23 |
| Seed side and length | PAM-proximal, 10 nt | PAM-proximal, 10 nt | PAM-proximal, 8 nt | PAM-proximal, 8 nt |
| Cleavage offsets (non-target, target) | 17, 17 | 18, 18 | 18, 23 | 18, 23 |
| Bulge-aware search | no | no | no | no |

The cleavage offsets encode blunt cleavage three bases upstream of the PAM for
both Cas9 rules, and staggered cleavage for both Cas12a rules. The spacer is
reported alone: **no scaffold, tracrRNA or direct-repeat sequence is appended**
by CloneOne for any effector.

### A.2 The sources each rule cites

| Source | Cited for |
| --- | --- |
| Jinek M et al. *Science* 2012;337:816–821. [10.1126/science.1225829](https://doi.org/10.1126/science.1225829) | SpCas9 RNA-guided cleavage, cut site ~3 bp upstream of PAM |
| Hsu PD et al. *Nat Biotechnol* 2013;31:827–832. [10.1038/nbt.2647](https://doi.org/10.1038/nbt.2647) | SpCas9 mismatch position, number and distribution affect specificity |
| Ran FA et al. *Nature* 2015;520:186–191. [10.1038/nature14299](https://doi.org/10.1038/nature14299) | SaCas9 NNGRRT PAM, activity with 21–23 nt guides |
| Zetsche B et al. *Cell* 2015;163:759–771. [10.1016/j.cell.2015.09.038](https://doi.org/10.1016/j.cell.2015.09.038) | Cas12a 5' T-rich PAM, crRNA architecture, PAM-proximal seed, staggered cleavage |
| Kleinstiver BP et al. *Nat Biotechnol* 2016;34:869–874. [10.1038/nbt.3620](https://doi.org/10.1038/nbt.3620) | As/LbCas12a 23 nt protospacer, 5' T-rich PAM, mismatch sensitivity |
| Tsai SQ et al. *Nat Biotechnol* 2015;33:187–197. [10.1038/nbt.3117](https://doi.org/10.1038/nbt.3117) | Sequence-only nomination is not validation |

### A.3 The off-target screen

Candidate off-targets are found **within the sequence the user loaded**, never
across a genome; CloneOne ships no genome and sends nothing to a server.

- The PAM is matched strictly, as written in the rule.
- Default thresholds: at most 4 total mismatches, at most 2 within the seed.
- Hits are ranked by a three-level label derived from mismatch counts: no
  mismatch; no seed mismatch and at most 2 total; at most 1 seed mismatch and
  at most 3 total; everything else below that.
- Bulges, DNA or RNA, are not searched at all.
- Bounds: 100 kb per target region, 10,000 candidate guides, 20 guides and 200
  hits per guide in an off-target run.

### A.4 Declared limits, carried in every export

Each rule ships its own limitations. In summary: sequence compatibility
establishes neither chromatin accessibility, editing efficiency nor biological
outcome; the seed length is a conservative screening segment and not a binary
specificity boundary; only canonical PAMs are enumerated; Cas12a staggered cut
positions are expected positions that may be heterogeneous; engineered variants
such as SaCas9-KKH are outside the native rules.

### A.5 Questions to answer for Part A

1. Is each PAM, guide length, seed definition and cleavage offset in the table
   above **faithful to the source cited for it**? Name any value you would
   change, and to what.
2. Are the cited papers still **appropriate authorities** for these claims in
   2026, or has a later finding superseded one of them?
3. The Cas12a staggered offsets (18, 23) are given as single expected
   positions. Is that an acceptable simplification with the stated caveat, or
   should a range be reported?
4. SaCas9 offers 21, 22 and 23 nt guides with 21 as the default. Is that the
   right default?
5. Is the seed-based screen described honestly — a conservative screen, not a
   specificity score — and are the default thresholds (4 total, 2 seed)
   defensible as a conservative starting point?
6. Does **omitting the scaffold or direct-repeat sequence** risk a user
   ordering an incomplete guide, and should the interface say more?
7. Is anything in the unsupported list wrongly implied to be supported
   anywhere you looked?

---

## Part B — the Scientific Guides catalogue

29 articles in three guides, each with a summary, principle, components,
workflow, use cases, advantages, limitations, validation steps, three to eight
factual fields, and one or more primary references.

| Guide | Articles | Covering |
| --- | --- | --- |
| Cloning Strategy Guide | 13 | restriction and directional restriction, TA, blunt, Gibson, Golden Gate, Gateway, In-Fusion, LIC, TOPO, yeast HR assembly, recombineering, CRISPR-assisted |
| Genome Integration Guide | 10 | allelic exchange, Lambda Red, integrases, transposons, yeast HR, mammalian HDR and safe harbour, plant T-DNA, phage BRED, CRISPR-assisted, integrating viral vectors |
| CRISPR-Cas System Guide | 6 | SpCas9, SaCas9, As/LbCas12a, Cas13a, Cas13b, Cas13d |

Every article carries a warning. 23 carry the standing one — *Educational
planning information only; verify the design and protocol experimentally* —
and six carry a stronger, specific warning:

| Article | Warning |
| --- | --- |
| the three Cas13 articles | *Educational only. CloneOne Stage 9 does not implement Cas13 guide design or RNA off-target prediction.* |
| CRISPR-assisted cloning | *Educational planning only. CloneOne does not simulate laboratory DNA capture efficiency or establish biosafety suitability.* |
| mammalian HDR / safe-harbor targeting | *Research-planning information only. CloneOne does not assess clinical safety, cell-line suitability or regulatory acceptability.* |
| integrating viral-vector profile | *High-level educational comparison only. CloneOne does not provide viral production instructions or certify biosafety.* |

Those six are where a reader is closest to work with clinical or biosafety
consequences, so they are worth your attention first.

### B.1 The Cas13 articles

Three articles describe RNA-targeting Cas13a, Cas13b and Cas13d. These are
**deliberately absent from the guide finder** — each states that there is no
DNA PAM and that protospacer-flanking preferences are ortholog-specific and not
implemented, and none lists a compatible tool. Whether that boundary reads
clearly to a user is one of the questions below.

### B.2 Reading the whole catalogue

The four fields above are a summary. To read all 29 articles in full, with
every reference, run this in a checkout:

```bash
python -c "from cloneone.services.scientific_guides import articles_markdown; print(articles_markdown())" > guides.md
```

`articles_csv()` and `articles_json()` give the same content in those formats.
If you would rather not run anything, ask the operator for the exported file.

### B.3 Questions to answer for Part B

1. In each article you examine, is the **principle** correct, and is the
   **workflow** in a sensible order with nothing essential missing?
2. Are the **factual fields** accurate, in particular the eight per CRISPR
   system article: class and type, effector, target molecule, PAM or PFS,
   guide architecture, targeting mechanism, cleavage pattern and off-target
   considerations?
3. Is each article's reference the **right primary source** for the method it
   describes, and is the method attributed to the right originators?
4. Are the stated **limitations** of each method adequate, or does one
   understate a well-known failure mode?
5. Do the **validation steps** amount to sound minimum practice for that
   method?
6. Do the Cas13 articles make it clear enough that CloneOne offers **no tool**
   for RNA targeting?
7. Are the six stronger warnings in B.1 **sufficient** where the subject
   touches biosafety, clinical use or viral vectors, and is there an article
   that should carry one and does not?
8. Is any article missing a method common enough that its absence would mislead
   someone comparing strategies?

---

## How to return the review

Prose is welcome, but a verdict per item is what gets recorded. For each rule
or article you examined:

| Item id | Verdict | Note |
| --- | --- | --- |
| e.g. `spcas9-native-ngg` | accept / accept with change / reject | what to change, and the source for it |

Please also state plainly:

- Your name, position and institution, and the areas you reviewed.
- Anything you did **not** examine, so the record is not read as wider than it is.
- Any competing interest.

An item you did not look at stays `pending independent scientific review`;
nothing is upgraded by silence.

## How the result is published

CloneOne is open source and publishes its review state in the application
itself, so a review changes what users see:

- `RULE_CATALOG_REVIEW_STATUS` and `GUIDE_CATALOG_REVIEW_STATUS` are shown in
  the guide finder's caption and written into every rule and guide export and
  manifest.
- `VALIDATION_STATUS.md` marks `crispr_guide_finder` as `review-required`
  solely because of this.
- `README.md` names this review as one of two requirements outstanding before
  public launch.

Your review will be committed to `docs/` as received, with your name and
statement of scope, alongside the engineering audit in
`docs/AUDIT_2026-11-21.md`. Tell the operator if you would rather be
acknowledged differently, or not named.

A review recorded here is a statement that a qualified person checked these
claims against their sources. It is **not** peer review of a publication, not a
benchmark against other software, and not evidence that any design works at the
bench. CloneOne states that separately and will go on stating it.

## Contact

Operator: Hizbullah Khan. Scientific correspondence: contact@cloneone.de.
Repository: <https://github.com/sayed6a/CloneOne>.
