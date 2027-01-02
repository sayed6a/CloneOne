# Third-party licensing assessment

A required deliverable of the Protein Production Designer programme, and the
gate on Phase 4. Written for the developers deciding what may be integrated,
and for whoever signs off on distributing the result.

Assessment date: 19 December 2026. Companion data:
`third_party_licensing.csv`.

**Why this came before Phase 2.** CloneOne became GPL-3.0-or-later with a
public repository on 18 December 2026. That makes the licence question
sharper than it was under the previous proprietary licence, because the
project now grants every recipient the right to use, modify and redistribute
the whole work, including commercially. A component that cannot travel on
those terms cannot be part of the work. Finding that out after building
against it wastes the build.

**Method.** Every "stated" term below was read off the licensor's own page
during this assessment and is quoted. Where a page did not state a term, this
document says so rather than filling the gap. Tools not yet checked are marked
`NOT VERIFIED` and are not guessed at. I am not a lawyer; the licence *texts*
below are quoted facts, the tiering is an engineering judgement, and anything
that ends up shipped should have a human confirm it.

---

## 1. The finding that decides the architecture

**Phase 4 as written cannot be implemented by bundling.** The three most
prominent predictors it names each forbid, in their own words, exactly the
integration the phase implies.

SignalP 6.0's academic agreement is the clearest. Its licensees:

> agree to not give the program to third parties or grant licenses on
> software, which include the Software, alone or integrated into other
> software, to third parties

and may not

> redistribute, encumber, sell, rent, lease, sublicense, or otherwise transfer
> rights to the Licensed Software

It is also restricted to

> academic users only (from publicly funded academic, education or research
> institutions)

with everyone else required to "obtain a commercial license", and
"[m]odification of the source code is prohibited".

IUPred2A is the same shape:

> IUPred2A software is available for free only for academic users and it
> cannot be used for commercial purpose

> I will not redistribute the software to others

PROSITE is a different and worse problem, because it is *data* under a named
standard licence: **CC BY-NC-ND 4.0**. NonCommercial contradicts a freedom
CloneOne grants to everyone who receives it, and NoDerivatives forbids
building derived profile data. Its page is explicit that commercial users pay

> irrespective of the method by which they access the database

so routing round it by calling a web service changes nothing.

### What follows

Three tiers, applied in `third_party_licensing.csv`:

- **Tier A — may be bundled.** GPL-3-compatible and redistributable. Can be a
  declared dependency and can ship in the Mac and Windows apps.
- **Tier B — adapter only.** Invoked as a separate program the *user* has
  installed under their own licence. Never a dependency, never in the
  installer, never modified. CloneOne must run correctly with it absent.
- **Tier C — do not bundle at all**, and do not derive data from it.

The Tier B pattern is what makes the restricted predictors usable at all: a
licence that forbids redistribution does not forbid a user running the program
they installed, and CloneOne calling it as a separate process is not
distribution. **This makes Phase 19's "graceful fallback" a licence
requirement, not a nicety.**

## 2. What may be bundled

Verified this assessment:

| Component | Licence | Verified from |
| --- | --- | --- |
| PyHMMER | MIT AND BSD-3-Clause AND BSD-2-Clause | PyPI `license_expression`, 0.12.3 |
| **Pfam-A HMM library** | **CC0 1.0** | Pfam `relnotes.txt` r39.0, §12 |
| InterProScan | Apache-2.0 | repository `LICENSE` |
| biotite | BSD-3-Clause | PyPI, 2.0.0 |
| freesasa | MIT | PyPI, 2.2.1 |
| fair-esm (code) | MIT | PyPI, 2.0.0 |
| AlphaFold code / parameters | Apache-2.0 / CC BY 4.0 | repository README |
| Foldseek | GNU GPL v3.0 | Bioconda package metadata and the project's stated licence — **not read from the repository's own `LICENSE` file**, which is the verification this table's other rows carry. Treat it as provisional until someone reads that file |
| AlphaFold DB model data (EMBL-EBI) | CC BY 4.0, academic and commercial | EMBL-EBI's licence and disclaimer PDF, which also makes use subject to EMBL-EBI's terms of use |

**Foldseek's licence is the easy case and was still the one to check.** It is
GPL-3.0, the same licence family as CloneOne, so bundling it would raise no
licence question at all — which is precisely why the reason it is *not* bundled
has to be recorded as what it actually is. It is left out for size: the binary
and the structure databases it searches are far larger than this application.
Nothing is vendored, nothing is adapted, nothing is linked; CloneOne finds the
program on `PATH` and runs it as a subprocess, which is the same relationship
§3.2 records for EMBOSS and needs no GPL-version resolution either.

**Neither AlphaFold's code nor its parameters are reached at all.** The row
above is about the Apache-2.0 program and the CC BY 4.0 weights, and CloneOne
uses neither: it reads *published model files* from AlphaFold DB, which are the
CC BY 4.0 data row, and runs no prediction. The distinction matters because the
two are often quoted together — a project that ships AlphaFold has an
Apache-2.0 question to answer and a weights question to answer, and this one has
neither.

**The audit's recommendation survives.** It proposed PyHMMER with Pfam-A for
domain annotation on the grounds that it fits the licence, and that now rests
on read terms rather than on assumption. Pfam's own release notes say:

> This database is free; you can redistribute it and/or modify it as you wish,
> under the terms of the CC0 1.0 license, a "no copyright" license

> You can copy, modify, distribute and perform the work, even for commercial
> purposes, all without asking permission.

CC0 is a public-domain dedication, so it imposes nothing that GPL-3 cannot
satisfy. Pfam-A is 628 MB compressed, so "bundleable" is a licence statement,
not a packaging recommendation — a download-on-demand cache is the sane shape.

**DeepTMHMM is the one genuinely mixed case.** Its page says the software is
"made freely available here for both academic and commercial purposes", but
also that "[f]or commercial users wishing to run the software on their own
servers, a commercial license is required". Redistribution is not stated
either way. Tier B until someone asks BioLib directly.

## 3. What is not yet verified

Six rows remain `NOT VERIFIED`, and they are not assumed to be anything:

- The rest of the DTU suite — TMHMM 2.0, DeepLoc, NetSurfP, NetNGlyc,
  NetOGlyc, NetPhos, TargetP, LipoP — plus Phobius. These share a publisher
  with SignalP, which is a reason to check each one, **not** a reason to
  assume SignalP's terms, and equally not a reason to assume they are looser.
- PSIPRED and JPred (Phase 4.2), MobiDB-lite (the candidate replacement for
  IUPred), Protein-Sol, CamSol, SOLpro, TANGO.
- MEROPS, CAZy, BRENDA, SABIO-RK, MetalPDB (Phase 4.4). Several of these are
  reputed to be restrictive, which is exactly why a reputation is not enough.
- ESM and ColabFold *weights*, as distinct from their MIT code. The
  `colabfold` package flags this itself in its own PyPI metadata: "MIT, but
  separate licenses for the trained weights".
- **NCBI GenBank flatfiles.** `tests/science/data/` holds the pBR322 and
  pUC19 records. These are *already redistributed by the public repository*,
  so their terms should be confirmed rather than queued. Not checked here.

UniProtKB was on this list and has been resolved — see §3.1. EMBOSS was added
to the repository's reference data on 1 January 2027 and is assessed in §3.2.

### 3.1 UniProtKB: resolved, and it needed an attribution

The four UniProtKB records vendored during the ProtParam ground-truth work are
**CC BY 4.0**, stated in the UniProt release README:

> We have chosen to apply the Creative Commons Attribution 4.0 International
> (CC BY 4.0) License (https://creativecommons.org/licenses/by/4.0/) to all
> copyrightable parts of our databases.
>
> (c) 2002-2024 UniProt Consortium

That permits redistribution and commercial use, so the records may stay, and
Tier A applies. But CC BY requires attribution on redistribution, and there was
none: the test module cited UniProt as a scientific source, which is not the
same act. `THIRD_PARTY_NOTICES.md` now carries the attribution, alongside the
fact that the records reach the repository but not the application —
`pyproject.toml` packages only `cloneone*`, so no test data is in the wheel,
the Mac app or the Windows installer.

Worth noting how this was found: the records were committed on 18 December
during work that had nothing to do with licensing, and the obligation surfaced
only because this assessment went looking. That is the part worth fixing rather
than noting, so it is now held by a test:
`test_every_vendored_reference_record_is_attributed` in
`tests/test_ip_compliance_v2181.py` fails if any file in `tests/science/data`
has no row in the notices, if a row names a record that has gone, or if a row
names a record without stating its terms. The notices name each file in full
for the same reason — the first version of the check used the wildcards the
table already had, and a newly added `uniprot_P12345.json` passed it, inheriting
terms and a retrieval date recorded for four other accessions.

UniProt's own help pages could not be read at all — they render client-side
and return a fallback message — and the licence came from the FTP release
README instead.

InterPro's own about page could not be read at all — it renders client-side
and returned only a loading placeholder. Pfam's licence was found in the FTP
release notes instead, which is the more specific source anyway.

### 3.2 EMBOSS: nine pKa values, and why they are attributed anyway

The `Epk.dat` pKa set is transcribed into `tests/science/reference_data.py` to
measure how much of a reported pI is the choice of pKa values rather than the
protein. Read 1 January 2027 from EMBOSS 6.6.0 as Debian packages it.

The terms, from the packaged copyright: **the EMBOSS Licence** — applications
under the GNU General Public Licence, the AJAX and NUCLEUS libraries under the
LGPL. The packaged text does not state a GPL *version*, which matters for code
and does not arise here.

It does not arise because nothing that the licence governs has been taken. No
EMBOSS file is vendored, no EMBOSS code is adapted, and `iep` is not
reimplemented: the bisection beside the values was written for this repository
from the Henderson–Hasselbalch equation, and deliberately does not reproduce
`iep`'s options or terminal handling. What is reproduced is nine numbers that
the file itself labels "Original EMBOSS values" — pKa values of amino acids,
which are measurements of the world and not anyone's expression.

They are attributed in `THIRD_PARTY_NOTICES.md` regardless, for the reason the
UniProt case established: the test of whether to attribute is not whether the
law compels it. The set is the one EMBOSS is known by, a reader deserves to
know which set produced a number, and nine lines of notice are cheaper than the
argument about whether nine numbers are property.

Two consequences worth recording:

- Had the plan been to *run* `pepstats`, rather than to use its pKa set, the
  unstated GPL version would have needed settling first. It is the cheaper
  route that avoided the question, not a judgement that the question is
  unimportant.
- The same distribution ships the Bjellqvist set as `Epkexpasy.dat`. It is
  **not** used here. Checking CloneOne against it would be checking Biopython's
  transcription of a table against EMBOSS's transcription of the same table,
  which is the circularity this whole exercise exists to escape.

## 4. Consequences for the programme

1. **Phase 4 is unblocked only for Tier A.** Domain and family annotation via
   PyHMMER and Pfam-A can proceed. Signal peptide, transmembrane topology and
   disorder cannot be built as bundled features at all, in any sequencing.
2. **Build the adapter layer before the first adapter.** Detection, absence,
   version reporting and refusal-to-substitute are shared infrastructure, and
   Phase 19 requires "[n]ever silently substitute an unvalidated heuristic for
   an unavailable scientific predictor". CloneOne already behaves this way in
   prose — `protein_profiling` states plainly that it "does not claim to
   reproduce SignalP, DeepTMHMM, InterPro, Pfam, CDD, UniProt" — and that
   discipline now has to hold in code.
3. **Drop PROSITE from the plan**, or treat it as a user-supplied resource
   that CloneOne never ships and never derives from.
4. **Prefer importing structures over predicting them.** Accepting a
   user-supplied PDB or mmCIF sidesteps both the weights licensing and the GPU
   requirement, and Phase 4.2 already says structure prediction must not be
   required for ordinary analysis.
5. **Record the licence beside the adapter.** `method_sources.py` already
   catalogues where a *method* comes from under a stable id; the licence of an
   external *tool* belongs in the same place, so an export can state it.

## 5. Limitations

- Terms were read on 19 December 2026 and licensors change them. The dates and
  versions above are recorded so a re-check has something to compare against.
- Three statements came from the fetch tool's summary of a long page rather
  than its verbatim text: SignalP's academic-download sentence on the service
  page, and AlphaFold's Apache-2.0 quote. The SignalP terms quoted in §1 are
  verbatim from the licence agreement itself and do not depend on that.
- No clause was interpreted beyond what it says. Whether a given bundling
  arrangement satisfies GPL-3 in a particular jurisdiction is a legal
  question, not one this document answers.
