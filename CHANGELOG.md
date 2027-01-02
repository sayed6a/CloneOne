# CloneOne Changelog

Releases run newest first, by date, not by version number. CloneOne's version
numbers are not monotonic. The pre-release series reached 2.13.x in late August
2026 and this file carried entries up to 2.19.1 by 4 September; the project then
renumbered for its first public release as 1.0.0 on 5 September and ran to 1.3.1
on 10 September, before resuming the earlier series at 2.20.0 in November. The
1.x entries therefore sit between 2.20.0 and 2.19.1, which is where they belong
in time. Sorting this file by version number would move them below 2.1.0 and so
imply that the first public release came before the 2.x work it in fact followed.

Only the five most recent sections carry dates. For the rest, the date a section
first appeared in this file is recoverable with `git log -S'## <heading>' --
CHANGELOG.md`.

## Unreleased

### Predicted structure evidence: AlphaFold DB and Foldseek (1 January 2027)

- **The protein screen can now read a predicted structure, and says whose it is.** CloneOne runs no structure prediction: AlphaFold 2 needs a GPU and a terabyte-scale sequence database, and carrying either would end this application's promise to work offline from a small installer. Instead it reads a model **AlphaFold has already published**, served by EMBL-EBI under CC BY 4.0, and reports the per-residue confidence in it.
- **Per-residue confidence is read from the model file, not from an API's fields.** AlphaFold DB stores pLDDT in the B-factor column, and the file format is stable in a way the endpoint is not — EMBL-EBI has announced breaking changes to the prediction endpoint. A file whose B-factor column is not on the 0–100 pLDDT scale is refused rather than read, because an experimental structure's B-factors measure atomic displacement and would otherwise produce a confident-looking disorder map of nothing.
- **The offline path comes first.** Download a model from `alphafold.ebi.ac.uk` in a browser, or use one you already hold, and the identical confidence profile is produced with no request made. The accession lookup is a convenience and nothing depends on it.
- **Foldseek finds structural relatives, on your own machine.** Foldseek is GNU GPL v3.0 — the same licence as CloneOne, so bundling would raise no licence question; it is left out for size. CloneOne finds it on `PATH`, builds the command, shows you that command, and reads the table back. Nothing is sent anywhere, and CloneOne downloads no database.
- **A construct with no model anywhere can still be searched.** Foldseek's ProstT5 mode translates a plain amino-acid sequence into its structural alphabet, so an engineered, chimeric or tagged sequence can be searched structurally without anything being folded. That mode has no alpha carbons, so Foldseek reports no TM-score and no LDDT: CloneOne **refuses to request those columns** rather than showing them empty, because a blank column in a table of similarity measures is read as a value rather than as an absence.
- **Nothing here predicts solubility or yield.** pLDDT is a model's confidence in its own output, and no published coefficient turns it into a probability of anything. A Foldseek hit is evidence about a *relative*: that a structural homolog was expressed, purified and solved says the fold can be handled, not that your construct will express. The published sequence-based solubility predictors disagree about their own ranking — SoluProt reports AUC 0.62, NetSolP 0.76 on its own set, and a 2025 preprint inverts the order — so no new solubility score was added.
- **The segmentation thresholds are CloneOne's display choices, so their cost is measured rather than asserted to be small.** Moving the order threshold between 50 and 70 — AlphaFold's own boundary between "low" and "confident", so the envelope is published even where the default is not — moves the reported start by 10 residues and the end by 9. That figure is asserted by test, recorded in `VALIDATION_STATUS.md` and shown on the screen, so a boundary is read as good to about ten residues rather than to the residue.
- **The screen says how much of your construct the model actually covers.** A model of an insert's parent protein and a construct carrying a tag and a linker are not the same molecule; where they differ, the panel says so rather than letting the confidence profile be read as though they were.
- **One new outbound path, and PRIVACY.md now names it.** The lookup sends the UniProt accession you typed and nothing else — no sequence, no file name, no identifier of yours — follows no redirects, and will fetch a model only from `alphafold.ebi.ac.uk` itself, so a download URL arriving in a JSON response that points elsewhere is refused rather than followed.

### Golden Gate internal sites, and the develop branch (1 January 2027)

- **Every internal Type IIS site is named, with its position and the strand it reads on.** The Golden Gate panels reported how many sites a vector or insert held and nothing more, so a user told the insert contained two BsaI sites had no way to domesticate the part. The positions were already being calculated and then discarded. The web panel and the desktop panel now render the same sentence from one formatter, so the two cannot report different positions for the same sequence.
- **A circular vector is scanned across its origin.** The panels scanned the vector as a linear sequence while the design engine scanned it as circular, so a recognition site spanning position 1 passed the panel unremarked and was refused only when the construct was built. A circular plasmid has no end for a recognition site to fall off, and the check now asks the question the topology implies. Origin-spanning sites are marked as such.
- **The `develop` branch is retired.** It carried no commit of its own, and every change arrives as a pull request into `main`. `security.yml`, `codeql.yml` and `tests.yml` now trigger on `main` alone. `pull_request` in `tests.yml` stays deliberately unfiltered, so a pull request into any branch still runs the suite, and CodeQL keeps its Monday schedule.

### Four delegated protein numbers now have outside values to answer to (1 January 2027)

The pI was the one protein property with no outside check of any kind, and the
reason recorded for that was half right. Biopython computes it, so Biopython's
own pKa table cannot check it, and transcribing Bjellqvist's pKa set from
memory would invent the ground truth the test exists to supply. What the
argument missed is that the set is published *with* an implementation — ExPASy's
Compute pI/Mw, from the group that produced the values — and an implementation
can simply be asked.

- **The four reference proteins were submitted to ExPASy and CloneOne agrees on
  all four**: 9.36 against 9.3646 for lysozyme C, 8.72 against 8.7169 for
  haemoglobin α, 5.82 against 5.8227 for serum albumin, 8.40 against 8.4006 for
  cationic trypsin. ExPASy prints two decimals, so the test allows 0.005 — its
  own precision — and not a looser figure chosen to pass.
- **The same queries report the monoisotopic mass, and it agrees to 0.005 Da.**
  That mass was previously checked only against CloneOne's own molecular
  formula, which catches a wrong formula but not CloneOne and the formula
  agreeing on a misread convention.
- **This is `cross-checked`, not `externally-anchored`, and the distinction is
  the point.** `VALIDATION_STATUS.md` reserves the stronger word for values
  this project did not compute and rules out "a second implementation of the
  same formula" — which is exactly what ExPASy is, the same pKa set over the
  same sequence. A pKa value wrong in both would pass. The gap matrix now asks
  for what would settle it: a second pKa set, or a measured
  isoelectric-focusing value.
- **The instability index went the same way, on the same day.** ExPASy's
  ProtParam computes it and prints it, so there was a third party to ask after
  all: the obstacle was only ever that nothing built inside this repository can
  check Biopython against Biopython. CloneOne agrees on all four — 19.86, 6.97,
  40.28, 21.57 — and ProtParam prints the stability call as a word, which serum
  albumin makes worth testing: at 40.28 it falls a quarter of a unit on the
  unstable side of the threshold of 40, which until now was tested only with
  homopolymers chosen by measurement. Same limit again: ProtParam sums the same
  DIWV matrix, so a wrong matrix would pass in both.
- **The aliphatic index and GRAVY were on the same pages**, so both now have an
  outside comparison too — 81.70/90.77/77.46/82.03, and −0.150/0.048/−0.429/
  0.016. GRAVY previously had only a second transcription of the Kyte–Doolittle
  table living in this repository, which catches a transcription error in
  either copy but not both being wrong the same way.
- **A second pKa set says how much of a pI is the method.** Agreement with
  ExPASy to 0.005 is the precision of one calculation repeated, which is easy
  to mistake for the precision of the quantity. Running the same
  Henderson–Hasselbalch bisection over the same sequences with **EMBOSS's
  `Epk.dat` set** instead of Bjellqvist's gives 9.2077, 8.9349, 6.0822 and
  8.0571 — deltas of −0.157, +0.218, +0.259 and −0.344. Two orders of magnitude
  more than the implementation agreement, in both directions, so it is a spread
  and not a correctable bias. **The tool now says so in its own limitations:**
  a reported pI is good to a few tenths of a pH unit whatever its decimals
  suggest. Nine EMBOSS pKa values are transcribed and attributed; no EMBOSS
  file is vendored and no EMBOSS code is adapted, and §3.2 of
  `docs/protein_production/third_party_licensing.md` records why the unstated
  GPL version in EMBOSS's packaged copyright did not have to be settled — the
  cheaper route avoided the question rather than answering it.
- The numbers are vendored in `tests/science/reference_data.py` with the
  date they were retrieved, attributed in `THIRD_PARTY_NOTICES.md`, and held to
  the panel by a test, so a fifth reference protein cannot join it and silently
  skip both checks.

### Deployment health check (1 January 2027)

- **A sleeping app is reported as asleep, not as an outage.** Streamlit Community Cloud puts an app to sleep after 12 hours without visitors, and the scheduled check failed each time. It now passes with a warning when Community Cloud says the app is asleep. Every other error still fails, and a release cannot be verified while the app is asleep.

### Pre-launch audit: safer public deployment (31 December 2026)

- **A public app that can read administrator secrets now refuses to start.** The check existed but was skipped when `CLONEONE_DEPLOYMENT_ROLE` was unset, and nothing acted on its result. An unset role now counts as `public`. To run the public app locally with administrator keys set, declare `CLONEONE_DEPLOYMENT_ROLE=local`.
- **`requirements.txt` carries exact versions generated from `uv.lock`.** It held minimum versions, so two deployments of the same commit could install different libraries.
- **One visitor can no longer lock the administrator out.** Five wrong sign-ins from anybody closed the form for everybody. The deployment-wide limit is now 50, the per-session limit stays at 5, and each further try is slower.
- **An authenticator code works once.** It could be reused until it expired.
- **Text passed to worker processes is always UTF-8.** It followed the machine's own encoding, and `sitecustomize.py` hid that by changing a standard-library function for the whole process.
- **An oversized NCBI taxonomy response is abandoned at the limit** instead of being downloaded in full and then refused.
- **`verify_cloneone.py` writes report files only when given `--output-dir`.** It left two files in whatever folder it was started from.
- **The deployment check reports an unsupported Python version.**
- **Desktop tests skip when the desktop extra is not installed**, instead of failing.

## 2.21.0 — CloneOne for Windows, and open source (19 December 2026)

CloneOne now also runs on Windows, is open source under GPL-3.0-or-later, and
is developed in a public repository. Much of the rest is the science being
checked against the literature and against values CloneOne did not produce.

The sections below are the work since 2.20.0 was tagged, newest first. They
were written under the 2.20.0 heading as the work was done and are moved here
unchanged, so builds made before this release also call themselves 2.20.0.

### The action pins Dependabot proposed (20 December 2026)

The last two of the five Dependabot pull requests asked for newer versions of
two actions, and both were raised before the actions here were pinned to
commit SHAs, so each proposed a bare mutable tag that would have undone the
pinning. The versions are taken; the pinning is kept.

- **`actions/checkout` moves from v4 to v7.0.1**, in all seven places it is
  used, and **`actions/setup-python` from v5 to v6.3.0**, in all five. Each is
  pinned to the commit the tag points at, with the tag in a comment beside it
  as before. Dependabot asked for `v7` and `v6`.

### The package updates Dependabot proposed (20 December 2026)

Five Dependabot pull requests had been open for between five weeks and three
months. Three of them asked for Python packages; this section is those three,
taken by hand so that nothing else in the pull requests comes with them.

- **`sgffp` accepts `>=0.21,<0.23`**, and the lock moves to 0.22.1. The range
  alone was not enough: `uv lock` keeps a version that still satisfies the
  constraint, exactly as it did for Pillow in December, so the package had to
  be named explicitly to move. Two messages in the application told anyone
  whose parse had failed to install `sgffp>=0.21,<0.22`, and the third-party
  notices recorded that range; all three now say `<0.23`.
- **Streamlit's pull request is obsolete.** It asked for 1.67.0, which this
  repository has pinned since 18 December.
- **PySide6 6.12.0 is not taken.** Its wheels are
  `macosx_14_0_universal2`, where 6.11.3 shipped `macosx_13_0_universal2`, so
  the upgrade raises the Mac app's floor from macOS 13 to macOS 14.
  `packaging/CloneOne.spec` declares `LSMinimumSystemVersion` 13.0 and the
  download page tells people in three languages that CloneOne needs "macOS 13
  Ventura or later". Taking the upgrade means dropping Ventura and changing
  all of that, which is a decision about who the application is for rather
  than a dependency bump, so it is left for the operator.

The other two pull requests asked for `actions/checkout` and
`actions/setup-python`, which are workflow changes and are taken separately.

### CodeQL Action v4 (19 December 2026)

The CodeQL workflow moves from v3, which GitHub is deprecating this month, to
v4.39.7, pinned to its commit like the other actions.

### Locked packages, Python 3.11 and the health check (19 December 2026)

- **`uv.lock` pinned packages with 31 known advisories.** pypdf moves from
  6.16.2 to 7.4.2, urllib3 from 2.7.0 to 2.8.1 and certifi from 2026.7.22 to
  2026.11.20, and `pip-audit` reports none for the lock. The security workflow
  resolved afresh and never read the lock, so it could not see them; it now
  audits the lock as well.
- **CloneOne could not start its workbench on Python 3.11**, which
  `pyproject.toml` declares as supported. `report_tools.py` had a backslash
  inside an f-string, a syntax error before 3.12. The tests workflow ran only
  3.12; it now also runs 3.11 and 3.13 on Linux.
- **An alignment's guide tree could depend on the Python version.** `sum()` rounds
  differently before 3.12, which decided ties between equally close pairs. The
  totals now use `math.fsum`, which rounds the same on every version.
- **The deployment check asked the wrong address.** On Community Cloud the
  public address redirects a visitor without cookies, so the check would have
  failed against a healthy app. It now asks the app's own server, below `/~/+`.

### CodeQL runs again, and the README agrees with the address (19 December 2026)

Two follow-ups to publishing the confirmed operator address and pinning the
workflow actions.

- **`README.md`'s launch blocker still said the address was "intentionally
  blank"** and told the reader not to replace it. `COPYRIGHT.md`, `PRIVACY.md`
  and `TERMS.md` were all updated with the address; the README was missed, so
  the repository contradicted itself about its own legal notice. It now records
  that the address is confirmed and published in three places with a test
  holding them together, and names the two requirements that genuinely remain:
  final approval of the privacy information and terms, and the independent
  scientific review of the CRISPR rule catalog and the Scientific Guides. That
  second item is what `VALIDATION_STATUS.md` points at for `review-required`,
  so it had to survive the rewrite.
- **The CodeQL workflow is unparked.** It was parked on 10 October 2026 because
  code scanning is limited to public repositories on the Free and Pro plans and
  this one was private: every upload failed with "Code scanning is not enabled
  for this repository", a plan limit rather than a finding. The repository
  became public on 18 December, so the reason is gone — but the workflow stayed
  parked at `workflow_dispatch`, and had analysed nothing since 10 October while
  `SECURITY.md` went on naming CodeQL among the checks that run. Pushes to
  `main` and `develop`, pull requests and a Monday schedule are restored, on top
  of the pinned action SHAs.

**`continue-on-error` is gone too.** It was there only while the upload could
not work, and the condition for removing it was that an upload be seen to
succeed. The first run after unparking did: every step of run 50540718999
passed, including `codeql-action/analyze`, which is the step that uploads. Code
scanning is therefore enabled now that the repository is public, so a failure
in this workflow is a real one and stops the run instead of being swallowed.

### A download can be checked before it is run (19 December 2026)

`SECURITY.md` noted that the Mac app is only ad-hoc signed and said nothing
about Windows, and there was no way for anyone to tell whether the installer
they downloaded was the one the build produced. Neither program is code-signed,
so a digest is the only check available; now there is one.

- **`tools/checksums.py`** records and verifies SHA-256 digests in the ordinary
  `sha256sum` format, with bare file names, so `shasum -a 256 -c
  SHA256SUMS.txt` works without CloneOne. A test checks the system tool agrees
  with the list rather than only checking the list against itself.
- **The Windows build writes `SHA256SUMS.txt`** beside the installer and the
  zip, recording whatever was actually built: a `--no-installer` build leaves
  no line promising a file that is not there.
- **The workflow re-checks the digests and publishes them to the run
  summary**, then keeps the list with the artifact. The run summary is the
  point: it belongs to the run, not to a file host, so an installer served
  from somewhere else can still be held against what CI built.
- **`SECURITY.md` has a section on checking a download**, with the PowerShell
  and `shasum` commands, the SmartScreen and Gatekeeper warnings, and the
  manual step for the Mac zip, which is still made by hand.

**What it is careful not to claim.** A matching digest shows a download arrived
whole and matches the build. It does not show who produced it: a list published
beside the file it describes is only as trustworthy as whoever published both,
so anyone able to replace a download can replace the list next to it. A test
pins that wording in the published summary, because overstating it would be
worse than publishing nothing. Code signing remains outstanding on both
platforms.

Suite: 2420 passed, 4 skipped.

### The validation file is held to the repository (19 December 2026)

`VALIDATION_STATUS.md` arrived hand-written, which meant it would start
drifting the moment a tool was added, renamed or retired. It now has the same
kind of guard as the third-party notices.

- **`tests/test_validation_status.py`** checks that every tool in
  `cloneone/data/public_tools.json` has a row and every row names a tool still
  in the registry; that every state claimed is one the file defines and every
  state defined is claimed by something; that every test file cited as evidence
  exists; and that the count in the prose, the rows in the table and the size
  of the registry agree.
- **Every test file is now named in full**, where three were cited by bare
  filename. The notices table taught the same lesson a few hours earlier: a
  path that is not exact cannot be checked exactly.
- **What no test can check is whether a state is deserved.** Nothing can decide
  that `externally-anchored` is the right word for a given tool. These catch
  the claim that has quietly stopped corresponding to anything, which is the
  failure that actually happens.

All seven ways of breaking the file were tried against the tests before they
were kept: a tool added to the registry, a row deleted, a tool renamed in the
file only, an undefined state claimed, a defined state nothing claims, a cited
test file that does not exist, and a prose count that disagrees with the table.

### Every tool says what its validation actually is (19 December 2026)

`README.md` has long said that "tools that have not passed their scientific
validation stage remain disabled". That was easier to state than to check, so
`VALIDATION_STATUS.md` now sets out, for each of the fifteen registered tools,
what the validation consists of.

- **The states are not `validated` / `not validated`.** That split hides the
  difference between a number checked against an outside authority and a number
  checked against a second run of the same code, which is the whole question.
  A tool is `externally-anchored`, `cross-checked`, `delegated`,
  `internally-tested`, `declared-heuristic` or `review-required`, and most
  carry more than one, because their outputs do not all have the same standing.
- **`protein_analysis` is set out output by output.** Mass and extinction
  coefficient are anchored outside the project; GRAVY is cross-checked against
  a second transcription of the Kyte-Doolittle table; the pI is only checked
  for the defining property that net charge is zero there; the instability
  index is not covered at all. The two gaps are named rather than averaged away.
- **`codon_optimization` is marked `declared-heuristic`**, because
  `expression_tools.py` calls its host tables prototype presets in its own
  source. There is nothing to validate it against, and saying so is more useful
  than leaving it in a list of working tools.
- **`crispr_guide_finder` is marked `review-required`**, which is what the
  README's own launch blocker has always said about the rule catalogue.

Writing it turned up two documents that described the RNA folding model as
weaker than it is, both predating the work that improved it:

- **`THIRD_PARTY_NOTICES.md` said yeast tRNA-Phe does not fold into its
  cloverleaf**, scoring it 8.8 kcal/mol worse than a hairpin. The suite asserts
  the opposite and passes: the cloverleaf is found, all 21 base pairs in the
  right place, at -23.4 kcal/mol against the -22.3 mfold 3.0 publishes for the
  same molecule, with the acceptor stem scored stack by stack as mfold prints
  its own working.
- **`nucleic_thermodynamics.py` listed the stable-tetraloop table and coaxial
  stacking as absent.** `RNA_SPECIAL_HAIRPINS` holds the measured triloop,
  tetraloop and hexaloop table, and flush coaxial stacking is implemented.
  Its limits list now names what is actually still missing, and points at
  `docs/SCIENTIFIC_LIMITS.md`, which was right all along.

Under-claiming is a smaller fault than over-claiming, but in a notices file it
is still a false statement about the software. Suite: 2403 passed, 4 skipped.

### The README stops calling the repository private (19 December 2026)

The repository went public on 18 December and the README went on describing
itself as private in three places. A public repository whose own README says
the source stays private asks the reader to decide which to believe, which is
a worse problem than either statement alone.

- **"Private operator/developer installation" is now "Installing from source"**,
  and says plainly that anyone may follow it. The deployment sections below it
  are still written for whoever operates the hosted service; that part was
  always true and is now said instead of implied.
- **The downloads section had the reasoning backwards.** It told the operator to
  put installers on a separate file host because release files "open only for
  people signed in with access". Public release assets download without an
  account. The warning worth keeping is the narrower one: workflow artifacts
  still need an account, so an installer that exists only as an Actions
  artifact has to be attached to a release or hosted elsewhere.
- **"The package version is 1.3.1" is now in the past tense.** It sits inside a
  note about the 8 September 2026 revision, which did ship as 1.3.1; written in
  the present tense it contradicted the 2.20.0 at the top of the same file.
- **A duplicated paragraph is gone.** The 9 September note appeared twice in the
  first twenty lines, the second copy a shortened version of the first.

### The notices and the reference data are held together (19 December 2026)

Yesterday's attribution gap was found by looking, not by a check, and the next
one would have needed somebody to look again. Now a test fails instead.

- **`test_every_vendored_reference_record_is_attributed`** reads the reference
  data table in `THIRD_PARTY_NOTICES.md` and compares it with what is actually
  in `tests/science/data`. It fails on a file with no row, on a row naming a
  record that is no longer there, and on a row that names a record without
  stating the licence or terms it is redistributed under.
- **The notices name each record in full**, where they used to say
  `uniprot_*.json` and `*.gb`. The first version of the check expanded those
  wildcards and passed when a fifth UniProt record was dropped in, which is
  exactly the mistake it was written to catch: a new record inheriting terms
  and a retrieval date recorded for four other accessions. A wildcard in that
  table is now a failure in its own right.
- **The claim that the records stop at the repository is checked too.** The
  section rests on `pyproject.toml` packaging only `cloneone*`, so nothing in
  `tests/` reaches the wheel, the Mac app or the Windows installer; a second
  test holds that line, since the attribution the app ships would otherwise be
  incomplete rather than merely unnecessary.

All five ways of getting this wrong were tried against the check before it was
kept, and each one failed the way it should.

### Reference data attributed, predictors assessed (19 December 2026)

The four UniProtKB records vendored yesterday for the protein ground-truth test
are under CC BY 4.0, which permits redistributing them and asks for attribution
in return. There was none: the test module cited UniProt as a scientific source,
which is a different act from attributing data the repository passes on. The
licence assessment that Phase 4 of the protein-production work was waiting for
is what found it.

- **`THIRD_PARTY_NOTICES.md` attributes the reference data** the repository
  vendors for `tests/science/`, and says where it does and does not travel:
  `pyproject.toml` packages only `cloneone*`, so no test data is in the wheel,
  the Mac app or the Windows installer. The notices file itself ships in the
  app's `licenses` folder, so the attribution goes out with each release.
- **The terms covering the two NCBI GenBank records are recorded as unverified**
  rather than assumed. They are redistributed by the repository too.
- **`docs/protein_production/third_party_licensing.md` assesses 21 components**
  against the fact that CloneOne is now GPL-3.0-or-later and public. SignalP's
  academic agreement forbids licensing software that includes it "alone or
  integrated into other software"; IUPred2A forbids redistribution; PROSITE is
  CC BY-NC-ND 4.0, where NonCommercial contradicts a freedom CloneOne grants to
  everyone who receives it. None of the three can be bundled, in any ordering of
  the work, so those predictors can only ever be called as a program the person
  installed themselves.
- **Pfam-A is CC0 1.0 and PyHMMER is MIT and BSD**, so domain annotation can be
  built as planned. Every term quoted in the assessment was read from the
  licensor's own page; six components nobody has checked yet say so instead of
  carrying a guess.

### Protein properties checked against outside values (18 December 2026)

The protein properties came from Biopython's `ProteinAnalysis` and the suite
checked the wiring around them, never the numbers themselves, so their
correctness rested on trusting the dependency. Four UniProtKB proteins are now
vendored under `tests/science/data/` — lysozyme C, haemoglobin alpha, bovine
serum albumin and bovine cationic trypsin — and the properties are checked
against values CloneOne did not produce.

- **Mass is checked against UniProt's own `molWeight`**, a curated database
  figure rather than a second run of the same formula. All four agree inside
  the 1 Da their rounding allows; the worst case is 0.64 Da. Residue counts
  match exactly.
- **The extinction coefficients are recomputed from Gill and von Hippel's
  published per-residue constants** rather than read back from Biopython, and
  match exactly at both the reduced and the all-cystine limit.
- **GRAVY is cross-checked against the other Kyte–Doolittle table** in the
  repository, the one `protein_profiling` carries, so a transcription slip in
  either would now show. The aliphatic index is recomputed from Ikai's formula.
- **Theoretical pI has no outside anchor and the test says so.** Transcribing
  the Bjellqvist pKa set from memory would invent the ground truth the test
  exists to supply, and Biopython's table cannot check Biopython. What is
  verified is that net charge is zero at the reported pI, which catches a value
  that is not a root of the charge equation but not the wrong root of the right
  one. The instability index is left uncovered for the same kind of reason.
- **The repository audit that asked for this test is in
  `docs/protein_production/`**, with a 45-row gap matrix. It records one
  correction: it had the molecular formula down as missing, and the formula is
  in fact already rendered. The ground-truth test found that by failing against
  the shape the audit asserted.

### The tests name their encoding, so Windows can run them (18 December 2026)

Once the workflows installed a Qt binding, the tests ran on Windows for the
first time and failed there while passing on Linux and macOS. Windows opens a
text file as cp1252 unless told otherwise, and cp1252 cannot decode the Chinese
in `ui_curated.json` at all, so two catalogue tests died on the file rather than
on anything they were checking.

- **Every `read_text`, `write_text` and text-mode `open` under `tests/` names
  `encoding="utf-8"`**: ninety calls across thirty-five files. The two that
  failed are fixed by this, and the rest can no longer break the moment a
  fixture gains an accented or non-Latin character.
- **The application was already right.** `cloneone/ui/i18n.py` reads the
  catalogues as UTF-8, and a check of every text read and write under
  `cloneone/` found no other place relying on the platform default. The German
  and Chinese interfaces were never affected on Windows; only the tests were.
- **Confirmed by running the suite with cp1252 as the default**, which is the
  fault Windows has: two failures before, and 2352 passed with none after.

### The static security scan passes, and is read (18 December 2026)

With the dependency scan fixed, the security workflow reached its static scan
for the first time and failed there on 50 findings. None was a way in, but the
High ones named a real smell and are changed in code rather than silenced. Of
its last hundred runs before today, this workflow failed a hundred times.

- **Every `hashlib.sha1` call says `usedforsecurity=False`.** The nineteen uses
  are widget keys, signatures that tell an upload has changed, and ids such as
  `feature-…` and `transcript-alignment:…`; not one authenticates anything.
  The flag says so, and it lets the calls work on a host in FIPS mode, where
  plain SHA-1 raises. The digests are unchanged to the byte, so no stored key
  or id moves. `scientific_evidence.py` already did this with MD5.
- **The four SQL warnings were read and are marked, not skipped.** In the
  library index only `_COLUMNS`, which is the record's field names, and the
  `ACTIVE_STATUSES` constant are ever put into a statement; every value from
  outside, the `LIKE` pattern included, is bound to a `?`. Each of the four
  carries `# nosec B608` and the reason, so a real injection somewhere else is
  still caught.
- **The five "hardcoded password" warnings are marked one by one** for the same
  reason. They are the name of an environment variable, the name of a session
  key, and the word `PASS` in tables of outcomes. Turning the rule off would be
  easier and would be the wrong trade in a public repository.
- **Four rules that match a shape of code are skipped in `pyproject.toml`**,
  each with its reason: importing `subprocess`, calling it with a list of
  arguments, importing `escape` from `xml.sax.saxutils`, and `assert`. Nothing
  in the tree passes `shell=True`, every call runs `sys.executable`, and
  sequence data reaches a worker on its standard input rather than in an
  argument. `escape` escapes text on the way out and parses nothing. The
  asserts narrow a type after a guard that has already raised.
- **The workflow passes `-c pyproject.toml`.** Bandit ignores `[tool.bandit]`
  unless it is pointed at the file, so without this the reasons above would be
  written down and have no effect.

### Streamlit 1.67.0 clears a vulnerable Pillow (18 December 2026)

The security workflow's dependency scan was failing, and the cause was not a
package CloneOne names. Streamlit 1.62.0 required `pillow<13`, which held
Pillow at 12.3.0, and every 12.x release carries 42 advisories that are fixed
only in 13.0.0. Streamlit 1.67.0 allows `pillow<14`, so the pin moved.

- **Streamlit is pinned to `1.67.0`** in `pyproject.toml`, `requirements.txt`
  and the third-party notices. `pip-audit -r requirements.txt`, the command the
  workflow runs, reports no known vulnerabilities again.
- **The lockfile had to be told.** `uv lock` keeps a version it has already
  resolved when nothing forces it up, and `reportlab>=4.2` was satisfied by the
  locked 5.0.1, which accepts any `pillow>=9.0.0`. The lock therefore still
  pinned the vulnerable Pillow after Streamlit had moved. It now holds Pillow
  13.0.0 and reportlab 5.1.3. The workflows resolve from `requirements.txt` and
  never read the lock, so only a `uv sync` would have installed the vulnerable
  build.
- **The lock also covers the desktop extra now**, which it had never carried:
  PySide6, shiboken6, PyInstaller and pytest-qt are in it, and `blinker`,
  `httptools` and `toml` are gone from it.
- **Two tests reached into a private Streamlit property.** In 1.67 the
  `AppTest.session_state` object is a restricted wrapper that no longer exposes
  `filtered_state`. Its own iteration and `items()` give the same filtered view
  of session state, so both tests use that documented mapping instead. No
  application code was involved.
- **The styling was checked against the new frontend.** Every `data-testid` the
  CSS depends on that resolved under 1.62 still resolves under 1.67, including
  the two that suppress Streamlit's own appearance menu. Four resolve to
  nothing, as they already did under 1.62.

### Open source again, under GPL-3.0-or-later (18 December 2026)

CloneOne is free software and its repository is public. The proprietary turn of
7 December is undone: what that day changed about licensing is changed back,
and the Primer3 decision that travelled with it is changed back too.

- **`LICENSE` carries the GNU General Public License version 3** once more, and
  `pyproject.toml` declares `GPL-3.0-or-later` in place of
  `LicenseRef-Proprietary`. `COPYRIGHT.md`, `TERMS.md`, `TRADEMARKS.md`,
  `ASSET_PROVENANCE.md`, `THIRD_PARTY_NOTICES.md`, `PRIVACY.md`, the README,
  `licenses/README.md`, the About box, Home's licence section in all three
  languages, and the Windows installer and file version all say so again.
- **The name and the logo are still not a licence to brand another product.**
  `TRADEMARKS.md` says again what the GPL does and does not grant: copy, modify
  and redistribute the source, but give a modified version its own name while
  saying truthfully that it is based on CloneOne. The logo is published with the
  source as the project's identifier.
- **The Windows app carries Primer3 again.** It was taken out only because the
  proprietary licence could not carry GPL v2 code; GPL v3 can. The build
  installs primer3-py, the C and Cython source of libprimer3 and its bindings
  travels inside the program in `_internal\primer3`, the GPL v2 text travels in
  `licenses\GPL-2.0.txt`, and each build carries `licenses\SOURCE.txt` naming
  the commit it was built from, so the corresponding source can be found.
  Primer design works straight after installing on Windows.
- **The Mac app still leaves Primer3 out**, and now says why honestly: that is
  where it was left when CloneOne could not carry GPL code, and it is a
  packaging choice rather than a licence requirement now that the two licences
  fit together. The tools that need it still name it and the exact command.
- **The Mac app's signing note is current**: ad-hoc signed and not yet notarised
  by Apple, rather than signed for the owner's Mac only.

The repository holds no signing key: `tools/trial_keys.py` refuses to create
the trial-key private key anywhere inside the project, so only the public key
and the generated trial codes are committed.

### Mac app: off-targets, copyable bases, a reset that resets (18 December 2026)

- **Off-target analysis is part of designing a primer.** The Mac screen never
  ran the local specificity search, and then read a result key the service does
  not produce, so no off-target result could ever appear; the web page did run
  it, so this was a Mac-only gap. Every design now searches the target itself,
  and any background record added to it, and the output carries an *Off-target
  analysis* section: each alternative binding site with its identity, its
  mismatch positions counted from the primer's 5' end, its 3' mismatches and a
  risk score, and the products a facing pair of those sites could give. Both
  pages format those rows from one place, `off_target_site_rows` and
  `unintended_product_rows`.
- **The sequence can be selected and copied.** The viewer's Sequence tab was
  painted, with no selection to make, so it now offers *Copy sequence* and a
  *Selectable text* switch that puts real text in place of the painted view.
  A sequence past two million bases stays painted, and copy still takes all of
  it. The protein tab does the same for residues.
- **Gibson Assembly and Golden Gate no longer ask for a multiple cloning site.**
  They make their own junctions. One rule, `mcs_is_required`, decides this for
  the Mac screen and the web page together: a restriction plan needs a
  polylinker, and so does a design whose cargo region is itself a cloning site;
  for the rest a cloning site is something a person may tick to build in for
  later use, not something the tool waits for.
- **Several restriction sites are a caution, not a blocker.** A site that
  occurs more than once used to stop the analysis. It is a warning now, saying
  that cutting with that enzyme cuts every occurrence, and the design proceeds.
- **Reset tool resets the tool.** It emptied the output and left the sequence
  and every setting as they were. Each screen now remembers what its settings
  were before anybody touched them and puts them all back — menus, numbers,
  sliders, tick-boxes, selections and typed text — unloads the sequence, and
  clears the notice. Screens holding records of their own, such as a background
  genome or a vector and insert, let go of them too. A standing note under the
  Run bar says what running again replaces and what Reset tool clears.
- **The construct is illustrated once, where its annotation has been read.**
  The illustration step is gone from both cloning stages, which now point at
  Final Construct Annotation; that stage draws it for a CDS construct as well
  as an RNA one. Drawing it at the end of cloning drew it from features nobody
  had checked yet.
- **A construct is shown under the name it was saved with.** The GenBank
  exporter put `CloneOne` in the LOCUS line, so every construct written by
  CloneOne read back named after the program, and that name reached the
  workbench map title, the illustration and the annotation. The exporter now
  writes the construct's own name, and the name a record carries in the library
  is what titles its map, its illustration and its exports — so a file already
  written the old way no longer shows that name anywhere. The review panel's
  name field starts empty, with the construct's name as its placeholder,
  instead of the invented "Final cloned construct".

### Input, host and interface revision (9 September 2026): 
see the [installation and update notes](docs/INPUT_HOST_INTERFACE_UPDATE.md),
[scientific rationale](docs/EXPRESSION_SCIENTIFIC_RATIONALE.md) and
[pre-change audit](docs/PRE_IMPLEMENTATION_AUDIT.md). The recipient hierarchy,
shared sequence identity, protein evidence, navigation, themes, languages and
optional Git-backed comments extend the existing tools. Version and GOI donor
list remain unchanged.

### Scientific/expression revision (8 September 2026): 
see [update notes](docs/SCIENTIFIC_EXPRESSION_UPDATE.md) for the RNA repairs,
host-aware protein/CDS analysis, model-evidence formats and reference tests.
That revision shipped as package version 1.3.1; the current version is at the
top of this file.

### Proprietary again; Primer3 out of the Windows app (7 December 2026)

- **CloneOne is proprietary.** `LICENSE` is the CloneOne Licence: end-user
  terms for the macOS and Windows apps (use while the trial key is valid; no
  redistribution, modification or reverse engineering beyond what the law or
  the Qt LGPL allows; no warranty) and the notice that the source is not
  licensed without written authorization. `pyproject.toml` declares
  `LicenseRef-Proprietary`; `COPYRIGHT.md`, `TERMS.md`, `TRADEMARKS.md`,
  `ASSET_PROVENANCE.md`, `THIRD_PARTY_NOTICES.md`, the README and the About box
  say so. Both apps carry `LICENSE` in their licences folder.
- **Primer3 is out of the Windows app**, as it is out of the Mac app: the spec
  excludes it, the workflow no longer installs it and checks the built program
  does not contain it, and the primer tools ask the person to install it. The
  smoke test checks that request when Primer3 is absent.
- **Home's licence section** says CloneOne is proprietary and offers the
  CloneOne Licence, the third-party notices and the bundled libraries' licences.

### CloneOne for Windows (7 December 2026)

- **The desktop app runs on Windows 10 and 11.** What differs between the two
  systems now lives in `cloneone/desktop/host.py`: the settings folder
  (`%APPDATA%\CloneOne` on Windows), opening a folder and showing a file in File
  Explorer, the fixed-width font (Consolas), and the words the app uses ("this
  PC", "Show in File Explorer", "Command Prompt").
- **A library lock no longer ends the process it checks.** On Windows
  `os.kill(pid, 0)` terminates the process instead of testing it; the lock and
  its test now ask the Windows kernel whether the process is running.
- **OneDrive is warned about like iCloud Drive.** A library inside a folder
  OneDrive syncs shows the same warning in Settings.
- **Trial key files open from File Explorer.** Windows passes a double-clicked
  `.cloneonekey` as an argument, which is now collected like the Mac's
  FileOpen event. On Windows the trial is kept in its two files only.
- **Primer3 is carried in the Windows app**, which CloneOne's GPL v3 now allows;
  its GPL v2 text is in `licenses/GPL-2.0.txt` and its source travels with it.
  The Mac app is unchanged and still leaves it out.
- **Packaging.** `packaging/CloneOne-windows.spec`, `tools/build_windows_app.py`
  and the Inno Setup script `packaging/windows/CloneOne.iss` build a one-folder
  program, a portable zip and a per-user installer. The *Windows app* workflow
  builds them on GitHub's Windows runners, runs the desktop tests there, opens
  the built program with `--self-test` to check every screen loads and Primer3
  works, and keeps the installer and zip as a run artifact.

### Open source under GPL-3.0-or-later (6 December 2026)

- **CloneOne is now free software.** `LICENSE` carries the GNU General Public
  License version 3, and `pyproject.toml` declares `GPL-3.0-or-later` in place
  of the proprietary notice. The GPL v3 is compatible with Primer3's
  GPL-2.0-or-later terms.
- **Notices brought into line.** `COPYRIGHT.md`, `README.md`, `TERMS.md`,
  `THIRD_PARTY_NOTICES.md`, `ASSET_PROVENANCE.md` and the Mac app's About box
  now say the source is GPL-licensed. `TRADEMARKS.md` records that the licence
  does not extend to using the CloneOne name or logo for another product.

### Degenerate primers, covered (6 December 2026)

- **Why they needed their own tests.** A degenerate primer carries IUPAC
  ambiguity codes on purpose: one synthesis yields a pool of oligos, so a
  single primer can prime a family of templates whose sequence is not known
  exactly. The codes are the data. Every step has to carry them through
  without resolving, deleting or miscounting them — and an uncomplemented
  ambiguity code is precisely the fault that was found in the transcript
  matcher a few entries above.
- **What is now pinned.** All eleven complement pairs through the primer
  path, with the complement of each degenerate position checked to cover the
  same bases as the pool on the other strand; length preserved through reverse
  complementing; the codes surviving construction of the full oligo behind its
  leader, site and frame bases; the reported GC as a lower bound on the pool,
  agreeing with the desktop services; both design entry points holding their
  anchors when the template is degenerate at one or both ends; and a chosen
  primer's coordinates addressing the sequence it claims to be.
- **A finding recorded rather than fixed: the fallback Tm understates.**
  primer3 refuses anything but A, C, G and T, so an ambiguous primer falls back
  to the Wallace rule — which counts the four bases and nothing else, so a
  degenerate position contributes zero degrees instead of the two to four it is
  worth. The reported Tm sits below *every* oligo in the pool: 4 to 8 degrees
  low for a primer with two N, 8 to 16 for one with four. The note already
  tells the reader to confirm the value before ordering, but does not say in
  which direction it is wrong. A floor is the safe way to err for annealing, so
  this is pinned and named rather than changed; what should replace it — the
  pool's range, its midpoint, or a refusal — is a decision, not a fix.
- **The degeneracy fold is nowhere in the application.** The tests state it for
  four primers, because fold is what decides whether a degenerate primer is
  usable at all: the concentration of any one sequence in the tube is the total
  divided by it, so a 256-fold primer ordered at 10 µM delivers each oligo at
  about 39 nM. Documented as a gap.
- Thirty-seven tests. Eight deliberate faults in the primer path — the old
  translate-table reverse complement, the old GC convention, a mislabelled
  nearest-neighbour Tm, an off-by-one coordinate, an unanchored terminal
  primer among them — each fail the suite.

### One GC number, wherever you ask for it (6 December 2026)

- **The same sequence read two ways.** `sequence_utils.gc_percent`, the
  helper the web interface uses, counted GC over the unambiguous bases only,
  while `cloneone.services.sequence_composition` counts it over the whole
  length. `GGGGNNNN` read as 100% in the browser and 50% on the desktop. Both
  conventions are defensible on their own; a product that reports both and says
  neither leaves the reader no way to tell which is its answer.
- **The web helper now follows the services.** Ambiguous bases are in the
  denominator, so `GGGGNNNN` is 50% everywhere. On a sequence that is part N
  the number is a lower bound on the GC, not the GC of the part that happens
  to be known — which is the more useful of the two to be wrong about, because
  it cannot overstate the GC of a sequence nobody has finished reading.
- **Cleaning matches too, not just the formula.** Whitespace out, upper case,
  U counted as T — the same three steps the services take. Putting ambiguous
  bases into the denominator only helps if nothing else gets in there with
  them, and sequence pasted from a file arrives wrapped.
- **Held together by test, not by comment.** Ten sequences are asserted to give
  the same GC from both, and the convention itself is stated in one test, so
  the next change to either side fails rather than drifting quietly. This
  replaces a ratchet that recorded the divergence instead of fixing it.
- `expression_tools.gc_percent` needed no change: it already divides by the
  full length, and it validates its input to A, C, G and T first.

### The transcript matcher that invented splice junctions (6 December 2026)

- **A reverse complement that was not one.** `transcript_matching` built the
  minus strand by applying a four-base translation table to the raw string.
  That leaves every IUPAC ambiguity code untouched — R stayed R where it should
  become Y — and reverses lowercase without complementing it at all.
- **What the first fault did to the result.** A 62-base exon carrying `RY` in
  the middle matched as two 30-base blocks with a two-base gap between them.
  The consumer of this module reads a gap between blocks as an intron, so the
  transcript model gained a splice junction that is not in the sequence, and the
  covered share read 0.968 for a perfect match.
- **What the second fault did.** A soft-masked genome — which is how most
  assemblies are distributed — matched nothing at all, on either strand. The
  covered share read 0.000 and the screen reported no alignment for a transcript
  that was wholly present. Whether a base was repeat-masked says nothing about
  whether it matches, so both sequences are now compared in one case.
- **A newline was enough to stop a match.** Sequence pasted from a FASTA file
  arrives wrapped. Whitespace is now removed before matching, and the
  coordinates are counted on the sequence without it.
- **It now refuses an empty input instead of failing inside the worker.** A
  blank transcript used to divide by its own length in the subprocess, and the
  caller was told the worker had exceeded a resource limit.
- **It says what it is.** The module declares its method and, more to the point,
  its limitation: this is exact matching, not alignment. There is no gap
  penalty, no splice-site model and no mismatch tolerance, so a covered share
  below 1.0 may mean a real intron or merely a substitution, and the two cannot
  be told apart here. Anything less than high-identity evidence from the same
  assembly wants a splice-aware alignment imported instead.
- **It has tests.** No test imported this module before. Thirty now cover the
  exons and the intron between them, both strands, the minus-strand coordinate
  convention its consumer converts from, every ambiguity pair, soft masking,
  wrapped input, the block floor, and the timeout and worker-failure paths.
  Nine deliberate faults put back into the module — the old translation table
  among them — each fail it.

### Ambiguity codes, read the same way everywhere (6 December 2026)

- **A cleaner that shortened the sequence.** `cloneone.core.sequence.clean_dna`
  kept only A, C, G, T and N, so the ten other IUPAC codes were deleted rather
  than refused: `ACGTNRYKMSWBDHV` went in at fifteen bases and came back from
  the reverse complement at five. A sequence that changes length under cleaning
  takes every coordinate after the dropped base with it. All fifteen codes are
  now kept, and the length is preserved through cleaning and reverse
  complementing alike.
- **A translator that moved the reading frame.** The same module removed N
  before translating. Deleting the N from `ATGNAAACCCGGG` turns it into
  `ATGAAACCCGGG`, which reads MKPG — a protein for a sequence nobody supplied,
  where the one given reads MXTR. An ambiguous base is now translated in place.
- **Both were dead code, and that is the only reason nothing was wrong.**
  Neither the desktop application nor the web interface called them; each has
  its own helpers, and those were correct. But the four functions are exported
  from `cloneone.core`, so the next caller would have inherited a silently
  truncating reverse complement and a frame-shifting translator.
- **The same DNA translated two ways depending on where you asked.** Leucine is
  CTN for every N, so CTN is L with certainty. `sequence_model.translate`
  reported X, while the other two translators in the project resolved it to L.
  Reporting X was safe and wrong: it discarded a residue the sequence
  determines. Determinate codons now resolve — CTN is L, GGN is G, MGA is R, and
  TAR and TRA are stops whichever base R stands for — while a codon spanning
  more than one residue stays X, so resolution never becomes guessing. The
  resolution follows the genetic code asked for: AGR is arginine under the
  standard code and a stop under vertebrate mitochondrial.
- **A refusal that named the wrong problem.** Feeding an ambiguous sequence to
  the nearest-neighbour model produced "R does not pair with N" — true, and no
  help at all in finding the R. It now says the model needs an unambiguous
  sequence and lists the codes it found. A genuine mismatch between two
  unambiguous strands still reports itself as a mismatch.
- **GC share: one convention, and the divergence recorded.** The desktop
  services count ambiguous bases in the denominator and document the choice;
  `cloneone.core` excluded them, so `GGGGNNNN` read as 100% GC in one place and
  50% in another. The core helper now agrees with the services. The web
  interface's own helper still uses the other convention, which is defensible on
  its own but not alongside the first: that is pinned by a test and left
  unchanged, because altering it changes numbers the web application already
  displays.
- **What turned out not to be a problem.** Lowercase and soft-masked input
  gives identical science everywhere, reverse complement preserves the case it
  was given so soft-masking survives the operation, and a transcript pasted in
  with U for T translates as its DNA and counts uracil as thymine rather than as
  an ambiguous base. These are now tested rather than assumed, but nothing
  needed fixing.
- **Five faults introduced, all five caught** — the cleaner stripping codes
  again, N deleted before translation, the GC denominator changed back, the
  translator reverted to the unambiguous-only table, and the ambiguity refusal
  removed. The first of those failed twenty-five tests, which is the shape a
  length-changing bug should have.

### A prediction no longer reads like a measurement (6 December 2026)

- **Eleven claims on one screen, of four different kinds.** Protein Sequence
  Analysis returns molecular weight, theoretical pI, extinction coefficients,
  an instability index and an estimated half-life from a single call. A
  molecular weight is exact arithmetic on the sequence. A half-life is a table
  of other proteins' measured half-lives in reticulocytes, yeast and E. coli,
  looked up by the first residue alone. Those were presented as siblings. Each
  of the five now declares its own evidence kind, its method and its limits, and
  the screen separates them: two Calculated, nine Prediction, with thirteen
  references behind them.
- **The scale nobody named.** `protein_profiling` scored hydrophobic segments
  from a twenty-residue table that is the Kyte-Doolittle scale, value for value
  — checked against an independent copy of it — and cited nobody. The references
  it did carry pointed at SignalP, InterPro, Foldseek and the other tools it
  deliberately does not reproduce: it named what it was not, and not what it
  used. It now cites Kyte & Doolittle (1982), states the window and the
  threshold it applies them at, and says that a hydrophobic window is a
  candidate rather than a transmembrane helix.
- **A test for the gap the first ratchet could not see.** The phase-2 ratchet
  reads modules that cite the literature in prose; a module carrying a published
  parameter table and citing nobody was invisible to it. A second scan now finds
  every module holding fifteen or more per-residue measured values and fails if
  one declares no provenance for them. Twenty measured numbers are somebody's
  work whether or not the module says so.
- **Four more modules declare their method**, two of them with no paper to cite
  and no pretence of one: counting how many times a payload occurs in a
  construct needs no citation, and claiming one would be worse than claiming
  none. The host comparison now states plainly that it is a structured
  comparison to inform a choice, not a prediction of expression or yield, and
  that no ranking in it has been validated experimentally.
- **Refusing where answering would mislead.** Both oligonucleotide melting
  rules were guarded only where they were displayed, not where they were
  computed. Called directly on a 4,361 bp plasmid, Wallace's rule returned
  13,410 °C — wrong enough to be harmless — while the salt-adjusted rule
  returned 81.8 °C, which is exactly the range a real melting temperature
  occupies. Nothing in the project called them that way, so no result was ever
  wrong; the guard now sits in the functions so no future caller can get a
  plausible wrong number, and the screen still gets its sentence rather than an
  error.
- **Two claims of mine narrowed on inspection.** The `status` field in the
  protein result is a run-state flag — did the calculation complete — not a
  per-claim label, and the PDF export already named Kyte-Doolittle and Ikai
  against the rows that use them. What was missing was machine-readable evidence
  and any statement of limits, both of which this adds. The uncited scale was
  `protein_profiling`'s alone.
- **A gap in the previous pass, found by looking at the rendered screen.** The
  protein screen cited the four libraries it calls and not the service that
  computes most of what it shows, so it reported nine predictions and no
  calculations at all. An audit of every screen against the services it imports
  turned up no others: the three it flagged are two panels with no method note
  and one screen that imports only a GenBank export helper.
- **Five faults introduced and all five caught** — a dropped attribution, a
  single altered value in the hydropathy scale, the half-life relabelled as a
  calculation, the melting guard removed, and a whole declaration deleted. One
  new test cost a minute and three quarters of every suite run by folding at the
  real 600-base limit; the boundary is now moved somewhere cheap and both sides
  of it are folded for real, in milliseconds.

### Where the numbers came from, shown to the person reading them (6 December 2026)

- **The sourcing stopped at the source file.** Eleven computation modules cited
  the literature carefully in their own docstrings and then handed back a plain
  number, so a person reading a melting temperature got the temperature and no
  method. Those modules build no result envelope — they are libraries, not
  services — so there was nowhere for the citation to ride. It was not missing
  scholarship; it was scholarship that never left the file it was written in.
- **One catalogue, cited by id.** `cloneone/services/method_sources.py` holds
  each paper once under a stable `source_id`, and a module refers to it by that
  id. An evidence record names its source the same way, so the two cannot drift
  apart: a declaration that cites a paper the catalogue does not hold fails when
  the module is imported, not when a screen tries to draw it. Thirty-one papers
  are catalogued, transcribed from the modules that already cited them. Where a
  DOI or URL was not already recorded in the project the field is left empty
  rather than guessed at.
- **Eight modules now declare their own provenance** — nearest-neighbour
  thermodynamics, base composition, alignment, RNA folding, solubility,
  aggregation, recombineering and frame integrity — fourteen evidence records
  between them, each with the limits of the method it describes. A declaration
  without stated limits now fails its test: every method has limits, and a
  result that states none invites more confidence than it has earned.
- **A prediction no longer looks like a measurement.** The method note labels
  each statement either Calculated or Prediction, from the evidence kind rather
  than from a sentence someone remembered to write. The GC calculator shows only
  Calculated, protein analysis only Prediction, and RNA analysis both — a melting
  temperature counted from a table and a structure predicted by a model are
  different kinds of claim, and the screen now says which is which.
- **Nine tool screens that showed no provenance at all now show it.** A screen
  lists the computation modules it calls and the note is assembled from their
  declarations, so it cannot fall out of step with them; the CRISPR guide finder
  cites the envelope its service already built. The same paper reached through
  two modules is cited once.
- **Six copies of the same function became one.** Each tool screen carried its
  own `_reference_lines`, four of them byte-identical and three more differing
  only in whether they printed a title or a citation. Four are now the shared
  renderer, which prints both; the two that take a plan or a design object
  rather than an envelope were left alone.
- **A ratchet, so the gap cannot reopen.** A test reads the source of every
  service module, finds the ones citing the literature in prose, and fails if
  any ships nothing a reader can see. A second records the modules that ship
  references but never state what they did — one, `protein_analysis` — and fails
  both when that set grows and when it shrinks without being updated.
- **A licence obligation now travels with the tables it covers.** The
  nearest-neighbour parameters are transcribed from MIT-licensed seqfold, and the
  notice reaches the reference list rather than sitting in a comment.

### The science checked against the literature (6 December 2026)

- **Ground truth, not self-consistency.** The suite was large and green and
  still could not have told anyone whether CloneOne's biology was right: every
  test compared the code against itself, so a sign error in a thermodynamic
  parameter would have passed all of them. `tests/science/` compares the
  answers against published values instead. pBR322 (J01749.1) and pUC19
  (L09137.2) are vendored as GenBank records, which carry the expected answers
  as well as the input: NCBI's own `/translation` for each coding sequence is
  the protein CloneOne has to reproduce.
- **Melting temperatures.** The ten independent nearest-neighbour stacks, the
  per-end helix initiation terms and the symmetry entropy are checked term by
  term against SantaLucia & Hicks (2004) Table 1, and the melting temperatures
  themselves against an independent implementation of the same parameter set.
  They agree to a tenth of a degree. The remaining tenth is accounted for: the
  paper's per-end initiation values and the equivalent decomposed form differ
  by 0.1 cal/(mol K) once Table 1 is rounded to the precision it is printed at.
- **Restriction maps against the published maps.** The unique cutters of both
  plasmids are checked at the coordinates the published maps give — pBR322's
  EcoRI at 4359, HindIII at 29, BamHI at 375, SalI at 651, NdeI at 2295, PstI
  at 3607 — along with the enzymes pBR322 famously lacks, and the pUC19
  polylinker in the order a cloner reads it off the map. Separately, every
  coordinate the scan reports is read back out of the sequence and has to spell
  the recognition site, which is the check that catches an off-by-one when
  agreement about the *number* of sites would not.
- **The origin, and the strand.** pBR322's numbering begins inside its one
  EcoRI site, so that site runs 4359–4364 on a 4361 bp circle; it is checked as
  an origin-crossing site, and checked to disappear when the same molecule is
  read linearly. `bla` is checked off the minus strand, with the plus-strand
  reading of it asserted to be wrong so the test cannot pass by accident.
- **The initiation codon.** pBR322's ROP begins GTG, and a bacterial coding
  sequence that starts at an alternative codon still begins with methionine.
  ORF calling applies that rule and reproduces the deposited protein exactly; a
  bare codon-table translation does not, and must not, because it has been told
  nothing about where the reader thinks the gene starts. Both behaviours are
  now pinned, so neither can drift into the other.
- **The genetic code is not ours.** CloneOne reads its codon tables from
  Biopython rather than keeping a copy, which is the right choice and puts the
  genetic code outside the project's control. Tables 1, 2 and 11 are now
  transcribed from NCBI independently and checked codon by codon, so an upgrade
  cannot change what a codon means without a test saying so.
- **The tests were tested.** Nine deliberate faults were introduced one at a
  time — a flipped enthalpy sign, a wrong salt coefficient, a dropped symmetry
  entropy, a lost initiator methionine, two off-by-one coordinate errors, a
  circular molecule read as linear, every site forced onto the plus strand, and
  a corrupted codon table. Each was caught. One early check had passed only
  because the fault never applied, and one passed only because the key it read
  did not exist; both were rewritten until they failed for the right reason.

### The plasmid workbench: a construct you can edit (5 December 2026)

- **The window is the view.** What a record *is* — its length, its GC, its
  topology, its annotation count and the make-up of its bases — used to sit in
  a pane of its own above the tabs, so every view was read through half a
  window. Those numbers are a reading of the sequence, so they now head the
  Sequence and translation tab, and each of the other tabs has the whole
  window. A protein's numbers head its Sequence tab in the same way.
- **Final Construct Annotation opens on the workbench.** Construct Annotation
  → Prokaryotic expression → Final Construct Annotation now reads the finished
  construct into the same editor: the ring, the line and the bases, with the
  enzyme finder and the translator beside them. The review below it — the
  reading-frame check, the feature report, the map and the exports — is
  unchanged, but it no longer edits the DNA as well. A construct editable in
  two places is two constructs before long, so the bases are edited in the
  workbench and the review reads what the workbench holds, re-read in full
  whenever an edit changes it: a check left standing after an edit is a
  statement about a sequence that no longer exists. Typing is one edit a
  keystroke and reading a construct back takes a fifth of a second, so the
  review waits for the typing to stop rather than arriving a word behind the
  fingers.
- **Tools down the left of the workbench.** A restriction enzyme finder, which
  scans the chosen enzymes over the construct's own topology and can be held
  to the unique cutters, the ones a cloning step can be built on; and a
  translator, which reads the selected bases on either strand from any of the
  three frame offsets. Both answer in bases: pick a site in the list and those
  bases are selected in the editor and shaded on the map, ready to annotate.
  An edit drops what was found, because a site in the sequence as it was is
  not a site in the sequence as it is. The translation is read with the
  workbench's own genetic code, so there is no second picker to disagree with
  the frames under the bases.
- **The sequence is not printed twice.** The block of numbered lines under the
  editor is gone; the map and the bases have the room it was using.
- **One record behind three views.** A nucleic-acid record now opens on a
  Workbench tab holding the ring, the line and the bases at once, all reading
  one editable record rather than three copies of a sequence. Choosing a gene
  on the map selects its bases; selecting bases shades the region on the map;
  a base typed into the editor changes the record, and the map, the frames and
  the coding checks are all redrawn from it. There is nowhere for two views to
  disagree, because there is only one sequence.
- **The bases are editable.** Drag to select a region, type over it, delete it,
  copy it, cut it, paste into it; Escape lets a selection go, Shift and an
  arrow extend it. Every edit goes to the record, which moves the annotations
  with it: a feature the insertion lands inside grows, one after it moves
  along, and one deleted outright stops being annotated rather than being kept
  at coordinates that describe nothing.
- **Undo and redo**, with what was last done named in the status bar. The file
  the window was opened from is never written to: saving produces a new,
  annotated GenBank record, so the original and the edit sit side by side.
- **An edit that breaks a coding sequence says so.** A gene left at a length
  that is not a whole number of codons is reported as a frameshift, and a stop
  codon that appears part way through is counted and named.
- **Six-frame translation**, each frame on its own row with its residues
  numbered, read with whichever NCBI genetic code is chosen — the standard
  code, bacterial, the mitochondrial codes. The complement strand can be shown
  under the bases.
- **Annotations can be made and changed.** Select a region and annotate it;
  rename, retype, recolour, turn round, move or delete what is there. Whole
  categories of annotation can be put away so a crowded map can be read.
- **The map is a map, not a picture.** Coordinates run round the ring, a click
  picks out a feature, a double-click fills the map with it, the zoom keys and
  a trackpad pinch work, and zooming holds the point under the cursor still
  instead of growing from the middle. The wheel on its own is left to the page.
- **A feature that crosses the origin is drawn as two pieces**, which is what
  it is. The linear map had been drawing it as one bar from its lowest
  coordinate to its highest — the length of the whole plasmid, which is not
  true of any feature. The origin itself can be moved to the cursor on a
  circular construct: the numbering changes and the DNA does not.
- **A sentence is not a label.** GenBank's `/note` is free text, and a parser
  hands it over as the feature's name when there is nothing better: pBR322
  carries notes like "corresponds to one of the 38bp repeats found in Tn3 (bp
  1-38 and complement (4920-4957))". Drawn beside an arrow those squeezed the
  ring down to the size of a coin. The map now falls back to a name the record
  already holds — the gene, the product, the bound moiety — or to the feature's
  own type. The record is unchanged, and the full text still shows in the
  features table, the search and the panel beside the map.
- **A ring of forty names is not a map either.** Labels are pushed apart until
  none sits on another, so a record with fifty annotations built a column of
  names far taller than the ring, and a map scaled to fit that column left the
  ring the size of a coin. The map now writes as many names as there is room
  for, largest feature first, and draws the rest as arcs without one. Nothing
  is hidden: every feature is still on the map, still clickable, still names
  itself when pointed at, and zooming in writes more of the names out.
- **Two annotations of the same stretch no longer stop the drawing.** A gene
  and the CDS inside it share coordinates in most real records, and the
  sequence track sorted its bars in a way that ended up comparing the two
  annotations to each other, which is not something it can do.
- **No browser.** SeqViz, BioJS and D3 were considered and left out: each needs
  a web runtime, and the browser engine was removed from this app on purpose.
  The views are painted with Qt, reusing the map geometry and the sequence
  track that were already here.

### Saving a file no longer takes the window away from you (4 December 2026)

- **A saved result stays where it was put.** Saving opened the new file in a
  tab on top of the tool that had just produced it, which is rarely where
  anyone wants to be next: the usual next step is to run the tool again or
  save another of its results. The file is now selected in the repository and
  named in the status bar, so opening it is one click when it is wanted.
- **The newest tab is on the left**, and the tabs already open move right,
  for tools and for records alike.
- **Several open tools stay readable.** The tab bar is asked for its scroll
  arrows and for tabs that keep their own width, rather than leaving it to
  the macOS style, which prefers to hide the arrows and squeeze the names
  instead. Eliding is deliberately not used: it makes names fit by cutting
  them to "Des…", leaving nothing to scroll and nothing to read.

### A map is drawn the way you want to look at it (4 December 2026)

- **The viewer's map can be drawn as a ring or as a line.** It used to take
  the shape from the record's topology and offer nothing else, so a region of
  a plasmid could only ever be a circle. "Draw as" now offers the record's own
  shape, circular, or linear. The drawing changes; the record does not. A
  shape once chosen is kept as you move between records, so comparing several
  does not mean choosing again for each.
- **Zoom has a plus and a minus**, a step of 25% each, beside the slider that
  was there before. A slider is hard to land on a round number.
- **A figure has room to be a figure.** The pane could grow to 620 px, which
  meant that enlarging a map showed a quarter of it at a time inside a
  letterbox. It now takes up to 1000 px where the window allows.
- **Double-clicking a map or an illustration saves it**, which is the
  shortcut for someone who has just zoomed in on the part they wanted. The
  buttons that saved it before are untouched, and a double-click on an empty
  pane saves nothing. This works in the sequence window, the plasmid map and
  the final construct view.
- The linear and circular choice asked for in the plasmid map and the final
  construct view was already there in both, as it was in the sequence
  window's two drawing tabs; the viewer was the one place without it.

### A protein is not measured the way DNA is (4 December 2026)

- **The window that opens on a protein shows protein numbers.** Length in
  amino acids, molecular weight, theoretical pI, the extinction coefficient at
  280 nm both reduced and with its cystines paired, and how many cysteines
  there are. GC content and a count of the four bases are gone from it: they
  describe a nucleic acid and say nothing about a protein. The numbers come
  from the same calculation the Protein Analysis tool reports, so the two
  never disagree, and the composition table counts residues instead of bases.
- **No reading frame, and no codons under the residues.** The track below a
  DNA record draws amino acids under the bases that encode them, counts in
  base pairs and offers six frames. A protein has been translated already, so
  it is read as plain numbered residues from the N-terminus instead.
- **The restriction map and the illustration say why they are empty.** Both
  tabs remain, so nobody hunts for a missing one, and each says that a
  protein sequence was detected and what to open instead. An enzyme cuts DNA,
  and the illustration draws a molecule that is a circle or a line; a protein
  is neither.
- **A record the calculation cannot accept still opens.** A translation that
  carries an internal stop, or a residue outside the twenty, shows its length,
  its composition and what is wrong, rather than failing to open.

### A list in a CRISPR workbook cell reads as a list (4 December 2026)

- **The effector rule's sequences are written as JSON.** Four cells of the
  Effector Rule sheet held Python's own repr —
  `('non-target strand', 'target strand')` and `(20,)` — beside cells holding
  `["NGG"]` for the same kind of value, because tuples took a different path
  out of here than lists did. All of them are now JSON: one form, readable by
  a person and parseable by a script. The same applies to the Off-targets
  sheet, whose annotation context would have printed with Python's quotes as
  soon as a background sequence carried any annotation.
- **One place decides it.** The sheet writer handles every value a cell cannot
  hold, instead of each set of rows encoding its own, and a value JSON has no
  form for keeps its text rather than failing the export.

### Half the app was a dependency nothing used (4 December 2026)

- **The Mac app is 140 MB instead of 280 MB.** pandas was reached for in two
  places, to join rows into a CSV and to hand a few tables to xlsxwriter, and
  pandas 3 requires pyarrow: 111 MB of Arrow, Parquet, Flight, Gandiva,
  Substrait and three cloud filesystems, none of which a sequence tool has any
  use for. The CSV is now written with the standard library and the workbook
  with xlsxwriter directly, and both are excluded from the bundle, along with
  the fsspec, fastparquet, numba and cffi that came with them.
- **The files are the same files.** Every cell of the CRISPR workbook, its
  frozen panes, filters and column widths, and the ORF candidate CSV
  byte-for-byte, were compared against what pandas produced before the change.
  Tests now state the behaviour that was only implied before: the columns are
  every key the records use in order of first appearance, a missing value is a
  blank cell rather than the word None, a value no cell type fits is written as
  text, numbers stay numbers, and a search that found nothing leaves an empty
  sheet rather than inventing a header.
- **The exports are tested where pandas cannot be imported at all**, in a
  process that refuses it the way the bundle does, since the test environment
  has pandas and the app does not.

### A one-year trial key, checked without the internet (30 November 2026)

- **A trial key opens the tools for 365 days from the first time it is
  used.** The owner makes each key with `tools/trial_keys.py` and signs it
  with a private key kept outside the project; the app carries only the
  public half (`cloneone/data/trial_public_key.json`) and can tell a real key
  from an edited one, but cannot make one. Signatures are Ed25519, checked in
  plain Python, so the bundle gains no compiled library.
- **A short code can stand for a key.** `trial_keys.py code` files a
  code such as XXXX-XXXX-XXXX-XXXX in `cloneone/data/trial_codes.json` as a
  one-way hash beside the signed key it stands for; typing the code (with or
  without dashes, in any case) uses that key. The code itself is written
  nowhere in the app. The first code is filed: new Macs can start with it
  until 3 January 2027, and it stops for everyone by 3 January 2028.
- **The countdown sits at the right of the status bar** — "Trial · 284 days
  left" in grey, amber in the last 30 days, red in the last 7 and in hours on
  the last day. Clicking it, or Help ▸ Trial Key…, opens the dialog to paste a
  key or open a `.cloneonekey` file.
- **A key file opens by double-clicking it.** The app declares the
  `.cloneonekey` type, so the Finder hands such a file to CloneOne — even when
  that is what launches it — and the key dialog opens with the key filled in
  and tried at once. Whichever way a key is entered, accepting it is
  confirmed with the date the trial runs until.
- **Reinstalling does not start the year again.** The first opening is kept
  in four places — the settings folder, the library folder, the Keychain and
  the macOS preferences — and the earliest one wins. A key must first be
  opened within 30 days of being made and never works after that day plus
  365 days, so a saved download stops when its key does.
- **Turning the clock back is noticed**, against the latest time the app has
  seen (which keeps moving while the app is open), the day the key was made,
  and the library index.
- **When the trial ends, the library stays.** Everything can still be opened,
  viewed and exported; only the tools need an active key.
- **A built app must carry the public key**: the build stops without it.
- **The build can sign and notarise, once there is a certificate to do it
  with.** `--sign-identity` and `--notarize --keychain-profile` sign with a
  Developer ID and send the app to Apple; without them the app is signed
  ad-hoc as before, which runs only on the Mac that built it. Nested code is
  signed deepest first, Qt's frameworks as the bundles they are, and the app
  with the hardened runtime, a timestamp and
  `packaging/CloneOne.entitlements`, which asks only for the two things
  Primer3 and ctypes need and says why beside each. The build stops before
  PyInstaller if the identity is not on the Mac or a notarising profile is
  missing, and no password passes through it. `DEVELOPMENT.md` section 10
  describes the whole path.
- **The privacy notice and the terms say so.** `PRIVACY.md` no longer
  claims there is no licence check; it says the key is checked on the Mac and
  names the four places the two trial times are kept. `TERMS.md` gains the
  trial's terms: how long it runs, when a key can start, what stops and what
  stays when it ends, and the clock. A test keeps the notice in step with
  where the app writes.

### Loading a sequence starts at the folder, and a cloning run reads in the output (29 November 2026)

All reported by the owner from using the app.

- **A search drops its matches out of the search box.** They used to be
  added to the end of the repository tree, under the Trash, and the tree did
  not scroll down to them: a search could find something and leave it out of
  sight. The repository is now left as it is and the matches appear under
  the box they were typed into — the name and the folder it is in, twelve at
  a time with a line saying how many more there are. Down and Up walk the
  list while the typing stays in the box, Return opens the row, Escape
  closes the list and keeps the text, and choosing a folder ends the search.
  A window too narrow for the toolbar to show the search box drops the list
  from the top right instead, where the box sits when there is room.

- **A sequence reads across the box, not down a column.** A sequence or a
  finished construct was drawn sixty bases to a line with a position number
  down the left and a space every ten, in a narrow column with the page
  empty to the right of it. The bases now run unbroken and wrap at the edge
  of the box, so a wide window holds a construct in a few long lines, and
  what is on the screen is what would be pasted into another tool.
- **The tables are ruled.** Without a line between the columns a value in a
  wide cell read as if it belonged to the column beside it. Every table in
  the app — in the settings and in the output of every tool — now has lines
  between its columns and a border, and is only as tall as the rows it
  holds rather than ending in a field of empty space.
- **The cloning primers are shown once.** They were under the cloned vector
  and again in Suggested Cloning Primers. Only the section remains, which is
  the one that can design from them.
- **A file in the load dialog is its name alone.** Every row read
  "EGFP — GFP expression in E. coli › Inserts": the same path repeated down
  the list, beside the tree that already says it. The row is the name now.
  The folder is on the row's tooltip, and a search still matches it, so
  typing a project or folder name finds what is in it. In the All folders
  view, where the tree says nothing about where a row came from and two
  files may share a name, the folder is drawn in grey at the other end of
  the row.
- **Import asks where, every time, in the repository's own tree.** It used
  to take whatever the sidebar happened to be pointing at, silently: with
  nothing selected that was the top of the library, so the files landed
  outside every project and nothing said where they had gone. Choosing the
  folder is now the first step — the folder tree, the library shown in grey
  because a file cannot go there, the annotation side left out, and the
  destination named under the tree before the file chooser opens. The folder
  the sidebar is on is pre-selected, so the common case is still one
  keystroke.
- **A file that failed to read is tried again.** A parse failure was cached
  against the file's checksum, and the file does not change, so nothing ever
  prompted another try: the record stayed listed as unreadable even after
  the reader that rejected it was fixed or a missing extra was installed.
  Unreadable files are excluded from every tool's load dialog, so each one
  was a file lost from the library. A scan now re-reads them.

- **A sequence is chosen where it lives.** "Load plasmid/vector", "Load GOI"
  and every other load in the app opened one flat list of everything readable
  in the repository, searchable and nothing else: the folder a sequence sits
  in could not be used to find it. The dialog is now the repository — the
  folder tree on the left, the sequence files inside the selected folder on
  the right, "All folders" at the top for the old behaviour. A folder holding
  nothing the tool can read is not offered, and a CSV, an image or a report is
  never listed, whichever folder it is in. A search that misses in the chosen
  folder says how many matches are elsewhere. Every tool that loads a GOI, a
  plasmid, a protein or a trace gets this, because they all go through the one
  dialog.
- **Import asks which folder rather than refusing.** File ▸ Import sequence
  files stopped at "select a project folder first" when nothing was selected
  in the sidebar, which is how the window opens. It now asks for the
  destination the way the Save sheet does, and then opens the file chooser.
- **The final construct map no longer draws a crossed box.** A feature labelled
  outside the circle carries its strand as an arrow, and Pillow's bundled font
  has no arrow glyph, so the map printed the font's missing-glyph box before
  the name. Every raster label now goes through a filter that writes the
  common scientific marks — arrows, primes, times, Greek letters — in letters
  the font does have, and drops anything it still cannot draw.
- **A cloning run reads in the output pane.** The settings pane holds what is
  to be run — the two sequences and the method — and everything the run
  produces is now a section of the output with its own tick, in the order the
  run made them: the prepared GOI, the digested sequences, the cloned vector,
  the final construct map, the suggested cloning primers and the AI review.
  When the construct exists the working is unticked rather than folded; it
  comes back on its tick. This is both cloning tools, CDS (protein) and
  CDS (RNA).
- **Final Construct Validation is not repeated inside the cloning tools.** It
  is Final Construct Annotation's own tab, in the Construct Annotation group,
  and that is where the finished construct is read base by base. The cloning
  tools point there when the construct is ligated.
- **Three names.** Sequenced Construct Validation's "1 Expected construct" and
  "2 Expected construct region" are "1 Reference Construct" and "2 Reference
  Construct region"; Final Construct Annotation's "1 Sequence" is "1 Final
  construct".

### The top bar stays, and a group opens one list (22 November 2026)

Both reported by the owner from using the app.

- **The top bar can no longer be lost.** Qt puts its own menu on a
  right-click, holding one entry — the toolbar's name, "CloneOne" — that hides
  the toolbar. Once it was hidden there was nothing left to right-click to
  bring it back, and the way into every tool was gone until the app was
  reinstalled. That menu is refused now, on the toolbar and on the window, and
  the action behind it is disabled: the bar is permanent.
- **A group opens one list that expands where it stands.** "Protein Analysis ▸
  Expression analysis ▸ Prokaryotic ▸ Prokaryotic Expression Analysis" was four
  targets, each opening sideways into the next, the last of them a long name in
  a strip of its own. A group now opens a single panel, headed by the group's
  name, holding every heading and every tool indented under the one above. A
  heading expands and collapses in place — the list grows downwards, nothing
  opens to the side, and nothing moves out from under the pointer. The panel
  opens with everything already open, because the largest group is ten rows, so
  every tool in a group is visible and one click away. The arrow keys walk it
  and Esc closes it.
- **The panel is narrow.** It keeps to 192 pixels at the widest, in the fonts
  the rest of the window uses. A name too long for that is cut with an
  ellipsis rather than widening the whole list for one row, and hovering any
  row shows its name in full. A heading is bold; a tool is not. At this width
  most tool names are cut: every heading would read in full at 225 pixels, and
  every tool name at about 290.

### Six tools built, and the library split in two (22 November 2026)

- **The repository has two permanent sections.** A sequence — FASTA, GenBank,
  `.dna`, `.fna`, `.gbk`, a protein or a genome — belongs in the **Sequence
  Library**; a result that came out of a tool and is not a sequence — a map
  PNG, a table CSV, a report PDF — belongs in the **Annotation Library**. Each
  project appears in both, under its own name. Existing libraries are migrated
  on first launch, with the previous layout kept as a hidden backup.
- **Final Construct Annotation** names what is in a finished construct and
  saves the annotated record beside the original rather than over it.
- **Sequence GC Calculator** counts GC over a region, plots the share and the
  skew along it, and reports where the cumulative skew turns — in the record's
  own coordinates, not the region's.
- **Sequence Alignment** aligns two sequences by Needleman-Wunsch with Gotoh's
  affine gaps, or several progressively over a neighbour-joining guide tree,
  with an iterative refinement pass. Nothing is installed and nothing is sent
  anywhere.
- **RNA Analysis** folds RNA with CloneOne's own implementation of the Zuker
  and Stiegler algorithm under Turner nearest-neighbour parameters transcribed
  from the published papers — Xia 1998, Mathews 2004 and Lu, Turner & Mathews
  2006 — not from any GPL distribution. Yeast tRNA-Phe folds to its cloverleaf,
  21 pairs out of 21. What the model does not do is written down in
  `docs/SCIENTIFIC_LIMITS.md`.
- **Prokaryotic Expression Analysis** reports, for a protein and a bacterial
  host, where the sequence points and on what evidence, how the three bacterial
  contexts compare, both solubility rules — saying so when they disagree — the
  AGGRESCAN hot spots, and whether a Shine-Dalgarno core sits in the window
  before the start codon.
- **Lambda Red Recombineering** designs a chromosomal replacement, deletion or
  insertion: the homology arms cut from the record, the linear fragment, the
  two long primers that build it in one PCR, and the verification primers
  outside both arms. It reports what the sequence can vouch for — arm
  uniqueness, reading frame, primer pairs that share an annealing temperature,
  the two expected product sizes — and reports no recombination efficiency,
  because nothing in a sequence predicts one. CloneOne carries no marker, no
  plasmid and no strain.
- **Twenty-six tools** are now behind their routes; nothing is left named in
  the toolbar with nothing behind it.

## 2.20.0 — CloneOne for Mac (21 November 2026)

CloneOne is a macOS application. Every tool that was a Streamlit page inside a
browser view is a native Qt screen calling the same science; the engine, the
web views and the browser runtime are gone from the app. The web application
stays in the repository and still runs.

The sections below are the work this release is made of, newest first. They
were written as the work was done and are kept as they were.

### Every tool native, and the app on its own terms (21 November 2026)

- **All eighteen tools are Mac screens.** The embedded Streamlit engine, the web
  views and the browser runtime are gone from the app: every tool is Qt, calling
  the same science the web pages call. The bundle went from 753 MB to 280 MB and
  the app runs as one process. The web application stays in the repository and
  its tests still run.
- **The window is the repository and the work.** The repository on the left
  lists projects, folders and the sequences and files inside them, with View,
  Download, Rename, Duplicate, Star, Move to Trash, Put back and Delete forever
  on the item itself, and search results and the smart folders listed in the
  same tree. The middle holds what is open: a sequence in its own tab — what it
  is above, its bases with their translation, its restriction map and its
  illustration below, each savable circular or linear at 360 or 600 dpi — and
  each tool in its own tab, with loading and settings above and results below.
  Nothing is open until something is opened, and a tool stays as it was left.
- **A tool loads its own sequence.** Every tool carries "Load from library…" and
  keeps what is loaded there; the repository's selection no longer reaches into
  an open tool. Protein CDS and RNA CDS load their two molecules in their own
  tabs: Plasmid/Vector beside Codon-optimized GOI, and Plasmid/Vector beside RNA
  cassette.
- **GOI Optimization and RNA Gene Optimization are their own tools**, in the
  Sequence group, ahead of the cloning they feed. Sites to avoid and the
  N- and C-terminal fusion components are chosen in a drop-down with a find
  field, from the same enzymes the cloning tools can add a site for, and the
  start codon can now be removed for a construct whose vector supplies one.
- **The reading frame is checked after ligation, on the construct that exists.**
  The old check ran on a predicted junction and gave the same answer for cloning
  sites that are not alike. `cloneone/services/frame_integrity.py` reads the
  ligated construct as a ribosome would — binding site, its spacing to the start
  codon, the first initiator, the vector's own signal peptide or tag in that
  frame, any stop before the gene, the gene's frame, and what follows it — and
  verifies at protein level that the cloned gene's protein is inside what is
  translated. Where the frame is wrong it says which bases would fix it next
  time, chosen so they make no stop codon. **No base is ever added to a
  construct or taken from it.**
- **Primer3 is asked for, not carried.** It is published under the GNU GPL v2,
  which asks that software distributed with it carry the same licence, so the
  app no longer ships it and carries no GPL-licensed code. Primer design and
  oligo thermodynamics say what to install, why, and the line that installs it
  into `~/Library/Application Support/CloneOne/Extras`, which the app puts on
  its import path. The cloning tools are unaffected: they build their primers
  themselves and already report a Wallace-rule Tm when Primer3 is absent.
- **A module is no longer recognised by letters inside another word.** The
  keyword lists behind plasmid-module detection were matched as substrings, so
  "nat" inside *terminator* made a terminator a marker, "pri" inside *primer*
  made a primer binding site an origin, "psi" inside *trypsin* made a cleavage
  site a packaging signal, and "lac" inside *galactosidase* made a reporter a
  promoter. Keywords are now matched as words, and a bare system name such as
  T7 or SV40 is read as a promoter only where nothing more exact is said. This
  changes what the guided plasmid design asks for: a backbone whose terminator
  was previously misread is now seen to have one.
- **The app says what it is.** About now carries the copyright, the statement
  that CloneOne is for research use and is not a diagnostic or clinical device,
  the software it is built on with its licences, and what it does with your
  sequences. `PRIVACY.md` and `SECURITY.md` describe the Mac app — a local
  library, no account, no telemetry, no listening port, and one optional
  organism-name lookup — separately from the web deployment, and
  `ASSET_PROVENANCE.md` now records where every scientific parameter table
  comes from.

### CloneOne for Mac (30 October 2026)

A macOS app with a library window, built on the approved design
(`docs/superpowers/specs/2026-10-30-macos-desktop-app-design.md`).

- **Library on the Mac.** Projects, folders and items are plain folders and files in `~/Documents/CloneOne Library`; a SQLite index keeps item identity across renames and moves, plus links, history, tags, stars and notes, backed up daily. Import copies files and never moves them; deleting goes through Trash; changes made in Finder are followed. A shared library opens read-only on a second Mac while another has it open.
- **Window.** Toolbar (Import, New sequence, New folder and nine tool groups in which every tool appears once), folder sidebar with Recent, Starred and Trash, sortable item list, viewer with circular or linear map, sequence, features and history (AB1 traces for Sanger reads), and an inspector with the saved file location, links, tags and notes. No option appears twice on a screen.
- **Tools inside the window.** CloneOne's existing Streamlit tool screens run on a private local engine and open in a tool pane with the selected item already loaded. Uploads become library pickers and download buttons become "Save … to library"; results wait under Unsaved results until the Save sheet stores them with links and history. With `CLONEONE_DESKTOP` unset, the web app is unchanged.
- **CloneOne.app.** `tools/build_macos_app.py` builds an ad-hoc signed Apple-silicon app with PyInstaller. New optional extras: `desktop` (PySide6 6.11.3) and `macos-build` (PyInstaller 6.22.3); `pytest-qt` 4.5.0 joins `dev`.
- **Sequenced Construct Validation shows its results again.** Five `st.iframe(..., scrolling=True)` calls in the verification tool used a Streamlit argument that version 1.62 no longer accepts, so pressing "Align and verify all Sanger reads" (and the AB1 trace window, alignment map and mutation views) stopped with an error page instead of showing the alignment. The argument is gone and a test now drives a read through to its alignment map. This affected the web app as well.
- **SnapGene molecules keep their file name.** A `.dna` file carries no name field, so Biopython used the first word of the file's comment: `pUC19.dna` became "See" (from "See also GenBank accession L09137."), and results saved from it were named `See_circular_300dpi`. SnapGene files now use the file name, as SnapGene itself shows it.
- **The keyboard reaches the dialogs.** New project, New folder, New sequence, Rename and the Save sheet were created with Qt's macOS "sheet" window flag, and such a window never becomes the key window: real key events never arrived, so no name could be typed (synthetic key events in tests did arrive, which is why this was not caught). The flag is gone; the dialogs stay window-modal and now open as panels over the window.
- **New project, New folder, New sequence and Rename open ready to type.** The buttons are built before each sheet adds its rows, so they came first in the tab order and the sheet opened with a button focused: typing did nothing until the field was clicked. The cursor now starts in the first field, and Rename starts with the old name selected so typing replaces it.
- **Known limitation found while testing.** Biopython 1.88's AB1 reader rejects some chromatograms with a bare `AssertionError`; CloneOne now says so in plain words instead of showing an empty message. The reader itself is unchanged.

### Silent-fallback sweep (10 October 2026)

Every `except` handler in the source (161 of them) was classified by what its failing
branch does, looking for the pattern behind three earlier defects: the handler
substitutes a weaker scientific claim and the user is never told. Five reachable cases
were fixed; the rest are parse guards, optional-dependency probes, explicit
`st.error` reports or documented IUPAC behaviour.

- **RNA sequence preservation no longer reports FAIL when nothing was compared.** If the annotated RNA region could not be read from the construct, or if two RNA gene features were annotated, `actual` fell back to an empty string and the check asserted FAIL — claiming the RNA had been altered when no comparison had taken place. Both now report UNVERIFIED with the reason. A genuinely altered RNA still fails.
- **An unresolvable RNA location no longer silently truncates the validation report.** The early return dropped promoter, orientation, transcription-path and preservation checks with no indication; it now names the checks that were not run.
- **SnapGene annotation sections report what they lost.** Two `except: pass` blocks discarded the record description and the whole feature table without comment, and features with unreadable coordinates were dropped uncounted. Each loss is now recorded and surfaced through the existing import-warning channel when the sgffp record is the one used.
- **AB1 dye order distinguishes measured from assumed.** A file with no `FWO_1`/`FWO_2` tag was given the assumed order `GATC` and reported it as if read from the file; the trace channel order decides which peak is drawn as which base. The record now carries `channel_order_source`, an incomplete or non-A/C/G/T tag is reported, and a missing channel set is reported instead of silently producing an empty chromatogram.
- **A frameshift's premature-stop distance is no longer reported as absent when it could not be computed.** The `except: pass` left the distance as `None`, indistinguishable from "no premature stop found"; the row now says the downstream translation was unavailable.

### RNA guardrail record loss (10 October 2026)

- The RNA input check no longer loses a record's evidence in silence. When a saved/imported record could not be converted, `_rna_guardrail_document` caught the failure with `except: pass` and rebuilt the document from the bare sequence, dropping its features, name, description, topology and provenance. Imported annotations are the detector's strongest evidence, so an annotated tRNA/rRNA gene was then screened as an unannotated sequence: the functional-RNA warning and the "Open RNA Expression Cloning" route disappeared, and a non-coding RNA gene could be carried into the CDS expression workflow unchallenged.
- The conversion now keeps the feature table when it is still usable — so the RNA call is preserved — and otherwise states that the check ran on the sequence alone. Annotations are reused only when the record describes that exact sequence, so edited text never inherits stale coordinates.
- The logic moved from the Streamlit page into `rna_analysis.guardrail_document_from_record`, which returns the document and a note, so it is unit-testable; the page only renders the note.

### Full-codebase review, third pass (10 October 2026)

- Cloning primer design now reports a target that is not codon-aligned. With reading-frame preservation requested, `Add ATG if absent` and `Add TAA if absent` added whole codons to a target of any length, so a target whose length is not a multiple of three produced primers whose added stop codon was out of frame, with no warning. The additions were each checked for codon length, but the target between them never was.

Verified unchanged in this pass: primer binding-site search completeness against
brute force, IUPAC complement/reverse-complement and GC against Biopython, six-frame
translation, final-clone GOI validation on both strands with negative controls, and
biological exon ordering through the GenBank, GFF and BED12 import paths.

### Full-codebase review, second pass (10 October 2026)

Findings from reading the rest of the codebase and cross-checking each scientific
module against a reference implementation or a brute-force enumeration.

- A restriction digest no longer splits a fragment at a cut its own scan marked unsupported. A site whose bottom-strand boundary falls outside a linear molecule (a Type IIS site near a sequence end) produced an extra fragment and wrong fragment sizes, contradicting both the enzyme table in the same result and Biopython. Site rows now carry an explicit `cleavage_supported` flag and the digest honours it.
- The aliphatic index is calculated from exact mole percentages instead of the display-rounded composition table, so its reported six decimals are correct.

Verified unchanged in this pass, each against an independent check: six-frame ORF
enumeration and coordinates, CRISPR guide discovery and off-target screening for all
four effectors, mutation consequence calls on both strands, feature remapping across
edits, Gibson/homology assembly geometry and primers, expression fusion frame and
stop handling, and the remaining protein properties.

### Scientific review fixes (10 October 2026)

Findings from cross-checking the cloning core against Biopython and primer3. The
package version is unchanged.

- Tm values now report their method. Primer3 rejects ambiguous IUPAC bases, so a primer containing N/R/Y silently received a crude Wallace-rule Tm; `tm_estimate` returns the method and reason, and the primer workflow shows a warning instead of presenting the estimate as nearest-neighbor.
- Terminal stop-codon removal respects the reading frame. A stop-like triplet at the end of a sequence whose length is not divisible by three is no longer removed, and the inputs stage explains why rather than offering the checkbox.
- Golden Gate overhang validation reports mis-ligation risk: pairs differing by a single base (directly or against the complement) and AT-only overhangs that ligate weakly. These are advisories and do not block a design; unusable overhangs still block it.
- `site_summary` reports a sticky-end enzyme's catalogue overhang. An operator-precedence bug labelled every non-blunt enzyme "sequence-dependent" (EcoRI read as sequence-dependent rather than AATT).
- The PCR simulator supports circular templates, so a plasmid product crossing the origin is found, and it now returns every possible product instead of silently choosing the shortest when a primer binds more than once. Overlapping primer footprints no longer yield a product.
- Restriction cut geometry treats a boundary at position 0 or at the final base of a linear sequence as unsupported, matching Biopython. Catalogue disagreement drops from 24 enzymes to 4, all of which are degenerate sites matching both strands at one position, where CloneOne reports both orientations by design.

## 1.3.1 — recovery release (10 September 2026)

- Restored scientific workflows, interface translations, supporting assets and regression coverage removed in the prior update.
- Retained import-path, primer sequence, navigation and deployment rate-limit fixes.
- Validated the recovered application with 526 passing tests.
- Continues the 1.3.x version series.

## 1.3.0 — input, host and interface revision (9 September 2026)

- Reused shared sequence parsing for editable gene/CDS and organism identity, consistent GC/length/molecule summaries and conservative two-strand CDS evidence.
- Kept the donor list; added a shared Prokaryotic/Eukaryotic recipient hierarchy with explicit custom taxonomy validation, codon surrogates and constraints-only modes.
- Added input checks before GOI design, deduplicated existing terminal fusions and retained recipient-specific processing findings in reports.
- Consolidated protein motif/hydropathy screens, retained exact regions, added HMMER domain-table imports and carried identity/evidence through protein-directed DNA design.
- Shared navigation reset/scroll handling, repaired Home guide return paths and added responsive light/dark and persistent English/German/Chinese interface preferences.
- Extended the existing moderated comments service with institution, public replies and an optional private GitHub storage adapter.
- Preserved previous scientific/transcript/RNA/cloning repairs. See docs/INPUT_HOST_INTERFACE_UPDATE.md, docs/EXPRESSION_SCIENTIFIC_RATIONALE.md and docs/PRE_IMPLEMENTATION_AUDIT.md, and the final validation evidence.

## 1.3.0 — scientific and expression revision (2026-09-08; version retained)

- Preserved the latest transcript matching, annotation import, gene-model images, isoform comparison and UCSC additions.
- Repaired RNA dependency state, feature extraction, evidence classification, compartment planning, construct validation and annotation exports.
- Added host comparison, visible protein regions, linked CDS screening and explicit protein-region DNA design within Protein Sequence Analysis.
- Added strict model-evidence imports, native SignalP/InterProScan/Infernal/tRNAscan-SE parsers and bounded optional local RNA folding.
- Corrected Sanger indel/support handling, CDS qualifiers, reverse Type IIS coordinates, circular overlaps and compound-feature transforms.
- Added scientific regressions and a separate, pinned NCBI development reference panel. See docs/SCIENTIFIC_EXPRESSION_UPDATE.md.

## 1.3.0 — RNA expression workflow revision

- Removed standalone RNA Sequence Analysis entries from Basic Tools; ORF Finder and Translate retain lightweight RNA-awareness routing.
- Rebuilt RNA Expression Cloning around RNA/DNA input orientation, RNA-specific cassette preparation and vector-resident expression architecture.
- Promoter and generic terminator sequences are no longer mandatory cassette inputs when they are already provided by a validated expression vector.
- Added hidden reuse of CloneOne's existing restriction, Gibson, Golden Gate and homology/recombination cloning engines inside the RNA Expression Cloning window.
- Added expression-vector input, architecture inspection, cloning strategy, RNA construct validation and final construct export without redirecting users to CDS Expression Cloning.

## 1.2.0

- Expanded Protein Sequence Analysis into host-aware soluble-expression profiling.
- Added separate prokaryotic and eukaryotic protein-context rules while preserving the same user-facing tool name in each Basic Tools section.
- Added conservative sequence-derived screening for N-terminal signal/signal-anchor candidates, Tat-like context, bacterial lipobox-like motifs, transmembrane-like hydrophobic segments, low-complexity regions, cysteine burden, eukaryotic N-X-S/T sequons, selected terminal motifs and functional motif candidates.
- Added transparent host-compatibility interpretation for E. coli cytoplasm/periplasm, Bacillus secretion, HEK293/HEK293T, CHO, insect cells, yeast and Pichia/Komagataella contexts.
- Added external validation catalog for NCBI CDD, Pfam/HMMER, InterPro, UniProt, PROSITE, SignalP, Phobius, DeepTMHMM, IUPred, NetSurfP, Protein-Sol, AGGRESCAN3D, Foldseek, PSORTb/DeepLoc and phage-specific PHROGs/HHpred without bundling external databases.
- Preserved existing ProtParam-style physicochemical calculations and CDS/RNA workflows.

## 1.0.0

- First public production release of CloneOne.
- Includes the finalized eukaryotic tools and existing molecular biology workflows.
- Prepared for public Streamlit deployment.

## 2.19.1

- Extended Eukaryotic CDS & Transcript Analysis with exon/intron model tables,
  biological-order exon joining and final peptide/product lists.
- Added a bounded two-strand GT-AG splice-site/ORF heuristic for raw genomic
  sequence. Every raw model is labelled as a prediction requiring transcript,
  protein or evidence-aware gene-prediction validation.
- Added GenPept `.gp/.gpt` parsing and imported protein processing/PTM feature
  interpretation, including signal/transit peptides, propeptides, mature
  peptides/chains, modified sites, glycans and covalent bonds.
- Preserved explicit manual translation. Joined-exon FASTA is offered only for
  a generated multi-exon sequence; protein/peptide FASTA is offered only after
  manual translation or extraction of an annotated mature product.
- Added raw, annotated compound-CDS, GenPept, PTM/product, UI and workload-bound
  regression coverage.

## 2.19.0

- Separated Basic Tools into Prokaryotic Analysis and Eukaryotic Analysis while
  retaining one integrated Cloning Workflow and one implementation of every
  shared protein, primer, mapping, plasmid-design and CRISPR engine.
- Added Eukaryotic CDS & Transcript Analysis with DNA/RNA input, declared input
  interpretation, imported feature coordinates, Kozak/polyadenylation candidate
  screens and explicit manual translation of a selected CDS.
- Added Protein Targeting & Secretion Analysis with clearly labelled exact-motif
  and hydrophobic-window screens for mammalian, insect, yeast and Pichia-oriented
  review; results do not claim model-based localization or experimental evidence.
- Added Eukaryotic Expression Cassette Validator with purpose-aware transient,
  integrating, episomal/shuttle and baculovirus-transfer checks. A classical MCS
  is optional, and a eukaryotic origin is not required solely for integration.
- Added host profiles for HEK293, CHO, Sf9/Sf21, High Five,
  *Saccharomyces cerevisiae* and *Komagataella phaffii* (Pichia) without bundling
  vector or biological-part sequences.
- Applied the new-tool export rule: analyses and properties use branded CSV;
  sequence FASTA appears only after a user action generates a new protein.
- Expanded the allowlisted direct-route registry from ten to thirteen tools and
  added workload guards, navigation-state preservation and regression tests for
  the new eukaryotic services and interfaces.

## 2.18.1

- Separated Translate from ORF analysis: ORF hand-offs now require a manual
  translation click, six direct protein frames visually mark complete M-to-stop
  segments, and exports are all-frame CSV or selected-frame FASTA.
- Renamed the visible standalone tool to Protein Sequence Analysis and grouped
  Basic Tools consistently as Sequence Analysis, Primer and Mapping, and
  Molecular Design.
- Added optional cloning-primer restriction tails with target/full-input site
  pre-screening and explicit confirmation for internal target cuts.
- Added visible CloneOne logo/version/date provenance to PDFs and raster maps,
  plus visible CloneOne/version/date comment rows in CSV downloads.
- Removed the Vectors & Biological Parts Database, bundled reference-vector
  records and all database-backed sequence selectors from the shipped source.
- Changed Design Plasmid to accept only user-supplied backbones and explicitly
  ordered user-supplied components while preserving deterministic assembly,
  validation, maps and exports.
- Added proprietary source, copyright, third-party software, trademark and asset
  provenance notices for the private-repository hosted-service deployment model.
- Replaced Hira Ahmad with Hizbullah Khan as the intended service operator while
  retaining Sayed Abdullah as the stated software rights holder.
- Replaced the tag-triggered source-archive workflow with private deployment
  verification; no public source or binary package is produced.
- Added user-input ownership, temporary processing permission, rights warranty,
  takedown contact and no-patent/no-freedom-to-operate terms.
- Removed vendor-inspired descriptions from independently designed map code and
  documented descriptive third-party trademark use.

## 2.18.0

- Added ten stable, top-level direct Streamlit routes for the eight established
  Basic Tools, GOI Optimization and standalone Protein Sequence Analysis.
- Added one validated public-tool registry for route slugs, browser titles,
  descriptions, search phrases, related tools, references and allowlisted lazy
  handlers.
- Added a standalone Protein Sequence Analysis interface that uses the same validated
  physicochemical-property service as Translate.
- Routed GOI Optimization through the existing shared expression service while
  retaining the established cloning-workflow UI, session keys and exports.
- Added related-tool and Back to Home page links without adding a second visible
  automatic navigation menu.
- Added centralized cloneone.de/application base URLs, canonical-page manifest
  generation and truthful SoftwareApplication JSON-LD data for the separate
  server-rendered website.
- Added disabled-by-default, content-free direct-route analytics containing only
  the allowlisted event, tool ID and application version.
- Documented the cloneone.de canonical-page, sitemap, robots, structured-data and
  deployment workflow. Cross-origin iframe and CORS/XSRF relaxation remain off.
- Preserved the public, free, advertising-free, no-login, memory/session-only
  model and all 2.17.0/2.17.1 operations, admin and contact-email safeguards.

## 2.17.1

- Added the confirmed `cloneone.de` mailbox and forwarding-alias contacts to the
  public Support, Impressum, Privacy and Terms views.
- Assigned `contact@cloneone.de` to general enquiries,
  `support@cloneone.de` to technical/security reports,
  `privacy@cloneone.de` to privacy requests and `admin@cloneone.de` to operator
  administration.
- Documented that published contact addresses do not grant administrator access
  and that forwarding configuration and credentials remain outside source code.
- Expanded deployment checks to verify delivery, reply behavior, monitoring and
  restricted access for every published address.

## 2.17.0

- Added safe deployment-readiness checks for public/admin role separation,
  expected version, deployed commit, monitored URL and optional comments.
- Added one anonymous application-session event and an offline aggregate log
  summarizer that never reproduces unrelated log text or user input.
- Added scheduled Streamlit health checks and tag-triggered release evidence
  with complete tests, packages, source archive and SHA-256 checksums.
- Expanded the private admin portal with safe provider-dashboard links and
  decoupled it from the optional comments database.
- Preserved security rate windows and the anonymous session marker when users
  clear scientific session data, preventing reset-based throttle bypass.
- Added a provider-boundary deployment architecture and read-only Supabase
  permission-verification queries.

## 2.16.2

- Moved the Scientific Guides and Vectors & Biological Parts Database from Basic Tools to Resources.
- Added a vertical Resources display with four independently opened guide/database panels and **Back to Resources** navigation.
- Added pre-parse upload count/name checks, scientific workload limits and bounded
  per-process execution slots for overload protection.
- Hardened the optional comments API with explicit enablement, HTTPS host validation,
  redirect/response limits, session throttling and least-privilege database grants.
- Added admin login throttling, stronger PBKDF2/TOTP validation, idle/absolute
  session expiry and privacy-safe operational security events.
- Added CodeQL, dependency auditing, Dependabot, incident response and operations
  runbooks. Removed the obsolete unreachable authentication helper.

## 2.16.1

- Changed tool-workspace return actions to **Back to Tools**, returning users to the Tools window rather than Home.
- Added an anonymous Support comment interface with explicit public-display consent, moderation-ready pending submission, approved comment history and admin replies.
- Added a production comments database schema that permits public read access only to approved comments and gives public users no update or delete permissions.
- Added separate-admin deployment guidance; scientific sequences, uploaded files and raw IP addresses are not written to comments or analytics storage.

## 2.16.0

### Original showcase redesign and scientifically constrained design tools

- Removed the duplicate Open Tools control and changed every Home Explore card
  into a dedicated informational page with no tool-launch or workflow-start action.
- Reduced the Tools landing page to one Basic Tools section and one Cloning
  Tools section; removed cross-workspace duplicates from the tool sidebars.
- Removed CloneOne distribution downloads and installation guidance from the
  public Resources page while preserving scientific result exports.
- Renamed Restriction Mapper to Find Restriction Sites & Map and placed the
  Popular set and Choose enzymes controls side by side over one canonical registry.
- Rebuilt Design Plasmid around Guided default and Manual assembly modes with
  explicit purpose, propagation host, final host, topology and assembly method.
- Added separate propagation, selection and GOI-cassette concepts; distinct DNA
  spacers, protein linkers and homology overlaps; T7-system checks; MCS uniqueness
  and optional frame checks; and Golden Gate/Gibson-specific settings.
- Simplified each Scientific Guide to exactly one strategy selector followed by
  the selected evidence-linked article and textual CloneOne support status. Removed
  search, comparison, downloads, saves, AI hand-off and tool-launch actions.
- Renamed the catalog to Vectors & Biological Parts Database, removed record
  downloads, clarified exact/reference/protein-level match semantics and expanded
  its small source-linked reference set for tags, linkers, reporters, localization,
  recombination and CRISPR components.
- Preserved the public, free, ad-free, no-login, memory/session-only deployment,
  disabled Project Directory, upload limits and all existing cloning calculations.

## 2.15.0

### Unified public interface and connected cloning workflow

- Replaced the former side-by-side Home sections with one CloneOne Overview
  and clickable detail cards for Cloning Tools, Basic Tools, Resources,
  Databases, Scientific Guides, Learning & Courses and About CloneOne.
- Added 19 source-linked learning tracks spanning sequence retrieval, primer
  design, PCR and gels, RNA/qPCR, construct design and cloning, transformation,
  protein workflows, genome editing, sequencing and alignment.
- Consolidated Basic Tools, Cloning Tools, Scientific Guides, Databases and
  Post-application Tools within one Tools surface; renamed all return actions
  to Back to Home.
- Changed Resources to one continuous Tutorial then Downloads page, and Support
  to one continuous Contact & Support, FAQ, then Legal & Privacy page.
- Reordered the cloning workflow to GOI Optimization, GOI Cloning, Final
  Construct Validation, Suggested Cloning Primers and AI Review, followed by
  Sequenced Construct Validation under Post-application Tools.
- Preserved construct topology, annotations and provenance across the GOI
  Cloning handoff. Final Construct Validation now hides direct input after a
  handoff, exposes an editable construct name, and restores direct input only
  after an explicit reset or direct entry.
- Made validation sequential: translate and verify, annotate, then continue to
  the separate Suggested Cloning Primers page.
- Added the Primer3-backed Suggested Cloning Primers page with explicit target
  selection, complete primer/amplicon details and CSV, FASTA, GenBank, JSON,
  Excel, SVG, PNG and full-report downloads. The page intentionally has no
  automatic next or proceed action.
- Preserved all validated scientific services and the open, advertising-free,
  no-login, memory/session-only public model, upload limits and disabled Project
  Directory/project saving.

## 2.14.5

### Stage 9 scientific guides and final integration

- Activated Cloning Strategy, Genome Integration and CRISPR-Cas System Guides
  with a versioned, immutable, source-linked reference catalog and explicit
  pending independent scientific-review status.
- Added structured principles, components, workflow overviews, use cases,
  advantages, limitations, sequence/organism constraints, failure modes,
  validation expectations and primary-source evidence.
- Added 13 cloning-strategy articles, 10 organism-aware genome-integration
  articles and six Cas9/Cas12a/Cas13 system profiles.
- Added manual text/category filtering and side-by-side comparison of up to
  three user-selected articles without automatic ranking or method selection.
- Added auditable JSON, CSV and Markdown exports and guarded navigation to
  already validated design tools; guide text never auto-fills a design.
- Limited CRISPR finder hand-offs to its validated native SpCas9, SaCas9,
  AsCas12a and LbCas12a rules. Cas13 remains educational only.
- Added manual, preview-only AI Review hand-off; no provider is contacted and
  no guide content is transmitted automatically.
- Preserved the open, ad-free, no-login, memory/session-only public deployment,
  all upload limits and disabled Project Directory/project saving.

## 2.14.4

### Stage 8 CRISPR guide RNA and PAM Site Finder

- Activated strict native-PAM guide discovery for SpCas9, SaCas9, AsCas12a and
  LbCas12a with versioned, source-linked effector rules and an explicit pending
  independent scientific-review status.
- Added both-strand guide/PAM orientation, 0-based internal and 1-based displayed
  coordinates, expected Cas9 blunt and Cas12a staggered cleavage boundaries,
  selectable SaCas9 spacer lengths and conservative PAM-proximal seed definitions.
- Added explicit GC, homopolymer, low-complexity, U6-context and sequence
  self-complementarity warnings without presenting the heuristic as RNAfold or
  a validated on-target activity score.
- Added optional local strict-PAM off-target nomination against target and
  submitted multi-record background sequences, including total/seed mismatches,
  risk category, annotation-derived functional context and explicit exclusion of
  bulges, non-canonical PAMs, chromatin and cellular context.
- Added FASTA, CSV, off-target CSV, JSON, expanded Excel, annotated GenBank, SVG
  and PNG exports plus explicit hand-offs to Plasmid Mapper, Restriction Mapper,
  Design Primers and preview-only AI Review.
- Added exact synthetic forward/reverse orientation, PAM, spacer, cut-boundary,
  mismatch, annotation, export and public-interface regression gates.
- Preserved the open, ad-free, no-login, memory/session-only deployment, all
  upload limits, and disabled Project Directory/project saving.

## 2.14.3

### Stage 7 biological parts and plasmid design

- Activated a searchable, versioned, offline Biological Parts Database with
  host/category/source/status filters, record details, citations, limitations,
  warnings and auditable catalog-release metadata.
- Added explicit redistributable and reference-only sequence states; citation-only
  records cannot expose sequence copy or design hand-offs.
- Bundled checksum-verified NCBI pBR322 (`J01749.1`) and pUC19 (`L09137.2`)
  reference-vector reconstructions and a source-linked pre-release set of
  bacterial parts plus reference-only yeast, mammalian, insect, plant and phage examples.
- Activated host-aware Design Plasmid with compatible vector-type filtering,
  user or verified-reference backbones, ordered catalog/custom components,
  orientation control and exact 0-based insertion boundaries.
- Added deterministic missing-component, host, orientation/frame, duplicate-origin,
  marker, restriction-site, size, repeat, overlap and viral-completeness findings.
- Added annotated draft GenBank, FASTA, feature CSV, audit JSON and SVG output,
  with guarded hand-offs to Plasmid Mapper, Restriction Mapper, Design Primers
  and preview-only AI Review.
- Preserved the open, ad-free, no-login, memory/session-only public deployment,
  all upload limits, and disabled Project Directory/project saving.
- Marked independent scientific curator approval as an unresolved public-launch
  gate instead of presenting automated source checks as human curation.

## 2.14.2

### Stage 6 primer design

- Activated Design Primers with adaptive detection, cloning, qPCR, optional
  **TaqMan strategy only**, Sanger and platform-aware long-read workflows.
- Added Primer3-backed annealing-region Tm, GC, hairpin, homodimer, heterodimer,
  repeat, low-complexity and 3′ composition reporting with explicit limitations.
- Added target-region selection, cloning-primer component anatomy, commercial
  restriction-enzyme validation, protective-base ladders, codon controls,
  linker/addition fields, internal-site screening and frame warnings.
- Added qPCR pair ΔTm reporting and internal TaqMan probe placement with explicit
  reporter/quencher labels and MIQE 2.0 method references.
- Added Sanger coverage/gap reporting and long-read workflow guidance without
  guessing changing platform adapter, tail or index sequences.
- Added target-first, both-strand local specificity against optional submitted
  multi-record background FASTA, including mismatch and 3′ mismatch positions,
  >79% identity flagging and plausible facing primer-pair products.
- Added primer FASTA, table CSV, auditable JSON and expanded Excel exports with
  Input, Target, Primers, Probes when applicable, Amplicons, Off-targets,
  Settings, Warnings and Methods sheets.
- Preserved the open, ad-free, no-login, memory/session-only public deployment;
  Project Directory and result persistence remain unavailable, and all existing
  upload/privacy limits remain unchanged.

## 2.14.1

### Stage 5 restriction and plasmid mapping

- Activated Restriction Mapper with searchable commercial enzymes, popular and
  manual sets, cutter/end filters, explicit site and cut-boundary coordinates,
  linear/circular maps and evidence-labelled REBASE/Biopython provenance.
- Added deterministic single/multiple in-silico digestion with physical fragment
  sequences, terminal-end metadata, circular-origin logic, exact reconstruction
  and total-length conservation checks.
- Added restriction tables and digest downloads in CSV, FASTA, JSON and SVG.
- Activated Plasmid Mapper with circular/linear maps, explicit metadata-presence
  reporting, editable names/categories/colours/coordinates/directions and manual
  feature creation.
- Preserved reverse-strand and compound/circular-origin feature parts, qualifiers,
  topology, description and cross-references in annotated GenBank round trips.
- Added SVG, annotated GenBank, feature-table CSV, report JSON and 300/600 dpi PNG
  exports with explicit source-annotation versus direct-calculation evidence.
- Kept the no-login, ad-free, memory/session-only Streamlit deployment model,
  disabled Project Directory and all 2.14.0 upload/privacy limits unchanged.

## 2.14.0

### Public Streamlit deployment

- Removed the login/account gate and authentication dependency; all currently
  validated tools now open directly.
- Removed the OIDC secrets template and all public-interface password, billing,
  pricing, subscription and advertising surfaces.
- Disabled Project Directory, project-file selection and project saving in the
  public interface.
- Added memory-only session lifecycle controls, tool reset, full-session clear,
  return-to-showcase cleanup and a short disconnected-session expiry.
- Enforced 1 MB plasmid/vector, 1 MB GOI/insert, 25 MB genome and 30 MB total
  session upload limits before scientific parsing.
- Routed every Streamlit upload through one validated upload wrapper and retained
  only filename/category/size metadata for cumulative-limit accounting.
- Added public Privacy, Terms, Impressum and scientific-disclaimer pages.
- Identified Hira Ahmad as intended operator and retained an explicit launch
  warning until a legally serviceable operator address is confirmed.
- Added Streamlit Community Cloud hardening configuration, deployment checklist,
  security policy and public-data restrictions.
- Activated the Stage 4 ORF Finder and Translate routes while preserving their
  verified shared scientific engine and Stage 3 functionality.
- Updated release metadata from the unfinished 2.13.8 Stage 4 source to 2.14.0.

## 2.13.8

### Stage 3 low-risk shared sequence tools

- Activated Complement and Reverse as the first scientific Basic Tool.
- Added independent complement, reverse and reverse-complement actions with no operation selected by default.
- Added complete IUPAC DNA complement handling, including ambiguous R/Y, S/W, K/M, B/V and D/H symbols.
- Added the shared Paste, Upload and Active project input surface with multi-record selection, molecule detection, validation, annotations and source provenance.
- Added FASTA and text downloads, native copy controls, explicit project saving and lazy Untitled creation only on Save.
- Added typed sequence handoffs with parent provenance and explicit coordinate transforms.
- Kept internal coordinates 0-based half-open and documented UI/export coordinates as 1-based inclusive.
- Preserved the public showcase, managed OIDC gate, Project Directory and existing Cloning Tools behavior.

## 2.13.7

### Stage 2 showcase and workspace shell

- Added a public showcase with Home, Tools, Resources and Support navigation.
- Added Home sections for CloneOne Overview and About.
- Added explicit Basic Tools and Cloning Tools workspace choices.
- Added Resources sections for Tutorial, Downloads and installation guidance.
- Added public Contact & Support and FAQ content.
- Added smooth rounded blue hover states for showcase navigation and outlined login/account actions.
- Kept project directories and scientific workspaces behind the managed OpenID Connect gate while leaving showcase content public.

### Project Directory and Basic Tools

- Consolidated project description, creation, existing-project selection and saved directories into one Project Directory panel.
- Made the creation workspace editable while keeping selected saved-project paths read-only.
- Kept explicit project selection, lazy Untitled creation on Save and stale-project clearing after workspace changes.
- Added the approved unified Basic Tools sidebar with twelve reserved tools plus Project Directory.
- Kept every Stage 2 Basic Tool scientifically disabled until its later evidence and validation gate.

### Compatibility

- Routed the CLI and source launcher through a thin application shell.
- Preserved the established Cloning Tools workspace, navigation order and scientific engines.
- Added authenticated, unauthenticated, navigation, project-state and UI smoke tests.

## 2.13.6

### Shared scientific architecture foundation

- Added canonical sequence documents with molecule type, topology, original-content retention, parser findings, and source provenance.
- Added explicit 0-based half-open coordinate contracts with 1-based inclusive display conversions and circular-origin interval support.
- Added evidence, reference, validation-finding, and result-envelope contracts for future tool hand-offs and exports.
- Added Streamlit-independent upload and project-file adapters around the existing validated sequence parser.
- Added compatibility result adapters for six-frame translation, protein properties, primer metrics, restriction scans, and sequence maps.
- Added parity tests confirming that compatibility adapters return the same scientific values as the existing engines.
- Preserved the complete 2.13.5 interface and made no change to visible workflows, authentication, or scientific calculations.

## 2.13.5

### Project and navigation structure

- Split project management into separate Create Project Directory and Select Directory workspaces.
- Moved active-project selection out of the sidebar and into Select Directory.
- Removed the global Start new analysis button while preserving the tool-specific reset controls.
- Reorganized the sidebar into Project Directory, Tools, Resources, and Company.

### Resources and company pages

- Made Tutorial, Download, and FAQ & Comments separate Resources pages.
- Moved How to install under Download and removed download controls from Tutorial.
- Added fixed right-column spaces for Google Ads and Newsletter & blog content on Tutorial.
- Added Company pages for About CloneOne, Premium & Pricing, and Contact & Support.
- Added local comments, support-request drafts, and bug-report storage outside visible project directories.

### Authentication and branding

- Added a login-first OpenID Connect gate before project creation, directory selection, or scientific-tool use.
- Added the exact Free use — login required message and a temporary first-display login card.
- Added an explicit development-only authentication bypass for local testing.
- Reduced the logo to 260 px and increased the top spacing so the full mark remains visible.

## 2.13.4

### Tutorial and downloads

- Added Tutorial views for Getting started, How to install, Tool tutorials and the complete workflow.
- Added shared web, Windows, macOS, Linux and source download choices to Tutorial and About.
- Kept unpublished release links visible but disabled instead of presenting broken downloads.
- Added version and local system information under About CloneOne.

### Manual AI Review foundation

- Added a separate AI Review workspace for optional advisory review requests.
- Added manually selected biological models: Evo 2, ESM, DNABERT-2, Nucleotide Transformer, AlphaGenome and ProGen2.
- Added manually selected OpenAI, Claude and DeepSeek general reviewers with explicit model identifiers.
- Added manual data-sharing levels, explicit consent and a downloadable request preview.
- This release performs no external AI calls, stores no API keys and never transmits sequence data.

### Maintenance

- Grouped sidebar navigation into Select directory, Tools and CloneOne.
- Corrected stale README version references and reorganized the 2.13.x changelog headings.
- Preserved the 2.13.3 cleanup and all deterministic scientific/parser behavior.

## 2.13.3

### Maintenance

- Removed obsolete version-specific CloneOne launcher scripts.
- Removed the redundant `run_cloneone.py` source launcher.
- Removed the bundled `get-pip.py` bootstrap script.
- Retained the supported `cloneone`, `python -m cloneone`, and Streamlit development launch paths.
- No scientific workflow or sequence-analysis behavior changed.

## 2.13.2

- Replaced the packaged CloneOne logo with a transparent-background asset.

## 2.13.1

- Labeled left and right homology-arm sequence inputs explicitly.
- Simplified Homology / recombination to one optional **GOI / selection marker inside homology arms** checkbox and sequence input.
- Removed the separate Markerless / Include selection marker selection controls.
- Retained the 2.13.0 reset, SnapGene parser robustness, safe TXT/SEQ detection, and startup dependency verification.

## 2.13.0

- Renamed the four scientific workspaces to GOI Optimization Tool, GOI Cloning Tool, Construct Annotation Tool and Construct Alignment Tool.
- Reorganized GOI Optimization Tool so host/start-stop/codon/tag/restriction settings appear above a large sequence workspace with sequence metrics and a dedicated OPTIMIZE GOI action.
- Added two-stage startup verification for supported Python plus executable smoke tests of the scientific dependency stack, with standalone text/JSON environment reports.
- Added the official CloneOne logo as a packaged application asset.
- Incorporated reset-time DNA/uploader clearing and tolerant SnapGene sequence-first recovery for malformed trailing metadata.
- Improved diagnostic output to report dependency versions and subprocess crashes rather than only package presence.

## CloneOne 2.4.0 - structured cloning, detection and sequencing primer workflow

- Split Cloning Strategy primer work into cloning, detection/confirmation, and sequencing tabs.
- Added 6-base restriction-primer ladder/clamp generation and selected-site safety checks.
- Added color-coded cloning-primer anatomy: ladder, enzyme recognition site, optional frame bases, and construct-complementary region.
- Added C-For/C-Rev, D-For/D-Rev and sequencing-primer naming conventions.
- Added polymerase-aware annealing guidance using only the matched primer region.
- Added optional whole-insert flanking confirmation PCR and ~500 bp vector-to-insert junction PCR.
- Added conservative Sanger primer walking with vector-flanking primers and internal primers for longer inserts.
- Added primer-free whole-plasmid sequencing note.
- Added downloadable XLSX workbook containing primer ordering data and construct/plasmid context.

## CloneOne 2.3.1 - annotated plasmid import and expression-boundary fixes

### Annotated sequence import
- Improved SnapGene `.dna` handling as a binary annotated-plasmid format rather than treating it like FASTA/plain sequence.
- Preserved source record names, topology, annotations and feature names where available.
- Preserved compound/circular feature segments so annotated features crossing the plasmid origin extract correctly.
- Added an annotation table for imported GenBank/ApE/EMBL/SnapGene records and clearer annotated-CDS selection.
- Added `.ape` and `.seq` input aliases.

### Expression architecture
- Corrected N-terminal fusion assembly so the translation start belongs to the complete fusion.
- When an N-terminal tag lacks its own ATG, the chosen start codon is placed at nucleotide 1 and the target CDS initiator is removed from the internal tag/target junction.
- If a supplied N-terminal component already begins with ATG, CloneOne does not add a duplicate start codon.

### Construct & expression vector/plasmid workflow
- Renamed the input stage to `Construct & Expression Vector/Plasmid`.
- Added advisory 5′ start / 3′ stop checks for the construct/insert.
- A terminal stop now explicitly warns that it can prevent translation into a vector-encoded C-terminal tag/fusion.
- A missing terminal stop is reported as potentially intentional for vector-encoded C-terminal fusions or vector-supplied stop codons.
- These checks do not block progression to cloning.

### Testing
- Added regression tests for N-terminal start-codon relocation, components with their own ATG, SnapGene binary annotations/circular features, and start/stop boundary summaries.
- Test suite expanded to 20 tests.

## CloneOne 2.3.0 - sequence import and connected workflow navigation

### Sequence input
- Added direct expression-CDS upload alongside paste/edit input.
- Added FASTA-family (`.fasta`, `.fa`, `.fas`, `.fna`, `.ffn`, `.frn`), plain-text, GenBank/NCBI (`.gb`, `.gbk`, `.gbff`, `.genbank`), EMBL, and SnapGene `.dna` import.
- Added multi-record selection for sequence files containing more than one record.
- Added annotated CDS selection for GenBank/SnapGene-style records so a user can choose an individual CDS instead of the whole record.
- Expanded the downstream plasmid/vector and insert input page to use the same file import system.

### Workflow navigation
- Renamed the former `Sequences` tab to `Construct & Plasmid Inputs`.
- Renamed downstream steps to `Cloning Strategy`, `Construct Review`, and `Verification & Report` for clearer purpose.
- `Send optimized CDS` now transfers the sequence and opens the downstream input tab automatically.
- Added consistent `Export / next step` navigation at the end of the main workflow stages.
- Updated Streamlit requirement to `>=1.60,<2` to use stable stateful tab navigation.

### Maintenance
- Updated legacy construct export filenames to use the current CloneOne version.
- Added upload/parser tests; test suite expanded to 16 tests.

## CloneOne 2.2.0 - expression workflow and report cleanup

### Added

- Explicit start-codon control with an ATG normalization option and a traceable start-codon change record.
- A single pre-tag control to remove the target terminal stop codon before C-terminal tags/components.
- Clear warning/blocking when a C-terminal tag is selected while a native target stop codon remains.
- One-step expression design + codon optimization workflow with separate Input and Output sections.
- Final CDS highlighting for start-codon changes, host-fit codon changes, N-terminal additions, C-terminal additions, and stop-codon changes.
- Uniform expression ZIP export containing DNA FASTA, protein FASTA, PDF report, modification CSV, JSON summary, and optional purification/buffer guidance.
- Tests covering ATG start normalization, C-terminal stop handling, tag placement, and ZIP report contents.

### Changed

- Simplified expression-design wording, including `Grand average of hydropathy (GRAVY)` and `Theoretical isoelectric point (pI)`.
- Main output now focuses on the final color-coded sequence and protein expression profile.
- Purification/buffer guidance and the full modification log moved to optional details while remaining in exported reports.
- `Change poor-fit codons only` now preserves a complete change audit trail instead of losing changes made in an intermediate sequence.
- PDF tables now use wrapping paragraph cells and repeated headers to prevent overlapping text in long report cells.

### Scientific behavior

- Start-codon normalization is intentionally separate from synonymous codon optimization. CloneOne does not silently reinterpret GTG/TTG as ATG.
- The `poor-fit codon` mode remains a transparent host-preference heuristic, not a formal rare-codon frequency database.

## CloneOne 2.1.0 — engineering and portability release

### Added

- Cross-platform `cloneone --doctor` environment/dependency report.
- `cloneone --version`, `--no-browser`, and `--port` CLI options.
- GitHub Actions test/build matrix for Windows, macOS and Linux using Python 3.12.
- Shared VS Code Python/testing settings and extension recommendations.
- `.gitignore`, `.gitattributes`, and `.editorconfig` for repository hygiene.
- Development setup and Git workflow documentation.
- Tests for CLI workbench discovery and package/version consistency.

### Changed

- CLI now launches the packaged `cloneone/ui/workbench.py` instead of relying on top-level `app.py`.
- Package version promoted from `2.0.0a1` to `2.1.0`.
- Setuptools package discovery now automatically includes future `cloneone.*` subpackages.
- `pyproject.toml` is explicitly documented as the authoritative dependency source.
- User-facing application/report labels updated to CloneOne v2.1.
- Source launchers now use safe `pathlib`/`runpy` behavior rather than `exec(open(...))`.

### Removed

- Generated `_report_render/` content from the source distribution.
- Obsolete `CloneOne_v1_6.py` launcher.

### Scientific scope

CloneOne 2.1 intentionally does **not** alter the underlying prototype scientific heuristics inherited from the v1.6 workbench. Codon presets, sequence-design heuristics, signal/TM screening, and expression guidance should be curated and scientifically validated in separate releases before being treated as experimentally predictive.
