# Third-party software notices

CloneOne depends on third-party software. Each component remains governed by its
own licence. Pinning or listing a package here does not replace the licence text
supplied by that package or its upstream project.

| Component | Current project constraint | Licence family / notice |
|---|---|---|
| Streamlit | `1.67.0` | Apache License 2.0 |
| Biopython | `>=1.83` | Biopython License Agreement |
| sgffp | `>=0.21,<0.23` | MIT |
| pandas | `>=2.2` | BSD 3-Clause |
| primer3-py and Primer3 | `>=2.0.3`, **bundled in both apps** | GNU GPL v2 **or later** — see "How the Primer3 licence position was established" below. CloneOne is GPL-3.0-or-later, so the two may be distributed together under GPL v3. Both app bundles carry Primer3 together with the C and Cython source of libprimer3 and of the bindings, which is what the GPL asks a binary carrying GPL code to carry. `cloneone/extras.py` remains the path for a checkout that is missing it, and puts the person's own extras folder ahead of the bundled copy so a newer Primer3 they install wins. |
| ReportLab | `>=4.2` | BSD-style |
| XlsxWriter | `>=3.2` | BSD 2-Clause |
| Pillow | `>=10.0` | HPND/MIT-CMU-style project licence |
| NumPy | `>=1.26` | BSD 3-Clause, with separately licensed bundled components |

CloneOne's own source is published under GPL-3.0-or-later (see `LICENSE`), which
is compatible with Primer3's GPL-2.0-or-later terms. The tag workflow verifies the
source but does not create a source archive or binary package. Before
distributing a binary package, generate a complete dependency inventory and
preserve the notices each component requires.

Scientific publications, data services and external databases cited in the
interface are references, not bundled data licences. CloneOne 2.21.0 contains no
bundled vector or biological-part sequence database.

### Structure prediction and structure search: carried by nobody

The structure-evidence section runs two open-source projects that CloneOne does
**not** bundle, ship, vendor or redistribute. Neither is a dependency in
`pyproject.toml`, neither reaches the wheel or either app bundle, and CloneOne
downloads neither. They are listed because CloneOne builds a command line for one
and reads the other's published data, and both deserve attribution for that.

| Component | How CloneOne reaches it | Licence / terms |
| --- | --- | --- |
| Foldseek | Not carried. Found on `PATH` if the person installed it, and run as a subprocess. `cloneone/services/foldseek_runtime.py` is the only place that looks for it, and explains its absence rather than failing. | GNU GPL v3.0. The same licence family as CloneOne, so bundling would raise no licence question; it is left out for size, not for terms. Cite van Kempen M, Kim SS, Tumescheit C, et al. Nat Biotechnol 2024;42(2):243-246. |
| Foldseek structure databases (PDB, Alphafold/*, ESMAtlas30) | Not carried and not downloaded by CloneOne. `foldseek databases <name> <dir> tmp` fetches them, which is Foldseek talking to its own servers. | Each database keeps the terms of the body that publishes it. CloneOne neither copies nor redistributes any of them, and cannot tell how current a downloaded copy is. |
| ProstT5 model weights | Not carried. Downloaded once by Foldseek itself when the person asks for a search from a plain sequence. | The weights are the ProstT5 authors' to license. Cite NAR Genomics and Bioinformatics 2024;6(4):lqae150. |
| AlphaFold Protein Structure Database (EMBL-EBI) | Not carried and not vendored. An optional lookup sends a UniProt accession and reads back the published model; see PRIVACY.md. | Model data is available for academic and commercial use under CC BY 4.0, per EMBL-EBI's licence and disclaimer, and subject to EMBL-EBI's terms of use. Cite Varadi M, Anyango S, Deshpande M, et al. Nucleic Acids Res 2022;50(D1):D439-D444 and Jumper J, Evans R, Pritzel A, et al. Nature 2021;596(7873):583-589. |

**CloneOne runs no structure prediction of its own.** It reads a prediction
AlphaFold published and runs a search Foldseek performs. Nothing in this project
folds a protein, and no output of this section is CloneOne's own structural
work.

### Reference data in the repository, not in the application

The repository vendors a few database records, and transcribes a few numbers an
outside tool computed, so the scientific reference tests in `tests/science/` can
check CloneOne against outside values without a network.
They are **not part of the application**: `pyproject.toml` packages only
`cloneone*`, so no test data reaches the wheel, the Mac app or the Windows
installer. They are redistributed by the repository, which is why they are
attributed here. Each record is named in full rather than by a wildcard, so
that a record added later cannot inherit an attribution written for the ones
already here; a test in `tests/test_ip_compliance_v2181.py` holds the table
and the directory to each other.

| Data | Where | Licence / terms |
| --- | --- | --- |
| UniProtKB entries P00698, P69905, P02769, P00760 | `tests/science/data/uniprot_P00698.json`, `tests/science/data/uniprot_P69905.json`, `tests/science/data/uniprot_P02769.json`, `tests/science/data/uniprot_P00760.json` | Creative Commons Attribution 4.0 International (CC BY 4.0), as stated in the UniProt release README. © 2002-2024 UniProt Consortium. Retrieved 18 December 2026, unmodified. |
| GenBank records J01749.1 (pBR322) and L09137.2 (pUC19) | `tests/science/data/pBR322_J01749.1.gb`, `tests/science/data/pUC19_L09137.2.gb` | NCBI GenBank flatfiles, retrieved unmodified. The terms covering GenBank records have not been verified in this project; see `docs/protein_production/third_party_licensing.md`. |
| EMBOSS `Epk.dat` pKa values (nine numbers: two termini, seven side chains) | `tests/science/reference_data.py` (`EMBOSS_PKA`) | Transcribed from EMBOSS 6.6.0 `emboss/data/Epk.dat`, read 1 January 2027 via the Debian source mirror. EMBOSS is distributed under the EMBOSS Licence: its applications under the GNU General Public Licence, its AJAX and NUCLEUS libraries under the LGPL. No EMBOSS file is vendored and no EMBOSS code is adapted — the bisection beside these values was written for this repository — so what is reproduced is nine pKa values, which the file itself labels "Original EMBOSS values". Attributed because the set is EMBOSS's to be known by, not because nine numbers are held to be its property. |
| ExPASy answers for the four UniProtKB proteins above: theoretical pI and monoisotopic mass from Compute pI/Mw, and instability index, stability call, aliphatic index, GRAVY and pI from ProtParam | `tests/science/reference_data.py` (`EXPASY_*`, `PROTPARAM_*`) | Computed by the SIB tools at https://web.expasy.org/compute_pi/ and https://web.expasy.org/protparam/ on 1 January 2027 from sequences this repository supplied, and transcribed as printed. No database record is reproduced and no file is vendored; what is here is twenty-four numbers and four words, with the methods that produced them, cited in `tests/science/test_protein_properties_ground_truth.py`. SIB's terms for tool output have not been verified in this project, which is why the attribution is given rather than assumed unnecessary. |

## Dependencies added by the input/host revision

- Requests (`>=2.31`): Apache License 2.0; used for explicit name-only taxonomy lookup.
- defusedxml (`>=0.7`): Python Software Foundation License; parses taxonomy XML defensively.
- The committed `uv.lock` records exact dependency versions for the prepared build.

## CloneOne for Mac (optional `desktop` and `macos-build` extras)

The Mac app (`cloneone-desktop`, `CloneOne.app`) adds these components. The web
deployment does not install them.

| Component | Constraint | Licence family / notice |
|---|---|---|
| PySide6 / Qt for Python (`PySide6`, `PySide6_Essentials`, `PySide6_Addons`, `shiboken6`) | `==6.11.3` | GNU LGPL v3 (Qt community edition); the app bundle is built in one-folder mode so the Qt libraries stay separate and replaceable |
| Qt WebEngine (inside PySide6 Addons) | as above | LGPL v3, with Chromium components under BSD-style and other open-source licences listed by Qt in its WebEngine third-party notices |
| PyInstaller | `==6.22.3` (build only) | GNU GPL v2 with the PyInstaller bootloader exception, which allows the bundled bootloader in applications under any licence |
| pytest-qt | `==4.5.0` (development only) | MIT |

The `CloneOne.app` built by `tools/build_macos_app.py` is ad-hoc signed and not
yet notarised by Apple. It bundles the runtime dependencies above **including
primer3-py and Primer3**, as the Windows app does. Primer3 was left out of the
Mac app for years, from the time CloneOne was not GPL-licensed and could not
carry Primer3's GPL v2 code; CloneOne has been GPL-3.0-or-later since, so that
reason ended, and the app was changed to carry it rather than ask the person to
install it. Primer design and oligo thermodynamics therefore work on a fresh
install, with no extras folder and no network.

What the bundle carries with it, because the GPL asks for it:

- the C and Cython source of libprimer3 and of the bindings, in
  `Contents/Resources/primer3/` (also reachable as
  `Contents/Frameworks/primer3/`, which symlinks to it);
- `Contents/Resources/licenses/GPL-2.0.txt`, the licence that source is under;
- `Contents/Resources/licenses/SOURCE.txt`, naming the exact commit this build
  came from, so CloneOne's own corresponding source can be found.

`.github/workflows/macos-app.yml` checks all of that on each build rather than
trusting this paragraph: that the app reports a working Primer3, that
`libprimer3.c` is inside it, and that each licence file is present. The check
matters because it could otherwise pass for the wrong reason —
`cloneone/extras.py` puts the person's own extras folder on the import path, so
on a machine where someone installed primer3-py themselves the app reports a
working Primer3 whether or not the bundle holds one, which is exactly what
happened while this change was being made.

`cloneone/extras.py` still exists, and still matters: it is the path for a
checkout missing primer3-py, and it keeps the person's own extras folder ahead
of the bundled copy, so a newer Primer3 they install wins over the one shipped.

Before the app is shared beyond the owner, obtain a qualified licence review
covering the remaining LGPL (Qt) obligations, and add a Developer ID signature
and Apple notarization.

## CloneOne for Windows

The Windows app (`CloneOne.exe`, built by `tools/build_windows_app.py` on
GitHub's Windows runners) carries the same runtime components as the Mac app,
**including primer3-py and Primer3**: CloneOne is GPL-3.0-or-later and Primer3
is GPL-2.0-or-later, so the two may be distributed together under GPL v3. The
GPL v2 text travels in `licenses\GPL-2.0.txt`, and the C and Cython source of
libprimer3 and its bindings travels inside the program in `_internal\primer3`.
Primer3 was developed at the Whitehead Institute and Howard Hughes Medical
Institute by Steve Rozen, Andreas Untergasser, Maido Remm, Triinu Koressaar,
Helen Skaletsky and others; primer3-py is by Ben Pruitt, Nick Conway and
contributors (https://github.com/libnano/primer3-py).

Each build also carries `licenses\SOURCE.txt`, which names the repository
commit it was built from, so the corresponding CloneOne source can be found.
Qt stays in separate, replaceable DLLs in `_internal\PySide6` (LGPL v3).

| Component | Constraint | Licence family / notice |
|---|---|---|
| Inno Setup | 6 (build only) | Inno Setup licence (free for any use); makes the installer and its uninstaller |

The Windows program is not code-signed, so Windows SmartScreen warns the first
time it is opened until a code-signing certificate is used.

## How the Primer3 licence position was established

Both claims above — that Primer3 is **GPL-2.0-or-later**, and that it may
therefore travel with GPL-3.0-or-later CloneOne in the Windows app — rest on the
grant Primer3 and its bindings carry in their own source, not on the `LICENSE`
file shipped in the wheel.

That file is worth a word of warning, because it looks like evidence and is not.
It is the plain text of GPL v2, and the sentence *"either version 2 of the
License, or (at your option) any later version"* appears in it only inside the
appendix headed **"How to Apply These Terms to Your New Programs"**, beside the
`{description}`, `{year}` and `{fullname}` placeholders a project is meant to
fill in. That appendix is in every copy of GPL v2 ever distributed, so it says
nothing about what Primer3 elected. CloneOne's own audit cited it as the
evidence once; the citation was wrong, and it is described here so the mistake
is not repeated by the next reader.

The election is in the source files. First read in **primer3-py 2.3.0**,
re-read in **primer3-py 2.4.0**, and read again in **primer3-py 2.4.1** when
that version appeared and CI resolved to it. All three carry the same grant, in
the same two places:

- `primer3/src/libprimer3/libprimer3.c`, upstream Primer3's own notice, under
  the Whitehead Institute and Steve Rozen, Andreas Untergasser and Helen
  Skaletsky copyright: *"The primer3 suite and libraries are free software; you
  can redistribute them and/or modify them under the terms of the GNU General
  Public License as published by the Free Software Foundation; either version 2
  of the License, or (at your option) any later version."*
- `primer3/__init__.py`, the bindings' own notice, under the Ben Pruitt and
  Nick Conway copyright, granting the same terms in the same words.

The counts changed between 2.3.0 and 2.4.0, which is why they are given per
version rather than as one figure. **2.4.1 changed nothing**: every figure below
is the same as 2.4.0's, and the files are the same files.

| Files carrying the grant | 2.3.0 | 2.4.0 | 2.4.1 |
| --- | --- | --- | --- |
| Total, text files in the installed package | 42 | 41 | 41 |
| Of those, the full GPL v2 text | 2 | 3 | 3 |
| Source files | 40 | 38 | 38 |
| …of which `.c` | 19 | 17 | 17 |
| …of which `.h` | 14 | 13 | 13 |

In 2.4.0 and 2.4.1 alike the remaining source files are three `.py`
(`__init__.py`, `argdefaults.py`, `bindings.py`), two `.pyx`, one `.pxd`, one
`.pxi` and the libprimer3 `Makefile`. Four compiled artefacts also contain the
sentence — the `oligotm`, `primer3_core` and `primer3_masker` executables, and
the `thermoanalysis` extension module — and are excluded from the counts,
because a string inside a binary is not a notice a reader can rely on. The third
GPL v2 text from 2.4.0 on is
`primer3_py-<version>.dist-info/licenses/LICENSE`, which packaging added; the two
inside `src/libprimer3/` are unchanged.

Two notes on how to reproduce these counts, because both have caught a reader
out before. A grant has to be looked for with comment markers stripped as well
as line breaks: `primer3/__init__.py` wraps the sentence so that a `#` falls
between *"or"* and *"(at your option)"*, and a plain newline-joining search
reports that file — the bindings' own notice — as carrying no grant at all.
`_unwrapped` in `tests/test_third_party_licences.py` is what does this
correctly. And the artefact count is read from the installed wheel: the
executables are the same three on every platform, while the extension module's
filename carries the interpreter and platform, so it is
`thermoanalysis.cpython-313-darwin.so` on macOS and
`thermoanalysis.cpython-313-x86_64-linux-gnu.so` on Linux.

**A correction.** This section previously said five compiled artefacts carried
the sentence, "four built executables and `thermoanalysis….so`". That was wrong.
Counted again for 2.4.1 against the cp313 wheels for both macOS arm64 and
manylinux x86_64, and then against 2.4.0's own wheels for the same two
platforms, the figure is four in every case: three executables, not four, plus
the extension module. The error was in the count, not in the package — no
version ever shipped a fourth executable here.

So both layers the apps distribute — the C library and the Python bindings — are
v2-or-later by their own authors' words in both versions, and the right to
redistribute under GPL v3 follows from the grant rather than from an
interpretation of it.

**The packaging metadata was wrong in 2.3.0 and is right from 2.4.0.** This
section previously warned that an automated scanner *will* disagree, because
2.3.0's wheel declared v2-only: `License: GPLv2`, with the trove classifier
`License :: OSI Approved :: GNU General Public License v2 (GPLv2)`. Scanners and
SBOM generators read metadata rather than source headers, so each reported
GPLv2-only and flagged a conflict against the GPL-3.0-or-later bundle.

Upstream has since corrected it. primer3-py 2.4.0 declares
`License: GPL-2.0-or-later` with the classifier
`License :: OSI Approved :: GNU General Public License v2 or later (GPLv2+)`,
which now agrees with the source, and 2.4.1 declares both unchanged. **On 2.4.0 and later that scanner hit should
not appear, and if one is reported it is a finding to look into rather than the
known false positive described above.** The warning is kept here, marked as
historical, because an SBOM generated from an older lockfile will still show it.

`tests/test_third_party_licences.py` holds this section to the installed
package: it reads the grant out of the source rather than trusting this text,
and fails if a later primer3-py drops it or if the version named here stops
matching the version installed.

## Nearest-neighbour thermodynamic tables (MIT)

`cloneone/services/nucleic_thermodynamics.py` carries the Turner
nearest-neighbour parameters for RNA (Xia et al. 1998; Mathews et al. 1999;
NNDB, Turner & Mathews 2010) and the SantaLucia & Hicks (2004) parameters
for DNA. The values are taken from **seqfold 0.7.18**, which encodes that
model and is published under the MIT licence: Copyright (c) 2019 Lattice
Automation. The full notice is in [licenses/MIT-seqfold.txt](licenses/MIT-seqfold.txt),
and the module repeats it in its own header. seqfold itself is not a
dependency and is not distributed with CloneOne; the folding code that uses
the tables is CloneOne's own.

The seqfold set is the stacking and loop parameters only. The measured lookup
table of unstable triloops and stable tetraloops and hexaloops was transcribed
separately from Mathews et al. (2004) Table 2 and Lu, Turner & Mathews (2006)
Table 2, and flush coaxial stacking is implemented in CloneOne's own folding
code. What the model still does not do, and what that costs, is recorded in
[docs/SCIENTIFIC_LIMITS.md](docs/SCIENTIFIC_LIMITS.md): coaxial stacking across
a single intervening mismatch, the measured 2x2 internal-loop table, the
logarithmic multibranch term, and pseudoknots, which the recurrences cannot
express.

Checked against a published folding, not against itself: yeast tRNA-Phe folds
into its cloverleaf, all 21 base pairs in the right place, at -23.4 kcal/mol
against the -22.3 mfold 3.0 publishes for the same molecule, with the acceptor
stem scored stack by stack exactly as mfold prints its own working. Both are
held by tests in `tests/test_rna_structure.py`.

## Offline interface translation

German and Chinese catalogues were built with OPUS-MT models and curated corrections. Model weights are not distributed. Upstream attribution, conversion revisions, licences and review scope are recorded in [UI translation provenance](docs/UI_TRANSLATION_PROVENANCE.md). The build-only CTranslate2 and SentencePiece packages are not production dependencies.
