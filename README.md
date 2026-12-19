# CloneOne 2.21.0

Input, host and interface revision (9 September 2026): see the
[installation and update notes](docs/INPUT_HOST_INTERFACE_UPDATE.md),
[scientific rationale](docs/EXPRESSION_SCIENTIFIC_RATIONALE.md) and
[pre-change audit](docs/PRE_IMPLEMENTATION_AUDIT.md). The recipient hierarchy,
shared sequence identity, protein evidence, navigation, themes, languages and
optional Git-backed comments extend the existing tools. Version and GOI donor
list remain unchanged.

Scientific/expression revision (8 September 2026): see
[update notes](docs/SCIENTIFIC_EXPRESSION_UPDATE.md) for the RNA repairs,
host-aware protein/CDS analysis, model-evidence formats and reference tests.
That revision shipped as package version 1.3.1; the current version is at the
top of this file.

CloneOne is a free, advertising-free molecular sequence design, expression,
cloning and verification research application. This release is prepared for a
public Streamlit Community Cloud beta: implemented tools are open without an
account, user inputs are handled in the current session, and Project Directory
is unavailable.

## Public beta behavior

- No login, user account, payment, subscription, billing or advertising.
- Basic Tools is separated into **Prokaryotic Analysis** and **Eukaryotic
  Analysis**. Shared protein, primer, mapping, plasmid-design and CRISPR engines
  remain available in both groups without duplicating scientific code.
- ORF Finder, Translate, standalone Protein Sequence Analysis, Complement and
  Reverse, Design Primers, Find Restriction Sites & Map, Illustrate
  Plasmid/Vector/Multiple CDS, Design and Generate Plasmid/Vector, CRISPR-Cas
  Guide RNA and PAM Site Finder, the three established eukaryotic tools and the
  RNA Expression Cloning workflow open directly.
- Cloning Strategy, Genome Integration and CRISPR-Cas System Guides provide one
  manual strategy selector and a source-linked educational guide. They do not
  rank methods, launch tools, transfer data or provide guide downloads.
- Tools that have not passed their scientific validation stage remain disabled.
- Project Directory, project-file selection and project saving are disabled.
- User sequences and calculated results are not intentionally written to disk,
  a database, shared cache or application log by the public interface.
- Tool reset, **Clear all session data**, workspace changes and return-to-showcase
  controls release the corresponding application session values.
- A disconnected Streamlit session expires after the configured short timeout.
  This is lifecycle cleanup, not a promise of cryptographic erasure from RAM.
- Expensive tools use bounded workload and concurrency gates. Busy or oversized
  work is rejected with a retry/reduce-input message instead of being queued
  without a bound.
- One anonymous session-start event and allowlisted tool outcome/size/duration
  buckets support operational monitoring without storing IP addresses or inputs.
- Optional direct-route view events are disabled by default. When explicitly
  enabled they contain only the route's allowlisted tool ID and application version.

Upload limits are enforced before parsing:

| Input category | Per-file limit |
|---|---:|
| Plasmid/vector | 1 MB |
| Gene of interest/insert | 1 MB |
| Genome | 25 MB |
| All uploaded files in one session | 30 MB total |

Compressed archives are not accepted. Do not upload identifiable human genetic,
patient, clinical, confidential or proprietary sequence data to the public beta.

## Active scientific tools

- RNA classification is no longer exposed as a standalone Basic Tool. ORF Finder
  and Translate retain lightweight RNA awareness so likely functional RNA is not
  presented as an ordinary CDS; those tools recommend **RNA Expression Cloning**
  when RNA-specific expression design is needed.
- RNA Expression Cloning resolves RNA versus DNA input orientation, distinguishes
  genomic plus/minus strand from an already supplied 5′→3′ RNA transcript, and
  preserves the functional RNA sequence by default.
- Eukaryotic CDS & Transcript Analysis for raw/annotated genomic DNA,
  CDS/cDNA, transcript/mRNA and annotated GenPept `.gp/.gpt` protein records.
  Imported exon/CDS models and bounded raw-sequence splice hypotheses remain
  explicitly separated. Exons are listed in biological order, intervening
  introns are reported, multi-exon models are joined, and a selected CDS is
  translated only after an explicit manual action. Imported protein processing
  and PTM annotations explain whether a feature changes mature-product
  boundaries, chemical state or covalent connectivity.
- Protein Targeting & Secretion Analysis for transparent N-X-S/T,
  hydrophobic-region, basic-cluster/NLS-like, ER-retention-like and PTS1-like
  screens. These are review candidates, not SignalP/DeepLoc-equivalent model
  predictions or experimental localization results.
- Eukaryotic Expression Cassette Validator with mammalian, HEK293, CHO,
  Sf9/Sf21, High Five, *Saccharomyces cerevisiae* and
  *Komagataella phaffii* (Pichia) profiles. Requirements change with transient,
  stable/integrating, episomal/shuttle or baculovirus-transfer intent, and only
  coordinate-assigned user annotations are treated as identified modules.
- Six-frame ORF Finder with alternative starts, partial candidates, selectable
  NCBI genetic codes, strand-aware coordinates and evidence-labelled context.
- Direct six-frame Translate with ambiguous-codon handling, complete M-to-stop
  visual highlighting, all-frame CSV and selected-frame protein FASTA exports.
- Standalone Protein Sequence Analysis using the validated service for molecular
  weight, theoretical pI, composition, extinction coefficients, half-life
  context, instability, aliphatic index and GRAVY.
- Deterministic IUPAC complement, reverse and reverse-complement operations.
- Primer3-backed detection, cloning, qPCR, optional **TaqMan strategy only**,
  Sanger and platform-aware long-read primer workflows with explicit coordinates,
  structure/repeat checks and local-only specificity analysis against the target
  plus an optional user-supplied background FASTA. Optional cloning restriction
  tails are pre-screened against the target and complete input sequence.
- Commercial REBASE-backed restriction-site mapping with explicit cutter/end
  filters, linear/circular maps, conserved in-silico digests, CSV tables and a
  600 dpi PNG map export.
- Annotation-preserving circular/linear plasmid mapping with editable feature
  presentation, compound-location safeguards, PNG maps and annotated GenBank
  exports.
- Host- and purpose-aware Design and Generate Plasmid/Vector with guided and manual modes,
  propagation/final-host separation, assembly-method-specific settings,
  user-supplied backbones and explicit user-supplied ordered components, T7/MCS
  safeguards, deterministic compatibility checks and annotated draft exports.
- CRISPR-Cas Guide RNA and PAM Site Finder with strict native rules for SpCas9,
  SaCas9, AsCas12a and LbCas12a; both-strand candidate coordinates; expected
  cut boundaries; explicit GC, homopolymer and sequence self-match warnings;
  and optional local strict-PAM mismatch/seed screening against a submitted
  background FASTA or annotated GenBank/EMBL file.
- CRISPR results do not invent a universal on-target activity score, do not
  search bulges or engineered/non-canonical PAM variants, and do not claim that
  sequence nominations establish editing activity, specificity or safety.
- Three versioned Scientific Guides cover 13 cloning strategies, 10
  organism-aware integration approaches and six Cas9/Cas12a/Cas13 system
  profiles. Only the already validated native SpCas9, SaCas9, AsCas12a and
  LbCas12a rules link to DNA-guide design; Cas13 content is educational only.
- The cloning workspace is separated into **CDS Expression Cloning** and
  **RNA Expression Cloning**. CDS Expression Cloning preserves the established
  GOI Optimization, GOI Cloning, Final Construct Validation, Suggested Cloning
  Primers and preview-only AI Review stages. RNA Expression Cloning remains a
  separate user-facing workflow: it prepares and finalizes the RNA-specific DNA
  cassette first, then reveals **Proceed to Cloning Strategy** inside the same
  RNA window. Promoter/MCS/generic terminator architecture is taken from the
  selected expression vector when compatible, while RNA-specific processing
  context stays with the insert only when needed. The RNA page internally reuses
  the same restriction, Gibson, Golden Gate and homology/recombination engines
  as CDS cloning without redirecting the user to the CDS interface. Sequenced
  Construct Validation remains under Post-application Tools.
- Home holds three things only: what CloneOne is, the tutorial, and the
  desktop downloads. Choose macOS, Windows or Linux to see that system's
  download and install steps; Linux is shown as coming soon. Below them is the
  shared trial code for the desktop app.
- Resources holds the tutorial, the scientific guides and 19 source-linked
  molecular-biology learning tracks.
- Suggested Cloning Primers reuses the validated Primer3 service and exports
  detailed primer, amplicon, construct, annotation, map and report artifacts.

CloneOne is an in-silico research tool, not a diagnostic, clinical or regulated
decision system. Results must be reviewed and experimentally validated.

## CloneOne for Mac

CloneOne for Mac keeps your work in a library on your Mac: projects and
folders on the left, the items in the selected folder in the middle with a
map, sequence, features and history viewer, and details, tags and notes on
the right. Every CloneOne tool opens
inside the window, starting with the item you selected, and the files a tool
makes are saved into the library with links to the items they came from.

**Where your work is saved.** The library is an ordinary folder,
`~/Documents/CloneOne Library` unless you choose another in CloneOne ›
Settings. Each project and folder in the sidebar is a real folder, and each
item is a normal GenBank, FASTA, SnapGene or AB1 file that other programs can
open. Deleted items go to the library's Trash folder until you empty it. A
hidden `.cloneone` folder holds the index of links, history, tags, stars and
notes, with a daily backup. Changes you make in Finder appear in CloneOne.

**Build and install (this Mac only).** From the repository folder:

```bash
.venv/bin/python -m pip install -e ".[desktop,macos-build]"
.venv/bin/python tools/build_macos_app.py --install
```

This builds `dist/CloneOne.app` (Apple silicon, ad-hoc signed) and copies it to
`~/Applications`; an older copy there is moved to the Trash first. To run the
app without building it: `.venv/bin/python -m cloneone.desktop`.

Every tool is a native screen inside the app, and it sends nothing off the Mac.
Sharing the app with other people needs a Developer ID signature and
notarization first (see `THIRD_PARTY_NOTICES.md`).

## CloneOne for Windows

The same desktop app runs on Windows 10 and 11 (64-bit). The library is
`Documents\CloneOne Library` in your user folder unless you choose another, and
settings live in `%APPDATA%\CloneOne`. Unlike the Mac app, the Windows app
includes Primer3, so primer design works straight after installing.

**Download.** Each run of the *Windows app* workflow (repository › Actions ›
Windows app) keeps a `CloneOne-windows` artifact holding:

- `CloneOne-<version>-windows-x64-setup.exe` — installer with a Start-menu
  entry, an uninstaller and `.cloneonekey` file association. It installs for
  your user without administrator rights.
- `CloneOne-<version>-windows-x64.zip` — portable copy: unzip and run
  `CloneOne.exe`.

The program is not code-signed yet, so the first time it is opened Windows
SmartScreen says "Windows protected your PC": choose **More info › Run anyway**.

**Build it yourself (on Windows).** Install Python 3.13 and
[Inno Setup 6](https://jrsoftware.org/isinfo.php), then from the repository:

```powershell
py -3.13 -m venv .venv
.venv\Scripts\python -m pip install -e ".[desktop]" "pyinstaller==6.22.3" primer3-py Pillow
.venv\Scripts\python tools\build_windows_app.py
```

The installer and the zip are written to `dist\windows`. To run the app without
building it: `.venv\Scripts\python -m cloneone.desktop`.

## Installing from source

These commands build and run CloneOne from this repository, which is public
under GPL-3.0-or-later. Anyone may follow them. Most people do not need to:
the built desktop apps are offered on the Home page (see "Downloads and the
trial code on Home" below). Deploying the hosted service is a separate matter,
and the deployment sections further down are written for whoever operates it.

Python 3.12 is recommended; Python 3.11–3.13 are supported.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
cloneone
```

Windows PowerShell activation:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
cloneone
```

Alternative launch and verification commands:

```bash
streamlit run app.py
cloneone --version
cloneone --doctor
cloneone --deployment-check
cloneone --web-manifest
cloneone --summarize-security-log downloaded-streamlit-log.txt
python -m pytest -q
```

## Streamlit Community Cloud deployment

1. Put this clean source in the deployment branch of the GitHub repository.
2. In Streamlit Community Cloud, create an app from that repository and branch.
3. Set the entrypoint to `app.py` and choose Python 3.12.
4. Do not add authentication secrets; this release uses none.
5. Add the non-secret deployment role, version, SHA and public URL settings
   documented in `docs/DEPLOYMENT_ARCHITECTURE.md`.
6. Deploy, then complete every item in
   [`docs/STREAMLIT_DEPLOYMENT_CHECKLIST.md`](docs/STREAMLIT_DEPLOYMENT_CHECKLIST.md).
7. Keep `cloneone.de` as the public landing/legal domain and link its launch
   button to the final `*.streamlit.app` URL.
8. Publish the sixteen canonical `/tools/<slug>` pages, root sitemap and robots file
   described in [`docs/WEB_DISCOVERABILITY.md`](docs/WEB_DISCOVERABILITY.md).

CloneOne registers direct Streamlit routes including `/orf-finder`,
`/dna-translation`, `/protein-analysis`, `/primer-design` and
`/codon-optimization`, plus `/eukaryotic-sequence-analysis`,
`/protein-targeting`, `/eukaryotic-cassette-validator`,
`/prokaryotic-rna-analysis`, `/eukaryotic-rna-analysis` and
`/rna-expression-cloning`. The cloneone.de
website owns the canonical nested paths, SEO metadata, structured data,
`robots.txt` and `sitemap.xml`. The release links to Streamlit directly and does
not use cross-origin iframe embedding.

Dependencies are declared in `pyproject.toml`; `requirements.txt` is retained
for Community Cloud compatibility. Streamlit is pinned to the verified release.

## Deployment configuration

`.streamlit/config.toml` enables XSRF protection, uses a headless server, hides
detailed public error output, restricts message/upload size and applies a short
disconnected-session lifetime. Streamlit Community Cloud may override some
platform-managed settings.

Optional public links can be supplied through environment variables:

```text
CLONEONE_WEB_URL
CLONEONE_SUPPORT_URL
CLONEONE_SUPPORT_EMAIL
CLONEONE_PUBLIC_SITE_BASE_URL
CLONEONE_PUBLIC_APP_BASE_URL
CLONEONE_PUBLIC_ANALYTICS_ENABLED
```

The built-in support email is `support@cloneone.de`.

### Downloads and the trial code on Home

The repository is public, so GitHub release assets download without a signed-in
account and may be linked directly. Workflow artifacts are not a substitute:
GitHub still requires an account to download those, so an installer that exists
only as an Actions artifact needs attaching to a release, or hosting elsewhere.
Give each download's link in Streamlit secrets (top-level keys reach the app as
environment variables):

```toml
CLONEONE_DOWNLOAD_MAC_APPLE_URL = "https://…/CloneOne-2.21.0-macos-arm64.zip"
CLONEONE_DOWNLOAD_WINDOWS_URL = "https://…/CloneOne-2.21.0-windows-x64-setup.exe"
CLONEONE_DOWNLOAD_WINDOWS_ZIP_URL = "https://…/CloneOne-2.21.0-windows-x64.zip"
CLONEONE_TRIAL_CODE = "XXXX-XXXX-XXXX-XXXX"
```

Publish `SHA256SUMS.txt` alongside the installers. The Windows build writes it
into `dist/windows/` and the workflow keeps it with the artifact and prints the
same digests into the run summary; the Mac zip is made by hand, so record its
digest with `python tools/checksums.py write dist/SHA256SUMS.txt <zip>`. Neither
program is code-signed, so this is the only check a person has, and
`SECURITY.md` tells them how to use it and what it does not prove.

A download without a link, or with a link that is not http(s), shows as not
available yet. The portable Windows copy is offered only when its link is set.
Zip the Mac app with `ditto -c -k --keepParent dist/CloneOne.app
CloneOne-<version>-macos-arm64.zip`, which keeps its signature intact.

The trial code is the one everyone types into the desktop app. Make it with
`tools/trial_keys.py code` (see that file), commit the updated
`cloneone/data/trial_codes.json`, rebuild the apps so they carry it, and put the
same code in `CLONEONE_TRIAL_CODE`. Home shows it only while the apps would
accept it: it must be in `trial_codes.json`, verify against the public key, and
its activate-by day must not have passed. After that day Home asks people to
email for a code instead, so give a public code a longer `--activate-days` than
the 30-day default.

## Public email contacts

- General enquiries: `contact@cloneone.de`
- Technical support and responsible security disclosure: `support@cloneone.de`
- Privacy requests: `privacy@cloneone.de`
- Operator administration: `admin@cloneone.de`

The role-specific aliases may forward to the operator-controlled mailbox, but
their published responsibilities remain distinct. Forwarding rules and mailbox
access belong in the email provider, never in source code or Streamlit secrets.

## Moderated comments and admin portal

The public Support page can accept anonymous, moderation-pending comments only when
`CLONEONE_COMMENTS_ENABLED=true`, `CLONEONE_COMMENTS_URL` and
`CLONEONE_COMMENTS_ANON_KEY` are configured. Supabase hosts are accepted by
default; a reviewed alternative requires `CLONEONE_COMMENTS_ALLOWED_HOST`. Apply
`deployment/supabase_comments.sql` in the comments database first. Deploy
`admin_app.py` as a separate private Streamlit application (for example
`admin.cloneone.de`), not as a page within the public app. Its deployment needs
`CLONEONE_ADMIN_EMAIL`, a PBKDF2 password hash in `CLONEONE_ADMIN_PASSWORD_HASH`,
`CLONEONE_ADMIN_TOTP_SECRET`. Add `CLONEONE_COMMENTS_SERVICE_ROLE_KEY` only
when the admin app will moderate comments. Never place the service-role key or
any administrator secret in the public deployment or Git repository.
The private deployment may set `CLONEONE_ADMIN_EMAIL=admin@cloneone.de`; the
published mailbox constant does not automatically grant administrator access.

Runtime and incident guidance is in `SECURITY.md`,
`docs/DEPLOYMENT_ARCHITECTURE.md`, `docs/OPERATIONS_RUNBOOK.md` and
`docs/INCIDENT_RESPONSE.md`. Web routing and canonical publication guidance is
in `docs/WEB_DISCOVERABILITY.md`. The application
records content-free event/outcome/size/duration buckets, never sequence content,
filenames, names, emails, comments or IP addresses in its own security events.

## Legal launch blocker

The operator is **Hizbullah Khan**. The legally serviceable operator address is
confirmed and published: it is in `cloneone/legal.py`, shown in the app's legal
notice, and recorded in `PRIVACY.md` and `TERMS.md`. A test holds those three
to each other, so the address cannot be changed in one place only.

Two requirements remain before the app is made public:

- **Final approval of the privacy information and terms.** Both documents still
  describe themselves as pre-launch drafts awaiting it, and the application
  presents them as settled. Nothing in the repository enforces this; it is the
  operator's to obtain and then to record in both files.
- **Independent qualified review of the source-linked CRISPR rule catalog and
  the Scientific Guides.** Both carry
  `pending independent scientific review` in their catalogue manifests, in
  their exports and in the interface, and `VALIDATION_STATUS.md` marks
  `crispr_guide_finder` `review-required` for this reason. The disclosure is
  machine-readable and tested; the review itself has not happened.
  [docs/SCIENTIFIC_REVIEW_PACKET.md](docs/SCIENTIFIC_REVIEW_PACKET.md) is what
  a reviewer is sent: every claim to check, the sources each rests on, and the
  questions to answer. A test holds it to the catalogues it describes.

## Contributing

Bug reports, tool requests and pull requests are welcome. `CONTRIBUTING.md`
covers how to propose a change, how to run the tests
(`pip install -e ".[dev,desktop]"`, then `python -m pytest -q`) and what a
change should come with; `DEVELOPMENT.md` covers setting the project up.
Contributions are licensed under GPL-3.0-or-later, the same as CloneOne.

Participation is governed by `CODE_OF_CONDUCT.md`. Security and privacy
problems go to **support@cloneone.de** as `SECURITY.md` describes, never into a
public issue. Please keep real patient, clinical and confidential sequence data
out of issues and pull requests, and use synthetic sequences instead.

If you use CloneOne in work you publish, `CITATION.cff` has the citation.

## Repository and licensing

Do not commit virtual environments, generated reports, user datasets, secrets or
deployment caches. See `PRIVACY.md`, `TERMS.md`, `SECURITY.md`, `DEVELOPMENT.md`,
`CONTRIBUTING.md` and `CHANGELOG.md`.

CloneOne is open source under the GNU General Public License, version 3 or (at
your option) any later version (`GPL-3.0-or-later`). Copyright © 2026 Sayed
Abdullah. See `LICENSE` for the full text and `COPYRIGHT.md` for the notice.
Third-party components keep their own licences; see `THIRD_PARTY_NOTICES.md`,
`TRADEMARKS.md` and `ASSET_PROVENANCE.md`. The CloneOne name and logo are not
licensed for use as the mark of another product.

CloneOne 2.21.0 contains no bundled vector or biological-part sequence database.
Design and Generate Plasmid/Vector accepts only user-supplied sequences, and users are responsible
for authorization, provenance, licensing and experimental suitability.
