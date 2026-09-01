# CloneOne 2.18.0

CloneOne is a free, advertising-free molecular sequence design, expression,
cloning and verification research application. This release is prepared for a
public Streamlit Community Cloud beta: implemented tools are open without an
account, user inputs are handled in the current session, and Project Directory
is unavailable.

## Public beta behavior

- No login, user account, payment, subscription, billing or advertising.
- ORF Finder, Translate, standalone Protein Analysis, Complement and Reverse, Design Primers, Find
  Restriction Sites & Map, Plasmid Mapper, Design Plasmid, Vectors & Biological Parts Database,
  CRISPR-Cas Guide RNA and PAM Site Finder, and the established Cloning Tools
  open directly.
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

- Six-frame ORF Finder with alternative starts, partial candidates, selectable
  NCBI genetic codes, strand-aware coordinates and evidence-labelled context.
- Frame-aware Translate with ambiguous-codon handling and method-labelled
  protein properties.
- Standalone Protein Analysis using the same validated service for molecular
  weight, theoretical pI, composition, extinction coefficients, half-life
  context, instability, aliphatic index and GRAVY.
- Deterministic IUPAC complement, reverse and reverse-complement operations.
- Primer3-backed detection, cloning, qPCR, optional **TaqMan strategy only**,
  Sanger and platform-aware long-read primer workflows with explicit coordinates,
  structure/repeat checks and local-only specificity analysis against the target
  plus an optional user-supplied background FASTA.
- Commercial REBASE-backed restriction-site mapping with explicit cutter/end
  filters, linear/circular maps, conserved in-silico digests and CSV/FASTA/JSON/SVG
  exports.
- Annotation-preserving circular/linear plasmid mapping with editable feature
  presentation, compound-location safeguards, SVG, 300/600 dpi PNG, annotated
  GenBank and feature-table exports.
- An offline, versioned Vectors & Biological Parts Database with search, host/category
  filters, source accessions, evidence state, limitations and explicit
  redistributable-versus-reference-only sequence controls.
- Host- and purpose-aware Design Plasmid with guided and manual modes,
  propagation/final-host separation, assembly-method-specific settings,
  checksum-verified reference backbones, explicit ordered components, T7/MCS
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
- A connected Cloning Workflow comprising GOI Optimization, GOI Cloning,
  Final Construct Validation, Suggested Cloning Primers and preview-only AI
  Review, followed by Sequenced Construct Validation under Post-application
  Tools.
- A one-page Home overview with informational Explore pages for tools,
  resources, databases, guides, learning and About CloneOne, plus 19
  source-linked molecular-biology learning tracks. Explore pages do not launch tools.
- Resources contains the public tutorial only; it does not expose CloneOne
  application downloads or installation instructions.
- Suggested Cloning Primers reuses the validated Primer3 service and exports
  detailed primer, amplicon, construct, annotation, map and report artifacts.

CloneOne is an in-silico research tool, not a diagnostic, clinical or regulated
decision system. Results must be reviewed and experimentally validated.

## Local installation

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
8. Publish the ten canonical `/tools/<slug>` pages, root sitemap and robots file
   described in [`docs/WEB_DISCOVERABILITY.md`](docs/WEB_DISCOVERABILITY.md).

CloneOne registers direct Streamlit routes including `/orf-finder`,
`/dna-translation`, `/protein-analysis`, `/primer-design` and
`/codon-optimization`. The cloneone.de website owns the canonical nested paths,
SEO metadata, structured data, `robots.txt` and `sitemap.xml`. The initial
release links to Streamlit directly and does not use cross-origin iframe embedding.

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
CLONEONE_DOWNLOAD_WINDOWS_URL
CLONEONE_DOWNLOAD_MAC_APPLE_URL
CLONEONE_DOWNLOAD_MAC_INTEL_URL
CLONEONE_DOWNLOAD_LINUX_URL
CLONEONE_SOURCE_URL
CLONEONE_SUPPORT_URL
CLONEONE_SUPPORT_EMAIL
CLONEONE_PUBLIC_SITE_BASE_URL
CLONEONE_PUBLIC_APP_BASE_URL
CLONEONE_PUBLIC_ANALYTICS_ENABLED
```

Only HTTP and HTTPS download links are enabled. The built-in support email is
`support@cloneone.de`.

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

The intended operator is **Hira Ahmad**, but the legally serviceable operator
address is intentionally blank in `cloneone/legal.py`. Confirm that address and
obtain final Privacy/Terms approval before making the app public. Independent
qualified review of the biological-parts catalog, source-linked CRISPR rule
catalog and Stage 9 Scientific Guides is also required. Do not replace the
blank value with an unverified home address.

## Repository and licensing

Do not commit virtual environments, generated reports, user datasets, secrets or
deployment caches. See `PRIVACY.md`, `TERMS.md`, `SECURITY.md`, `DEVELOPMENT.md`
and `CHANGELOG.md`.

No project-level software license has yet been declared. Choose a license and
review dependency redistribution obligations before distributing source or
binary packages beyond the intended private-repository deployment workflow.

The bundled pBR322 (`J01749.1`) and pUC19 (`L09137.2`) sequences are exact,
checksum-verified NCBI Nucleotide records. Catalog records without approved
redistribution status remain citation-only and cannot be copied into designs.
