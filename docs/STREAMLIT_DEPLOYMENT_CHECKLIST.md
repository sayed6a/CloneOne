# CloneOne Streamlit Community Cloud deployment checklist

This repository checklist incorporates the recommendations captured from
`CloneOne_Streamlit_Community_Cloud_Deployment_Checklist(1).txt` and the
public-beta, intellectual-property and direct-route requirements written for the
first public beta.

It applies to whichever release is being deployed, and so it holds no version
number of its own. An operator reads the version from the package. A version
written down here reads as current long after it has stopped being true, which
is what happened: this file went on naming the first public beta while the
package moved on, and an operator following it would have rejected a valid
release.

## 1. Must be completed before making the app public

- [ ] Confirm the legally serviceable operator address for Hizbullah Khan.
- [ ] Confirm whether the home/apartment address may be used under the tenancy,
      local residence rules and applicable German legal requirements.
- [ ] Confirm the primary `admin@cloneone.de` mailbox uses strong authentication,
      has restricted operator access and is monitored.
- [ ] Send test messages from an external provider to `contact@cloneone.de`,
      `privacy@cloneone.de` and `support@cloneone.de`; confirm that each forwards
      exactly once to the intended mailbox without a loop or delivery failure.
- [ ] Confirm replies use an appropriate published address and that spam/quarantine
      handling will not silently hide legal, privacy or security messages.
- [ ] Obtain final Privacy, Terms, Impressum and scientific-disclaimer approval.
- [ ] Obtain independent qualified scientific review of every enabled CRISPR
      effector rule, PAM orientation, guide length, seed definition, cleavage
      boundary, limitation and source citation in catalog `2026.08.29-r1`.
- [ ] Obtain independent qualified scientific review of all Stage 9 guide
      articles, factual fields, limitations, tool hand-offs and source links in
      guide catalog `2026.08.29-r1`.
- [ ] Confirm `LICENSE`, `COPYRIGHT.md`, `THIRD_PARTY_NOTICES.md`,
      `TRADEMARKS.md` and `ASSET_PROVENANCE.md` have qualified legal approval.
- [ ] Confirm every published source and binary carries GPL-3.0-or-later, its
      licence notices and the corresponding source the licence requires. The
      repository is public and the desktop apps are offered from Home, so this
      is a release duty rather than a question of whether to distribute.
- [ ] Confirm no signing key, secret or credential is committed. Only the trial
      public key and the generated codes belong in the repository.
- [ ] Confirm the qualified licence review of the remaining LGPL (Qt)
      obligations in `THIRD_PARTY_NOTICES.md` is either done or recorded as
      outstanding, with the risk accepted in writing.
- [ ] Confirm Sayed Abdullah's ownership position and the written operational
      authorization for Hizbullah Khan, including any employment or institutional rights.
- [ ] Replace `STREAMLIT_HOST` in `cloneone/legal.py` if the final subdomain is
      not `cloneone.streamlit.app`.

Do not publish while any item above is unresolved.

## 2. Repository readiness

- [ ] Root entrypoint is `app.py`.
- [ ] `cloneone.__version__`, `pyproject.toml` and `CITATION.cff` all report
      the same version, and it is the release being deployed.
- [ ] `requirements.txt` and `pyproject.toml` agree on runtime dependencies.
- [ ] Streamlit is pinned to the verified release.
- [ ] No `.streamlit/secrets.toml`, passwords, API keys or identity-provider
      credentials are committed.
- [ ] No virtual environment, cache, build product, generated report, uploaded
      data or local project directory is committed.
- [ ] No `parts_catalog.py`, `reference_vectors.py`,
      `biological_parts_database.py`, example FASTA or bundled biological sequence record is shipped.
- [ ] CI and local tests pass from a clean checkout.
- [ ] CodeQL, dependency audit and static security checks pass.
- [ ] `cloneone --doctor` reports `READY TO RUN`.
- [ ] `cloneone --deployment-check` reports `RESULT: READY` for the intended role.

## 3. Public-data safeguards

- [ ] No login/account, payment, billing, subscription or advertising code is
      reachable in the public application.
- [ ] Project Directory is disabled in Basic Tools and the Cloning Workflow.
- [ ] Project-file selectors and server-side result-saving controls are absent.
- [ ] Every upload uses the shared size-validating wrapper.
- [ ] Plasmid/vector is limited to 1 MB per file.
- [ ] GOI/insert is limited to 1 MB per file.
- [ ] Genome is limited to 25 MB per file.
- [ ] Total uploads are limited to 30 MB per session.
- [ ] Compressed archives are rejected.
- [ ] Reset clears the active tool's inputs, files and results.
- [ ] **Clear all session data** clears user-derived state.
- [ ] Returning to the showcase clears user-derived state.
- [ ] A disconnected session expires after 60 seconds.
- [ ] User sequence contents are absent from logs and shared caches.
- [ ] Workload/concurrency gates reject oversized or excess parallel calculations.
- [ ] Privacy/Terms clearly prohibit identifiable human, patient, clinical,
      confidential and proprietary input data.

## 4. Streamlit Community Cloud setup

- [ ] Push the reviewed release commit to the intended GitHub deployment branch.
- [ ] Create a Community Cloud app from the correct repository and branch.
- [ ] Set entrypoint to `app.py`.
- [ ] Select Python 3.12. **Do this at creation.** Community Cloud reads
      neither `runtime.txt` nor `requires-python` in `pyproject.toml`, the
      platform default has moved past the supported range, and the Python
      version cannot be changed after the app is deployed -- getting it wrong
      means deleting the app and creating it again. `--deployment-check`
      reports the running interpreter, so confirm it once the app is up.
- [ ] Set `CLONEONE_DEPLOYMENT_ROLE=public`, `CLONEONE_EXPECTED_VERSION` to the
      release being deployed, the deployed Git SHA and final public URL.
- [ ] The public app has no authentication secrets. If comments are enabled,
      set only `CLONEONE_COMMENTS_ENABLED=true`, `CLONEONE_COMMENTS_URL` and
      `CLONEONE_COMMENTS_ANON_KEY` there.
      Deploy `admin_app.py` separately and keep its MFA and service-role secrets
      exclusively in that private deployment.
- [ ] Choose the final `*.streamlit.app` subdomain.
- [ ] Confirm install logs complete without undeclared OS packages.
- [ ] Confirm the showcase renders before opening tools.
- [ ] Confirm Home Explore pages are informational and contain no tool-launch
      or workflow-start actions.
- [ ] Confirm Home ▸ Download CloneOne offers only platforms that have a
      build: set `CLONEONE_DOWNLOAD_MAC_APPLE_URL`, `CLONEONE_DOWNLOAD_WINDOWS_URL`
      and `CLONEONE_DOWNLOAD_WINDOWS_ZIP_URL` to the published release links. A
      platform whose variable is unset shows as unavailable, and Linux says
      coming soon for as long as there is no Linux build.
- [ ] Confirm the macOS steps say the app is not notarised yet and tell the
      reader to choose **Open Anyway**, for as long as that is true.
- [ ] Confirm `CLONEONE_TRIAL_CODE` holds a code the desktop app accepts and
      that its activation date has not passed, so that Home shows it rather
      than hiding it.
- [ ] Confirm Resources displays the tutorial and the scientific guides, and
      that the download and installation section is on Home only.
- [ ] Confirm both Basic Tools biological groups and the Cloning Workflow open without login.
- [ ] Confirm every route in `docs/WEB_DISCOVERABILITY.md` opens its intended
      tool in a fresh browser session without requiring Home navigation.
- [ ] Confirm `/protein-analysis` uses the same calculation service as Translate.
- [ ] Confirm `/codon-optimization` uses the same GOI Optimization workflow and
      output as the Cloning Workflow entry.
- [ ] Keep iframe embedding, `xsrfCookieSameSite` relaxation and custom
      `corsAllowedOrigins` disabled for the first direct-route release.
- [ ] Generate `cloneone --web-manifest` using the final HTTPS site and app bases.
- [ ] Publish and validate the cloneone.de canonical pages, root `robots.txt`,
      `sitemap.xml`, Open Graph metadata and SoftwareApplication structured data.
- [ ] Set the GitHub repository variable `CLONEONE_PUBLIC_APP_URL`, manually run
      `deployment-health`, then confirm the scheduled run succeeds.
- [ ] Enable GitHub Actions failure notifications for the responsible operator.
- [ ] Confirm the tag-triggered release-verification workflow runs tests and
      diagnostics but produces no public source or binary archive.

## 5. Functional deployment smoke test

- [ ] ORF Finder opens and completes a synthetic six-frame fixture.
- [ ] Translate opens directly and through ORF Finder hand-off.
- [ ] Basic Tools opens in Prokaryotic Analysis by default, switches to
      Eukaryotic Analysis without duplicate tools and preserves the selected
      biological group when session data are cleared.
- [ ] Eukaryotic CDS & Transcript Analysis keeps imported annotations separate
      from motif candidates, does not translate unannotated genomic DNA and
      creates protein FASTA only after an explicit translation action.
- [ ] Protein Targeting & Secretion Analysis labels every motif/region result as
      a transparent screen rather than model or experimental evidence.
- [ ] Eukaryotic Expression Cassette Validator distinguishes transient,
      integrating, episomal/shuttle and baculovirus-transfer requirements and
      treats a classical MCS as optional.
- [ ] Complement and Reverse handles ambiguous IUPAC DNA.
- [ ] Design Primers completes detection and cloning designs and reports
      Primer3-backed Tm, GC, hairpin, homodimer and heterodimer values.
- [ ] qPCR defaults to a 100–150 bp amplicon range and **TaqMan strategy only**
      places an internal labelled probe inside the selected amplicon.
- [ ] Sanger and long-read primer workflows report coverage/context limitations
      and do not guess current platform adapter or index sequences.
- [ ] Target-only specificity uses the required no-alternative-site wording; a
      genome/background claim appears only after a FASTA is explicitly uploaded.
- [ ] Local specificity reports both strands, coordinates, identity, mismatches,
      3′ mismatches and plausible facing primer-pair products.
- [ ] The single primer-table CSV contains expected synthetic results, binding
      coordinates and method notes.
- [ ] Find Restriction Sites & Map shows Popular set and Choose enzymes together,
      uses one registry and finds expected unique/multiple/non-cutters on synthetic
      linear and circular fixtures and confirms fragment-length conservation.
- [ ] Illustrate Plasmid/Vector/Multiple CDS preserves compound/reverse/circular-origin
      features through an annotated GenBank round trip and exports only PNG and
      annotated GenBank.
- [ ] Design and Generate Plasmid/Vector states that it contains no bundled backbones or biological
      parts and accepts only user-supplied sequences.
- [ ] Guided and Manual Design and Generate Plasmid/Vector modes expose purpose, propagation host,
      final host, topology and assembly-method-specific settings.
- [ ] Design and Generate Plasmid/Vector assembles an exact synthetic fixture at the selected
      0-based boundary and preserves annotated GenBank coordinates on round trip.
- [ ] An unconfirmed T7-polymerase context, non-unique intended MCS site or
      incompatible in-frame MCS blocks the design with an explicit finding.
- [ ] Host/vector incompatibilities and missing essential components block
      Design and Generate Plasmid/Vector hand-offs; rule-based findings are not labelled as AI.
- [ ] Design and Generate Plasmid/Vector draft exports and all four hand-offs work without server-side
      saving; AI Review remains preview-only and performs no external call.
- [ ] Audit JSON identifies the component source policy as `user-supplied-only`
      and warns that rights, provenance and experimental suitability are not verified.
- [ ] CRISPR Finder matches the expected guide, PAM orientation, strand,
      coordinates and cut boundary on independently reviewed forward/reverse
      SpCas9, SaCas9, AsCas12a and LbCas12a synthetic fixtures.
- [ ] CRISPR Finder reports no universal on-target score, and labels GC,
      homopolymer and sequence self-match findings as warnings rather than
      experimental evidence or thermodynamic RNA structure predictions.
- [ ] CRISPR off-target screening excludes the exact target locus, respects
      strict PAM and selected total/seed mismatch limits, reports annotation
      context only when supplied, and labels unannotated context unavailable.
- [ ] CRISPR off-target output states that bulges, non-canonical PAMs, chromatin,
      cellular context and experimental specificity are not assessed.
- [ ] CRISPR guide and optional off-target CSV exports contain the expected
      synthetic candidates; Project Directory saving remains absent.
- [ ] All three Scientific Guides open without login, storage or project-saving
      controls and show the catalog release plus pending-review status.
- [ ] Each Scientific Guide has exactly one strategy selector and displays the
      selected guide immediately below it with citations and CloneOne support status.
- [ ] Scientific Guides expose no search, comparison, ranking, download, save,
      AI hand-off or tool-launch action.
- [ ] Genome Integration articles show suitable organisms, selection or
      counterselection, homology requirements, failure points and validation.
- [ ] CRISPR System articles distinguish DNA-targeting Cas9/Cas12a from
      RNA-targeting Cas13 and describe supported calculations in text only.
- [ ] Existing GOI optimization and cloning workbench open without exceptions.
- [ ] Any still-disabled tools cannot be activated.
- [ ] Project Directory cannot be activated.
- [ ] A 1 MB plasmid/vector file is accepted; 1 MB + 1 byte is rejected.
- [ ] A 1 MB GOI/insert file is accepted; 1 MB + 1 byte is rejected.
- [ ] A 25 MB genome is accepted; 25 MB + 1 byte is rejected.
- [ ] A selection taking total uploads over 30 MB is rejected.
- [ ] Analysis/property exports are CSV unless a tool-specific report format was
      explicitly retained; sequence downloads appear only when a tool generates
      or transforms DNA/protein sequence.
- [ ] Reset and Clear all session data remove prior synthetic inputs/results.
- [ ] Reconnect after the disconnected-session expiry does not restore prior
      application session values.

## 6. Public website and domain

- [ ] `cloneone.de` uses HTTPS.
- [ ] The domain shows an Impressum, Privacy, Terms and the role-specific
      `contact@`, `support@`, `privacy@` and `admin@` contacts.
- [ ] The domain launch button links to the final `*.streamlit.app` URL.
- [ ] Any WAF/CDN claim clearly states that protection applies only to requests
      passing through that domain and not direct `streamlit.app` access.
- [ ] The domain does not claim that Community Cloud is hosted in Germany.
- [ ] Public wording says free and ad-free; it does not advertise pricing,
      accounts, premium plans or storage.

## 7. Post-deployment operations

- [ ] Record the deployed commit SHA, tag, deployment date and Streamlit URL.
- [ ] Monitor Community Cloud logs for exceptions without logging sequences.
- [ ] Verify Streamlit analytics access is limited to intended workspace members.
- [ ] Test `cloneone --summarize-security-log` using a synthetic/downloaded log
      and confirm its output contains no user content or network identifiers.
- [ ] Re-run smoke tests after dependency or Streamlit upgrades.
- [ ] Review Privacy/Terms before adding analytics, accounts, persistence,
      external AI execution or any commercial feature.
- [ ] Maintain a rollback tag/commit and test rollback before announcing launch.
- [ ] Run one clean-tag recovery drill using `docs/INCIDENT_RESPONSE.md`.
- [ ] Define comment retention, RPO and RTO; if comments matter operationally,
      use a backup option that can actually be restored and perform a restore test.
