# CloneOne Courses and Guides — comprehensive implementation prompt

**Status:** implementation brief derived from the review draft; not a deployment authorization. Read the [design specification](../superpowers/specs/2026-10-10-courses-and-guides-design.md), [implementation plan](../superpowers/plans/2026-10-10-courses-and-guides.md), and [course materials](COURSE_MATERIALS_DRAFT.md) first.

## Objective

Implement a Streamlit **Courses and Guides** main tab in CloneOne. It contains plain-language tool guides, the complete cloning workflow guide, the existing scientific strategy catalogs, an introductory tutorial, two assessed online courses, and an opt-in certificate participant listing. Preserve the existing scientific engines and the Home-first navigation.

Build in the current repository and retain existing local changes. Do not switch frameworks, rewrite scientific engines, publish a deployment, or push branches as part of implementation. Do not claim a screenshot is from a working tool unless captured from the current app.

## Navigation and content

- Main navigation order: **Home, Tools, Courses and Guides, Resources, Support**. Home remains the first/default page.
- Move educational course and guide entry points out of Home and Resources into Courses and Guides. Keep the Home overview/About and non-educational Resources, legal and support content. Remove duplicate entry points and obsolete session keys safely; old saved values for removed educational pages should recover to Home or Courses and Guides without an exception.
- Within Courses and Guides provide **Guides**, **Courses**, and **Participants** views. Participants is a public listing of opted-in certificate IDs and country only; display course title if needed to distinguish courses. Paginate results.
- Guides include all current registered Basic Tools, every Cloning Workflow stage, the introductory tutorial, and every article from all three immutable scientific-guide collections. Generate coverage from registries/catalog IDs, not a hand-maintained shorter list.
- Every guide uses the authoring structure in `COURSE_MATERIALS_DRAFT.md`: what it does, when to use it, what input is needed, numbered steps with current control labels, expected output, how to read it, common mistakes, what it cannot establish, screenshots, and references. No educational page silently starts a workflow or submits external AI requests.
- Preserve English and existing Deutsch/简体中文 behavior. New untranslated content follows the current fallback behavior and must not break switching languages.

## The two certificate courses

Implement exactly these certificate courses; retain existing 19 learning tracks as supporting reference material, not extra certificate courses:

1. **Molecular Cloning** — sequence inspection and analysis, prokaryotic CDS, eukaryotic exons/introns/transcript/CDS, CDS versus RNA expression, method selection, all 13 current cloning strategy branches, primer/junction review, finished construct review, controlled-error interpretation, sequenced construct validation, and evidence-aware reporting. Include genome-integration and CRISPR strategy reading where defined in the material pack. Every strategy is covered. Only execute strategies that the current UI and backend actually support; for unsupported branches provide a cited educational comparison worksheet, never a fake tool run.
2. **Protein Expression Analysis** — identify coding versus noncoding targets, inspect translation and protein-analysis results, compare prokaryotic/eukaryotic expression contexts, evaluate CDS optimization, targeting/secretion evidence, cassette controls, precursor maturation, and limits of in-silico evidence.

### Shared pinned examples

Learners work through examples individually, in order, and then compare them where a lesson calls for comparison:

- **Taq DNA polymerase** from *Thermus aquaticus*: bacterial gene/CDS, translation, protein analysis and expression/cloning planning. Verify the exact strain, accession.version, complete coding region, and corresponding full-length polymerase record before publishing. Do not substitute another species' polymerase or a truncated commercial enzyme.
- **Human INS (insulin)**: matched annotated genomic locus, selected transcript, extracted CDS, and precursor-protein reference. Teach exon/intron structure, UTR versus CDS, strand/coordinates, RNA processing versus post-translational protein maturation, and the limits of host inference. Never represent a CDS translation alone as mature active insulin.
- **16S rRNA**: an annotated noncoding RNA-gene example. Teach DNA record versus RNA representation, orientation, annotation, RNA workflow, and why an incidental ORF does not make it a protein target. In Protein Expression Analysis it is a noncoding comparison only.

Create a version-controlled input manifest with organism/strain, accession.version, source URL, retrieval date, molecule type/completeness/topology, feature locations and strand, extraction method, reference protein where relevant, and SHA-256 for raw and normalized inputs. Confirm source records and cross-record identity before generating answer fixtures. If the preferred 16S record is incomplete, disclose that limitation or select a complete annotated reference and record the reason. Do not invent reference records, annotations or sequences.

## Lesson and assessment contract

Every assessed part must follow this order within its course workspace: **plain-language introduction with literature citations → supplied example and task → embedded live tool with exact current controls → observed-result review → exactly three questions → answer feedback and retry**. Each of the 31 draft parts (10 common Molecular Cloning parts, 13 strategy branches and 8 Protein Expression Analysis parts) has exactly three questions, for 93 question briefs total. Final question IDs, answer keys, fixtures and rubrics are versioned.

Recommended defaults for implementation: require 3/3 correct in each required part; permit unlimited learning retries with explanations; require task evidence before assessment unlock; do not average away a failed part. Use deterministic structured grading against pinned reference data and accepted tool settings. Free text needs a documented rubric and manual review; never let an LLM decide certificate eligibility. A client-submitted `passed=true`, score, timestamp or certificate ID is never trusted. Reject evidence from stale results, changed inputs or unknown settings. Tell learners the assessments are open-resource and do not verify identity or wet-lab skill.

Every tool-derived expected answer must come from a real run against the pinned input and exact supported settings. Record app revision, input hash, setting fingerprint, output fixture hash, and verification date. Include both success and bounded-failure examples when useful. Sample outputs shown before an assessment are teaching references, not evidence of participant completion.

## Integrated practical tools — mandatory learner flow

All required practical tools run directly inside the course lesson, alongside its instructions, selected example, results and assessment. Do not require a jump to Tools, a new browser tab, an iframe of the full app, or copying results back. The main Tools section and course practice must invoke the same registered renderers and scientific services, with equivalent supported controls, warnings, outputs and exports.

Implement a shared tool host, using cloneone/public_tools.py's allowlisted handler resolver where applicable. Split scientific-tool dispatch from the sidebar/navigation in cloneone/ui/basic_tools.py. Extract/adapt existing workbench stages for inline course execution: GOI Optimization, GOI Cloning, Final Construct Validation, Suggested Cloning Primers and Sequenced Construct Validation, together with the registered RNA tools. The current runpy/embedded-shell path must receive an explicit intended stage and course context; hiding a shell alone is insufficient. Keep refactoring limited to sharing rendering, state and navigation hooks; preserve scientific calculations.

The lesson catalog defines all relevant tool/stage IDs in task order, an initial selection and required result hand-offs. Render one selected tool at a time, with instructions/progress and prior result summaries still accessible. ORF → Translate → Protein Analysis and RNA/cloning stage hand-offs select the next inline tool, retaining their data lineage. Existing callbacks that clear session data or route to Tools must not run during course practice. Standalone Tools continues to use its normal navigation through the same host.

Use a per-workspace context for course/version, part, example/representation, biological domain, active tool and widget namespace. Explicitly load pinned annotation-rich SequenceDocument inputs through the existing shared-input interface; do not load/run them automatically on every rerun. Preserve inputs, tool settings and results in non-widget working state when a tool is hidden. Isolate course working state from standalone Tools, while allowing intentional input/result hand-offs within a task. An example change or explicit practical reset invalidates only affected evidence and does not delete enrollment/completed parts. Changing language or retrying questions preserves the practical results.

Capture participant-run evidence from actual scientific result objects/session results through a reviewed adapter, reusing existing result envelopes and fingerprints where available. Bind it to course/version, part, example/representation, input hash, tool/stage, settings fingerprint and output identity; invalidate dependent evidence when inputs/settings change. A navigation click, screenshot, reference fixture or client-submitted success flag is not participant-run evidence. Do not persist raw learner inputs/results in the enrollment registry. After session recovery, restore progress and allow the learner to reload/rerun pinned examples in the same workspace.

## Screenshots and accessible guides

Capture actual current Streamlit screens using disposable instructional sessions. Capture input/settings and result/warnings. Label synthetic reads and planted errors in the screen and lesson. Record lesson ID, tool/version/revision, fixture hash, language, viewport, capture date and caption. Package images locally with deterministic names and alt text; confirm wheel/package paths and mobile legibility. Remove names, secrets and private sequence data from images. Re-capture when controls/results change. Screenshots illustrate steps but never substitute for verified output fixtures.

## Persistence, assessment and certificate security

Use a dedicated PostgreSQL/Supabase learning schema and repository interface, independent from the comments service and all scientific input/session storage. The app's current st.session_state is not persistent storage. Keep schema migrations least-privilege and idempotent. Never expose or reuse a service-role key in the public app.

Proposed accountless enrollment uses a cryptographically random private recovery credential shown once; store only a strong hash and never log it. It must not be derived from name/country. Persist only enrollment/course version, completed part IDs, scores, timestamps, setting/input fingerprints, and required certificate metadata. Never persist uploaded source sequences, raw sequencing reads, email, or private recovery credentials as learner data. Public lessons remain available when the service is unconfigured; clearly state that enrollment, certification and public participant directory are unavailable until configured. Do not issue an unverifiable offline certificate.

Recompute assessment outcomes on a trusted server/database boundary. The participant may request a certificate only after all required parts pass. Collect certificate name and country at that point; support Unicode safely and use validated country codes/display names. Store UTC timestamps and display completion date in Europe/Berlin. Mint a high-entropy UUID-backed certificate identifier server-side with a unique database constraint; issuance is idempotent for enrollment/course-version retries. Certificate PDF and verification page must derive from the same record and include course/version, assessed skills, name, country, completion date, unique number, verification URL, issuer wording **CloneOne online course certificate of completion**, and the in-silico assessment scope. Do not imply accreditation, verified identity, laboratory proficiency, active expression, or clinical competence.

Directory publication is a separate, explicit opt-in and defaults off. Declining or withdrawing listing consent never blocks or revokes a certificate. Public listing contains only unique certificate number, country, and optionally course title. Never expose names, email, score, answers, recovery credential, IP address or sequence data. Explain the privacy implications of country listings in small cohorts. Public verification exposes certificate validity, course/version/date and skills but not the full participant name. Revocation must be supported and invalidated immediately in verification/listing.

Use parameterized queries, row-level security and narrowly scoped RPCs or service endpoints. Public participants can read only opted-in listing fields; learners can access only their enrollment through proof of recovery credential; issuance and grading functions derive authoritative state server-side. Add rate limits and audit events that omit credentials and answer keys. Document configuration, migration, backups, revocation and recovery limitations. No real participant data or public deployment during implementation.

## Suggested module boundaries

Adapt names to established repository conventions after inspecting the code:

- `cloneone/ui/showcase.py`: top-level nav and existing Home/Resources routes.
- `cloneone/ui/courses_guides.py`: Guides/Courses/Participants view composition.
- `cloneone/ui/course_lesson.py`: introduction, example/task, inline practical panel, result review and three-question assessment composition.
- `cloneone/ui/tool_host.py`: shared allowlisted tool/stage dispatch, biological context and course-aware hand-offs; used by both standalone Tools and lessons.
- `cloneone/ui/practical_state.py`: per-workspace inputs/settings/results, widget restoration and run-evidence capture without persistence of raw learner data.
- `cloneone/education/catalog.py`: versioned course/part/lesson/guide metadata and coverage.
- `cloneone/education/examples.py`: pinned sequence manifest loading, provenance and fingerprints.
- `cloneone/education/assessment.py`: schemas and deterministic result/evidence checking; no persistence secrets.
- `cloneone/education/repository.py`: enrollment, progress, consent and certificate persistence interface.
- `cloneone/education/certificates.py`: trusted issuance/verification domain rules and PDF data.
- `cloneone/data/education/`: reviewed lesson, question and fixture manifests.
- `cloneone/assets/education/`: local screenshots and accessible captions.
- `deployment/learning.sql`: separate learning schema, RLS, constraints and narrowly granted routines.
- `tests/test_education_*.py`, `tests/test_courses_guides_ui.py`: behavior and security contracts.

Do not build one large showcase module, change scientific service APIs without need, or add a dependency without documenting why. Reuse existing PDF support only after checking its interface and license.

## Required build and review sequence

1. Review the spec, this prompt and plan. Inspect current navigation/course/tool registries and deployment configuration.
2. Validate all three source-record bundles and implement reproducible sequence/result fixtures. Stop on accession or annotation mismatch.
3. Implement versioned catalog and guide navigation/coverage; remove only the duplicate educational entry points from Home/Resources.
4. Implement the shared tool host, inline workflow adapters and isolated practical working state. Verify course and standalone Tools call the same scientific implementations, and hand-offs keep the learner inside the course.
5. Author and review lessons, references, all 93 assessment items, answer keys and tool-support matrix, including each part's ordered tool/stage IDs and data hand-offs. Ensure every claim and answer maps to evidence.
6. Capture real current screenshots, including the inline practical workspace, and package them.
7. Implement assessment evidence/freshness and retries; test tampered/stale inputs, preserved tool chains and unsupported strategies.
8. Implement repository/schema/security and configuration-off behavior. Review migration/RLS tests before integrating.
9. Implement consented certificate collection, trusted issuance, PDF and verification; test idempotency, revocation and information disclosure.
10. Implement Participants listing and withdrawal; verify only allowed public fields are returned.
11. Run focused tests after each unit, then the full relevant regression suite, lint, package build and browser checks for Home-first navigation, all guide/course routes, mobile layout, each supported example flow without leaving the course, persistence across sessions, assessments, certificate verification and withdrawn consent.
12. Complete scientific, security/privacy, accessibility, packaging and content-coverage reviews. Report unsupported workflow paths and any blocker clearly.

No implementation step is complete by a plan, prompt, screenshot, or supplier audit alone. Do not publish or deploy without a separate explicit instruction after the complete result is reviewable.

## Acceptance criteria

- Courses and Guides is the sole educational main tab, directly after Tools; Home remains first/default.
- Educational listings/selectors are removed from Home and Resources; legal/support and non-educational Resources remain intact.
- Every registered Basic Tool, workflow stage and scientific-guide article is discoverable and has a usable plain-language lesson with example, accurate tool steps, limitations, citation and real screenshot.
- Exactly two certificate pathways are shown. Three biological example bundles have pinned verified identities and appropriate roles in both courses.
- Every supported practical part runs, displays results and presents its assessment inside the course; no required tab/page switching, copying results or separate tool implementation.
- Both Tools and course practice use the same scientific renderers/services. Inline hand-offs preserve annotated inputs, settings, result chains and lesson progress; example/settings changes invalidate affected evidence without erasing completed parts.
- Every one of 31 parts has exactly three versioned questions; task evidence and answers are reproducible and stale/tampered evidence cannot pass.
- Unsupported strategies are labelled as educational comparisons and are never represented as working app calculations.
- Progress/recovery, consent, scoring, issuance, verification and listing survive separate sessions and enforce data minimization/access controls.
- Certificate number is unique, stable on retry, revocable, and consistent between PDF and registry; publication remains opt-in.
- Existing scientific services/outputs remain intact and required regression/security checks pass.
- Missing backend configuration disables enrollment/certification transparently while public guides/practice content remains usable.
