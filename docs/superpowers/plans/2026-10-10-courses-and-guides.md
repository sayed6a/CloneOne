# Courses and Guides Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task after review. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Deliver a Home-first Courses and Guides area with accurate how-to guides, two practical certificate courses, privacy-preserving persistent assessments, verified certificates, and an opt-in participant list.

**Architecture:** Keep existing Streamlit scientific engines and tool registries as the source of executable behavior. A shared tool host serves standalone Tools and an inline course workspace containing instructions, examples, live tools, results and assessment, with isolated working state and course-aware hand-offs. Add a versioned education catalog and focused UI/domain/repository modules. Store progress and certificates in a dedicated, least-privilege learning schema separate from comments; all pass/issue decisions are derived server-side.

**Tech Stack:** Python 3.11+, Streamlit, existing CloneOne sequence/service modules, PostgreSQL/Supabase REST/RPC pattern, existing PDF/report support where suitable, pytest, Ruff, Playwright/browser checks.

**Spec:** `docs/superpowers/specs/2026-10-10-courses-and-guides-design.md`; requirements and security details in `docs/courses/IMPLEMENTATION_PROMPT.md`; lesson scope in `docs/courses/COURSE_MATERIALS_DRAFT.md`.

## Global Constraints

- Navigation order is Home, Tools, Courses and Guides, Resources, Support; Home remains first/default.
- Provide exactly Molecular Cloning and Protein Expression Analysis certificate courses; the 19 existing tracks remain supporting material.
- Use only verified, version-pinned *Thermus aquaticus* Taq polymerase, human INS, and annotated 16S rRNA example bundles.
- There are 31 course parts and exactly three questions per part; require current task evidence and deterministic reviewed grading.
- Every supported practical task runs and is assessed inside its course workspace; no required switch to Tools, new browser tab or copied-back result.
- Reuse the actual main Tools renderers/services; preserve course inputs, settings, results and progress during inline tool hand-offs.
- The public certificate directory defaults off and shows only opted-in certificate ID/country and, if needed, course.
- Never persist learner-uploaded sequences or reads in the course registry; never use a public service-role key.
- Certificates claim online in-silico assessment only, not verified identity, wet-lab skill, measured expression, active protein/enzyme, or clinical competence.
- Preserve existing scientific services and tool output behavior.
- Do not deploy, publish public participant data, or push branches under this plan.

## Review Focus

- Version/annotation mismatch between genomic INS, selected transcript, extracted CDS and precursor protein; pin a matching set and test extraction/translation identity.
- Incomplete or wrong-species 16S record; require the declared completeness and preserve coding/noncoding identity through UI transforms.
- Stale or edited inputs after a successful tool run; bind evidence to input, setting, output and lesson versions.
- Existing tool navigation resets, hidden-widget cleanup or stale workflow stage; inline course selection must preserve working data, explicitly select the intended stage and avoid duplicate widget keys.
- Client tampering with score/pass, recovery, consent, issue date or certificate ID; enforce trusted derivation and negative tests.
- Unsupported strategy, unavailable learning backend, revoked certificate or withdrawn listing consent; show honest state and never issue/list stale success.

---

### Task 1: Freeze the three example bundles and provenance

**Files:**
- Create: `cloneone/data/education/examples/manifest.json`
- Create: `cloneone/data/education/examples/taq/` annotated source and derived CDS/protein files
- Create: `cloneone/data/education/examples/ins/` matching genomic/transcript/CDS/protein files
- Create: `cloneone/data/education/examples/16s/` annotated rRNA and labelled DNA/RNA forms
- Create: `tests/test_education_examples.py`

**Interfaces:** `cloneone.education.examples.load_example(example_id: str, representation: str) -> ExampleRecord`; record metadata includes stable ID, organism, accession.version, molecule type, completeness, features, derivation, source URL and SHA-256.

- [ ] Test matching INS genomic/transcript/CDS/protein identity, strand-aware CDS extraction, Taq full-length coding/protein identity, 16S noncoding feature role, hash mismatch rejection, and explicit incomplete-record handling.
- [ ] Fetch/check the source records and annotations; stop if accessions or translations disagree. Do not rely on memory or draft accession candidates without checking them.
- [ ] Freeze source files and manifest hashes only after the tests pass on actual inputs.
- [ ] Write a short provenance record with retrieval date and coordinate conventions.

### Task 2: Add the education catalog and complete coverage checks

**Files:**
- Create: `cloneone/education/catalog.py`
- Create: `cloneone/data/education/catalog.json`
- Create: `tests/test_education_catalog.py`

**Interfaces:** `CoursePart(id, course_id, title, prerequisites, example_ids, example_contexts, ordered_tool_ids, initial_tool_id, handoffs, source_ids, question_ids, evidence_schema, lesson_version)`; `course_parts(course_id: str) -> tuple[CoursePart, ...]`; `guide_coverage() -> set[str]`. Example contexts map each example/representation to its biological domain and molecule type; a shared part must not impose TAQ's context on INS or R16. Tool IDs include allowlisted workflow stages; hand-offs identify the producing output and consuming input.

- [ ] Test exactly two certificate course IDs, 10 common plus 13 strategy plus 8 protein parts, exactly three unique question IDs per part, valid prerequisites, source/example/tool references, and no cycles.
- [ ] Test every runnable part lists all required tools/stages in task order, has a valid initial tool and hand-offs, and declares the correct example representation/domain; comparison-only parts cannot name unsupported runnable actions.
- [ ] Compare catalog guide IDs against every current public Basic Tool, cloning workflow identity and scientific guide article; fail on missing/newly unhandled catalog IDs.
- [ ] Implement immutable, versioned catalog loading and explicit support status (`runnable`, `educational comparison`, `guide only`).
- [ ] Populate metadata from the reviewed materials draft; do not embed mutable learner state in catalog objects.

### Task 3: Implement Home-first Courses and Guides navigation

**Files:**
- Modify: `cloneone/ui/showcase.py`
- Create: `cloneone/ui/courses_guides.py`
- Modify: `cloneone/ui/navigation_state.py` only if current routing requires it
- Create: `tests/test_courses_guides_ui.py`
- Update: existing navigation/showcase tests

**Interfaces:** `render_courses_guides() -> None`; `render_guide_index()`, `render_course_index()`, and `render_participants()` are focused view functions.

- [ ] Test nav order, Home default, Courses and Guides routing, old/invalid saved Home guide/course state recovery, and route return behavior.
- [ ] Add the main tab after Tools; keep Home first/default.
- [ ] Move educational course and guide selectors from Home and Resources into new views; preserve non-educational Resources/legal/support content and tool routes.
- [ ] Add Guides/Courses/Participants subnavigation with language fallback and stable widget keys.
- [ ] Render all guides from catalog coverage and existing tool/guide renderers without changing calculations.

### Task 4: Share the main tool implementations with inline course practice

**Files:**
- Create: `cloneone/ui/tool_host.py`
- Create: `cloneone/ui/practical_state.py`
- Modify: `cloneone/ui/basic_tools.py` to separate dispatch from standalone sidebar/navigation
- Modify: `cloneone/ui/workbench.py`, `cloneone/ui/goi_optimization.py` to expose explicit inline stage execution
- Modify: `cloneone/ui/application.py` to use the shared standalone host where appropriate
- Modify: existing tool renderer hand-off/reset callbacks only where course context requires it
- Reuse: `cloneone/public_tools.py`, `cloneone/ui/sequence_input.py`, `cloneone/services/analysis_identity.py`
- Create: `tests/test_practical_tool_host.py`, `tests/test_practical_state.py`

**Interfaces:** `ToolContext(mode, workspace_id, biological_domain, molecule_type, course_id, course_version, part_id, example_id, representation, key_namespace)`; course fields may be absent in standalone mode. Biological domain is prokaryotic/eukaryotic; molecule type separately distinguishes DNA/RNA/protein. `render_tool(tool_id: str, context: ToolContext) -> None`; `activate_tool(tool_id: str, context: ToolContext) -> None`; `load_practical_example(context: ToolContext, example: ExampleRecord) -> None`; `current_run_evidence(context: ToolContext, tool_id: str) -> ToolRunEvidence | None`. `ToolRunEvidence` is immutable metadata for a real run: course/version/part, example/representation, input hash, tool/stage, settings fingerprint, output identity and app revision. It never contains a client-supplied pass flag.

- [ ] Add `test_course_and_standalone_share_handlers` asserting both modes resolve each supported tool through the same allowlisted renderer and call the same scientific service; assert explicit domain/molecule propagation for TAQ, INS and RNA cases. Compare canonical scientific outputs for the same pinned inputs/settings in both modes.
- [ ] Add `test_inline_handoff_preserves_course` asserting ORF → Translate → Protein Analysis and supported RNA/cloning hand-offs keep the course route/part/example and carry source/result identity without invoking global reset callbacks.
- [ ] Add `test_hidden_tool_state_restores` asserting switching away/back retains input documents, annotations, settings and results; language changes/question retries preserve data; explicit example/reset invalidates affected evidence only, preserving enrollment/completed parts. Assert standalone and course working state cannot overwrite each other.
- [ ] Add `test_workflow_stage_is_explicit` asserting an old `workflow_tabs` value cannot select the wrong course stage, and `test_one_active_tool` asserting only the selected tool renders/runs with unique widget keys.
- [ ] Implement the host using the public handler allowlist and shared dispatch; supply context-aware navigation/state hooks to existing renderers. Render only one selected tool, keeping scientific calculations unchanged.
- [ ] Extract/adapt the existing GOI Optimization, GOI Cloning, Final Construct Validation, Suggested Cloning Primers and Sequenced Construct Validation stages for the host. Suppress standalone shell/navigation in course mode; an embedded-shell flag alone is not enough.
- [ ] Implement explicit example loading with annotation-rich shared inputs, per-workspace non-widget state and validated input/result hand-offs. Capture evidence from actual result objects/session results and existing fingerprints where available; never from screenshots or pre-run fixtures.
- [ ] Run the two new test files and affected existing tool/navigation/workflow tests; verify all pass and compare pinned scientific outputs before proceeding.

### Task 5: Author simplified guide lessons and capture real screenshots

**Files:**
- Create: `cloneone/data/education/guides/` versioned lesson metadata/content
- Create: `cloneone/assets/education/guides/` actual input/result captures and captions
- Create: `tests/test_education_guide_coverage.py`
- Modify: `docs/courses/COURSE_MATERIALS_DRAFT.md` after source validation

**Interfaces:** `get_guide_lesson(guide_id: str, language: str = "en") -> GuideLesson`; screenshot metadata references lesson, tool, settings, input/result fixture hashes, app revision, viewport and alt text.

- [ ] Test the generated lessons cover every public tool, all workflow stages and every scientific guide article; validate screenshots have captions/alt text and local package paths.
- [ ] Write plain-language steps using current labels, practical sample input, expected result, interpretation, mistakes, limitations and citations.
- [ ] Capture actual current Streamlit tool screens in disposable sessions for each tutorial/lesson; do not create mock screenshots.
- [ ] Include practical course captures showing the task, live shared tool and its result within the lesson; captions identify the same controls used by standalone Tools.
- [ ] Record unsupported/educational-only paths explicitly; label synthetic sequencing evidence.
- [ ] Check English and fallback rendering at desktop and mobile widths.

### Task 6: Implement course parts, practical evidence and assessment

**Files:**
- Create: `cloneone/education/assessment.py`
- Create: `cloneone/data/education/courses/` lessons/questions/answer fixture definitions
- Create: `cloneone/ui/course_lesson.py`
- Create: `tests/test_education_assessment.py`
- Create: `tests/test_course_lesson_ui.py`

**Interfaces:** `render_course_lesson(part: CoursePart, context: ToolContext) -> None` consumes Task 4's shared host and evidence adapter. `validate_task_evidence(part: CoursePart, submission: ToolRunEvidence, expected: ExpectedEvidence) -> EvidenceResult`; `grade_answers(part_id: str, evidence: EvidenceResult, answers: Sequence[Answer]) -> AssessmentResult`; each result includes version/fingerprints and derived pass state, never a client-supplied pass flag.

- [ ] Test that every part has 3 questions, answer ordering/required evidence, exact supported settings, normalized sequence comparisons only where declared, and stale input/output fingerprints fail.
- [ ] Add negative tests for client-injected pass/score, unknown settings, stale tool results, altered reference inputs and unsupported runnable strategies.
- [ ] Author all 93 questions and explanatory feedback; keep verified expected outputs in versioned fixtures and protect answer keys from public asset serialization where they are used for grading.
- [ ] Implement introduction → supplied example/task → live shared tool → evidence review → three questions → feedback/retry in one course workspace, with ordered relevant-tool selection, retained result summaries and explicit example loading.
- [ ] Add `test_practical_part_never_requires_tools_route` asserting each runnable part can obtain evidence and submit its three answers within the course; no redirect/page link is required, and retry preserves its real run. Test chained evidence invalidation after an upstream input/settings change.
- [ ] Require 3/3 per part with retry and feedback; make all required parts pass independently. Keep unsupported strategy comparisons non-runnable and accurately labelled.
- [ ] Verify both courses use TAQ, INS and 16S in appropriate roles, one example at a time; never grade 16S as a protein.

### Task 7: Add learning persistence and a safe unavailable mode

**Files:**
- Create: `deployment/learning.sql`
- Create: `cloneone/education/repository.py`
- Create: `tests/test_education_repository.py`
- Create: `tests/test_education_rls.sql` or the project's supported DB-policy verification tests
- Modify: deployment configuration documentation

**Interfaces:** `LearningRepository.start_enrollment(course_id, version) -> EnrollmentAccess`; `load_progress(private_credential) -> Progress`; `save_assessment(enrollment_id, part_id, evidence, answers) -> AssessmentResult`; credential verification uses a high-entropy one-time secret with only a strong hash stored.

- [ ] Test schema uniqueness, foreign keys, migration rerun, RLS boundaries, learner isolation, public select field restriction, no raw sequence/read columns, no role escalation, tampered enrollment ID rejection and credential rate limits.
- [ ] Add dedicated learning tables/RPCs, separate from comments, with least privilege and server-derived scores/state.
- [ ] Implement repository interface and a configured Supabase/PostgreSQL adapter; never reuse the public comments service key.
- [ ] Implement public lessons/practice behavior when backend is unconfigured, clearly disabling enrollment and certificates.
- [ ] Document accountless recovery limitations and configuration; do not deploy migrations against production.

### Task 8: Issue, verify, revoke certificates and manage directory consent

**Files:**
- Create: `cloneone/education/certificates.py`
- Create: `cloneone/ui/certificate.py`
- Modify: `deployment/learning.sql`
- Create: `tests/test_education_certificates.py`
- Create: `tests/test_education_participants.py`

**Interfaces:** `issue_certificate(enrollment_id: str, name: str, country_code: str) -> Certificate`; `verify_certificate(certificate_id: str) -> PublicVerification`; `set_listing_consent(enrollment_id: str, enabled: bool) -> None`; `list_public_participants(cursor: str | None) -> ParticipantPage`.

- [ ] Test issuance denied until all required parts pass; idempotent retry returns the same ID; IDs are random/unique; UTC persistence and Europe/Berlin display; Unicode name escaping; country validation; PDF/registry consistency; revocation; consent default-off/withdrawal; and public response excludes name, email, scores, answers, credentials, and sequences.
- [ ] Mint certificate ID and issue time only on the trusted boundary. Bind certificate to immutable course/version and verified skill set.
- [ ] Create accessible certificate PDF and verification view stating in-silico online assessment scope.
- [ ] Add certificate name/country only after achievement; make listing consent separate and optional.
- [ ] Add paginated participant view exposing only certificate ID, country and optional course title; show backend unavailable state honestly.

### Task 9: Integrate, audit coverage, and verify the full learner path

**Files:**
- Modify: `cloneone/ui/showcase.py`, `cloneone/ui/courses_guides.py`, packaging assets/config only as necessary
- Create/update: `tests/test_courses_guides_e2e.py`, screenshot metadata and deployment runbook

**Interfaces:** all UI routes call catalog/domain/repository interfaces from prior tasks; no direct SQL, answer-key, secret, or certificate-status logic in page composition.

- [ ] Test a disposable enrollment through both course completions, task evidence, question retry, persistent reload, certificate request/retry, verification, consented listing and withdrawal.
- [ ] Browser-check nav order, each guide/course/part route, desktop/mobile layout, 3 examples, citations, accessibility labels, and truthful offline mode. Complete supported practical chains, including sequenced validation, without leaving the course; switch tools/back, change examples, retry questions and reload progress to verify preservation/invalidation rules and absence of duplicate widgets.
- [ ] Test no duplicate educational entry points remain in Home/Resources and every current catalog/tool/workflow article is covered.
- [ ] Run focused tests per task, all relevant existing regression suites, Ruff, dependency checks, package build and browser checks; record exact commands/results.
- [ ] Review scientific claims/references, question keys, RLS and public data, screenshots, PDF fields, translations, wheel assets and release notes.
- [ ] Report any unsupported tool branch or missing reference fixture; do not claim complete certification until all gates pass.

## Execution handoff

This plan covers UI, scientific learning content, assessments, persistent data and public certificate listing. The interfaces and security contracts above are deliberately separated so a phase can be reviewed before proceeding. After plan review, choose native execution or subagent-driven task implementation. No tests, code changes, SQL deployment or remote publication have been performed as part of drafting this plan.
