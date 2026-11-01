# CloneOne Courses and Guides — design specification

Status: review draft; authorizes documentation only, not application implementation or deployment.
Date: 10 October 2026. Companion files: [materials](../../courses/COURSE_MATERIALS_DRAFT.md), [plan](../plans/2026-10-10-courses-and-guides.md), [implementation prompt](../../courses/IMPLEMENTATION_PROMPT.md).

## Purpose and agreed requirements

Make CloneOne understandable to wet-lab scientists with basic computing skills. Add one main navigation destination named **Courses and Guides**. Navigation becomes **Home · Tools · Courses and Guides · Resources · Support**. Home remains first and the default. Remove duplicated course and guide content/selectors from Home and Resources; retain Home overview/About and Resources content that is not educational course/guide material. Do not remove scientific tool controls simply because they link to educational concepts.

The destination contains Guides, Courses, and Participants. Guides include Basic Tool instructions, the complete Cloning Workflow Guide, the existing scientific strategy collections, and the introductory tutorial. Courses contains exactly two certificate courses: **Molecular Cloning** and **Protein Expression Analysis**. Existing 19 learning tracks are retained as supporting lessons/references, not 19 separate certificate courses.

Every assessed part follows, within the same course workspace: short introduction with primary literature → supplied example and instructions → embedded live tool → participant runs the task → participant reviews results → three assessment questions → feedback. Use plain English; define abbreviations on first use. Participants analyse examples one at a time before comparing them. Screenshots must be real captures from the current Streamlit application with their settings and version recorded. No mockup may be represented as a working tool screenshot.

## Practical course workspace — agreed requirement

The participant completes practical work inside the course. Opening a lesson shows its introduction, task, example selector, relevant live tools, results and assessment together. Completing any supported practical part must not require switching to the main Tools tab, opening a second browser tab, or copying results back into the course.

Provide a **Practical tools** panel with every executable tool needed by that part, in the order used by its task. Render one selected tool at a time; keep the lesson, selected example, progress and result summary available around it. Tool-to-tool actions remain inside the course. For example, the TAQ exercise can move from ORF Finder to Translate to Protein Sequence Analysis while retaining the selected coding interval and translated protein. INS uses its annotated sequence/transcript tools and appropriate downstream analysis; RNA exercises use the existing RNA cloning and validation tools. Cloning design, primers, final construct review and sequenced validation are also embedded where supported.

These are the same renderers and scientific services used in the main Tools section, including their supported settings, warnings, results and exports. Share a tool host and context adapters between standalone Tools and course practice; do not build simplified copies of the calculations. Course metadata selects stable tool IDs and supported workflow stages. Unsupported strategies remain labelled comparison exercises in the course workspace.

Loading a supplied example is an explicit participant action. Preserve annotation-rich sequence documents and set the intended prokaryotic/eukaryotic/RNA context from the lesson rather than inheriting the last Tools selection. Switching a tool, reviewing an earlier result, retrying questions or changing language must preserve inputs, settings and relevant result chains. Separate course working state from standalone Tools state and retain values outside disposable widget state. An explicit reset/example change invalidates affected evidence and explains what will be rerun; it must not erase enrollment or completed parts. Do not automatically recompute or run every hidden tool.

Capture evidence directly from the participant's actual scientific run, bound to course/version, part, example identity and representation, input hash, tool/stage, settings fingerprint and result identity. The assessment uses that run's results; neither a screenshot nor a copied claim proves completion. Changed inputs/settings cannot reuse stale evidence. Saved progress remains persistent metadata; transient sequence inputs/results stay in the working session and can be regenerated from the pinned examples after recovery. Optional standalone exploration may return to the same course part, but it is never a required step.

## Three shared biological examples

1. **Taq DNA polymerase, Thermus aquaticus:** prokaryotic coding sequence, translated protein, expression context and cloning design. Candidate source J04639; freeze an accession version only after checking the actual nucleotide annotation and corresponding protein. Do not replace it with T. thermophilus polymerase or a truncated commercial variant.
2. **Human insulin, INS:** matching annotated genomic locus, mature transcript, extracted CDS and translated precursor protein. Reference candidates NG_007114.1, NM_000207.3, NP_000198.1. Keep coordinate system, transcript identity, strand and extraction provenance. Exon sequence can contain UTR; joining every exon is not equivalent to extracting CDS. Compare RNA splicing/capping/polyadenylation with post-translational signal-peptide removal and proinsulin processing. Sequence analysis does not prove that an expression host will produce mature active insulin.
3. **16S rRNA:** organism proposed as T. aquaticus; not separately confirmed by the user. L09663 is a candidate and is reported as partial, so do not call it a complete mature RNA. Either retain the explicit partial-record limitation or select and document a complete annotated reference from the agreed species before finalizing assessments. Preserve DNA-versus-RNA identity; a DNA record encoding rRNA is not itself a measured mature RNA. An accidental ORF does not turn rRNA into a protein-coding gene. Use this example in Protein Expression Analysis as a noncoding comparison, not a protein-expression target.

All accession candidates are provisional teaching inputs until downloaded, annotation-checked and tested in CloneOne. A manifest must pin organism/strain, accession.version, source URL, retrieval date, molecule type, completeness, topology, feature coordinates, raw-file and normalized-sequence SHA-256, extraction method and reference protein. Supply FASTA and annotation-rich formats where needed; invent neither genomic annotations nor reference-derived sequences.

## Learning and assessment model

A course consists of versioned parts. Each practical strategy branch is a part and has its own three questions. A part records objectives, prerequisite parts, example input IDs, literature, named tools, exact settings, numbered task, expected evidence, screenshot IDs, three questions and feedback. Questions must concern participant outputs or their interpretation; purely general recall cannot replace the practical activity.

Proposed defaults, still subject to review:
- Require 3/3 correct in every required part; allow retries after explanations and rerunning the task. No aggregate score compensates for a failed part.
- Check the required task evidence before unlocking its questions. Browsing a page or pressing Run is not completion.
- Numerical/sequence answers use a versioned expected-result fixture generated by a verified run; reject unknown settings and stale outputs. Normalize only explicitly permitted differences, such as sequence case and whitespace. Use stable record IDs and fingerprints rather than screen labels alone.
- Use MCQ/result-backed structured responses for automated grading. Free-text scientific judgment requires a defined rubric/manual review; do not have an LLM decide certification.
- Supported strategies have practical runs. Unsupported strategies use clearly labelled educational evidence-comparison exercises and cannot award a claim of hands-on engine competence.
- Assessments are open-resource education, not proctored identity verification. A certificate reports completed online assessments, not verified personal identity or laboratory competence.

The educational coverage list must include all 13 current cloning strategy articles, the current catalog contains **10 genome-integration articles** and **6 CRISPR articles**. Capture catalog IDs programmatically and check coverage so future catalog updates cannot silently disappear. Scientific guide coverage is exhaustive; the two course pathways decide which conceptual branches are compulsory. Proposed molecular course requirement: all 13 cloning branches plus integration/CRISPR overview; specialist integration/CRISPR articles remain guides, not an unsupported claim of 16 additional executable engines.

## Persistent progress and identity — proposed architecture

The existing application is session-oriented and has no course/certificate store. Persistent certificates and a cross-user directory cannot be implemented solely in st.session_state or files on an ephemeral deployment.

Propose a dedicated PostgreSQL/Supabase-backed learning store, separate from the comments table and session sequence data. Keep persistence behind an interface. Persist enrollment IDs, course/version, completed part IDs, scores, timestamps and minimal evidence metadata; do not store arbitrary uploaded sequences or raw sequencing reads as learner records.

Proposed accountless enrollment: issue a high-entropy private recovery credential and store only its hash; do not use name+country as authentication. Explain loss/recovery limits. Email login is an alternative requiring a separate product decision. Name and country can be collected only when the learner requests certification, rather than blocking public guide access.

Assessment validation and certificate issuance must run through a trusted service/database function. Public clients must not set pass status, assign issuance dates, mint IDs or list private enrollment records. Do not reuse the comments deployment service-role key in a public client. Use least-privilege SQL grants/RLS and explicit administrator access for revocation/maintenance. Audit decisions without logging recovery secrets or answer keys.

If the learning backend is not configured: public guides and practice lessons work, but persistent enrollment, issuance and Participants explicitly show unavailable status. Do not generate apparently verifiable certificates with no registry.

## Certificates and Participants

Issue one certificate per completed course/version/enrollment, idempotently after all required parts pass. Human-readable certificate identity uses a cryptographically random UUID-backed identifier, unique in the database; do not use sequential IDs or names as identifiers. Return the same identity on retries. Certificate name/issuer: CloneOne online course certificate of completion; do not invent institutional endorsement or accreditation.

Required certificate fields: participant name, country name, course title/version, skills assessed and completion date (Europe/Berlin display; UTC stored), unique certificate number. Include a verification URL and concise statement that the assessment concerns in-silico analysis/planning. The PDF and registry must match. Verify only the scope completed: no wet-lab proficiency, measured expression, active enzyme or clinical competence claims.

Country uses validated country codes with display names and a reviewed fallback for naming needs. Support Unicode names without allowing HTML injection. Certificate issuance and directory consent are separate. Default publication off; declining publication never blocks earning a certificate.

Participants displays only opted-in certificate number and country; optionally course title to distinguish the two courses. Never display full names, recovery credentials, scores, uploaded sequences or email. A learner can withdraw listing consent without revoking a valid certificate. Explain that countries in small cohorts may still disclose information. Paginate, minimize public metadata and do not enable bulk private exports. Public verification reports validity, course/version/date and skills; full participant name is not exposed unless a later explicit policy authorizes it. Revoked certificates must not verify as valid.

## Actual code integration points

Current modules: cloneone/ui/showcase.py (navigation, Home/Resources, course rendering); cloneone/learning.py (19 conceptual tracks); cloneone/ui/scientific_guides.py (strategy presentation); cloneone/services/scientific_guides.py (immutable source-linked catalogs); cloneone/ui/application.py and navigation_state.py (routing/state); deployment/supabase_comments.sql (comments only, not a learning schema).

Tool reuse points: cloneone/public_tools.py provides the allowlisted HANDLER_IMPORTS and resolve_public_tool_handler(); cloneone/ui/basic_tools.py::render_basic_tools_workspace() couples dispatch to the standalone sidebar; cloneone/ui/workbench.py contains legacy cloning stages currently executed through runpy. Split the reusable dispatch/stage rendering from standalone navigation and add course-aware hand-offs. Existing showcase/basic-tools/workbench navigation callbacks clear session data, and some ORF/translation/RNA hand-offs route into Tools; course mode must replace those callbacks with inline selection. The existing embedded-shell flag alone does not provide the complete course context. Reuse cloneone/ui/sequence_input.py::set_shared_input() for annotated input loading and cloneone/services/analysis_identity.py::fingerprint() for result identity where suitable.

Proposed focused modules: cloneone/education/{catalog,assessment,repository,certificates}.py; cloneone/ui/courses_guides.py and course_lesson.py for lesson composition; cloneone/ui/tool_host.py and practical_state.py for shared rendering, hand-offs and working-state isolation; cloneone/data/education/ for versioned lesson metadata/examples/manifests; cloneone/assets/education/ for packaged screenshots; deployment/learning.sql; tests/test_education_*.py. Paths are proposals, not files already implemented.

## Scientific and content review gates

Freeze reference inputs; exercise every claimed supported action; record backend/frontend support status by strategy. Cite primary literature for scientific claims and authoritative record documentation for provenance. A record citation does not establish host expression performance. Show uncertainty and avoid inferring clinical relevance from educational exercises. Guide content can describe capping or polyadenylation, but the current UI must not pretend it measures chemical RNA modifications. Simulated sequence reads must be labelled synthetic, not laboratory data.

## Acceptance criteria

- One educational navigation destination; no Workspace tab or duplicate Home/Resources course listings.
- Both courses use all three examples with biologically appropriate roles.
- Every supported practical task can be run, reviewed and assessed inside its course workspace with no required navigation to Tools.
- Course and standalone Tools share the actual scientific implementations; tool hand-offs preserve inputs/results and course progress, with no widget collisions or destructive implicit reset.
- Every assessed part has exactly three questions and reproducible evidence requirements.
- No unsupported strategy silently becomes an executable workflow.
- Real, packaged screenshots are readable at desktop/mobile widths and have alt text/captions.
- Persistence, grading, publication and certificate verification work across sessions, enforce access boundaries and tolerate retries.
- Certificate fields, unique identity and consent behaviour match this specification.
- Existing scientific services and their outputs are preserved; required regressions pass.
- No application changes, deployment or branch publication are implied by this documentation draft.

## Decisions to confirm before implementation

Passing threshold/retry policy; T. aquaticus 16S species and complete-versus-partial input; exact Taq accession and strain; recovery-credential versus email enrollment; backend hosting/configuration; compulsory specialist strategy coverage; directory publication consent and verification disclosure; certificate issuer wording. Proposed defaults above are not final approvals.
