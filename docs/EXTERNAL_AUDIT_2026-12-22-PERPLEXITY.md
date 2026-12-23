# External audit — 22 December 2026

This file keeps an outside security-focused review of CloneOne exactly as it
was received, below the line. The auditor (Perplexity Computer, model
Computer-1) read the source but could not run the tests. This note records
what holds up when each finding is checked against the repository. It does
not replace the project's own
[audit of 21 November 2026](AUDIT_2026-11-21.md), and nothing has been fixed
yet. A second review of the same commit, by ChatGPT, is filed as
[EXTERNAL_AUDIT_2026-12-22-CHATGPT.Rmd](EXTERNAL_AUDIT_2026-12-22-CHATGPT.Rmd).

## Checked against the repository

Checked on 22 December 2026 against `main` at `ebf636f`, the commit the audit
names. All five findings hold.

1. **Library paths: confirmed.** In `cloneone/desktop/library_store.py`,
   only `_folder()` resolves a path and refuses one outside the library.
   `path_of()` and `empty_trash()` join `root / record.rel_path` unchecked.
   `empty_trash()` tests only the first segment, so a record such as
   `Trash/../../x` passes. The native window reads items the same way, at
   `main_window.py` line 647. `desktop_bridge.py` is the one reader that
   resolves the path and checks containment. Exploiting this needs a
   tampered or corrupted library index; nothing on the public web reaches
   it. **This is the first thing to fix.**
2. **Comment limit: confirmed.** `enforce_session_rate_limit` applies the
   same `limit` to the browser session and to the whole process. Public
   comments and replies call it with `limit=3` over 600 seconds, so three
   comments from anyone, anywhere, close commenting for everyone for ten
   minutes. The admin login is limited across the whole process too (five
   attempts in 15 minutes). That one is intended and tested, but it also
   means anyone can lock the admin out for a while. Comments are off by
   default. Whether the comment limit should cover the whole service is a
   decision for the owner.
3. **`list_projects()` rewrites metadata: confirmed.** It calls
   `_write_metadata()` for each project, which sets `updated_at` to the
   current time. The only caller is a test, so this is latent.
4. **Malformed tags: confirmed.** `LibraryIndex._record()` runs
   `json.loads` on the tags column without a guard. One corrupt row raises
   an error instead of falling back to no tags.
5. **Stale checklist: confirmed.** `docs/STREAMLIT_DEPLOYMENT_CHECKLIST.md`
   line 40 still expects version 1.1.0. The package is 2.21.0.

**Not covered by this audit:** the 25 Mbp input limit for ORF analysis and
translation in the shared web process (`cloneone/security.py` lines 37–38).
That is the larger availability risk on the public service. A fix exists but
has not yet reached `main`.

---

*The audit as received follows. Its text is unchanged.*

---

# CloneOne audit — 22 December 2026

Repository: [CloneOne](https://github.com/sayed6a/CloneOne)  
Reviewed commit: `ebf636f`  
Auditor: Perplexity Computer  
Model: Computer-1  
Audit date: 22 December 2026  
License shown by the project: GPL-3.0-or-later ([pyproject.toml](https://github.com/sayed6a/CloneOne/blob/ebf636f/pyproject.toml#L7))

## Scope and method

This is a source audit of the current checkout. I assigned the `improve` audit workflow and the `security-audit` review lens. No in-repository agent skills were found. The repository's older [audit dated 21 November 2026](https://github.com/sayed6a/CloneOne/blob/ebf636f/docs/AUDIT_2026-11-21.md) was treated as context, not as evidence about commit `ebf636f`.

I reviewed the trust boundaries and high-risk paths: the desktop library and desktop bridge, licensing, public deployment and comments, security controls, selected scientific services, project persistence, CI and configuration, and repository-wide patterns around subprocess use, network access, secrets, and parsing. I did not complete a literal line-by-line review of every Python line. I also did not run the test suite because the audit environment lacked Biopython, Streamlit, PySide, and pytest, so this report does not claim a passing test count.

No source files were modified during this audit.

## Findings

| ID | Category | Finding | Impact | Effort | Risk | Confidence | Evidence |
|---|---|---|---|---|---|---|---|
| 1 | Security hardening | Library item paths are trusted after indexing. `path_of()`, rename, move, trash, put-back, and `empty_trash()` build paths as `root / rel_path`; only folder paths pass through `_folder()`. `empty_trash()` checks only that the first path segment is `Trash`, which does not prove containment. The native window also reads items with `root / record.rel_path`; only the desktop bridge performs a resolved-parent containment check. | A crafted or tampered library index could read, move, or delete files outside the library. The clearest case is a trashed record with `../` segments surviving a scan and being removed by Empty Trash. This is a local or shared-library issue, not a demonstrated public-web exploit. | Medium | Low to medium | High code behavior; medium exploitability | [library_store.py L262-L264](https://github.com/sayed6a/CloneOne/blob/ebf636f/cloneone/desktop/library_store.py#L262-L264), [L698-L713](https://github.com/sayed6a/CloneOne/blob/ebf636f/cloneone/desktop/library_store.py#L698-L713), [main_window.py L639-L648](https://github.com/sayed6a/CloneOne/blob/ebf636f/cloneone/desktop/main_window.py#L639-L648), [desktop_bridge.py L113-L116](https://github.com/sayed6a/CloneOne/blob/ebf636f/cloneone/desktop_bridge.py#L113-L116) |
| 2 | Availability and design | The public-comment rate limiter reuses the per-session threshold as a process-global threshold. The showcase calls it with `limit=3` and a 600-second window; after three submissions anywhere in the deployment, every session receives the global “too many requests across this deployment” error. The existing regression test covers this global behavior for admin login, not public comments. | When comments are enabled, three comments or replies can make commenting unavailable deployment-wide for ten minutes. If the intent is per-session limiting, this is a defect; if global anti-abuse is intended, it needs a separate and larger limit rather than the per-session value. | Small | Low | High | [security.py L203-L217](https://github.com/sayed6a/CloneOne/blob/ebf636f/cloneone/security.py#L203-L217), [showcase.py L566-L571](https://github.com/sayed6a/CloneOne/blob/ebf636f/cloneone/ui/showcase.py#L566-L571), [test_security_runtime_v2162.py L85-L109](https://github.com/sayed6a/CloneOne/blob/ebf636f/tests/test_security_runtime_v2162.py#L85-L109) |
| 3 | Legacy correctness | `list_projects()` writes metadata for every project while listing it. `_write_metadata()` always refreshes `updated_at` and rewrites `.cloneone_project.json`, so browsing projects would change modification times even though the user changed nothing. No production caller of `list_projects()` was found in the current tree, so this is latent legacy behavior rather than a confirmed live UI bug. | Misleading project timestamps and avoidable writes if the legacy API is reused. | Small | Low | High | [project_repository.py L97-L113](https://github.com/sayed6a/CloneOne/blob/ebf636f/project_repository.py#L97-L113), [L134-L150](https://github.com/sayed6a/CloneOne/blob/ebf636f/project_repository.py#L134-L150) |
| 4 | Robustness | `LibraryIndex._record()` calls `json.loads(values["tags"] or "[]")` without guarding malformed JSON. A corrupted or tampered index containing invalid tag data raises during record decoding and can break library listing or opening instead of degrading to an empty tag list. | A single malformed index record can make the library unusable until repaired. The precondition is a corrupt or crafted index; this was not reproduced at runtime. | Small | Low | High | [library_index.py L218-L223](https://github.com/sayed6a/CloneOne/blob/ebf636f/cloneone/desktop/library_index.py#L218-L223) |
| 5 | Documentation and operations | The deployment checklist still requires `cloneone.__version__` and `pyproject.toml` to report `1.1.0`, while the package reports `2.21.0`. Historical patch documents may legitimately mention old versions, but this checklist is current deployment guidance. | An operator following the checklist could reject a valid release or validate the wrong version. Product impact is low, but it weakens release verification. | Small | Low | High | [STREAMLIT_DEPLOYMENT_CHECKLIST.md L39-L40](https://github.com/sayed6a/CloneOne/blob/ebf636f/docs/STREAMLIT_DEPLOYMENT_CHECKLIST.md#L39-L40), [pyproject.toml L7](https://github.com/sayed6a/CloneOne/blob/ebf636f/pyproject.toml#L7) |

Risk means implementation risk; confidence means confidence in the finding. The strongest finding is the library-path containment gap. The public-comment limiter is the strongest web-facing candidate, but its intended policy should be confirmed before changing it.

## Audit rating

| Parameter | Score | Basis |
|---|---:|---|
| Security | 7/10 | Strong controls around secrets, subprocesses, and deployment, offset by the desktop library path containment gap and the overly broad public-comment limiter. |
| Scientific correctness | 7/10 | Good scientific test structure and documented limits, but the calculations were not independently revalidated in this audit. |
| Code quality and maintainability | 6.5/10 | Modular in places, but large files, legacy paths, dead persistence code, and prior lint debt reduce the score. |
| Testing | 6.5/10 | Extensive tests exist, but they could not be run here, and some tests assert source text rather than behavior. |
| Documentation | 7/10 | Unusually thorough documentation, offset by stale deployment-version guidance. |
| Deployment and operations | 7/10 | Strong CI and deployment-health coverage, but the stale release checklist and comment limiter are operational risks. |
| Licensing and provenance | 8/10 | Clear GPL licensing, third-party notices, and provenance work; this is not a legal opinion. |
| Overall release readiness | 7/10 | A serious and well-documented project, but not fully audit-clean until the library path and comment-limit issues are resolved. |

These ratings are audit judgments, not certifications. The score would improve most from fixing finding 1 and validating the test suite in a complete environment.

## Checked and not treated as confirmed vulnerabilities

No confirmed remote code execution, command injection, hardcoded secrets, or SQL injection was found in the reviewed paths. Subprocess call sites reviewed used list-form arguments without a shell. The desktop bridge has a resolved-path containment guard even though the library store operations do not. The custom Ed25519 verifier was reviewed but not reported as a practical vulnerability under the fixed local-key deployment model.

## Suggested follow-up

Do not change source code solely because of this report without owner review. If implementation work is requested, handle the library-path containment issue first, then decide whether the public-comment limiter is intended to be deployment-global or per-session. Add regression tests for both decisions.
