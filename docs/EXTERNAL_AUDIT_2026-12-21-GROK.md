# External audit — 21 December 2026

This file keeps an outside review of CloneOne exactly as it was received,
below the line. The auditor (Grok) read the source but ran nothing. This note
records what holds up when each claim is checked against the repository. It
does not replace [VALIDATION_STATUS.md](../VALIDATION_STATUS.md),
[SCIENTIFIC_LIMITS.md](SCIENTIFIC_LIMITS.md) or the project's own
[audit of 21 November 2026](AUDIT_2026-11-21.md).

## Checked against the repository

Checked on 22 December 2026 against `main` at `ebf636f` (version 2.21.0).

**Confirmed.**
- There are 447 Python files, and 17 older `*_tools.py` modules still sit at
  the top level.
- `VALIDATION_STATUS.md` uses all six evidence levels the audit names.
- Each external reference the audit lists is cited.
- `docs/SCIENTIFIC_LIMITS.md` records the RNA folding, codon table and
  recombineering limits it describes, and the instability index is listed as
  uncovered.
- No code outside the tests uses `shell=True`, `eval`, `exec` or
  `pickle.load`.
- The RNA folding and transcript matching workers run under memory and CPU
  limits (`setrlimit`).
- CI runs Bandit, pip-audit and CodeQL. The Windows build writes
  `SHA256SUMS.txt` and checks it again.
- On the desktop, the only outbound request is the NCBI Taxonomy lookup, and
  no code opens a listening port.

**Overstated.**
- *"Several tools … are marked `review-required`."* Only one is:
  `crispr_guide_finder`.
- *"Some operator contact and confirmation items … remain marked for the
  owner."* `PRIVACY.md` and `COPYRIGHT.md` mark nothing as pending. They name
  an *intended* operator and require a written authorisation before
  production operation. The open item that is written down is the qualified
  review of the remaining LGPL (Qt) obligations, at
  `THIRD_PARTY_NOTICES.md` line 74.

**Missed.**
- *"No critical findings."* One known problem is still on `main`.
  `cloneone/security.py` lines 37–38 allow 25 Mbp of input for ORF analysis
  and translation in the shared web process. That was measured at about
  2.4 hours of CPU and 6.6 GB of memory for a single request. A fix exists
  but has not yet reached `main`.
- Two issues found by the next day's review,
  [EXTERNAL_AUDIT_2026-12-22-PERPLEXITY.md](EXTERNAL_AUDIT_2026-12-22-PERPLEXITY.md),
  are not mentioned: desktop library item paths are not checked to stay
  inside the library, and public comments share one limit across the whole
  web service. A third review of the same commit, by ChatGPT, is filed as
  [EXTERNAL_AUDIT_2026-12-22-CHATGPT.Rmd](EXTERNAL_AUDIT_2026-12-22-CHATGPT.Rmd).

**Recommendations, as they stand now.**
1. *Code signing and notarisation.* This is waiting on Apple Developer
   Program enrolment, not on code.
2. *Independent scientific review.* The packet a reviewer is sent already
   exists as [SCIENTIFIC_REVIEW_PACKET.md](SCIENTIFIC_REVIEW_PACKET.md). What
   remains is finding the reviewer.
3. *Consolidate the top-level modules.* Still open.
4. *Show validation status in the app and in exports.* This is still a gap.
   The evidence levels appear only in `VALIDATION_STATUS.md` and the test
   that checks it. The desktop `EvidencePanel` imports other programs'
   results and does not show CloneOne's own evidence level.
5. and 6. These are judgements about direction, not findings.

The scores in section 2 are the auditor's opinion and are kept as received.
They do not reflect measured weak spots such as test coverage of the
Streamlit interface or lint debt.

---

*The audit as received follows. Its text is unchanged.*

---

# CloneOne External Audit — 21 December 2026

**Repository:** https://github.com/sayed6a/CloneOne  
**Version examined:** 2.21.0 (main branch)  
**Auditor:** Independent review (Grok)  
**Scope:** Code structure, scientific validation posture, security & privacy, documentation quality, distribution readiness, and differentiation potential versus commercial tools (SnapGene, Benchling).  
**Method:** Static inspection of source, tests, documentation, CI workflows, and prior internal audits. No full runtime test suite executed in this review environment.

---

## 1. Repository Identification

CloneOne is a free, advertising-free molecular biology research application for sequence design and annotation, primer design (with local off-target analysis), cloning strategies, plasmid/vector design, expression-host analysis, construct validation, and Sanger verification.

It is distributed as:
- Native desktop applications (macOS and Windows)
- Streamlit web deployment (public beta with intentional restrictions)
- Python package under GPL-3.0-or-later

Key characteristics:
- ~447 Python files
- Clean package under `cloneone/` plus residual top-level legacy tool modules
- Extensive documentation, scientific limits register, and validation status tracking
- CI covering tests, security scanning (Bandit, pip-audit, CodeQL), and builds
- Strong emphasis on explicit scientific evidence levels and known limits

---

## 2. Overall Assessment

**Rating: 8.7 / 10**

| Category                        | Score | Comment |
|---------------------------------|-------|---------|
| Scientific rigor & transparency | 9.5   | Exceptional public validation states and limits documentation |
| Security & privacy              | 9.0   | Clean, well-documented, minimal attack surface |
| Code quality & architecture     | 8.5   | Solid core; some legacy surface remains |
| Documentation & process         | 9.5   | High-quality self-audits and provenance tracking |
| Completeness / readiness        | 7.5   | Still Alpha; code-signing and independent review outstanding |
| Usability / polish              | 8.0   | Functional; desktop experience still maturing |

CloneOne is already one of the more carefully engineered and scientifically transparent open-source tools in molecular design. Residual gaps are primarily maturity and distribution items rather than fundamental defects.

---

## 3. Strengths

### Scientific transparency
- `VALIDATION_STATUS.md` classifies every public tool by evidence strength (`externally-anchored`, `cross-checked`, `delegated`, `internally-tested`, `declared-heuristic`, `review-required`).
- External anchors include NCBI GenBank translations and genetic codes, published pBR322/pUC19 restriction maps, UniProt molecular weights, Gill & von Hippel extinction coefficients, SantaLucia thermodynamics, and mfold-published tRNA-Phe folding.
- Deliberate scientific limits are registered in `docs/SCIENTIFIC_LIMITS.md` and held by tests.
- Results are consistently caveated as in-silico research aids requiring experimental verification.

### Security and privacy
- No secrets, credentials, real sequences, or personal data found in the tree or recent history.
- Subprocess use is list-form only with resource limits; no `shell=True`, `eval`/`exec`, or unsafe deserialization of untrusted data.
- Path sanitization before filesystem operations.
- Public beta: no intentional persistence of user sequences, strict upload limits, concurrency gates, short session expiry, minimal anonymous telemetry.
- Desktop applications open no listening ports; the only optional outbound request is a bounded NCBI Taxonomy lookup carrying no sequence data.
- Bandit configuration is thoughtful and documented.

### Documentation and process culture
- Multiple dated internal audits exist.
- Provenance of scientific parameter tables and assets is tracked.
- Privacy, security, terms, trademarks, and third-party notices are present and detailed.
- CI enforces tests, dependency consistency, and security scans.

### Architecture awareness
- Clear separation between public beta constraints and the desktop library model.
- Shared services for sequence I/O, hosts, evidence contracts, and keyword matching (recently hardened).
- Explicit handling of RNA vs CDS workflows and host/recipient hierarchy.

---

## 4. Residual Risks and Improvement Areas

### Distribution readiness
- Desktop builds are ad-hoc signed (macOS) or unsigned (Windows). Proper Developer ID signing and Apple notarization remain outstanding.
- SHA256SUMS are produced, but code-signing is the stronger trust signal.

### Independent scientific review
- Several tools (especially CRISPR guide finder) are marked `review-required`.
- Codon optimization is correctly labelled a declared heuristic.
- External qualified review of the higher-stakes methods has not yet occurred.

### Scientific limits (documented, not bugs)
- RNA folding lacks coaxial stacking across a single mismatch and the full measured 2×2 internal-loop table.
- Codon tables are compact heuristics rather than full frequency tables.
- Recombineering uniqueness checks are limited to the loaded record.
- Protein targeting screens are motif-based review candidates, not SignalP/DeepLoc equivalents.
- Instability index remains uncovered by external ground truth.

### Code surface
- Residual top-level legacy `*_tools.py` modules coexist with the cleaner `cloneone/` package. Continued consolidation would reduce long-term maintenance risk.

### Operational / legal items
- Some operator contact and confirmation items in privacy and copyright documents remain marked for the owner.
- LGPL-related third-party packaging position is documented; qualified legal review is still recommended by the project itself.

---

## 5. No Critical Findings

- No hardcoded secrets or credentials.
- No obvious injection vectors in examined paths.
- No evidence of user-sequence persistence or logging in the public interface.
- Scientific over-claims are actively prevented by the validation framework and interface labelling.
- Dependency and static analysis scanning are integrated into CI.

---

## 6. Recommendations (Prioritized)

1. Complete code-signing and notarization for desktop distribution.
2. Seek independent scientific review for tools marked `review-required` (especially CRISPR rules).
3. Continue consolidating legacy top-level modules into the package.
4. Surface validation status and scientific limits inside the live UI and in exports (turn documentation into a daily user advantage).
5. Strengthen the desktop experience as the primary serious tool while keeping the public web beta intentionally limited.
6. Maintain the excellent practice of writing pre-implementation audits and updating `SCIENTIFIC_LIMITS.md` whenever a deliberate gap is introduced or closed.

---

## 7. Differentiation Potential versus SnapGene and Benchling

CloneOne should not attempt to become a full ELN/LIMS platform (Benchling) or solely a polished plasmid-map specialist (SnapGene). Its strongest unique position is:

> Free, local-first molecular design tool that shows its work — every result carries its evidence level, known limits, and the ability to inspect or reproduce the calculation.

Highest-leverage uniqueness moves:
- Bring validation status and limits into the live interface and every export.
- Own radical scientific transparency and explainable design decisions.
- Keep data and computation local by default, with optional user-controlled sharing.
- Provide clean extension points so researchers can audit or add methods.
- Deepen expression-host analysis, RNA workflows, and construct validation with explicit provenance.

These moves convert existing strengths into a clear, defensible identity that neither commercial competitor currently occupies.

---

## 8. Recommendation for Researchers

Yes — researchers should test and evaluate CloneOne, particularly for sequence design, primer work, restriction mapping, protein analysis, and expression construct exploration.

Caveats:
- It remains Alpha software.
- Results require experimental validation.
- Prefer the desktop version for real research sequences.
- Treat CRISPR and declared-heuristic outputs with extra caution until further independent review.

It is already useful for evaluation and daily exploratory work when its current stage and stated limits are respected.

---

**End of audit.**

This document is intended for inclusion in the CloneOne repository (for example under `docs/`) as an external snapshot. It does not replace the project’s own internal audits or the statements in `VALIDATION_STATUS.md` and `SCIENTIFIC_LIMITS.md`.
