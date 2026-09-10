# Third-party software notices

CloneOne depends on third-party software. Each component remains governed by its
own licence. Pinning or listing a package here does not replace the licence text
supplied by that package or its upstream project.

| Component | Current project constraint | Licence family / notice |
|---|---|---|
| Streamlit | `1.62.0` | Apache License 2.0 |
| Biopython | `>=1.83` | Biopython License Agreement |
| sgffp | `>=0.21,<0.22` | MIT |
| pandas | `>=2.2` | BSD 3-Clause |
| primer3-py and Primer3 | `>=2.0.3` | GNU GPL v2; distribution and combined-work obligations require qualified review |
| ReportLab | `>=4.2` | BSD-style |
| XlsxWriter | `>=3.2` | BSD 2-Clause |
| Pillow | `>=10.0` | HPND/MIT-CMU-style project licence |
| NumPy | `>=1.26` | BSD 3-Clause, with separately licensed bundled components |

The private-repository deployment plan does not publish a CloneOne source or
binary package. The tag workflow verifies the private deployment source but does
not create a source archive. Before any future distribution, generate a complete
dependency inventory, preserve required notices and obtain qualified review of
GPL and other licence obligations.

Scientific publications, data services and external databases cited in the
interface are references, not bundled data licences. CloneOne 1.3.1 contains no
bundled vector or biological-part sequence database.

## Dependencies added by the input/host revision

- Requests (`>=2.31`): Apache License 2.0; used for explicit name-only taxonomy lookup.
- defusedxml (`>=0.7`): Python Software Foundation License; parses taxonomy XML defensively.
- The committed `uv.lock` records exact dependency versions for the prepared build.

## Offline interface translation

German and Chinese catalogues were built with OPUS-MT models and curated corrections. Model weights are not distributed. Upstream attribution, conversion revisions, licences and review scope are recorded in [UI translation provenance](docs/UI_TRANSLATION_PROVENANCE.md). The build-only CTranslate2 and SentencePiece packages are not production dependencies.
