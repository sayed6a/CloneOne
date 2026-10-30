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

## CloneOne for Mac (optional `desktop` and `macos-build` extras)

The Mac app (`cloneone-desktop`, `CloneOne.app`) adds these components. The web
deployment does not install them.

| Component | Constraint | Licence family / notice |
|---|---|---|
| PySide6 / Qt for Python (`PySide6`, `PySide6_Essentials`, `PySide6_Addons`, `shiboken6`) | `==6.11.3` | GNU LGPL v3 (Qt community edition); the app bundle is built in one-folder mode so the Qt libraries stay separate and replaceable |
| Qt WebEngine (inside PySide6 Addons) | as above | LGPL v3, with Chromium components under BSD-style and other open-source licences listed by Qt in its WebEngine third-party notices |
| PyInstaller | `==6.22.3` (build only) | GNU GPL v2 with the PyInstaller bootloader exception, which allows the bundled bootloader in applications under any licence |
| pytest-qt | `==4.5.0` (development only) | MIT |

The `CloneOne.app` built by `tools/build_macos_app.py` is ad-hoc signed for the
owner's Mac only. It bundles every runtime dependency above, including
primer3-py (GPL v2). Before the app is shared beyond the owner, obtain a
qualified licence review covering GPL, LGPL and Chromium obligations, and add a
Developer ID signature and Apple notarization.

## Offline interface translation

German and Chinese catalogues were built with OPUS-MT models and curated corrections. Model weights are not distributed. Upstream attribution, conversion revisions, licences and review scope are recorded in [UI translation provenance](docs/UI_TRANSLATION_PROVENANCE.md). The build-only CTranslate2 and SentencePiece packages are not production dependencies.
