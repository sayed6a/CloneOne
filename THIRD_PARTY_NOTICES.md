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
interface are references, not bundled data licences. CloneOne 2.19.0 contains no
bundled vector or biological-part sequence database.
