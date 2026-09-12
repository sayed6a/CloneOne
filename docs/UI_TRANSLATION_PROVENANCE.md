# Interface translation provenance

CloneOne ships local English, German (`de`) and Simplified Chinese (`zh`) interface text. User sequences, names and uploaded content are not sent to a translation API. Stable widget keys, selected host values and scientific result schemas remain unchanged by the display language.

The language dropdown is rendered once in the upper-right application shell, outside forms and fragments. Its existing `cloneone_language` key is written by Streamlit before a full script rerun; no browser reload or client-side word replacement is used. The separate workbench launcher reuses the same renderer.

The 11 September 2026 GUI revision corrects 12 German and 19 Chinese enzyme-name entries in the shipped catalogues and `ui_curated.json`. Restriction-enzyme identifiers must remain literal (for example, NheI and NdeI must be distinct). Tests cover all current enzyme identifiers in both languages; rebuilding catalogues retains the curated corrections.

## Build sources

The initial German and Chinese catalogues were generated offline with OPUS-MT encoder/decoder models using CTranslate2 and SentencePiece. Model weights and those build-only dependencies are **not** part of the CloneOne distribution or runtime requirements.

| Language | Upstream model | CTranslate2 conversion used for the build | Conversion revision |
|---|---|---|---|
| German | [Helsinki-NLP/opus-mt-en-de](https://huggingface.co/Helsinki-NLP/opus-mt-en-de) | [gaudi/opus-mt-en-de-ctranslate2](https://huggingface.co/gaudi/opus-mt-en-de-ctranslate2) | `3998844c0d44ff2aa5aaf5a1cf8365b6eb4fd783` |
| Chinese | [Helsinki-NLP/opus-mt-en-zh](https://huggingface.co/Helsinki-NLP/opus-mt-en-zh) | [gaudi/opus-mt-en-zh-ctranslate2](https://huggingface.co/gaudi/opus-mt-en-zh-ctranslate2) | `dcd22168f08b99dd34c62bc2195e31dc2f04e90b` |

The upstream model cards identify the OPUS-MT model lineage and CC BY 4.0 licensing. Their attribution is retained here; no model licence is represented as replacing CloneOne's source licence. CTranslate2 has its own [project documentation and licence](https://github.com/OpenNMT/CTranslate2), and SentencePiece has its own [project documentation and licence](https://github.com/google/sentencepiece).

## Review and reproducibility

`scripts/build_ui_catalogues.py` extracts source presentation strings, keeps dynamic placeholders and Markdown headings/list structure, and writes `cloneone/data/ui_de.json` and `ui_zh.json`. `ui_curated.json` overrides core navigation, host/input labels and key scientific warnings. Recurring biological terminology errors are corrected during the build. For example, biological expression must not become a mathematical expression or a computer host.

The catalogue is machine-assisted. Long educational passages have not had complete professional bilingual review. Missing entries fall back to English. This limitation is stated in the update notes; English remains available at any time. Report formats retain their established English field names for reproducibility.

To rebuild in a separate development environment, provide the pinned conversion files under `MODEL_ROOT/de/` and `MODEL_ROOT/zh/`, install CTranslate2 and SentencePiece there, and run:

```bash
python scripts/build_ui_catalogues.py MODEL_ROOT
```

Never run this builder on user inputs or add model downloads to the production application's request path. Review new translations and add corrections to the curated file before distribution. Regression tests check language persistence, canonical host values and preservation of inserted user text, including strings that resemble template placeholders.
