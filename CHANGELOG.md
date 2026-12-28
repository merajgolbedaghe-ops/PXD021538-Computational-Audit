# Changelog

## 0.1.1 — 2026-12-28 (Windows verified; prepared for public release)

- Finalized the code license as MIT and added the full `LICENSE` text.
- Added `DATA_LICENSE.md` to distinguish the software license from article-derived content and PRIDE source materials.
- Updated English/Persian README files, citation metadata, version metadata, and publishing instructions.
- Confirmed by the author-provided Windows/Python 3.14 log: 11 tests passed, the synthetic demo was clearly labelled, and all six figures were saved in PNG and SVG formats.
- No analytical formulas or curated figure input values were changed in this licensing/documentation update.

## 0.1.1 candidate 2 — 2026-12-28 (diagnostic rebuild; not yet publicly released)

- Added flushed, figure-by-figure and PNG/SVG save progress messages to make long rendering steps observable on Windows.
- No analytical formulas, curated input data, figure labels, or scientific interpretations were changed.
- Updated the test report after the author-provided Windows/Python 3.14 run completed all 11 tests, the synthetic demo, and all six PNG/SVG figure outputs.
- Corrected a duplicated Figure 1 provenance sentence in the README.


## 0.1.1 candidate — 2026-12-28 (not yet publicly released)

- Added figure-by-figure reproducibility documentation and a single `reproduce_all_figures.py` entry point.
- Added input integrity checks for published mean ratios, unique Table S4 analyte/group rows, group sizes, ND/ambiguous values, and retention-time differences.
- Added source and output SHA-256 hashes to `figure_manifest.csv`.
- Improved Figure S2 annotation placement for overlapping crosswalked forms.
- Expanded figure input tests to cover corrupted ratios, duplicate rows, and mismatched retention-time differences.
- Removed Python bytecode/cache files from the distributable package.

## 0.1.0 — 2026-12-28

- Packaged the v1.1 sample-level XIC pipeline and its unit tests.
- Added a portable figure-generation script that reads local curated CSV files rather than machine-specific absolute paths or a local workbook.
- Added derived aggregate/audit CSV inputs required for the six manuscript figures.
- Added English and Persian instructions, data dictionary, research-scope statement, citation metadata, Windows CMD helper scripts, and GitHub Actions test workflow.
- Explicitly documented that the demo dataset is synthetic and that no participant-level quantitative reanalysis is included.
