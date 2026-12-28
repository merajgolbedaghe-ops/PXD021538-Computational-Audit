# Figure-by-figure reproducibility guide

This document describes exactly which script and curated input file(s) are used to regenerate each manuscript figure in this release.

## Reproduce all figures

From the repository root, using Windows CMD or a terminal:

```text
python -m pip install -r requirements.txt
python reproduce_all_figures.py
```

The script writes six figures in both PNG (300 dpi) and SVG formats to `figures/generated/`, and writes `figure_manifest.csv` in the same directory. The manifest records the figure identifier, generator function, source CSV filename(s), SHA-256 hashes of those inputs, output filename/format, and SHA-256 hash of each output.

To write the generated files to a separate directory:

```text
python reproduce_all_figures.py --output-dir figures/reproduced_review
```

To use a different copy of the curated input tables:

```text
python reproduce_all_figures.py --data-dir path/to/derived_csvs --output-dir figures/reproduced_review
```

## Figure input and transformation map

| Figure | Generator function | Input file(s) | Transformation / plotted content |
|---|---|---|---|
| Figure 1 | `figure_1_workflow` | `data/source_manifests/PXD021538_file_manifest.csv` | Draws the public-data audit workflow and uses the 43-row manifest snapshot to show the file-record count. The remaining elements are an explanatory schematic, not a quantitative result. |
| Figure 2 | `figure_2_grades` | `data/derived/figure_data_56_targets.csv` | Counts the 56 Supplementary Table S2 target entries by project-defined evidence grade (A–D), and displays the percentage of all 56 targets in each grade. |
| Figure 3 | `figure_3_family_matrix` | `data/derived/figure_data_56_targets.csv` | Cross-tabulates `protein_family` by `evidence_grade`; each cell is a count of S2 target entries, not spectra, annotation panels, or participants. |
| Figure 4 | `figure_4_table1` | `data/derived/figure_data_table1_published_contrasts.csv` | Recalculates AD/HC ratios from the rounded published group means and plots the 24 outcomes for which both means are numeric. The S100A8-SNO outcome is excluded because the HC value is reported as not detected, not as a numeric zero. Published significance labels are displayed as reported; no new p-values are calculated. |
| Figure S1 | `figure_s1_treatment` | `data/derived/figure_data_tableS4_treatment.csv` | Displays published Table S4 means across G1, G2, G3, and HC using a logarithmic colour scale. Detection counts are printed in cells. `ND` and ambiguous source text remain non-numeric and are not imputed. |
| Figure S2 | `figure_s2_mass_rt` | `data/derived/figure_data_mass_rt_crosswalk.csv` | Plots the recorded workbook-minus-S2 retention-time difference against the recorded precursor-mass difference in ppm for seven crosswalked target entries. Identical coordinates are grouped and labelled. |

## Source manifest

`data/source_manifests/PXD021538_file_manifest.csv` is the 43-record PRIDE manifest snapshot used by Figure 1. It records file names, categories, sizes, checksums when supplied by the source, public locations, and publication timestamp. It is a metadata inventory, not the underlying RAW data.

## Curated input table provenance

### `figure_data_56_targets.csv`

Contains the 56 target entries corresponding to Supplementary Table S2. `evidence_grade`, `protein_family`, the evidence descriptions, and caveats are project-derived audit fields. The A–D rubric is qualitative and operational for this audit:

- **A:** strong target-specific identity support located in the audited evidence set, with any remaining limitations retained in the row-level caveats.
- **B:** qualified target-specific support, with one or more material caveats affecting the certainty of the match or modification assignment.
- **C:** partial or candidate-level support with sparse or incomplete target-specific evidence.
- **D:** no direct target annotation was located in the audited manual-annotation set. This does not mean the target was absent from the original study or from all files.

These categories describe identity evidence only. They are not target-decoy FDR estimates, donor-assignment scores, abundance-reproducibility ratings, clinical-validity grades, or diagnostic-performance scores.

### `figure_data_table1_published_contrasts.csv`

Contains 24 Table 1 outcomes with numeric AD and HC means. The ratio is recomputed as:

```text
AD_over_HC_mean_ratio = AD_mean_XIC_x1e5 / HC_mean_XIC_x1e5
```

The source means are rounded group-level values published in the article. The ratios are descriptive and must not be interpreted as participant-level effect estimates. No confidence intervals or new inferential tests are produced by Figure 4.

### `figure_data_tableS4_treatment.csv`

Contains 13 analytes across four groups (52 rows). Values are transcribed from Supplementary Table S4, using the corrected supplementary record where applicable. Group sizes are G1 n=19, G2 n=8, G3 n=8, and HC n=34. Two `ND` entries and one ambiguous HC entry for S100A9(S) total are kept as non-numeric. The Cystatin B total HC value is retained as printed in S4 despite its inconsistency with Table 1; the figure footnote flags this.

Treatment-group differences are observational and may be confounded by age and disease severity. The heatmap is descriptive and does not establish a treatment effect.

### `figure_data_mass_rt_crosswalk.csv`

Contains seven curated comparisons between annotation-workbook entries and Supplementary Table S2. The retention-time difference is defined as `workbook_RT_min - S2_RT_min`. The mass differences are provided in the CSV as curated crosswalk values. These comparisons do not prove acquisition equivalence, sequence identity, PTM localization, or donor assignment.

## Scope and reproducibility boundary

The figure generator starts from the four curated CSV input tables above. It does **not** parse the original PRIDE RAW files, reconstruct the original search-engine workflow, infer participant identities, or recreate patient-level XIC/TPC data. Re-running the figure script reproduces the visualizations from the supplied curated tables; it does not independently reproduce the upstream manual curation or the original proteomics experiment.

The separate sample-level XIC pipeline is a research prototype. Its bundled input is synthetic and is used only for software testing. Synthetic pipeline outputs are not study findings and are not inputs to Figures 1–S2.
