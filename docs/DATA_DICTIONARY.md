# Data dictionary and provenance

All paths below are relative to the repository root.

## 1. `data/demo/sample_level_xic_template.csv`

An eight-row synthetic demonstration dataset for exercising the XIC pipeline. Sample IDs begin with `SYN_`, and run IDs contain `demo`, allowing the pipeline to flag the input as synthetic.

Required fields:

- `sample_id`: synthetic participant label (not a real donor ID).
- `group`: `AD` or `HC`.
- `analyte`: synthetic demonstration analyte label.
- `detection_status`: `detected`, `not_detected`, or `missing`.
- `xic_area`: measured XIC area for detected observations.
- `leu_measured_area`: measured internal-standard area.
- `leu_expected_area_25uM`: synthetic expected reference response at 25 µM.
- `tpc_ug_ml`: synthetic total protein concentration in µg/mL.
- Other fields document treatment/run/instrument/acquisition metadata in the synthetic example.

**Do not use the example CSV or any output generated from it as biological study data.**

## 2. `data/derived/figure_data_56_targets.csv`

A curated 56-row table corresponding to the targets listed in Supplementary Table S2. Evidence grades A–D and annotations/caveats are project-derived audit metadata. The grades are not FDR or clinical-validity estimates.

## 3. `data/derived/figure_data_table1_published_contrasts.csv`

24 Table 1 rows for which both AD and HC published mean values were numeric and a descriptive AD/HC mean ratio could be computed. Values are transcribed from the published group summaries. Ratios are computed from rounded group means. No participant-level values are included, and no new inferential tests are run.

The S100A8-SNO row is not included in the ratio table because the HC outcome is reported as not detected, not as a numeric zero.

## 4. `data/derived/figure_data_tableS4_treatment.csv`

52 rows representing 13 analytes × 4 groups (G1, G2, G3, HC). Values are transcribed from Supplementary Table S4 / the published correction where applicable. `source_status` distinguishes numeric values, reported non-detection (`ND`), and ambiguous source text. The ambiguous S100A9(S) HC value is not converted into a guessed number.

Group sizes are G1 n=19, G2 n=8, G3 n=8, and HC n=34 as reported in the source.

## 5. `data/derived/figure_data_mass_rt_crosswalk.csv`

Seven workbook-to-Supplementary Table S2 comparisons. Differences are defined as workbook minus S2. The values describe selected precursor-mass and retention-time comparisons; they do not prove acquisition equivalence, sequence identity, PTM localization, or donor assignment.

## Primary sources

- Contini et al. (2021), primary article: https://doi.org/10.3389/fnins.2021.668852
- Supplementary data: https://doi.org/10.3389/fnins.2021.668852.s001
- PRIDE Archive project PXD021538: https://www.ebi.ac.uk/pride/archive/projects/PXD021538
- Corrigendum: https://doi.org/10.3389/fnins.2021.743596

## Files intentionally not included

No RAW/thermo files, donor-level XIC/TPC table, personal identifiers, or guessed sample mapping are included in this repository.


## 6. `data/source_manifests/PXD021538_file_manifest.csv`

A 43-record snapshot of the public PRIDE project file manifest. It is used by Figure 1 to report the audited project file count. The file contains metadata only (file name, category, size, source checksum where supplied, public location and publication timestamp); it does not contain the underlying RAW data.
