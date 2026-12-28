# PXD021538 Computational Audit and XIC Pipeline

**Code release:** v0.1.1 (Windows verified; research prototype)  
**Zenodo version DOI:** [10.5281/zenodo.25723528](https://doi.org/10.5281/zenodo.25723528)  
**Concept DOI (all versions):** [10.5281/zenodo.25723527](https://doi.org/10.5281/zenodo.25723527)  
**Study dataset:** PRIDE Archive accession [PXD021538](https://www.ebi.ac.uk/pride/archive/projects/PXD021538)  
**Primary publication:** Contini et al. (2021), *Top-Down Proteomics of Human Saliva Highlights Anti-inflammatory, Antioxidant, and Antimicrobial Defense Responses in Alzheimer Disease*. [https://doi.org/10.3389/fnins.2021.668852](https://doi.org/10.3389/fnins.2021.668852)

## What this repository contains

This repository contains two related computational components developed for a reproducibility audit of the public proteomics resources associated with PXD021538:

1. **Sample-level XIC analysis pipeline (`reanalysis_pipeline.py`)** — validates a long-format CSV, applies the documented internal-standard correction and TPC normalization to detected observations, preserves non-detected and missing observations as distinct states, produces descriptive summaries and exploratory statistics, and writes QC reports and plots.
2. **Manuscript figure generator (`scripts/generate_figures.py`)** — regenerates four main and two supplementary figures from curated aggregate/derived CSV inputs transcribed from the publication, its supplementary material, and the project's evidence-audit workbook.

The repository also includes a clearly labelled synthetic eight-record CSV for software testing, unit tests, data dictionaries, and Windows CMD helper scripts.

## Important scientific scope

**This release does not contain a participant-level reanalysis of the 35 AD and 35 healthy-control participants.** The individual XIC/TPC table and a validated mapping between spectra, RAW/MSF files, and participant IDs were not available in the audited public package at the time of this release.

The sample-level pipeline has been executed and tested using **synthetic demonstration data only**. The generated numerical output from that demo is not a study result and must not be used in a manuscript, abstract, presentation, or biological interpretation.

The figure CSVs contain published group-level aggregate values and project-derived evidence-audit metadata. They are not raw participant data. Figure 4 uses ratios calculated from rounded published means; it does not calculate new p-values or confidence intervals.

The project-defined evidence grades A–D describe the strength of target-specific identity evidence located in the audited files. They are **not** target-decoy FDR estimates, donor-assignment scores, clinical-validity grades, or diagnostic-performance scores.

## Repository structure

```text
.
├── data/
│   ├── demo/
│   │   └── sample_level_xic_template.csv
│   ├── derived/
│   │   ├── figure_data_56_targets.csv
│   │   ├── figure_data_table1_published_contrasts.csv
│   │   ├── figure_data_tableS4_treatment.csv
│   │   └── figure_data_mass_rt_crosswalk.csv
│   └── source_manifests/
│       └── PXD021538_file_manifest.csv
├── docs/
│   ├── DATA_DICTIONARY.md
│   └── RESEARCH_SCOPE.md
├── figures/
│   └── generated/              # PNG and SVG figure outputs
├── scripts/
│   ├── __init__.py
│   └── generate_figures.py
├── tests/
│   ├── test_pipeline.py
│   └── test_figure_inputs.py
├── FIGURE_REPRODUCIBILITY.md
├── reproduce_all_figures.py
├── reanalysis_pipeline.py
├── requirements.txt
├── run_demo.cmd
├── run_tests.cmd
├── generate_figures.cmd
└── run_all_checks.cmd
```

## Requirements

- Python 3.11 or newer is intended.
- Dependencies are listed in `requirements.txt`: NumPy, pandas, SciPy, and Matplotlib.
- The Windows instructions below use **CMD**, not PowerShell.

## Install on Windows CMD

Open CMD in the extracted repository folder:

```cmd
py -3.14 -m venv .venv
.venv\Scripts\activate.bat
python -m pip install --upgrade pip
pip install -r requirements.txt
```

If the `py -3.14` launcher is not available, use the installed Python launcher version, for example `py -3.13`.

## Run the synthetic software demonstration

```cmd
python reanalysis_pipeline.py --input data\demo\sample_level_xic_template.csv --output-dir results\demo_synthetic
```

Or run:

```cmd
run_demo.cmd
```

Expected behaviour includes an explicit message:

```text
DEMONSTRATION / SYNTHETIC DATA DETECTED — NOT STUDY DATA
```

The output is written to `results\demo_synthetic\`. Inspect `QC_report.txt` before interpreting any output. The demonstration is only a software check.

## Run unit tests

```cmd
python -m unittest discover -s tests -v
```

Or run `run_tests.cmd`.

## Regenerate manuscript figures

```cmd
python reproduce_all_figures.py
```

Or run `generate_figures.cmd`. See `FIGURE_REPRODUCIBILITY.md` for a figure-by-figure map of generator functions, input CSVs, transformations, and scope limitations.

The script validates target counts and grade distribution, checks that stored ratios match published means, rejects duplicate Table S4 analyte/group rows, checks group sizes and RT differences, and preserves ND/ambiguous values as non-numeric. By default, it reads `data\derived\` and writes PNG and SVG outputs to `figures\generated\`. The generated `figure_manifest.csv` records the source CSVs and SHA-256 hashes for each input and output file.

Optional paths:

```cmd
python reproduce_all_figures.py --data-dir data\derived --output-dir figures\regenerated
```

## Run all available checks

```cmd
run_all_checks.cmd
```

This runs the unit tests, the synthetic pipeline demo, and the manuscript figure generator. It does not retrieve PRIDE data or perform patient-level reanalysis.

## XIC normalization implemented by the pipeline

For rows marked `detected`:

```text
correction_factor = leu_expected_area_25uM / leu_measured_area
corrected_xic_area = xic_area * correction_factor
normalized_xic = corrected_xic_area / tpc_ug_ml
normalized_xic_x1e5 = normalized_xic * 100000
```

The expected Leu-enkephalin area at 25 µM must come from the actual calibration/reference response. The software does not infer or manufacture this value. Before real-data use, the study-specific calibration, units, dilution factors, aliquot corrections, and technical-replicate aggregation rule must be verified.

## Missingness and pseudoreplication safeguards

- `detected`, `not_detected`, and `missing` are distinct values.
- Non-detected and missing measurements are not silently converted to zero.
- Primary abundance summaries and tests use detected measurements only; detection frequency is summarized separately.
- A separate zero-imputation sensitivity summary is explicitly labelled as a sensitivity analysis, not as the assumed published analysis.
- The input must contain one row per independent participant and analyte after technical-replicate handling. Duplicate `sample_id + analyte` rows cause the pipeline to stop.
- The pipeline reports both Mann–Whitney and Welch tests; it does not automatically choose a confirmatory test.
- The built-in `n < 5` flag is a conservative software warning, not a universal statistical threshold.

## Data availability and provenance

- Raw study files are not redistributed here. The public dataset is available from PRIDE under accession [PXD021538](https://www.ebi.ac.uk/pride/archive/projects/PXD021538).
- The manuscript's supplementary data are linked by DOI [10.3389/fns.2021.668852.s001](https://doi.org/10.3389/fns.2021.668852.s001).
- The CSVs under `data/derived/` are curated aggregate or audit tables used to regenerate the figures. Source licensing and attribution notes are provided in `DATA_LICENSE.md`. Figure 1 also uses the included 43-record metadata snapshot at `data/source_manifests/PXD021538_file_manifest.csv`. Their individual columns and provenance are described in `docs/DATA_DICTIONARY.md` and `FIGURE_REPRODUCIBILITY.md`. Re-running the figure script reproduces the plots from these curated CSVs; it does not rerun the upstream manual curation from RAW files.
- No participant-level XIC/TPC table, validated MGF-to-donor crosswalk, or final PD 2.2 result package is included.

## Citation

Cite the versioned software release as:

> Golbedagh, M. (2026). *PXD021538 Computational Audit and Sample-Level XIC Pipeline* (Version 0.1.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25723528

For citations that should always resolve to the latest version, use the concept DOI: [10.5281/zenodo.25723527](https://doi.org/10.5281/zenodo.25723527).

The citation metadata are also provided in `CITATION.cff`.

## License

Project-authored software code is released under the MIT License; see `LICENSE`. This license does not relicense the original article, its supplementary material, or PRIDE source data. Review `DATA_LICENSE.md` before redistributing source-derived material.

## Development status

This is a research prototype prepared to document the computational workflow and support future reproducibility work. It is not a validated clinical tool and must not be used for diagnosis or clinical decision-making.
