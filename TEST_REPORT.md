# Test report — code package v0.1.1-candidate2

Date: 2026-12-28

## Automated checks in the packaging environment

- Python: 3.13.5 (Linux x86_64)
- NumPy: 2.3.5
- pandas: 2.2.3
- Matplotlib: 3.10.8
- Unit tests: 11 passed, 0 failed
- Sample-level pipeline smoke test: completed successfully and explicitly classified the bundled input as synthetic demonstration data
- Figure generation: six figures successfully generated in both PNG and SVG formats (12 files total)
- Figure-by-figure and PNG/SVG progress messages verified in the console output
- Figure manifest: generated with source-input SHA-256 hashes and output-file SHA-256 hashes

## Windows CMD verification reported by the author

The author ran `run_all_checks.cmd` from the `v0.1.1_candidate2` folder on Windows using Python 3.14. The user-provided console log records:

- Dependency installation completed successfully (CPython 3.14-compatible wheels).
- All 11 unit tests passed (11 passed, 0 failed).
- The synthetic sample-level demonstration completed and explicitly reported `DEMONSTRATION / SYNTHETIC DATA DETECTED — NOT STUDY DATA`.
- Figure generation completed for all six figures: Figure 1, Figure 2, Figure 3, Figure 4, Figure S1, and Figure S2.
- Both PNG and SVG files were saved for every figure (12 output files total).
- The script reported the expected curated input counts: 56 targets (A=29, B=25, C=1, D=1), 24 Table 1 contrasts, 52 Table S4 rows, and seven mass/RT crosswalk entries.
- The command ended with `All available code checks completed.`

This Windows result is documented from the console log supplied by the author. The package does not contain a direct machine-generated attestation from the author's computer.

## Test coverage summary

- Internal-standard correction and TPC normalization formula
- Separation of `not_detected` and `missing` values (no silent zero imputation)
- Rejection of duplicate participant–analyte records
- Synthetic-data labelling
- Low detected sample-size warning
- Expected row counts and evidence-grade distribution in curated figure inputs
- Verification that Table 1 mean ratios match the ratio recalculated from published means
- Rejection of duplicate Table S4 analyte/group rows
- Verification of Table S4 non-detection and ambiguous-value handling
- Verification that mass/RT crosswalk retention-time differences match their source columns

## Important scientific qualification

These checks establish that the code and packaged figure generator execute in the tested environments. They do **not** establish a participant-level reanalysis of the AD/HC cohort or independent reproduction of the original proteomics search workflow.

The synthetic XIC pipeline smoke test is a software test only; it is not an analysis of the AD/HC study cohort. Reproducing the six figures reproduces the visualizations from the included curated CSV tables; it does not rerun the upstream manual curation from the original RAW files.
