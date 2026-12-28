# Publishing checklist for GitHub and a DOI archive

This release package is prepared as **v0.1.1**. The code is licensed under MIT, and the author-provided Windows/Python 3.14 run completed all 11 tests and regenerated all six figures in PNG and SVG. The package has **not yet been uploaded to GitHub** and has no Zenodo DOI.

## Completed in this package

- [x] MIT license text added for project-authored code.
- [x] Source-data attribution and licensing boundary documented in `DATA_LICENSE.md`.
- [x] `CITATION.cff`, English/Persian README files, version metadata, and checksums updated.
- [x] Windows verification reported by the author documented in `TEST_REPORT.md`.

## Remaining before/after GitHub publication

1. Confirm the final author/contributor list and ORCID metadata in `CITATION.cff`.
2. Before pushing publicly, review the data-provenance notes and retain all source attributions. The public package intentionally excludes the original RAW files, article PDF, and third-party workbooks.
3. Create a **public** empty GitHub repository named `PXD021538-Computational-Audit` under `merajgolbedaghe-ops` (do not initialize it with a README, license, or .gitignore, because those files are already in this package).
4. Push this folder using the Windows CMD commands in `REPOSITORY_SETUP.md`.
5. Check the GitHub Actions workflow and confirm the test job passes on its Python-version matrix.
6. After the public repository is verified, create a version tag `v0.1.1` and archive that exact release with Zenodo (or another DOI-assigning repository).
7. Only after a DOI is assigned, update `CITATION.cff`, the manuscript Code Availability statement, and the README. Do not invent a DOI in advance.
