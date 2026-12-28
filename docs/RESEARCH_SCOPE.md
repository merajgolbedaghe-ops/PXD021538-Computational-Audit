# Research scope and interpretation limits

## Intended contribution

The project documents a computational audit of public MS/MS/proteoform annotation evidence associated with PRIDE PXD021538, cross-referencing 56 Supplementary Table S2 targets with published aggregate outcomes and audited annotation files. It also provides a reusable Python prototype for future participant-level XIC analysis if suitable source data become available.

## What has been performed

- Retrieved and checksum-verified the public PRIDE project manifest (43 file records).
- Audited seven manual annotation workbook sources and prior annotated HTML/MGF/ProtXML materials.
- Cross-referenced 56 Supplementary Table S2 targets against available annotation and published outcome evidence.
- Assigned project-defined A–D identity-evidence grades: A=29, B=25, C=1, D=1.
- Transcribed published aggregate values for descriptive figure generation.
- Implemented and unit-tested a sample-level XIC pipeline using synthetic demonstration data.

## What has not been performed

- No independent reanalysis of participant-level XIC/TPC measurements.
- No validated mapping from MGF FileID to MSF/RAW file to SDRF participant.
- No independent reconstruction of the published target-decoy FDR from the supplied XML exports.
- No diagnostic classifier, predictive model, or clinical performance analysis.
- No longitudinal stability analysis.

## Critical statistical boundary

The group mean ratios visualized in the manuscript are descriptive ratios of rounded published means. They are not individual-level effect estimates, confidence intervals, or newly calculated p-values. The treatment subgroup comparisons are observational and may be confounded by age and disease severity.

## Evidence grade boundary

A–D grades are operational labels defined for this project to summarize support for target identity within the audited public files. They do not measure FDR, donor assignment, abundance reproducibility, biological validity, or clinical utility.

## Requirements before real-data analysis

At minimum, a real sample-level input requires verified sample identifiers and group labels, one independent participant per row and analyte after documented technical-replicate handling, raw XIC area, measured internal-standard area, calibrated expected internal-standard response, TPC in verified units, and a documented detection/missingness rule. A sample-to-run/proteoform mapping and the exact acquisition/processing provenance are also needed.
