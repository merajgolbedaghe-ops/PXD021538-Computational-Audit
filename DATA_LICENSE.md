# Data provenance, attribution, and licensing notes

This repository separates the license for project-authored software from the rights and attribution requirements of source materials.

## Project-authored code

The MIT License in [`LICENSE`](LICENSE) applies to the project-authored code. It does not grant rights over third-party source materials.

## Article-derived material

The primary source article by Contini et al. (2021) states that it is distributed under the Creative Commons Attribution (CC BY) license. Reuse must credit the original authors and cite the publication. The article's supplementary record is identified by DOI `10.3389/fnins.2021.668852.s001`; the supplement is associated with a CC BY 4.0 rights record.

Citation:

Contini C, Olianas A, Serrao S, Deriu C, Iavarone F, Boroumand M, Bizzarro A, Lauria A, Faa G, Castagnola M, Messana I, Manconi B, Masullo C, Cabras T. (2021). *Top-Down Proteomics of Human Saliva Highlights Anti-inflammatory, Antioxidant, and Antimicrobial Defense Responses in Alzheimer Disease*. Frontiers in Neuroscience, 15, 668852. https://doi.org/10.3389/fnins.2021.668852

## PRIDE metadata and dataset

PRIDE's published licensing notice states that CC0 terms apply to datasets submitted from June 2018 onward, while the exact license for an individual accession should be checked in that accession's metadata. This code release includes a metadata manifest snapshot, not the original RAW files or the full PRIDE dataset. The manifest is supplied for provenance and audit traceability; it does not replace the original accession record or its license metadata.

PRIDE accession: [PXD021538](https://www.ebi.ac.uk/pride/archive/projects/PXD021538).

## Curated CSV files

The CSVs in `data/derived/` contain curated group-level values, crosswalks, and project-defined evidence-audit fields used to regenerate the figures. Their source publications and the limits of each transformation are documented in [`FIGURE_REPRODUCIBILITY.md`](FIGURE_REPRODUCIBILITY.md) and [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md).

The MIT license should not be interpreted as changing the rights in the source article, supplementary material, or PRIDE records. Users should retain the source citations and verify the applicable source terms when redistributing extracted or transformed material.
