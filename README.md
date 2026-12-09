# Analysis code: DOR and sleep disturbance transcriptomics

This repository contains the analysis code, result tables and figures for the study
"Tissue-stratified transcriptomic exploration of diminished ovarian reserve and sleep
disturbance identifies sterol-associated candidates in granulosa cells".

## Scope

- `R/` — R analysis scripts (bulk differential expression, validation, single-cell
  reference mapping, spatial transcriptomics, protein-network and enrichment analysis),
  plotting style and recorded package versions (`R/package_versions.tsv`).
- `scripts/` — Python downloaders for public GEO/STRING inputs and GEF-to-bin conversion.
- `tables/` — complete result tables, including full tested-gene statistics, sample
  manifests, design matrices, candidate lists and quality-control outputs.
- `figures/` — R-generated figures. PDF and SVG retain editable vector text; PNG and
  TIFF are previews.
- `*.tsv` manifests — source URLs and SHA256 checksums for raw data and sample metadata.

## Data availability

Raw expression data are retrieved from GEO and are **not** included in this repository.
The `data_download_manifest.tsv` file lists source URLs and SHA256 checksums for all
required inputs. Restore them with:

```sh
python3 scripts/download_core_data.py
```

This script verifies downloaded files against the manifest and stops if a checksum
mismatch occurs. Extra reference downloads and spatial GEF conversion are documented in
the original Chinese README; the corresponding scripts are in `scripts/`.

## Reproducing the analysis

Install the R packages listed in `R/00_dependencies.R`, then run:

```sh
export DOR_R_LIB="$PWD/.Rlib"
Rscript R/00_dependencies.R --install
sh run_analysis.sh
```

`run_analysis.sh` runs the modules in order. Step-by-step commands and notes on cached
intermediate files are documented in the original README. Package versions actually
used are recorded in `R/package_versions.tsv` and in per-module `sessionInfo` output.

## Licence and citation

Code is released under the MIT licence (see `LICENSE`). Please cite this repository
using the metadata in `CITATION.cff`. The archived DOI gives a permanent snapshot of
the exact code version used for the manuscript.

## Notes

This is a secondary analysis of publicly deposited datasets. No new human participants
were recruited. Negative findings (notably the absence of differentially expressed
genes in the DOR blood comparison) are retained deliberately. Cross-cohort direction
concordance does not establish within-person comorbidity or causality.
