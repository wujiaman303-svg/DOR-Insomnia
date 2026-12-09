#!/bin/sh
set -eu
analysis_root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
export DOR_R_LIB="${DOR_R_LIB:-$analysis_root/.Rlib}"
Rscript "$analysis_root/R/00_dependencies.R"
for analysis_file in 01_bulk.R 03_validation.R 03b_cross_disease_tissue.R 03c_count_sensitivity.R 02_singlecell.R 02c_refine_annotation.R 02_singlecell.R 02b_reference.R 04_spatial.R 04b_spatial_QA.R 06_regulatory.R; do
  Rscript "$analysis_root/R/$analysis_file" "$analysis_root"
done
# STRING responses accompany the frozen 26-gene input. If inputs are changed,
# refresh them with scripts/fetch_string_gc.py then fetch_string_background.py.
Rscript "$analysis_root/R/05_ppi.R" "$analysis_root" 0.7 --gc-cross-disease
