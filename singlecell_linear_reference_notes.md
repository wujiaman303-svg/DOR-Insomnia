# Linear single-cell reference for exploratory NNLS projection
Reference is genes × cell types; marker_genes is the union of top30 specificity genes/type.
Per-cell UMI counts are divided by library size and multiplied by10,000, averaged within donor×type, then averaged equally across donors contributing that type.
When singlecell_broad_annotation.tsv is available, its conservative four-lineage labels are used by cellID for the main reference; original fine labels remain only as unvalidated audit profiles in fine_reference. Without this table, Macrophage/B_cell/Mast/T_NK labels collapse to Immune.
Uncertain identity labels, types with <30 total cells, and types represented by <2 donors are excluded from the NNLS reference; all type counts and explicit reasons are saved.
Markers exclude RPL/RPS/MT- genes, require mean CP10K>=0.1 and donor-balanced detection>=5%, and rank by log2[(type+0.01)/(mean of other types+0.01)].
The atlas contains healthy donors only. Marker labels are provisional. Cross-platform projection weights are expression resemblance coefficients and are not calibrated biological cell fractions.
