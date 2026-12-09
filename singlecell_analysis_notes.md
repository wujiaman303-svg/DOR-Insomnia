# Healthy adult ovary single-cell reference analysis

Source: GSE260685; GSM8122365/GSM8122366/GSM8122367; healthy Donor3/Donor4/Donor5.
Before QC: 37407 cells; after QC: 31309 cells; 36591 features.
QC: nFeature >=200 and <8000; mitochondrial fraction <20% where MT- symbols are available. No cells are removed to speed plotting.
Processing: library-size normalization to 10,000, log1p; 2,000 mean-adjusted dispersion HVGs; 30 PCs; kNN k=15; Leiden resolution=0.8; t-SNE and true uwot UMAP (min_dist=0.3) on ALL retained cells; seed 20261207.
No donor integration/batch correction. Donor embedding and cluster/donor composition are supplied for review. Broad marker labels require >=2 canonical markers detected in >=10% of cluster cells, positive standardized expression and score margin >=0.15. Fine automatic labels are retained only for audit. Doublet and ambient RNA correction were not performed.
Cells/genes with missing mitochondrial labels retain NA mitochondrial QC values; such cells are filtered on the remaining declared QC criteria.
All clinical labels remain Healthy_reference. There are no DOR cases, no insomnia cases, and no comorbid subjects in this atlas. No disease differential expression, disease cell-composition test, disease CellChat comparison, or SCENIC claim is produced.
Current gene-set status: 26 of 26 cross-cohort candidates detected; mean log1p(CP10K)
Signature localization measures mean log1p(CP10K) expression of mapped shared genes, without gene-wise z-scaling or control-gene subtraction. Scores are descriptive and platform-specific.
LR panel: donor-balanced average expression products for a restricted canonical candidate list. These are not interaction probabilities, evidence of ligand binding, CellChat results, or disease-specific changes; receptor complexes/cofactors are not modelled.
Plots: categorical colors matched to the supplied article reference, grey-purple-blue expression gradient, Helvetica, editable PDF/SVG and 600 dpi PNG/TIFF; numerical source TSVs accompany each quantitative panel.
Statistical units: three healthy donors for donor summaries; cells are nested observations. No p values or multiplicity claims are used in these reference panels.
Source-data files: singlecell_cell_qc.tsv, singlecell_qc_by_donor.tsv, singlecell_annotations.tsv, singlecell_marker_dotplot_source.tsv, singlecell_celltype_composition_by_donor.tsv, singlecell_shared_score_by_donor_celltype.tsv when available, singlecell_exploratory_lr_expression_products.tsv.
No histology, scale bars or image manipulation apply to these embedding/reference figures.
