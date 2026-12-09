# Healthy ovarian reference TF–candidate coexpression
All31,309 QC-retained healthy reference cells and all three donors are analyzed, including the Unresolved broad group. No observation subsampling is used.
Targets: the26 genes in shared_GC_insomnia.tsv, discovered from independent DOR-granulosa and insomnia-PBMC cohorts. They do not constitute within-person comorbidity evidence.
Candidate TFs: SREBF1, SREBF2, NR1H3, PPARA, RELA, FOS, IRF9, ESR1, GATA4, NR5A1, FOXP1, WT1
Per donor and per gene, regress log1p(CP10K) expression on broad cell-type indicators and log1p(total library size), using all cells of that donor. Pearson correlations compare TF and target residuals within each donor.
Each donor receives equal weight: reported coexpression is the unweighted median of its three donor-specific Pearson correlations. The donor is the biological unit; there are no correlation pvalues, significance tests, or cell-level inference.
Pair eligibility requires both TF and target detection in >=10% of all retained cells. Unmapped and low-detection genes remain in the coverage audit; self pairs are excluded from module construction and greyed in the heatmap.
A descriptive module edge requires |median correlation|>=0.15 and the same nonzero sign in all three finite donor correlations. A signed module score is generated only when >=3 targets meet that rule for the same TF. It is the mean of signed donor-standardized residual target expressions. No unsupported module is forced.
Eligible descriptive module edges: 0 ; modules with >=3targets: 0
These are reference coexpression associations, not binding-site evidence, motif-pruned regulons, SCENIC, AUCell activity, a disease regulatory network, or causal transcriptional regulation. Broad annotation, ambient RNA, dropouts and donor variation can affect the associations.
Outputs include complete donor correlations and pair summaries, all gene-coverage rules, heatmap source values, and module score tables (empty with headers if no modules). R produces PDF, SVG and PNG in the supplied palette.
