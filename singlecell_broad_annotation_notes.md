# Conservative broad-lineage annotation review
Healthy GSE260685 cells only; unchanged QC cells and Leiden clusters. Fine labels are preserved in singlecell_broad_annotation.tsv.
Panels: Stromal DCN/LUM/COL1A1/COL3A1; vascular endothelial PECAM1/VWF/CLDN5/KDR; lymphatic endothelial CCL21/LYVE1/PROX1/PDPN/MMRN1; smooth muscle ACTA2/TAGLN/MYH11/CNN1; immune PTPRC/LST1/TYROBP/CD3D/NKG7/CD79A.
For each cluster, calculate arithmetic mean linear CP10K and fraction of cells detecting each canonical marker. Standardize log1p(cluster mean CP10K) for each gene across clusters.
A panel is eligible only if >=2 canonical markers are detected in >=10% of cluster cells AND have positive standardized cluster expression; panel mean standardized expression must also be >0.
Select the highest eligible broad score with a margin >=0.15 over the next eligible broad class. Endothelial score is the maximum of separately eligible vascular and lymphatic panel scores; the winning subpanel is audited. Clusters without adequate support/margin remain Unresolved.
These data-derived rules make broad marker-supported labels more conservative than the initial fine labels. They are not a validated supervised classifier and do not establish disease-specific identities, ovarian reserve status, or comorbidity.
No cells are dropped, no disease comparisons are performed, and no weak Granulosa/Epithelial/Theca labels are promoted into definitive biological claims.
