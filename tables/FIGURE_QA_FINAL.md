# Final figure QA

All charts were rendered in R. The two provided manuscripts supplied analysis/visual references only; their figures and observations were not reused as DOR evidence.

- Single-cell: all37,407 deposited cells entered QC;31,309 retained,21 clusters; conservative marker review assigns four broad lineages and retains7,693 unresolved cells. True UMAP and t-SNE are labelled correctly; no cell subsampling for plotting.
- Spatial: all111,917 nonzero tissue bins retained in candidate-expression maps. Bin50 at500nm pitch=25um. Native coordinates and common colour scale used; no invented H&E overlay. GEF conversion retained193,418,645 totalUMIs.
- NNLS: coverage eligibility59,762/39,717 bins;0 adequate fits at relative residual<=0.5 after excluding zero target vectors. Median residual0.970/0.973; maps explicitly mark poor fit.
- Protein network:26 input nodes retained including isolates;functional5edges andphysical1edge.19 enriched terms against11,170 mapped common-background proteins;related terms share genes.
- Regulatory:312TF-target pairs,63detection-eligible,0retained links and0modules. No SCENIC or causal binding claim.
- Actual PDF files use editable Helvetica text and SVG files have text nodes. The static skill validator requests cairo_pdf, but local Cairo shared libraries are unavailable; basePDF+svglite was tested and used. Spatial exports are in the sourced style.R helper, which a single-file regex check does not follow. These limitations of the checker are documented in evidence/final_analysis_QA.json.
- Every panel is backed by source TSVs. Disease p values are not computed from healthy cells/spatial bins. Single-cell graphics include600dpiPNG/TIFF; other PNGs300dpi with vectorPDF/SVG for publication assembly.

Visual inspection covered final single-cell lineage and candidate maps, spatial expression and NNLS diagnostic, all3validation figures, allPPIfigures and regulatory heatmap. Full DOCX was separately rendered and checked page by page.
