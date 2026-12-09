#!/usr/bin/env Rscript
# Conservative broad-lineage review of healthy ovary reference clusters.
args<-commandArgs(trailingOnly=TRUE)
script_arg<-grep("^--file=",commandArgs(),value=TRUE)
root<-if(length(args)) normalizePath(args[1]) else normalizePath(file.path(dirname(sub("^--file=","",script_arg[1])),".."))
lib<-Sys.getenv("DOR_R_LIB",file.path(dirname(dirname(root)),"work","Rlib"))
if(dir.exists(lib)) .libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages(library(Matrix))
obj<-readRDS(file.path(root,"data","derived","singlecell_counts_lognorm.rds"))
counts<-obj$counts;cells<-obj$cells;rm(obj);invisible(gc())
stopifnot(all(c("cell","cluster","celltype") %in% names(cells)),
          identical(as.character(cells$cell),colnames(counts)))
panels<-list(Stromal=c("DCN","LUM","COL1A1","COL3A1"),
  Vascular_endothelial=c("PECAM1","VWF","CLDN5","KDR"),
  Lymphatic_endothelial=c("CCL21","LYVE1","PROX1","PDPN","MMRN1"),
  Smooth_muscle=c("ACTA2","TAGLN","MYH11","CNN1"),
  Immune=c("PTPRC","LST1","TYROBP","CD3D","NKG7","CD79A"))
genes<-intersect(unique(unlist(panels)),rownames(counts))
library_size<-Matrix::colSums(counts)
x<-counts[genes,,drop=FALSE];rm(counts);invisible(gc())
clusters<-factor(cells$cluster,levels=sort(unique(as.character(cells$cluster))))
n<-as.integer(table(clusters))
w<-Matrix::sparseMatrix(i=seq_len(nrow(cells)),j=as.integer(clusters),
                        x=1/n[as.integer(clusters)],dims=c(nrow(cells),nlevels(clusters)))
wlin<-w
wlin@x<-wlin@x*(10000/pmax(library_size,1))[wlin@i+1L]
linear<-as.matrix(x %*% wlin)
detection<-as.matrix((x>0) %*% w)
rownames(linear)<-rownames(detection)<-genes
colnames(linear)<-colnames(detection)<-levels(clusters)
# Log transform only for across-cluster standardization, not for reference means.
z<-t(scale(t(log1p(linear))))
z[!is.finite(z)]<-0
panel_scores<-sapply(panels,function(g) colMeans(z[intersect(g,genes),,drop=FALSE]))
panel_support<-sapply(panels,function(g) {
  g<-intersect(g,genes)
  colSums(detection[g,,drop=FALSE]>=.10 & z[g,,drop=FALSE]>0)
})
rownames(panel_scores)<-rownames(panel_support)<-levels(clusters)
eligible_scores<-panel_scores
eligible_scores[panel_support<2 | panel_scores<=0]<- -Inf
class_scores<-cbind(Stromal=eligible_scores[,"Stromal"],
                    Endothelial=pmax(eligible_scores[,"Vascular_endothelial"],eligible_scores[,"Lymphatic_endothelial"]),
                    Smooth_muscle=eligible_scores[,"Smooth_muscle"],Immune=eligible_scores[,"Immune"])
rownames(class_scores)<-levels(clusters)
assignment<-apply(class_scores,1,function(s) {
  ord<-order(s,decreasing=TRUE)
  if(!is.finite(s[ord[1]])) return("Unresolved")
  if(is.finite(s[ord[2]]) && s[ord[1]]-s[ord[2]]<.15) return("Unresolved")
  names(s)[ord[1]]
})
winning_panel<-vapply(seq_len(nrow(class_scores)),function(i) {
  ct<-assignment[i]
  if(ct=="Unresolved") return("Unresolved")
  if(ct!="Endothelial") return(ct)
  names(which.max(eligible_scores[i,c("Vascular_endothelial","Lymphatic_endothelial")]))
},character(1))
cluster_audit<-data.frame(cluster=levels(clusters),n_cells=n,
  broad_celltype=unname(assignment),winning_marker_panel=winning_panel,
  panel_scores,panel_support,check.names=FALSE)
names(cluster_audit)<-c("cluster","n_cells","broad_celltype","winning_marker_panel",
                        paste0(colnames(panel_scores),"_score"),paste0(colnames(panel_support),"_n_supported_markers"))
long<-expand.grid(symbol=genes,cluster=levels(clusters),stringsAsFactors=FALSE)
long$linear_CP10K<-as.vector(linear)
long$detection_fraction<-as.vector(detection)
long$standardized_cluster_expression<-as.vector(z)
long$supports_lineage<-long$detection_fraction>=.1 & long$standardized_cluster_expression>0
long$marker_panels<-vapply(long$symbol,function(g) paste(names(panels)[vapply(panels,function(p)g %in% p,logical(1))],collapse=";"),character(1))
result<-data.frame(cell=cells$cell,cluster=as.character(cells$cluster),
  original_fine_celltype=as.character(cells$celltype),
  broad_celltype=unname(assignment[as.character(cells$cluster)]),stringsAsFactors=FALSE)
if("donor" %in% names(cells)) result$donor<-as.character(cells$donor)
tabdir<-file.path(root,"tables")
write_tsv<-function(o,n)write.table(o,file.path(tabdir,n),sep="\t",quote=FALSE,row.names=FALSE)
write_tsv(result,"singlecell_broad_annotation.tsv")
write_tsv(long,"cluster_marker_detection_audit.tsv")
write_tsv(cluster_audit,"singlecell_broad_cluster_annotation_audit.tsv")
crosswalk<-as.data.frame(table(original_fine=result$original_fine_celltype,broad=result$broad_celltype))
names(crosswalk)[3]<-"n_cells"
write_tsv(crosswalk,"singlecell_fine_to_broad_crosswalk.tsv")
summary<-as.data.frame(table(broad_celltype=result$broad_celltype));names(summary)[2]<-"n_cells"
write_tsv(summary,"singlecell_broad_annotation_counts.tsv")
writeLines(c(
  "# Conservative broad-lineage annotation review",
  "Healthy GSE260685 cells only; unchanged QC cells and Leiden clusters. Fine labels are preserved in singlecell_broad_annotation.tsv.",
  "Panels: Stromal DCN/LUM/COL1A1/COL3A1; vascular endothelial PECAM1/VWF/CLDN5/KDR; lymphatic endothelial CCL21/LYVE1/PROX1/PDPN/MMRN1; smooth muscle ACTA2/TAGLN/MYH11/CNN1; immune PTPRC/LST1/TYROBP/CD3D/NKG7/CD79A.",
  "For each cluster, calculate arithmetic mean linear CP10K and fraction of cells detecting each canonical marker. Standardize log1p(cluster mean CP10K) for each gene across clusters.",
  "A panel is eligible only if >=2 canonical markers are detected in >=10% of cluster cells AND have positive standardized cluster expression; panel mean standardized expression must also be >0.",
  "Select the highest eligible broad score with a margin >=0.15 over the next eligible broad class. Endothelial score is the maximum of separately eligible vascular and lymphatic panel scores; the winning subpanel is audited. Clusters without adequate support/margin remain Unresolved.",
  "These data-derived rules make broad marker-supported labels more conservative than the initial fine labels. They are not a validated supervised classifier and do not establish disease-specific identities, ovarian reserve status, or comorbidity.",
  "No cells are dropped, no disease comparisons are performed, and no weak Granulosa/Epithelial/Theca labels are promoted into definitive biological claims."
),file.path(root,"singlecell_broad_annotation_notes.md"))
print(summary)
print(cluster_audit[,c("cluster","n_cells","broad_celltype","winning_marker_panel")])
