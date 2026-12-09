#!/usr/bin/env Rscript
# Build a donor-balanced, LINEAR CP10K healthy-ovary reference for exploratory
# spatial NNLS projection. Does not fit disease effects or claim cell fractions.
args<-commandArgs(trailingOnly=TRUE)
script_arg<-grep("^--file=",commandArgs(),value=TRUE)
root<-if(length(args)) normalizePath(args[1]) else normalizePath(file.path(dirname(sub("^--file=","",script_arg[1])),".."))
lib<-Sys.getenv("DOR_R_LIB",file.path(dirname(dirname(root)),"work","Rlib"))
if(dir.exists(lib)) .libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages(library(Matrix))
cache<-file.path(root,"data","derived","singlecell_counts_lognorm.rds")
if(!file.exists(cache)) stop("Single-cell raw-count cache is not ready: ",cache)
message("Reading parent-generated single-cell counts/metadata cache")
obj<-readRDS(cache)
stopifnot(all(c("counts","cells") %in% names(obj)))
counts<-obj$counts;cells<-obj$cells
rm(obj);invisible(gc())
stopifnot(all(c("cell","donor","celltype") %in% names(cells)),
          identical(colnames(counts),as.character(cells$cell)),
          all(is.finite(counts@x)),all(counts@x>=0),!anyDuplicated(rownames(counts)))
cells$celltype_fine<-as.character(cells$celltype)
cells$celltype_reference<-cells$celltype_fine
broad_path<-file.path(root,"tables","singlecell_broad_annotation.tsv")
if(file.exists(broad_path)) {
  broad<-read.delim(broad_path,stringsAsFactors=FALSE)
  ix<-match(cells$cell,broad$cell)
  stopifnot(!anyNA(ix),!anyDuplicated(broad$cell))
  cells$celltype_reference<-broad$broad_celltype[ix]
  if("original_fine_celltype" %in% names(broad)) cells$celltype_fine<-broad$original_fine_celltype[ix]
  message("Using conservative broad-lineage annotation; original fine labels retained for audit only")
}
cells$celltype_reference[cells$celltype_reference %in%
  c("Macrophage","B_cell","Mast","T_NK","T/NK","Immune")]<-"Immune"
unknown<-c("Unresolved","Uncertain","Unknown","NA","")
minimum_cells<-30L
minimum_donors<-2L

make_profiles<-function(labels) {
  labels<-as.character(labels)
  good<-!is.na(labels)&!is.na(cells$donor)
  pairs<-unique(data.frame(donor=as.character(cells$donor[good]),celltype=labels[good],stringsAsFactors=FALSE))
  pairs$key<-paste(pairs$donor,pairs$celltype,sep="::")
  group<-match(paste(cells$donor,labels,sep="::"),pairs$key)
  group[!good]<-NA_integer_
  sizes<-tabulate(group,nbins=nrow(pairs))
  libsize<-Matrix::colSums(counts)
  use<-which(good & libsize>0)
  # The sparse weighting matrix computes average linear CP10K directly;
  # it does not exponentiate an average of log-normalized values.
  weights<-Matrix::sparseMatrix(i=use,j=group[use],
    x=(10000/libsize[use])/sizes[group[use]],dims=c(ncol(counts),nrow(pairs)))
  donor_profiles<-counts %*% weights
  rownames(donor_profiles)<-rownames(counts);colnames(donor_profiles)<-pairs$key
  pairs$n_cells<-sizes
  types<-unique(pairs$celltype)
  reference<-vapply(types,function(ct) Matrix::rowMeans(donor_profiles[,pairs$celltype==ct,drop=FALSE]),numeric(nrow(counts)))
  rownames(reference)<-rownames(counts);colnames(reference)<-types
  meta<-do.call(rbind,lapply(types,function(ct) {
    d<-pairs[pairs$celltype==ct,,drop=FALSE]
    data.frame(celltype=ct,n_cells=sum(d$n_cells),n_donors=nrow(d),
               min_cells_in_donor=min(d$n_cells),max_cells_in_donor=max(d$n_cells),
               clinical_label="Healthy_reference",stringsAsFactors=FALSE)
  }))
  list(reference=reference,donor_profiles=donor_profiles,donor_metadata=pairs,metadata=meta)
}

message("Computing linear CP10K profiles, with equal weight for each contributing donor")
collapsed<-make_profiles(cells$celltype_reference)
fine<-make_profiles(cells$celltype_fine)
metadata<-collapsed$metadata
metadata$included_in_nnls_reference<-!metadata$celltype %in% unknown &
  metadata$n_cells>=minimum_cells & metadata$n_donors>=minimum_donors
metadata$exclusion_reason<-ifelse(metadata$celltype %in% unknown,"Uncertain cell identity",
  ifelse(metadata$n_cells<minimum_cells,"Fewer than 30 cells",
    ifelse(metadata$n_donors<minimum_donors,"Fewer than two contributing donors","Included")))
reference<-collapsed$reference[,metadata$celltype[metadata$included_in_nnls_reference],drop=FALSE]
stopifnot(ncol(reference)>=2,all(is.finite(reference)),all(reference>=0))

# Donor-balanced mean detection rates improve marker selection over selection
# by average expression alone. This uses the same declared grouping weights.
good<-!is.na(cells$celltype_reference)&!is.na(cells$donor)
pairs<-collapsed$donor_metadata
group<-match(paste(cells$donor,cells$celltype_reference,sep="::"),pairs$key)
use<-which(good)
weights<-Matrix::sparseMatrix(i=use,j=group[use],
  x=1/pairs$n_cells[group[use]],dims=c(ncol(counts),nrow(pairs)))
detected<-counts>0
donor_detection<-detected %*% weights
rm(detected);invisible(gc())
detection<-vapply(colnames(reference),function(ct)
  Matrix::rowMeans(donor_detection[,pairs$celltype==ct,drop=FALSE]),numeric(nrow(counts)))
rownames(detection)<-rownames(counts);colnames(detection)<-colnames(reference)
exclude_gene<-grepl("^(RPL|RPS|MT-)",toupper(rownames(reference)))
marker_table<-do.call(rbind,lapply(colnames(reference),function(ct) {
  other<-rowMeans(reference[,setdiff(colnames(reference),ct),drop=FALSE])
  score<-log2((reference[,ct]+.01)/(other+.01))
  eligible<-which(!exclude_gene & reference[,ct]>=.1 & detection[,ct]>=.05 & score>0)
  eligible<-eligible[order(score[eligible],decreasing=TRUE)]
  chosen<-head(eligible,30L)
  data.frame(celltype=ct,symbol=rownames(reference)[chosen],rank=seq_along(chosen),
             linear_CP10K=reference[chosen,ct],mean_other_CP10K=other[chosen],
             log2_specificity=score[chosen],donor_balanced_detection_fraction=detection[chosen,ct],
             stringsAsFactors=FALSE)
}))
marker_genes<-unique(marker_table$symbol)
stopifnot(length(marker_genes)>0)
destination<-file.path(root,"data","derived","singlecell_linear_reference.rds")
saveRDS(list(reference=reference,marker_genes=marker_genes,marker_table=marker_table,
             metadata=metadata,donor_profiles=collapsed$donor_profiles,
             donor_metadata=collapsed$donor_metadata,fine_reference=fine$reference,
             fine_metadata=fine$metadata,
             units="Donor-balanced arithmetic mean of linear counts per 10,000 library counts",
             source="GSE260685 healthy adult ovary; three donors",
             limitations="Marker annotation is provisional; reference projection is exploratory; NNLS coefficients are not calibrated cell fractions"),
        destination,compress=TRUE)
tabdir<-file.path(root,"tables")
write.table(metadata,file.path(tabdir,"singlecell_nnls_reference_metadata.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(marker_table,file.path(tabdir,"singlecell_nnls_specific_markers.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(collapsed$donor_metadata,file.path(tabdir,"singlecell_nnls_reference_donor_profiles.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
reference_correlations<-cor(log1p(reference[marker_genes,,drop=FALSE]))
write.table(data.frame(celltype=rownames(reference_correlations),reference_correlations,check.names=FALSE),
  file.path(tabdir,"singlecell_nnls_reference_marker_correlations.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(c(
  "# Linear single-cell reference for exploratory NNLS projection",
  "Reference is genes × cell types; marker_genes is the union of top30 specificity genes/type.",
  "Per-cell UMI counts are divided by library size and multiplied by10,000, averaged within donor×type, then averaged equally across donors contributing that type.",
  "When singlecell_broad_annotation.tsv is available, its conservative four-lineage labels are used by cellID for the main reference; original fine labels remain only as unvalidated audit profiles in fine_reference. Without this table, Macrophage/B_cell/Mast/T_NK labels collapse to Immune.",
  "Uncertain identity labels, types with <30 total cells, and types represented by <2 donors are excluded from the NNLS reference; all type counts and explicit reasons are saved.",
  "Markers exclude RPL/RPS/MT- genes, require mean CP10K>=0.1 and donor-balanced detection>=5%, and rank by log2[(type+0.01)/(mean of other types+0.01)].",
  "The atlas contains healthy donors only. Marker labels are provisional. Cross-platform projection weights are expression resemblance coefficients and are not calibrated biological cell fractions."
),file.path(root,"singlecell_linear_reference_notes.md"))
message("Wrote ",destination,"; ",nrow(reference)," genes × ",ncol(reference),
        " types; ",length(marker_genes)," marker genes")
