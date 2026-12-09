#!/usr/bin/env Rscript
# Descriptive TF-target coexpression in a HEALTHY ovarian reference.
# Not SCENIC, TF binding, disease regulation, or causal network inference.
args<-commandArgs(trailingOnly=TRUE)
script_arg<-grep("^--file=",commandArgs(),value=TRUE)
root<-if(length(args)) normalizePath(args[1]) else normalizePath(file.path(dirname(sub("^--file=","",script_arg[1])),".."))
lib<-Sys.getenv("DOR_R_LIB",file.path(dirname(dirname(root)),"work","Rlib"))
if(dir.exists(lib)) .libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(ggplot2)})
source(file.path(root,"R","style.R"))
tabdir<-file.path(root,"tables");figdir<-file.path(root,"figures")
write_tsv<-function(x,name)write.table(x,file.path(tabdir,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
obj<-readRDS(file.path(root,"data","derived","singlecell_counts_lognorm.rds"))
cells<-obj$cells;lognorm<-obj$lognorm
library_size<-Matrix::colSums(obj$counts)
features<-rownames(lognorm)
stopifnot(identical(cells$cell,colnames(lognorm)),identical(cells$cell,colnames(obj$counts)))
rm(obj);invisible(gc())
broad<-read.delim(file.path(tabdir,"singlecell_broad_annotation.tsv"),stringsAsFactors=FALSE)
ix<-match(cells$cell,broad$cell)
stopifnot(!anyNA(ix))
cells$broad_celltype<-broad$broad_celltype[ix]
tf_requested<-c("SREBF1","SREBF2","NR1H3","PPARA","RELA","FOS","IRF9","ESR1","GATA4","NR5A1","FOXP1","WT1")
shared<-read.delim(file.path(tabdir,"shared_GC_insomnia.tsv"),stringsAsFactors=FALSE)
targets_requested<-unique(shared$symbol)
genes<-intersect(unique(c(tf_requested,targets_requested)),features)
expression<-as.matrix(lognorm[genes,,drop=FALSE])
rm(lognorm);invisible(gc())
detection<-rowMeans(expression>0)
coverage<-data.frame(symbol=unique(c(tf_requested,targets_requested)),
                    role=ifelse(unique(c(tf_requested,targets_requested)) %in% tf_requested,"TF","target"),
                    mapped=unique(c(tf_requested,targets_requested)) %in% genes,stringsAsFactors=FALSE)
coverage$detection_fraction<-detection[match(coverage$symbol,names(detection))]
coverage$eligible_detection<-coverage$mapped & coverage$detection_fraction>=.10
write_tsv(coverage,"regulatory_reference_gene_coverage.tsv")
tfs<-intersect(tf_requested,genes);targets<-intersect(targets_requested,genes)
donors<-unique(as.character(cells$donor))
rows<-list();ri<-0L
residuals_by_donor<-list()
message("Residualizing ",length(genes)," genes in all ",nrow(cells)," healthy reference cells")
for(d in donors) {
  use<-which(cells$donor==d)
  # All QC-retained cells, including Unresolved, enter each donor-specific fit.
  design<-model.matrix(~factor(broad_celltype)+log_library_size,
    data=data.frame(broad_celltype=cells$broad_celltype[use],
                    log_library_size=log1p(library_size[use])))
  fit<-lm.fit(design,t(expression[,use,drop=FALSE]))
  residuals<-fit$residuals
  colnames(residuals)<-genes
  residuals_by_donor[[d]]<-list(cell_indices=use,residuals=residuals)
  correlations<-suppressWarnings(cor(residuals[,tfs,drop=FALSE],residuals[,targets,drop=FALSE],method="pearson"))
  grid<-expand.grid(TF=tfs,target=targets,stringsAsFactors=FALSE)
  grid$donor<-d;grid$n_cells<-length(use)
  grid$pearson_r<-as.vector(correlations)
  grid$TF_detection_fraction<-detection[grid$TF]
  grid$target_detection_fraction<-detection[grid$target]
  grid$eligible_detection<-grid$TF_detection_fraction>=.10 & grid$target_detection_fraction>=.10
  grid$self_pair<-grid$TF==grid$target
  ri<-ri+1L;rows[[ri]]<-grid
}
donor_pairs<-do.call(rbind,rows)
write_tsv(donor_pairs,"regulatory_reference_donor_correlations.tsv")
pair_keys<-unique(paste(donor_pairs$TF,donor_pairs$target,sep="::"))
summary<-do.call(rbind,lapply(pair_keys,function(key) {
  d<-donor_pairs[paste(donor_pairs$TF,donor_pairs$target,sep="::")==key,,drop=FALSE]
  r<-d$pearson_r
  valid<-is.finite(r)
  median_r<-if(any(valid)) median(r[valid]) else NA_real_
  all_donors<-sum(valid)==length(donors)
  consistent<-all_donors && (all(r>0) || all(r<0))
  data.frame(TF=d$TF[1],target=d$target[1],n_donors_with_finite_r=sum(valid),
    median_pearson_r=median_r,min_pearson_r=if(any(valid))min(r[valid]) else NA_real_,
    max_pearson_r=if(any(valid))max(r[valid]) else NA_real_,
    sign_consistent_all_donors=consistent,
    TF_detection_fraction=d$TF_detection_fraction[1],target_detection_fraction=d$target_detection_fraction[1],
    eligible_detection=all(d$eligible_detection),self_pair=any(d$self_pair),
    descriptive_module_edge=all(d$eligible_detection) && !any(d$self_pair) && consistent && abs(median_r)>=.15,
    stringsAsFactors=FALSE)
}))
write_tsv(summary,"regulatory_reference_pair_summary.tsv")
module_audit<-do.call(rbind,lapply(tfs,function(tf) {
  d<-summary[summary$TF==tf & summary$descriptive_module_edge,,drop=FALSE]
  data.frame(TF=tf,n_supported_targets=nrow(d),eligible_module=nrow(d)>=3,
             targets=paste(d$target,collapse=";"),
             signed_targets=paste(paste0(ifelse(d$median_pearson_r>0,"+","-"),d$target),collapse=";"),
             stringsAsFactors=FALSE)
}))
write_tsv(module_audit,"regulatory_reference_module_audit.tsv")
module_scores<-list();mi<-0L
for(tf in module_audit$TF[module_audit$eligible_module]) {
  d<-summary[summary$TF==tf & summary$descriptive_module_edge,,drop=FALSE]
  signs<-sign(d$median_pearson_r);names(signs)<-d$target
  score<-rep(NA_real_,nrow(cells))
  for(donor in donors) {
    r<-residuals_by_donor[[donor]]
    standardized<-scale(r$residuals[,d$target,drop=FALSE])
    standardized[!is.finite(standardized)]<-0
    score[r$cell_indices]<-rowMeans(sweep(standardized,2,signs[d$target],`*`))
  }
  mi<-mi+1L
  module_scores[[mi]]<-data.frame(cell=cells$cell,donor=cells$donor,
    broad_celltype=cells$broad_celltype,TF=tf,signed_residual_module_score=score)
}
if(length(module_scores)) {
  score_table<-do.call(rbind,module_scores)
  write_tsv(score_table,"regulatory_reference_module_cell_scores.tsv")
  donor_summary<-aggregate(signed_residual_module_score~donor+broad_celltype+TF,score_table,mean)
  write_tsv(donor_summary,"regulatory_reference_module_donor_summary.tsv")
} else {
  write_tsv(data.frame(cell=character(),donor=character(),broad_celltype=character(),TF=character(),
    signed_residual_module_score=numeric()),"regulatory_reference_module_cell_scores.tsv")
  write_tsv(data.frame(donor=character(),broad_celltype=character(),TF=character(),
    signed_residual_module_score=numeric()),"regulatory_reference_module_donor_summary.tsv")
}
# TF × all26targets, with unavailable/low-detection/self pairs shown in grey.
heat<-merge(expand.grid(TF=tf_requested,target=targets_requested,stringsAsFactors=FALSE),summary,
             by=c("TF","target"),all.x=TRUE,sort=FALSE)
heat$display_r<-heat$median_pearson_r
heat$display_r[is.na(heat$eligible_detection)|!heat$eligible_detection|heat$self_pair]<-NA_real_
heat$TF<-factor(heat$TF,levels=rev(tf_requested))
heat$target<-factor(heat$target,levels=targets_requested)
write_tsv(heat,"regulatory_reference_heatmap_source.tsv")
p<-ggplot(heat,aes(target,TF,fill=display_r))+geom_tile(color="white",linewidth=.15)+
  scale_fill_gradient2(low="#3C5488",mid="white",high="#E64B35",midpoint=0,
                       limits=c(-1,1),na.value="#D3D3D3",name="Median donor\nPearson r")+
  labs(title="Healthy reference TF-candidate coexpression",
       subtitle="Residualized by broad lineage and library size within each donor; three healthy donors",
       x=NULL,y=NULL,
       caption="Descriptive coexpression only: not TF binding or disease regulation. Grey: <10% detection, unmapped, or self pair.")+
  reference_theme(base_size=7)+theme(axis.text.x=element_text(angle=55,hjust=1),
    plot.subtitle=element_text(size=6.5),plot.caption=element_text(size=6),
    legend.title=element_text(size=6.5),legend.text=element_text(size=6))
save_reference(p,file.path(figdir,"Fig06_healthy_reference_coexpression"),width=183,height=120)
writeLines(c(
  "# Healthy ovarian reference TF–candidate coexpression",
  "All31,309 QC-retained healthy reference cells and all three donors are analyzed, including the Unresolved broad group. No observation subsampling is used.",
  "Targets: the26 genes in shared_GC_insomnia.tsv, discovered from independent DOR-granulosa and insomnia-PBMC cohorts. They do not constitute within-person comorbidity evidence.",
  paste("Candidate TFs:",paste(tf_requested,collapse=", ")),
  "Per donor and per gene, regress log1p(CP10K) expression on broad cell-type indicators and log1p(total library size), using all cells of that donor. Pearson correlations compare TF and target residuals within each donor.",
  "Each donor receives equal weight: reported coexpression is the unweighted median of its three donor-specific Pearson correlations. The donor is the biological unit; there are no correlation pvalues, significance tests, or cell-level inference.",
  "Pair eligibility requires both TF and target detection in >=10% of all retained cells. Unmapped and low-detection genes remain in the coverage audit; self pairs are excluded from module construction and greyed in the heatmap.",
  "A descriptive module edge requires |median correlation|>=0.15 and the same nonzero sign in all three finite donor correlations. A signed module score is generated only when >=3 targets meet that rule for the same TF. It is the mean of signed donor-standardized residual target expressions. No unsupported module is forced.",
  paste("Eligible descriptive module edges:",sum(summary$descriptive_module_edge),"; modules with >=3targets:",sum(module_audit$eligible_module)),
  "These are reference coexpression associations, not binding-site evidence, motif-pruned regulons, SCENIC, AUCell activity, a disease regulatory network, or causal transcriptional regulation. Broad annotation, ambient RNA, dropouts and donor variation can affect the associations.",
  "Outputs include complete donor correlations and pair summaries, all gene-coverage rules, heatmap source values, and module score tables (empty with headers if no modules). R produces PDF, SVG and PNG in the supplied palette."
),file.path(root,"regulatory_reference_notes.md"))
writeLines(capture.output(sessionInfo()),file.path(root,"regulatory_reference_sessionInfo.txt"))
message("Reference coexpression complete: ",sum(summary$descriptive_module_edge)," eligible edges; ",
        sum(module_audit$eligible_module)," modules with >=3targets")
