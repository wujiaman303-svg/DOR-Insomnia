#!/usr/bin/env Rscript
# Healthy adult human ovary reference, GSE260685: all three donors.
# Clinical status is preserved as Healthy_reference; no DOR-control test.
# All quantitative figures are drawn and exported in R.
args<-commandArgs(trailingOnly=TRUE)
script_arg<-grep("^--file=",commandArgs(),value=TRUE)
root<-if(length(args)) normalizePath(args[1]) else normalizePath(file.path(dirname(sub("^--file=","",script_arg[1])),".."))
lib<-Sys.getenv("DOR_R_LIB",file.path(dirname(dirname(root)),"work","Rlib"))
if(dir.exists(lib)) .libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(ggplot2)})
source(file.path(root,"R","lib_sparse.R"))
set.seed(20261207)
figdir<-file.path(root,"figures");tabdir<-file.path(root,"tables")
derived<-file.path(root,"data","derived")
for(d in c(figdir,tabdir,derived)) dir.create(d,recursive=TRUE,showWarnings=FALSE)

# Figure contract: reference localization of a DOR/insomnia shared blood/cell
# signature in healthy ovarian cell populations. It does not demonstrate disease
# elevation, ovarian comorbidity, or causal cell-cell signalling.
# Archetype: quantitative grid. 183 mm-wide PDF with editable Helvetica text,
# 600 dpi R PNG preview, clean source tables, no per-cell significance tests.
source(file.path(root,"R","style.R"))
theme_set(reference_theme(base_size=7)+
  theme(text=element_text(family="Helvetica"))+
  theme(axis.line=element_line(linewidth=.3),axis.ticks=element_line(linewidth=.3),
        legend.title=element_text(size=6.5),legend.text=element_text(size=6),
        strip.text=element_text(size=7,face="bold"),
        plot.title=element_text(size=8,face="bold"),
        plot.subtitle=element_text(size=6.5),plot.caption=element_text(size=5.8),
        legend.key.size=grid::unit(3,"mm"),panel.grid=element_blank()))
save_plot<-function(p,name,width_mm=183,height_mm=120) {
  grDevices::pdf(file.path(figdir,paste0(name,".pdf")),width=width_mm/25.4,
                 height=height_mm/25.4,family="Helvetica",useDingbats=FALSE)
  print(p);grDevices::dev.off()
  ragg::agg_png(file.path(figdir,paste0(name,".png")),width=width_mm,height=height_mm,
                 units="mm",res=600,bg="white")
  print(p);grDevices::dev.off()
  svglite::svglite(file.path(figdir,paste0(name,".svg")),width=width_mm/25.4,height=height_mm/25.4)
  print(p);grDevices::dev.off()
  ragg::agg_tiff(file.path(figdir,paste0(name,".tiff")),width=width_mm,height=height_mm,
                units="mm",res=600,compression="lzw",background="white")
  print(p);grDevices::dev.off()
}
write_table<-function(x,name) write.table(x,file.path(tabdir,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
message("Reading all healthy reference samples")
samples<-data.frame(sample_id=c("GSM8122365","GSM8122366","GSM8122367"),
                    donor=c("Donor3","Donor4","Donor5"),
                    clinical_label="Healthy_reference",stringsAsFactors=FALSE)
rawdir<-file.path(root,"data","single_cell","GSE260685")
objects<-lapply(seq_len(nrow(samples)),function(i) {
  s<-samples$sample_id[i];prefix<-paste0(s,"_s",i+2,"_")
  read_10x_mtx(rawdir,s,matrix_file=paste0(prefix,"matrix.mtx.gz"),
               features_file=paste0(prefix,"features.tsv.gz"),barcodes_file=paste0(prefix,"barcodes.tsv.gz"))
})
merged<-merge_sparse_counts(objects)
counts<-merged$counts;cells<-merged$cells
cells$donor<-samples$donor[match(cells$sample_id,samples$sample_id)]
cells$clinical_label<-"Healthy_reference"
QC_MIN_FEATURES<-200
qc<-sparse_qc(counts,min_features=QC_MIN_FEATURES,max_features=8000,max_percent_mt=20,min_counts=0)
cells<-merge(cells,qc,by="cell",sort=FALSE)
cells<-cells[match(colnames(counts),cells$cell),]
write_table(cells,"singlecell_cell_qc.tsv")
before<-aggregate(cell~sample_id+donor,cells,length);names(before)[3]<-"cells_before"
after<-aggregate(pass_qc~sample_id,cells,sum);names(after)[2]<-"cells_after"
qc_summary<-merge(before,after,by="sample_id")
qc_summary$excluded<-qc_summary$cells_before-qc_summary$cells_after
qc_summary$rule<-"nFeature>=200; nFeature<8000; mitochondrial percentage<20 when available"
write_table(qc_summary,"singlecell_qc_by_donor.tsv")
keep<-cells$pass_qc
counts<-counts[,keep,drop=FALSE];cells<-cells[keep,,drop=FALSE]
stopifnot(ncol(counts)>100,identical(colnames(counts),cells$cell))
message("QC retained ",ncol(counts)," of ",nrow(qc)," cells; all retained cells enter clustering and t-SNE")
lognorm<-sparse_lognorm(counts)
hvgs<-choose_hvgs(lognorm,n=2000,min_cells=3)
write_table(data.frame(symbol=hvgs),"singlecell_hvg_genes.tsv")
embfile<-file.path(derived,'singlecell_complete_embedding.rds')
if(file.exists(embfile)) {
 emb<-readRDS(embfile)
 stopifnot(identical(rownames(emb$pca),colnames(lognorm)))
} else {
emb<-sparse_embedding(lognorm,hvgs,pcs=30,k=15,resolution=.8,seed=20261207,tsne_max=Inf,
 cache_file=file.path(derived,'singlecell_PCA_graph_cache.rds'))
message("Computing true UMAP on all retained cells")
set.seed(20261207)
umap<-uwot::umap(emb$pca,n_neighbors=15,min_dist=.3,metric="euclidean",n_components=2,
                 n_threads=1,verbose=FALSE)
emb$coordinates$UMAP1<-umap[,1]
emb$coordinates$UMAP2<-umap[,2]
saveRDS(emb,embfile)
}
cells$cluster<-as.character(emb$clusters[cells$cell])
markers<-list(
  Stromal=c("DCN","LUM","COL1A1","COL3A1","PDGFRA"),
  Endothelial=c("PECAM1","VWF","EMCN","KDR","CDH5"),
  Smooth_muscle=c("ACTA2","TAGLN","MYH11","CNN1"),
  Macrophage=c("LST1","CD68","CSF1R","TYROBP","AIF1"),
  T_NK=c("TRAC","CD3D","CD3E","NKG7","CCL5"),
  B_cell=c("MS4A1","CD79A","CD79B","CD37"),
  Mast=c("TPSAB1","TPSB2","CPA3","KIT"),
  Granulosa=c("FOXL2","AMH","INHA","CYP19A1"),
  Theca=c("CYP17A1","LHCGR","STAR"),
  Oocyte=c("GDF9","BMP15","ZP3","DDX4","FIGLA"),
  Epithelial=c("EPCAM","KRT8","KRT18","KRT19"))
ann<-marker_cluster_annotation(lognorm,cells$cluster,markers,min_matched=2,min_margin=.1)
cells$celltype<-ann$celltype
original_fine_celltype<-cells$celltype
broad_path<-file.path(tabdir,'singlecell_broad_annotation.tsv')
if(file.exists(broad_path)) {
 broad<-read.delim(broad_path,stringsAsFactors=FALSE)
 idx<-match(cells$cell,broad$cell);stopifnot(!anyNA(idx))
 cells$original_fine_celltype<-original_fine_celltype
 cells$celltype<-broad$broad_celltype[idx]
 message('Using marker-detection-audited broad lineage labels; fine labels retained in audit')
}
write_table(ann$cluster_table,"singlecell_cluster_annotation_audit.tsv")
marker_df<-do.call(rbind,lapply(names(markers),function(ct) data.frame(celltype=ct,symbol=markers[[ct]])))
marker_df$present<-marker_df$symbol %in% rownames(lognorm)
write_table(marker_df,"singlecell_canonical_marker_panel.tsv")
ctlevels<-names(sort(table(cells$celltype),decreasing=TRUE))
cells$celltype<-factor(cells$celltype,levels=ctlevels)
full_palette<-c(reference_cells,Macrophage="#79AB35",B_cell="#8677B0",Mast="#A55B89",
                 Theca="#B19A68",Unresolved="#B8B8B8")
cell_colors<-full_palette[ctlevels]
cell_colors[is.na(cell_colors)]<-"#B8B8B8"
donor_colors<-setNames(NPG[c(2,1,3)],samples$donor)
cells<-merge(cells,emb$coordinates,by="cell",sort=FALSE)
cells<-cells[match(colnames(counts),cells$cell),]
stopifnot(!anyNA(cells$tSNE1))
saveRDS(list(counts=counts,lognorm=lognorm,cells=cells),
 file.path(derived,'singlecell_counts_lognorm.rds'),compress=FALSE)
write_table(cells,"singlecell_annotations.tsv")
saveRDS(list(pca=emb$pca,clusters=emb$clusters,hvgs=hvgs,
             parameters=list(seed=20261207,pcs=30,k=15,resolution=.8,
                             embedding="tSNE",all_post_QC_cells=TRUE,batch_correction=FALSE)),
        file.path(derived,"singlecell_embedding.rds"))

qc_long<-rbind(data.frame(donor=qc_summary$donor,stage="Before QC",n=qc_summary$cells_before),
                data.frame(donor=qc_summary$donor,stage="After QC",n=qc_summary$cells_after))
qc_long$stage<-factor(qc_long$stage,levels=c("Before QC","After QC"))
p<-ggplot(qc_long,aes(donor,n,fill=stage))+geom_col(position=position_dodge(width=.75),width=.65)+
  geom_text(aes(label=n),position=position_dodge(width=.75),vjust=-.3,size=2.2)+
  scale_fill_manual(values=c("#BDBDBD",NPG[2]))+scale_y_continuous(expand=expansion(mult=c(0,.12)))+
  labs(title="Healthy adult ovary reference: quality control",subtitle="GSE260685; three healthy donors; all deposited cells assessed",
       x=NULL,y="Cells",fill=NULL)
save_plot(p,"Fig02a_singlecell_QC",width_mm=120,height_mm=85)
p<-ggplot(cells,aes(tSNE1,tSNE2,color=celltype))+geom_point(size=.15,alpha=.7,stroke=0)+
  scale_color_manual(values=cell_colors,drop=FALSE)+
  guides(color=guide_legend(override.aes=list(size=1.6,alpha=1)))+
  labs(title="Ovarian reference cell populations",subtitle=paste(format(nrow(cells),big.mark=","),"cells after QC; marker-based labels are provisional"),
       color="Cell type",x="t-SNE 1",y="t-SNE 2")+
  theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position="right")
save_plot(p,"Fig02b_singlecell_tSNE_celltype")
centroids<-aggregate(cbind(UMAP1,UMAP2)~celltype,cells,median)
p<-ggplot(cells,aes(UMAP1,UMAP2,color=celltype))+geom_point(size=.15,alpha=.75,stroke=0)+
  scale_color_manual(values=cell_colors,drop=FALSE)+
  ggrepel::geom_label_repel(data=centroids,aes(label=celltype),color="black",fill="white",size=2.1,
                           label.size=NA,box.padding=.25,min.segment.length=0,seed=20261207)+
  labs(title="Healthy ovary: marker-annotated cell populations",subtitle="True UMAP; all retained cells; provisional marker-based labels",
       x="UMAP 1",y="UMAP 2")+
  theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position="none")
save_plot(p,"Fig02b2_singlecell_UMAP_celltype")
p<-ggplot(cells,aes(tSNE1,tSNE2,color=donor))+geom_point(size=.15,alpha=.65,stroke=0)+
  scale_color_manual(values=donor_colors)+guides(color=guide_legend(override.aes=list(size=1.6,alpha=1)))+
  labs(title="Donor coverage of the ovarian reference",subtitle="Unintegrated PCA/kNN/Leiden; donor effects remain visible",
       color="Healthy donor",x="t-SNE 1",y="t-SNE 2")+
  theme(axis.text=element_blank(),axis.ticks=element_blank())
save_plot(p,"Fig02c_singlecell_tSNE_donor")
p<-ggplot(cells,aes(UMAP1,UMAP2,color=donor))+geom_point(size=.15,alpha=.65,stroke=0)+
  scale_color_manual(values=donor_colors)+guides(color=guide_legend(override.aes=list(size=1.6,alpha=1)))+
  labs(title="Healthy ovary: donor distribution",subtitle="True UMAP of the unintegrated PCA reference",
       color="Healthy donor",x="UMAP 1",y="UMAP 2")+
  theme(axis.text=element_blank(),axis.ticks=element_blank())
save_plot(p,"Fig02c2_singlecell_UMAP_donor")

# Cluster-enriched markers are descriptive average-expression contrasts, not
# disease differential expression or cell-level inferential tests.
global_mean<-Matrix::rowMeans(lognorm)
cluster_markers<-do.call(rbind,lapply(colnames(ann$cluster_means),function(cl) {
  av<-as.numeric(ann$cluster_means[,cl]);difference<-av-global_mean
  chosen<-head(order(difference,decreasing=TRUE),10)
  data.frame(cluster=cl,symbol=rownames(lognorm)[chosen],mean_lognorm=av[chosen],
             difference_from_global_mean=difference[chosen])
}))
write_table(cluster_markers,"singlecell_cluster_top_expression_markers.tsv")
composition<-as.data.frame(table(donor=cells$donor,celltype=cells$celltype))
names(composition)[3]<-"n_cells"
composition$fraction<-composition$n_cells/ave(composition$n_cells,composition$donor,FUN=sum)
write_table(composition,"singlecell_celltype_composition_by_donor.tsv")
p<-ggplot(composition,aes(donor,fraction,fill=celltype))+geom_col(width=.65)+
  scale_fill_manual(values=cell_colors)+scale_y_continuous(labels=function(z) paste0(round(100*z),"%"))+
  labs(title="Cell recovery varies between healthy donors",subtitle="Observed capture proportions; no disease comparison",
       x=NULL,y="Fraction of recovered cells",fill="Cell type")
save_plot(p,"Fig02d_singlecell_composition",width_mm=150,height_mm=95)

# Dot plot values use all retained cells, with an explicit detection fraction.
dot_genes<-intersect(unique(c("DCN","LUM","VWF","PECAM1","ACTA2","MYH11",
                             "LST1","CD68","TRAC","NKG7","MS4A1","CD79A",
                             "TPSAB1","CPA3","FOXL2","INHA","CYP17A1","STAR",
                             "DDX4","GDF9","EPCAM","KRT18")),rownames(lognorm))
dot<-do.call(rbind,lapply(ctlevels,function(ct) {
  ind<-which(cells$celltype==ct)
  data.frame(celltype=ct,symbol=dot_genes,
             mean_lognorm=Matrix::rowMeans(lognorm[dot_genes,ind,drop=FALSE]),
             percent_detected=100*Matrix::rowMeans(counts[dot_genes,ind,drop=FALSE]>0),
             n_cells=length(ind))
}))
dot$celltype<-factor(dot$celltype,levels=rev(ctlevels));dot$symbol<-factor(dot$symbol,levels=dot_genes)
write_table(dot,"singlecell_marker_dotplot_source.tsv")
p<-ggplot(dot,aes(symbol,celltype))+geom_point(aes(size=percent_detected,color=mean_lognorm))+
  scale_size_area(max_size=3.8,limits=c(0,100),breaks=c(0,25,50,75,100))+
  scale_color_gradientn(colours=expression_colours)+
  labs(title="Canonical ovarian and immune markers",x=NULL,y=NULL,color="Mean log\nexpression",size="Detected (%)")+
  theme(axis.text.x=element_text(angle=55,hjust=1),legend.position="right")
save_plot(p,"Fig02e_singlecell_marker_dotplot",height_mm=115)

# Donor-balanced expression reference for spatial localization; a donor with
# more recovered cells does not receive a larger weight.
donor_type<-interaction(cells$donor,cells$celltype,drop=TRUE,sep="::")
membership<-Matrix::sparseMatrix(i=seq_len(nrow(cells)),j=as.integer(donor_type),x=1,
                                dims=c(nrow(cells),nlevels(donor_type)))
means<-lognorm %*% membership %*% Matrix::Diagonal(x=1/as.numeric(table(donor_type)))
rownames(means)<-rownames(lognorm);colnames(means)<-levels(donor_type)
type_for_column<-sub("^[^:]+::","",colnames(means))
reference<-vapply(ctlevels,function(ct) Matrix::rowMeans(means[,type_for_column==ct,drop=FALSE]),numeric(nrow(means)))
rownames(reference)<-rownames(lognorm);colnames(reference)<-ctlevels
saveRDS(reference,file.path(derived,"healthy_ovary_celltype_mean_lognorm.rds"))
write_table(data.frame(symbol=rownames(reference),reference,check.names=FALSE),"singlecell_celltype_mean_lognorm.tsv")

# A restricted canonical pair set for an exploratory expression-product view.
# No interaction probability, significance, receiver activation or disease
# difference is inferred. Receptor complexes/cofactors are not modelled.
lr<-data.frame(ligand=c("IGF1","KITLG","VEGFA","CXCL12","TGFB1","CSF1","SPP1",
                       "JAG1","BMP4","TGFA","EGF","PDGFB","FGF2","GAS6","CCL2","HGF"),
               receptor=c("IGF1R","KIT","KDR","CXCR4","TGFBR1","CSF1R","CD44",
                          "NOTCH1","BMPR1A","EGFR","EGFR","PDGFRB","FGFR1","AXL","CCR2","MET"))
lr$mapping_available<-lr$ligand %in% rownames(reference) & lr$receptor %in% rownames(reference)
lr$interpretation<-"Exploratory canonical expression products; complexes and cofactors omitted"
write_table(lr,"singlecell_exploratory_lr_pair_list.tsv")
lr_records<-list();i<-0
for(j in which(lr$mapping_available)) {
  product<-outer(reference[lr$ligand[j],],reference[lr$receptor[j],])
  tmp<-expand.grid(source=ctlevels,target=ctlevels,stringsAsFactors=FALSE)
  tmp$ligand<-lr$ligand[j];tmp$receptor<-lr$receptor[j]
  tmp$expression_product<-as.vector(product)
  i<-i+1;lr_records[[i]]<-tmp
}
lr_scores<-if(length(lr_records)) do.call(rbind,lr_records) else data.frame()
write_table(lr_scores,"singlecell_exploratory_lr_expression_products.tsv")
if(nrow(lr_scores)) {
  network<-aggregate(expression_product~source+target,lr_scores,sum)
  network$source<-factor(network$source,levels=rev(ctlevels));network$target<-factor(network$target,levels=ctlevels)
  write_table(network,"singlecell_exploratory_lr_network_source.tsv")
  p<-ggplot(network,aes(target,source,fill=expression_product))+geom_tile(color="white",linewidth=.2)+
    scale_fill_gradient(low="#F7FBFC",high=NPG[4])+
    labs(title="Exploratory ligand–receptor expression products",subtitle="Healthy reference only; selected canonical pairs; no communication inference",
         x="Receptor-expressing cell type",y="Ligand-expressing cell type",fill="Sum of\nproducts")+
    theme(axis.text.x=element_text(angle=45,hjust=1))
  save_plot(p,"Fig04_reference_LR_expression_products",height_mm=140)
}

# Optional dynamically derived DOR/insomnia gene set. Never substitute the old
# POI manuscript genes when the current shared table is absent or empty.
shared_path<-file.path(tabdir,"shared_GC_insomnia.tsv")
shared_status<-"Shared table not available; no signature score generated"
if(file.exists(shared_path)) {
  shared<-read.delim(shared_path,check.names=FALSE,stringsAsFactors=FALSE)
  col<-intersect(c("symbol","gene","Gene","SYMBOL"),names(shared))
  if(length(col)) {
    shared_genes<-unique(na.omit(shared[[col[1]]]))
    present<-intersect(shared_genes,rownames(lognorm))
    coverage<-data.frame(symbol=shared_genes,present=shared_genes %in% rownames(lognorm))
    write_table(coverage,"singlecell_shared_signature_coverage.tsv")
    if(length(present)) {
      cells$shared_score<-as.numeric(mean_gene_score(lognorm,present))
      write_table(cells,"singlecell_annotations.tsv")
      donor_scores<-aggregate(shared_score~donor+celltype,cells,mean)
      write_table(donor_scores,"singlecell_shared_score_by_donor_celltype.tsv")
      overall_scores<-aggregate(shared_score~donor,cells,mean)
      write_table(overall_scores,"singlecell_shared_score_by_donor.tsv")
shared_status<-paste(length(present),"of",length(shared_genes),"cross-cohort candidates detected; mean log1p(CP10K)")
      p<-ggplot(cells,aes(tSNE1,tSNE2,color=shared_score))+geom_point(size=.15,alpha=.75,stroke=0)+
        scale_color_gradientn(colours=expression_colours)+
        labs(title="Granulosa DOR-insomnia candidates in healthy ovary",subtitle=shared_status,
             color="Mean log\nexpression",x="t-SNE 1",y="t-SNE 2")+
        theme(axis.text=element_blank(),axis.ticks=element_blank())
      save_plot(p,"Fig02f_singlecell_shared_signature_tSNE")
      p<-ggplot(cells,aes(UMAP1,UMAP2,color=shared_score))+geom_point(size=.15,alpha=.75,stroke=0)+
        scale_color_gradientn(colours=expression_colours)+
        labs(title="Granulosa DOR-insomnia candidates in healthy ovary",subtitle=shared_status,
             color="Mean log\nexpression",x="UMAP 1",y="UMAP 2")+
        theme(axis.text=element_blank(),axis.ticks=element_blank())
      save_plot(p,"Fig02f2_singlecell_shared_signature_UMAP")
      p<-ggplot(donor_scores,aes(celltype,shared_score,color=donor,shape=donor))+
        geom_point(position=position_dodge(width=.4),size=1.8)+scale_color_manual(values=donor_colors)+
        labs(title="Reference signature scores by donor and cell type",subtitle="Each point is one healthy donor × cell type; descriptive localization",
             x=NULL,y="Mean signature score",color="Donor",shape="Donor")+
        theme(axis.text.x=element_text(angle=40,hjust=1))
      save_plot(p,"Fig02g_singlecell_shared_signature_by_donor",height_mm=105)
    } else shared_status<-"Shared table present, but no genes map to the reference; no signature generated"
  }
}
writeLines(c(
  "# Healthy adult ovary single-cell reference analysis",
  "",
  "Source: GSE260685; GSM8122365/GSM8122366/GSM8122367; healthy Donor3/Donor4/Donor5.",
  paste("Before QC:",nrow(qc),"cells; after QC:",nrow(cells),"cells;",nrow(counts),"features."),
  "QC: nFeature >=200 and <8000; mitochondrial fraction <20% where MT- symbols are available. No cells are removed to speed plotting.",
  "Processing: library-size normalization to 10,000, log1p; 2,000 mean-adjusted dispersion HVGs; 30 PCs; kNN k=15; Leiden resolution=0.8; t-SNE and true uwot UMAP (min_dist=0.3) on ALL retained cells; seed 20261207.",
  "No donor integration/batch correction. Donor embedding and cluster/donor composition are supplied for review. Broad marker labels require >=2 canonical markers detected in >=10% of cluster cells, positive standardized expression and score margin >=0.15. Fine automatic labels are retained only for audit. Doublet and ambient RNA correction were not performed.",
  "Cells/genes with missing mitochondrial labels retain NA mitochondrial QC values; such cells are filtered on the remaining declared QC criteria.",
  "All clinical labels remain Healthy_reference. There are no DOR cases, no insomnia cases, and no comorbid subjects in this atlas. No disease differential expression, disease cell-composition test, disease CellChat comparison, or SCENIC claim is produced.",
  paste("Current gene-set status:",shared_status),
  "Signature localization measures mean log1p(CP10K) expression of mapped shared genes, without gene-wise z-scaling or control-gene subtraction. Scores are descriptive and platform-specific.",
  "LR panel: donor-balanced average expression products for a restricted canonical candidate list. These are not interaction probabilities, evidence of ligand binding, CellChat results, or disease-specific changes; receptor complexes/cofactors are not modelled.",
  "Plots: categorical colors matched to the supplied article reference, grey-purple-blue expression gradient, Helvetica, editable PDF/SVG and 600 dpi PNG/TIFF; numerical source TSVs accompany each quantitative panel.",
  "Statistical units: three healthy donors for donor summaries; cells are nested observations. No p values or multiplicity claims are used in these reference panels.",
  "Source-data files: singlecell_cell_qc.tsv, singlecell_qc_by_donor.tsv, singlecell_annotations.tsv, singlecell_marker_dotplot_source.tsv, singlecell_celltype_composition_by_donor.tsv, singlecell_shared_score_by_donor_celltype.tsv when available, singlecell_exploratory_lr_expression_products.tsv.",
  "No histology, scale bars or image manipulation apply to these embedding/reference figures."
),file.path(root,"singlecell_analysis_notes.md"))
writeLines(capture.output(sessionInfo()),file.path(root,"singlecell_sessionInfo.txt"))
message("Single-cell reference complete. ",shared_status)
