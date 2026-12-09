#!/usr/bin/env Rscript
# Adult ovarian reference localization; native scStereo-seq coordinates.
# No DOR labels or patient-level disease comparisons are assigned to these donors.
args <- commandArgs(trailingOnly=TRUE)
ROOT <- normalizePath(if(length(args)) args[1] else 'outputs/DOR_Insomnia')
.libPaths(c(Sys.getenv('DOR_R_LIB',file.path(dirname(dirname(ROOT)),'work/Rlib')),.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(ggplot2);library(nnls)})
source(file.path(ROOT,'R/style.R'))
theme_set(reference_theme(8))
TAB <- file.path(ROOT,'tables/spatial');FIG <- file.path(ROOT,'figures/spatial')
dir.create(TAB,recursive=TRUE,showWarnings=FALSE);dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(d,n) write.table(d,file.path(TAB,n),sep='\t',row.names=FALSE,quote=FALSE)
sig <- read.delim(file.path(ROOT,'tables/shared_GC_insomnia.tsv'),check.names=FALSE)
stopifnot('gene'%in%names(sig)); genes <- unique(sig$gene)
if(!length(genes)) stop('No supported granulosa/insomnia overlap; spatial signature omitted.')
markers <- list(Granulosa=c('FOXL2','AMH','INHA','CYP19A1'),Oocyte=c('DDX4','ZP3','GDF9','FIGLA'),
 Stromal=c('DCN','COL1A1','COL3A1','LUM'),Endothelial=c('VWF','PECAM1','CLDN5','KDR'),
 Smooth_muscle=c('ACTA2','TAGLN','MYH11','RGS5'),Immune=c('PTPRC','LYZ','CD68','CD163'),
 T_NK=c('CD3D','CD3E','NKG7','GNLY'),Epithelial=c('EPCAM','KRT8','KRT18','PAX8'))
dirs <- list.dirs(file.path(ROOT,'data/spatial/GSE267315'),recursive=FALSE,full.names=TRUE)
dirs <- dirs[file.exists(file.path(dirs,'counts.mtx.gz'))]
all_spots <- list(); summary <- list();coverage <- list();nnls_summary<-list()
refpath <- file.path(ROOT,'data/derived/singlecell_linear_reference.rds')
ref <- if(file.exists(refpath)) readRDS(refpath) else NULL
for(d in dirs) {
 id <- basename(d);age <- if(grepl('age32',id)) 32 else 34
 message('Reading ',id)
 x <- as(readMM(gzfile(file.path(d,'counts.mtx.gz'))),'CsparseMatrix')
 f <- read.delim(gzfile(file.path(d,'features.tsv.gz')),header=FALSE)
 b <- read.delim(gzfile(file.path(d,'barcodes.tsv.gz')),header=FALSE)
 rownames(x)<-f[[2]];colnames(x)<-b[[1]]
 if(anyDuplicated(rownames(x)))stop('Duplicate GEF gene symbols require explicit aggregation.')
 pos <- read.delim(gzfile(file.path(d,'positions.tsv.gz')))
 stopifnot(identical(colnames(x),pos$barcode),all(Matrix::colSums(x)>0))
 totals <- Matrix::colSums(x); linear <- x %*% Diagonal(x=10000/totals)
 stopifnot(all(totals==pos$total_counts),all(Matrix::colSums(x>0)==pos$n_genes))
 dimnames(linear)<-dimnames(x);logx<-linear;logx@x<-log1p(logx@x)
 matched <- intersect(genes,rownames(x))
 coverage[[id]]<-data.frame(sample=id,requested=length(genes),matched=length(matched),missing=paste(setdiff(genes,matched),collapse=';'))
 if(!length(matched)) stop('No signature genes matched.')
 pos$sample<-id;pos$age<-age;pos$clinical_label<-'Adult_ovary_reference'
 pos$mean_log_expression<-as.numeric(Matrix::colMeans(logx[matched,,drop=FALSE]))
 up<-intersect(sig$gene[sig$logFC_DOR>0 & sig$logFC_insomnia>0],rownames(x))
 down<-intersect(sig$gene[sig$logFC_DOR<0 & sig$logFC_insomnia<0],rownames(x))
 pos$directional_score<-if(length(up))as.numeric(Matrix::colMeans(logx[up,,drop=FALSE])) else 0
 if(length(down))pos$directional_score<-pos$directional_score-as.numeric(Matrix::colMeans(logx[down,,drop=FALSE]))
 pos$qc_deconvolution<-pos$n_genes>=200 & pos$total_counts>=500
 ms<-sapply(markers,function(g){g<-intersect(g,rownames(x));if(length(g))as.numeric(Matrix::colMeans(logx[g,,drop=FALSE]))else rep(0,ncol(x))})
 dominant<-max.col(ms,ties.method='first');pos$marker_dominant<-names(markers)[dominant]
 pos$marker_dominant[apply(ms,1,max)<=0]<-'Unknown'
 # Marker score labels are explicitly descriptive; they are not deconvolution.
 write_tsv(as.data.frame(ms),paste0(id,'_marker_scores.tsv'))
 summary[[id]]<-data.frame(sample=id,age=age,all_nonzero_tissue_bins=ncol(x),genes=nrow(x),total_UMI=sum(totals),
   deconvolution_QC_bins=sum(pos$qc_deconvolution),median_UMI=median(totals),median_features=median(pos$n_genes),
   mean_score=mean(pos$mean_log_expression),median_score=median(pos$mean_log_expression),
   score_depth_spearman=cor(pos$mean_log_expression,log1p(totals),method='spearman'))
 if(!is.null(ref)) {
   A<-if(is.matrix(ref))ref else ref$reference
   mg<-if(is.matrix(ref))rownames(A) else ref$marker_genes
   mg<-intersect(mg,intersect(rownames(A),rownames(linear)))
   if(length(mg)>=20) {
     # Nonnegative least squares on linear normalized expression. Contributions
     # are compositional weights, not calibrated absolute cell fractions.
     A<-A[mg,,drop=FALSE];good<-rowSums(A)>0;A<-A[good,,drop=FALSE];mg<-mg[good]
     if(length(mg)<20)stop('Too few nonzero reference markers for NNLS.')
     if(any(!colnames(A)%in%names(reference_cells)))stop('Unknown reference cell type palette keys.')
     # Scale each gene in reference and target by the same reference SD.
     den<-apply(A,1,sd);den[!is.finite(den)|den<.1]<-.1
     A<-A/den;target<-as.matrix(linear[mg,pos$qc_deconvolution,drop=FALSE])/den
     fits<-vapply(seq_len(ncol(target)),function(j){
       fit<-nnls::nnls(A,target[,j]);w<-fit$x
       residual<-sqrt(sum(fit$residuals^2))/max(sqrt(sum(target[,j]^2)),1e-8)
       c(if(sum(w)>0)w/sum(w)else w,relative_residual=residual)
     },numeric(ncol(A)+1))
     residuals<-fits[nrow(fits),];W<-fits[-nrow(fits),,drop=FALSE]
     rownames(W)<-colnames(A);rownames(W)<-colnames(A);colnames(W)<-colnames(target)
     pos$nnls_dominant<-NA_character_;pos$nnls_immune_weight<-NA_real_
     pos$nnls_relative_residual<-NA_real_;pos$nnls_relative_residual[pos$qc_deconvolution]<-residuals
     nonzero<-colSums(W)>0
     labs<-rep('Unknown',ncol(W));labs[nonzero]<-rownames(W)[max.col(t(W[,nonzero,drop=FALSE]),ties.method='first')]
     pos$nnls_dominant[pos$qc_deconvolution]<-labs
     imm<-grepl('Immune|Macrophage|T_NK|T.cell|NK|B.cell|Mast',rownames(W),ignore.case=TRUE)
     pos$nnls_immune_weight[pos$qc_deconvolution]<-colSums(W[imm,,drop=FALSE])
     write_tsv(data.frame(barcode=colnames(W),t(W),check.names=FALSE),paste0(id,'_nnls_weights.tsv'))
     nnls_summary[[id]]<-data.frame(sample=id,reference_genes=length(mg),reference_celltypes=ncol(A),bins=ncol(W),
       mean_relative_immune_weight=mean(colSums(W[imm,,drop=FALSE])),median_relative_residual=median(residuals))
     write_tsv(data.frame(gene=mg),paste0(id,'_nnls_genes.tsv'))
   }
 }
 write_tsv(pos,paste0(id,'_spatial_source.tsv'));all_spots[[id]]<-pos
 rm(x,linear,logx);gc()
}
sp<-do.call(rbind,all_spots);sm<-do.call(rbind,summary)
sp$section<-factor(paste0('Age ',sp$age,' reference'),levels=c('Age 32 reference','Age 34 reference'))
write_tsv(sm,'spatial_summary.tsv');write_tsv(do.call(rbind,coverage),'signature_coverage.tsv')
if(length(nnls_summary))write_tsv(do.call(rbind,nnls_summary),'nnls_summary.tsv')
# Native coordinates converted from the documented 500 nm pitch; no histology
# registration, interpolation, or invented H&E image is used.
scale_bars<-do.call(rbind,lapply(split(sp,sp$section),function(z)data.frame(section=z$section[1],
 x=min(z$x_um)/1000+.2,xend=min(z$x_um)/1000+.7,y=max(z$y_um)/1000+.25)))
base_map<-function(){ggplot(sp,aes(x_um/1000,y_um/1000))+facet_wrap(~section,nrow=1)+
 geom_segment(data=scale_bars,aes(x=x,xend=xend,y=y,yend=y),inherit.aes=FALSE,linewidth=.5,colour='black')+
 geom_text(data=scale_bars,aes(x=(x+xend)/2,y=y+.16,label='500 µm'),inherit.aes=FALSE,size=2.5,family='Helvetica')+
 coord_fixed()+scale_y_reverse()+theme_void(base_family='Helvetica',base_size=8)+
 theme(strip.text=element_text(face='bold'),legend.position='right',plot.title=element_text(face='bold',size=10),
 plot.caption=element_text(size=7,hjust=0),plot.background=element_rect(fill='white',colour=NA))}
caption<-'Adult reference tissue; no DOR or insomnia diagnosis. Each bin is 25 × 25 µm. Native coordinates; no H&E overlay.'
q<-base_map()+geom_point(aes(colour=mean_log_expression),size=.18,shape=15)+
 scale_colour_gradientn(colours=spatial_colours,name='Mean log1p\nexpression')+
 labs(title='Ovarian spatial localization of granulosa DOR–insomnia candidates',caption=caption)
save_reference(q,file.path(FIG,'Fig05a_spatial_candidate_expression'),width=183,height=118)
q<-base_map()+geom_point(aes(colour=marker_dominant),size=.18,shape=15)+
 scale_colour_manual(values=reference_cells,drop=FALSE,name='Dominant marker\nscore (descriptive)')+
 labs(title='Spatial distribution of canonical ovarian marker scores',caption=caption)
save_reference(q,file.path(FIG,'Fig05b_spatial_marker_distribution'),width=183,height=118)
q<-ggplot(sp,aes(log10(total_counts+1),mean_log_expression,colour=section))+
 geom_point(size=.12,alpha=.25)+scale_colour_manual(values=NPG[c(2,1)])+
 labs(x='log10(total UMIs + 1)',y='Mean log1p candidate expression',title='Spatial score is evaluated against sequencing depth',
 caption='All nonzero tissue bins shown. Donors are the biological units; no bin-level disease p value is reported.')+reference_theme()
save_reference(q,file.path(FIG,'Fig05c_spatial_depth_QC'),width=150,height=110)
if('nnls_dominant'%in%names(sp)){
 q<-base_map()+geom_point(aes(colour=nnls_dominant),size=.18,shape=15)+
  scale_colour_manual(values=reference_cells,na.value='#DDDDDD',name='NNLS dominant\nreference class')+
  labs(title='Reference-based NNLS spatial composition',caption=paste(caption,'Grey: <200 genes or <500 UMIs.'))
 save_reference(q,file.path(FIG,'Fig05d_spatial_NNLS'),width=183,height=118)
 q<-base_map()+geom_point(aes(colour=nnls_immune_weight),size=.18,shape=15)+
  scale_colour_gradientn(colours=c('#F7F7F7','#91D1C2','#00A087','#3C5488'),na.value='#DDDDDD',limits=c(0,1),name='Relative immune\nNNLS weight')+
  labs(title='Spatial distribution of relative immune reference contributions',caption=paste(caption,'Weights are not absolute cell fractions.'))
 save_reference(q,file.path(FIG,'Fig05e_spatial_immune_NNLS'),width=183,height=118)
}
writeLines(c('Adult reference spatial analysis; two donors, ages32 and34.',
 'All nonzero bins enter expression maps. NNLS uses >=200 genes and >=500 UMIs; all exclusions are enumerated in spatial_summary.tsv.',
 'The gene list derives from independent granulosa DOR and PBMC insomnia associations; it does not establish a disease-associated tissue increase.',
 'Coordinates: native chip coordinates; resolution500nm; non-overlapping50x50 bins=25um.',
 'No H&E images were available in these GEO GEF files. No H&E overlay was fabricated.',
 'One global colour scale is used across the two sections. No per-bin p values or disease comparisons are calculated.',
 'NNLS uses linear expression, nonnegative constraints and per-gene reference scaling. Relative weights are descriptive and sensitive to platform/reference completeness.'),file.path(TAB,'spatial_methods_QA.txt'))
writeLines(capture.output(sessionInfo()),file.path(TAB,'sessionInfo.txt'))
