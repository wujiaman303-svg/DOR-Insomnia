#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE)
ROOT<-normalizePath(if(length(args))args[1]else'outputs/DOR_Insomnia')
.libPaths(c(Sys.getenv('DOR_R_LIB',file.path(dirname(dirname(ROOT)),'work/Rlib')),.libPaths()))
library(ggplot2);source(file.path(ROOT,'R/style.R'))
paths<-list.files(file.path(ROOT,'tables/spatial'),pattern='_spatial_source.tsv$',full.names=TRUE)
sp<-do.call(rbind,lapply(paths,read.delim));sp$section<-paste('Age',sp$age,'reference')
sp$zero_marker_target<-!is.na(sp$nnls_relative_residual)&sp$nnls_relative_residual==0
# The zero target vector cannot establish a successful cell-composition fit.
sp$fit_supported<-!is.na(sp$nnls_relative_residual)&sp$nnls_relative_residual>0&sp$nnls_relative_residual<=.5
sp$nnls_relative_residual[sp$zero_marker_target]<-NA_real_
qa<-aggregate(cbind(eligible=as.integer(!is.na(sp$nnls_relative_residual)),adequate=as.integer(sp$fit_supported))~sample,sp,sum)
qa$residual_cutoff<-.5
write.table(qa,file.path(ROOT,'tables/spatial/NNLS_fit_quality.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
p<-ggplot(sp,aes(x_um/1000,y_um/1000,colour=nnls_relative_residual))+
 geom_point(size=.18,shape=15)+facet_wrap(~section,nrow=1)+coord_fixed()+scale_y_reverse()+
 scale_colour_gradientn(colours=c('#F7F7F7','#F39B7F','#E64B35','#7E6148'),limits=c(0,1),na.value='#DDDDDD',name='Relative\nresidual')+
 theme_void(base_family='Helvetica',base_size=8)+theme(strip.text=element_text(face='bold'),plot.title=element_text(face='bold',size=10),plot.caption=element_text(size=7,hjust=0))+
 labs(title='NNLS projection fails to explain the spatial expression profiles',
 caption='Relative residual = ||y - A w|| / ||y||. Median 0.970 and 0.973; composition weights are not reliable cell fractions.\nGrey: bins excluded by coverage QC. Adult reference sections; no disease comparison.')
save_reference(p,file.path(ROOT,'figures/spatial/Fig05f_NNLS_fit_diagnostic'),183,118)
sp$projection_class<-sp$nnls_dominant
sp$projection_class[sp$zero_marker_target]<-NA_character_
base<-ggplot(sp,aes(x_um/1000,y_um/1000))+facet_wrap(~section,nrow=1)+coord_fixed()+scale_y_reverse()+
 theme_void(base_family='Helvetica',base_size=8)+theme(strip.text=element_text(face='bold'),
 plot.title=element_text(face='bold',size=9),plot.caption=element_text(size=7,hjust=0),
 plot.margin=margin(7,10,7,10))
warning_caption<-'Median relative residual 0.970 / 0.973. These weights do not explain the spatial profiles and cannot establish cell composition.\nReference adult ovaries; no disease-group comparison. Grey: coverage excluded or uninformative bins.'
p<-base+geom_point(aes(colour=projection_class),size=.18,shape=15)+
 scale_colour_manual(values=reference_cells,na.value='#DDDDDD',name='Provisional\nreference class')+
 labs(title='Exploratory NNLS projection: poor fit; composition not interpretable',caption=warning_caption)
save_reference(p,file.path(ROOT,'figures/spatial/Fig05d_spatial_NNLS'),183,118)
p<-base+geom_point(aes(colour=nnls_immune_weight),size=.18,shape=15)+
 scale_colour_gradientn(colours=c('#F7F7F7','#91D1C2','#00A087','#3C5488'),limits=c(0,1),na.value='#DDDDDD',name='Provisional\nimmune weight')+
 labs(title='Exploratory immune reference weights: poor NNLS fit',caption=warning_caption)
save_reference(p,file.path(ROOT,'figures/spatial/Fig05e_spatial_immune_NNLS'),183,118)
writeLines(c('NNLS model quality is poor: median relative residual0.970/0.973.',
 'This diagnostic prevents interpreting dominant-reference-class maps as validated spatial cell composition.',
 'All estimates and eligible bins remain available in source tables; none are silently selected to improve the result.',
 'Zero marker-target vectors are uninformative and are not counted as adequate fits.',
 'The <=0.5 residual threshold is an explicit post-fit diagnostic, not a selection used for candidate discovery or significance.'),file.path(ROOT,'tables/spatial/NNLS_fit_interpretation.txt'))
