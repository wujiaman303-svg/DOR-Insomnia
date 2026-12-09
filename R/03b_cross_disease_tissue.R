#!/usr/bin/env Rscript
# Exploratory tissue-stratified cross-disease comparison; primary blood-null finding retained.
args<-commandArgs(trailingOnly=TRUE);ROOT<-normalizePath(if(length(args))args[1]else'.',mustWork=TRUE)
.libPaths(c(Sys.getenv('DOR_R_LIB',file.path(dirname(dirname(ROOT)),'work','Rlib')),.libPaths()))
library(ggplot2);source(file.path(ROOT,'R','style.R'));grDevices::pdfFonts(Arial=grDevices::pdfFonts()$Helvetica)
T<-file.path(ROOT,'tables');V<-file.path(T,'validation');F<-file.path(ROOT,'figures','validation')
rd<-function(p)read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,quote='',comment.char='')
wr<-function(x,n)write.table(x,file.path(T,n),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
a<-rd(file.path(V,'GSE286918_DE.tsv'));b<-rd(file.path(T,'insomnia_DE.tsv'));r<-rd(file.path(V,'GSE232306_DE.tsv'))
hgnc<-rd(file.path(ROOT,'data','bulk','hgnc_complete_set.txt'));approved<-hgnc$symbol[hgnc$status=='Approved']
stopifnot(!anyDuplicated(a$gene),!anyDuplicated(b$gene),!anyDuplicated(r$gene))
common<-sort(Reduce(intersect,list(a$gene,b$gene,approved)));writeLines(common,file.path(T,'common_GC_insomnia_background.txt'))
aa<-a[match(common,a$gene),];bb<-b[match(common,b$gene),];rr<-r[match(common,r$gene),]
x<-data.frame(gene=common,symbol=common,logFC_DOR=aa$logFC,logFC_insomnia=bb$logFC,P_DOR=aa$P.Value,P_insomnia=bb$P.Value,FDR_DOR=aa$adj.P.Val,FDR_insomnia=bb$adj.P.Val,DEG_DOR=aa$adj.P.Val<.05&abs(aa$logFC)>=.5,DEG_insomnia=bb$adj.P.Val<.05&abs(bb$logFC)>=.5)
x$conjunction_P<-pmax(x$P_DOR,x$P_insomnia);x$conjunction_FDR<-p.adjust(x$conjunction_P,method='BH')
x$concordant<-sign(x$logFC_DOR)==sign(x$logFC_insomnia)
x$logFC_AMA_replication<-rr$logFC;x$FDR_AMA_replication<-rr$adj.P.Val
x$replicated_AMA<-!is.na(rr$adj.P.Val)&rr$adj.P.Val<.05&abs(rr$logFC)>=.5&sign(rr$logFC)==sign(x$logFC_DOR)&sign(rr$logFC)==sign(x$logFC_insomnia)
x$joint_DEG<-x$DEG_DOR&x$DEG_insomnia
x$strict_shared<-x$joint_DEG&x$conjunction_FDR<.05&x$concordant
x$evidence_label<-'Exploratory cross-cohort association: DOR granulosa vs clinical-insomnia PBMC; no within-person comorbidity data'
x<-x[order(x$conjunction_FDR,-pmin(abs(x$logFC_DOR),abs(x$logFC_insomnia))),]
wr(x,'all_common_GC_insomnia_results.tsv');shared<-x[x$strict_shared,];rep<-shared[shared$replicated_AMA,]
wr(x[x$joint_DEG,],'shared_GC_insomnia_all_directions.tsv');wr(shared,'shared_GC_insomnia.tsv');wr(rep,'replicated_GC_insomnia.tsv')
# Two small external DOR tissues remain visible even when the strict criterion is unmet.
cons<-do.call(rbind,lapply(c('GSE274832','GSE193136','GSE232306'),function(acc){t<-rd(file.path(V,paste0(acc,'_DE.tsv')));k<-match(shared$gene,t$gene);data.frame(gene=shared$gene,cohort=acc,logFC=t$logFC[k],FDR=t$adj.P.Val[k],same_direction=sign(t$logFC[k])==sign(shared$logFC_DOR),FDR05_FC05=ifelse(is.na(k),FALSE,t$adj.P.Val[k]<.05&abs(t$logFC[k])>=.5))}))
wr(cons,'GC_shared_external_tissue_consistency.tsv')
stats<-data.frame(metric=c('common_approved_gene_background','GC_DOR_DEG_in_background','insomnia_DEG_in_background','joint_DEG_either_direction','joint_DEG_concordant','joint_DEG_discordant','conjunction_FDR05_in_background','strict_shared_concordant_and_conjunction','strict_shared_AMA_replicated','primary_blood_shared_DEG'),count=c(nrow(x),sum(x$DEG_DOR),sum(x$DEG_insomnia),sum(x$joint_DEG),sum(x$joint_DEG&x$concordant),sum(x$joint_DEG&!x$concordant),sum(x$conjunction_FDR<.05),nrow(shared),nrow(rep),nrow(rd(file.path(T,'shared_genes.tsv')))))
wr(stats,'GC_insomnia_overlap_summary.tsv');print(stats,row.names=FALSE)
x$display<-ifelse(x$strict_shared,ifelse(x$logFC_DOR>0,'Concordant up','Concordant down'),'Other common genes')
cols<-c('Concordant up'=NPG[1],'Concordant down'=NPG[2],'Other common genes'='#B9B9B9')
p<-ggplot(x,aes(logFC_DOR,logFC_insomnia,colour=display))+geom_point(size=.6,alpha=.45)+geom_vline(xintercept=0,linewidth=.3,linetype=2)+geom_hline(yintercept=0,linewidth=.3,linetype=2)+scale_colour_manual(values=cols)+labs(title='DOR granulosa and insomnia PBMC: exploratory shared associations',subtitle=sprintf('%d common approved genes | %d strict concordant shared genes | %d AMA tissue replications',nrow(x),nrow(shared),nrow(rep)),x='GSE286918 DOR vs NOR, adjusted log2FC',y='GSE208668 insomnia vs control, adjusted log2FC',colour=NULL,caption='Both cohort BH FDR<0.05, |log2FC|>=0.5; BH of max(pDOR,pinsomnia) across all common genes<0.05.\nThe primary DOR blood discovery remains null; these are independent disease cohorts, with no measured joint clinical phenotype.')+theme_nature(8)+theme(legend.position='top')
# Avoid font lookup differences across PDF devices; raster and SVG remain R-rendered.
ggsave(file.path(F,'GC_insomnia_cross_disease.pdf'),p,width=183,height=145,units='mm',device=grDevices::pdf,family='Helvetica',useDingbats=FALSE)
ggsave(file.path(F,'GC_insomnia_cross_disease.png'),p,width=183,height=145,units='mm',dpi=300,device=ragg::agg_png)
ggsave(file.path(F,'GC_insomnia_cross_disease.svg'),p,width=183,height=145,units='mm',device=svglite::svglite)
writeLines(c('This tissue comparison was added after the primary DOR blood analysis yielded no significant genes and is therefore exploratory, not a preregistered primary endpoint.','Strict set requires both complete-cohort BH FDR<0.05 and absolute model log2FC>=0.5, same sign, and partial-conjunction BH FDR<0.05.','Partial-conjunction p=max(two two-sided model p-values), BH over every common approved measured gene before selecting significant overlaps.','GSE286918 models age_group + DOR group using TMM+voom; GSE208668 uses the source insomnia model and remains affected by study-group confounding.','GSE232306 replicates DOR tissue direction with FDR<0.05 and |log2FC|>=0.5 in AMA granulosa samples; it does not replicate the insomnia phenotype.','No patient-level DOR+insomnia specificity, causality, diagnosis or prospective performance follows from these separate cohorts.'),file.path(T,'METHODS_GC_cross_disease.txt'))
