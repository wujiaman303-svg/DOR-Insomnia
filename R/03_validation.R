#!/usr/bin/env Rscript
# Independent DOR granulosa tissue comparisons. No primary blood threshold is changed.
args <- commandArgs(trailingOnly=TRUE)
ROOT <- normalizePath(if(length(args)) args[1] else '.',mustWork=TRUE)
.libPaths(c(Sys.getenv('DOR_R_LIB',file.path(dirname(dirname(ROOT)),'work','Rlib')),.libPaths()))
for(pkg in c('limma','ggplot2','readxl','patchwork','edgeR')) if(!requireNamespace(pkg,quietly=TRUE))stop('Missing R package: ',pkg)
library(ggplot2); library(patchwork)
source(file.path(ROOT,'R','style.R'))
grDevices::pdfFonts(Arial=grDevices::pdfFonts()$Helvetica)
D <- file.path(ROOT,'data','bulk'); T <- file.path(ROOT,'tables','validation'); F <- file.path(ROOT,'figures','validation')
dir.create(T,recursive=TRUE,showWarnings=FALSE);dir.create(F,recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(x,name)write.table(x,file.path(T,name),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
read_tsv <- function(p,...) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,quote='',comment.char='',...)
M <- read_tsv(file.path(ROOT,'sample_manifest.tsv'))
map <- read_tsv(file.path(D,'ensembl_hgnc_verified.tsv'),header=FALSE,col.names=c('ensembl','symbol'))
hgnc <- read_tsv(file.path(D,'hgnc_complete_set.txt')); approved <- hgnc$symbol[hgnc$status=='Approved']
map$ensembl <- sub('\\.[0-9]+$','',map$ensembl);map <- map[!duplicated(map$ensembl),]
log_lines <- character();note <- function(x){message(x);log_lines <<- c(log_lines,x)}
characteristic <- function(x,key){ss <- strsplit(x,' | ',fixed=TRUE);vapply(ss,function(z){v<-z[startsWith(z,paste0(key,': '))];if(length(v)==1)substring(v,nchar(key)+3)else NA_character_},character(1))}
metadata <- function(acc,cols){
 m <- M[M$series==acc,,drop=FALSE]
 if(acc=='GSE274832'){
  key<-m$title;groups<-characteristic(m$characteristics,'condition')
  m$group<-ifelse(groups=='normal ovarian reserve (NOR)','NOR',ifelse(groups=='diminished ovarian reserve (DOR)','DOR',NA))
  colkey<-cols
 }else if(acc=='GSE193136'){
  key<-sub('^Ovarian granulosa cells-','',m$title);key<-sub('_rep','_',key,fixed=TRUE)
  m$group<-ifelse(startsWith(key,'DOR_'),'DOR',ifelse(startsWith(key,'NOR_'),'NOR',NA))
  m$age<-as.numeric(characteristic(m$characteristics,'age'));colkey<-sub('^FPKM\\.','',cols)
 }else if(acc=='GSE232306'){
  key<-m$title;groups<-characteristic(m$characteristics,'phenotype')
  m$group<-ifelse(groups=='normal ovarian reserve','NOR',ifelse(groups=='diminished ovarian reserve','DOR',NA));colkey<-sub('^FPKM\\.','',cols)
 }else if(acc=='GSE286918'){
  key<-sub('.*No([0-9]+)$','\\1',m$title)
  if(any(!grepl('No[0-9]+$',m$title)))stop('Unexpected GSE286918 sample title')
  groups<-characteristic(m$characteristics,'disease group')
  m$group<-ifelse(groups=='normal ovarian reserve','NOR',ifelse(groups=='diminished ovarian reserve','DOR',NA))
  ag<-characteristic(m$characteristics,'age group')
  m$age_group<-factor(ifelse(ag=='<35 Y/O','young',ifelse(ag=='>=35 Y/O','older',NA)),levels=c('young','older'))
  colkey<-sub('^(DOR|NOR)[HL]','',cols)
 }
 if(anyDuplicated(key))stop('Nonunique public sample key: ',acc)
 i<-match(colkey,key);if(anyNA(i))stop('Unmatched expression sample: ',acc,': ',paste(cols[is.na(i)],collapse=','))
 m<-m[i,,drop=FALSE];m$expression_column<-cols;m$group<-factor(m$group,levels=c('NOR','DOR'))
 if(anyNA(m$group))stop('Missing phenotype: ',acc)
 if(acc=='GSE286918'){
  if(anyNA(m$age_group))stop('Missing age group')
  # Cross-check only after deriving labels from public characteristics.
  stopifnot(all(ifelse(startsWith(cols,'DOR'),'DOR','NOR')==as.character(m$group)))
  stopifnot(all(ifelse(grepl('^[A-Z]+L',cols),'young','older')==as.character(m$age_group)))
 }
 rownames(m)<-cols;m
}
prepare <- function(acc){
 note(paste('Reading',acc))
 if(acc=='GSE274832') {a<-read_tsv(gzfile(file.path(D,'GSE274832_gene_fpkm.xls.gz'))); cols<-grep('^(DOR|NOR)[0-9]+$',names(a),value=TRUE)}
 if(acc=='GSE193136') {a<-read_tsv(gzfile(file.path(D,'GSE193136_4_genes_fpkm_expression.txt.gz')));cols<-grep('^FPKM\\.(DOR|NOR)_[0-9]+$',names(a),value=TRUE)}
 if(acc=='GSE232306') {a<-as.data.frame(readxl::read_xlsx(file.path(D,'GSE232306_1_genes_fpkm_expression.xlsx'),.name_repair='minimal'));cols<-grep('^FPKM\\.(DOR|NOR)_[0-9]+$',names(a),value=TRUE)}
 if(acc=='GSE286918') {a<-as.data.frame(readxl::read_xlsx(file.path(D,'GSE286918_count.xlsx'),.name_repair='minimal'));cols<-grep('^(DOR|NOR)[HL][0-9]+$',names(a),value=TRUE)}
 if(!length(cols))stop('No expression columns ',acc)
 x<-as.matrix(a[,cols,drop=FALSE]);storage.mode(x)<-'double'
 if(anyNA(x)||any(x<0)||any(!is.finite(x)))stop('Invalid expression ',acc)
 if(acc=='GSE286918'&&any(abs(x-round(x))>1e-7))stop('Expected deposited integer counts')
 sym<-map$symbol[match(sub('\\.[0-9]+$','',a$gene_id),map$ensembl)]
 src<-ifelse(is.na(sym),'unresolved','HGNC_Ensembl')
 if('gene_name'%in%names(a)){
  direct<-as.character(a$gene_name)%in%approved
  sym[direct]<-as.character(a$gene_name[direct]);src[direct]<-'approved_HGNC_deposited_gene_name'
 }
 write_tsv(data.frame(gene_id=a$gene_id,deposited_gene_name=if('gene_name'%in%names(a))as.character(a$gene_name)else NA_character_,approved_symbol=sym,resolution=src),paste0(acc,'_gene_mapping_audit.tsv'))
 good<-!is.na(sym)&nzchar(sym)&sym!='NA'&!grepl('^ENSG|;|,|///',sym)
 # Selection never uses group labels: choose highest mean expression for a repeated symbol.
 o<-order(rowMeans(x),decreasing=TRUE); x<-x[o,,drop=FALSE];sym<-sym[o];good<-good[o]
 keep<-good&!duplicated(sym);x<-x[keep,,drop=FALSE];rownames(x)<-sym[keep]
 m<-metadata(acc,cols)
 write_tsv(m,paste0(acc,'_sample_metadata.tsv'))
 if(acc=='GSE286918') {cpm<-edgeR::cpm(x);expressed<-rowSums(cpm>=1)>=ceiling(.2*ncol(x))}else expressed<-rowSums(x>=1)>=ceiling(.2*ncol(x))
 x<-x[expressed,,drop=FALSE]
 note(sprintf('%s: %d genes with independent expression filter; %d DOR / %d NOR; format %s',acc,nrow(x),sum(m$group=='DOR'),sum(m$group=='NOR'),ifelse(acc=='GSE286918','integer count','FPKM')))
 list(x=x,m=m,acc=acc)
}
all_results<-list();summaries<-list();plots<-list();objects<-list()
fit_one<-function(z,tag=z$acc,formula=~group,is_count=identical(z$acc,'GSE286918'),label='main'){
 x<-z$x;m<-z$m
 if(anyNA(m[,all.vars(formula),drop=FALSE]))stop('Missing modeled covariate')
 design<-model.matrix(formula,data=m);if(qr(design)$rank!=ncol(design))stop('Nonidentifiable model: ',tag)
 coef<-match('groupDOR',colnames(design));if(is.na(coef))stop('Missing DOR contrast')
 if(is_count){
  y<-edgeR::DGEList(counts=x);y<-edgeR::calcNormFactors(y,method='TMM')
  v<-limma::voom(y,design,plot=FALSE);fit<-limma::eBayes(limma::lmFit(v,design));expr<-v$E
 }else{
  expr<-log2(x+1);fit<-limma::eBayes(limma::lmFit(expr,design),trend=TRUE)
 }
 res<-limma::topTable(fit,coef=coef,number=Inf,sort.by='P',adjust.method='BH',confint=TRUE)
 res$gene<-rownames(res);res$DEG<-res$adj.P.Val<.05&abs(res$logFC)>=.5;res$cohort<-tag
 res$direction<-ifelse(res$DEG,ifelse(res$logFC>0,'Up','Down'),'NS')
 res<-res[,c('gene','cohort',setdiff(names(res),c('gene','cohort')))]
 write_tsv(res,paste0(tag,'_DE.tsv'));write_tsv(data.frame(sample=rownames(design),design,check.names=FALSE),paste0(tag,'_design.tsv'))
 summary<-data.frame(cohort=tag,analysis=label,n_DOR=sum(m$group=='DOR'),n_NOR=sum(m$group=='NOR'),genes_tested=nrow(res),DEG_FDR05_FC05=sum(res$DEG),FDR05=sum(res$adj.P.Val<.05),min_FDR=min(res$adj.P.Val),model=paste(deparse(formula),collapse=''),method=ifelse(is_count,'TMM + limma voom','log2(FPKM+1) + limma trend'))
 note(paste(capture.output(print(summary,row.names=FALSE)),collapse='\n'))
 all_results[[tag]]<<-res;summaries[[tag]]<<-summary
 plots[[tag]]<<-ggplot(res,aes(logFC,-log10(pmax(adj.P.Val,1e-300)),colour=direction))+geom_point(size=.55,alpha=.45)+geom_vline(xintercept=c(-.5,.5),linetype=2,linewidth=.3)+geom_hline(yintercept=-log10(.05),linetype=2,linewidth=.3)+scale_colour_manual(values=c(Up=NPG[1],Down=NPG[2],NS='#B9B9B9'))+labs(title=tag,subtitle=sprintf('%d DOR / %d NOR | %d genes meet both fixed thresholds',sum(m$group=='DOR'),sum(m$group=='NOR'),sum(res$DEG)),x='Model log2 fold change (DOR vs NOR)',y=expression(-log[10]('BH FDR')))+theme_nature(8)+theme(legend.position='none')
 list(res=res,expr=expr,m=m)
}
for(acc in c('GSE274832','GSE193136','GSE232306','GSE286918')){
 z<-prepare(acc);form<-if(acc=='GSE193136')~age+group else if(acc=='GSE286918')~age_group+group else ~group
 objects[[acc]]<-fit_one(z,formula=form)
 if(acc=='GSE286918')for(ag in c('young','older')){
  zz<-z;ii<-z$m$age_group==ag;zz$x<-z$x[,ii,drop=FALSE];zz$m<-z$m[ii,,drop=FALSE]
  zz$x<-zz$x[rowSums(edgeR::cpm(zz$x)>=1)>=ceiling(.2*ncol(zz$x)),,drop=FALSE]
  fit_one(zz,tag=paste0(acc,'_',ag),formula=~group,label='age_stratum_sensitivity')
 }
}
write_tsv(do.call(rbind,summaries),'cohort_DE_summary.tsv')
saveRDS(list(results=all_results,summaries=summaries),file.path(T,'validation_results.rds'))
# Display same fixed primary thresholds in all four external cohorts.
fig<-wrap_plots(plots[c('GSE274832','GSE193136','GSE232306','GSE286918')],ncol=2)+plot_annotation(title='Independent DOR granulosa-cell datasets',subtitle='Tissue-level comparisons; these cohorts contain no measured insomnia phenotype',caption='Primary DOR blood discovery: no genes pass BH FDR<0.05.\nExternal tissue associations do not establish a clinical comorbidity signature.')
save_reference(fig,file.path(F,'external_DOR_volcanoes'),width=183,height=160)
# Rank candidates were chosen upstream without using these four external cohorts.
cpath<-file.path(ROOT,'tables','exploratory_ranked_candidates.tsv')
if(file.exists(cpath)){
 cand<-read_tsv(cpath);cand<-head(cand,30L)
 note('Candidate analysis uses the first30 previously ranked blood candidates, without external tissue-driven reselection. All labels remain exploratory.')
 cr<-do.call(rbind,lapply(names(all_results),function(tag){rr<-all_results[[tag]];k<-match(cand$gene,rr$gene);out<-data.frame(gene=cand$gene,cohort=tag,logFC_blood_DOR=cand$logFC_DOR,logFC_blood_insomnia=cand$logFC_insomnia,logFC_tissue=rr$logFC[k],FDR_tissue=rr$adj.P.Val[k],P_tissue=rr$P.Value[k],same_direction_DOR=sign(rr$logFC[k])==sign(cand$logFC_DOR),same_direction_insomnia=sign(rr$logFC[k])==sign(cand$logFC_insomnia),CI_L=rr$CI.L[k],CI_R=rr$CI.R[k]);out$evidence_label<-'Exploratory tissue consistency; not validated comorbidity';out}))
 write_tsv(cr,'exploratory_candidate_tissue_consistency.tsv')
 h<-cr[cr$cohort%in%c('GSE274832','GSE193136','GSE232306','GSE286918'),];h$gene<-factor(h$gene,levels=rev(cand$gene));h$cohort<-factor(h$cohort,levels=c('GSE274832','GSE193136','GSE232306','GSE286918'))
 h$FDR_significant<-!is.na(h$FDR_tissue)&h$FDR_tissue<.05
 lim<-max(abs(h$logFC_tissue),na.rm=TRUE)
 p<-ggplot(h,aes(cohort,gene,fill=logFC_tissue))+geom_tile(colour='white',linewidth=.25)+geom_point(data=h[h$FDR_significant,],shape=21,size=1.3,fill=NA,colour='black',stroke=.35)+scale_fill_gradient2(low=NPG[2],mid='white',high=NPG[1],limits=c(-lim,lim),na.value='#CCCCCC')+labs(title='Exploratory blood-ranked candidates in DOR granulosa cells',subtitle='Fixed first30 blood candidates | circles: BH FDR<0.05 within each complete external gene test',x=NULL,y=NULL,fill='Tissue log2FC',caption='Primary DOR blood FDR criterion was unmet. Tissue association does not validate clinical comorbidity. Grey: not tested/detected.')+theme_nature(8)+theme(axis.text.x=element_text(angle=25,hjust=1),legend.position='right')
 save_reference(p,file.path(F,'exploratory_candidate_tissue_consistency'),width=183,height=180)
}
writeLines(log_lines,file.path(T,'validation_analysis_log.txt'))
writeLines(capture.output(sessionInfo()),file.path(T,'sessionInfo_validation.txt'))
writeLines(c('External granulosa analysis uses no insomnia measurements; it is tissue consistency analysis only.','All primary cohort DE tables apply BH across every independently filtered tested gene, fixedFDR<0.05 and |log2FC|>=0.5.','GSE274832/GSE193136/GSE232306 use deposited FPKM; log2(FPKM+1), independent FPKM>=1 in>=20% of samples.','GSE193136 includes age covariate from exact public GSM characteristics; GSE232306 lacks numeric public ages and is an advanced-maternal-age cohort.','GSE286918 uses integer counts, CPM>=1 in>=20% independent filtering, TMM+voom, age_group adjusted main contrast; young/older contrasts are secondary sensitivity analyses.','Genes with duplicate symbol retain the highest overall mean row, chosen without group labels. All symbols are restricted to freshly downloaded approved HGNC symbols: use an approved deposited gene_name when available, otherwise an unambiguous HGNC Ensembl match (ensembl_hgnc_verified.tsv); see data/bulk/hgnc_provenance.json.','GSE193136 includes assembled MSTRG rows; approved deposited gene_name resolves those rows and duplicate symbols retain the highest-mean row. This assembly-based annotation has residual uncertainty. Candidate list is upstream fixed first30 rank candidates. No external tissue significance is used to create a significant primary blood overlap.','Original193136 and232306 files also include count columns; this reproduction uses FPKM to maintain the prescribed primary analysis and records the count availability for later independently planned sensitivity analysis.'),file.path(T,'METHODS_validation.txt'))
