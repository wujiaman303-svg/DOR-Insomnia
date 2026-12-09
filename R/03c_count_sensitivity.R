#!/usr/bin/env Rscript
# Deposited-count sensitivity only; frozen FPKM-based shared26/AMA-supported11 sets are read, never rewritten.
args<-commandArgs(trailingOnly=TRUE);ROOT<-normalizePath(if(length(args))args[1]else'.',mustWork=TRUE)
.libPaths(c(Sys.getenv('DOR_R_LIB',file.path(dirname(dirname(ROOT)),'work','Rlib')),.libPaths()))
for(p in c('edgeR','limma','readxl'))if(!requireNamespace(p,quietly=TRUE))stop('Missing package ',p)
D<-file.path(ROOT,'data','bulk');T<-file.path(ROOT,'tables','validation')
rd<-function(p,...)read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,quote='',comment.char='',...)
wr<-function(x,n)write.table(x,file.path(T,n),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
map<-rd(file.path(D,'ensembl_hgnc_verified.tsv'),header=FALSE,col.names=c('ensembl','symbol'));map<-map[!duplicated(map$ensembl),]
hg<-rd(file.path(D,'hgnc_complete_set.txt'));approved<-hg$symbol[hg$status=='Approved']
shared<-rd(file.path(ROOT,'tables','shared_GC_insomnia.tsv'));repl<-rd(file.path(ROOT,'tables','replicated_GC_insomnia.tsv'))
stopifnot(nrow(shared)==26,nrow(repl)==11,!anyDuplicated(shared$gene))
summaries<-list();candresults<-list();qas<-list();logs<-character()
for(acc in c('GSE193136','GSE232306')){
 message('Reading deposited count fields ',acc)
 a<-if(acc=='GSE193136')rd(gzfile(file.path(D,'GSE193136_4_genes_fpkm_expression.txt.gz')))else as.data.frame(readxl::read_xlsx(file.path(D,'GSE232306_1_genes_fpkm_expression.xlsx'),.name_repair='minimal'))
 cols<-grep('^count\\.(DOR|NOR)_[0-9]+$',names(a),value=TRUE)
 expected<-paste0('count.',rep(c('DOR','NOR'),each=6),'_',rep(1:6,2))
 if(length(cols)!=12L||!setequal(cols,expected)||anyDuplicated(cols))stop('Count sample namespace differs from declared12: ',acc)
 fpcols<-sub('^count\\.','FPKM.',cols)
 if(!all(fpcols%in%names(a)))stop('Missing paired expression fields: ',acc)
 # Align exact sample suffixes to the already audited public GSM metadata, not column position.
 m<-rd(file.path(T,paste0(acc,'_sample_metadata.tsv')))
 if(anyDuplicated(m$expression_column)||anyDuplicated(m$gsm))stop('Duplicate public sample key: ',acc)
 im<-match(fpcols,m$expression_column)
 if(anyNA(im)||length(im)!=nrow(m))stop('Count-to-public-sample mapping failed: ',acc)
 m<-m[im,,drop=FALSE];m$count_column<-cols;m$group<-factor(m$group,levels=c('NOR','DOR'))
 stopifnot(all(ifelse(startsWith(cols,'count.DOR_'),'DOR','NOR')==as.character(m$group)))
 cmat<-as.matrix(a[,cols,drop=FALSE]);storage.mode(cmat)<-'double'
 if(anyNA(cmat)||any(!is.finite(cmat))||any(cmat<0))stop('Count fields contain invalid values: ',acc)
 maxfraction<-max(abs(cmat-round(cmat)))
 if(maxfraction>1e-8)stop('Noninteger deposited count fields: ',acc,' maximum fractional part ',maxfraction)
 if(any(colSums(cmat)<=0))stop('Nonpositive count library size: ',acc)
 # Frozen primary feature representatives are used to compare normalization/model choice
 # without changing which assembled row represents a repeated approved symbol.
 # This selection uses the all-sample mean FPKM and never disease labels; inference uses counts only.
 fmat<-as.matrix(a[,fpcols,drop=FALSE]);storage.mode(fmat)<-'double'
 if(anyNA(fmat)||any(!is.finite(fmat))||any(fmat<0))stop('Invalid paired FPKM representative mapping')
 sym<-map$symbol[match(sub('\\.[0-9]+$','',a$gene_id),map$ensembl)]
 direct<-as.character(a$gene_name)%in%approved;sym[direct]<-as.character(a$gene_name[direct])
 good<-!is.na(sym)&nzchar(sym)&sym!='NA'&!grepl('^ENSG|;|,|///',sym)
 ord<-order(rowMeans(fmat),decreasing=TRUE);valid<-good[ord]&!duplicated(sym[ord]);chosen<-ord[valid]
 x<-cmat[chosen,,drop=FALSE];rownames(x)<-sym[chosen]
 expressed<-rowSums(edgeR::cpm(x)>=1)>=ceiling(.2*ncol(x));x<-x[expressed,,drop=FALSE]
 if(!nrow(x))stop('No genes survive count expression filter')
 rownames(m)<-cols
 form<-if(acc=='GSE193136')~age+group else ~group
 if(anyNA(m[,all.vars(form),drop=FALSE]))stop('Missing model field ',acc)
 design<-model.matrix(form,m)
 if(qr(design)$rank!=ncol(design))stop('Rank deficient model ',acc)
 y<-edgeR::DGEList(counts=x);y<-edgeR::calcNormFactors(y,method='TMM')
 v<-limma::voom(y,design,plot=FALSE);fit<-limma::eBayes(limma::lmFit(v,design))
 tab<-limma::topTable(fit,coef='groupDOR',number=Inf,sort.by='P',adjust.method='BH',confint=TRUE)
 tab$gene<-rownames(tab);tab$DEG<-tab$adj.P.Val<.05&abs(tab$logFC)>=.5
 tab<-tab[,c('gene',setdiff(names(tab),'gene'))]
 wr(tab,paste0(acc,'_count_sensitivity_DE.tsv'));wr(m,paste0(acc,'_count_sample_metadata.tsv'))
 wr(data.frame(sample=rownames(design),design,check.names=FALSE),paste0(acc,'_count_design.tsv'))
 wr(data.frame(gene_id=a$gene_id[chosen],approved_symbol=sym[chosen],count_filter_pass=expressed),paste0(acc,'_count_representative_audit.tsv'))
 qa<-data.frame(cohort=acc,input_rows=nrow(a),count_columns=length(cols),matched_GSM_records=nrow(m),unique_GSM_records=length(unique(m$gsm)),nonnegative_finite_integer=TRUE,max_fractional_count=maxfraction,n_DOR=sum(m$group=='DOR'),n_NOR=sum(m$group=='NOR'),approved_representatives_before_filter=length(chosen),genes_tested=nrow(tab),min_raw_library_size=min(colSums(cmat)),max_raw_library_size=max(colSums(cmat)))
 qas[[acc]]<-qa
 old<-rd(file.path(T,paste0(acc,'_DE.tsv')));common<-intersect(tab$gene,old$gene);j<-match(common,tab$gene);k<-match(common,old$gene)
 ii<-match(shared$gene,tab$gene);io<-match(shared$gene,old$gene)
 out<-data.frame(gene=shared$gene,cohort=acc,frozen_26_candidate=TRUE,frozen_11_AMA_supported=shared$gene%in%repl$gene,logFC_GC_discovery=shared$logFC_DOR,logFC_insomnia=shared$logFC_insomnia,logFC_FPKM=old$logFC[io],FDR_FPKM=old$adj.P.Val[io],logFC_count=tab$logFC[ii],P_count=tab$P.Value[ii],FDR_count=tab$adj.P.Val[ii],count_tested=!is.na(ii))
 out$count_FDR05_FC05<-out$count_tested&out$FDR_count<.05&abs(out$logFC_count)>=.5
 out$count_same_direction_GC_insomnia<-out$count_tested&sign(out$logFC_count)==sign(out$logFC_GC_discovery)&sign(out$logFC_count)==sign(out$logFC_insomnia)
 out$count_support<-out$count_FDR05_FC05&out$count_same_direction_GC_insomnia
 candresults[[acc]]<-out
 summaries[[acc]]<-data.frame(cohort=acc,model=paste(deparse(form),collapse=''),method='Deposited integer counts; TMM+voom; fixed primary gene representatives',genes_tested=nrow(tab),FDR05=sum(tab$adj.P.Val<.05),DEG_FDR05_FC05=sum(tab$DEG),min_FDR=min(tab$adj.P.Val),common_with_FPKM=length(common),effect_Pearson=cor(tab$logFC[j],old$logFC[k]),effect_Spearman=cor(tab$logFC[j],old$logFC[k],method='spearman'),candidate26_tested=sum(out$count_tested),candidate26_same_direction=sum(out$count_same_direction_GC_insomnia),candidate26_count_support=sum(out$count_support),frozen11_tested=sum(out$count_tested&out$frozen_11_AMA_supported),frozen11_count_support=sum(out$count_support&out$frozen_11_AMA_supported))
 message(paste(capture.output(print(summaries[[acc]],row.names=FALSE)),collapse='\n'))
}
summary<-do.call(rbind,summaries);candidate<-do.call(rbind,candresults)
wr(summary,'count_sensitivity_summary.tsv');wr(candidate,'candidate_count_sensitivity.tsv');wr(do.call(rbind,qas),'count_input_QA.tsv')
writeLines(capture.output(sessionInfo()),file.path(T,'sessionInfo_count_sensitivity.txt'))
writeLines(c('Deposited count columns were verified nonnegative finite integer, with exact12sample suffixes and one-to-one mapping to public GSM records for each cohort.','No FPKM values were submitted as counts. Inference used only deposited count fields after independent CPM>=1 in>=20% sample filtering, TMM normalization and limma-voom.','To isolate count-normalization/model choice, the all-sample-mean-FPKM representative row for each duplicated approved symbol was frozen to the existing primary analysis; count expression tests use those same gene/assembled rows. No disease labels influence representative selection.','Models match the original analysis: age+group forGSE193136 and group forGSE232306. BH uses every tested gene in each complete count comparison.','The26candidate and11FPKM-supported sets were frozen before this sensitivity analysis and were not reselected or rewritten. Count support requires countFDR<.05, absolute log2FC>=.5 and direction matching both frozenGCdiscovery andinsomnia coefficients.','These are deposited count estimates. Integer fields do not independently establish the original read-assignment validity; GSE193136 assembledMSTRG annotation and multiple same-symbol rows remain limitations.','Sensitivity results are exploratory and do not resolve GSE208668 source-study confounding or establish patient-level comorbidity.'),file.path(T,'METHODS_count_sensitivity.txt'))
