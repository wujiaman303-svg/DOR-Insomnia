#!/usr/bin/env Rscript
# Run with --install to create a project-local R library; no global changes.
args<-commandArgs(trailingOnly=TRUE)
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
ROOT<-normalizePath(file.path(dirname(script),'..'))
lib<-Sys.getenv('DOR_R_LIB',file.path(ROOT,'.Rlib'))
dir.create(lib,recursive=TRUE,showWarnings=FALSE);.libPaths(c(lib,.libPaths()))
cran<-c('Matrix','ggplot2','igraph','irlba','Rtsne','FNN','nnls','BiocManager',
 'uwot','png','patchwork','ggrepel','svglite','ragg','readxl')
bioc<-c('limma','edgeR')
missing<-c(cran,bioc)[!vapply(c(cran,bioc),requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)&&'--install'%in%args){
 install.packages(intersect(missing,cran),lib=lib,repos='https://cloud.r-project.org')
 if(length(intersect(missing,bioc)))BiocManager::install(intersect(missing,bioc),lib=lib,ask=FALSE,update=FALSE)
}
result<-data.frame(package=c(cran,bioc),version=vapply(c(cran,bioc),function(p){
 if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else NA_character_},''))
write.table(result,file.path(ROOT,'R/package_versions.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
print(result,row.names=FALSE)
if(anyNA(result$version))stop('Missing dependencies. Run Rscript R/00_dependencies.R --install.')
cat('Project library:',lib,'\n')
