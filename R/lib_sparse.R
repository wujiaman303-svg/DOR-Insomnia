# Sparse raw-count helpers for an explicit R analysis.
# These functions do not relabel clinical phenotypes or reproduce unavailable
# Seurat/SCENIC/CellChat results. QC, markers and thresholds are caller supplied.

read_10x_mtx <- function(path, sample_id, gene_expression_only=TRUE,
                          matrix_file=NULL,features_file="features.tsv.gz",barcodes_file="barcodes.tsv.gz") {
  matrix_name<-if(!is.null(matrix_file)) matrix_file else if(file.exists(file.path(path,"matrix.mtx.gz"))) "matrix.mtx.gz" else "counts.mtx.gz"
  need <- c(matrix_name, features_file, barcodes_file)
  stopifnot(all(file.exists(file.path(path, need))))
  counts <- Matrix::readMM(gzfile(file.path(path, need[1])))
  counts <- methods::as(counts, "CsparseMatrix")
  features <- read.delim(gzfile(file.path(path, need[2])), header=FALSE,
                         stringsAsFactors=FALSE, quote="", check.names=FALSE)
  barcodes <- read.delim(gzfile(file.path(path, need[3])), header=FALSE,
                         stringsAsFactors=FALSE, quote="")[[1]]
  stopifnot(nrow(counts)==nrow(features), ncol(counts)==length(barcodes),
            all(is.finite(counts@x)), all(counts@x>=0), !anyDuplicated(barcodes))
  if (gene_expression_only && ncol(features)>=3) {
    keep <- features[[3]]=="Gene Expression"
    counts <- counts[keep,,drop=FALSE]; features <- features[keep,,drop=FALSE]
  }
  symbols <- if(ncol(features)>=2) features[[2]] else features[[1]]
  bad <- is.na(symbols) | symbols==""
  symbols[bad] <- features[[1]][bad]
  # Sum duplicate symbols while preserving the original ID-to-symbol mapping.
  unique_symbols <- unique(symbols)
  if(anyDuplicated(symbols)) {
    mapper <- Matrix::sparseMatrix(i=match(symbols,unique_symbols),
                                   j=seq_along(symbols),x=1,
                                   dims=c(length(unique_symbols),length(symbols)))
    counts <- mapper %*% counts
  }
  rownames(counts) <- unique_symbols
  colnames(counts) <- paste(sample_id,barcodes,sep="_")
  list(counts=counts, features=features,
       cells=data.frame(cell=colnames(counts),barcode=barcodes,
                        sample_id=sample_id,stringsAsFactors=FALSE))
}

merge_sparse_counts <- function(objects) {
  stopifnot(length(objects)>0)
  genes <- unique(unlist(lapply(objects,function(z) rownames(z$counts))))
  mapped <- lapply(objects,function(z) {
    old <- z$counts
    mapping <- Matrix::sparseMatrix(i=match(rownames(old),genes),
                                   j=seq_len(nrow(old)),x=1,
                                   dims=c(length(genes),nrow(old)))
    out <- mapping %*% old
    rownames(out)<-genes; colnames(out)<-colnames(old)
    out
  })
  out <- do.call(cbind,mapped)
  stopifnot(!anyDuplicated(colnames(out)))
  list(counts=out,cells=do.call(rbind,lapply(objects,`[[`,"cells")))
}

sparse_qc <- function(counts, min_features=200, max_features=8000,
                      max_percent_mt=20, min_counts=0) {
  lib <- Matrix::colSums(counts)
  genes <- Matrix::colSums(counts>0)
  mito <- grepl("^MT-",toupper(rownames(counts)))
  percent_mt <- if(any(mito)) 100*Matrix::colSums(counts[mito,,drop=FALSE])/pmax(lib,1) else rep(NA_real_,ncol(counts))
  # When no mitochondrial symbols exist, leave the mitochondrial QC unavailable.
  keep <- genes>=min_features & genes<max_features & lib>=min_counts &
    (is.na(percent_mt) | percent_mt<max_percent_mt)
  data.frame(cell=colnames(counts),nCount_RNA=lib,nFeature_RNA=genes,
             percent_mt=percent_mt,pass_qc=keep,row.names=NULL)
}

sparse_lognorm <- function(counts, scale_factor=10000) {
  lib <- Matrix::colSums(counts)
  norm <- counts %*% Matrix::Diagonal(x=scale_factor/pmax(lib,1))
  dimnames(norm) <- dimnames(counts)
  norm@x <- log1p(norm@x)
  norm
}

choose_hvgs <- function(lognorm, n=2000, min_cells=3, exclude_mito=TRUE) {
  # Transparent mean-adjusted dispersion on log-normalized counts;
  # this is not labelled Seurat VST or batch-corrected HVG selection.
  mean <- Matrix::rowMeans(lognorm)
  square <- lognorm; square@x <- square@x^2
  variance <- pmax(Matrix::rowMeans(square)-mean^2,0)
  detected <- Matrix::rowSums(lognorm>0)
  score <- variance/pmax(mean,1e-8)
  eligible <- detected>=min_cells & variance>0
  if(exclude_mito) eligible <- eligible & !grepl("^MT-",toupper(rownames(lognorm)))
  index <- which(eligible)
  index <- index[order(score[index],decreasing=TRUE)]
  rownames(lognorm)[head(index,n)]
}

sparse_embedding <- function(lognorm,hvgs,pcs=30,k=15,resolution=1,
                              seed=20261207,tsne_max=20000,cache_file=NULL) {
  stopifnot(requireNamespace("irlba",quietly=TRUE),requireNamespace("FNN",quietly=TRUE),
            requireNamespace("igraph",quietly=TRUE))
  set.seed(seed)
  if(!is.null(cache_file)&&file.exists(cache_file)) {
    cached<-readRDS(cache_file)
    if(identical(cached$cells,colnames(lognorm))&&identical(cached$hvgs,hvgs)) {
      fit<-cached$fit;clusters<-cached$clusters;graph<-cached$graph
      message('Reusing cached PCA and Leiden graph')
    } else stop('Embedding cache does not match cells/HVGs.')
  } else {
  npc <- min(pcs,length(hvgs)-1,ncol(lognorm)-1)
  fit <- irlba::prcomp_irlba(t(lognorm[hvgs,,drop=FALSE]),n=npc,
                            center=TRUE,scale.=TRUE)
  knn <- FNN::get.knn(fit$x,k=min(k,nrow(fit$x)-1))
  edges <- cbind(rep(seq_len(nrow(fit$x)),each=ncol(knn$nn.index)),
                 as.vector(t(knn$nn.index)))
  graph <- igraph::graph_from_edgelist(edges,directed=FALSE)
  graph <- igraph::simplify(graph,remove.multiple=TRUE,remove.loops=TRUE)
  args <- list(graph=graph,objective_function="modularity",n_iterations=3)
  formal_names <- names(formals(igraph::cluster_leiden))
  if("resolution" %in% formal_names) args$resolution<-resolution else args$resolution_parameter<-resolution
  clusters <- igraph::membership(do.call(igraph::cluster_leiden,args))
  names(clusters) <- colnames(lognorm)
  if(!is.null(cache_file))saveRDS(list(fit=fit,clusters=clusters,graph=graph,cells=colnames(lognorm),hvgs=hvgs),cache_file)
  }
  rownames(fit$x)<-colnames(lognorm)
  message('PCA and Leiden ready; computing t-SNE for ',nrow(fit$x),' cells')
  # t-SNE coordinates are labelled tSNE; only plotting may use a subset.
  vis <- if(nrow(fit$x)>tsne_max) sort(sample(nrow(fit$x),tsne_max)) else seq_len(nrow(fit$x))
  coords <- NULL
  if(requireNamespace("Rtsne",quietly=TRUE) && length(vis)>100) {
    set.seed(seed)
    tsne <- Rtsne::Rtsne(fit$x[vis,,drop=FALSE],dims=2,pca=FALSE,
                         perplexity=min(30,floor((length(vis)-1)/3)),
                         check_duplicates=FALSE,verbose=FALSE,num_threads=1)
    coords <- data.frame(cell=colnames(lognorm)[vis],tSNE1=tsne$Y[,1],tSNE2=tsne$Y[,2])
  }
  list(pca=fit$x,clusters=clusters,graph=graph,coordinates=coords,hvgs=hvgs)
}

marker_cluster_annotation <- function(lognorm,clusters,marker_sets,min_matched=2,
                                      min_margin=0.1) {
  stopifnot(length(clusters)==ncol(lognorm))
  groups <- factor(clusters)
  membership <- Matrix::sparseMatrix(i=seq_along(groups),j=as.integer(groups),x=1,
                                      dims=c(length(groups),nlevels(groups)))
  avg <- lognorm %*% membership %*% Matrix::Diagonal(x=1/as.numeric(table(groups)))
  rownames(avg)<-rownames(lognorm); colnames(avg)<-levels(groups)
  genes <- intersect(unique(unlist(marker_sets)),rownames(lognorm))
  dense <- as.matrix(avg[genes,,drop=FALSE])
  scaled <- t(scale(t(dense)))
  scaled[!is.finite(scaled)]<-0
  matched <- lapply(marker_sets,intersect,y=genes)
  scores <- vapply(matched,function(gs) {
    if(length(gs)<min_matched) return(rep(-Inf,ncol(avg)))
    colMeans(scaled[gs,,drop=FALSE])
  },numeric(ncol(avg)))
  if(is.null(dim(scores))) scores<-matrix(scores,ncol=length(marker_sets))
  rownames(scores)<-levels(groups); colnames(scores)<-names(marker_sets)
  annotation <- apply(scores,1,function(s) {
    order<-order(s,decreasing=TRUE)
    if(!is.finite(s[order[1]]) || (length(order)>1 && s[order[1]]-s[order[2]]<min_margin)) return("Unresolved")
    names(s)[order[1]]
  })
  cluster_table <- data.frame(cluster=levels(groups),celltype=unname(annotation),scores,
                             check.names=FALSE,row.names=NULL)
  list(celltype=unname(annotation[as.character(clusters)]),cluster_table=cluster_table,
       matched_markers=matched,cluster_means=avg)
}

mean_gene_score <- function(lognorm,genes) {
  present<-intersect(genes,rownames(lognorm))
  if(!length(present)) stop("No signature genes map to expression features")
  out<-Matrix::colMeans(lognorm[present,,drop=FALSE])
  attr(out,"present_genes")<-present
  attr(out,"missing_genes")<-setdiff(genes,present)
  out
}

sample_score_comparison <- function(cells,score="score",sample="sample_id",
                                     group="clinical_label",case_label,
                                     control_label="Control",stratum=NULL) {
  stopifnot(all(c(score,sample,group,stratum) %in% names(cells)))
  gnames<-c(sample,group,stratum)
  aggregated<-aggregate(cells[[score]],cells[gnames],mean,na.rm=TRUE)
  names(aggregated)[ncol(aggregated)]<-"mean_score"
  strata<-if(is.null(stratum)) list(All=aggregated) else split(aggregated,aggregated[[stratum]])
  tests<-lapply(names(strata),function(key) {
    d<-strata[[key]];x<-d$mean_score[d[[group]]==case_label];y<-d$mean_score[d[[group]]==control_label]
    ncase<-length(x);ncontrol<-length(y)
    p<-if(min(ncase,ncontrol)>=2) suppressWarnings(wilcox.test(x,y,exact=TRUE)$p.value) else NA_real_
    data.frame(stratum=key,n_case=ncase,n_control=ncontrol,
               mean_case=if(ncase) mean(x) else NA_real_,
               mean_control=if(ncontrol) mean(y) else NA_real_,
               difference=if(ncase&&ncontrol) mean(x)-mean(y) else NA_real_,p_value=p)
  })
  test_table<-do.call(rbind,tests)
  test_table$q_value<-p.adjust(test_table$p_value,method="BH")
  list(sample_scores=aggregated,tests=test_table)
}

pseudobulk_by_sample <- function(counts,cells,sample="sample_id",celltype="celltype") {
  stopifnot(identical(colnames(counts),cells$cell))
  id<-interaction(cells[[sample]],cells[[celltype]],drop=TRUE,sep="::")
  membership<-Matrix::sparseMatrix(i=seq_len(nrow(cells)),j=as.integer(id),x=1,
                                   dims=c(nrow(cells),nlevels(id)))
  bulk<-counts %*% membership
  colnames(bulk)<-levels(id); rownames(bulk)<-rownames(counts)
  keys<-unique(data.frame(pseudobulk=as.character(id),sample=cells[[sample]],
                           celltype=cells[[celltype]],stringsAsFactors=FALSE))
  keys<-keys[match(levels(id),keys$pseudobulk),]
  keys$n_cells<-as.integer(table(id))
  list(counts=bulk,metadata=keys)
}
