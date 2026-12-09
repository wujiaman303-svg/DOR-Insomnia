#!/usr/bin/env Rscript
# Observed-data analysis only. Usage: Rscript R/01_bulk.R ROOT
args <- commandArgs(trailingOnly = TRUE)
ROOT <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
.libPaths(c(Sys.getenv("DOR_R_LIB", file.path(dirname(dirname(ROOT)), "work", "Rlib")), .libPaths()))
if (!requireNamespace("limma", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE)) stop("Install limma and ggplot2 before running.")
library(ggplot2)
D <- file.path(ROOT, "data", "bulk"); T <- file.path(ROOT, "tables"); F <- file.path(ROOT, "figures", "bulk")
dir.create(T, recursive = TRUE, showWarnings = FALSE); dir.create(F, recursive = TRUE, showWarnings = FALSE)
NPG <- c(Up = "#E64B35", Down = "#4DBBD5", NS = "#B8BCC2", NOR = "#4DBBD5", DOR = "#E64B35", Control = "#4DBBD5", Insomnia = "#E64B35")
log_lines <- character()
logit <- function(x) { message(x); log_lines <<- c(log_lines, x) }
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
read_tsv <- function(path, ...) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "", ...)
export <- function(plot, name, w = 7, h = 5) {
  ggsave(file.path(F, paste0(name, ".pdf")), plot = plot, width = w, height = h, device = grDevices::pdf, family = "Helvetica", useDingbats = FALSE)
  ggsave(file.path(F, paste0(name, ".png")), plot = plot, width = w, height = h, dpi = 300, device = function(filename, width, height, units, res, ...) grDevices::png(filename, width = width, height = height, units = units, res = res, type = if (capabilities("aqua")) "quartz" else getOption("bitmapType"), ...))
}
base_theme <- theme_classic(base_size = 11, base_family = "sans") + theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9), axis.text = element_text(colour = "black"), legend.title = element_blank(), plot.caption = element_text(hjust = 0, size = 8))
filter_matrix <- function(x) x[rowSums(is.finite(x)) == ncol(x) & apply(x, 1L, var) > 0, , drop = FALSE]
# Fixed primary definition, not changed to force an overlap.
call_de <- function(x) is.finite(x$adj.P.Val) & x$adj.P.Val < 0.05 & abs(x$logFC) >= 0.5
fit_de <- function(x, meta, formula, tag) {
  if (anyNA(meta[, all.vars(formula), drop = FALSE])) stop(paste(tag, "has missing model variables; no silent complete-case removal."))
  design <- model.matrix(formula, data = meta)
  write_tsv(data.frame(sample = rownames(design), design, check.names = FALSE), file.path(T, paste0(tag, "_design.tsv")))
  if (qr(design)$rank != ncol(design)) stop(paste(tag, "design is rank deficient; no unidentifiable group coefficient is estimated."))
  group_coef <- grep("^group", colnames(design), value = TRUE)
  if (length(group_coef) != 1L) stop("Expected one disease-versus-reference coefficient.")
  fit <- limma::eBayes(limma::lmFit(x, design), trend = TRUE)
  res <- limma::topTable(fit, coef = group_coef, number = Inf, sort.by = "none", adjust.method = "BH")
  res$gene <- rownames(res); res$symbol <- res$gene
  res$DEG <- call_de(res)
  res$direction <- ifelse(res$DEG, ifelse(res$logFC > 0, "Up", "Down"), "NS")
  res <- res[, c("gene", "symbol", setdiff(names(res), c("gene", "symbol")))]
  res <- res[order(res$adj.P.Val, -abs(res$logFC)), , drop = FALSE]
  write_tsv(res, file.path(T, paste0(tag, "_DE.tsv")))
  logit(sprintf("%s: %d genes tested; %d DEGs (BH FDR<0.05 and |log2FC|>=0.5); design %s.", tag, nrow(res), sum(res$DEG), paste(deparse(formula), collapse = "")))
  res
}
volcano <- function(res, name, title, subtitle) {
  v <- res; v$neglogFDR <- -log10(pmax(v$adj.P.Val, .Machine$double.xmin))
  label <- head(v[v$DEG, , drop = FALSE], 10L)
  p <- ggplot(v, aes(logFC, neglogFDR, colour = direction)) + geom_point(size = 0.65, alpha = 0.45) + geom_vline(xintercept = c(-0.5, 0.5), linetype = 2, linewidth = 0.3) + geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.3) + geom_text(data = label, aes(label = gene), size = 2.3, check_overlap = TRUE, vjust = -0.5, show.legend = FALSE) + scale_colour_manual(values = NPG[c("Up", "Down", "NS")], drop = FALSE) + labs(title = title, subtitle = subtitle, x = "Model log2 fold change", y = expression(-log[10]("BH FDR")), caption = sprintf("%d tested genes; %d pass both fixed primary thresholds.", nrow(res), sum(res$DEG))) + base_theme
  export(p, name)
}
qc_plots <- function(x, meta, prefix, title) {
  # PCA selects variable genes without using disease labels; no cross-cohort merging.
  vv <- apply(x, 1L, var); idx <- head(order(vv, decreasing = TRUE), min(2000L, nrow(x)))
  pc <- prcomp(t(x[idx, , drop = FALSE]), center = TRUE, scale. = FALSE)
  pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  q <- data.frame(sample = colnames(x), group = meta$group, PC1 = pc$x[, 1], PC2 = pc$x[, 2])
  write_tsv(q, file.path(T, paste0(prefix, "_PCA.tsv")))
  p <- ggplot(q, aes(PC1, PC2, colour = group)) + geom_point(size = 2.7, alpha = 0.9) + scale_colour_manual(values = NPG) + labs(title = title, subtitle = "PCA of up to 2,000 highest-variance genes; descriptive QC", x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2])) + base_theme
  export(p, paste0(prefix, "_PCA"))
  quant <- apply(x, 2, quantile, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)
  q <- data.frame(sample = factor(colnames(x), levels = colnames(x)), group = meta$group, ymin = quant[1, ], lower = quant[2, ], middle = quant[3, ], upper = quant[4, ], ymax = quant[5, ])
  p <- ggplot(q, aes(x = sample, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax, fill = group)) + geom_boxplot(stat = "identity", linewidth = 0.25) + scale_fill_manual(values = NPG) + labs(title = paste(title, "expression distributions"), x = NULL, y = "Log2 expression", subtitle = "Box: quartiles; whiskers: 5th and 95th percentiles") + base_theme + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
  export(p, paste0(prefix, "_expression_QC"), w = max(7, ncol(x) * 0.17), h = 4.5)
}
# DOR: true DOR whole-blood discovery cohort; only FPKM are deposited.
dor_raw <- read_tsv(gzfile(file.path(D, "GSE315266_Processed_data_files.txt.gz")))
stopifnot("geneID" %in% names(dor_raw))
sample_cols <- grep("^(con[0-9]+|D[0-9]+)_fpkm$", names(dor_raw), value = TRUE)
if (length(sample_cols) != 20L) stop("DOR data must contain the expected 20 FPKM sample columns.")
xx <- as.matrix(dor_raw[, sample_cols]); storage.mode(xx) <- "double"
if (anyNA(xx) || any(xx < 0)) stop("DOR FPKM contain invalid values.")
hgnc_path <- file.path(D, "hgnc_complete_set.txt")
if (!file.exists(hgnc_path)) stop("Official HGNC complete set is required for the primary gene-symbol universe.")
hgnc <- read_tsv(hgnc_path, quote = "\"")
approved_symbols <- unique(hgnc$symbol[hgnc$status == "Approved"])
map_path <- file.path(D, "ensembl_hgnc_verified.tsv")
if (!file.exists(map_path)) stop("Primary analysis requires the verified official Ensembl-HGNC map.")
map <- read_tsv(map_path, header = FALSE, quote = "", col.names = c("ensembl", "symbol"))
map$ensembl <- sub("\\.[0-9]+$", "", map$ensembl)
map <- unique(map[map$symbol %in% approved_symbols, ])
ambiguous_ensembl <- names(which(table(map$ensembl) > 1L))
map <- map[!map$ensembl %in% ambiguous_ensembl, ]
logit(sprintf("Official HGNC mapping: %d approved symbols; %d ambiguous Ensembl IDs excluded without guessing.", length(approved_symbols), length(ambiguous_ensembl)))
ensembl <- sub("\\.[0-9]+$", "", dor_raw$geneID)
symbol <- map$symbol[match(ensembl, map$ensembl)]
valid_symbol <- !is.na(symbol) & nzchar(symbol) & !grepl("^ENSG|///|;|,", symbol) & symbol != "NA"
# Independent expression filter, fixed before disease testing.
expressed <- rowSums(xx >= 1) >= ceiling(0.2 * ncol(xx))
map_audit <- data.frame(ensembl = ensembl, symbol = symbol, expressed_FPKM1_in20pct = expressed, mapped_symbol = valid_symbol)
write_tsv(map_audit, file.path(T, "DOR_gene_mapping_audit.tsv"))
xx <- xx[valid_symbol & expressed, , drop = FALSE]; symbols <- symbol[valid_symbol & expressed]
# Duplicate symbols: retain highest overall-mean FPKM row, without using group labels.
ord <- order(rowMeans(xx), decreasing = TRUE); xx <- xx[ord, , drop = FALSE]; symbols <- symbols[ord]
keep <- !duplicated(symbols); xx <- xx[keep, , drop = FALSE]; rownames(xx) <- symbols[keep]
dor <- filter_matrix(log2(xx + 1))
dmeta <- data.frame(sample = colnames(dor), group = factor(ifelse(grepl("^con", colnames(dor)), "NOR", "DOR"), levels = c("NOR", "DOR")), tissue = "peripheral blood", stringsAsFactors = FALSE)
rownames(dmeta) <- dmeta$sample
write_tsv(dmeta, file.path(T, "DOR_sample_metadata.tsv"))
logit("DOR expression: log2(FPKM+1), filter FPKM>=1 in >=20% of all samples; duplicate symbol chooses highest overall mean; no count-based DESeq2 is applied to FPKM.")
logit("DOR annotation provenance: official HGNC complete set, downloaded with checksum/source provenance in data/bulk/hgnc_provenance.json. Exact current approved symbols only; the unversioned legacy map is not used in the primary analysis.")
dde <- fit_de(dor, dmeta, ~ group, "DOR")
qc_plots(dor, dmeta, "DOR", "DOR versus normal ovarian reserve | GSE315266")
volcano(dde, "DOR_volcano", "DOR versus normal ovarian reserve", "GSE315266 | 10 DOR and 10 NOR | whole blood | limma trend")
# Insomnia: matrix metadata and official GPL10904 internal-gene-symbol mapping.
series_path <- file.path(D, "GSE208668_series_matrix.txt.gz")
lines <- readLines(gzfile(series_path), warn = FALSE)
start <- match("!series_matrix_table_begin", lines); end <- match("!series_matrix_table_end", lines)
if (is.na(start) || is.na(end)) stop("Invalid GEO series matrix boundaries.")
mat <- read_tsv(textConnection(lines[(start + 1L):(end - 1L)]), quote = "\"")
meta_values <- function(prefix) {
  ln <- lines[startsWith(lines, paste0(prefix, "\t"))]
  if (length(ln) != 1L) stop(paste("Expected one metadata line:", prefix))
  z <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1L]
  gsub('^"|"$', '', z)
}
ids <- meta_values("!Sample_geo_accession"); titles <- meta_values("!Sample_title")
char_lines <- lines[startsWith(lines, "!Sample_characteristics_ch1\t")]
chars <- lapply(char_lines, function(z) gsub('^"|"$', '', strsplit(z, "\t", fixed = TRUE)[[1]][-1L]))
get_char <- function(key) {
  j <- which(vapply(chars, function(z) all(startsWith(tolower(z), paste0(tolower(key), ":"))), logical(1)))
  if (length(j) != 1L) stop(paste("Characteristic absent or ambiguous:", key))
  trimws(sub("^[^:]*:", "", chars[[j]]))
}
imeta <- data.frame(sample = ids, title = titles, group = factor(ifelse(get_char("insomnia") == "yes", "Insomnia", "Control"), levels = c("Control", "Insomnia")), age = as.numeric(get_char("age")), sex = factor(get_char("gender")), BMI = as.numeric(get_char("bmi")), tissue = meta_values("!Sample_source_name_ch1"), stringsAsFactors = FALSE)
imeta$study_origin <- ifelse(imeta$group == "Insomnia", "Behavioral_Treatment_of_Insomnia_in_Aging", "SHARE")
rownames(imeta) <- imeta$sample
write_tsv(imeta, file.path(T, "insomnia_sample_metadata.tsv"))
conf <- as.data.frame.matrix(table(imeta$group, imeta$study_origin))
write_tsv(data.frame(group = rownames(conf), conf, check.names = FALSE), file.path(T, "insomnia_group_study_confounding.tsv"))
confdesign <- model.matrix(~ group + study_origin, imeta)
logit(sprintf("Insomnia disease and source study are perfectly confounded: rank(group+study)=%d < %d columns. The adjusted group effect still combines disease and source-study effects; it is not an identifiable pure insomnia effect.", qr(confdesign)$rank, ncol(confdesign)))
platform_path <- file.path(ROOT, "evidence", "GSE208668_family.soft")
pf <- readLines(platform_path, warn = FALSE)
ps <- match("!platform_table_begin", pf); pe <- match("!platform_table_end", pf)
if (is.na(ps) || is.na(pe)) stop("Official GPL10904 platform table is absent.")
plat <- read_tsv(textConnection(pf[(ps + 1L):(pe - 1L)]), quote = "")
id_col <- intersect(c("ID", "ID_REF"), names(plat)); sym_col <- intersect(c("Symbol", "SYMBOL", "Gene Symbol", "GENE_SYMBOL", "ORF"), names(plat))
if (!length(id_col) || !length(sym_col)) stop("GPL10904 requires ID and gene-symbol/ORF columns.")
iprobe <- as.character(mat[[1L]]); isymbol <- as.character(plat[[sym_col[1L]]][match(iprobe, plat[[id_col[1L]]])])
igood_platform <- !is.na(isymbol) & nzchar(isymbol) & !grepl("///|;|,", isymbol)
igood <- igood_platform & isymbol %in% approved_symbols
logit(sprintf("Insomnia annotation: %d platform features retain exact current HGNC approved symbols; %d legacy/internal/unmatched features excluded, with no alias guessing.", sum(igood), sum(!igood)))
write_tsv(data.frame(matrix_ID = iprobe, gene_symbol = isymbol, exact_HGNC_approved = isymbol %in% approved_symbols, included = igood), file.path(T, "insomnia_platform_mapping.tsv"))
ii <- as.matrix(mat[, ids, drop = FALSE]); storage.mode(ii) <- "double"
quantiles <- quantile(ii, probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE)
write_tsv(data.frame(quantile = names(quantiles), value = as.numeric(quantiles)), file.path(T, "insomnia_input_quantiles.tsv"))
if (quantiles[[6L]] > 50 || quantiles[[7L]] > 100) {
  if (min(ii, na.rm = TRUE) < 0) stop("Non-log array scale with negative intensities requires deliberate preprocessing.")
  ii <- log2(ii + 1); logit("Insomnia input dynamic range suggests unlogged values; applied log2(x+1). Review against GEO metadata.")
} else logit("Insomnia values are already on a log2-compatible scale; GEO processing explicitly states quantile normalization and log2 transformation. No second log or quantile normalization was applied.")
ii <- ii[igood, , drop = FALSE]; rownames(ii) <- isymbol[igood]
ins <- filter_matrix(limma::avereps(ii, ID = rownames(ii)))
ide <- fit_de(ins, imeta, ~ age + sex + BMI + group, "insomnia")
qc_plots(ins, imeta, "insomnia", "Older-adult insomnia cohort | GSE208668")
volcano(ide, "insomnia_volcano", "Insomnia versus control | exploratory association", "PBMCs | age + sex + BMI adjusted | disease and study source confounded")
female <- which(tolower(as.character(imeta$sex)) == "female")
fmeta <- droplevels(imeta[female, , drop = FALSE]); fs <- filter_matrix(ins[, female, drop = FALSE])
if (length(unique(fmeta$group)) == 2L && all(table(fmeta$group) >= 3L)) {
  fde <- fit_de(fs, fmeta, ~ age + BMI + group, "insomnia_female_sensitivity")
  volcano(fde, "insomnia_female_sensitivity_volcano", "Female-only insomnia sensitivity", "PBMCs | age + BMI adjusted | source-study confounding persists")
} else logit("Female-only sensitivity not estimable with >=3 independent samples per group.")
# Cross-disease intersection uses the genes actually testable in both cohorts.
common <- intersect(dde$gene, ide$gene)
writeLines(sort(common), file.path(T, "common_background.txt"))
a <- dde[match(common, dde$gene), ]; b <- ide[match(common, ide$gene), ]
joint <- data.frame(gene = common, symbol = common, logFC_DOR = a$logFC, logFC_insomnia = b$logFC, FDR_DOR = a$adj.P.Val, FDR_insomnia = b$adj.P.Val, t_DOR = a$t, t_insomnia = b$t, DEG_DOR = a$DEG, DEG_insomnia = b$DEG, stringsAsFactors = FALSE)
joint$concordant <- joint$logFC_DOR * joint$logFC_insomnia > 0
joint$joint_evidence <- pmax(joint$FDR_DOR, joint$FDR_insomnia)
joint <- joint[order(joint$joint_evidence), ]
write_tsv(joint, file.path(T, "all_common_gene_results.tsv"))
shared <- joint[joint$DEG_DOR & joint$DEG_insomnia, ]
write_tsv(shared, file.path(T, "shared_genes.tsv"))
write_tsv(shared[shared$concordant, ], file.path(T, "concordant_shared_genes.tsv"))
# Optional hypotheses are kept separate from the inferential shared-gene table.
explore <- joint[joint$concordant, ]; explore$rank_sum <- rank(-abs(explore$t_DOR), ties.method = "min") + rank(-abs(explore$t_insomnia), ties.method = "min")
explore <- head(explore[order(explore$rank_sum), ], 100L)
explore$evidence_label <- "Exploratory rank-based candidate; not necessarily significant in either disease"
write_tsv(explore, file.path(T, "exploratory_ranked_candidates.tsv"))
logit(sprintf("Common measured background: %d genes; strict shared DEGs: %d; concordant shared: %d. Thresholds were not relaxed.", length(common), nrow(shared), sum(shared$concordant)))
# Descriptive effect comparison, not a test of true patient-level comorbidity.
joint$class <- ifelse(joint$DEG_DOR & joint$DEG_insomnia, ifelse(joint$concordant, "Shared, same direction", "Shared, opposite direction"), "Other common genes")
labels <- head(joint[joint$DEG_DOR & joint$DEG_insomnia, ], 10L)
p <- ggplot(joint, aes(logFC_DOR, logFC_insomnia, colour = class)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") + geom_point(size = 0.6, alpha = 0.45) + geom_text(data = labels, aes(label = gene), size = 2.4, check_overlap = TRUE, vjust = -0.4, show.legend = FALSE) + scale_colour_manual(values = c("Shared, same direction" = "#E64B35", "Shared, opposite direction" = "#00A087", "Other common genes" = "#B8BCC2")) + labs(title = "DOR and insomnia: effect estimates across common genes", subtitle = sprintf("%d strict shared DEGs; %d concordant | fixed FDR and effect thresholds", nrow(shared), sum(shared$concordant)), x = "DOR versus NOR: log2FC", y = "Insomnia versus control: adjusted log2FC", caption = "Independent single-disease cohorts; insomnia group is confounded with source study.") + base_theme
export(p, "DOR_insomnia_effect_comparison", w = 7.5, h = 5.5)
count <- data.frame(set = factor(c("DOR only", "Shared DEGs", "Insomnia only"), levels = c("DOR only", "Shared DEGs", "Insomnia only")), n = c(sum(a$DEG & !b$DEG), sum(a$DEG & b$DEG), sum(!a$DEG & b$DEG)))
p <- ggplot(count, aes(set, n, fill = set)) + geom_col(width = 0.65) + geom_text(aes(label = n), vjust = -0.3, size = 3.5) + scale_fill_manual(values = c("DOR only" = "#E64B35", "Shared DEGs" = "#00A087", "Insomnia only" = "#4DBBD5")) + scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + labs(title = "Differential-expression overlap", subtitle = sprintf("Within the %d-gene common tested background", length(common)), x = NULL, y = "Number of genes") + base_theme + theme(legend.position = "none")
export(p, "DOR_insomnia_DEG_overlap", w = 6, h = 4.8)
if (nrow(shared)) {
  genes <- head(shared$gene, 30L)
  heatdata <- do.call(rbind, lapply(list(DOR = dor, Insomnia = ins), function(z) {
    z <- z[genes, , drop = FALSE]; z <- t(scale(t(z))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
    idx <- expand.grid(gene = rownames(z), sample = colnames(z), stringsAsFactors = FALSE); idx$z <- as.vector(z); idx
  }))
  heatdata$cohort <- rep(c("DOR", "Insomnia"), c(length(genes) * ncol(dor), length(genes) * ncol(ins)))
  heatdata$gene <- factor(heatdata$gene, levels = rev(genes))
  heatdata$sample <- factor(heatdata$sample, levels = c(colnames(dor), colnames(ins)))
  p <- ggplot(heatdata, aes(sample, gene, fill = z)) + geom_tile() + facet_grid(~ cohort, scales = "free_x", space = "free_x") + scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", limits = c(-2.5, 2.5), name = "Within-cohort\ngene z score") + labs(title = "Strict shared-DEG expression", subtitle = "Up to 30 genes ranked by the worse of the two FDRs; each cohort scaled separately", x = NULL, y = NULL, caption = "Sample order follows metadata; this descriptive heatmap is not external prediction validation.") + base_theme + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5), axis.text.y = element_text(size = 7), axis.ticks = element_blank())
  export(p, "DOR_insomnia_shared_gene_heatmap", w = 10, h = max(4, length(genes) * 0.18 + 1.8))
} else logit("No strict shared DEGs: no shared-expression heatmap or shared-gene network should be claimed.")
summary <- data.frame(cohort = c("DOR", "Insomnia", "Female_insomnia_sensitivity"), tested_genes = c(nrow(dde), nrow(ide), if (exists("fde")) nrow(fde) else NA), DEGs = c(sum(dde$DEG), sum(ide$DEG), if (exists("fde")) sum(fde$DEG) else NA), n_case = c(sum(dmeta$group == "DOR"), sum(imeta$group == "Insomnia"), sum(fmeta$group == "Insomnia")), n_control = c(sum(dmeta$group == "NOR"), sum(imeta$group == "Control"), sum(fmeta$group == "Control")))
write_tsv(summary, file.path(T, "bulk_analysis_summary.tsv"))
saveRDS(list(DOR = dor, DOR_meta = dmeta, insomnia = ins, insomnia_meta = imeta, primary_shared = shared), file.path(T, "bulk_processed_objects.rds"))
writeLines(c(log_lines, "No CV or ROC claims are made from these discovery cohorts. All findings are exploratory with respect to actual DOR-insomnia comorbidity."), file.path(T, "bulk_analysis_log.txt"))
writeLines(capture.output(sessionInfo()), file.path(T, "sessionInfo_bulk.txt"))
