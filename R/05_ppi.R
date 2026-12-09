#!/usr/bin/env Rscript
# Usage: Rscript R/05_ppi.R ROOT [confidence=0.7] [--exploratory|--gc-cross-disease]
# Real input only. STRING functional association and physical networks remain separate.
args <- commandArgs(trailingOnly = TRUE)
ROOT <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
.libPaths(c(Sys.getenv("DOR_R_LIB", file.path(dirname(dirname(ROOT)), "work", "Rlib")), .libPaths()))
MODE_ARG <- if (length(args) >= 3L) args[[3L]] else "--primary-blood"
if (!MODE_ARG %in% c("--primary-blood", "--exploratory", "--gc-cross-disease")) stop("Third argument must be --exploratory or --gc-cross-disease (or omitted for primary blood).")
EXPLORATORY <- identical(MODE_ARG, "--exploratory")
GC_CROSS <- identical(MODE_ARG, "--gc-cross-disease")
MODE <- if (EXPLORATORY) "Exploratory ranked-candidate" else if (GC_CROSS) "Granulosa DOR-insomnia cross-cohort association" else "Primary blood shared-DEG"
SCOPE <- if (EXPLORATORY) "ppi_exploratory" else if (GC_CROSS) "ppi_gc" else "ppi"
CONF <- if (length(args) >= 2L) suppressWarnings(as.numeric(args[[2L]])) else 0.7
if (!is.finite(CONF) || CONF < 0 || CONF > 1) stop("Confidence must be in [0, 1].")
DAT <- file.path(ROOT, "data", SCOPE)
TAB <- file.path(ROOT, "tables", SCOPE)
FIG <- file.path(ROOT, "figures", SCOPE)
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
NPG <- c(concordant_up = "#E64B35", concordant_down = "#4DBBD5", discordant = "#00A087", unknown = "#8491B4")
if (file.exists(file.path(ROOT, "R", "style.R"))) {
  style_env <- new.env(parent = baseenv())
  sys.source(file.path(ROOT, "R", "style.R"), envir = style_env)
  if (exists("group_colours", envir = style_env, inherits = FALSE)) {
    NPG["concordant_up"] <- style_env$group_colours[["DOR"]]
    NPG["concordant_down"] <- style_env$group_colours[["NOR"]]
  }
}
notes <- character()
record <- function(x) { x <- paste0(MODE, ": ", x); notes <<- c(notes, x); message(x) }
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
read_tsv <- function(path) read.delim(path, check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
finish <- function() {
  writeLines(c(paste("ROOT:", ROOT), paste("Minimum STRING confidence:", CONF), notes), file.path(TAB, "ppi_run_log.txt"))
  writeLines(capture.output(sessionInfo()), file.path(TAB, "sessionInfo_ppi.txt"))
}
shared_path <- file.path(ROOT, "tables", if (EXPLORATORY) "exploratory_ranked_candidates.tsv" else if (GC_CROSS) "shared_GC_insomnia.tsv" else "shared_genes.tsv")
record(paste("Input:", shared_path))
if (EXPLORATORY) record("These ranked candidates are not validated shared DEGs. Network connectivity and functional annotation do not supply missing DOR differential-expression evidence.")
if (GC_CROSS) record("Exploratory tissue comparison, added after the blood null result. Granulosa DOR and PBMC insomnia derive from independent cohorts and different tissues. This cross-cohort association does not establish an observed dual-diagnosis patient phenotype or disease causality; insomnia/source-study confounding persists.")
if (!file.exists(shared_path)) {
  record(paste("BLOCKED: input file absent:", shared_path, "; no synthetic PPI results were generated."))
  finish(); stop(notes[[length(notes)]], call. = FALSE)
}
shared <- read_tsv(shared_path)
gcol <- intersect(c("gene", "symbol", "gene_symbol", "SYMBOL"), names(shared))
if (!length(gcol)) { finish(); stop("shared_genes.tsv requires a gene column.") }
shared$gene <- trimws(as.character(shared[[gcol[[1L]]]]))
shared <- shared[!is.na(shared$gene) & nzchar(shared$gene), , drop = FALSE]
shared <- shared[!duplicated(shared$gene), , drop = FALSE]
if (GC_CROSS) {
  fields <- c("logFC_DOR", "logFC_insomnia", "FDR_DOR", "FDR_insomnia", "conjunction_FDR")
  if (!all(fields %in% names(shared))) stop("GC mode requires logFC_DOR, logFC_insomnia, FDR_DOR, FDR_insomnia, and conjunction_FDR from the frozen upstream analysis.")
  eligible <- is.finite(shared$FDR_DOR) & is.finite(shared$FDR_insomnia) & is.finite(shared$conjunction_FDR) & shared$FDR_DOR < 0.05 & shared$FDR_insomnia < 0.05 & shared$conjunction_FDR < 0.05 & shared$logFC_DOR * shared$logFC_insomnia > 0
  if (!all(eligible)) stop("GC input contains rows outside the predeclared same-direction, dual-FDR and conjunction-FDR definition. Check upstream; this script will not silently relax or alter the gene set.")
}
if (!nrow(shared)) { finish(); stop(paste("No genes in", MODE, "input; a PPI network cannot be estimated.")) }
shared$canonical_gene <- shared$gene
mapping_path <- file.path(DAT, "string_mapping.tsv")
if (file.exists(mapping_path)) {
  mapping <- read_tsv(mapping_path)
  if (!all(c("queryItem", "preferredName") %in% names(mapping))) stop("string_mapping.tsv requires queryItem and preferredName.")
  if ("ncbiTaxonId" %in% names(mapping) && any(mapping$ncbiTaxonId != 9606, na.rm = TRUE)) stop("Non-human mappings detected.")
  if (anyDuplicated(mapping$queryItem)) record("Multiple STRING mappings exist for some queries; only the first returned mapping is used. Review string_mapping.tsv.")
  idx <- match(shared$gene, mapping$queryItem)
  ok <- !is.na(idx) & !is.na(mapping$preferredName[idx]) & nzchar(mapping$preferredName[idx])
  shared$canonical_gene[ok] <- mapping$preferredName[idx[ok]]
  shared$STRING_mapping_found <- ok
} else {
  shared$STRING_mapping_found <- NA
  record("Mapping file absent: exact preferred-name matches are used; aliases may remain isolated. No aliases are guessed.")
}
find_fc <- function(keys) { k <- intersect(keys, names(shared)); if (length(k)) suppressWarnings(as.numeric(shared[[k[[1L]]]])) else rep(NA_real_, nrow(shared)) }
x <- find_fc(c("logFC_DOR", "log2FC_DOR", "logFC_DORGC", "logFC_GC", "logFC_ovary"))
y <- find_fc(c("logFC_insomnia", "log2FC_insomnia"))
shared$direction <- "unknown"
shared$direction[is.finite(x) & is.finite(y) & x > 0 & y > 0] <- "concordant_up"
shared$direction[is.finite(x) & is.finite(y) & x < 0 & y < 0] <- "concordant_down"
shared$direction[is.finite(x) & is.finite(y) & x * y < 0] <- "discordant"
canon <- unique(shared$canonical_gene)
nodes <- data.frame(gene = canon, input_genes = vapply(canon, function(z) paste(shared$gene[shared$canonical_gene == z], collapse = ";"), ""), direction = vapply(canon, function(z) { d <- unique(shared$direction[shared$canonical_gene == z]); if (length(d) == 1L) d else "unknown" }, ""), stringsAsFactors = FALSE)
write_tsv(shared, file.path(TAB, "input_gene_mapping.tsv"))
record(paste("Unique input genes:", nrow(shared), "; canonical protein nodes:", nrow(nodes), ". All canonical input nodes are retained, including isolates."))
plot_export <- function(stem, draw, w = 8, h = 7) {
  grDevices::pdf(file.path(FIG, paste0(stem, ".pdf")), width = w, height = h, family = "Helvetica", useDingbats = FALSE)
  tryCatch(draw(), finally = grDevices::dev.off())
  # capabilities("cairo") can be TRUE even when the host's X11 dylibs are missing.
  # Confirm that a device opened before drawing, preventing accidental Rplots.pdf.
  svg_path <- file.path(FIG, paste0(stem, ".svg"))
  before_svg <- grDevices::dev.cur()
  svg_error <- NULL
  tryCatch({
    if (requireNamespace("svglite", quietly = TRUE)) {
      svglite::svglite(svg_path, width = w, height = h, system_fonts = list(sans = "Helvetica"))
    } else if (capabilities("cairo")) {
      suppressWarnings(grDevices::svg(svg_path, width = w, height = h, family = "sans"))
    }
  }, error = function(e) { svg_error <<- conditionMessage(e) })
  if (!identical(grDevices::dev.cur(), before_svg)) {
    tryCatch(draw(), finally = grDevices::dev.off())
  } else record(paste("SVG skipped: usable svglite/cairo device unavailable for", stem, if (!is.null(svg_error)) svg_error else ""))
  grDevices::png(file.path(FIG, paste0(stem, ".png")), width = w, height = h, units = "in", res = 300, type = if (capabilities("aqua")) "quartz" else getOption("bitmapType"))
  tryCatch(draw(), finally = grDevices::dev.off())
}
score01 <- function(x) {
  v <- suppressWarnings(as.numeric(x)); v[is.finite(v) & v > 1] <- v[is.finite(v) & v > 1] / 1000
  if (any(v < 0 | v > 1, na.rm = TRUE)) stop("STRING scores outside [0,1] after 1000-point conversion.")
  v
}
network_summary <- list()
for (kind in c("functional", "physical")) {
  path <- file.path(DAT, if (kind == "functional") "string_network.tsv" else "string_physical_network.tsv")
  if (!file.exists(path)) { record(paste("SKIPPED", kind, "network: source file absent.")); next }
  raw <- read_tsv(path)
  required <- c("preferredName_A", "preferredName_B", "score")
  if (!all(required %in% names(raw))) stop(paste(basename(path), "requires", paste(required, collapse = ", ")))
  if ("ncbiTaxonId" %in% names(raw) && any(raw$ncbiTaxonId != 9606, na.rm = TRUE)) stop("Non-human STRING edges detected.")
  raw$source <- as.character(raw$preferredName_A); raw$target <- as.character(raw$preferredName_B)
  raw$score <- score01(raw$score)
  channels <- intersect(c("nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore"), names(raw))
  for (channel in channels) raw[[channel]] <- score01(raw[[channel]])
  keep <- raw$source %in% canon & raw$target %in% canon & raw$source != raw$target & is.finite(raw$score) & raw$score >= CONF
  edge <- raw[keep, c("source", "target", "score", channels), drop = FALSE]
  # Undirected network: each unordered pair occurs once, using its highest score.
  key <- paste(pmin(edge$source, edge$target), pmax(edge$source, edge$target), sep = "\r")
  order_idx <- order(edge$score, decreasing = TRUE)
  edge <- edge[order_idx, , drop = FALSE]; key <- key[order_idx]
  edge <- edge[!duplicated(key), , drop = FALSE]
  edge$network_type <- rep(kind, nrow(edge))
  write_tsv(edge, file.path(TAB, paste0("edges_", kind, ".tsv")))
  degree <- tabulate(match(c(edge$source, edge$target), canon), nbins = length(canon))
  stat <- nodes; stat$degree <- degree; stat$betweenness <- NA_real_
  use_igraph <- requireNamespace("igraph", quietly = TRUE)
  if (use_igraph) {
    g <- igraph::graph_from_data_frame(edge[, c("source", "target"), drop = FALSE], directed = FALSE, vertices = data.frame(name = canon))
    stat$betweenness <- as.numeric(igraph::betweenness(g, directed = FALSE, weights = NA, normalized = TRUE)[canon])
    if (length(canon) < 3L) stat$betweenness[] <- 0
    set.seed(20261207)
    xy <- if (length(canon) > 1L && nrow(edge)) igraph::layout_with_fr(g, weights = NA) else cbind(cos(2 * pi * seq_along(canon) / length(canon)), sin(2 * pi * seq_along(canon) / length(canon)))
  } else {
    record("igraph unavailable: degree is computed exactly; betweenness remains NA. Circular layout used.")
    angle <- 2 * pi * seq_along(canon) / length(canon)
    xy <- cbind(cos(angle), sin(angle))
  }
  if (nrow(xy) == 1L) xy[,] <- 0
  for (j in 1:2) { d <- diff(range(xy[, j])); if (d > 0) xy[, j] <- 2 * (xy[, j] - min(xy[, j])) / d - 1 else xy[, j] <- 0 }
  stat <- stat[order(-stat$degree, stat$gene), , drop = FALSE]
  write_tsv(stat, file.path(TAB, paste0("node_centrality_", kind, ".tsv")))
  show_edges <- head(edge[order(-edge$score), , drop = FALSE], 1500L)
  show_labels <- head(stat$gene, if (nrow(nodes) <= 60L) nrow(nodes) else 25L)
  main <- paste(if (EXPLORATORY) "Exploratory ranked candidates" else if (GC_CROSS) "Granulosa DOR-insomnia cross-cohort association" else "Primary blood shared DEGs", if (kind == "functional") "STRING functional associations" else "STRING physical-network associations", sep = "\n")
  plot_export(paste0("PPI_network_", kind), function() {
    par(mar = c(1, 1, 4, 1), family = "sans")
    plot(NA, xlim = c(-1.35, 1.35), ylim = c(-1.35, 1.22), asp = 1, axes = FALSE, xlab = "", ylab = "", main = main)
    if (nrow(show_edges)) {
      a <- match(show_edges$source, canon); b <- match(show_edges$target, canon)
      segments(xy[a, 1], xy[a, 2], xy[b, 1], xy[b, 2], col = grDevices::adjustcolor("#3C5488", alpha.f = 0.20), lwd = 0.3 + 1.5 * show_edges$score)
    }
    points(xy[, 1], xy[, 2], pch = 21, bg = unname(NPG[nodes$direction]), col = "white", lwd = 0.5, cex = 0.65 + 1.8 * sqrt(degree / max(c(degree, 1))))
    label_idx <- match(show_labels, canon)
    text(xy[label_idx, 1], xy[label_idx, 2], labels = canon[label_idx], pos = 3, cex = 0.52, offset = 0.3)
    legend("bottom", legend = c("Up in both", "Down in both", "Opposite directions", "Direction unavailable"), pch = 21, pt.bg = NPG, col = "white", bty = "n", ncol = 2, cex = 0.65)
    mtext(sprintf("%d input nodes | %d edges | score >= %.2f | %d isolates", nrow(nodes), nrow(edge), CONF, sum(degree == 0)), side = 3, line = 0.25, cex = 0.7)
    if (GC_CROSS) mtext("Exploratory tissue comparison; no dual-diagnosis cohort", side = 1, line = -0.5, cex = 0.62)
    if (nrow(edge) > 1500L) mtext("Displayed edges: 1,500 highest-confidence pairs; complete network in tables", side = 1, line = -0.5, cex = 0.6)
  })
  top <- head(stat[stat$degree > 0, , drop = FALSE], 25L); top <- top[rev(seq_len(nrow(top))), , drop = FALSE]
  plot_export(paste0("PPI_degree_", kind), function() {
    par(mar = c(6, 8, 4.5, 1), las = 1, family = "sans")
    if (nrow(top)) {
      barplot(top$degree, names.arg = top$gene, horiz = TRUE, col = unname(NPG[top$direction]), border = NA, xlab = "Degree in the input-gene network", main = paste(main, "Connected input proteins", sep = "\n"), cex.names = 0.7, xlim = c(0, max(c(top$degree, 1)) * 1.12))
      box(bty = "l")
      mtext(sprintf("%d zero-degree input proteins retained in full network and tables", sum(degree == 0)), side = 1, line = 4.6, cex = 0.60)
    } else { plot.new(); title(main = main); text(0.5, 0.5, "No input-network edges pass the confidence threshold") }
  }, w = 7, h = max(4, nrow(top) * 0.23 + 1.7))
  network_summary[[kind]] <- data.frame(network_type = kind, input_genes = nrow(shared), canonical_nodes = nrow(nodes), edges = nrow(edge), isolates = sum(degree == 0), confidence_min = CONF, centrality = if (use_igraph) "degree and unweighted betweenness" else "degree only", stringsAsFactors = FALSE)
  record(sprintf("Completed %s network: %d nodes, %d edges, %d isolates. Confidence measures association evidence; it is not a disease-effect estimate.", kind, nrow(nodes), nrow(edge), sum(degree == 0)))
}
if (length(network_summary)) write_tsv(do.call(rbind, network_summary), file.path(TAB, "network_summary.tsv"))
enrich_path <- file.path(DAT, "string_enrichment.tsv")
if (file.exists(enrich_path)) {
  enrich <- read_tsv(enrich_path)
  if (nrow(enrich)) {
    pcol <- intersect(c("p_value", "pvalue", "p.value"), names(enrich))
    fcol <- intersect(c("fdr", "FDR"), names(enrich))
    if (length(fcol)) {
      enrich$FDR_used <- suppressWarnings(as.numeric(enrich[[fcol[[1L]]]]))
      enrich$FDR_scope <- "STRING-provided FDR; preserve API correction, do not readjust only returned significant terms"
    } else if (length(pcol)) {
      enrich$FDR_used <- p.adjust(suppressWarnings(as.numeric(enrich[[pcol[[1L]]]])), method = "BH")
      enrich$FDR_scope <- "BH over returned terms only; exploratory if API omitted tested terms"
      record("Enrichment FDR was absent: BH uses returned terms only. This is exploratory unless the response includes the full tested family.")
    } else stop("Enrichment requires an fdr or p_value field.")
    enrich <- enrich[order(enrich$FDR_used), , drop = FALSE]
    write_tsv(enrich, file.path(TAB, "enrichment_with_FDR.tsv"))
    dcol <- intersect(c("description", "term"), names(enrich))
    if (length(dcol)) {
      selected_categories <- c("Process", "Function", "Component", "KEGG", "RCTM", "Reactome", "WikiPathways", "Hallmark")
      functional_rows <- if ("category" %in% names(enrich)) enrich$category %in% selected_categories else rep(TRUE, nrow(enrich))
      top <- head(enrich[is.finite(enrich$FDR_used) & enrich$FDR_used < 0.05 & functional_rows, , drop = FALSE], 20L)
      if (nrow(top)) {
        top <- top[rev(seq_len(nrow(top))), , drop = FALSE]
        labels <- as.character(top[[dcol[[1L]]]])
        if ("category" %in% names(top)) labels <- paste0("[", top$category, "] ", labels)
        labels <- vapply(labels, function(z) paste(strwrap(z, width = 49), collapse = "\n"), "")
        plot_export("PPI_STRING_enrichment", function() {
          par(mar = c(4.5, 18, 3, 1), family = "sans", las = 1)
          barplot(-log10(pmax(top$FDR_used, .Machine$double.xmin)), names.arg = labels, horiz = TRUE, col = "#4DBBD5", border = NA, cex.names = 0.56, xlab = expression(-log[10](FDR)), main = if (EXPLORATORY) "Exploratory: STRING pathway and GO enrichment" else if (GC_CROSS) "Granulosa DOR-insomnia cross-cohort association\nSTRING pathway and GO enrichment" else "Primary blood shared DEGs: STRING pathway and GO enrichment")
          abline(v = -log10(0.05), lty = 2, col = "#E64B35"); box(bty = "l")
        }, w = 11, h = max(4, nrow(top) * 0.33 + 1.5))
      } else record("No STRING enrichment term passes FDR < 0.05; no significance plot is produced.")
    }
  } else record("STRING enrichment file contains no terms.")
} else record("SKIPPED STRING enrichment: response file absent.")
record("Interpretation: functional associations are not direct binding. Physical-network support may reflect complex co-membership. Experimental/text/database channels do not independently establish direct binding or disease causality.")
finish()
