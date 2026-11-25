# x20: one expression score per tumour and chromosome band (MSigDB C1 gene sets).
#
# This is a rewrite of base5.R (BASE: binding association with sorted expression).
# What is kept from base5:   quantile normalisation across tumours, median-centring of each
#                            gene, the running-sum score (|expression| of set genes versus
#                            all other genes, genes sorted high to low), the larger of the
#                            positive and negative peak as the score, and the null-based scaling.
# What is changed:           the running sum is computed only where it can peak (exact, fast);
#                            no hard-coded paths; p-values are not produced (base5 filled in
#                            p-values for the last tumour only; we use the score itself).
# Score meaning: > 0 the band's genes sit high in this tumour compared with the cohort,
#                < 0 they sit low. Scores depend on the cohort, so run within one cancer type.
#
# Run from the repo root:  Rscript scripts/x20_band_scores.R
suppressMessages(library(data.table))
set.seed(1)

quantile_norm <- function(m) {                       # same idea as base5: every tumour gets the same distribution
  srt <- apply(m, 2, sort); med <- apply(srt, 1, median)
  r <- apply(m, 2, rank, ties.method = "first")      # "first" avoids the fractional ranks base5 would truncate
  matrix(med[r], nrow(m), ncol(m), dimnames = dimnames(m))
}

# score of every set for one tumour. x: centred expression (one value per gene), idx: list of gene positions per set
set_scores <- function(x, idx) {
  o <- order(x, decreasing = TRUE); rk <- integer(length(x)); rk[o] <- seq_along(x)
  a <- abs(x[o]); cs <- cumsum(a); tot <- cs[length(cs)]
  vapply(idx, function(ii) {
    p <- sort(rk[ii]); fg <- cumsum(a[p]); Tfg <- fg[length(fg)]; Tbg <- tot - Tfg
    if (Tfg <= 0 || Tbg <= 0) return(0)
    prev_fg <- c(0, fg[-length(fg)])
    up   <- max(0, fg / Tfg - (cs[p] - fg) / Tbg)                                     # peaks sit right after a set gene
    down <- min(0, prev_fg / Tfg - (c(0, cs)[p] - prev_fg) / Tbg)                     # dips sit right before a set gene
    if (up > abs(down)) up else down
  }, numeric(1))
}

band_scores <- function(expr, sets, min_genes = 15, perm = 200) {
  expr <- expr[!rownames(expr) %in% c("", NA), , drop = FALSE]
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  expr <- expr[rowSums(expr > 0) > ncol(expr) / 2, , drop = FALSE]       # drop genes that are mostly zero
  x <- quantile_norm(log2(expr + 1)); x <- x - apply(x, 1, median)       # median-centre each gene
  idx <- lapply(sets, function(g) which(rownames(x) %in% g)); keep <- lengths(idx) >= min_genes
  idx <- idx[keep]
  es <- t(apply(x, 2, set_scores, idx = idx)); colnames(es) <- names(idx)
  # null: shuffle one random tumour's gene values, as base5 did; scale positive and negative scores separately
  nul <- t(sapply(seq_len(perm), function(k) set_scores(sample(x[, sample(ncol(x), 1)]), idx)))
  pavg <- colMeans(pmax(nul, 0)); navg <- abs(colMeans(pmin(nul, 0)))
  nes <- es
  for (j in seq_along(idx)) nes[, j] <- ifelse(es[, j] > 0, es[, j] / pavg[j], es[, j] / navg[j])
  list(es = es, nes = nes, n_genes = lengths(idx))
}

if (sys.nframe() == 0) {
  rna <- fread("data/raw/brca_rna_rsem.txt"); sym <- rna$Hugo_Symbol
  m <- as.matrix(rna[, -(1:2)]); rownames(m) <- sym
  g <- strsplit(readLines("data/raw/c1.all.v2024.1.Hs.symbols.gmt"), "\t")
  sets <- setNames(lapply(g, function(z) z[-(1:2)]), sapply(g, `[`, 1)); sets <- sets[names(sets) != "MT"]
  r <- band_scores(m, sets)
  dir.create("results", showWarnings = FALSE)
  out <- data.table(sample = rownames(r$es), r$nes); fwrite(out, "results/x20_band_nes.csv")
  fwrite(data.table(sample = rownames(r$es), r$es), "results/x20_band_es.csv")
  fwrite(data.table(band = names(r$n_genes), genes_measured = r$n_genes), "results/x20_band_sizes.csv")
  cat("tumours:", nrow(r$es), " bands scored:", ncol(r$es), "\n")
}
