# x22: band scores again, with genes that follow immune content removed first.
#
# Why: in x20/x21 the top bands were the ones that hold immune genes (CD1, FCGR, CD4, LAG3, CXCL9/10/11,
# HLA-DR ...). Immune cells in the tumour change those genes' RNA, so the band score partly measures the
# immune cells. Here a gene is dropped if its expression follows a pan-immune RNA axis across the tumours.
# Only RNA is used to choose genes, never leukocyte fraction (the outcome), so nothing leaks into the test.
#
# Run from the repo root:  Rscript scripts/x22_band_scores_clean.R
suppressMessages(library(data.table))
source("scripts/x20_band_scores.R")                  # band_scores(); its main block does not run when sourced

rna <- fread("data/raw/brca_rna_rsem.txt"); m <- as.matrix(rna[, -(1:2)]); rownames(m) <- rna$Hugo_Symbol
m <- m[!rownames(m) %in% c("", NA) & !duplicated(rownames(m)), ]
g <- strsplit(readLines("data/raw/c1.all.v2024.1.Hs.symbols.gmt"), "\t")
sets <- setNames(lapply(g, function(z) z[-(1:2)]), sapply(g, `[`, 1)); sets <- sets[names(sets) != "MT"]

# pan-immune axis: genes made by blood cells of every kind (not tumour cells)
axis_genes <- intersect(c("PTPRC", "CD53", "LCP1", "CD37", "CORO1A", "LAPTM5", "CD48", "CD52", "SRGN", "RAC2", "ARHGDIB"), rownames(m))
lx <- log2(m + 1); z <- t(scale(t(lx[axis_genes, ]))); axis <- colMeans(z)
cat("axis genes:", length(axis_genes), "of 11\n")
rho <- apply(lx, 1, function(v) if (sd(v) == 0) 0 else cor(v, axis, method = "spearman"))
for (thr in c(0.5, 0.3)) {
  drop <- names(rho)[abs(rho) >= thr | names(rho) %in% axis_genes]
  keep <- m[!rownames(m) %in% drop, ]
  r <- band_scores(keep, sets); tg <- sprintf("x22_rho%02d", thr * 10)
  fwrite(data.table(sample = rownames(r$nes), r$nes), sprintf("results/%s_band_nes.csv", tg))
  fwrite(data.table(band = names(r$n_genes), genes_measured = r$n_genes), sprintf("results/%s_band_sizes.csv", tg))
  cat(tg, ": genes dropped", length(drop), "of", nrow(m), "; bands scored", ncol(r$nes), "\n")
}
