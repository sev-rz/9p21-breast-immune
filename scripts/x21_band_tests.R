# x21: do the band expression scores (x20) say anything about leukocyte fraction once purity,
# subtype and genome-wide damage are accounted for?  And do copy-number calls change band expression?
#
# Run from the repo root after x20:  Rscript scripts/x21_band_tests.R
suppressMessages(library(data.table))
logit <- function(p) log(p / (1 - p))

# OLS with HC3 robust errors (same choice as the rest of the project)
ols <- function(y, X) {
  X <- cbind(1, X); XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, y); e <- drop(y - X %*% b)
  h <- rowSums((X %*% XtXi) * X); V <- XtXi %*% crossprod(X * (e / (1 - h)), X * (e / (1 - h))) %*% XtXi
  se <- sqrt(diag(V)); list(b = drop(b), se = se, df = nrow(X) - ncol(X))
}
one <- function(d, term, covs) {                       # effect of one SD of the score on logit(LF)
  X <- as.matrix(d[, c(term, covs), with = FALSE]); f <- ols(d$y, X)
  est <- unname(f$b[2]); se <- unname(f$se[2]); c(est = est, lo = est - qt(.975, f$df) * se, hi = est + qt(.975, f$df) * se,
                                  p = 2 * pt(-abs(est / se), f$df))
}

# ---- tumours with everything ----
tag <- Sys.getenv("TAG", "x20")                         # which score file to test: x20 (all genes) or x22_* (immune genes removed)
nes <- fread(sprintf("results/%s_band_nes.csv", tag)); sizes <- fread(sprintf("results/%s_band_sizes.csv", tag))
lf <- fread("data/raw/leuk.tsv", header = FALSE, col.names = c("ct", "bc", "LF"))[ct == "BRCA"]
lf[, key := substr(bc, 1, 15)]; lf <- lf[grepl("-01$", key)][!duplicated(key)]
pu <- fread("data/raw/mastercalls.txt")[, .(key = substr(array, 1, 15), purity)][!duplicated(key)]
pt <- fread("data/raw/cbp_patient.csv")[, .(pat = patientId, sub = sub("BRCA_", "", SUBTYPE))]
cna <- fread("data/raw/brca_cna_gistic.txt"); cna_genes <- cna$Hugo_Symbol
cm <- as.matrix(cna[, -(1:2)]); rownames(cm) <- cna_genes

d <- Reduce(function(a, b) merge(a, b, by = "key"), list(lf[, .(key, LF)], pu, data.table(sid = nes$sample)[, .(key = sid)]))
d[, pat := substr(key, 1, 12)]; d <- merge(d, pt, by = "pat"); d <- d[!is.na(purity) & !is.na(sub) & key %in% colnames(cm)]
cat("tumours with LF, purity, subtype, RNA and copy number:", nrow(d), "\n")
d[, y := logit(pmin(pmax(LF, 1e-3), 1 - 1e-3))]
sub_dummies <- model.matrix(~ sub, d)[, -1]; d <- cbind(d, sub_dummies); subv <- colnames(sub_dummies)
cmm <- cm[, d$key]; altc <- colSums(abs(cmm) >= 1, na.rm = TRUE); ng <- nrow(cmm)   # genome-wide damage

g <- strsplit(readLines("data/raw/c1.all.v2024.1.Hs.symbols.gmt"), "\t")
sets <- setNames(lapply(g, function(z) z[-(1:2)]), sapply(g, `[`, 1))
N <- as.matrix(nes[match(d$key, sample), -1, with = FALSE])
bands <- colnames(N)

res <- rbindlist(lapply(bands, function(b) {
  inb <- rownames(cmm) %in% sets[[b]]
  cn_band <- if (sum(inb) >= 5) colMeans(cmm[inb, , drop = FALSE], na.rm = TRUE) else rep(NA_real_, nrow(d))
  burden_out <- (altc - colSums(abs(cmm[inb, , drop = FALSE]) >= 1, na.rm = TRUE)) / (ng - sum(inb))   # leave-band-out
  z <- (N[, b] - mean(N[, b])) / sd(N[, b])
  dd <- copy(d); dd[, `:=`(z = z, burden = burden_out)]
  r0 <- one(dd, "z", character()); r1 <- one(dd, "z", subv); r3 <- one(dd, "z", c(subv, "purity", "burden"))
  data.table(band = b, genes = sizes[band == b, genes_measured], n_cn_genes = sum(inb),
             rho_cn = if (all(is.na(cn_band))) NA else cor(N[, b], cn_band, method = "spearman"),
             rho_purity = cor(N[, b], d$purity, method = "spearman"),
             raw = r0["est"], raw_lo = r0["lo"], raw_hi = r0["hi"],
             sub = r1["est"], sub_lo = r1["lo"], sub_hi = r1["hi"],
             adj = r3["est"], adj_lo = r3["lo"], adj_hi = r3["hi"], adj_p = r3["p"], raw_p = r0["p"])
}))
res[, `:=`(adj_fdr = p.adjust(adj_p, "BH"), raw_fdr = p.adjust(raw_p, "BH"))]
fwrite(res, sprintf("results/x21_band_tests_%s.csv", tag))

cat("\nHow much of the score is just purity? (Spearman, all bands)\n"); print(summary(res$rho_purity))
cat("\nDoes band copy number move band expression? (Spearman of score vs mean CN call)\n"); print(summary(res$rho_cn))
cat("bands with rho_cn > 0.2:", sum(res$rho_cn > .2, na.rm = TRUE), "of", sum(!is.na(res$rho_cn)), "\n")
cat("\nEffect on logit(LF) of +1 SD band score: raw / +subtype / +subtype+purity+burden\n")
cat("bands with raw FDR<0.05:", sum(res$raw_fdr < .05), "; adjusted FDR<0.05:", sum(res$adj_fdr < .05), "of", nrow(res), "\n")
show <- res[band %in% c("chr9p21", paste0("chr1q", c(21:25, 31, 32, 41:44)), "chr16q22", "chr16q24")]
print(show[, .(band, genes, rho_cn = round(rho_cn, 2), rho_pur = round(rho_purity, 2), raw = round(raw, 2),
               sub = round(sub, 2), adj = round(adj, 2), adj_lo = round(adj_lo, 2), adj_hi = round(adj_hi, 2),
               adj_fdr = signif(adj_fdr, 2))])

# ---- 9p21 by CDKN2A tier ----
cd <- cmm["CDKN2A", ]; tier <- cut(cd, c(-Inf, -1.5, -0.5, 0.5, Inf), labels = c("deep loss", "shallow loss", "neutral", "gain"))
dd <- data.table(tier, score = N[, "chr9p21"], LF = d$LF, purity = d$purity)
cat("\nchr9p21 score and leukocyte fraction by CDKN2A copy-number tier\n")
print(dd[, .(n = .N, score_mean = round(mean(score), 2), LF_mean = round(mean(LF), 3), purity_mean = round(mean(purity), 2)), by = tier][order(tier)])
cat("\nrank of chr9p21 by raw effect size among", nrow(res), "bands:", rank(res$raw)[res$band == "chr9p21"], "\n")
