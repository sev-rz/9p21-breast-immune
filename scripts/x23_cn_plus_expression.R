# x23: does a band's expression score add anything to its copy-number call?
# For every band: leukocyte fraction (logit) on copy number alone, expression alone, and both,
# with subtype, purity and genome-wide damage (outside the band) controlled in every model.
# Also, for 9p21: "functional loss" (copy loss AND CDKN2A-band expression low) against "passive loss"
# (copy loss but expression not low).
#
# Run from the repo root:  TAG=x22_rho05 Rscript scripts/x23_cn_plus_expression.R
suppressMessages(library(data.table))
tag <- Sys.getenv("TAG", "x22_rho05"); logit <- function(p) log(p / (1 - p))
ols <- function(y, X) {
  X <- cbind(1, X); XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, y); e <- drop(y - X %*% b)
  h <- rowSums((X %*% XtXi) * X); V <- XtXi %*% crossprod(X * (e / (1 - h)), X * (e / (1 - h))) %*% XtXi
  se <- sqrt(diag(V)); list(b = unname(drop(b)), se = unname(se), df = nrow(X) - ncol(X), r2 = 1 - sum(e^2) / sum((y - mean(y))^2), nm = colnames(X))
}
coef1 <- function(f, k) { est <- f$b[k]; se <- f$se[k]; c(est = est, lo = est - qt(.975, f$df) * se, hi = est + qt(.975, f$df) * se, p = 2 * pt(-abs(est / se), f$df)) }

nes <- fread(sprintf("results/%s_band_nes.csv", tag))
lf <- fread("data/raw/leuk.tsv", header = FALSE, col.names = c("ct", "bc", "LF"))[ct == "BRCA"]
lf[, key := substr(bc, 1, 15)]; lf <- lf[grepl("-01$", key)][!duplicated(key)]
pu <- fread("data/raw/mastercalls.txt")[, .(key = substr(array, 1, 15), purity)][!duplicated(key)]
pt <- fread("data/raw/cbp_patient.csv")[, .(pat = patientId, sub = sub("BRCA_", "", SUBTYPE))]
cna <- fread("data/raw/brca_cna_gistic.txt"); cm <- as.matrix(cna[, -(1:2)]); rownames(cm) <- cna$Hugo_Symbol
d <- merge(merge(lf[, .(key, LF)], pu, by = "key"), data.table(sid = nes$sample)[, .(key = sid)], by = "key")
d[, pat := substr(key, 1, 12)]; d <- merge(d, pt, by = "pat"); d <- d[!is.na(purity) & !is.na(sub) & key %in% colnames(cm)]
d[, y := logit(pmin(pmax(LF, 1e-3), 1 - 1e-3))]
sd_ <- model.matrix(~ sub, d)[, -1]; d <- cbind(d, sd_); subv <- colnames(sd_)
cmm <- cm[, d$key]; altc <- colSums(abs(cmm) >= 1, na.rm = TRUE); ng <- nrow(cmm)
g <- strsplit(readLines("data/raw/c1.all.v2024.1.Hs.symbols.gmt"), "\t"); sets <- setNames(lapply(g, function(z) z[-(1:2)]), sapply(g, `[`, 1))
N <- as.matrix(nes[match(d$key, sample), -1, with = FALSE]); bands <- colnames(N)
cat("tumours:", nrow(d), " score file:", tag, "\n")

res <- rbindlist(lapply(bands, function(b) {
  inb <- rownames(cmm) %in% sets[[b]]; if (sum(inb) < 5) return(NULL)
  cn <- colMeans(cmm[inb, , drop = FALSE], na.rm = TRUE); cn <- (cn - mean(cn)) / sd(cn)
  z <- (N[, b] - mean(N[, b])) / sd(N[, b])
  burden <- (altc - colSums(abs(cmm[inb, , drop = FALSE]) >= 1, na.rm = TRUE)) / (ng - sum(inb))
  C <- as.matrix(cbind(d[, ..subv], purity = d$purity, burden = burden))
  f_cn <- ols(d$y, cbind(cn = cn, C)); f_z <- ols(d$y, cbind(z = z, C)); f_both <- ols(d$y, cbind(cn = cn, z = z, C))
  a <- coef1(f_cn, 2); c2 <- coef1(f_both, 2); e2 <- coef1(f_both, 3); e1 <- coef1(f_z, 2)
  data.table(band = b, cn_alone = a["est"], cn_alone_p = a["p"], expr_alone = e1["est"], expr_alone_p = e1["p"],
             cn_in_both = c2["est"], cn_in_both_lo = c2["lo"], cn_in_both_hi = c2["hi"], cn_in_both_p = c2["p"],
             expr_in_both = e2["est"], expr_in_both_lo = e2["lo"], expr_in_both_hi = e2["hi"], expr_in_both_p = e2["p"],
             r2_cn = f_cn$r2, r2_both = f_both$r2, r2_gain_from_expr = f_both$r2 - f_cn$r2, cor_cn_expr = cor(cn, z))
}))
res[, `:=`(cn_alone_fdr = p.adjust(cn_alone_p, "BH"), expr_in_both_fdr = p.adjust(expr_in_both_p, "BH"), cn_in_both_fdr = p.adjust(cn_in_both_p, "BH"))]
fwrite(res, sprintf("results/x23_cn_plus_expr_%s.csv", tag))
cat("\nbands:", nrow(res), "\n")
cat("copy number alone, FDR<0.05:", sum(res$cn_alone_fdr < .05), "| expression adds (FDR<0.05) given copy number:", sum(res$expr_in_both_fdr < .05),
    "| copy number still matters given expression:", sum(res$cn_in_both_fdr < .05), "\n")
cat("median R2 gain from adding expression:", signif(median(res$r2_gain_from_expr), 2), " max:", signif(max(res$r2_gain_from_expr), 2), "\n")
show <- res[band %in% c("chr9p21", "chr1q21", "chr1q22", "chr1q23", "chr1q24", "chr1q25", "chr1q31", "chr1q32", "chr1q41", "chr1q42", "chr1q43", "chr1q44")]
print(show[, .(band, cor = round(cor_cn_expr, 2), cn_alone = round(cn_alone, 3), cn_both = round(cn_in_both, 3), cn_lo = round(cn_in_both_lo, 3), cn_hi = round(cn_in_both_hi, 3),
               expr_both = round(expr_in_both, 3), e_lo = round(expr_in_both_lo, 3), e_hi = round(expr_in_both_hi, 3), r2gain = signif(r2_gain_from_expr, 2))])

# ---- 9p21: functional loss vs passive loss ----
b <- "chr9p21"; z <- N[, b]; loss <- cmm["CDKN2A", ] <= -1; low <- z <= quantile(z[!loss], 1/3)   # "low" = bottom third among tumours with no CDKN2A loss
grp <- ifelse(!loss, "no loss", ifelse(low, "loss + expression low (functional)", "loss + expression not low (passive)"))
grp <- factor(grp, c("no loss", "loss + expression not low (passive)", "loss + expression low (functional)"))
inb <- rownames(cmm) %in% sets[[b]]; burden <- (altc - colSums(abs(cmm[inb, , drop = FALSE]) >= 1, na.rm = TRUE)) / (ng - sum(inb))
C <- as.matrix(cbind(d[, ..subv], purity = d$purity, burden = burden))
X <- cbind(passive = as.numeric(grp == levels(grp)[2]), functional = as.numeric(grp == levels(grp)[3]), C)
f0 <- ols(d$y, X[, 1:2]); f1 <- ols(d$y, X)
cat("\n9p21 (CDKN2A call + chr9p21 score): effect on logit(LF) versus 'no loss'\n")
print(data.table(group = levels(grp), n = as.integer(table(grp)), LF_mean = round(tapply(d$LF, grp, mean), 3)))
r <- rbind(raw_passive = coef1(f0, 2), raw_functional = coef1(f0, 3), adj_passive = coef1(f1, 2), adj_functional = coef1(f1, 3))
print(round(r, 3))
deep <- cmm["CDKN2A", ] <= -2
f2 <- ols(d$y, cbind(deep = as.numeric(deep), shallow = as.numeric(loss & !deep), C)); cat("\nCDKN2A deep (n=", sum(deep), ") and shallow (n=", sum(loss & !deep), ") versus none, adjusted\n", sep = "")
print(round(rbind(deep = coef1(f2, 2), shallow = coef1(f2, 3)), 3))

tiers <- data.table(term = c("raw passive", "raw functional", "adjusted passive", "adjusted functional", "adjusted deep (CDKN2A -2)", "adjusted shallow (CDKN2A -1)"),
                    n = c(sum(grp == levels(grp)[2]), sum(grp == levels(grp)[3]), sum(grp == levels(grp)[2]), sum(grp == levels(grp)[3]), sum(deep), sum(loss & !deep)),
                    as.data.table(rbind(coef1(f0, 2), coef1(f0, 3), coef1(f1, 2), coef1(f1, 3), coef1(f2, 2), coef1(f2, 3))))
fwrite(tiers, sprintf("results/x23_9p21_tiers_%s.csv", tag))
