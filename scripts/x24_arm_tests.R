# x24: whole-arm test. Is the lower leukocyte fraction with 1q gain (and 16q loss) still there when the
# damage control leaves out the WHOLE arm, and how does it rank against every other arm?
#
# Arm level = share of the arm's genes with a gain call (>= +1) or a loss call (<= -1), using the genes in
# the MSigDB C1 band sets (every band of the arm). "Arm altered" = at least 70% of genes (Alessi et al. 2023).
# Burden = share of genes altered OUTSIDE the tested arm(s), so the arm can't explain itself.
#
# Run from the repo root:  Rscript scripts/x24_arm_tests.R
suppressMessages(library(data.table))
logit <- function(p) log(p / (1 - p))
ols <- function(y, X) {
  X <- cbind(1, X); XtXi <- solve(crossprod(X)); b <- XtXi %*% crossprod(X, y); e <- drop(y - X %*% b)
  h <- rowSums((X %*% XtXi) * X); V <- XtXi %*% crossprod(X * (e / (1 - h)), X * (e / (1 - h))) %*% XtXi
  list(b = unname(drop(b)), se = unname(sqrt(diag(V))), df = nrow(X) - ncol(X), nm = colnames(X))
}
cf <- function(f, k) { est <- f$b[k]; se <- f$se[k]; c(est = est, lo = est - qt(.975, f$df) * se, hi = est + qt(.975, f$df) * se, p = 2 * pt(-abs(est / se), f$df)) }

lf <- fread("data/raw/leuk.tsv", header = FALSE, col.names = c("ct", "bc", "LF"))[ct == "BRCA"]
lf[, key := substr(bc, 1, 15)]; lf <- lf[grepl("-01$", key)][!duplicated(key)]
pu <- fread("data/raw/mastercalls.txt")[, .(key = substr(array, 1, 15), purity)][!duplicated(key)]
pt <- fread("data/raw/cbp_patient.csv")[, .(pat = patientId, sub = sub("BRCA_", "", SUBTYPE))]
cna <- fread("data/raw/brca_cna_gistic.txt"); cm <- as.matrix(cna[, -(1:2)]); rownames(cm) <- cna$Hugo_Symbol
d <- merge(lf[, .(key, LF)], pu, by = "key"); d[, pat := substr(key, 1, 12)]; d <- merge(d, pt, by = "pat")
d <- d[!is.na(purity) & !is.na(sub) & key %in% colnames(cm)]; d[, y := logit(pmin(pmax(LF, 1e-3), 1 - 1e-3))]
cmm <- cm[!duplicated(rownames(cm)), d$key]
g <- strsplit(readLines("data/raw/c1.all.v2024.1.Hs.symbols.gmt"), "\t"); sets <- setNames(lapply(g, function(z) z[-(1:2)]), sapply(g, `[`, 1))
sets <- sets[grepl("^chr", names(sets))]; arm_of <- sub("^chr(\\d+|X|Y)([pq]).*", "chr\\1\\2", names(sets))
arm_genes <- lapply(split(sets, arm_of), function(s) intersect(unique(unlist(s)), rownames(cmm)))
arm_genes <- arm_genes[lengths(arm_genes) >= 30]
all_g <- unique(unlist(arm_genes)); alt <- abs(cmm[all_g, ]) >= 1
cat("tumours:", nrow(d), " arms:", length(arm_genes), " genes used:", length(all_g), "\n")

sv <- model.matrix(~ sub, d)[, -1]; subv <- colnames(sv); D <- cbind(d, sv)
frac <- function(a, dir) colMeans(if (dir == "gain") cmm[arm_genes[[a]], ] >= 1 else cmm[arm_genes[[a]], ] <= -1)
burden_out <- function(arms) { out <- unique(unlist(arm_genes[arms])); (colSums(alt) - colSums(alt[rownames(alt) %in% out, , drop = FALSE])) / (nrow(alt) - sum(rownames(alt) %in% out)) }
covs <- function(arms) cbind(as.matrix(D[, ..subv]), purity = D$purity, burden = burden_out(arms))

# ---- every arm, gain and loss, whole-arm fraction, per +10 points of arm share ----
scan <- rbindlist(lapply(names(arm_genes), function(a) rbindlist(lapply(c("gain", "loss"), function(dir) {
  x <- frac(a, dir) * 10; if (sd(x) == 0) return(NULL); C <- covs(a)
  r0 <- cf(ols(D$y, cbind(x = x)), 2); r1 <- cf(ols(D$y, cbind(x = x, C[, subv, drop = FALSE])), 2); r3 <- cf(ols(D$y, cbind(x = x, C)), 2)
  data.table(arm = a, dir = dir, genes = length(arm_genes[[a]]), mean_share = round(mean(x / 10), 2), raw = r0["est"], sub = r1["est"], adj = r3["est"], lo = r3["lo"], hi = r3["hi"], p = r3["p"])
}))))
scan[, fdr := p.adjust(p, "BH")]; setorder(scan, p); fwrite(scan, "results/x24_arm_scan.csv")
cat("\nAll arms, adjusted effect of +10 points of arm share on logit(LF) (subtype, purity, burden outside the arm)\n")
cat("tests:", nrow(scan), "; p<0.05:", sum(scan$p < .05), "(chance ~", round(.05 * nrow(scan), 1), "); FDR<0.05:", sum(scan$fdr < .05), "\n")
print(scan[1:10, .(arm, dir, mean_share, raw = round(raw, 3), adj = round(adj, 3), lo = round(lo, 3), hi = round(hi, 3), fdr = signif(fdr, 2))])
print(scan[(arm == "chr9p" & dir == "loss") | (arm == "chr1q" & dir == "gain") | (arm == "chr16q" & dir == "loss"),
           .(arm, dir, mean_share, raw = round(raw, 3), adj = round(adj, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), fdr = signif(fdr, 2), rank = match(paste(arm, dir), paste(scan$arm, scan$dir)))])

# ---- the three arms together, with a yes/no "arm altered" (>= 70%) as well ----
g1 <- frac("chr1q", "gain"); l16 <- frac("chr16q", "loss"); l9 <- frac("chr9p", "loss")
C <- covs(c("chr1q", "chr16q", "chr9p"))
f <- ols(D$y, cbind(gain1q = g1 * 10, loss16q = l16 * 10, loss9p = l9 * 10, C))
cat("\nTogether (per +10 points): 1q gain, 16q loss, 9p loss; burden outside all three arms\n"); print(round(rbind(gain1q = cf(f, 2), loss16q = cf(f, 3), loss9p = cf(f, 4)), 3))
b1 <- as.numeric(g1 >= .7); b16 <- as.numeric(l16 >= .7); b9 <- as.numeric(l9 >= .7)
cat("\nArm altered (>=70% of genes): 1q gain n=", sum(b1), ", 16q loss n=", sum(b16), ", 9p loss n=", sum(b9), ", 1q gain & 16q loss n=", sum(b1 * b16), "\n", sep = "")
f <- ols(D$y, cbind(gain1q = b1, loss16q = b16, loss9p = b9, C)); print(round(rbind(gain1q = cf(f, 2), loss16q = cf(f, 3), loss9p = cf(f, 4)), 3))
f <- ols(D$y, cbind(gain1q = b1, loss16q = b16, both = b1 * b16, C)); cat("with their overlap term:\n"); print(round(rbind(gain1q_only = cf(f, 2), loss16q_only = cf(f, 3), extra_when_both = cf(f, 4)), 3))

# ---- inside each subtype ----
cat("\n1q gain share (+10 points) within subtype, adjusted\n")
print(rbindlist(lapply(sort(unique(D$sub)), function(s) { i <- D$sub == s; if (sum(i) < 60) return(NULL)
  x <- g1[i] * 10; Cs <- cbind(purity = D$purity[i], burden = burden_out("chr1q")[i]); r <- cf(ols(D$y[i], cbind(x = x, Cs)), 2)
  data.table(subtype = s, n = sum(i), mean_share = round(mean(g1[i]), 2), est = round(r["est"], 3), lo = round(r["lo"], 3), hi = round(r["hi"], 3), p = signif(r["p"], 2)) })))
