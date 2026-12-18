# =============================================================================
# mr_functions.R — two-sample Mendelian randomisation and helper functions
# (base R + data.table)
#
#   harmonise()     align outcome to exposure effect allele; palindromic SNPs kept
#                   only when both files give EAF outside 0.42–0.58
#   mr_ivw()        IVW, multiplicative random effects (Wald ratio for 1 SNP)
#   mr_egger()      MR-Egger (orientation to positive exposure effects)
#   mr_wmedian()    weighted median (Bowden 2016), parametric-bootstrap SE
#   mr_wmode()      simple weighted mode (Hartwig 2017, phi = 1), bootstrap SE
#   mr_fit()        all of the above + Cochran Q + Steiger direction
#   clump_plink()   LD clumping with PLINK 1.9 (r2, kb window, p1 threshold)
#   in_pleio()      flag SNPs at LCT / ABO / FUT2
# =============================================================================

PALINDROMIC <- function(a, b) (a == "A" & b == "T") | (a == "T" & b == "A") |
                              (a == "C" & b == "G") | (a == "G" & b == "C")

# exposure / outcome: data.tables with SNP, ea, oa, beta, se, (eaf, n, chr, pos)
harmonise <- function(exposure, outcome) {
  e <- copy(exposure)[SNP %in% outcome$SNP]
  if (!nrow(e)) return(NULL)
  o <- outcome[match(e$SNP, outcome$SNP)]
  same <- e$ea == o$ea & e$oa == o$oa
  flip <- e$ea == o$oa & e$oa == o$ea
  pal  <- PALINDROMIC(e$ea, e$oa)
  xf <- suppressWarnings(as.numeric(e$eaf)); yf <- suppressWarnings(as.numeric(o$eaf))
  pal_ok   <- is.finite(xf) & is.finite(yf) & (xf < .42 | xf > .58) & (yf < .42 | yf > .58)
  pal_flip <- pal_ok & ((xf > .5) != (yf > .5))
  by <- ifelse(pal, ifelse(pal_flip, -o$beta, o$beta), ifelse(flip, -o$beta, o$beta))
  keep <- ifelse(pal, pal_ok, same | flip) & is.finite(by) & o$se > 0
  keep[is.na(keep)] <- FALSE
  if (!any(keep)) return(NULL)
  data.table(SNP = e$SNP, chr = if ("chr" %in% names(e)) e$chr else NA,
             pos = if ("pos" %in% names(e)) e$pos else NA,
             bx = e$beta, sx = e$se, nx = if ("n" %in% names(e)) as.numeric(e$n) else NA,
             by = by, sy = o$se, ny = if ("n" %in% names(o)) as.numeric(o$n) else NA)[keep]
}

mr_ivw <- function(bx, by, sy) {
  w <- 1 / sy^2; k <- length(bx)
  b <- sum(w * bx * by) / sum(w * bx^2)
  q <- sum(w * (by - b * bx)^2)
  se <- sqrt(1 / sum(w * bx^2)) * if (k > 1) sqrt(max(1, q / (k - 1))) else 1
  list(b = b, se = se, Q = q, Q_df = k - 1, Q_p = if (k > 1) pchisq(q, k - 1, lower.tail = FALSE) else NA)
}

mr_egger <- function(bx, by, sy) {
  s <- sign(bx); bx <- bx * s; by <- by * s; w <- 1 / sy^2; k <- length(bx)
  X <- cbind(1, bx); A <- crossprod(X, X * w)
  beta <- solve(A, crossprod(X, w * by))
  sig2 <- max(1, sum(w * (by - X %*% beta)^2) / (k - 2))
  se <- sqrt(diag(solve(A)) * sig2)
  p <- 2 * pt(abs(beta / se), k - 2, lower.tail = FALSE)
  list(b = beta[2], se = se[2], p = p[2], intercept = beta[1], int_p = p[1])
}

.wmed <- function(b, w) {                       # weighted median of one vector
  o <- order(b); b <- b[o]; w <- w[o] / sum(w)
  cs <- cumsum(w) - 0.5 * w
  i <- max(2, min(length(b), sum(cs < 0.5) + 1))
  b[i - 1] + (b[i] - b[i - 1]) * (0.5 - cs[i - 1]) / (cs[i] - cs[i - 1])
}
mr_wmedian <- function(bx, by, sx, sy, nboot = 1000) {
  ratio <- by / bx; sr <- sy / abs(bx); w <- 1 / sr^2; k <- length(bx)
  est <- .wmed(ratio, w)
  boot <- replicate(nboot, .wmed((by + rnorm(k) * sy) / (bx + rnorm(k) * sx), w))
  list(b = est, se = sd(boot) * sqrt((nboot - 1) / nboot))
}

.wmode <- function(b, s, phi = 1) {             # simple weighted mode, normal kernel
  w <- s^-2 / sum(s^-2)
  h <- 0.9 * min(sd(b) * sqrt((length(b) - 1) / length(b)), mad(b)) * length(b)^(-0.2) * phi
  if (!is.finite(h) || h <= 0) h <- 1e-8
  g <- seq(min(b), max(b), length.out = 256)
  dens <- colSums(w * exp(-0.5 * outer(b, g, function(x, y) (y - x) / h)^2))
  g[which.max(dens)]
}
mr_wmode <- function(bx, by, sx, sy, nboot = 1000) {
  ratio <- by / bx; sr <- sy / abs(bx); k <- length(bx)
  est <- .wmode(ratio, sr)
  boot <- replicate(nboot, .wmode((by + rnorm(k) * sy) / (bx + rnorm(k) * sx), sr))
  list(b = est, se = sd(boot) * sqrt((nboot - 1) / nboot))
}

# Steiger: variance explained from z^2 / (z^2 + N)
steiger_correct <- function(bx, sx, nx, by, sy, ny) {
  zx <- bx / sx; zy <- by / sy
  sum(zx^2 / (zx^2 + nx), na.rm = TRUE) > sum(zy^2 / (zy^2 + ny), na.rm = TRUE)
}

# h: output of harmonise(). full = FALSE gives IVW / Wald only.
# robust_methods: "if_nominal" fits weighted median / mode only where IVW P < 0.05
mr_fit <- function(h, full = TRUE, robust_methods = c("if_nominal", "always", "never"), nboot = 1000) {
  robust_methods <- match.arg(robust_methods)
  bx <- h$bx; sx <- h$sx; by <- h$by; sy <- h$sy; k <- length(bx)
  r <- list(nsnp = k, F_mean = mean((bx / sx)^2),
            steiger_correct = steiger_correct(bx, sx, h$nx, by, sy, h$ny))
  if (k == 1) {
    r$method <- "Wald ratio"; r$b <- by / bx; r$se <- sy / abs(bx)
  } else {
    iv <- mr_ivw(bx, by, sy)
    r$method <- "IVW"; r$b <- iv$b; r$se <- iv$se; r$Q <- iv$Q; r$Q_df <- iv$Q_df; r$Q_p <- iv$Q_p
    if (full && k >= 3) {
      eg <- mr_egger(bx, by, sy)
      r$egger_b <- eg$b; r$egger_se <- eg$se; r$egger_p <- eg$p
      r$egger_intercept <- eg$intercept; r$egger_int_p <- eg$int_p
    }
  }
  r$p <- 2 * pnorm(-abs(r$b / r$se))
  if (full && k >= 3 && (robust_methods == "always" || (robust_methods == "if_nominal" && r$p < 0.05))) {
    wm <- mr_wmedian(bx, by, sx, sy, nboot); wo <- mr_wmode(bx, by, sx, sy, nboot)
    r$wmed_b <- wm$b; r$wmed_se <- wm$se; r$wmed_p <- 2 * pnorm(-abs(wm$b / wm$se))
    r$wmode_b <- wo$b; r$wmode_se <- wo$se; r$wmode_p <- 2 * pnorm(-abs(wo$b / wo$se))
  }
  as.data.table(r)
}

# sign agreement of IVW, Egger, weighted median and weighted mode
direction_consistent <- function(R) {
  cols <- intersect(c("b", "egger_b", "wmed_b", "wmode_b"), names(R))
  apply(as.matrix(R[, ..cols]), 1, function(x) length(unique(sign(x[!is.na(x)]))) == 1)
}

# Random-effects (DerSimonian–Laird) meta-analysis of estimates y with SEs s
meta_dl <- function(y, s) {
  v <- s^2; w <- 1 / v; fe <- sum(w * y) / sum(w); Q <- sum(w * (y - fe)^2); k <- length(y)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  wr <- 1 / (v + tau2); re <- sum(wr * y) / sum(wr); se <- sqrt(1 / sum(wr))
  list(b = re, se = se, p = 2 * pnorm(-abs(re / se)), Q_p = if (k > 1) pchisq(Q, k - 1, lower.tail = FALSE) else NA,
       I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0)
}

# LD clumping with PLINK 1.9. d: data.table with SNP and P columns.
clump_plink <- function(d, snp = "SNP", p = "P", p1 = 5e-8, r2 = 0.001, kb = 10000,
                        bfile = REF$g1000, tag = basename(tempfile("clump"))) {
  f <- file.path(DIR$tmp, paste0(tag, ".in")); out <- file.path(DIR$tmp, tag)
  fwrite(data.table(SNP = d[[snp]], P = d[[p]]), f, sep = "\t")
  system2(PLINK, c("--bfile", bfile, "--clump", f, "--clump-snp-field", "SNP", "--clump-field", "P",
                   "--clump-p1", p1, "--clump-p2", 1, "--clump-r2", r2, "--clump-kb", kb,
                   "--out", out, "--silent", "--allow-no-sex"), stdout = FALSE, stderr = FALSE)
  cf <- paste0(out, ".clumped")
  if (!file.exists(cf) || file.size(cf) == 0) return(character(0))
  fread(cf)$SNP
}

in_pleio <- function(chr, pos) {
  hit <- rep("", length(chr))
  for (nm in names(PLEIO_LOCI)) {
    L <- PLEIO_LOCI[[nm]]
    hit[!is.na(chr) & chr == L["chr"] & pos >= L["start"] & pos <= L["end"]] <- nm
  }
  hit
}

# rsID -> GRCh37 chr/pos/alleles from the 1000G EUR .bim (only the SNPs asked for)
bim_lookup <- function(snps = NULL, regions = NULL, bfile = REF$g1000) {
  b <- fread(paste0(bfile, ".bim"), header = FALSE, select = c(1, 2, 4, 5, 6),
             col.names = c("chr", "SNP", "pos", "a1", "a2"))
  keep <- rep(FALSE, nrow(b))
  if (!is.null(snps)) keep <- keep | b$SNP %chin% snps
  if (!is.null(regions)) for (r in regions) keep <- keep | (b$chr == r[1] & b$pos >= r[2] & b$pos <= r[3])
  unique(b[keep & startsWith(SNP, "rs")], by = "SNP")
}

# Read rows of a large summary-statistics file for a set of rsIDs (column `snpcol`)
read_snps <- function(file, snps, snpcol = "SNP", select = NULL) {
  d <- fread(file, select = select, showProgress = FALSE)
  d[get(snpcol) %chin% snps]
}
