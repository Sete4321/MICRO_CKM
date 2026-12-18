# =============================================================================
# 06_coloc.R — colocalisation at loci with Bonferroni-significant kidney x cardiometabolic
#              local genetic correlation (from 05_lava_summarise_partial.R)
#   1. Extract all SNPs in each LAVA locus for each trait (positions from the 1000G EUR .bim,
#      GRCh37, matched by rsID so files on different builds line up).
#   2. coloc.abf (single causal variant; p1 = p2 = 1e-4, p12 = 5e-6). Binary traits: type "cc"
#      with log-OR, SE and s = 0.5 (effective N); continuous: type "quant" with MAF and N.
#   3. For pairs not called shared: SuSiE-RSS fine-mapping (L <= 10; LD from 1000G EUR with
#      PLINK, A1-dosage correlations) and coloc.susie over all credible-set pairs; LD-sumstat
#      mismatch from estimate_s_rss (s > 0.1 = poor fit).
#   4. Final call per pair: shared (abf) > shared (SuSiE) > distinct (SuSiE) > distinct (abf) > unresolved.
# Output: out/coloc/coloc_out_kidney_cardiometabolic.tsv, coloc_susie_summary.tsv,
#         coloc_susie_all_cs_pairs.tsv, coloc_final_kidney_cardiometabolic.tsv
# =============================================================================
source("R/00_config.R"); source("R/mr_functions.R")
suppressPackageStartupMessages({ library(coloc); library(susieR) })

RG <- file.path(DIR$coloc, "regions"); dir.create(RG, showWarnings = FALSE)
pairs <- fread(file.path(DIR$lava, "LAVA_partial_kidney_cardiometabolic.tsv"))
pairs[, `:=`(kidney = CKM_NAME(kidney), cardiomet = CKM_NAME(cardiomet))]
loci <- unique(pairs[, .(locus, chr, start, stop)])

# ---- 1. extract regions ----------------------------------------------------------------
ref <- bim_lookup(regions = lapply(seq_len(nrow(loci)), function(i) unlist(loci[i, .(chr, start, stop)])))
ref <- rbindlist(lapply(seq_len(nrow(loci)), function(i) {
  l <- loci[i]; ref[chr == l$chr & pos >= l$start & pos <= l$stop][, locus := l$locus]
}))
for (t in unique(c(pairs$kidney, pairs$cardiomet))) {
  if (length(list.files(RG, paste0("_", t, "\\.tsv\\.gz$")))) next
  d <- read_snps(file.path(DIR$munged, paste0(t, ".tsv.gz")), unique(ref$SNP),
                 select = c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "EAF"))
  d <- unique(d, by = "SNP")
  if (t == "AF") {                                  # rounded BETA/SE in the AF source file: rebuild SE from P
    z <- qnorm(d$P / 2, lower.tail = FALSE); ok <- z > 0 & is.finite(z) & d$BETA != 0
    d[ok, SE := abs(BETA) / z[ok]]
  }
  d <- merge(d, ref[, .(SNP, chr, pos, locus)], by = "SNP", allow.cartesian = TRUE)
  for (lc in unique(d$locus)) fwrite(d[locus == lc], file.path(RG, paste0(lc, "_", t, ".tsv.gz")), sep = "\t")
  msg(t, nrow(d), "SNP-locus rows")
}

# ---- 2. coloc.abf ------------------------------------------------------------------------------
mk <- function(d, t) {
  d <- d[is.finite(BETA) & SE > 0 & !is.na(EAF) & EAF > 0 & EAF < 1]
  l <- list(snp = d$SNP, beta = d$BETA, varbeta = d$SE^2, N = median(d$N), position = d$pos)
  if (t %in% BINARY) { l$type <- "cc"; l$s <- 0.5 } else { l$type <- "quant"; l$MAF <- pmin(d$EAF, 1 - d$EAF) }
  l
}
res <- list()
for (i in seq_len(nrow(pairs))) {
  p <- pairs[i]
  f1 <- file.path(RG, paste0(p$locus, "_", p$kidney, ".tsv.gz")); f2 <- file.path(RG, paste0(p$locus, "_", p$cardiomet, ".tsv.gz"))
  if (!file.exists(f1) || !file.exists(f2)) next
  m <- merge(fread(f1), fread(f2), by = "SNP", suffixes = c(".k", ".c"))
  flip <- m$A1.k == m$A2.c & m$A2.k == m$A1.c
  keep <- flip | (m$A1.k == m$A1.c & m$A2.k == m$A2.c); m <- m[keep]; flip <- flip[keep]
  m[flip, `:=`(BETA.c = -BETA.c, EAF.c = 1 - EAF.c)]
  d1 <- m[, .(SNP, BETA = BETA.k, SE = SE.k, N = N.k, EAF = EAF.k, pos = pos.k)]
  d2 <- m[, .(SNP, BETA = BETA.c, SE = SE.c, N = N.c, EAF = EAF.k, pos = pos.k)]   # one MAF for both
  if (nrow(d1) < 50) next
  r <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(mk(d1, p$kidney), mk(d2, p$cardiomet), p12 = 5e-6))),
                error = function(e) NULL)
  if (is.null(r)) next
  s <- r$summary; top <- r$results[which.max(r$results$SNP.PP.H4), ]
  res[[length(res) + 1]] <- data.table(locus = p$locus, chr = p$chr, kidney = p$kidney, cardiomet = p$cardiomet,
    rho_local = p$rho_marginal, persists = p$persists, genes_GRCh38 = p$genes_GRCh38, nsnps = s[["nsnps"]],
    PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]], PP.H2 = s[["PP.H2.abf"]], PP.H3 = s[["PP.H3.abf"]],
    PP.H4 = s[["PP.H4.abf"]], lead_snp_H4 = top$snp, lead_snp_PP = top$SNP.PP.H4)
}
A <- rbindlist(res, fill = TRUE)
A[, verdict := fifelse(PP.H4 >= 0.8, "shared variant (H4)", fifelse(PP.H3 >= 0.8, "distinct variants (H3)", "inconclusive"))]
fwrite(A, file.path(DIR$coloc, "coloc_out_kidney_cardiometabolic.tsv"), sep = "\t")
print(table(A$verdict))

# ---- 3. SuSiE + coloc.susie for pairs not called shared -------------------------------------
ld_matrix <- function(snps, tag) {                        # A1-dosage correlations, PLINK 1.9
  f <- file.path(DIR$tmp, paste0(tag, ".snps")); writeLines(snps, f)
  out <- file.path(DIR$tmp, tag)
  system2(PLINK, c("--bfile", REF$g1000, "--extract", f, "--maf", 0.01, "--r", "square", "--keep-allele-order",
                   "--write-snplist", "--out", out, "--silent"), stdout = FALSE, stderr = FALSE)
  ids <- readLines(paste0(out, ".snplist")); R <- as.matrix(fread(paste0(out, ".ld"), header = FALSE))
  dimnames(R) <- list(ids, ids); R
}
bim <- fread(paste0(REF$g1000, ".bim"), header = FALSE, select = c(2, 4, 5, 6), col.names = c("SNP", "pos", "a1", "a2"))
bim <- bim[SNP %chin% unique(ref$SNP)]; bim <- bim[!SNP %chin% SNP[duplicated(SNP)]]
todo <- A[verdict != "shared variant (H4)"]
sres <- list(); scs <- list()
for (i in seq_len(nrow(todo))) {
  p <- todo[i]; tg <- paste(p$locus, p$kidney, p$cardiomet, sep = "_")
  a <- fread(file.path(RG, paste0(p$locus, "_", p$kidney, ".tsv.gz"))); b <- fread(file.path(RG, paste0(p$locus, "_", p$cardiomet, ".tsv.gz")))
  m <- merge(merge(a, b, by = "SNP", suffixes = c(".k", ".c")), bim, by = "SNP")
  m[, `:=`(z_k = BETA.k / SE.k, z_c = BETA.c / SE.c)]
  for (s in c("k", "c")) {                                 # orient z to the reference A1 allele
    same <- m[[paste0("A1.", s)]] == m$a1 & m[[paste0("A2.", s)]] == m$a2
    swap <- m[[paste0("A1.", s)]] == m$a2 & m[[paste0("A2.", s)]] == m$a1
    m <- m[same | swap]; sw <- swap[same | swap]
    set(m, which(sw), paste0("z_", s), -m[[paste0("z_", s)]][sw])
  }
  m <- m[is.finite(z_k) & is.finite(z_c)][order(pos)]
  R <- ld_matrix(m$SNP, tg)
  m <- m[SNP %in% rownames(R)]; R <- R[m$SNP, m$SNP]
  ok <- apply(R, 1, function(x) all(is.finite(x)))         # drop monomorphic SNPs (NaN rows)
  m <- m[ok]; R <- R[ok, ok]
  fit <- function(z, n) tryCatch(suppressWarnings(susie_rss(z = z, R = R, n = n, L = 10, max_iter = 500,
                        coverage = 0.95, min_abs_corr = 0.5)), error = function(e) NULL)
  s_k <- tryCatch(estimate_s_rss(m$z_k, R, n = median(m$N.k)), error = function(e) NA)
  s_c <- tryCatch(estimate_s_rss(m$z_c, R, n = median(m$N.c)), error = function(e) NA)
  f1 <- fit(setNames(m$z_k, m$SNP), median(m$N.k)); f2 <- fit(setNames(m$z_c, m$SNP), median(m$N.c))
  n1 <- if (is.null(f1)) NA else length(f1$sets$cs); n2 <- if (is.null(f2)) NA else length(f2$sets$cs)
  row <- data.table(locus = p$locus, kidney = p$kidney, cardiomet = p$cardiomet, nsnps = nrow(m),
                    s_mismatch_kidney = s_k, s_mismatch_cardiomet = s_c, cs_kidney = n1, cs_cardiomet = n2)
  if (!is.null(f1) && !is.null(f2) && isTRUE(n1 > 0) && isTRUE(n2 > 0)) {
    for (nm in c("alpha", "lbf_variable")) { colnames(f1[[nm]]) <- m$SNP; colnames(f2[[nm]]) <- m$SNP }
    names(f1$pip) <- m$SNP; names(f2$pip) <- m$SNP
    cr <- tryCatch(suppressWarnings(suppressMessages(coloc.susie(f1, f2, p12 = 5e-6))), error = function(e) NULL)
    if (!is.null(cr$summary) && nrow(cr$summary)) {
      sm <- as.data.table(cr$summary); scs[[tg]] <- cbind(locus = p$locus, kidney = p$kidney, cardiomet = p$cardiomet, sm)
      best <- sm[which.max(PP.H4.abf)]
      row[, `:=`(max_PP.H4 = best$PP.H4.abf, PP.H3_at_best = best$PP.H3.abf, hit_kidney = best$hit1,
                 hit_cardiomet = best$hit2, n_cs_pairs = nrow(sm))]
    }
  }
  sres[[tg]] <- row
}
S <- rbindlist(sres, fill = TRUE)
S[, susie_verdict := fifelse(is.na(max_PP.H4), "no credible set pair", fifelse(max_PP.H4 >= 0.8, "shared variant (H4)",
                     fifelse(PP.H3_at_best >= 0.8, "distinct (H3)", "inconclusive")))]
fwrite(S, file.path(DIR$coloc, "coloc_susie_summary.tsv"), sep = "\t")
fwrite(rbindlist(scs, fill = TRUE), file.path(DIR$coloc, "coloc_susie_all_cs_pairs.tsv"), sep = "\t")

# ---- 4. final call -------------------------------------------------------------------------------
S[, ld_fit := fifelse(pmax(s_mismatch_kidney, s_mismatch_cardiomet, na.rm = TRUE) > 0.1, "poor (s>0.1)", "ok")]
M <- merge(A, S, by = c("locus", "kidney", "cardiomet"), all.x = TRUE, suffixes = c("", ".susie"))
M[, final_call := fcase(
  startsWith(verdict, "shared"), "shared (abf)",
  !is.na(susie_verdict) & startsWith(susie_verdict, "shared"), fifelse(ld_fit == "ok", "shared (SuSiE)", "shared (SuSiE, LD fit poor)"),
  !is.na(susie_verdict) & startsWith(susie_verdict, "distinct"), fifelse(ld_fit == "ok", "distinct (SuSiE)", "distinct (SuSiE, LD fit poor)"),
  startsWith(verdict, "distinct"), "distinct (abf)",
  default = "unresolved")]
fwrite(M, file.path(DIR$coloc, "coloc_final_kidney_cardiometabolic.tsv"), sep = "\t")
print(M[, .N, by = final_call]); msg("loci with any shared pair:", uniqueN(M[startsWith(final_call, "shared"), locus]))
