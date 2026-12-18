# =============================================================================
# 02_ldsc.R — SNP heritability and genetic correlations (LD score regression)
#
# GenomicSEM::ldsc() implements LD score regression (200-block jackknife,
# liability-scale conversion) and returns the S (genetic covariance),
# V (sampling covariance) and I (intercept) matrices used downstream.
# 02b_ldsc_official.R runs the same analysis with the official ldsc software.
#
# Steps
#   1. Write ldsc-format .sumstats.gz for each trait: HapMap3 SNPs, alleles aligned to
#      w_hm3.snplist, Z recomputed from P with the effect's sign (robust to rounded
#      BETA/SE), chi2 > max(80, 0.001 * max N) removed (as ldsc munge_sumstats.py).
#   2. GenomicSEM::ldsc on all 15 traits with standardisation.
#   3. The same for the 10 core traits, whole genome and odd / even chromosomes
#      (factor analysis; LAVA sample-overlap matrix).
# Output: out/ldsc/h2_all15.csv, rg_all15.csv (long format, FDR), S/V/I matrices, *.rds
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages(library(GenomicSEM))

SS <- file.path(DIR$ldsc, "sumstats"); dir.create(SS, showWarnings = FALSE)
hm3 <- fread(REF$hm3)[, .(SNP, A1r = A1, A2r = A2)]
COMP <- c(A = "T", T = "A", C = "G", G = "C")

make_ldsc_input <- function(id) {
  out <- file.path(SS, paste0(id, ".sumstats.gz"))
  if (file.exists(out)) return(out)
  d <- fread(file.path(DIR$munged_hm3, paste0(id, ".tsv.gz")), select = c("SNP", "A1", "A2", "Z", "P", "N"))
  d <- na.omit(d)
  zp <- sign(d$Z) * qnorm(d$P / 2, lower.tail = FALSE)
  d[, Z := ifelse(is.finite(zp) & P > 1e-300, zp, Z)]
  d <- merge(d, hm3, by = "SNP")
  same <- d$A1 == d$A1r & d$A2 == d$A2r;            swap <- d$A1 == d$A2r & d$A2 == d$A1r
  same_s <- COMP[d$A1] == d$A1r & COMP[d$A2] == d$A2r; swap_s <- COMP[d$A1] == d$A2r & COMP[d$A2] == d$A1r
  ok <- same | swap | same_s | swap_s
  d <- d[ok]; flip <- (swap | swap_s)[ok]
  d[flip, Z := -Z]
  d <- d[Z^2 <= max(80, 0.001 * max(N))]
  fwrite(d[, .(SNP, N, Z, A1 = A1r, A2 = A2r)], out, sep = "\t")
  out
}
files <- vapply(TRAITS$id, make_ldsc_input, "")

run_ldsc <- function(ids, tag, select = FALSE) {
  rds <- file.path(DIR$ldsc, paste0("ldsc_", tag, ".rds"))
  if (file.exists(rds)) return(readRDS(rds))
  pp <- TRAITS[match(ids, id), pop_prev]
  old <- setwd(DIR$ldsc); on.exit(setwd(old))
  cv <- ldsc(traits = files[ids], sample.prev = ifelse(is.na(pp), NA, 0.5), population.prev = pp,
             ld = REF$ld, wld = REF$ld, trait.names = ids, stand = TRUE, select = select,
             ldsc.log = paste0("ldsc_", tag))
  saveRDS(cv, rds); cv
}

# ---- 15 traits: heritability and genetic correlations ------------------------
cv <- run_ldsc(TRAITS$id, "all15")
k <- length(TRAITS$id)
idx <- which(lower.tri(matrix(0, k, k), diag = TRUE), arr.ind = TRUE)   # GenomicSEM V order: lower triangle by column
idx <- idx[order(idx[, 2], idx[, 1]), , drop = FALSE]
se_S  <- sqrt(diag(cv$V)); se_R <- sqrt(diag(cv$V_Stand))
h2 <- data.table(trait = TRAITS$id, h2_liab = diag(cv$S),
                 se = se_S[idx[, 1] == idx[, 2]], intercept = diag(cv$I), pop_prev = TRAITS$pop_prev)
rg <- data.table(p1 = TRAITS$id[idx[, 2]], p2 = TRAITS$id[idx[, 1]], rg = cv$S_Stand[idx], se = se_R,
                 gcov_int = cv$I[idx])[p1 != p2]
rg[, p := 2 * pnorm(-abs(rg / se))][, fdr := bh(p)]
fwrite(h2, file.path(DIR$ldsc, "h2_all15.csv")); fwrite(rg, file.path(DIR$ldsc, "rg_all15.csv"))
for (m in c("S", "V", "I", "S_Stand", "V_Stand")) fwrite(as.data.table(cv[[m]]), file.path(DIR$ldsc, paste0("all15_", m, ".csv")))
msg("15 traits:", nrow(rg), "pairs,", sum(rg$fdr < 0.05), "at FDR < 0.05")

# ---- 10 core traits: whole genome, odd and even chromosomes -------------------
cv10    <- run_ldsc(CORE10, "core10_all")
cv10odd <- run_ldsc(CORE10, "core10_odd", select = "ODD")
cv10evn <- run_ldsc(CORE10, "core10_even", select = "EVEN")
I10 <- cv10$I; dimnames(I10) <- list(CORE10, CORE10)
fwrite(as.data.table(I10, keep.rownames = "trait"), file.path(DIR$ldsc, "core10_all_intercepts.csv"))
