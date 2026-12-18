# =============================================================================
# 03_genomicsem.R — CKM factor structure with GenomicSEM (v0.0.5)
#   1. Exploratory factor analysis on the odd-chromosome genetic correlation matrix
#      (1–3 factors, promax), to propose the structure.
#   2. Confirmatory models on the whole genome (DWLS, usermodel):
#        K2_vasc_met_kid : vascular, metabolic and kidney factors (main model)
#        K3_one_factor9  : a single CKM factor
#      Confirmatory fit is also checked on even chromosomes (independent of the EFA).
# Input : out/ldsc/ldsc_core10_*.rds from 02_ldsc.R
# Output: out/gsem/efa_loadings_odd.csv, model_fit_genomicsem.csv, estimates_genomicsem.csv
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages(library(GenomicSEM))

nine <- c("CAD", "HF", "AF", "IS", "HTN", "T2D_UKB", "BMI", "CKD", "BUN")   # UACR not in the factor models
sub_cov <- function(cv, keep) {                          # restrict S / V / I to a subset of traits
  all <- colnames(cv$S); k <- length(all); i <- match(keep, all)
  vi <- which(lower.tri(matrix(0, k, k), diag = TRUE), arr.ind = TRUE)
  vi <- vi[order(vi[, 2], vi[, 1]), , drop = FALSE]
  sel <- which(vi[, 1] %in% i & vi[, 2] %in% i)
  list(S = cv$S[i, i], V = cv$V[sel, sel], I = cv$I[i, i], N = cv$N[sel], m = cv$m,
       S_Stand = cv$S_Stand[i, i], V_Stand = cv$V_Stand[sel, sel])
}
cv_all  <- sub_cov(readRDS(file.path(DIR$ldsc, "ldsc_core10_all.rds")),  nine)
cv_odd  <- sub_cov(readRDS(file.path(DIR$ldsc, "ldsc_core10_odd.rds")),  nine)
cv_even <- sub_cov(readRDS(file.path(DIR$ldsc, "ldsc_core10_even.rds")), nine)

# ---- 1. EFA on odd chromosomes -------------------------------------------------
Rodd <- cov2cor(as.matrix(Matrix::nearPD(cv_odd$S, corr = FALSE)$mat)); dimnames(Rodd) <- list(nine, nine)
efa <- rbindlist(lapply(1:3, function(nf) {
  f <- factanal(covmat = Rodd, factors = nf, rotation = if (nf > 1) "promax" else "none")
  L <- unclass(f$loadings)
  data.table(n_factors = nf, trait = rownames(L), L)
}), fill = TRUE)
fwrite(efa, file.path(DIR$gsem, "efa_loadings_odd.csv"))

# ---- 2. confirmatory models ---------------------------------------------------------
models <- list(
  K2_vasc_met_kid = "
    Vasc =~ CAD + HF + AF + IS + HTN
    Met  =~ BMI + T2D_UKB + HF + HTN
    Kid  =~ CKD + BUN
    Vasc ~~ Met
    Vasc ~~ Kid
    Met  ~~ Kid",
  K3_one_factor9 = "
    F =~ CAD + HF + AF + IS + HTN + T2D_UKB + BMI + CKD + BUN")

fits <- list(); ests <- list()
for (g in c("all", "even")) {
  cv <- if (g == "all") cv_all else cv_even
  for (m in names(models)) {
    f <- usermodel(cv, estimation = "DWLS", model = models[[m]], CFIcalc = TRUE, std.lv = TRUE, imp_cov = FALSE)
    fits[[paste(g, m)]] <- data.table(genome = g, model = m, f$modelfit)
    ests[[paste(g, m)]] <- data.table(genome = g, model = m, f$results)
  }
}
fit <- rbindlist(fits, fill = TRUE); est <- rbindlist(ests, fill = TRUE)
fwrite(fit, file.path(DIR$gsem, "model_fit_genomicsem.csv"))
fwrite(est, file.path(DIR$gsem, "estimates_genomicsem.csv"))
print(fit)
print(est[genome == "all" & model == "K2_vasc_met_kid", .(lhs, op, rhs, STD_Genotype, STD_Genotype_SE)])
