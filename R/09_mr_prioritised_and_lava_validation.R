# =============================================================================
# 09_mr_prioritised_and_lava_validation.R
# (1) Gut taxa <-> CKM traits, both directions, full summary statistics:
#     discovery = MiBioGen genera (GWAS Catalog, European full summary statistics),
#     replication = Dutch Microbiome Project (DMP) species; taxa listed in config/microbiome_manifest.tsv.
# (2) MR check of the LAVA local genetic correlations: kidney (CKD, BUN, UACR) x cardiometabolic
#     traits, both directions; genome-wide IVW, and IVW using only instruments inside LAVA loci
#     with significant positive or negative local rg for that pair (and those outside).
# Instruments: CKM traits P < 5e-8, taxa P < 1e-5; clumped r2 < 0.001 / 10 Mb; F > 10.
# Input : microbiome/<GCST>.Build37.f.tsv.gz (GWAS Catalog harmonised GRCh37 files) and
#         config/microbiome_manifest.tsv (gcst, pmid, label)
# Output: out/mr/prioritised/microbiome_ckm_mr.tsv, lava_validation_mr_genomewide.tsv,
#         lava_validation_mr_stratified.tsv, lava_validation_strata_contrast.tsv
# =============================================================================
source("R/00_config.R"); source("R/mr_functions.R")
OUT <- file.path(DIR$mr, "prioritised"); dir.create(OUT, showWarnings = FALSE)

man <- fread("config/microbiome_manifest.tsv")          # gcst, pmid, label (one row per file)
man[, resource := fifelse(pmid == 33462485, "MiBioGen", "DMP")]
man[, taxon := sub(" \\((MiBioGen genus|DMP species)\\)", "", label)]
UNIT <- c(GCST90017038 = "Oxalobacter", GCST90027810 = "Oxalobacter", GCST90016971 = "Bilophila", GCST90027814 = "Bilophila",
          GCST90016987 = "Desulfovibrio", GCST90027815 = "Desulfovibrio", GCST90016995 = "Escherichia", GCST90027816 = "Escherichia",
          GCST90017066 = "Ruminococcus torques", GCST90027841 = "Ruminococcus torques", GCST90017035 = "Olsenella",
          GCST90016961 = "Akkermansia", GCST90027819 = "Akkermansia", GCST90017045 = "Prevotella copri", GCST90027774 = "Prevotella copri",
          GCST90017007 = "Faecalibacterium", GCST90027797 = "Faecalibacterium", GCST90016998 = "Eubacterium eligens",
          GCST90027790 = "Eubacterium eligens")
man <- man[gcst %in% names(UNIT)][, unit := UNIT[gcst]]

# ---- readers --------------------------------------------------------------------------------
read_ckm <- function(t, snps = NULL, pmax = NULL) {
  d <- fread(file.path(DIR$munged, paste0(t, ".tsv.gz")), select = c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "EAF", "CHR", "POS"))
  if (!is.null(pmax)) d <- d[P < pmax & startsWith(SNP, "rs")]
  if (!is.null(snps)) d <- d[SNP %chin% snps]
  unique(d[, .(SNP, ea = toupper(A1), oa = toupper(A2), beta = BETA, se = SE, p = P, n = N, eaf = EAF,
               chr = as.integer(CHR), pos = as.integer(POS))], by = "SNP")
}
read_mb <- function(g, snps = NULL, pmax = NULL) {
  d <- fread(file.path(DIR$micro, paste0(g, ".Build37.f.tsv.gz")))
  if (!"n" %in% names(d)) d[, n := 7738]
  if (!is.null(pmax)) d <- d[p_value < pmax & startsWith(variant_id, "rs")]
  if (!is.null(snps)) d <- d[variant_id %chin% snps]
  d <- d[is.finite(beta) & is.finite(standard_error) & standard_error > 0 & standard_error < 1 &
         (is.na(effect_allele_frequency) | (effect_allele_frequency >= 0.01 & effect_allele_frequency <= 0.99))]
  unique(d[, .(SNP = variant_id, ea = toupper(effect_allele), oa = toupper(other_allele), beta, se = standard_error,
               p = p_value, n = as.numeric(n), eaf = effect_allele_frequency, chr = as.integer(chromosome),
               pos = as.integer(base_pair_location))], by = "SNP")
}

# ---- instruments --------------------------------------------------------------------------
ifile <- file.path(OUT, "instruments.rds")
if (!file.exists(ifile)) {
  EXP <- list()
  for (t in CORE10) { d <- read_ckm(t, pmax = 5e-8); EXP[[t]] <- d[SNP %chin% clump_plink(d, "SNP", "p", p1 = 5e-8, tag = t)]; msg("clumped", t, nrow(EXP[[t]])) }
  for (g in man$gcst) { d <- read_mb(g, pmax = 1e-5); EXP[[g]] <- d[SNP %chin% clump_plink(d, "SNP", "p", p1 = 1e-5, tag = g)]; msg("clumped", g, nrow(EXP[[g]])) }
  EXP <- lapply(EXP, function(d) d[(beta / se)^2 > 10])
  pos <- bim_lookup(unique(unlist(lapply(EXP, `[[`, "SNP"))))      # fill missing positions (e.g. BMI) from the bim
  EXP <- lapply(EXP, function(d) {
    m <- match(d$SNP, pos$SNP); miss <- is.na(d$chr) | is.na(d$pos)
    d$chr[miss] <- pos$chr[m[miss]]; d$pos[miss] <- pos$pos[m[miss]]; d
  })
  saveRDS(EXP, ifile)
}
EXP <- readRDS(ifile)
need <- unique(unlist(lapply(EXP, `[[`, "SNP")))
lfile <- file.path(OUT, "outcome_lookup.rds")
if (!file.exists(lfile)) {
  OUTC <- c(lapply(setNames(CORE10, CORE10), read_ckm, snps = need), lapply(setNames(man$gcst, man$gcst), read_mb, snps = need))
  saveRDS(OUTC, lfile)
}
OUTC <- readRDS(lfile)

# ---- (1) gut taxa <-> CKM ------------------------------------------------------------------
rows <- list()
for (i in seq_len(nrow(man))) for (t in CORE10) {
  m <- man[i]
  for (dirn in c("taxon->CKM", "CKM->taxon")) {
    h <- if (dirn == "taxon->CKM") harmonise(EXP[[m$gcst]], OUTC[[t]]) else harmonise(EXP[[t]], OUTC[[m$gcst]])
    if (is.null(h)) next
    rows[[length(rows) + 1]] <- cbind(data.table(direction = dirn, unit = m$unit, taxon = m$taxon, resource = m$resource,
                                                 gcst = m$gcst, trait = t), mr_fit(h))
  }
}
G <- rbindlist(rows, fill = TRUE)
G[, stage := fifelse(resource == "MiBioGen", "discovery", "replication")]
G[, fdr := bh(p), by = .(direction, stage)]
G[, direction_consistent := direction_consistent(G)]
G[, robust := fdr < 0.05 & nsnp >= 3 & direction_consistent & fifelse(is.na(egger_int_p), TRUE, egger_int_p > 0.05) & steiger_correct]
rep <- G[stage == "replication", .(direction, unit, trait, rep_b = b, rep_p = p)]
G <- merge(G, rep, by = c("direction", "unit", "trait"), all.x = TRUE)
G[stage == "replication", `:=`(rep_b = NA, rep_p = NA)]
G[, replicated := stage == "discovery" & !is.na(rep_p) & rep_p < 0.05 & sign(rep_b) == sign(b)]
fwrite(G, file.path(OUT, "microbiome_ckm_mr.tsv"), sep = "\t")
print(G[, .(tests = .N, nominal = sum(p < 0.05), fdr05 = sum(fdr < 0.05), robust = sum(robust)), by = .(direction, stage)])

# ---- (2) LAVA validation: kidney x cardiometabolic -------------------------------------------
L <- fread(file.path(DIR$lava, "LAVA_kidney_cardiometabolic_FDR.tsv"))
L[, `:=`(phen1 = CKM_NAME(phen1), phen2 = CKM_NAME(phen2))]
LD <- fread(file.path(DIR$ldsc, "rg_all15.csv"))
rg_of <- function(a, b) LD[(p1 == a & p2 == b) | (p1 == b & p2 == a)][1]
V <- list(); S <- list()
for (k_ in KIDNEY) for (c_ in CARDIOMET) {
  loci <- L[(phen1 == k_ & phen2 == c_) | (phen1 == c_ & phen2 == k_)]
  r <- rg_of(k_, c_)
  for (pr in list(c(k_, c_), c(c_, k_))) {
    h <- harmonise(EXP[[pr[1]]], OUTC[[pr[2]]]); if (is.null(h)) next
    h[, `:=`(stratum = "outside", locus = NA_integer_, rho = NA_real_)]
    for (j in seq_len(nrow(loci))) {
      l <- loci[j]; w <- !is.na(h$chr) & h$chr == l$chr & h$pos >= l$start & h$pos <= l$stop
      h[w, `:=`(stratum = if (l$rho > 0) "pos-rg locus" else "neg-rg locus", locus = l$locus, rho = l$rho)]
    }
    row <- cbind(data.table(exposure = pr[1], outcome = pr[2], ldsc_rg = r$rg, ldsc_fdr = r$fdr,
                            lava_pos = sum(loci$rho > 0), lava_neg = sum(loci$rho < 0)), mr_fit(h))
    hl <- h[stratum != "outside"]
    if (nrow(hl)) {
      agree <- sum(sign(hl$by / hl$bx) == sign(hl$rho))
      row[, `:=`(snps_in_lava_loci = nrow(hl), snp_sign_agree = agree,
                 snp_sign_binom_p = binom.test(agree, nrow(hl), 0.5, alternative = "greater")$p.value)]
    }
    V[[length(V) + 1]] <- row
    for (st in unique(h$stratum)) {
      f <- mr_fit(h[stratum == st], full = FALSE)
      S[[length(S) + 1]] <- data.table(exposure = pr[1], outcome = pr[2], stratum = st, nsnp = f$nsnp, b = f$b, se = f$se,
                                       p = f$p, Q_p = if ("Q_p" %in% names(f)) f$Q_p else NA_real_)
    }
  }
}
V <- rbindlist(V, fill = TRUE); V[, direction_consistent := direction_consistent(V)][, fdr := bh(p)]
S <- rbindlist(S)
fwrite(V, file.path(OUT, "lava_validation_mr_genomewide.tsv"), sep = "\t")
fwrite(S, file.path(OUT, "lava_validation_mr_stratified.tsv"), sep = "\t")

W <- dcast(S, exposure + outcome ~ stratum, value.var = c("b", "se", "nsnp"))
setnames(W, gsub("[- ]", "_", names(W)))
Z <- W[!is.na(b_pos_rg_locus) & !is.na(b_neg_rg_locus)]
Z[, z_diff := (b_pos_rg_locus - b_neg_rg_locus) / sqrt(se_pos_rg_locus^2 + se_neg_rg_locus^2)][, p_diff := 2 * pnorm(-abs(z_diff))]
fwrite(Z, file.path(OUT, "lava_validation_strata_contrast.tsv"), sep = "\t")
msg("genome-wide MR FDR<0.05:", sum(V$fdr < 0.05), "/", nrow(V), "| sign = LDSC rg:", sum(sign(V$b) == sign(V$ldsc_rg)),
    "| strata pos>0 & neg<0:", sum(Z$b_pos_rg_locus > 0 & Z$b_neg_rg_locus < 0), "/", nrow(Z),
    "| SNP sign agreement:", sum(V$snp_sign_agree, na.rm = TRUE), "/", sum(V$snps_in_lava_loci, na.rm = TRUE))
