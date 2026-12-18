# =============================================================================
# 08_mr_mibiogen_tophits.R — MR of MiBioGen gut taxa on the 10 core CKM traits (top-hit file)
#   Exposure : MiBioGen top-hit file (P < 1e-5; Kurilshikov et al. 2021)
#   Instruments: rsID, F > 10, palindromic SNPs removed (no allele frequencies in the file),
#                clumped r2 < 0.001 within 10 Mb (1000G EUR, PLINK)
#   Outcomes : 10 CKM traits (out/munged_full)
#   Methods  : IVW (multiplicative random effects; Wald ratio for 1 SNP); for >= 3 SNPs MR-Egger,
#              Cochran Q, Steiger; weighted median and weighted mode where IVW P < 0.05
#   Suggestive: IVW and weighted-median P < 0.05, all four methods agree in direction,
#              Egger intercept P > 0.05, Steiger supports microbe -> trait
# Output: out/mr/mibiogen_tophits/instruments_clumped.tsv, mr_results_all.tsv, mr_suggestive.tsv
# =============================================================================
source("R/00_config.R"); source("R/mr_functions.R")
OUT <- file.path(DIR$mr, "mibiogen_tophits"); dir.create(OUT, showWarnings = FALSE)

ex <- fread(file.path(DIR$micro, "mibiogen_tophits.csv"))           # columns: bac, rsID, eff.allele, re.allele, beta, SE, P, N
ex <- ex[rsID != "." & P < 1e-5]
ex[, `:=`(F = (beta / SE)^2, ea = toupper(eff.allele), oa = toupper(re.allele))]
ex <- ex[F > 10 & !PALINDROMIC(ea, oa)]

ifile <- file.path(OUT, "instruments_clumped.tsv")
if (!file.exists(ifile)) {
  inst <- rbindlist(lapply(split(ex, by = "bac"), function(d) d[rsID %in% clump_plink(d, "rsID", "P", p1 = 1e-5, tag = "mbg")]))
  fwrite(inst, ifile, sep = "\t")
}
inst <- fread(ifile)
msg("taxa with instruments:", uniqueN(inst$bac), "| instruments:", nrow(inst))

oc <- lapply(setNames(CORE10, CORE10), function(t)
  unique(read_snps(file.path(DIR$munged, paste0(t, ".tsv.gz")), unique(inst$rsID),
                   select = c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "EAF")), by = "SNP")[
    , .(SNP, ea = A1, oa = A2, beta = BETA, se = SE, n = N, eaf = EAF)])

E <- inst[, .(bac, SNP = rsID, ea, oa, beta, se = SE, n = N, eaf = NA_real_)]
rows <- list(); harm <- list()
for (b in unique(E$bac)) for (t in CORE10) {
  h <- harmonise(E[bac == b], oc[[t]]); if (is.null(h)) next
  harm[[paste(b, t)]] <- cbind(bac = b, trait = t, h)
  rows[[paste(b, t)]] <- cbind(bac = b, trait = t, mr_fit(h))
}
R <- rbindlist(rows, fill = TRUE)
R[, fdr := bh(p)][, direction_consistent := direction_consistent(R)]
R[, robust := fdr < 0.05 & nsnp >= 3 & direction_consistent & fifelse(is.na(egger_int_p), TRUE, egger_int_p > 0.05) & steiger_correct]
R[, suggestive := p < 0.05 & !is.na(wmed_p) & wmed_p < 0.05 & direction_consistent & egger_int_p > 0.05 & steiger_correct]
fwrite(R, file.path(OUT, "mr_results_all.tsv"), sep = "\t")
fwrite(rbindlist(harm), file.path(OUT, "mr_harmonised.tsv.gz"), sep = "\t")
fwrite(R[suggestive == TRUE][order(p)], file.path(OUT, "mr_suggestive.tsv"), sep = "\t")
msg("tests:", nrow(R), "| P<0.05:", sum(R$p < 0.05), "| FDR<0.05:", sum(R$fdr < 0.05), "| suggestive:", sum(R$suggestive, na.rm = TRUE))
