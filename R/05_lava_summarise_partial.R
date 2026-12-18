# =============================================================================
# 05_lava_summarise_partial.R — combine LAVA output, multiple testing, partial correlations
#   1. Combine per-chromosome results; Bonferroni and BH-FDR over all bivariate tests.
#   2. Kidney x cardiometabolic subset at FDR < 0.05, with protein-coding genes per locus;
#      per-pair counts of positive / negative local correlations.
#   3. Partial local correlations for Bonferroni-significant kidney x cardiometabolic pairs,
#      conditioned on HTN, T2D and BMI (those with univariate P < 1e-4 at the locus,
#      excluding the pair's own cardiometabolic trait).
# Input : out/lava/univ_chr*.tsv, bivar_chr*.tsv; ref/genes_pc_grch38.tsv (gene, chr, start, end;
#         optional, for gene names)
# Output: out/lava/LAVA_univariate_all.tsv, LAVA_bivariate_all.tsv, LAVA_pair_summary.tsv,
#         LAVA_kidney_cardiometabolic_FDR.tsv, LAVA_partial_kidney_cardiometabolic.tsv
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages(library(LAVA))

U <- rbindlist(lapply(sort(list.files(DIR$lava, "^univ_chr.*\\.tsv$", full.names = TRUE)), fread), fill = TRUE)
B <- rbindlist(lapply(sort(list.files(DIR$lava, "^bivar_chr.*\\.tsv$", full.names = TRUE)), fread), fill = TRUE)
B <- B[!is.na(p)]
B[, p_bonf := pmin(p * .N, 1)][, q_fdr := bh(p)][, pair := paste(phen1, phen2, sep = "~")]
fwrite(U, file.path(DIR$lava, "LAVA_univariate_all.tsv"), sep = "\t")
fwrite(B, file.path(DIR$lava, "LAVA_bivariate_all.tsv"), sep = "\t")

PS <- B[, .(tests = .N, fdr = sum(q_fdr < 0.05), bonf = sum(p_bonf < 0.05),
            fdr_pos = sum(q_fdr < 0.05 & rho > 0), fdr_neg = sum(q_fdr < 0.05 & rho < 0)), by = pair][order(-fdr)]
fwrite(PS, file.path(DIR$lava, "LAVA_pair_summary.tsv"), sep = "\t")

kid <- LAVA_NAME(KIDNEY); cm <- LAVA_NAME(CARDIOMET)
K <- B[q_fdr < 0.05 & ((phen1 %in% kid & phen2 %in% cm) | (phen2 %in% kid & phen1 %in% cm))]
gfile <- file.path(DIR$ref, "genes_pc_grch38.tsv")        # optional gene annotation
if (file.exists(gfile)) {
  # loci are GRCh37; genes listed by overlap after lifting locus bounds is approximate
  G <- fread(gfile)
  K[, genes_GRCh38 := mapply(function(ch, s, e) paste(G[chr == ch & end >= s & start <= e, gene], collapse = ","), chr, start, stop)]
  K[, n_genes := lengths(strsplit(genes_GRCh38, ","))]
}
fwrite(K, file.path(DIR$lava, "LAVA_kidney_cardiometabolic_FDR.tsv"), sep = "\t")
msg(nrow(K), "kidney x cardiometabolic local rg at FDR < 0.05 across", uniqueN(K$locus), "loci;",
    round(100 * mean(K$rho < 0), 1), "% negative")

# ---- partial correlations ----------------------------------------------------------------
conds <- c("HTN", "T2D", "BMI")
S <- B[p_bonf < 0.05 & ((phen1 %in% kid & phen2 %in% cm) | (phen2 %in% kid & phen1 %in% cm))]
IN <- file.path(DIR$lava, "input")
input <- process.input(file.path(IN, "input.info.txt"), file.path(IN, "sample_overlap.txt"), REF$g1000_hm3,
                       phenos = LAVA_NAME(CORE10))
loci <- read.loci(REF$lava_loci)
out <- vector("list", nrow(S))
for (i in seq_len(nrow(S))) {
  s <- S[i]; Kt <- intersect(c(s$phen1, s$phen2), kid); Ct <- intersect(c(s$phen1, s$phen2), cm)
  z <- setdiff(intersect(conds, U[locus == s$locus & p < 1e-4, phen]), Ct)
  row <- data.table(locus = s$locus, chr = s$chr, start = s$start, stop = s$stop, kidney = Kt, cardiomet = Ct,
                    rho_marginal = s$rho, p_marginal = s$p, conditioned_on = paste(z, collapse = ","))
  if (length(z)) {
    locus <- tryCatch(process.locus(loci[loci$LOC == s$locus, ], input), error = function(e) NULL)
    pc <- if (!is.null(locus)) tryCatch(run.pcor(locus, target = c(Kt, Ct), phenos = z), error = function(e) NULL) else NULL
    if (!is.null(pc)) row[, `:=`(r2_kidney_z = pc$r2.phen1_z, r2_cm_z = pc$r2.phen2_z, pcor = pc$pcor,
                                 pcor_lower = pc$ci.lower, pcor_upper = pc$ci.upper, p_partial = pc$p)]
  }
  out[[i]] <- row
}
P <- rbindlist(out, fill = TRUE)
n_est <- sum(!is.na(P$p_partial))                 # Bonferroni over the estimable partial correlations
P[, persists := fifelse(conditioned_on == "", "no conditioning trait",
                fifelse(is.na(p_partial), "not estimable",
                fifelse(p_partial < 0.05 / n_est, "yes (Bonferroni)",
                fifelse(p_partial < 0.05, "nominal", "no"))))]
if ("genes_GRCh38" %in% names(K)) P <- merge(P, unique(K[, .(locus, genes_GRCh38)]), by = "locus", all.x = TRUE)
fwrite(P, file.path(DIR$lava, "LAVA_partial_kidney_cardiometabolic.tsv"), sep = "\t")
print(P[, .N, by = persists])
