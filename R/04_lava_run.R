# =============================================================================
# 04_lava_run.R — local genetic correlations with LAVA v0.1.5
#   Reference : 1000 Genomes EUR (g1000_eur, GRCh37), restricted to HapMap3 SNPs
#   Loci      : LAVA default partition s2500_m25_f1_w200 (2,495 loci, GRCh37)
#   Overlap   : LDSC cross-trait intercepts (02_ldsc.R), standardised to a correlation matrix
#   Bivariate : only where both traits have univariate P < 1e-4 (LAVA's recommended filter)
# Runs per chromosome so it can be split across PBS jobs:
#   Rscript R/04_lava_run.R 1-22     or     Rscript R/04_lava_run.R 1,3,5
# Output: out/lava/univ_chrNN.tsv, out/lava/bivar_chrNN.tsv
# =============================================================================
source("R/00_config.R")
suppressPackageStartupMessages(library(LAVA))

IN <- file.path(DIR$lava, "input"); dir.create(IN, showWarnings = FALSE)
phenos <- LAVA_NAME(CORE10)

# ---- inputs (written once) ------------------------------------------------------
info_file <- file.path(IN, "input.info.txt"); ovl_file <- file.path(IN, "sample_overlap.txt")
if (!file.exists(info_file)) {
  rows <- list()
  for (t in CORE10) {
    d <- na.omit(fread(file.path(DIR$munged_hm3, paste0(t, ".tsv.gz")), select = c("SNP", "A1", "A2", "Z", "P", "N")))
    zp <- sign(d$Z) * qnorm(d$P / 2, lower.tail = FALSE)          # Z from P with the effect's sign
    d[, Z := ifelse(is.finite(zp) & P > 1e-300, zp, Z)]
    f <- file.path(IN, paste0(LAVA_NAME(t), ".sumstats.txt"))
    fwrite(d[, .(SNP, A1, A2, Z, N)], f, sep = "\t")
    medN <- median(d$N)                                           # binary traits: N is effective N, so cases = controls = N/2
    rows[[t]] <- data.table(phenotype = LAVA_NAME(t),
                            cases    = if (t %in% BINARY) round(medN / 2) else NA,
                            controls = if (t %in% BINARY) round(medN / 2) else NA, filename = f)
  }
  fwrite(rbindlist(rows), info_file, sep = "\t", na = "NA")
  I <- as.matrix(fread(file.path(DIR$ldsc, "core10_all_intercepts.csv"))[, -1]); dimnames(I) <- list(phenos, phenos)
  C <- round(cov2cor(I), 5)
  write.table(C, ovl_file, sep = " ", quote = FALSE)
}

# ---- run ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
chrs <- if (!length(args)) 1:22 else if (grepl("-", args[1])) { r <- as.integer(strsplit(args[1], "-")[[1]]); r[1]:r[2] } else
  as.integer(strsplit(args[1], ",")[[1]])
UNI_P <- 1e-4

input <- process.input(input.info.file = info_file, sample.overlap.file = ovl_file,
                       ref.prefix = REF$g1000_hm3, phenos = phenos)
loci <- read.loci(REF$lava_loci)
loci <- loci[loci$CHR %in% chrs, ]
for (ch in unique(loci$CHR)) {
  fu <- file.path(DIR$lava, sprintf("univ_chr%02d.tsv", ch)); fb <- file.path(DIR$lava, sprintf("bivar_chr%02d.tsv", ch))
  if (file.exists(fb)) next
  U <- list(); B <- list()
  for (i in which(loci$CHR == ch)) {
    locus <- tryCatch(process.locus(loci[i, ], input), error = function(e) NULL)
    if (is.null(locus)) next
    info <- data.frame(locus = locus$id, chr = locus$chr, start = locus$start, stop = locus$stop,
                       n.snps = locus$n.snps, n.pcs = locus$K)
    u <- tryCatch(run.univ(locus), error = function(e) NULL)
    if (is.null(u)) next
    U[[length(U) + 1]] <- cbind(info, u)
    sig <- u$phen[u$p < UNI_P]
    if (length(sig) >= 2) {
      b <- tryCatch(run.bivar(locus, phenos = sig), error = function(e) NULL)
      if (!is.null(b)) B[[length(B) + 1]] <- cbind(info, b)
    }
  }
  fwrite(rbindlist(U, fill = TRUE), fu, sep = "\t"); fwrite(rbindlist(B, fill = TRUE), fb, sep = "\t")
  msg("chr", ch, ":", length(U), "loci,", length(B), "with bivariate tests")
}
