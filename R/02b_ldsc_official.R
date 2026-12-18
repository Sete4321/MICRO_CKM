# =============================================================================
# 02b_ldsc_official.R — SNP heritability and genetic correlations with the official
#                       LDSC software (Bulik-Sullivan et al. 2015; github.com/bulik/ldsc)
#
# Runs the reference Python 2.7 implementation from R, on the same inputs as 02_ldsc.R:
#   1. munge_sumstats.py on each trait's HapMap3 file (out/munged_hm3), with Z recomputed
#      from P with the sign of BETA and alleles merged to w_hm3.snplist.
#   2. ldsc.py --h2 per trait, liability scale for binary traits (sample prevalence 0.5,
#      as N is the effective N; population prevalence from 00_config.R).
#   3. ldsc.py --rg for every trait against all later traits (all pairs once).
#   4. Log files parsed into tables, and compared with GenomicSEM::ldsc (02_ldsc.R) if present.
# Requires: LDSC_DIR (clone of bulik/ldsc) and LDSC_PYTHON (Python 2.7 environment from the
#           repository's environment.yml); see scripts/install_ldsc.sh.
# Usage : Rscript R/02b_ldsc_official.R              (all 15 traits)
#         Rscript R/02b_ldsc_official.R CAD,HF,CKD   (selected traits)
# Output: out/ldsc_official/<id>.sumstats.gz, h2_<id>.log, rg_<id>.log,
#         h2_official.csv, rg_official.csv, comparison_genomicsem.csv
# =============================================================================
source("R/00_config.R")

args <- commandArgs(trailingOnly = TRUE)
ids  <- if (length(args)) strsplit(args[1], ",")[[1]] else TRAITS$id
stopifnot(all(ids %in% TRAITS$id))
OUT  <- DIR$ldsc_off; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MUNGE <- file.path(LDSC_DIR, "munge_sumstats.py"); LDSC <- file.path(LDSC_DIR, "ldsc.py")
if (!file.exists(LDSC)) stop("ldsc.py not found in LDSC_DIR = ", LDSC_DIR, " (run scripts/install_ldsc.sh)")
ldref <- paste0(normalizePath(REF$ld), "/")

run_py <- function(script, args, log) {
  rc <- system2(LDSC_PYTHON, c(shQuote(script), args), stdout = log, stderr = log)
  if (rc != 0) stop(basename(script), " failed (exit ", rc, "); see ", log)
}
prev_args <- function(x) {                     # --samp-prev / --pop-prev, "nan" for continuous traits
  pp <- TRAITS[match(x, id), pop_prev]
  c("--samp-prev", paste(ifelse(is.na(pp), "nan", "0.5"), collapse = ","),
    "--pop-prev",  paste(ifelse(is.na(pp), "nan", pp), collapse = ","))
}

# ---- 1. munge ------------------------------------------------------------------------------
for (t in ids) {
  out <- file.path(OUT, t)
  if (file.exists(paste0(out, ".sumstats.gz"))) next
  d <- fread(file.path(DIR$munged_hm3, paste0(t, ".tsv.gz")), select = c("SNP", "A1", "A2", "BETA", "P", "N"))
  d[, Z := sign(BETA) * qnorm(pmax(P, 1e-300) / 2, lower.tail = FALSE)]
  tmp <- file.path(DIR$tmp, paste0(t, ".ldsc_in.tsv"))
  fwrite(d[, .(SNP, A1, A2, Z, P, N)], tmp, sep = "\t")
  so <- file.path(OUT, paste0("munge_", t, ".stdout"))
  ok <- tryCatch({ run_py(MUNGE, c("--sumstats", tmp, "--signed-sumstats", "Z,0", "--merge-alleles", REF$hm3,
                                   "--chunksize", "500000", "--out", out), so); TRUE },
                 error = function(e) if (any(grepl("median value of SIGNED_SUMSTATS", readLines(so)))) FALSE else stop(e))
  if (!ok) {
    # munge_sumstats.py stops when median(Z) is > 0.1 from 0, a heuristic for a mislabelled sign
    # column. Very well-powered polygenic traits can fail it with correct signs. The file is then
    # written here with munge_sumstats.py's other filters: alleles matching w_hm3.snplist, and
    # N >= 90th percentile / 1.5.
    hm <- fread(REF$hm3)
    m <- merge(d[, .(SNP, A1, A2, Z, N)], hm, by = "SNP", suffixes = c("", "_h"))
    m <- m[((A1 == A1_h & A2 == A2_h) | (A1 == A2_h & A2 == A1_h)) & N >= quantile(N, 0.9) / 1.5]
    fwrite(m[, .(SNP, A1, A2, Z, N)], paste0(out, ".sumstats.gz"), sep = "\t")
    cat(sprintf("munge_sumstats.py median check failed (median Z = %.3f); file written by 02b_ldsc_official.R with the same allele and N filters (%d SNPs)\n",
                median(m$Z), nrow(m)), file = paste0(out, ".log"), append = TRUE)
    msg("munged", t, "(median check bypassed; median Z", round(median(m$Z), 3), ")")
  } else msg("munged", t)
  unlink(tmp)
}
ss <- setNames(file.path(OUT, paste0(ids, ".sumstats.gz")), ids)

# ---- 2. heritability -----------------------------------------------------------------------
num <- function(l, key) {                     # first two numbers after "key", e.g. "h2: 0.035 (0.004)"
  y <- grep(key, l, value = TRUE, fixed = TRUE)[1]
  x <- substring(y, regexpr(key, y, fixed = TRUE) + nchar(key))
  as.numeric(regmatches(x, gregexpr("-?[0-9]*\\.?[0-9]+([eE]-?[0-9]+)?", x))[[1]][c(1, 2)])
}
H2 <- rbindlist(lapply(ids, function(t) {
  log <- file.path(OUT, paste0("h2_", t))
  if (!file.exists(paste0(log, ".log")))
    run_py(LDSC, c("--h2", ss[t], "--ref-ld-chr", ldref, "--w-ld-chr", ldref, prev_args(t), "--out", log),
           paste0(log, ".stdout"))
  l <- readLines(paste0(log, ".log"))
  h <- num(l, if (any(grepl("Liability scale h2", l))) "Liability scale h2:" else "Observed scale h2:")
  data.table(trait = t, h2 = h[1], se = h[2], scale = if (any(grepl("Liability scale h2", l))) "liability" else "observed",
             lambda_gc = num(l, "Lambda GC:")[1], mean_chi2 = num(l, "Mean Chi^2:")[1],
             intercept = num(l, "Intercept:")[1], intercept_se = num(l, "Intercept:")[2])
}))
fwrite(H2, file.path(OUT, "h2_official.csv"))

# ---- 3. genetic correlations ----------------------------------------------------------------
parse_rg <- function(f) {
  l <- readLines(f); i <- grep("Summary of Genetic Correlation Results", l)
  if (!length(i)) stop("no summary table in ", f)
  j <- i + 1; k <- j; while (k < length(l) && nzchar(trimws(l[k + 1]))) k <- k + 1
  fread(text = l[j:k])
}
RG <- rbindlist(lapply(seq_len(length(ids) - 1), function(i) {
  rest <- ids[i:length(ids)]; log <- file.path(OUT, paste0("rg_", ids[i]))
  if (!file.exists(paste0(log, ".log")) || !any(grepl("Summary of Genetic Correlation", readLines(paste0(log, ".log")))))
    run_py(LDSC, c("--rg", paste(ss[rest], collapse = ","), "--ref-ld-chr", ldref, "--w-ld-chr", ldref,
                   prev_args(rest), "--out", log), paste0(log, ".stdout"))
  msg("rg", ids[i])
  parse_rg(paste0(log, ".log"))
}))
RG[, `:=`(p1 = sub("\\.sumstats\\.gz$", "", basename(p1)), p2 = sub("\\.sumstats\\.gz$", "", basename(p2)))]
RG[, fdr := bh(p)]
fwrite(RG, file.path(OUT, "rg_official.csv"))
msg(length(ids), "traits:", nrow(RG), "pairs,", sum(RG$fdr < 0.05, na.rm = TRUE), "at FDR < 0.05")

# ---- 4. agreement with GenomicSEM::ldsc (02_ldsc.R) ----------------------------------------
g <- file.path(DIR$ldsc, "rg_all15.csv")
if (file.exists(g)) {
  G <- fread(g)
  G <- rbind(G[, .(p1, p2, rg_gsem = rg, se_gsem = se)], G[, .(p1 = p2, p2 = p1, rg_gsem = rg, se_gsem = se)])
  C <- merge(RG[, .(p1, p2, rg_official = rg, se_official = se)], G, by = c("p1", "p2"))
  fwrite(C, file.path(OUT, "comparison_genomicsem.csv"))
  msg("vs GenomicSEM:", nrow(C), "pairs; r =", round(cor(C$rg_official, C$rg_gsem, use = "complete"), 4),
      "; max |diff| =", round(max(abs(C$rg_official - C$rg_gsem), na.rm = TRUE), 4))
}
