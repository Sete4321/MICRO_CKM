# =============================================================================
# 01_munge.R — standardise the CKM GWAS summary statistics
#
# Input : config/harmonisation_config.csv (one row per GWAS: file, column names,
#         effect type, N / cases / controls, build)
# Output: out/munged_full/<id>.tsv.gz   all SNPs passing QC
#         out/munged_hm3/<id>.tsv.gz    HapMap3 SNPs only (LDSC, GenomicSEM, LAVA)
#         columns SNP A1 A2 BETA SE Z P N EAF CHR POS BUILD
#           A1 = effect allele; BETA on the log-OR scale for binary traits;
#           N  = effective N 4/(1/Ncase + 1/Nctrl) for binary traits, total N otherwise.
# QC    : rsID SNPs; biallelic A/C/G/T; MAF >= 0.01 where EAF given; INFO >= 0.9 where
#         an INFO column exists; finite BETA, SE > 0, 0 < P <= 1; MHC (chr6:25–35 Mb)
#         removed; duplicated rsIDs removed entirely. SNPs are matched by rsID later,
#         so no liftover: CHR/POS stay in the file's own build (BUILD column).
# Memory: files are read whole with data.table::fread(select = ...). The largest
#         (UK Biobank WGS, ~84 M rows) needs ~30 GB RAM: run on an HPC node.
# Usage : Rscript R/01_munge.R            (all rows of the config)
#         Rscript R/01_munge.R CAD,HF     (selected ids)
# =============================================================================
source("R/00_config.R")

cfg <- fread("config/harmonisation_config.csv", colClasses = "character")
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) cfg <- cfg[id %in% strsplit(args[1], ",")[[1]]]
hm3 <- fread(REF$hm3)$SNP
MAF_MIN <- 0.01; INFO_MIN <- 0.9
BASES <- c("A", "C", "G", "T")

neff <- function(ca, co) 4 / (1 / ca + 1 / co)
as_int <- function(x) suppressWarnings(as.integer(as.numeric(strsplit(as.character(x), " ")[[1]][1])))

munge_one <- function(row) {
  path <- file.path(DIR$raw, row$file)
  if (!file.exists(path)) { msg(row$id, ": file not found, skipped"); return(NULL) }
  binary <- grepl("^(logor|or)", tolower(row$effect_type))
  giant  <- startsWith(row$format, "author (GIANT)")
  hdr    <- names(fread(path, nrows = 0))
  has <- function(x) nzchar(x) && x %in% hdr

  cols <- unique(c(if (giant) "SNP" else row$snp, if (has(row$chr)) row$chr, if (has(row$pos)) row$pos,
                   row$effect_allele, row$other_allele, row$effect,
                   if (startsWith(row$se, "(derive")) c("ci_upper", "ci_lower") else row$se,
                   row$p, if (has(row$eaf)) row$eaf, if (has(row$n)) row$n,
                   if (has(row$ncase)) row$ncase, if (has(row$nctrl)) row$nctrl, if ("INFO" %in% hdr) "INFO"))
  x <- fread(path, select = cols, colClasses = "character", showProgress = FALSE)
  n_read <- nrow(x)
  num <- function(v) suppressWarnings(as.numeric(v))

  d <- data.table(
    SNP = if (giant) sub(":.*$", "", x$SNP) else x[[row$snp]],
    CHR = if (!giant && has(row$chr)) x[[row$chr]] else NA_character_,
    POS = if (!giant && has(row$pos)) num(x[[row$pos]]) else NA_real_,
    A1  = toupper(x[[row$effect_allele]]),
    A2  = toupper(x[[row$other_allele]]))
  eff <- num(x[[row$effect]])
  d[, BETA := if (row$effect_type == "OR") log(eff) else eff]
  d[, SE := if (startsWith(row$se, "(derive")) (log(num(x$ci_upper)) - log(num(x$ci_lower))) / 3.919928 else num(x[[row$se]])]
  d[, P := num(x[[row$p]])]
  d[, EAF := if (has(row$eaf)) num(x[[row$eaf]]) else NA_real_]
  if ("INFO" %in% hdr) d[, INFO := num(x$INFO)]

  # N / effective N
  if (binary) {
    if (has(row$ncase)) {                               # per-SNP cases
      ca <- num(x[[row$ncase]])
      co <- if (has(row$nctrl)) num(x[[row$nctrl]]) else num(x[[row$n]]) - ca
      d[, N := neff(ca, co)]
    } else if (!is.na(as_int(row$ncase)) && !is.na(as_int(row$nctrl))) {
      ne <- neff(as_int(row$ncase), as_int(row$nctrl))
      if (has(row$n)) { nn <- num(x[[row$n]]); d[, N := ne * nn / max(nn, na.rm = TRUE)] }  # scale study Neff by n/max(n)
      else d[, N := ne]
    } else d[, N := if (has(row$n)) num(x[[row$n]]) else as_int(row$n)]
  } else d[, N := if (has(row$n)) num(x[[row$n]]) else as_int(row$n)]
  rm(x); gc()

  chrn <- sub("^chr", "", d$CHR)
  maf  <- pmin(d$EAF, 1 - d$EAF)
  keep <- grepl("^rs[0-9]+$", d$SNP) & d$A1 %in% BASES & d$A2 %in% BASES & d$A1 != d$A2 &
          is.finite(d$BETA) & d$SE > 0 & d$P > 0 & d$P <= 1 &
          (is.na(maf) | maf >= MAF_MIN) &
          !(chrn %in% "6" & !is.na(d$POS) & d$POS >= 25e6 & d$POS <= 35e6)
  if ("INFO" %in% names(d)) keep <- keep & (is.na(d$INFO) | d$INFO >= INFO_MIN)
  keep[is.na(keep)] <- FALSE
  d <- d[keep]; d[, CHR := sub("^chr", "", CHR)]
  dup <- d$SNP[duplicated(d$SNP)]; d <- d[!SNP %chin% dup]          # drop every copy of a duplicated rsID
  d[, Z := BETA / SE]
  d[, BUILD := if (giant) "NA" else strsplit(row$build, " ")[[1]][1]]
  d[, POS := as.integer(POS)]
  out <- d[, .(SNP, A1, A2, BETA, SE, Z, P, N, EAF, CHR, POS, BUILD)]
  fwrite(out, file.path(DIR$munged, paste0(row$id, ".tsv.gz")), sep = "\t")
  fwrite(out[SNP %chin% hm3], file.path(DIR$munged_hm3, paste0(row$id, ".tsv.gz")), sep = "\t")

  chi2 <- out$Z^2; chiP <- qchisq(out$P, 1, lower.tail = FALSE)
  data.table(id = row$id, phenotype = row$phenotype, rows_read = n_read, snps_kept = nrow(out),
             mean_chi2 = round(mean(chi2), 3), lambda_gc = round(median(chiP) / qchisq(0.5, 1), 3),
             median_N = round(median(out$N, na.rm = TRUE)), n_gws = sum(out$P < 5e-8),
             z_vs_p_check = round(cor(chi2, chiP), 4))
}

qc <- rbindlist(lapply(split(cfg, seq_len(nrow(cfg))), function(r) { msg(r$id); munge_one(r) }))
qf <- file.path(DIR$munged, "qc_summary.tsv")
if (file.exists(qf)) qc <- rbind(fread(qf)[!id %in% qc$id], qc)
fwrite(qc, qf, sep = "\t")
print(qc)
