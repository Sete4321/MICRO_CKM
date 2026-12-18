# =============================================================================
# 00_config.R — paths, trait definitions and shared settings for the CKM pipeline
# Source this file at the top of every script:  source("R/00_config.R")
#
# Set these before running, e.g. in ~/.Renviron:
#   CKM_BASE=/path/to/ckm_data   # data and output folder (layout below)
#   PLINK=/path/to/plink         # PLINK 1.9 binary (LD clumping, LD matrices)
#   LDSC_DIR=/path/to/ldsc       # official ldsc (bulik/ldsc); default: external/ldsc
#   LDSC_PYTHON=/path/to/python2 # Python 2.7 of the ldsc conda environment
# Expected layout under CKM_BASE (created by the download step):
#   raw/                 GWAS Catalog downloads, one folder per accession
#   ref/w_hm3.snplist    HapMap3 SNP list (SNP A1 A2)
#   ref/eur_w_ld_chr/    1000G EUR LD scores (LDSC / GenomicSEM)
#   ref/g1000_eur.*      1000G EUR PLINK files (n = 503, GRCh37; LAVA / MAGMA reference)
#   ref/g1000_eur_hm3.*  the same restricted to HapMap3 SNPs (LAVA)
#   ref/LAVA_s2500_m25_f1_w200.GRCh37.locfile
#   microbiome/          MiBioGen top-hit csv, MiBioGen / DMP / HUNT GWAS Catalog files
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
})
options(datatable.fread.datatable = TRUE, scipen = 6)

BASE  <- Sys.getenv("CKM_BASE", unset = normalizePath("~/ckm", mustWork = FALSE))
PLINK <- Sys.getenv("PLINK", unset = "plink")
LDSC_DIR    <- Sys.getenv("LDSC_DIR", unset = normalizePath("external/ldsc", mustWork = FALSE))
LDSC_PYTHON <- Sys.getenv("LDSC_PYTHON", unset = "python2")

DIR <- list(
  raw        = file.path(BASE, "raw"),
  ref        = file.path(BASE, "ref"),
  micro      = file.path(BASE, "microbiome"),
  munged     = file.path(BASE, "out/munged_full"),   # all SNPs, QC'd
  munged_hm3 = file.path(BASE, "out/munged_hm3"),    # HapMap3 only (LDSC, GenomicSEM, LAVA)
  ldsc       = file.path(BASE, "out/ldsc"),
  ldsc_off   = file.path(BASE, "out/ldsc_official"),
  gsem       = file.path(BASE, "out/gsem"),
  lava       = file.path(BASE, "out/lava"),
  coloc      = file.path(BASE, "out/coloc"),
  gtex       = file.path(BASE, "out/gtex"),
  mr         = file.path(BASE, "out/mr"),
  fig        = file.path(BASE, "out/figures"),
  tmp        = file.path(BASE, "tmp")
)
invisible(lapply(DIR, dir.create, recursive = TRUE, showWarnings = FALSE))

REF <- list(
  hm3        = file.path(DIR$ref, "w_hm3.snplist"),
  ld         = file.path(DIR$ref, "eur_w_ld_chr/"),
  g1000      = file.path(DIR$ref, "g1000_eur"),
  g1000_hm3  = file.path(DIR$ref, "g1000_eur_hm3"),
  lava_loci  = file.path(DIR$ref, "LAVA_s2500_m25_f1_w200.GRCh37.locfile")
)

# ---- traits -----------------------------------------------------------------
# 15 traits for genome-wide genetic correlation; pop_prev = population
# prevalence for liability-scale conversion (NA = continuous trait).
TRAITS <- data.table(
  id       = c("CAD","HF","NIHF","AF","IS","HTN","HTN_MVP","SBP","T2D_UKB","BMI","WHR",
               "CKD","eGFRcrea","UACR","BUN"),
  pop_prev = c(0.06, 0.02, 0.01, 0.03, 0.03, 0.30, 0.30, NA, 0.10, NA, NA,
               0.10, NA, NA, NA)
)
CORE10    <- c("CAD","HF","AF","IS","HTN","T2D_UKB","BMI","CKD","BUN","UACR")  # LAVA, coloc, MR
KIDNEY    <- c("CKD","BUN","UACR")
CARDIOMET <- c("CAD","HF","AF","IS","HTN","T2D_UKB","BMI")
BINARY    <- c("CAD","HF","NIHF","AF","IS","HTN","HTN_MVP","T2D_UKB","CKD")
LAVA_NAME <- function(x) sub("^T2D_UKB$", "T2D", x)     # LAVA input uses "T2D"
CKM_NAME  <- function(x) sub("^T2D$", "T2D_UKB", x)

# Host loci with direct dietary / cardiometabolic effects (GRCh37), used in the
# microbiome MR pleiotropy checks.
PLEIO_LOCI <- list(LCT  = c(chr = 2,  start = 135.5e6, end = 137.5e6),
                   ABO  = c(chr = 9,  start = 135.9e6, end = 136.4e6),
                   FUT2 = c(chr = 19, start = 49.0e6,  end = 49.4e6))

# ---- helpers ------------------------------------------------------------------
bh <- function(p) p.adjust(p, method = "BH")
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
set.seed(2026)
