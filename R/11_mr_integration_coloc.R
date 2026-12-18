# =============================================================================
# 11_mr_integration_coloc.R — integrate HUNT with MiBioGen and the Dutch Microbiome Project (DMP)
# for taxa matched across resources, and colocalisation at host loci of the HUNT features.
#   Groups: B. adolescentis  - HUNT species, MiBioGen Bifidobacterium genus, DMP species
#           B. bifidum       - HUNT species, MiBioGen Bifidobacterium genus, DMP species
#           Agathobacter     - HUNT Agathobacter sp000434275, MiBioGen E. rectale group, DMP E. rectale
#   (1) Instrument replication: each study's instruments (P < 1e-5, clumped) looked up in the others
#   (2) Cross-study MR: instruments selected in study A, SNP-exposure effects from study B
#       (removes winner's curse); outcome = 10 CKM traits; with and without LCT/ABO/FUT2 instruments
#   (3) Per-study MR and DerSimonian-Laird random-effects meta-analysis across studies
#   (4) coloc.abf (p1 = p2 = 1e-4, p12 = 5e-6) within 500 kb of the HUNT lead variant at LCT, ABO,
#       FUT2, the chr7 mucin-gene region and HLA: HUNT feature vs each CKM trait and vs matched taxon
# Requires scripts 09 and 10 (instruments, CKM files) to have run.
# Output: out/mr/integration/*.tsv
# =============================================================================
source("R/00_config.R"); source("R/mr_functions.R")
suppressPackageStartupMessages(library(coloc))
OUT <- file.path(DIR$mr, "integration"); dir.create(OUT, showWarnings = FALSE)
H <- file.path(DIR$micro, "hunt")

STUDY <- c(GCST90666546 = "HUNT", GCST90666557 = "HUNT", GCST90666743 = "HUNT", GCST90016970 = "MiBioGen",
           GCST90017003 = "MiBioGen", GCST90027754 = "DMP", GCST90027755 = "DMP", GCST90027793 = "DMP")
NAME <- c(GCST90666546 = "B. adolescentis (HUNT)", GCST90666557 = "B. bifidum (HUNT)",
          GCST90666743 = "Agathobacter sp000434275 (HUNT)", GCST90016970 = "Bifidobacterium genus (MiBioGen)",
          GCST90017003 = "E. rectale group (MiBioGen)", GCST90027754 = "B. adolescentis (DMP)",
          GCST90027755 = "B. bifidum (DMP)", GCST90027793 = "E. rectale (DMP)",
          GCST90667189 = "M00168 CAM (dark) (HUNT)", GCST90667245 = "M00233 glutamate transport (HUNT)",
          GCST90667255 = "M00244 Zn/Mn transport (HUNT)", GCST90667379 = "M00443 phosphate starvation (HUNT)",
          GCST90667521 = "M00719 virulence regulation (HUNT)", GCST90667241 = "M00228 glutamine transport (HUNT)",
          GCST90666813 = "Coprobacillus cateniformis (HUNT)")
GROUPS <- list(`B. adolescentis` = c("GCST90666546", "GCST90016970", "GCST90027754"),
               `B. bifidum` = c("GCST90666557", "GCST90016970", "GCST90027755"),
               `Agathobacter / E. rectale` = c("GCST90666743", "GCST90017003", "GCST90027793"))
HUNT_N <- 12652
is_hunt <- function(g) startsWith(g, "GCST9066")

# ---- readers (whole file; filtered by rsID or region) ---------------------------------------------
bim <- fread(paste0(REF$g1000, ".bim"), header = FALSE, select = c(1, 2, 4, 5, 6), col.names = c("chr", "SNP", "pos", "a1", "a2"))
bim <- bim[startsWith(SNP, "rs")]; bim <- bim[!SNP %chin% SNP[duplicated(SNP)]]
read_any <- function(g) {
  if (is_hunt(g)) {
    d <- fread(file.path(H, paste0(g, ".tsv.gz")))
    d <- d[, .(chr = as.integer(chromosome), pos = as.integer(base_pair_location), ea = toupper(effect_allele),
               oa = toupper(other_allele), beta, se = standard_error, eaf = effect_allele_frequency, p = p_value, n = HUNT_N)]
    d <- merge(d, bim, by = c("chr", "pos"))[(ea == a1 & oa == a2) | (ea == a2 & oa == a1)][, !c("a1", "a2")]
  } else {
    d <- fread(file.path(DIR$micro, paste0(g, ".Build37.f.tsv.gz")))
    if (!"n" %in% names(d)) d[, n := 7738]
    d <- d[is.finite(beta) & standard_error > 0 & standard_error < 1,
           .(SNP = variant_id, chr = suppressWarnings(as.integer(chromosome)), pos = as.integer(base_pair_location),
             ea = toupper(effect_allele), oa = toupper(other_allele), beta, se = standard_error,
             eaf = effect_allele_frequency, p = p_value, n = as.numeric(n))]
  }
  unique(d, by = "SNP")
}
read_ckm <- function(t) unique(fread(file.path(DIR$munged, paste0(t, ".tsv.gz")),
  select = c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "EAF"))[, .(SNP, ea = A1, oa = A2, beta = BETA, se = SE, p = P, n = N, eaf = EAF)], by = "SNP")

# ---- instruments (P < 1e-5, clumped) --------------------------------------------------------------
hunt_inst <- readRDS(file.path(DIR$mr, "hunt", "instruments.rds"))
INST <- list()
for (g in names(STUDY)) {
  if (STUDY[g] == "HUNT") INST[[g]] <- hunt_inst[[paste(g, "sugg")]]
  else {
    d <- read_any(g)[p < 1e-5 & (is.na(eaf) | (eaf >= 0.01 & eaf <= 0.99))]
    INST[[g]] <- d[SNP %chin% clump_plink(d, "SNP", "p", p1 = 1e-5, tag = g)][(beta / se)^2 > 10]
  }
}
need <- unique(unlist(lapply(INST, `[[`, "SNP")))

# ---- regions for colocalisation: +/- 500 kb around the HUNT genome-wide lead -----------------------
LOCI <- list(LCT = c("GCST90666546", 2), FUT2 = c("GCST90666557", 19), ABO = c("GCST90667241", 9),
             `MUC (chr7)` = c("GCST90666813", 7), HLA = c("GCST90666743", 6))
LOCUS_FEATURES <- list(LCT = c("GCST90666546", "GCST90667189", "GCST90667245", "GCST90667255", "GCST90667379"),
                       FUT2 = c("GCST90666557", "GCST90667521"), ABO = "GCST90667241",
                       `MUC (chr7)` = "GCST90666813", HLA = "GCST90666743")
LOCUS_MATCH <- list(LCT = c("GCST90016970", "GCST90027754"), FUT2 = c("GCST90016970", "GCST90027755"),
                    HLA = c("GCST90017003", "GCST90027793"), ABO = character(0), `MUC (chr7)` = character(0))
REG <- lapply(LOCI, function(x) {
  lead <- hunt_inst[[paste(x[1], "gws")]][chr == as.integer(x[2])][which.min(p)]
  list(chr = lead$chr, start = lead$pos - 5e5, end = lead$pos + 5e5, lead = lead$SNP)
})

# ---- lookups (one pass per file) --------------------------------------------------------------------
lfile <- file.path(OUT, "lookup.rds")
if (!file.exists(lfile)) {
  LK <- list(study = list(), region = list(), ckm = list())
  in_reg <- function(d, r) d[!is.na(chr) & chr == r$chr & pos >= r$start & pos <= r$end]
  for (g in unique(c(names(STUDY), unlist(LOCUS_FEATURES)))) {
    d <- read_any(g)
    LK$study[[g]] <- d[SNP %chin% need]
    for (L in names(REG)) if (g %in% c(LOCUS_FEATURES[[L]], LOCUS_MATCH[[L]])) LK$region[[paste(g, L)]] <- in_reg(d, REG[[L]])
    msg("lookup", g)
  }
  regsnps <- unique(bim[Reduce(`|`, lapply(REG, function(r) chr == r$chr & pos >= r$start & pos <= r$end)), SNP])
  for (t in CORE10) { d <- read_ckm(t); LK$ckm[[t]] <- d[SNP %chin% c(need, regsnps)]; msg("lookup", t) }
  saveRDS(LK, lfile)
}
LK <- readRDS(lfile)

# align `other` to `ref` effect allele (palindromes resolved by EAF), keep ref columns
align <- function(ref, other) {
  h <- harmonise(ref, other); if (is.null(h)) return(NULL)
  merge(ref, h[, .(SNP, b_o = by, se_o = sy)], by = "SNP")
}

# ---- (1) instrument replication ------------------------------------------------------------------------
REP <- rbindlist(lapply(names(GROUPS), function(grp) {
  gs <- GROUPS[[grp]]
  rbindlist(lapply(gs, function(a) rbindlist(lapply(setdiff(gs, a), function(b) {
    al <- align(INST[[a]], LK$study[[b]]); if (is.null(al)) return(NULL)
    same <- sign(al$b_o) == sign(al$beta); w <- 1 / al$se_o^2
    data.table(group = grp, selected_in = NAME[a], looked_up_in = NAME[b], n_inst = nrow(INST[[a]]), n_found = nrow(al),
               same_sign = sum(same), sign_binom_p = binom.test(sum(same), nrow(al), 0.5, alternative = "greater")$p.value,
               nominal_same_sign = sum(same & 2 * pnorm(-abs(al$b_o / al$se_o)) < 0.05),
               effect_slope = sum(w * al$beta * al$b_o) / sum(w * al$beta^2),
               effect_corr = if (nrow(al) > 2) cor(al$beta, al$b_o) else NA_real_)
  }))))
}))
fwrite(REP, file.path(OUT, "instrument_replication.tsv"), sep = "\t")

# ---- (2) cross-study and per-study MR, with / without the three host loci --------------------------
run_mr <- function(exclude_pleio) {
  rbindlist(lapply(names(GROUPS), function(grp) {
    gs <- GROUPS[[grp]]
    rbindlist(lapply(gs, function(a) {
      ia <- INST[[a]]
      if (exclude_pleio) ia <- ia[in_pleio(chr, pos) == ""]
      rbindlist(lapply(gs, function(b) {
        ex <- if (a == b) ia else { al <- align(ia, LK$study[[b]]); if (is.null(al)) return(NULL); al[, `:=`(beta = b_o, se = se_o)] }
        rbindlist(lapply(CORE10, function(t) {
          h <- harmonise(ex[, .(SNP, ea, oa, beta, se, eaf, n, chr, pos)], LK$ckm[[t]])
          if (is.null(h) || nrow(h) < 2) return(NULL)
          iv <- mr_ivw(h$bx, h$by, h$sy)
          data.table(group = grp, design = if (a == b) "per-study" else "cross-study", selected_in = STUDY[a],
                     weights_from = STUDY[b], exposure = NAME[b], trait = t, nsnp = nrow(h), b = iv$b, se = iv$se,
                     p = 2 * pnorm(-abs(iv$b / iv$se)), Q_p = iv$Q_p,
                     egger_int_p = if (nrow(h) >= 3) mr_egger(h$bx, h$by, h$sy)$int_p else NA_real_)
        }))
      }))
    }))
  }))[, fdr := bh(p), by = design]
}
MR  <- run_mr(FALSE); fwrite(MR,  file.path(OUT, "mr_per_and_cross_study.tsv"), sep = "\t")
MRX <- run_mr(TRUE);  fwrite(MRX, file.path(OUT, "mr_per_and_cross_study_excl_LCT_ABO_FUT2.tsv"), sep = "\t")
print(rbind(MR[, .(analysis = "all instruments", tests = .N, p05 = sum(p < .05), fdr05 = sum(fdr < .05)), by = design],
            MRX[, .(analysis = "excl. LCT/ABO/FUT2", tests = .N, p05 = sum(p < .05), fdr05 = sum(fdr < .05)), by = design]))

# ---- (3) random-effects meta-analysis of the per-study estimates ------------------------------------
META <- MR[design == "per-study", {
  m <- meta_dl(b, se)
  .(k = .N, studies = paste(weights_from, collapse = "; "), b_re = m$b, se_re = m$se, p_re = m$p, Q_p = m$Q_p, I2 = m$I2,
    signs = paste(ifelse(b > 0, "+", "-"), collapse = ""))
}, by = .(group, trait)][, fdr := bh(p_re)]
fwrite(META, file.path(OUT, "meta_per_study_mr.tsv"), sep = "\t")

# ---- (4) colocalisation at the host loci ------------------------------------------------------------------
cdat <- function(d, binary) {
  d <- d[is.finite(beta) & se > 0]
  l <- list(snp = d$SNP, beta = d$beta, varbeta = d$se^2)
  if (binary) c(l, type = "cc", s = 0.5) else c(l, type = "quant", sdY = 1)   # prior SD 0.2 (cc) / 0.15 (quant)
}
co1 <- function(d1, d2, bin2) {
  m <- merge(d1, d2, by = "SNP", suffixes = c("1", "2"))
  m <- m[(ea1 == ea2 & oa1 == oa2) | (ea1 == oa2 & oa1 == ea2)]
  m[ea1 != ea2, beta2 := -beta2]
  if (nrow(m) < 50) return(NULL)
  r <- suppressWarnings(suppressMessages(coloc.abf(
    cdat(m[, .(SNP, beta = beta1, se = se1)], FALSE), cdat(m[, .(SNP, beta = beta2, se = se2)], bin2), p12 = 5e-6)))
  s <- r$summary
  data.table(nsnp = s[["nsnps"]], PP0 = s[["PP.H0.abf"]], PP1 = s[["PP.H1.abf"]], PP2 = s[["PP.H2.abf"]], PP3 = s[["PP.H3.abf"]],
             PP4 = s[["PP.H4.abf"]], top_shared_snp = r$results$snp[which.max(r$results$SNP.PP.H4)],
             min_p1 = min(m$p1), min_p2 = min(m$p2))
}
CO <- rbindlist(lapply(names(REG), function(L) {
  r <- REG[[L]]
  rbindlist(lapply(LOCUS_FEATURES[[L]], function(g) {
    d1 <- LK$region[[paste(g, L)]]
    a <- rbindlist(lapply(CORE10, function(t) {
      o <- LK$ckm[[t]][SNP %chin% d1$SNP]; x <- co1(d1, o, t %in% BINARY)
      if (!is.null(x)) cbind(data.table(locus = L, lead = r$lead, feature = NAME[g], partner = t, kind = "microbe vs CKM"), x)
    }))
    b <- rbindlist(lapply(LOCUS_MATCH[[L]], function(g2) {
      x <- co1(d1, LK$region[[paste(g2, L)]], FALSE)
      if (!is.null(x)) cbind(data.table(locus = L, lead = r$lead, feature = NAME[g], partner = NAME[g2], kind = "HUNT vs matched taxon"), x)
    }))
    rbind(a, b)
  }))
}))
CO[, call := fcase(PP4 > 0.8, "shared variant (PP4>0.8)", PP3 > 0.8, "distinct variants (PP3>0.8)",
                   PP4 > 0.5, "suggestive shared", default = "inconclusive")]
fwrite(CO, file.path(OUT, "coloc_host_loci.tsv"), sep = "\t")
print(CO[, .N, by = .(locus, kind, call)])
