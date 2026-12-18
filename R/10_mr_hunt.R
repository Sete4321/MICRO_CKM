# =============================================================================
# 10_mr_hunt.R — MR between HUNT gut-microbiome features and CKM traits (both directions)
#   Exposures : HUNT gut-microbiome GWAS listed in config/hunt_manifest.tsv (GRCh37;
#               diversity, species abundances, KEGG functional modules)
#   Outcomes  : 10 CKM traits; reverse direction (CKM -> microbiome) as well
#   Instruments: primary P < 5e-8, sensitivity P < 1e-5; clumped r2 < 0.001 / 10 Mb; F > 10.
#               HUNT variants (chr_pos_ref_alt) mapped to rsIDs by GRCh37 position and alleles.
#   Pleiotropy: re-fit without instruments at LCT, ABO and FUT2.
# Input : microbiome/hunt/<GCST>.tsv.gz and config/hunt_manifest.tsv (gcst, trait, N)
# Output: out/mr/hunt/hunt_mr_all.tsv, hunt_sharing_summary.tsv (features with effects on >= 2 CKM traits)
# =============================================================================
source("R/00_config.R"); source("R/mr_functions.R")
OUT <- file.path(DIR$mr, "hunt"); dir.create(OUT, showWarnings = FALSE)
H <- file.path(DIR$micro, "hunt")

man <- fread("config/hunt_manifest.tsv")
SHORT <- c(GCST90666542 = "Shannon diversity", GCST90666546 = "B. adolescentis", GCST90666557 = "B. bifidum",
           GCST90666743 = "Agathobacter sp000434275", GCST90666813 = "Coprobacillus cateniformis",
           GCST90667189 = "M00168 CAM (dark)", GCST90667241 = "M00228 glutamine transport",
           GCST90667245 = "M00233 glutamate transport", GCST90667255 = "M00244 Zn/Mn transport",
           GCST90667379 = "M00443 SenX3-RegX3 phosphate starvation", GCST90667428 = "M00518 GlnK-GlnL glutamine use",
           GCST90667521 = "M00719 Ihk-Irr virulence regulation", GCST90667537 = "M00747 bacitracin transport")
man[, feature := SHORT[gcst]]
man[, cls := fifelse(grepl("KEGG", trait), "KEGG module", fifelse(grepl("Shannon", trait), "diversity", "species"))]

read_hunt <- function(g, pmax = NULL, keys = NULL) {           # keys: data.table(chr, pos) to keep
  d <- fread(file.path(H, paste0(g, ".tsv.gz")))
  if (!is.null(pmax)) d <- d[p_value < pmax]
  if (!is.null(keys)) d <- d[keys, on = .(chromosome = chr, base_pair_location = pos), nomatch = 0L]
  d[, .(chr = as.integer(chromosome), pos = as.integer(base_pair_location), ea = toupper(effect_allele),
        oa = toupper(other_allele), beta, se = standard_error, eaf = effect_allele_frequency, p = p_value,
        n = man[gcst == g, N])]
}
map_rsid <- function(d, bim) {                                 # GRCh37 position + allele match to the 1000G bim
  m <- merge(d, bim, by = c("chr", "pos"))
  m <- m[(ea == a1 & oa == a2) | (ea == a2 & oa == a1)]
  unique(m, by = "SNP")[, !c("a1", "a2")]
}

# ---- instruments ------------------------------------------------------------------------------
ifile <- file.path(OUT, "instruments.rds")
if (!file.exists(ifile)) {
  cand <- lapply(setNames(man$gcst, man$gcst), read_hunt, pmax = 1e-5)
  keys <- unique(rbindlist(lapply(cand, `[`, , .(chr, pos))))
  bim <- fread(paste0(REF$g1000, ".bim"), header = FALSE, select = c(1, 2, 4, 5, 6), col.names = c("chr", "SNP", "pos", "a1", "a2"))
  bim <- bim[keys, on = .(chr, pos), nomatch = 0L][startsWith(SNP, "rs")]
  EXP <- list()
  for (g in man$gcst) {
    d <- map_rsid(cand[[g]], bim)
    for (s in c("gws", "sugg")) {
      p1 <- if (s == "gws") 5e-8 else 1e-5
      e <- d[p < p1][SNP %chin% clump_plink(d, "SNP", "p", p1 = p1, tag = paste0("hunt_", s, "_", g))]
      EXP[[paste(g, s)]] <- e[(beta / se)^2 > 10]
    }
  }
  prev <- readRDS(file.path(DIR$mr, "prioritised", "instruments.rds"))    # CKM instruments from script 09
  for (t in CORE10) EXP[[paste(t, "ckm")]] <- prev[[t]]
  EXP <- lapply(EXP, function(d) d[, pleio := in_pleio(chr, pos)])
  saveRDS(EXP, ifile)
}
EXP <- readRDS(ifile)
msg("HUNT instruments (gws/sugg):", paste(sapply(man$gcst, function(g) sprintf("%s %d/%d", man[gcst == g, feature],
    nrow(EXP[[paste(g, "gws")]]), nrow(EXP[[paste(g, "sugg")]]))), collapse = "; "))

# ---- lookups ---------------------------------------------------------------------------------
lfile <- file.path(OUT, "lookup.rds")
if (!file.exists(lfile)) {
  hsnp <- unique(unlist(lapply(EXP[grepl(" (gws|sugg)$", names(EXP))], `[[`, "SNP")))
  OUTC <- lapply(setNames(CORE10, CORE10), function(t)
    unique(read_snps(file.path(DIR$munged, paste0(t, ".tsv.gz")), hsnp, select = c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "EAF")),
           by = "SNP")[, .(SNP, ea = A1, oa = A2, beta = BETA, se = SE, p = P, n = N, eaf = EAF)])
  ck <- unique(rbindlist(lapply(CORE10, function(t) EXP[[paste(t, "ckm")]][, .(SNP, chr, pos)]))[!is.na(chr)], by = "SNP")
  for (g in man$gcst) {
    d <- read_hunt(g, keys = ck[, .(chr, pos)])
    OUTC[[g]] <- unique(merge(d, ck, by = c("chr", "pos")), by = "SNP")
  }
  saveRDS(OUTC, lfile)
}
OUTC <- readRDS(lfile)

# ---- MR ----------------------------------------------------------------------------------------
rows <- list()
for (i in seq_len(nrow(man))) {
  m <- man[i]
  for (t in CORE10) {
    for (s in c("gws", "sugg")) {
      h <- harmonise(EXP[[paste(m$gcst, s)]], OUTC[[t]]); if (is.null(h)) next
      h[, pleio := in_pleio(chr, pos)]
      base <- data.table(direction = "microbe->CKM", instruments = s, gcst = m$gcst, feature = m$feature, cls = m$cls, trait = t)
      fit_one <- function(hh, an) cbind(base, analysis = an, pleio_loci = paste(sort(setdiff(unique(hh$pleio), "")), collapse = ","),
                                        mr_fit(hh, robust_methods = "always"))
      rows[[length(rows) + 1]] <- fit_one(h, "all instruments")
      h2 <- h[pleio == ""]
      if (nrow(h2) > 0 && nrow(h2) < nrow(h)) rows[[length(rows) + 1]] <- fit_one(h2, "excl. LCT/ABO/FUT2")
    }
    h <- harmonise(EXP[[paste(t, "ckm")]], OUTC[[m$gcst]])
    if (!is.null(h)) rows[[length(rows) + 1]] <- cbind(data.table(direction = "CKM->microbe", instruments = "gws", gcst = m$gcst,
      feature = m$feature, cls = m$cls, trait = t, analysis = "all instruments", pleio_loci = ""), mr_fit(h, robust_methods = "always"))
  }
}
R <- rbindlist(rows, fill = TRUE)
R[, fdr := bh(p), by = .(direction, instruments, analysis)]
fwrite(R, file.path(OUT, "hunt_mr_all.tsv"), sep = "\t")

# ---- sharing across CKM traits ---------------------------------------------------------------------
SH <- R[, .(n_traits_fdr05 = sum(fdr < 0.05), n_traits_p05 = sum(p < 0.05),
            traits_fdr05 = paste(sprintf("%s(%s)", trait, ifelse(b > 0, "+", "-"))[fdr < 0.05], collapse = ", "),
            nsnp = max(nsnp), pleio_loci = pleio_loci[1]), by = .(direction, instruments, analysis, feature)]
fwrite(SH, file.path(OUT, "hunt_sharing_summary.tsv"), sep = "\t")
print(R[, .(tests = .N, fdr05 = sum(fdr < 0.05), p05 = sum(p < 0.05)), by = .(direction, instruments, analysis)])
