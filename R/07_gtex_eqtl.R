# =============================================================================
# 07_gtex_eqtl.R — GTEx v8 eQTL lookup for the shared lead variants
#   1. For each shared lead SNP (coloc final call "shared"), query significant single-tissue
#      cis-eQTLs in GTEx v8 by variant ID (chr_pos_ref_alt_b38; both allele orders tried).
#   2. For each gene x tissue found, take the gene's strongest eQTL in that tissue.
#   3. LD (r2, 1000G EUR) between the lead SNP and that top eQTL: the lead "tags" the
#      gene's eQTL if r2 >= 0.8.
# Uses the GTEx Portal API v2 (https://gtexportal.org/api/v2/). Publications using GTEx
# results should include the GTEx Portal attribution statement.
# Needs internet access (on clusters, run from a login or data-transfer node).
# Output: out/gtex/gtex_v8_lead_snp_eqtls.tsv, gtex_v8_shared_snp_summary.tsv, gtex_v8_tagged_genes.tsv
# =============================================================================
source("R/00_config.R"); source("R/mr_functions.R")
suppressPackageStartupMessages({ library(httr2); library(jsonlite) })

API <- "https://gtexportal.org/api/v2/association/singleTissueEqtl"
gtex_get <- function(...) {
  q <- list(..., datasetId = "gtex_v8", itemsPerPage = 1000)
  r <- request(API) |> req_url_query(!!!q) |> req_retry(max_tries = 5) |> req_throttle(rate = 2) |>
       req_error(is_error = function(resp) FALSE) |> req_perform()
  if (resp_status(r) != 200) return(data.table())
  as.data.table(resp_body_json(r, simplifyVector = TRUE)$data)
}

M <- fread(file.path(DIR$coloc, "coloc_final_kidney_cardiometabolic.tsv"))
sh <- M[startsWith(final_call, "shared")]
sh[, snp := fifelse(final_call == "shared (abf)", lead_snp_H4, hit_cardiomet)]
snps <- unique(sh$snp)

# GRCh38 position and alleles of each lead SNP, from the GRCh38-native munged files
pos38 <- data.table()
for (t in c("HTN", "BUN", "CKD", "AF", "BMI", "CAD", "T2D_UKB", "UACR", "HF")) {
  need <- setdiff(snps, pos38$SNP); if (!length(need)) break
  d <- read_snps(file.path(DIR$munged, paste0(t, ".tsv.gz")), need, select = c("SNP", "A1", "A2", "CHR", "POS", "BUILD"))
  pos38 <- rbind(pos38, unique(d[BUILD == "GRCh38"], by = "SNP"))
}

# 1. eQTLs of each lead SNP
E <- rbindlist(lapply(seq_len(nrow(pos38)), function(i) {
  r <- pos38[i]
  for (al in list(c(r$A2, r$A1), c(r$A1, r$A2))) {
    vid <- sprintf("chr%s_%d_%s_%s_b38", r$CHR, r$POS, al[1], al[2])
    e <- gtex_get(variantId = vid)
    if (nrow(e)) return(e[, .(snp = r$SNP, variantId, gencodeId, gene = geneSymbol, tissue = tissueSiteDetailId, pValue, nes)])
  }
  data.table(snp = r$SNP, variantId = sprintf("chr%s_%d", r$CHR, r$POS))
}), fill = TRUE)

# 2. top eQTL per gene x tissue
pairs <- unique(E[!is.na(gencodeId), .(gencodeId, tissue)])
Top <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  q <- gtex_get(gencodeId = pairs$gencodeId[i], tissueSiteDetailId = pairs$tissue[i])
  if (!nrow(q)) return(NULL)
  b <- q[which.min(pValue)]
  data.table(gencodeId = pairs$gencodeId[i], tissue = pairs$tissue[i], top_variant = b$variantId, top_p = b$pValue, n_sig = nrow(q))
}))

# 3. rsID of the top eQTL (GRCh38 position match in a munged file) and r2 with the lead (PLINK)
Top[, `:=`(chr = sub("^chr", "", tstrsplit(top_variant, "_")[[1]]), pos = as.integer(tstrsplit(top_variant, "_")[[2]]))]
key <- unique(Top[, .(chr, pos)])
rs <- rbindlist(lapply(c("HTN", "BUN", "BMI", "CKD"), function(t) {
  d <- fread(file.path(DIR$munged, paste0(t, ".tsv.gz")), select = c("SNP", "CHR", "POS", "BUILD"))[BUILD == "GRCh38"]
  d[, `:=`(CHR = as.character(CHR), POS = as.integer(POS))]          # a file without positions reads POS as logical
  d[!is.na(POS)][key, on = .(CHR = chr, POS = pos), nomatch = 0L]
}))
rs <- unique(rs, by = c("CHR", "POS"))
Top <- merge(Top, rs[, .(chr = CHR, pos = POS, top_rsid = SNP)], by = c("chr", "pos"), all.x = TRUE)

r2_pair <- function(a, b, chr) {
  if (is.na(a) || is.na(b)) return(NA_real_)
  if (a == b) return(1)
  out <- file.path(DIR$tmp, paste0("ld_", a, "_", b))
  system2(PLINK, c("--bfile", REF$g1000, "--chr", chr, "--ld", a, b, "--out", out, "--silent"), stdout = FALSE, stderr = FALSE)
  l <- if (file.exists(paste0(out, ".log"))) readLines(paste0(out, ".log")) else character(0)
  v <- regmatches(l, regexpr("R-sq = [0-9.eE+-]+", l))
  if (length(v)) as.numeric(sub("R-sq = ", "", v[1])) else NA_real_
}
X <- merge(E, Top, by = c("gencodeId", "tissue"), all.x = TRUE)
LDp <- unique(X[!is.na(top_rsid), .(snp, top_rsid, chr)])                 # each pair once, one chromosome per call
LDp[, r2_lead_topeqtl := mapply(r2_pair, snp, top_rsid, chr)]
X <- merge(X, LDp, by = c("snp", "top_rsid", "chr"), all.x = TRUE)
X[, lead_is_tagging := !is.na(r2_lead_topeqtl) & r2_lead_topeqtl >= 0.8]
fwrite(X, file.path(DIR$gtex, "gtex_v8_lead_snp_eqtls.tsv"), sep = "\t")

lk <- sh[, .(pairs = paste(sort(unique(paste(kidney, cardiomet, sep = "-"))), collapse = "; ")), by = snp]
S2 <- X[lead_is_tagging == TRUE, .(tissues = paste(sort(tissue), collapse = ","), min_p = min(pValue),
                                    r2 = min(r2_lead_topeqtl), nes = paste(sprintf("%.2f", nes), collapse = ",")), by = .(snp, gene)]
S2 <- merge(S2, lk, by = "snp")
summ <- X[!is.na(gene), .(n_genes = uniqueN(gene), best_r2 = suppressWarnings(max(r2_lead_topeqtl, na.rm = TRUE))), by = snp]
allsnp <- merge(merge(data.table(snp = snps), summ, all.x = TRUE), lk, by = "snp")
allsnp[, status := fcase(is.na(n_genes), "no significant GTEx eQTL",
                         !is.finite(best_r2), "LD not computable",
                         best_r2 >= 0.8, "lead tags top eQTL (r2>=0.8)",
                         default = "eQTL present, lead not top signal")]
fwrite(allsnp, file.path(DIR$gtex, "gtex_v8_shared_snp_summary.tsv"), sep = "\t")
fwrite(S2, file.path(DIR$gtex, "gtex_v8_tagged_genes.tsv"), sep = "\t")
print(allsnp[, .N, by = status])
