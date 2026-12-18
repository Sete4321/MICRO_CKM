# Shared genetic architecture of cardiovascular-kidney-metabolic (CKM) traits

R pipeline for analysing GWAS summary statistics of CKM traits. It covers:

- global and local genetic correlation;
- genomic structural equation modelling (factor structure);
- colocalisation and fine-mapping;
- eQTL lookup;
- two-sample Mendelian randomisation (MR) between gut-microbiome traits and CKM traits.

## Requirements

**R ≥ 4.3** with these packages:

- CRAN: `data.table`, `ggplot2`, `patchwork`, `scales`, `jsonlite`, `httr2`, `openxlsx`, `readxl`, `coloc`, `susieR`
- GitHub: `GenomicSEM/GenomicSEM`, `josefin-werme/LAVA`

**PLINK 1.9**, used for clumping and LD matrices.

**Official LDSC** (`bulik/ldsc`, Python 2.7), needed only for `02b_ldsc_official.R`. The install script clones a pinned commit into `external/ldsc` and creates its conda environment:

```bash
bash scripts/install_ldsc.sh
```

You can track it as a git submodule instead:

```bash
git submodule add https://github.com/bulik/ldsc.git external/ldsc
git -C external/ldsc checkout 2fdeeb3b44379408794154993dbd6101b8946b7e
conda env create -n ldsc -f external/ldsc/environment.yml
```

## Configuration

Set these in `~/.Renviron`, or export them before running R:

```
CKM_BASE=/path/to/ckm_data
PLINK=/path/to/plink
LDSC_DIR=/path/to/ldsc
LDSC_PYTHON=/path/to/python2
```

- `CKM_BASE` is the folder for input data and outputs.
- `PLINK` is the PLINK 1.9 binary.
- `LDSC_DIR` is the official ldsc folder; it defaults to `external/ldsc`.
- `LDSC_PYTHON` is the Python 2.7 of the ldsc environment.

`R/00_config.R` defines the paths, traits, population prevalences and the pleiotropic host-locus windows. The expected data layout under `CKM_BASE` is described in its header.

### Input files

**`config/harmonisation_config.csv`** has one row per CKM GWAS: file path, genome build and column names.

**`config/microbiome_manifest.tsv`** lists the MiBioGen and DMP files, harmonised GWAS Catalog downloads, with columns `gcst`, `pmid`, `set` and `label`.

**`config/hunt_manifest.tsv`** lists the HUNT gut-microbiome GWAS, with columns `gcst`, `trait`, `N` and `md5`.

**`microbiome/mibiogen_tophits.csv`** is the MiBioGen top-hit table. Its columns are `bac`, `rsID`, `eff.allele`, `re.allele`, `beta`, `SE`, `P` and `N`.

**`ref/`** holds the reference data:

- `w_hm3.snplist`
- `eur_w_ld_chr/` (1000G EUR LD scores)
- `g1000_eur.*` and `g1000_eur_hm3.*` (1000G EUR PLINK files, GRCh37)
- the LAVA locus file `LAVA_s2500_m25_f1_w200.GRCh37.locfile`

Summary statistics and reference data are not included in this repository. Download them from the GWAS Catalog, the LDSC resources and the LAVA repository.

## Running

Run every script from the repository root, for example `Rscript R/01_munge.R`.

| Script | Step |
|---|---|
| `01_munge.R` | QC and harmonisation of CKM GWAS; full and HapMap3 sets |
| `02_ldsc.R` | SNP heritability and genetic correlations (`GenomicSEM::ldsc`); core traits on all, odd and even chromosomes |
| `02b_ldsc_official.R` | The same with the official LDSC software (`munge_sumstats.py`, `ldsc.py --h2 / --rg`); compared with `02_ldsc.R` |
| `03_genomicsem.R` | Exploratory factor analysis (odd chromosomes) and confirmatory models (whole genome, even chromosomes) |
| `04_lava_run.R` | Local genetic correlation with LAVA, one job per chromosome (`Rscript R/04_lava_run.R 1-22`) |
| `05_lava_summarise_partial.R` | LAVA results combined, multiple testing, partial local correlations |
| `06_coloc.R` | `coloc.abf` and SuSiE-coloc at loci with significant local correlation |
| `07_gtex_eqtl.R` | GTEx v8 eQTL lookup (GTEx Portal API) and LD with the lead variant; needs internet |
| `08_mr_mibiogen_tophits.R` | MR of MiBioGen taxa (top-hit file) on the core CKM traits |
| `09_mr_prioritised_and_lava_validation.R` | MR of selected taxa in both directions with full summary statistics; MR check of the local correlations |
| `10_mr_hunt.R` | MR between HUNT microbiome features and CKM traits in both directions, with and without the LCT, ABO and FUT2 loci |
| `11_mr_integration_coloc.R` | Cross-study MR, meta-analysis and colocalisation across HUNT, MiBioGen and DMP |

`R/mr_functions.R` holds the shared MR code:

- harmonisation, keeping palindromic SNPs only when the effect-allele frequency resolves them;
- IVW with multiplicative random effects, and the Wald ratio for one SNP;
- MR-Egger;
- weighted median and weighted mode, with parametric bootstrap;
- Steiger filtering and Cochran Q;
- DerSimonian–Laird meta-analysis;
- PLINK clumping and host-locus flags.

Outputs are written under `CKM_BASE/out/`.

### On an HPC cluster

The largest summary-statistics files need about 30 GB of memory in `01_munge.R`. `04_lava_run.R` can be split into one array job per chromosome. Run `07_gtex_eqtl.R` from a node with internet access.

## Software and data to cite

- LDSC: Bulik-Sullivan et al., *Nat Genet* 2015
- GenomicSEM: Grotzinger et al., *Nat Hum Behav* 2019
- LAVA: Werme et al., *Nat Genet* 2022
- coloc: Giambartolomei et al., *PLoS Genet* 2014
- SuSiE: Wallace, *PLoS Genet* 2021
- PLINK: Chang et al., *GigaScience* 2015
- GTEx Consortium, *Science* 2020
- MiBioGen: Kurilshikov et al., *Nat Genet* 2021
- DMP: Lopera-Maya et al., *Nat Genet* 2022
- HUNT microbiome GWAS: see the GWAS Catalog accessions in `config/hunt_manifest.tsv`

## License

The code in this repository is released under the MIT License (see `LICENSE`). The official LDSC software is not included. It is distributed separately under GPL-3.0 and fetched by `scripts/install_ldsc.sh`.
