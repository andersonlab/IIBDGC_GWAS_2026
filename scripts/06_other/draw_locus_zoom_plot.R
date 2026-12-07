# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
####################################
## DRAW A LOCUS ZOOM PLOT (locuszoomr + plink LD)

# # singularity exec iibdgc_postprocess_10_singularity.sif

# Usage:
# Rscript draw_locus_zoom_plot.R \
#   <pheno> \
#   <release> \
#   <region> \
#   [index_snp] \
#   [study] \
#   [condition] \
#   [gene_id] \
#   [qtl_path]
#
# Arguments:
#   pheno      : phenotype, one of: ibd, cd, uc
#   release    : release label e.g. eur_eas_sas_tier_2
#   region     : region string CHR_START_END e.g. 1_52976954_54020750
#   index_snp  : (optional) index variant MarkerName e.g. chr1:12345:A:G
#                defaults to top SNP (lowest p-value)
#   study      : (optional) study label, one of:
#                Yazar_2022, Hu_2021, Panousis_2025, eQTLGen_2021, blueprint, Allegbe_Harris_2025, or eQTL_catalog_V6
#   condition  : (optional) condition_name to plot e.g. IFNB_6
#                required if study is provided
#   gene_id    : (optional) gene ID to subset nominal eQTL files (matched against gene_id column)
#                e.g. PDCD1; required if study is provided
#   qtl_path   : (optional) base path for nominal QTL files
#                required if study is provided
#
# Output PDF is automatically named:
#   locus_zoom_<pheno>_<region>.pdf
#   locus_zoom_<pheno>_<region>_<gene_id>_<study>_<condition>.pdf  (when eQTL args provided)
#
# 2026-11-10 - all-signal mode (step 64, section "ALL SIGNALS"). The previous version is in
# scripts/deprecated/deprecated_draw_locus_zoom_plot_single_qtl_panel.R. Changes:
#   - study = "from_map": condition is a ";"-separated list of coloc dataset IDs (condition_name = id_map of the coloc
#     map) and gene_id a ";"-separated list of genes of the same length: one QTL panel per (dataset, gene), the nominal
#     file found from the dataset's cohort in the map. A panel that cannot be drawn (e.g. no nominal file, as for pQTLs;
#     < 2 variants) is skipped with a warning and the plot is still written
#   - optional 9th argument out_dir (default plots/regional_manhattan_plots/)
#   - the index variant is part of the LD file and output names (several signals share a region: before, the LD of the
#     first signal's index variant was reused for the others and their PDFs overwrote each other)
#   - the free-text condition lookup (study + tissue_cell_condition_label) stops if it does not give exactly one dataset
#
# 2026-11-23 - coloc QTL lead and coloc genes always in the plot (previous version:
# scripts/deprecated/deprecated_draw_locus_zoom_plot_before_coloc_lead_2026_11_23.R). Changes:
#   - optional 10th argument qtl_leads (from_map only): ";"-separated coloc QTL lead variants (MarkerName_eqtl_lead of
#     the coloc source data), one per dataset; each QTL panel highlights its coloc lead instead of the lowest QTL P in
#     the window (fallback to the lowest P, with a warning, when the lead is not in the plotted QTL data)
#   - from_map: the plot window (index variant +-200 kb) is widened to contain every coloc gene body (gencode v39
#     coordinates) and every coloc QTL lead, +-20 kb; GWAS, QTL and LD data are read over region + window, so a
#     window that goes beyond the region still has data (LD cache file gets a _win<from>_<to> suffix in that case)
#   - gene track: coloc genes whose Ensembl ID is in EnsDb v86 under an older symbol are renamed to the coloc symbol,
#     so the red highlight works; a coloc gene not in the gene track (not in v86, or a non-standard biotype) is reported
#   - multi-panel gene track: only protein-coding genes + the coloc genes (any biotype) are drawn, and the track height
#     scales with the rows it needs (0.35 in per row; before, the row count was read from a column locuszoomr does not
#     create, so the track was always 2.4 in and crowded in wide windows)
#   - shared legend: only the r2 (fill) legend; the second legend (border colour, "black") is dropped
#   - optional 11th argument (from_map): ";"-separated PP.H4 per dataset, shown in the QTL panel title ("PP.H4 = 0.987");
#     the job list gives one plot per signal and coloc GWAS, so every panel's coloc is with the plotted GWAS
#
# 2026-12-01 - pQTL panels are drawn (previous version:
# scripts/deprecated/deprecated_draw_locus_zoom_plot_before_pqtl_nominal_2026_12_01.R). Before, cohorts pQTL_sparc
# and pQTL_decode had no nominal file in nominal_file() and their panels were skipped (11 on 2026-11-24; up to 30 with
# rule A, e.g. IL1R2 / IL1R1 SPARC colocs). The coloc prep scripts (snakemake_colocalisation_IIBDGC_GWAS_2026/scripts/
# pQTL_sparc/ and pQTL_decode/process_pQTL_*_nominal_and_permuted_summary_stats*.R) write a nominal file in the
# eQTL Catalogue layout (same 18 columns, tabix -s13 -b14 -e14, gene_id = gene symbol, variant chrN_pos_A0_A1, cis
# +-1 Mb of the TSS) at <coloc_pipeline>/<cohort>/nominal/<id_map>/<id_map>.tsv.gz, so the same reader is used.
# The SPARC nominal variant IDs have no "chr" prefix (2_102007764_A_G), unlike the coloc leads (chr2_102007764_A_G):
# the QTL MarkerName now gets "chr" when it is missing, so the coloc lead is found (test job 859, 2026-12-01: both
# SPARC panels drawn, but the lead fell back to "lowest P in window" before this).
#
# 2026-12-01 - QTL panel title also gives "lead r2 = x": r2 between the panel's coloc QTL lead and the GWAS index
# variant (user request). The dots keep their colour = r2 with the GWAS index variant (same reference in every panel);
# the lead r2 is read from the same plink LD run (by position; 1 if the lead is the index variant), so no extra plink
# run. "NA" = lead not in the EUR LD genotype data (e.g. some rule A colocs, whose link used a proxy lead). Logged as
# "QTL lead r2 with GWAS index: x". Not taken from the coloc table: its R2 column is the r2 of whichever linking route
# kept the row (index vs local GWAS lead, or index vs QTL lead), e.g. IL1R1 uc has 0.96 and 0.70.
#
# 2026-12-01 (evening) - LD matched on chr:pos + allele PAIR, proxy leads (user rules, after the rule A allele order bug:
# IL1R1 SPARC uc lead chr2:102163259:T:A = .bim chr2:102163259:A:T was proxied, lead r2 with index 0.011):
#   - r2 of every dot (GWAS and QTL) and of the coloc lead is looked up by chr:pos:sorted alleles (allele order does not
#     change r2). A lead / variant genotyped with its alleles in the other order is used as is.
#   - same position but DIFFERENT alleles: NOT matched (r2 NA, grey dot) - we cannot rule out a different variant /
#     a strand swap (the nominal QTL processing should already harmonise strand). Counted in the log
#     ("same position, other alleles: n").
#   - a coloc whose link used a PROXY lead (rule A, QTL lead truly absent from the EUR genotypes): the job list gives
#     "<proxy ID>~proxy" in qtl_leads; the panel highlights the proxy and the title says "proxy r2 = x" (proxy vs GWAS
#     index). Logged as "QTL proxy lead (rule A): x".
# Before: lookup by position only. Old copy: scripts/deprecated/deprecated_draw_locus_zoom_plot_before_allele_key_proxy_2026_12_01.R
# Previous version: scripts/deprecated/deprecated_draw_locus_zoom_plot_before_lead_r2_title_2026_12_01.R

# for testing purposes:
# MEM=15000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R


library(data.table)
library(locuszoomr)
library(ggpubr)
library(qvalue)
library(GenomicRanges)
# library(Rsamtool)
library(dbplyr)
library(BiocFileCache)
library("ensembldb")
library(AnnotationHub)
library(EnsDb.Hsapiens.v86)


args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript draw_locus_zoom_plot.R <pheno> <release> <region> [index_snp] [study] [condition] [gene_id] [qtl_path] [out_dir] [qtl_leads]")
}

pheno         <- args[1]
release       <- args[2]
region        <- args[3]
index_snp_arg <- if (length(args) >= 4 && nchar(args[4]) > 0) args[4] else NULL
study         <- if (length(args) >= 5 && nchar(args[5]) > 0) args[5] else NULL
condition     <- if (length(args) >= 6 && nchar(args[6]) > 0) args[6] else NULL
gene_id       <- if (length(args) >= 7 && nchar(args[7]) > 0) args[7] else NULL
path          <- if (length(args) >= 8 && nchar(args[8]) > 0) args[8] else NULL
out_dir       <- if (length(args) >= 9 && nchar(args[9]) > 0) args[9] else "/path/to/user/git/IIBDGC_GWAS/plots/regional_manhattan_plots/"
qtl_pp_h4     <- if (length(args) >= 11 && nchar(args[11]) > 0) strsplit(args[11], ";", fixed = TRUE)[[1]] else NULL
qtl_leads     <- if (length(args) >= 10 && nchar(args[10]) > 0) strsplit(args[10], ";", fixed = TRUE)[[1]] else NULL
from_map      <- !is.null(study) && study == "from_map"


##########
# # test:

# pheno         <- "ibd"
# release       <- "eur_tier_2"
# region        <- "2_201853808_204267954"
# index_snp_arg <- "chr2:203727298:G:A"
# study         <- "Schmiedel_2018"
# condition     <- "Treg_naive"
# gene_id       <- "CD28"
# path          <- "/path/to/project"

# pheno         <- "ibd"
# release       <- "eur_tier_2"
# region        <- "18_48261080_50156028"
# index_snp_arg <- "chr18:49639885:T:C"
# study         <- "Allegbe_Harris_2025"
# condition     <- "Terminal_Ileum_Enterocyte progenitor/precursor crypt OLFM4+"
# gene_id       <- "LIPG"
# path          <- "/path/to/project"

# pheno         <- "ibd"
# release       <- "eur_tier_2"
# gene_id<-"ATG4C"
# study<-"Panousis_2025"
# condition<-'macrophage_R848_24'
# path<-"/path/to/project"
# index_snp_arg<-"chr1:62795685:C:T"
# region<-"1_62083922_63393890"

# path_gwas<-"/path/to/ibdgwas/IIBDGC/"
# index_snp_arg<-"chr11:85454082:A:G"
# region<-"11_84823557_86153989"
# pheno<-"ibd"
# release<-"eur_tier_2"

# path_gwas<-"/path/to/ibdgwas/IIBDGC/"
# index_snp_arg<-"chr7:5433979:G:C"
# region<-"7_3901126_7438156"
# pheno<-"ibd"
# release<-"eur_tier_2"

# path_gwas<-"/path/to/ibdgwas/IIBDGC/"
# index_snp_arg<-"chr1:53476954:G:A"
# region<-"1_52976954_54020750"
# pheno<-"cd"
# release<-"eur_tier_2"


# Build output PDF name from parsed arguments
snp_tag <- if (!is.null(index_snp_arg)) paste0("_", gsub("[:]", "_", index_snp_arg)) else ""
qtl_suffix <- if (from_map) "_coloc" else if (!is.null(gene_id) && !is.null(study) && !is.null(condition))
  paste0("_", gene_id, "_", study, "_", condition) else ""
output_pdf <- paste0(sub("/?$", "/", out_dir), "locus_zoom_", pheno, "_", region, snp_tag, qtl_suffix, ".pdf")

print(pheno)
print(release)
print(region)
print(index_snp_arg)
print(study)
print(condition)
print(gene_id)
print(path)

path_gwas <- "/path/to/ibdgwas/IIBDGC/"

# Get gene names (and gene coordinates, gencode v39, used to widen the plot window to the coloc genes)
gtf<-rtracklayer::import(paste(path_gwas,'post_imputation/2022/analysis/metaanalysis/annotation/gencode.v39.annotation.gtf.gz',sep=""))
gtf<-gtf[gtf$type == "gene"]
gene<-as.data.frame(gtf)
gene_pos<-data.table(gene = gsub("\\.[0-9]*","",gene$gene_id), gene_name = gene$gene_name,
                     g_chr = sub("^chr", "", as.character(gene$seqnames)), start = gene$start, end = gene$end)
gene<-gene[,c("gene_id","gene_name")]
gene$gene<-gsub("\\.[0-9]*","",gene$gene_id)
gene<-gene[!duplicated(gene$gene),]
rm(gtf)

# --- Parse region ---
chr     <- gsub("_.*", "", region)
tmp     <- gsub("^[0-9]{1,2}_", "", region)
max_pos <- as.numeric(gsub("^[0-9]*_", "", tmp))
min_pos <- as.numeric(gsub("_[0-9]*$", "", tmp))

cat("Region:", region, "\n")
cat("Chr:", chr, " Start:", min_pos, " End:", max_pos, "\n")

plink_prefix <- paste0(path_gwas, "post_imputation/2022/analysis/conditional_analysis/eur/",
                       "allarrays_chr", chr, "_subset_included_in_", pheno, "_analysis")
cat("Plink prefix:", plink_prefix, "\n")

# --- Read and filter summary stats ---
sumstats_file <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/", pheno, "/",
                        chr, "_", pheno, "_meta_", release,
                        "_noGC_PCs_firthse_formatted_A2_effect_and_alternative_with_per_sample_rate_and_avgA2freq_withNeff.txt.gz")
cat("Reading summary stats:", sumstats_file, "\n")
risk <- fread(sumstats_file, header = TRUE)

# Extract position from MarkerName (format: chr1:12345:A:G)
risk$position <- gsub("chr[0-9]{1,2}:", "", risk$MarkerName)
risk$position <- as.numeric(gsub(":[A-Z]*:[A-Z]*$", "", risk$position))
risk$pval     <- as.numeric(risk[["P-value"]])
risk$chr      <- as.numeric(chr)
risk$variant  <- risk$MarkerName

rate_Neff_threshold <- if (release == "eur_tier_1") 0.8 else 0.5
risk <- risk[!is.na(risk$position) & !is.na(risk$pval) & risk$rate_Neff > rate_Neff_threshold, ]
risk_chr <- risk                                             # whole chromosome, for a plot window wider than the region
risk <- risk[risk$position >= min_pos & risk$position <= max_pos, ]
# risk <- risk[which(risk$pval>1E-50),]

if (nrow(risk) == 0) stop("No variants found in region after filtering.")
cat("Variants in region:", nrow(risk), "\n")

# --- Identify index SNP ---
if (!is.null(index_snp_arg)) {
  if (!index_snp_arg %in% risk$variant) {
    warning("Specified index_snp not found in region; falling back to top SNP.")
    index_snp_arg <- NULL
  }
}
if (is.null(index_snp_arg)) {
  index_snp_arg <- risk$variant[which.min(risk$pval)]
}
cat("Index SNP:", index_snp_arg, "\n")

index_pos <- risk$position[risk$variant == index_snp_arg][1]

# Plot window: 200kb each side of index SNP (LD region stays as defined by region arg)
plot_min <- index_pos - 200000
plot_max <- index_pos + 200000

# from_map: widen the window to every coloc gene body and every coloc QTL lead (+-20 kb)
if (from_map) {
  win_margin <- 20000
  for (g in unique(strsplit(gene_id, ";", fixed = TRUE)[[1]])) {
    gp <- gene_pos[g_chr == chr & (gene == g | gene_name == g)]
    if (!nrow(gp)) { warning("coloc gene ", g, " not in gencode v39 on chr", chr, " - window not widened for it"); next }
    gp <- gp[which.min(pmax(0, start - index_pos, index_pos - end))]   # copy nearest to the index variant
    if (gp$start - win_margin < plot_min || gp$end + win_margin > plot_max)
      cat("Window widened for coloc gene", g, ":", gp$start, "-", gp$end, "\n")
    plot_min <- min(plot_min, gp$start - win_margin)
    plot_max <- max(plot_max, gp$end + win_margin)
  }
  if (!is.null(qtl_leads)) {
    lead_pos <- as.numeric(sub("^chr[0-9]+:([0-9]+):.*", "\\1", qtl_leads))
    lead_pos <- lead_pos[!is.na(lead_pos)]
    if (length(lead_pos) && (min(lead_pos) - win_margin < plot_min || max(lead_pos) + win_margin > plot_max))
      cat("Window widened for coloc QTL leads:", range(lead_pos), "\n")
    if (length(lead_pos)) { plot_min <- min(plot_min, min(lead_pos) - win_margin); plot_max <- max(plot_max, max(lead_pos) + win_margin) }
  }
  plot_min <- max(1, plot_min)
}
cat("Plot window:", plot_min, "-", plot_max, "(", round((plot_max - plot_min) / 1000), "kb )\n")

# data (GWAS, QTL, LD) over the region and, in from_map mode, the plot window (GWAS-only plots: region, as before)
data_min <- if (from_map) min(min_pos, plot_min) else min_pos
data_max <- if (from_map) max(max_pos, plot_max) else max_pos
if (data_min < min_pos || data_max > max_pos) {
  cat("Plot window goes beyond the region; data read over", data_min, "-", data_max, "\n")
  risk <- risk_chr[risk_chr$position >= data_min & risk_chr$position <= data_max, ]
}
rm(risk_chr)

# --- Compute LD with plink ---
ld_dir    <- paste0(path_gwas, "post_imputation/2022/analysis/ld_data/eur_tier2/locus_zoom/")
ld_prefix <- paste0(ld_dir, pheno, "_", region, gsub("[:]", "_", paste0("_", index_snp_arg)),
                    if (data_min < min_pos || data_max > max_pos) paste0("_win", data_min, "_", data_max) else "")
ld_file   <- paste0(ld_prefix, ".ld")

if (file.exists(ld_file)) {
  cat("LD file already exists, skipping plink:", ld_file, "\n")
} else {
  bim <- fread(paste0(plink_prefix, ".bim"), header = FALSE,
               col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
  bim <- bim[bim$CHR == as.numeric(chr), ]

  matched_bim <- bim[bim$BP == index_pos, ]
  if (nrow(matched_bim) == 0) {
    nearest_idx <- which.min(abs(bim$BP - index_pos))
    matched_bim <- bim[nearest_idx, ]
    warning(paste("Index SNP not found by position in bim; using nearest:", matched_bim$SNP))
  }
  plink_index_snp <- matched_bim$SNP[1]
  cat("Plink index SNP ID:", plink_index_snp, "\n")

  region_kb <- ceiling((data_max - data_min) / 1000) + 1

  plink_cmd <- paste(
    "plink",
    "--bfile", plink_prefix,
    "--chr", chr,
    "--from-bp", data_min,
    "--to-bp", data_max,
    "--r2",
    "--ld-snp", plink_index_snp,
    "--ld-window-kb", region_kb,
    "--ld-window 999999",
    "--ld-window-r2 0",
    "--out", ld_prefix,
    "--silent"
  )

  cat("Running plink for LD...\n")
  exit_code <- system(plink_cmd)
  if (exit_code != 0) stop("plink failed. Check plink_prefix and that plink is on PATH.")
  if (!file.exists(ld_file)) stop("plink LD output not found: ", ld_file)
}

ld       <- fread(ld_file, header = TRUE)
ld$BP_B  <- as.integer(trimws(ld$BP_B))
ld$R2    <- as.numeric(trimws(ld$R2))
ld$SNP_B <- trimws(ld$SNP_B)
cat("LD file:", nrow(ld), "pairs, R2 range:",
    round(min(ld$R2, na.rm=T), 3), "-", round(max(ld$R2, na.rm=T), 3), "\n")

# 2026-12-01: lookup keyed on chr:pos:sorted alleles (was position only; a different allele at the same position took
# the r2 of the genotyped variant). The index variant gets r2 = 1 under its plink ID.
allele_key <- function(id) {
  s <- tstrsplit(sub("^chr", "", id), ":", fixed = TRUE, fill = NA_character_)
  if (length(s) < 4) return(rep(NA_character_, length(id)))
  k <- paste(s[[1]], s[[2]], pmin(s[[3]], s[[4]]), pmax(s[[3]], s[[4]]), sep = ":")
  k[is.na(s[[3]]) | is.na(s[[4]])] <- NA_character_
  k
}
ld_by_key <- setNames(ld$R2, allele_key(ld$SNP_B))
ld_by_key[allele_key(ld$SNP_A[1])] <- 1
ld_pos    <- as.character(ld$BP_B)
r2_of <- function(ids, what) {
  r <- as.numeric(ld_by_key[allele_key(ids)])
  n_pos_only <- sum(is.na(r) & as.character(suppressWarnings(as.integer(sub("^chr[0-9]+:([0-9]+):.*", "\\1", ids)))) %in% ld_pos)
  if (n_pos_only) cat(what, "- same position, other alleles (not matched, r2 NA):", n_pos_only, "\n")
  r
}

# --- Load Ensembl DB for gene track ---
ens_db <- tryCatch({
  library(EnsDb.Hsapiens.v86)
  EnsDb.Hsapiens.v86
}, error = function(e) {
  cat("EnsDb.Hsapiens.v86 not available; trying AnnotationHub...\n")
  library(AnnotationHub)
  ah <- AnnotationHub()
  q <- query(ah, c("EnsDb", "Homo sapiens", "GRCh38"))
  ah[[tail(names(q), 1)]]
})

# --- Create GWAS locus object ---
# Add r2 directly as a column so locuszoomr uses it without any name-matching
sumstats_df      <- as.data.frame(risk[, c("chr", "position", "pval", "variant")])
sumstats_df$r2   <- r2_of(sumstats_df$variant, "GWAS")   # 2026-12-01: allele key (was position)
sumstats_df$r2[sumstats_df$variant == index_snp_arg] <- 1
cat("LD matched for", sum(!is.na(sumstats_df$r2)), "/", nrow(sumstats_df),
    "variants (range:", round(min(sumstats_df$r2, na.rm=T), 2),
    "-", round(max(sumstats_df$r2, na.rm=T), 2), ")\n")

loc_gwas <- locus(
  data      = sumstats_df,
  seqname   = as.numeric(chr),
  xrange    = c(plot_min, plot_max),
  chrom     = "chr",
  pos       = "position",
  p         = "pval",
  labs      = "variant",
  LD        = "r2",
  index_snp = index_snp_arg,
  ens_db    = ens_db
)




# --- Load eQTL data (if study, condition, gene_id, and path provided) ---
eqtl_loci <- list()

qtl_map<-fread("/path/to/project/map_files.txt.gz",head=T)

# nominal QTL file of a dataset: from its cohort in the map (all-signal mode) or, as before, from the study label
nominal_file <- function(cid, study_lab) {
  coh <- qtl_map$cohort[match(cid, qtl_map$id_map)]
  sub_dir <- if (!is.na(coh) && coh == "IBDverse") "IBDverse/nominal/"
    else if (!is.na(coh) && coh == "macromap") "macromap/nominal/"
    else if (!is.na(coh) && coh == "hu_2021") "QTL_managed_access/hu_2021/nominal/"
    else if (!is.na(coh) && coh == "eQTL_catalogue") "eQTL_catalogue/nominal/"
    else if (!is.na(coh) && coh %in% c("pQTL_sparc", "pQTL_decode")) paste0(coh, "/nominal/")   # 2026-12-01
    else if (identical(study_lab, "Yazar_2022")) "QTL_managed_access/yazar_2022/OneK1K_matrix_eQTL_results/nominal/"
    else if (identical(study_lab, "Hu_2021")) "QTL_managed_access/hu_2021/nominal/"
    else if (identical(study_lab, "Panousis_2025")) "macromap/nominal/"
    else if (identical(study_lab, "eQTLGen_2021")) "eQTLGen/nominal/"
    else if (identical(study_lab, "blueprint")) "blueprint/nominal/"
    else if (identical(study_lab, "Allegbe_Harris_2025")) "IBDverse/nominal/"
    else if (!is.na(coh)) NA_character_                          # any other cohort: no nominal file handled here
    else "eQTL_catalogue/nominal/"
  if (is.na(sub_dir)) return(NA_character_)
  paste0(path, sub_dir, cid, "/", cid, ".tsv.gz")
}

# one QTL locus for a dataset and gene (NULL, with a warning, when it cannot be drawn)
qtl_locus <- function(cid, gene_sym, study_lab, lead = NA_character_) {
  qtl_file <- nominal_file(cid, study_lab)
  lab <- qtl_map[match(cid, qtl_map$id_map), paste(study_label, tissue_cell_condition_label)]
  if (is.na(qtl_file)) { warning("No nominal QTL file handled for ", cid, " (cohort ", qtl_map$cohort[match(cid, qtl_map$id_map)], ") - panel skipped"); return(NULL) }
  if (!file.exists(qtl_file)) { warning("Nominal QTL file missing: ", qtl_file, " - panel skipped"); return(NULL) }
  cat("Reading:", qtl_file, "| gene", gene_sym, "\n")
  eqtl <- tryCatch({
    param <- GRanges(chr, IRanges(data_min, data_max))
    res   <- Rsamtools::scanTabix(Rsamtools::TabixFile(qtl_file), param = param)
    as.data.frame(Map(function(elt) read.csv(textConnection(elt), sep = "\t", header = FALSE), res)[[1]])
  }, error = function(e) { warning("Could not read ", qtl_file, ": ", e$message); NULL })
  if (is.null(eqtl) || !nrow(eqtl)) { warning("No QTL rows in region for ", cid, " - panel skipped"); return(NULL) }
  colnames(eqtl) <- c("variant", "r2", "pvalue", "molecular_trait_object_id", "molecular_trait_id", "maf",
                      "gene_id", "median_tpm", "beta", "se", "an", "ac", "chromosome", "position",
                      "ref", "alt", "type", "rsid")
  eqtl$gene_id <- gsub("\\.[0-9]*", "", eqtl$gene_id)
  eqtl <- merge(eqtl, gene, by.x = "gene_id", by.y = "gene", all.x = TRUE)
  eqtl <- eqtl[which(eqtl$gene_name == gene_sym | eqtl$gene_id == gene_sym), ]
  eqtl$MarkerName <- gsub("_", ":", eqtl$variant)
  eqtl$MarkerName <- sub("^(chr)?", "chr", eqtl$MarkerName)   # 2026-12-01: pQTL nominal files have no "chr" prefix
  eqtl$pvalue     <- as.numeric(eqtl$pvalue)
  eqtl$position   <- as.numeric(eqtl$position)
  eqtl$chr        <- as.numeric(chr)
  if (nrow(eqtl) < 2) { warning("Fewer than 2 QTL variants in region for gene ", gene_sym, " in ", cid, " - panel skipped"); return(NULL) }
  eqtl_df <- as.data.frame(eqtl[, c("chr", "position", "pvalue", "MarkerName")])
  colnames(eqtl_df)[3] <- "pval"
  eqtl_df$r2 <- r2_of(eqtl_df$MarkerName, paste("QTL", gene_sym))   # 2026-12-01: allele key (was position)
  eqtl_df$r2[allele_key(eqtl_df$MarkerName) %in% allele_key(index_snp_arg)] <- 1
  # 2026-12-01: "<ID>~proxy" = rule A proxy lead (the variant that linked the coloc to the signal)
  is_proxy <- !is.na(lead) && grepl("~proxy$", lead)
  lead <- sub("~proxy$", "", lead)
  # highlighted variant: the coloc QTL lead / proxy (from_map with qtl_leads), matched on the allele pair, else the lowest QTL P
  m <- if (is.na(lead)) NA_integer_ else match(allele_key(lead), allele_key(eqtl_df$MarkerName))
  if (!is.na(m)) {
    eqtl_index_snp <- eqtl_df$MarkerName[m]
    cat(if (is_proxy) "QTL proxy lead (rule A):" else "QTL lead SNP (coloc):", eqtl_index_snp,
        if (eqtl_index_snp != lead) paste0("(", lead, " in the coloc table)") else "", "\n")
  } else {
    if (!is.na(lead)) warning("coloc QTL lead ", lead, " not in the plotted QTL data for ", gene_sym, " in ", cid,
                              " - highlighting the lowest QTL P in the window instead")
    eqtl_index_snp <- eqtl_df$MarkerName[which.min(eqtl_df$pval)]
    cat("QTL lead SNP (lowest P in window):", eqtl_index_snp, "\n")
  }
  loc <- tryCatch(
    locus(data = eqtl_df, seqname = as.numeric(chr), xrange = c(plot_min, plot_max), chrom = "chr", pos = "position",
          p = "pval", labs = "MarkerName", LD = "r2", index_snp = eqtl_index_snp, ens_db = ens_db),
    error = function(e) { warning("Failed to create QTL locus: ", e$message); NULL })
  if (!is.null(loc)) {
    attr(loc, "panel_title") <- paste0(gene_sym, " | ", lab)
    # r2 of the coloc QTL lead with the GWAS index variant (from the same plink LD as the dot colours)
    if (!is.na(lead)) {
      lead_r2  <- if (identical(allele_key(lead), allele_key(index_snp_arg))) 1 else as.numeric(ld_by_key[allele_key(lead)])
      attr(loc, "lead_r2") <- lead_r2
      attr(loc, "lead_is_proxy") <- is_proxy
      cat(if (is_proxy) "QTL proxy r2 with GWAS index:" else "QTL lead r2 with GWAS index:", lead,
          ifelse(is.na(lead_r2), "NA (not in EUR LD data)", round(lead_r2, 3)), "\n")
    }
  }
  loc
}

eqtl_loci <- list()
if (from_map) {
  cids  <- strsplit(condition, ";", fixed = TRUE)[[1]]
  genes <- strsplit(gene_id, ";", fixed = TRUE)[[1]]
  if (length(cids) != length(genes)) stop("from_map: ", length(cids), " dataset IDs but ", length(genes), " genes")
  unknown <- setdiff(cids, qtl_map$id_map)
  if (length(unknown)) warning("dataset IDs not in the coloc map: ", paste(unknown, collapse = ", "))
  if (is.null(path)) stop("from_map needs qtl_path")
  if (!is.null(qtl_pp_h4) && length(qtl_pp_h4) != length(cids)) stop("from_map: ", length(qtl_pp_h4), " PP.H4 values for ", length(cids), " datasets")
  if (!is.null(qtl_leads) && length(qtl_leads) != length(cids)) stop("from_map: ", length(cids), " dataset IDs but ", length(qtl_leads), " QTL leads")
  for (k in seq_along(cids)) {
    loc <- qtl_locus(cids[k], genes[k], NA_character_, if (is.null(qtl_leads)) NA_character_ else qtl_leads[k])
    if (!is.null(loc)) {
      if (!is.null(qtl_pp_h4))
        attr(loc, "panel_title") <- paste0(attr(loc, "panel_title"), " | PP.H4 = ", qtl_pp_h4[k])
      if (!is.null(attr(loc, "lead_r2")))
        attr(loc, "panel_title") <- paste0(attr(loc, "panel_title"), if (isTRUE(attr(loc, "lead_is_proxy"))) " | proxy r2 = " else " | lead r2 = ",
                                           ifelse(is.na(attr(loc, "lead_r2")), "NA", formatC(attr(loc, "lead_r2"), format = "f", digits = 2)))
      eqtl_loci[[length(eqtl_loci) + 1]] <- loc
    }
  }
  cat("QTL panels drawn:", length(eqtl_loci), "of", length(cids), "\n")
  gene_id <- unique(genes)                                  # highlighted in the gene track
  # gene track (EnsDb v86): give coloc genes their coloc (gencode v39) symbol, matched by Ensembl ID, so they are highlighted
  if (!is.null(loc_gwas$TX) && nrow(loc_gwas$TX)) {
    for (g in gene_id) {
      ids <- gene_pos[g_chr == chr & (gene == g | gene_name == g), gene]
      hit <- loc_gwas$TX$gene_id %in% ids
      if (any(hit) && any(loc_gwas$TX$gene_name[hit] != g)) {
        cat("Gene track: ", paste(unique(loc_gwas$TX$gene_name[hit]), collapse = ","), " renamed to ", g, "\n", sep = "")
        loc_gwas$TX$gene_name[hit] <- g
        if ("symbol" %in% names(loc_gwas$TX)) loc_gwas$TX$symbol[hit] <- g
      }
      if (!any(hit) && !g %in% loc_gwas$TX$gene_name)
        warning("coloc gene ", g, " not in the gene track (not in EnsDb v86 or filtered biotype) - not drawn")
    }
  }
} else if (!is.null(study) && !is.null(condition) && !is.null(gene_id) && !is.null(path)) {
  condition_id <- qtl_map$id_map[which(qtl_map$tissue_cell_condition_label == condition & qtl_map$study_label == study & qtl_map$quant_method == "ge")]
  if (length(condition_id) != 1) stop("study + condition match ", length(condition_id), " datasets: ", paste(condition_id, collapse = ", "))
  cat("Loading eQTL data: study =", study, "| condition =", condition, "| gene =", gene_id, "\n")
  loc <- qtl_locus(condition_id, gene_id, study)
  if (!is.null(loc)) { attr(loc, "panel_title") <- paste0(gene_id, " | ", study, " | ", condition); eqtl_loci[[1]] <- loc }
}

# --- Plot ---
cat("Saving plot to:", output_pdf, "\n")

n_qtl_panels <- length(eqtl_loci)

gwas_title <- paste(toupper(pheno), "|", index_snp_arg)
# main_title <- if (!is.null(study) && !is.null(condition) && !is.null(gene_id)) {
#   paste0(toupper(pheno), " | ", index_snp_arg, " | ", gene_id, " | ", study, " | ", condition)
# } else {
#   paste0(toupper(pheno), " | ", index_snp_arg)
# }
main_title<-""

# lead variant label (user 2026-11-24: the label sat on top of the dots). locuszoomr passes extra arguments on to
# ggrepel::geom_text_repel, which only avoids the labelled point: so give the text a white halo, push it up into 25%
# extra y headroom, and draw a line from the label to the point. Used by every scatter panel (GWAS and QTL).
lead_label_args <- function(loc) {
  ymax <- max(loc$data[[loc$yvar]], na.rm = TRUE)
  list(labels = "index", ylim = c(0, 1.25 * ymax), nudge_y = 0.12 * ymax, min.segment.length = 0,
       bg.color = "white", bg.r = 0.15, max.overlaps = Inf, seed = 1)
}
scatter_lab <- function(loc) do.call(gg_scatter, c(list(loc), lead_label_args(loc)))

if (n_qtl_panels == 0) {
  # GWAS only
  pdf(output_pdf, height = 7, width = 9)
  print(do.call(locus_ggplot, c(list(loc_gwas, highlight = gene_id, highlight_col = "red"), lead_label_args(loc_gwas))) +
          ggtitle(gwas_title))
  dev.off()
} else {
  # Multi-panel: GWAS scatter + eQTL scatters + shared gene track
  p_gwas_leg <- scatter_lab(loc_gwas) +
    labs(title = gwas_title) +
    # one r2 legend: the LD colours are the fill scale; the colour scale is only the point border ("black"), so drop it
    guides(fill = guide_legend(title = expression(r^2), reverse = TRUE), colour = "none") +
    theme(legend.position = "right")

  # Extract shared r2 legend from GWAS panel, then strip legend from all scatter panels
  shared_legend <- get_legend(p_gwas_leg)

  p_gwas <- p_gwas_leg + theme(legend.position = "none")

  p_eqtl <- lapply(eqtl_loci, function(loc) {
    scatter_lab(loc) +
      labs(title = attr(loc, "panel_title")) +
      theme(legend.position = "none")
  })

  # version withouth gene highlighted
  # p_genes <- gg_genetracks(loc_gwas) +
  #   theme(legend.position = "none")

  # gene track: protein-coding genes + coloc genes only (lncRNAs, pseudogenes, snRNAs... crowd wide windows)
  loc_track <- loc_gwas
  if (!is.null(loc_track$TX) && nrow(loc_track$TX)) {
    keep_tx <- loc_track$TX$gene_biotype == "protein_coding" | loc_track$TX$gene_name %in% gene_id
    cat("Gene track:", sum(keep_tx), "of", nrow(loc_track$TX), "genes drawn (protein coding + coloc genes)\n")
    loc_track$TX <- loc_track$TX[keep_tx, ]
    if (!is.null(loc_track$EX)) loc_track$EX <- loc_track$EX[loc_track$EX$gene_id %in% loc_track$TX$gene_id]
  }

  p_genes <- gg_genetracks(loc_track, highlight = gene_id, highlight_col = "red") +
    theme(legend.position = "none")

  # Scale gene track height by the number of gene rows (computed as locuszoomr does when drawing)
  n_gene_rows <- tryCatch(
    max(locuszoomr:::mapRow(loc_track$TX, xlim = loc_track$xrange, cex.text = 0.7, text_pos = "top", blanks = "fill")$row),
    error = function(e) 3L)
  cat("Gene track rows:", n_gene_rows, "\n")
  genes_height <- max(1.5, 0.35 * n_gene_rows)

  # Stack: GWAS on top, then eQTL panels, gene track at bottom (all without legend)
  all_panels <- c(list(p_gwas), p_eqtl, list(p_genes))
  panel_heights <- c(rep(3, 1 + n_qtl_panels), genes_height)

  panels_stacked <- ggarrange(
    plotlist = all_panels,
    ncol     = 1,
    heights  = panel_heights,
    align    = "hv"
  )

  # Attach single legend to the right of the stacked panels
  panels_with_legend <- ggarrange(
    panels_stacked,
    as_ggplot(shared_legend),
    ncol   = 2,
    widths = c(10, 2)
  )

  output_pdf<-gsub(" ","_",output_pdf)
  output_pdf<-gsub("+","",output_pdf)
  output_pdf<-gsub("progenitor/precursor","progenitor_precursor",output_pdf)

  total_height <- 2 + sum(panel_heights)
  pdf(output_pdf, height = total_height, width = 11)
  print(
    annotate_figure(
      panels_with_legend,
      top = text_grob(main_title, face = "bold", size = 12)
    )
  )
  dev.off()
}

cat("Done.\n")
q("no")
