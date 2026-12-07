# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 62 - INDEPENDENT SIGNALS WITH vs WITHOUT AN EFFECTOR GENE NOMINATED
###
### Do the index variants that got an effector gene differ from those that did not, in MAF, imputation INFO,
### Neff rate, distance to the closest protein-coding TSS and |z|? Each feature twice:
###   all       nominated (any evidence) vs not nominated
###   coloc     nominated through colocalisation vs not nominated at all - variants nominated only through
###             other evidence (MR, exonic, ...) are left out of this comparison
### Wilcoxon tests; plus a logistic regression of nomination on MAF.
###
### Writes plots/paper_figures/Supplementary_Figure_lead_variants_maf_info_neff_by_effector_genes_nomination.png
###
### Fixed 2026-10-19 (previous version in the scratch copy): the TSS of + strand transcripts was assigned the
### whole start vector (recycled), so the TSS distances were wrong; the "coloc only" panels plotted the
### any-evidence grouping; variants with both coloc and non-coloc genes were dropped from them; ylim() removed
### INFO < 0.5 and Neff rate < 0.3 variants before the Wilcoxon tests; the z-score read all$pheno (partial
### match of `phenotype`) and was signed.
###
### 2026-12-01 (tracker H7): expected-output comments updated from the stage 3 re-run log (score fix + rule A; step 62
### added to stage 3 because rule A changes the gene list 673 -> 715; plots/tmp_logs_scorefix/rerun_coloc_score_fix_step62.Rout);
### chain B values kept in brackets / below. Pre-edit copy:
### scripts/deprecated/deprecated_step_62_evaluate_signals_linked_effector_genes_vs_not_linked_before_H7_comments_2026_12_01.R
###############################################################################################################

# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=6000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q yesterday R

library(data.table)
library(ggplot2)
library(ggpubr)
library(rtracklayer)
rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_tables <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/")
pheno <- c("ibd", "cd", "uc")

all <- fread(paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"))
dim(all)
# [1] 619 227

need <- c("MarkerName", "phenotype", "A2FREQ_CONTROLS_ibd_eur_tier_2", "rate_Neff_ibd_eur_tier_2",
          paste0("BETA_", pheno, "_eur_tier_2"), paste0("SE_", pheno, "_eur_tier_2"))
miss <- setdiff(need, names(all))
if (length(miss)) stop("joint table lacks ", paste(miss, collapse = ", "))
table(all$phenotype, useNA = "ifany")
#              CD   IBD_saturated IBD_unsaturated              UC 
#             115             114             293              97 
# (after the step 42 re-classification, chain B run 2026-11-19)

# chromosome and b38 position from MarkerName (chr<chr>:<pos>:<A1>:<A2>)
all[, c("chr_mn", "pos_mn") := tstrsplit(MarkerName, ":", fixed = TRUE, keep = 1:2)]
all[, pos_mn := as.integer(pos_mn)]

list_genes <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"))
dim(list_genes)
# [1] 714  68   (2026-12-02 run; 2026-12-01: 715 (rule A); was 673)


split_ids <- function(x) trimws(unlist(strsplit(x, ";", fixed = TRUE)))
vec <- split_ids(list_genes$independent_index_variants)
vec_coloc <- split_ids(list_genes$independent_index_variants[which(list_genes$coloc == 1)])


##############################################
# GROUPS

all[, effector_gene_nominated := as.integer(MarkerName %in% vec)]
# coloc: 1 nominated through coloc (whatever else), 0 not nominated at all, NA nominated only otherwise
all[, effector_gene_nominated_coloc := fifelse(MarkerName %in% vec_coloc, 1L,
                                       fifelse(effector_gene_nominated == 0L, 0L, NA_integer_))]
table(all$effector_gene_nominated)
#   0   1
# 273 346   (2026-12-02 run; stage 3 run 2026-12-01: 267 / 352; chain B 272 / 347)
table(all$effector_gene_nominated_coloc, useNA = "ifany")
#    0    1 <NA> 
#  273  308   38   (2026-12-02 run; stage 3 run 2026-12-01: 267 / 316 / 36; chain B 272 / 310 / 37)

##############################################
# FEATURES

# MAF in EUR tier 2 controls
all[, maf := pmin(A2FREQ_CONTROLS_ibd_eur_tier_2, 1 - A2FREQ_CONTROLS_ibd_eur_tier_2)]
summary(all$maf)
#     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
# 0.001065 0.121071 0.256088 0.251235 0.385752 0.498348 

summary(glm(effector_gene_nominated ~ maf, data = all, family = "binomial"))
# maf           1.6626     0.5456   3.047  0.00231 **   (2026-12-02 run; stage 3 run 2026-12-01: 1.6296, 0.5466, 2.981, 0.00287; chain B 1.6134, 0.5454, 2.958, 0.0031)

# imputation INFO, EUR tier 2, per phenotype
chrs <- sort(unique(as.integer(sub("^chr", "", all$chr_mn))))
info <- NULL
for (ph in pheno) {
  files <- sprintf("%spost_imputation/2022/analysis/metaanalysis/%s/%d_%s_meta_eur_tier_2_noGC_PCs_firthse_formatted_A2_effect_and_alternative_with_per_sample_rate_and_avgA2freq_withNeff.txt.gz",
                   path_gwas, ph, chrs, ph)
  m <- files[!file.exists(files)]
  if (length(m)) stop("missing ", paste(basename(m), collapse = ", "))
  tmp <- rbindlist(lapply(files, function(f) fread(f, header = TRUE)[MarkerName %in% all$MarkerName, .(MarkerName, INFO)]))
  setnames(tmp, "INFO", paste("INFO", ph, "eur_tier_2", sep = "_"))
  info <- if (is.null(info)) tmp else merge(info, tmp, by = "MarkerName", all = TRUE)
}
all <- merge(all, info, by = "MarkerName", all.x = TRUE)

# distance to the closest protein-coding TSS (GENCODE v44)
gtf <- rtracklayer::import(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz"))
tx <- as.data.table(gtf)[type == "transcript" & transcript_type == "protein_coding",
                         .(chr = as.character(seqnames), gene_name, tss = fifelse(strand == "+", start, end))]
rm(gtf)
dim(tx)
# [1] 89067     3

tx <- unique(tx)

closest <- rbindlist(lapply(seq_len(nrow(all)), function(i) {
  t <- tx[chr == all$chr_mn[i]]
  if (!nrow(t)) return(data.table(closest_gene_tss = NA_character_, closest_gene_tss_pos = NA_real_))
  d <- abs(t$tss - all$pos_mn[i])
  w <- d == min(d)
  data.table(closest_gene_tss = paste(unique(t$gene_name[w]), collapse = "|"), closest_gene_tss_pos = min(d))
}))
all[, c("closest_gene_tss", "closest_gene_tss_pos") := closest]

# |z| in the trait the signal was defined on (IBD for IBD_saturated / IBD_unsaturated)
all[, zscore := abs(BETA_ibd_eur_tier_2 / SE_ibd_eur_tier_2)]
all[phenotype == "CD", zscore := abs(BETA_cd_eur_tier_2 / SE_cd_eur_tier_2)]
all[phenotype == "UC", zscore := abs(BETA_uc_eur_tier_2 / SE_uc_eur_tier_2)]


##############################################
# PANELS: each feature, all vs coloc only

# coord_cartesian, not ylim(): ylim() drops the points outside the range before the Wilcoxon test
pair_panel <- function(y, ylab, title, ylims = NULL, log10 = FALSE) {
  mk <- function(grp, sub) {
    d <- all[!is.na(get(grp)) & !is.na(get(y))]
    d[, group := factor(get(grp), levels = c(0, 1), labels = c("not nominated", "nominated"))]
    p <- ggplot(d, aes(x = group, y = .data[[y]])) +
      geom_boxplot(outlier.size = 0.6) +
      stat_compare_means(comparisons = list(c("not nominated", "nominated")), method = "wilcox.test") +
      scale_x_discrete(labels = function(l) paste0(l, "\n(n = ", table(d$group)[l], ")")) +
      theme_bw() + labs(x = NULL, y = ylab, title = paste0(title, "\n", sub))
    # pseudo-log: log10 away from 0 but keeps a variant sitting on a TSS (distance 0); rank-based test unaffected
    if (log10) p <- p + scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                                           breaks = c(0, 1, 10, 100, 1e3, 1e4, 1e5, 1e6))
    if (!is.null(ylims)) p <- p + coord_cartesian(ylim = ylims)
    p
  }
  ggarrange(mk("effector_gene_nominated", "any evidence"),
            mk("effector_gene_nominated_coloc", "colocalisation only"))
}

p12  <- pair_panel("maf", "MAF (EUR controls)", "MAF of the lead variants")
p34  <- pair_panel("INFO_ibd_eur_tier_2", "INFO (IBD, EUR tier 2)", "Imputation INFO of the lead variants", ylims = c(0.5, 1.05))
p56  <- pair_panel("rate_Neff_ibd_eur_tier_2", "Neff rate (IBD, EUR tier 2)", "Neff rate of the lead variants", ylims = c(0.3, 1.05))
p78  <- pair_panel("closest_gene_tss_pos", "distance to closest TSS (bp)", "Distance to the closest protein-coding TSS", log10 = TRUE)
p910 <- pair_panel("zscore", "|z| (trait of the signal)", "Association |z| of the lead variants", log10 = TRUE)

p <- ggarrange(p12, p34, p56, p78, p910, ncol = 2, nrow = 3, labels = c("a", "b", "c", "d", "e"))

ggsave(
  paste0("~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_lead_variants_maf_info_neff_by_effector_genes_nomination.png"),
  p, width = 250, height = 200, dpi = 600, units = "mm", limitsize = TRUE, scale = 2
)

# the tests behind the panels, for the legend
tests <- rbindlist(lapply(c("maf", "INFO_ibd_eur_tier_2", "rate_Neff_ibd_eur_tier_2", "closest_gene_tss_pos", "zscore"), function(y)
  rbindlist(lapply(c("effector_gene_nominated", "effector_gene_nominated_coloc"), function(g) {
    d <- all[!is.na(get(g)) & !is.na(get(y))]
    data.table(feature = y, grouping = g, n_not = sum(d[[g]] == 0), n_nominated = sum(d[[g]] == 1),
               median_not = median(d[[y]][d[[g]] == 0]), median_nominated = median(d[[y]][d[[g]] == 1]),
               p_wilcox = wilcox.test(d[[y]] ~ d[[g]])$p.value)
  }))))
print(tests)
# 2026-12-02 run (route 2 fix; gene list 714); stage 3 run 2026-12-01 (score fix + rule A; gene list 715) values in brackets:
#                      feature                      grouping n_not n_nominated   median_not median_nominated     p_wilcox
#  1:                      maf       effector_gene_nominated   273         346 2.327407e-01     2.689092e-01 2.570091e-03   (2026-12-01: 267 / 352 / 2.311055e-01 / 2.689092e-01 / 3.215805e-03)
#  2:                      maf effector_gene_nominated_coloc   273         308 2.327407e-01     2.976987e-01 4.449917e-06   (2026-12-01: 267 / 316 / 2.311055e-01 / 2.976987e-01 / 7.336932e-06)
#  3:      INFO_ibd_eur_tier_2       effector_gene_nominated   273         346 9.906483e-01     9.939771e-01 1.448348e-08   (2026-12-01: 267 / 352 / 9.907674e-01 / 9.938600e-01 / 7.791191e-08)
#  4:      INFO_ibd_eur_tier_2 effector_gene_nominated_coloc   273         308 9.906483e-01     9.943264e-01 6.646364e-10   (2026-12-01: 267 / 316 / 9.907674e-01 / 9.943037e-01 / 5.304202e-09)
#  5: rate_Neff_ibd_eur_tier_2       effector_gene_nominated   273         346 1.000000e+00     1.000000e+00 1.606788e-01   (2026-12-01: 267 / 352 / 1.000000e+00 / 1.000000e+00 / 1.984454e-01)
#  6: rate_Neff_ibd_eur_tier_2 effector_gene_nominated_coloc   273         308 1.000000e+00     1.000000e+00 1.176077e-01   (2026-12-01: 267 / 316 / 1.000000e+00 / 1.000000e+00 / 1.623498e-01)
#  7:     closest_gene_tss_pos       effector_gene_nominated   273         346 2.419500e+04     1.095250e+04 3.105275e-08   (2026-12-01: 267 / 352 / 2.415800e+04 / 1.116300e+04 / 1.571949e-07)
#  8:     closest_gene_tss_pos effector_gene_nominated_coloc   273         308 2.419500e+04     1.116300e+04 1.466657e-07   (2026-12-01: 267 / 316 / 2.415800e+04 / 1.116300e+04 / 4.842713e-07)
#  9:                   zscore       effector_gene_nominated   273         346 6.284211e+00     7.096176e+00 1.672759e-06   (2026-12-01: 267 / 352 / 6.284211e+00 / 7.067825e+00 / 2.650646e-06)
# 10:                   zscore effector_gene_nominated_coloc   273         308 6.284211e+00     6.995098e+00 1.687200e-05   (2026-12-01: 267 / 316 / 6.284211e+00 / 6.987852e+00 / 1.759343e-05)
# chain B run 2026-11-19 (after the step 42 re-classification; |z| uses the new trait per signal):
#                      feature                      grouping n_not n_nominated   median_not median_nominated     p_wilcox
#  1:                      maf       effector_gene_nominated   272         347 2.319231e-01     2.686201e-01 3.617425e-03
#  2:                      maf effector_gene_nominated_coloc   272         310 2.319231e-01     2.976987e-01 6.818560e-06
#  3:      INFO_ibd_eur_tier_2       effector_gene_nominated   272         347 9.908708e-01     9.938614e-01 6.855433e-08
#  4:      INFO_ibd_eur_tier_2 effector_gene_nominated_coloc   272         310 9.908708e-01     9.943133e-01 4.741504e-09
#  5: rate_Neff_ibd_eur_tier_2       effector_gene_nominated   272         347 1.000000e+00     1.000000e+00 1.286110e-01
#  6: rate_Neff_ibd_eur_tier_2 effector_gene_nominated_coloc   272         310 1.000000e+00     1.000000e+00 9.653676e-02
#  7:     closest_gene_tss_pos       effector_gene_nominated   272         347 2.404550e+04     1.076700e+04 1.094818e-07
#  8:     closest_gene_tss_pos effector_gene_nominated_coloc   272         310 2.404550e+04     1.096750e+04 4.506506e-07
#  9:                   zscore       effector_gene_nominated   272         347 6.287736e+00     7.059701e+00 2.638915e-06
# 10:                   zscore effector_gene_nominated_coloc   272         310 6.287736e+00     6.973814e+00 1.935114e-05

q("no")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_stage3_step62.Rout
# signals with / without a nominated gene 346 / 273 (was 352 / 267); coloc-nominated 308 (was 316)
# P (with vs without; all / coloc): MAF 2.6e-3 / 4.4e-6; INFO 1.4e-8 / 6.6e-10; Neff 0.16 / 0.12; TSS distance 3.1e-8 / 1.5e-7;
# |z| 1.7e-6 / 1.7e-5. glm maf 1.66 (P 2.3e-3).
