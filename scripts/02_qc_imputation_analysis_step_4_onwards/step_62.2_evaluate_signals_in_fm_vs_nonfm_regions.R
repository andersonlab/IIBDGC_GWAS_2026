# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 62.2 - INDEPENDENT SIGNALS IN FINE-MAPPED vs NON-FINE-MAPPED REGIONS
###
### Splits the independent signals by whether their region was fine-mapped:
###   FM        updated_region with credible sets in the 2025 fine-mapping (reason_noCS == "."; region_fm_2025 "Y")
###   non-FM    every other region: filtered out before fine-mapping (classA / classC1, or not in the
###             reclassification file) or after it (classB purity / classC2) - same definition as step 41
### and compares the two on the features relevant to fine-mapping:
###   MAF, imputation INFO, Neff rate, |z|          Wilcoxon tests
###   effector gene nominated, any evidence         Fisher tests
###   effector gene nominated, prioritised          (coloc rank 1, MR or exonic)
### plus a logistic regression of each nomination on FM region, adjusted for MAF, INFO, Neff rate and |z|.
###
### Writes plots/paper_figures/Supplementary_Figure_lead_variants_fm_vs_nonfm_regions.png
###
### 2026-12-01 (tracker H7): expected-output comments updated from the stage 3 re-run log (score fix + rule A;
### plots/tmp_logs_scorefix/rerun_coloc_score_fix_step62_2.Rout); chain B values kept in brackets / below. Signals,
### classes, FM groups and the feature tests are unchanged; the nominations change (gene list 673 -> 715).
### Pre-edit copy: scripts/deprecated/deprecated_step_62.2_evaluate_signals_in_fm_vs_nonfm_regions_before_H7_comments_2026_12_01.R
###
### 2026-12-02 (user request): new panel g = LDSC partitioned h2 (no baseline) in FM vs non-FM IBD regions vs the rest
### of the genome, from step 47.3 (three annotations run jointly, no HLA; files
### <ldsc>/output/{ibd,cd,uc}.no_baseline_three_annotations.ibd_regions_fm_vs_nofm.files_version_april2025.results).
### Rows of each .results file are in --ref-ld-chr order: FM, non-FM, outside (checked by the row count).
### Bars = Prop. h2 (+-95% CI), black points = Prop. SNPs, label = enrichment (P). Panels a-f unchanged; the figure
### grows from 250 x 170 to 250 x 245 mm. Also writes plots/paper_tables/Source_data_h2_fm_vs_nonfm_regions.tsv.
### If a .results file is missing, panel g is skipped with a WARNING and the 6-panel figure is written (so the
### stage 3 chain does not stop). The stage 3 chain extracts this whole script: its step62_2 line range was updated.
### Pre-edit copy: scripts/deprecated/deprecated_step_62.2_evaluate_signals_in_fm_vs_nonfm_regions_before_h2_panel_2026_12_02.R
### Old figure: plots/deprecated_figures/Supplementary_Figure_lead_variants_fm_vs_nonfm_regions_before_h2_panel_2026_12_02.png
###############################################################################################################

# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=6000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q yesterday R

library(data.table)
library(ggplot2)
library(ggpubr)
rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_tables <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/")
path_fm <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/fine_mapping/")
pheno <- c("ibd", "cd", "uc")

all <- fread(paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"))
dim(all)
# [1] 619 227

need <- c("MarkerName", "phenotype", "updated_region", "A2FREQ_CONTROLS_ibd_eur_tier_2", "rate_Neff_ibd_eur_tier_2",
          paste0("BETA_", pheno, "_eur_tier_2"), paste0("SE_", pheno, "_eur_tier_2"))
miss <- setdiff(need, names(all))
if (length(miss)) stop("joint table lacks ", paste(miss, collapse = ", "))
table(all$phenotype, useNA = "ifany")
#              CD   IBD_saturated IBD_unsaturated              UC 
#             115             114             293              97 
# (after the step 42 re-classification, chain B run 2026-11-19)

list_genes <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"))
dim(list_genes)
# [1] 715  68   (rule A, 2026-12-01; was 673)

stopifnot(all(c("independent_index_variants", "mr", "exonic", "coloc_rank1") %in% names(list_genes)))
split_ids <- function(x) trimws(unlist(strsplit(x, ";", fixed = TRUE)))
vec <- split_ids(list_genes$independent_index_variants)
vec_prio <- split_ids(list_genes[mr == 1 | exonic == 1 | coloc_rank1 == 1, independent_index_variants])
# Note (2026-11-13): at the signal level this equals the "nominated" set (panel e = panel f, 347 signals; 352 after
# rule A, 2026-12-01): rank 1 is assigned within each signal, so every signal with a colocalising gene (305; 311 after
# rule A) also has a rank-1 gene. Rank 1 changes
# which genes a signal gets, not whether it gets one. Panel f kept as is (user decision).


##############################################
# GROUPS: FM vs non-FM region (as region_fm_2025 in step 41)

fm_reg <- fread(paste0(path_fm, "fine_mapping_region_reclassification.csv"))
fm_reg[region_label == "2_229716690_230796312", region_label := "2_229716690_231482974"]
table(fm_reg$reason_noCS)
#                                .              classA_no_significant
#                              170                                  1
#                    classB_purity classC1_nosignificant_after_filter
#                                1                                231
# classC2_significant_after_filter
#                               16

all[, fm_region := factor(fifelse(updated_region %in% fm_reg[reason_noCS == ".", region_label], "FM", "non-FM"),
                          levels = c("FM", "non-FM"))]
if ("region_fm_2025" %in% names(all)) print(table(all$fm_region, all$region_fm_2025, useNA = "ifany"))
#          N_filtered_out_postFM N_filtered_out_preFM   Y
#   FM                         0                    0 373
#   non-FM                    33                  213   0
table(all$fm_region)
#     FM non-FM
#    373    246


##############################################
# FEATURES

# MAF in EUR tier 2 controls
all[, maf := pmin(A2FREQ_CONTROLS_ibd_eur_tier_2, 1 - A2FREQ_CONTROLS_ibd_eur_tier_2)]

# imputation INFO, EUR tier 2, per phenotype (chromosomes from MarkerName, chr<chr>:<pos>:<A1>:<A2>)
chrs <- sort(unique(as.integer(sub("^chr", "", tstrsplit(all$MarkerName, ":", fixed = TRUE)[[1]]))))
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

# |z| in the trait the signal was defined on (IBD for IBD_saturated / IBD_unsaturated)
all[, zscore := abs(BETA_ibd_eur_tier_2 / SE_ibd_eur_tier_2)]
all[phenotype == "CD", zscore := abs(BETA_cd_eur_tier_2 / SE_cd_eur_tier_2)]
all[phenotype == "UC", zscore := abs(BETA_uc_eur_tier_2 / SE_uc_eur_tier_2)]

# effector genes
all[, effector_gene_nominated := as.integer(MarkerName %in% vec)]
all[, effector_gene_prioritised := as.integer(MarkerName %in% vec_prio)]
table(all$fm_region, all$effector_gene_nominated)
#            0   1
#   FM     174 199
#   non-FM  99 147
# (2026-12-02 run; 2026-12-01: FM 172 / 201, non-FM 95 / 151; chain B: FM 174 / 199, non-FM 98 / 148)
table(all$fm_region, all$effector_gene_prioritised)
#            0   1
#   FM     174 199
#   non-FM  99 147
# (2026-12-02 run; 2026-12-01: FM 172 / 201, non-FM 95 / 151; chain B: FM 174 / 199, non-FM 98 / 148)


##############################################
# PANELS

xlab_n <- function(d) function(l) paste0(l, "\n(n = ", table(d$fm_region)[l], ")")

# coord_cartesian, not ylim(): ylim() drops the points outside the range before the Wilcoxon test
box_panel <- function(y, ylab, title, ylims = NULL, log10 = FALSE) {
  d <- all[!is.na(get(y))]
  p <- ggplot(d, aes(x = fm_region, y = .data[[y]])) +
    geom_boxplot(outlier.size = 0.6) +
    stat_compare_means(comparisons = list(c("FM", "non-FM")), method = "wilcox.test") +
    scale_x_discrete(labels = xlab_n(d)) +
    theme_bw() + labs(x = NULL, y = ylab, title = title)
  if (log10) p <- p + scale_y_log10()
  if (!is.null(ylims)) p <- p + coord_cartesian(ylim = ylims)
  p
}

prop_panel <- function(g, title) {
  d <- all[!is.na(get(g))]
  s <- d[, .(n = .N, k = sum(get(g))), by = fm_region][, prop := k / n]
  pv <- fisher.test(table(d$fm_region, d[[g]]))$p.value
  ggplot(s, aes(x = fm_region, y = prop)) +
    geom_col(width = 0.6, fill = "grey60") +
    geom_text(aes(label = sprintf("%d / %d", k, n)), vjust = -0.4) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_x_discrete(labels = xlab_n(d)) +
    theme_bw() + labs(x = NULL, y = "signals with an effector gene", title = title,
                      subtitle = sprintf("Fisher p = %.2g", pv))
}

## g (2026-12-02): LDSC partitioned h2 from step 47.3, FM vs non-FM IBD regions vs outside
path_ldsc_out <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/output/")
h2_files <- setNames(paste0(path_ldsc_out, pheno, ".no_baseline_three_annotations.ibd_regions_fm_vs_nofm.files_version_april2025.results"), pheno)
h2_parts <- c("FM IBD regions", "non-FM IBD regions", "outside IBD regions")
p_h2 <- NULL
if (all(file.exists(h2_files))) {
  h2 <- rbindlist(lapply(pheno, function(ph) {
    r <- fread(h2_files[[ph]])
    if (nrow(r) != 3) stop(basename(h2_files[[ph]]), ": expected 3 rows (FM, non-FM, outside), found ", nrow(r))
    r[, .(pheno = toupper(ph), region = h2_parts, category = Category, prop_snps = Prop._SNPs,
          prop_h2 = Prop._h2, prop_h2_se = Prop._h2_std_error, enrichment = Enrichment,
          enrichment_se = Enrichment_std_error, enrichment_p = Enrichment_p)]
  }))
  h2[, `:=`(pheno = factor(pheno, levels = c("IBD", "CD", "UC")), region = factor(region, levels = h2_parts))]
  print(h2)
  # expected: Prop._h2 sums to ~1 per phenotype; FM regions carry more h2 than non-FM per SNP (enrichment)
  print(h2[, .(sum_prop_h2 = sum(prop_h2), sum_prop_snps = sum(prop_snps)), by = pheno])
  # first run 2026-12-02 (job 277661): sums 1.0000 (h2) / 0.9999 (SNPs) for IBD, CD, UC.
  #           Prop. SNPs   Prop. h2 (SE) IBD / CD / UC                   enrichment IBD / CD / UC (P)
  # FM        0.095        0.556 (0.016) / 0.524 (0.020) / 0.522 (0.018) 5.84 / 5.50 / 5.48 (1e-38 / 2e-31 / 2e-34)
  # non-FM    0.118        0.228 (0.011) / 0.235 (0.012) / 0.241 (0.012) 1.93 / 2.00 / 2.04 (8e-24 / 6e-21 / 2e-21)
  # outside   0.787        0.216 (0.012) / 0.241 (0.015) / 0.237 (0.014) 0.27 / 0.31 / 0.30 (1e-54 / 2e-47 / 2e-49)
  # (2026-12-02 second run: y axis capped at 90% - was 120%, empty space above the bars; values unchanged)
  fwrite(h2, "~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_h2_fm_vs_nonfm_regions.tsv", sep = "\t")
  p_h2 <- ggplot(h2, aes(x = region, y = prop_h2, fill = region)) +
    geom_col(width = 0.65, colour = "black") +
    geom_errorbar(aes(ymin = pmax(0, prop_h2 - 1.96 * prop_h2_se), ymax = prop_h2 + 1.96 * prop_h2_se), width = 0.2) +
    geom_point(aes(y = prop_snps, shape = "proportion of variants"), size = 2.5, colour = "black", fill = "white") +
    geom_text(aes(y = pmin(0.85, prop_h2 + 1.96 * prop_h2_se + 0.06),
                  label = sprintf("enrichment %.1f\n(P = %.2g)", enrichment, enrichment_p)), size = 3) +
    facet_grid(. ~ pheno) +
    scale_fill_manual(values = c("FM IBD regions" = "#4477AA", "non-FM IBD regions" = "#EE6677",
                                 "outside IBD regions" = "grey80"), guide = "none") +
    scale_shape_manual(values = c("proportion of variants" = 23), name = NULL) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 0.9), breaks = seq(0, 0.75, 0.25)) +
    scale_x_discrete(labels = function(l) sub(" IBD", "\nIBD", l)) +
    theme_bw() + theme(legend.position = "bottom") +
    labs(x = NULL, y = "proportion of SNP heritability (LDSC, no HLA)",
         title = "Heritability in fine-mapped vs non-fine-mapped IBD regions (LDSC partitioned h2)")
} else {
  warning("PANEL g SKIPPED - step 47.3 LDSC results missing: ", paste(basename(h2_files[!file.exists(h2_files)]), collapse = ", "))
}

p_top <- ggarrange(
  box_panel("maf", "MAF (EUR controls)", "MAF of the lead variants"),
  box_panel("INFO_ibd_eur_tier_2", "INFO (IBD, EUR tier 2)", "Imputation INFO of the lead variants", ylims = c(0.5, 1.05)),
  box_panel("rate_Neff_ibd_eur_tier_2", "Neff rate (IBD, EUR tier 2)", "Neff rate of the lead variants", ylims = c(0.3, 1.05)),
  box_panel("zscore", "|z| (trait of the signal)", "Association |z| of the lead variants", log10 = TRUE),
  prop_panel("effector_gene_nominated", "Effector gene nominated\n(any evidence)"),
  prop_panel("effector_gene_prioritised", "Effector gene prioritised\n(coloc rank 1, MR or exonic)"),
  ncol = 3, nrow = 2, labels = c("a", "b", "c", "d", "e", "f"))
if (is.null(p_h2)) {
  p <- p_top; fig_height <- 170
} else {
  p <- ggarrange(p_top, p_h2, ncol = 1, nrow = 2, heights = c(2, 1.1), labels = c("", "g"))
  fig_height <- 245
}

ggsave(
  paste0("~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_lead_variants_fm_vs_nonfm_regions.png"),
  p, width = 250, height = fig_height, dpi = 600, units = "mm", limitsize = TRUE, scale = 1.5
)

# the tests behind the panels, for the legend
tests <- rbind(
  rbindlist(lapply(c("maf", "INFO_ibd_eur_tier_2", "rate_Neff_ibd_eur_tier_2", "zscore"), function(y) {
    d <- all[!is.na(get(y))]
    data.table(feature = y, n_fm = d[fm_region == "FM", .N], n_nonfm = d[fm_region == "non-FM", .N],
               fm = median(d[fm_region == "FM"][[y]]), nonfm = median(d[fm_region == "non-FM"][[y]]),
               test = "wilcox (medians)", p = wilcox.test(d[[y]] ~ d$fm_region)$p.value)
  })),
  rbindlist(lapply(c("effector_gene_nominated", "effector_gene_prioritised"), function(g) {
    data.table(feature = g, n_fm = all[fm_region == "FM", .N], n_nonfm = all[fm_region == "non-FM", .N],
               fm = all[fm_region == "FM", mean(get(g))], nonfm = all[fm_region == "non-FM", mean(get(g))],
               test = "fisher (proportions)", p = fisher.test(table(all$fm_region, all[[g]]))$p.value)
  })))
print(tests)
# 2026-12-02 run, route 2 fix (medians for the features, proportions for the nominations; 2026-12-01: rows 5-6 0.5388740 vs 0.6138211, p 6.858184e-02):
#                      feature  n_fm n_nonfm        fm     nonfm
# 1:                       maf   373     246 0.2573529 0.2506006
# 2:       INFO_ibd_eur_tier_2   373     246 0.9929911 0.9919270
# 3:  rate_Neff_ibd_eur_tier_2   373     246 1.0000000 1.0000000
# 4:                    zscore   373     246 7.8604651 6.0656436
# 5:   effector_gene_nominated   373     246 0.5335121 0.5975610
# 6: effector_gene_prioritised   373     246 0.5335121 0.5975610
#                    test            p
# 1:     wilcox (medians) 7.362087e-01
# 2:     wilcox (medians) 6.554330e-03
# 3:     wilcox (medians) 2.374033e-01
# 4:     wilcox (medians) 9.750818e-29
# 5: fisher (proportions) 1.364605e-01
# 6: fisher (proportions) 1.364605e-01
# (chain B 2026-11-19: nominated / prioritised 0.5335121 vs 0.6016260, fisher p 9.860457e-02; rows 1-4 identical)

# is the difference in nomination explained by MAF, INFO, Neff rate and |z|?
for (g in c("effector_gene_nominated", "effector_gene_prioritised")) {
  cat("\n", g, "\n")
  print(summary(glm(as.formula(paste(g, "~ fm_region + maf + INFO_ibd_eur_tier_2 + rate_Neff_ibd_eur_tier_2 + log10(zscore)")),
                    data = all, family = "binomial"))$coefficients)
}
# 2026-12-02 run, route 2 fix (identical for both; 2026-12-01: fm_regionnon-FM 0.8154260, SE 0.1944406, P 2.744367e-05):
#                             Estimate Std. Error   z value     Pr(>|z|)
# (Intercept)              -32.4913140  7.3438980 -4.424260 9.677343e-06
# fm_regionnon-FM            0.7788500  0.1942889  4.008721 6.104841e-05
# maf                        0.9627533  0.5856493  1.643908 1.001953e-01
# INFO_ibd_eur_tier_2       32.1450911  7.6212997  4.217796 2.467013e-05
# rate_Neff_ibd_eur_tier_2  -2.6685714  1.0579725 -2.522345 1.165754e-02
# log10(zscore)              3.4343323  0.6657164  5.158852 2.484683e-07
# (chain B 2026-11-19: fm_regionnon-FM 0.7911770, SE 0.1940224, P 4.547144e-05)

# q("no")
