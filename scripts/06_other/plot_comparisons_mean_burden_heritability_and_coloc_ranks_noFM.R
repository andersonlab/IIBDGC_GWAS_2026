# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### SUPPLEMENTARY FIGURES: EXOME BURDEN HERITABILITY OF EFFECTOR GENE SETS vs RANDOM NEARBY GENES
###
### Mean burden r2 of a gene set vs random sets of nearby genes (1e6 sets per gene set and phenotype, written by
### step 53 with other/burden_heritability_enrichment_no_filter_with_exclussion_list.R; NOD2 is excluded from target
### and background genes). P = (1 + #null >= observed) / (1 + #null). Each set is compared with its null sets only,
### not with the other sets.
###
### Writes
###   plots/paper_figures/Supplementary_Figure_burden_heritability_tissue_zscore_allgenes_rank.png (Figure 6.1)
###     a genes_coloc_rank1_mr_exo, b genes_closest, c genes_coloc, d genes_coloc_rank1
###   plots/paper_figures/Supplementary_Figure_burden_heritability_coloc_signal_types.png (Figure 6.2)
###     a sole + tied, b multiple all, c multiple rank 1, d multiple not rank 1
###   plots/paper_figures/Supplementary_Figure_burden_heritability_coloc_rank1_multigene.png
###   plots/paper_tables/Source_data_burden_heritability_gene_sets_permutation.tsv
###   plots/paper_tables/Source_data_coloc_signal_gene_scores_pooled.tsv (pooled coloc scores and signal types, read
###     by test_otar_enrichment_coloc_signal_types_vs_nearby_genes.R and test_otar_support_coloc_rank1_vs_not_rank1.R)
###
### Changes (2026-11-10, user): the within-signal tests were removed (rank agreement test, paired rank 1 vs other
### coloc genes test, score-shuffle test, their pooled step 53 versions and the score-gap strata; judged not powered).
### The previous version, with those tests and their recorded results, is
### scripts/deprecated/deprecated_plot_comparisons_mean_burden_heritability_and_coloc_ranks_noFM_with_within_signal_tests.R
### Their tables in plots/paper_tables/ are no longer written by this script (left in place):
###   Source_data_burden_heritability_vs_coloc_zscore_rank_tests.tsv, ..._coloc_rank1_vs_others_{tests,per_signal}.tsv,
###   ..._coloc_rank1_score_shuffle_tests.tsv, ..._coloc_rank1_pooled_rank_{tests,per_signal}.tsv,
###   ..._coloc_rank1_score_gap_tests.tsv
### Also 2026-11-10: Figure 6.1 without old panel e (genes_coloc_not_rank1); Figure 6.2 panel titles and order.
### Faster re-draw of Figures 6.1 / 6.2 only: replot_burden_heritability_coloc_signal_types.R (bsub in step 53)
###############################################################################################################

# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=16000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R

library(data.table)
library(ggplot2)
library(ggpubr)

rm(list = ls())

pheno <- c("ibd", "cd", "uc")
path_gwas <- "/path/to/ibdgwas/IIBDGC/"


#################################################################################################################
### POOLED COLOC SCORES AND SIGNAL TYPES (export only; same pooled ranking as step 53 / S9)
### Score of a (signal, gene) pair = max tissue-heritability z-score over its colocalising QTL datasets, pooled over
### the three coloc matrices. Rank 1 = top score of the signal (ties: all tied genes). Signal type: sole (1 coloc
### gene), tied (all coloc genes share the top score), ranked (>= 2 coloc genes with different scores); gap = top
### score - best other score at ranked signals.

# final independent signals (step 60 input)
all <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz"),
             select = c("MarkerName", "phenotype"))
dim(all)
# [1] 619   2

zs_all <- list()
for (ph in pheno) {
  zs <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_", ph, "_zscore_genes_tissue_noFM.tsv.gz"),
              select = c("IIBDGC_GWAS_index_variant", "gene_name", "score"))
  setnames(zs, "IIBDGC_GWAS_index_variant", "signal")
  zs_all[[ph]] <- zs[signal %in% all$MarkerName, .(score = max(score)), by = .(signal, gene_name)]
}
pooled <- rbindlist(zs_all)[, .(score = max(score)), by = .(signal, gene_name)]
pooled[, top := score == max(score), by = signal]
cat(sprintf("\npooled ranking: %d signals, %d (signal, gene) pairs, %d rank 1 pairs (step 53: 305 signals, 651 pairs, 321 rank 1)\n",
            uniqueN(pooled$signal), nrow(pooled), sum(pooled$top)))

gap_tab <- pooled[, .(gap = if (any(!top)) max(score) - max(score[!top]) else NA_real_,
                      n_coloc = .N, n_rank1 = sum(top)), by = signal]
gap_tab[, signal_type := fcase(n_coloc == 1, "sole", n_rank1 == n_coloc, "tied", default = "ranked")]
cat("\nsignal types (pooled ranking):\n"); print(gap_tab[, .N, keyby = signal_type])
# 2026-11-05: 153 ranked signals (69 with gap >= 1)
fwrite(merge(pooled, gap_tab, by = "signal"), "~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_coloc_signal_gene_scores_pooled.tsv", sep = "\t")


#################################################################################################################
### PANELS A-E: MEAN BURDEN HERITABILITY r2 OF GENE SETS vs RANDOM NEARBY GENES
### (data generated in ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_53_combine_all_effector_gene_evidence_noFM.R)

gene_sets <- c(
  "genes_coloc", "genes_coloc_no_coding",
  "genes_coloc_rank1", "genes_coloc_rank1_no_coding",
  "genes_coloc_not_rank1", "genes_coloc_rank1_multigene",
  "genes_coloc_sole", "genes_coloc_tied", "genes_coloc_ranked_top", "genes_coloc_ranked_all",
  "genes_coloc_ranked_top_gap_ge1", "genes_coloc_ranked_top_gap_lt1", "genes_coloc_sole_tied",
  "genes_closest", "genes_closest_no_coding",
  "genes_closest_coloc_signals", "genes_closest_no_coloc_signals_no_coding",
  "genes_closest_no_coloc_signals", "genes_closest_coloc_signals_no_coding",
  "genes_otar_gentropy_0.8", "genes_otar_gentropy_0.5",
  "genes_coloc_score_0.8", "genes_coloc_score_0.7", "genes_coloc_score_0.6", "genes_coloc_score_0.5",
  "genes_coloc_mr_exo", "genes_coloc_rank1_mr_exo"
)

# NOD2 excluded from target and background genes
perm <- rbindlist(lapply(pheno, function(ph) rbindlist(lapply(gene_sets, function(gs) {
  tmp <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/test/", gs, "_", ph, "_nod2_exclussion_list_output"))
  tmp[, `:=`(pheno = ph, group = gs)]
}))))
perm[, group := factor(group, levels = gene_sets)]

obs <- perm[permutate == "Target_genes", .(pheno, group, mean_r2)]
stopifnot(!anyDuplicated(obs[, .(pheno, group)]), nrow(obs) == length(pheno) * length(gene_sets))
null <- perm[permutate != "Target_genes"]
rm(perm)

pvals <- null[obs, on = .(pheno, group),
              .(mean_r2 = i.mean_r2, n_null = .N, n_ge = sum(x.mean_r2 >= i.mean_r2, na.rm = TRUE)), by = .EACHI]
pvals[, pvalue := (1 + n_ge) / (1 + n_null)]
pvals[, pvalue_label := fifelse(n_ge == 0, sprintf("P < %s", formatC(1 / n_null, format = "e", digits = 0)),
                                sprintf("P = %s", formatC(pvalue, format = "e", digits = 1)))]
print(pvals[order(group, pheno)])
#      pheno                                    group      mean_r2  n_null  n_ge
#     <char>                                   <fctr>        <num>   <int> <int>
#  1:     cd                              genes_coloc 3.186970e-06 1000000   967
#  2:    ibd                              genes_coloc 3.099566e-06 1000000    41
#  3:     uc                              genes_coloc 2.719121e-06 1000000 41740
#  4:     cd                    genes_coloc_no_coding 3.190930e-06 1000000  2415
#  5:    ibd                    genes_coloc_no_coding 3.024189e-06 1000000   191
#  6:     uc                    genes_coloc_no_coding 2.724311e-06 1000000 54595
#  7:     cd                        genes_coloc_rank1 3.564358e-06 1000000   855
#  8:    ibd                        genes_coloc_rank1 3.323543e-06 1000000   189
#  9:     uc                        genes_coloc_rank1 2.964936e-06 1000000 22361
# 10:     cd              genes_coloc_rank1_no_coding 3.523566e-06 1000000  2161
# 11:    ibd              genes_coloc_rank1_no_coding 3.116505e-06 1000000  2462
# 12:     uc              genes_coloc_rank1_no_coding 2.813481e-06 1000000 81683
# 13:     cd                            genes_closest 4.054981e-06 1000000     0
# 14:    ibd                            genes_closest 3.888947e-06 1000000     0
# 15:     uc                            genes_closest 3.634731e-06 1000000     0
# 16:     cd                  genes_closest_no_coding 3.957470e-06 1000000     0
# 17:    ibd                  genes_closest_no_coding 3.573849e-06 1000000     0
# 18:     uc                  genes_closest_no_coding 3.412863e-06 1000000     1
# 19:     cd              genes_closest_coloc_signals 3.858040e-06 1000000    22
# 20:    ibd              genes_closest_coloc_signals 3.366001e-06 1000000    29
# 21:     uc              genes_closest_coloc_signals 2.966588e-06 1000000 14850
# 22:     cd genes_closest_no_coloc_signals_no_coding 4.049992e-06 1000000    11
# 23:    ibd genes_closest_no_coloc_signals_no_coding 3.826907e-06 1000000    13
# 24:     uc genes_closest_no_coloc_signals_no_coding 3.877969e-06 1000000     4
# 25:     cd           genes_closest_no_coloc_signals 4.244627e-06 1000000     0
# 26:    ibd           genes_closest_no_coloc_signals 4.402908e-06 1000000     0
# 27:     uc           genes_closest_no_coloc_signals 4.314443e-06 1000000     0
# 28:     cd    genes_closest_coloc_signals_no_coding 3.863657e-06 1000000    76
# 29:    ibd    genes_closest_coloc_signals_no_coding 3.321750e-06 1000000   135
# 30:     uc    genes_closest_coloc_signals_no_coding 2.960677e-06 1000000 22188
# 31:     cd                  genes_otar_gentropy_0.8 4.784544e-06 1000000    16
# 32:    ibd                  genes_otar_gentropy_0.8 5.542452e-06 1000000     0
# 33:     uc                  genes_otar_gentropy_0.8 4.546441e-06 1000000     0
# 34:     cd                  genes_otar_gentropy_0.5 4.430089e-06 1000000     2
# 35:    ibd                  genes_otar_gentropy_0.5 4.005048e-06 1000000     0
# 36:     uc                  genes_otar_gentropy_0.5 4.501376e-06 1000000     0
# 37:     cd                    genes_coloc_score_0.8 3.674945e-06 1000000   833
# 38:    ibd                    genes_coloc_score_0.8 3.272014e-06 1000000   929
# 39:     uc                    genes_coloc_score_0.8 2.775264e-06 1000000 75736
# 40:     cd                    genes_coloc_score_0.7 3.424260e-06 1000000  1254
# 41:    ibd                    genes_coloc_score_0.7 3.262788e-06 1000000    36
# 42:     uc                    genes_coloc_score_0.7 2.959094e-06 1000000  5920
# 43:     cd                    genes_coloc_score_0.6 3.220714e-06 1000000  1538
# 44:    ibd                    genes_coloc_score_0.6 3.157279e-06 1000000    32
# 45:     uc                    genes_coloc_score_0.6 3.000988e-06 1000000  2290
# 46:     cd                    genes_coloc_score_0.5 3.159990e-06 1000000  2251
# 47:    ibd                    genes_coloc_score_0.5 3.039428e-06 1000000   113
# 48:     uc                    genes_coloc_score_0.5 2.889332e-06 1000000  6626
# 49:     cd                       genes_coloc_mr_exo 3.512402e-06 1000000     2
# 50:    ibd                       genes_coloc_mr_exo 3.622633e-06 1000000     0
# 51:     uc                       genes_coloc_mr_exo 3.168457e-06 1000000    58
# 52:     cd                 genes_coloc_rank1_mr_exo 4.041146e-06 1000000     1
# 53:    ibd                 genes_coloc_rank1_mr_exo 4.137368e-06 1000000     0
# 54:     uc                 genes_coloc_rank1_mr_exo 3.615053e-06 1000000     6
#      pheno                                    group      mean_r2  n_null  n_ge
#           pvalue pvalue_label
#            <num>       <char>
#  1: 9.679990e-04  P = 9.7e-04
#  2: 4.199996e-05  P = 4.2e-05
#  3: 4.174096e-02  P = 4.2e-02
#  4: 2.415998e-03  P = 2.4e-03
#  5: 1.919998e-04  P = 1.9e-04
#  6: 5.459595e-02  P = 5.5e-02
#  7: 8.559991e-04  P = 8.6e-04
#  8: 1.899998e-04  P = 1.9e-04
#  9: 2.236198e-02  P = 2.2e-02
# 10: 2.161998e-03  P = 2.2e-03
# 11: 2.462998e-03  P = 2.5e-03
# 12: 8.168392e-02  P = 8.2e-02
# 13: 9.999990e-07    P < 1e-06
# 14: 9.999990e-07    P < 1e-06
# 15: 9.999990e-07    P < 1e-06
# 16: 9.999990e-07    P < 1e-06
# 17: 9.999990e-07    P < 1e-06
# 18: 1.999998e-06  P = 2.0e-06
# 19: 2.299998e-05  P = 2.3e-05
# 20: 2.999997e-05  P = 3.0e-05
# 21: 1.485099e-02  P = 1.5e-02
# 22: 1.199999e-05  P = 1.2e-05
# 23: 1.399999e-05  P = 1.4e-05
# 24: 4.999995e-06  P = 5.0e-06
# 25: 9.999990e-07    P < 1e-06
# 26: 9.999990e-07    P < 1e-06
# 27: 9.999990e-07    P < 1e-06
# 28: 7.699992e-05  P = 7.7e-05
# 29: 1.359999e-04  P = 1.4e-04
# 30: 2.218898e-02  P = 2.2e-02
# 31: 1.699998e-05  P = 1.7e-05
# 32: 9.999990e-07    P < 1e-06
# 33: 9.999990e-07    P < 1e-06
# 34: 2.999997e-06  P = 3.0e-06
# 35: 9.999990e-07    P < 1e-06
# 36: 9.999990e-07    P < 1e-06
# 37: 8.339992e-04  P = 8.3e-04
# 38: 9.299991e-04  P = 9.3e-04
# 39: 7.573692e-02  P = 7.6e-02
# 40: 1.254999e-03  P = 1.3e-03
# 41: 3.699996e-05  P = 3.7e-05
# 42: 5.920994e-03  P = 5.9e-03
# 43: 1.538998e-03  P = 1.5e-03
# 44: 3.299997e-05  P = 3.3e-05
# 45: 2.290998e-03  P = 2.3e-03
# 46: 2.251998e-03  P = 2.3e-03
# 47: 1.139999e-04  P = 1.1e-04
# 48: 6.626993e-03  P = 6.6e-03
# 49: 2.999997e-06  P = 3.0e-06
# 50: 9.999990e-07    P < 1e-06
# 51: 5.899994e-05  P = 5.9e-05
# 52: 1.999998e-06  P = 2.0e-06
# 53: 9.999990e-07    P < 1e-06
# 54: 6.999993e-06  P = 7.0e-06
#           pvalue pvalue_label
# (output above is from 2026-11-04, before genes_coloc_not_rank1 and genes_coloc_rank1_multigene were added; add
# their rows after the next run)

fwrite(pvals, "~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_burden_heritability_gene_sets_permutation.tsv", sep = "\t")

# 2026-11-10 (user): panel e (genes_coloc_not_rank1) removed from this figure; it is panel c of
# Supplementary_Figure_burden_heritability_coloc_signal_types.png. x axis now set from panels a-d only
plot_groups <- c("genes_coloc_rank1_mr_exo", "genes_closest", "genes_coloc", "genes_coloc_rank1")
x_range <- range(c(null[group %in% plot_groups]$mean_r2, obs[group %in% plot_groups]$mean_r2), na.rm = TRUE)

panel_plots <- lapply(plot_groups, function(grp) {
  ggplot(null[group == grp], aes(x = mean_r2)) +
    geom_histogram(bins = 50, color = "black", fill = "white") +
    geom_vline(data = pvals[group == grp], aes(xintercept = mean_r2),
               linetype = "dotted", color = "blue", linewidth = 1.5) +
    geom_text(data = pvals[group == grp], aes(x = Inf, y = Inf, label = pvalue_label), hjust = 1.1, vjust = 1.5) +
    facet_grid(~ pheno) +
    coord_cartesian(xlim = x_range) +
    ggtitle(grp) +
    labs(y = "random gene sets") +
    theme_bw()
})
names(panel_plots) <- plot_groups


#################################################################################################################
### COMBINE AND SAVE

p <- ggarrange(panel_plots[["genes_coloc_rank1_mr_exo"]], panel_plots[["genes_closest"]],
               panel_plots[["genes_coloc"]], panel_plots[["genes_coloc_rank1"]],
               nrow = 4, labels = c("a", "b", "c", "d"))

ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_burden_heritability_tissue_zscore_allgenes_rank.png",
  p, width = 180, height = 146, dpi = 400, units = "mm", limitsize = TRUE, scale = 2, bg = "white"
)


#################################################################################################################
### RANK 1 AT MULTI-GENE SIGNALS (2026-11-05)
### a: genes_coloc_rank1 (all signals, incl. ~half single-coloc-gene signals where rank 1 is the only candidate)
### b: genes_coloc_rank1_multigene (rank 1 at signals with >= 2 coloc genes, step 53 definition: the signals that
###    contribute to genes_coloc_not_rank1; the other coloc genes need not have burden data)
### c: genes_coloc_not_rank1 (the other coloc genes of those signals)
### Each set vs random nearby genes, as the panels above; same x axis across the three. b and c are not a paired
### comparison

plot_groups_multi <- c("genes_coloc_rank1", "genes_coloc_rank1_multigene", "genes_coloc_not_rank1")
x_range_multi <- range(c(null[group %in% plot_groups_multi]$mean_r2, obs[group %in% plot_groups_multi]$mean_r2), na.rm = TRUE)
panel_multi <- lapply(plot_groups_multi, function(grp) {
  ggplot(null[group == grp], aes(x = mean_r2)) +
    geom_histogram(bins = 50, color = "black", fill = "white") +
    geom_vline(data = pvals[group == grp], aes(xintercept = mean_r2),
               linetype = "dotted", color = "blue", linewidth = 1.5) +
    geom_text(data = pvals[group == grp], aes(x = Inf, y = Inf, label = pvalue_label), hjust = 1.1, vjust = 1.5) +
    facet_grid(~ pheno) +
    coord_cartesian(xlim = x_range_multi) +
    ggtitle(grp) +
    labs(y = "random gene sets") +
    theme_bw()
})
p_multi <- ggarrange(plotlist = panel_multi, nrow = 3, labels = c("a", "b", "c"))
ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_burden_heritability_coloc_rank1_multigene.png",
  p_multi, width = 180, height = 110, dpi = 400, units = "mm", limitsize = TRUE, scale = 2, bg = "white"
)


#################################################################################################################
### COLOC GENES BY SIGNAL TYPE (2026-11-06; step 53 block "lists of coloc genes by signal type")
### a: sole (only coloc gene of the signal); b: tied (all coloc genes share the top score; 6-8 pairs, some without
### burden data, so noisy); c: ranked top (top-score gene at signals with >= 2 coloc genes and different scores);
### d: ranked all (all coloc genes of those signals). Ranked other = genes_coloc_not_rank1 (panel e of the main
### figure); ranked top by score gap (>= 1 / < 1 z) in the gene-set table only. Each set vs random nearby genes, as
### above; not a comparison between sets (OTAR equivalent: test_otar_enrichment_coloc_signal_types_vs_nearby_genes.R)

# 2026-11-06 (user): sole and tied combined in the figure (no choice made by the score at either); separate rows
# stay in the gene-set table. Panels now: a sole + tied, b ranked top, c ranked all
# 2026-11-06 (user): ranked no top added as its own row = genes_coloc_not_rank1 (coloc genes that are neither sole,
# tied nor ranked top; step 53: ranked_all minus ranked_top = genes_coloc_not_rank1, permutations already run).
# Panels now: a sole + tied, b ranked top, c ranked not top, d ranked all
# 2026-11-10 (user): panel order a sole + tied, b multiple all, c multiple rank 1, d multiple not rank 1 (b = c + d)
plot_groups_type <- c("genes_coloc_sole_tied", "genes_coloc_ranked_all", "genes_coloc_ranked_top", "genes_coloc_not_rank1")
# 2026-11-10 (user): panel b retitled genes_coloc_multiple_rank_1 (was genes_coloc_ranked_top), panel c retitled
# genes_coloc_multiple_ranked_no_rank_1 (was genes_coloc_ranked_not_top), panel d retitled genes_coloc_multiple_all
# (was genes_coloc_ranked_all); titles only, gene sets unchanged
type_titles <- c(genes_coloc_sole_tied = "genes_coloc_sole_tied", genes_coloc_ranked_top = "genes_coloc_multiple_rank_1",
                 genes_coloc_not_rank1 = "genes_coloc_multiple_ranked_no_rank_1", genes_coloc_ranked_all = "genes_coloc_multiple_all")
print(pvals[group %in% c(plot_groups_type, "genes_coloc_sole", "genes_coloc_tied", "genes_coloc_not_rank1", "genes_coloc_ranked_top_gap_ge1", "genes_coloc_ranked_top_gap_lt1"),
            .(pheno, group, mean_r2, pvalue)][order(group, pheno)])
# run 2026-11-06 (1e6 permutations; mean r2 x 1e-6 ibd / cd / uc, P):
#   sole          3.52 / 3.40 / 3.37   P 6.9e-04 / 0.019 / 0.018
#   tied          2.34 / 3.52 / 4.58   P 0.31 / 0.065 / 0.021 (6-8 pairs, noisy)
#   sole + tied   3.47 / 3.41 / 3.42   P 6.3e-04 / 0.015 / 0.010 (added 2026-11-06, figure panel a)
#   rank 1        3.32 / 3.56 / 2.96   P 1.9e-04 / 8.6e-04 / 0.022 (genes_coloc_rank1 = sole + tied + ranked top)
#   ranked top    3.18 / 3.72 / 2.54   P 0.019 / 0.0094 / 0.27 (= genes_coloc_rank1_multigene, identical rows)
#   ranked all    2.97 / 3.11 / 2.48   P 0.0021 / 0.010 / 0.25 (more genes -> smaller P despite lower mean)
#   ranked other  2.85 / 2.77 / 2.45   P 0.019 / 0.18 / 0.33 (genes_coloc_not_rank1)
#   top gap >= 1  2.76 / 3.81 / 1.93   P 0.16 / 0.071 / 0.79;  top gap < 1  3.58 / 3.62 / 3.07  P 0.014 / 0.017 / 0.075
# -> means order sole >= ranked top > ranked all > ranked other (CD: ranked top > sole), as for OTAR; but the gap
#    pattern is the opposite of OTAR (gap < 1 higher; CARD9 is at a gap < 1 signal). Sets vs nearby genes only.
x_range_type <- range(c(null[group %in% plot_groups_type]$mean_r2, obs[group %in% plot_groups_type]$mean_r2), na.rm = TRUE)
panel_type <- lapply(plot_groups_type, function(grp) {
  ggplot(null[group == grp], aes(x = mean_r2)) +
    geom_histogram(bins = 50, color = "black", fill = "white") +
    geom_vline(data = pvals[group == grp], aes(xintercept = mean_r2),
               linetype = "dotted", color = "blue", linewidth = 1.5) +
    geom_text(data = pvals[group == grp], aes(x = Inf, y = Inf, label = pvalue_label), hjust = 1.1, vjust = 1.5) +
    facet_grid(~ pheno) +
    coord_cartesian(xlim = x_range_type) +
    ggtitle(type_titles[[grp]]) +
    labs(y = "random gene sets") +
    theme_bw()
})
p_type <- ggarrange(plotlist = panel_type, nrow = 4, labels = c("a", "b", "c", "d"))
ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_burden_heritability_coloc_signal_types.png",
  p_type, width = 180, height = 146, dpi = 400, units = "mm", limitsize = TRUE, scale = 2, bg = "white"
)

q("no")
