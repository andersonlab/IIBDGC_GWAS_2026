# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### REPLOT: Supplementary_Figure_burden_heritability_coloc_signal_types.png (2026-11-10)
### Re-draws only the signal-type figure of plot_comparisons_mean_burden_heritability_and_coloc_ranks_noFM.R
### (block "COLOC GENES BY SIGNAL TYPE"), without reading the coloc matrices or the other gene sets of that script.
### Same inputs (step 53 permutation outputs, NOD2 excluded), same P-value formula, same layout.
### Panels (user, 2026-11-10): a genes_coloc_sole_tied, b genes_coloc_multiple_all (= genes_coloc_ranked_all),
### c genes_coloc_multiple_rank_1 (= genes_coloc_ranked_top), d genes_coloc_multiple_ranked_no_rank_1 (= genes_coloc_not_rank1).
### Earlier order (same titles): b genes_coloc_multiple_rank_1 (= genes_coloc_ranked_top),
### c genes_coloc_multiple_ranked_no_rank_1 (= genes_coloc_not_rank1), d genes_coloc_multiple_all
### (= genes_coloc_ranked_all). Gene sets unchanged.
### Also re-draws Supplementary_Figure_burden_heritability_tissue_zscore_allgenes_rank.png (block "PANELS A-E" /
### "COMBINE AND SAVE" of the same script) without its old panel e (genes_coloc_not_rank1; user, 2026-11-10):
### a genes_coloc_rank1_mr_exo, b genes_closest, c genes_coloc, d genes_coloc_rank1.
###
### Run (farm): # singularity exec iibdgc_postprocess_10_singularity.sif
###             bsub -M16000 -R"select[mem>16000] rusage[mem=16000]" -G your_hpc_group -o replot_signal_types.%J.out \
###               Rscript ~/git/IIBDGC_GWAS/scripts/other/replot_burden_heritability_coloc_signal_types.R
###############################################################################################################

library(data.table)
library(ggplot2)
library(ggpubr)

pheno <- c("ibd", "cd", "uc")
path_gwas <- "/path/to/ibdgwas/IIBDGC/"

# 2026-11-10 (user): panel order a sole + tied, b multiple all, c multiple rank 1, d multiple not rank 1 (b = c + d)
plot_groups_type <- c("genes_coloc_sole_tied", "genes_coloc_ranked_all", "genes_coloc_ranked_top", "genes_coloc_not_rank1")
plot_groups_main <- c("genes_coloc_rank1_mr_exo", "genes_closest", "genes_coloc", "genes_coloc_rank1")
all_groups <- c(plot_groups_type, plot_groups_main)
type_titles <- c(genes_coloc_sole_tied = "genes_coloc_sole_tied", genes_coloc_ranked_top = "genes_coloc_multiple_rank_1",
                 genes_coloc_not_rank1 = "genes_coloc_multiple_ranked_no_rank_1", genes_coloc_ranked_all = "genes_coloc_multiple_all")

perm <- rbindlist(lapply(pheno, function(ph) rbindlist(lapply(all_groups, function(gs) {
  tmp <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/test/", gs, "_", ph, "_nod2_exclussion_list_output"))
  tmp[, `:=`(pheno = ph, group = gs)]
}))))

obs <- perm[permutate == "Target_genes", .(pheno, group, mean_r2)]
stopifnot(!anyDuplicated(obs[, .(pheno, group)]), nrow(obs) == length(pheno) * length(all_groups))
null <- perm[permutate != "Target_genes"]
rm(perm)

pvals <- null[obs, on = .(pheno, group),
              .(mean_r2 = i.mean_r2, n_null = .N, n_ge = sum(x.mean_r2 >= i.mean_r2, na.rm = TRUE)), by = .EACHI]
pvals[, pvalue := (1 + n_ge) / (1 + n_null)]
pvals[, pvalue_label := fifelse(n_ge == 0, sprintf("P < %s", formatC(1 / n_null, format = "e", digits = 0)),
                                sprintf("P = %s", formatC(pvalue, format = "e", digits = 1)))]
print(pvals[order(group, pheno)])
# expected (2026-11-06 run): sole_tied P 6.3e-04 / 1.5e-02 / 1.0e-02 (ibd / cd / uc); ranked_top 1.9e-02 / 9.4e-03 / 2.7e-01;
# not_rank1 1.9e-02 / 1.8e-01 / 3.3e-01; ranked_all 2.1e-03 / 1.0e-02 / 2.5e-01

# genes_coloc_rank1_mr_exo: P < 1e-06 (ibd), 2.0e-06 (cd), 7.0e-06 (uc); genes_closest P < 1e-06 all;
# genes_coloc 4.2e-05 / 9.7e-04 / 4.2e-02; genes_coloc_rank1 1.9e-04 / 8.6e-04 / 2.2e-02 (2026-11-04 run)

panel_hist <- function(grp, x_range, title) {
  ggplot(null[group == grp], aes(x = mean_r2)) +
    geom_histogram(bins = 50, color = "black", fill = "white") +
    geom_vline(data = pvals[group == grp], aes(xintercept = mean_r2),
               linetype = "dotted", color = "blue", linewidth = 1.5) +
    geom_text(data = pvals[group == grp], aes(x = Inf, y = Inf, label = pvalue_label), hjust = 1.1, vjust = 1.5) +
    facet_grid(~ pheno) +
    coord_cartesian(xlim = x_range) +
    ggtitle(title) +
    labs(y = "random gene sets") +
    theme_bw()
}

# signal-type figure
x_range_type <- range(c(null[group %in% plot_groups_type]$mean_r2, obs[group %in% plot_groups_type]$mean_r2), na.rm = TRUE)
panel_type <- lapply(plot_groups_type, function(grp) panel_hist(grp, x_range_type, type_titles[[grp]]))
p_type <- ggarrange(plotlist = panel_type, nrow = 4, labels = c("a", "b", "c", "d"))
ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_burden_heritability_coloc_signal_types.png",
  p_type, width = 180, height = 146, dpi = 400, units = "mm", limitsize = TRUE, scale = 2, bg = "white"
)

# main gene-set figure, without the old panel e
x_range_main <- range(c(null[group %in% plot_groups_main]$mean_r2, obs[group %in% plot_groups_main]$mean_r2), na.rm = TRUE)
panel_main <- lapply(plot_groups_main, function(grp) panel_hist(grp, x_range_main, grp))
p_main <- ggarrange(plotlist = panel_main, nrow = 4, labels = c("a", "b", "c", "d"))
ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_burden_heritability_tissue_zscore_allgenes_rank.png",
  p_main, width = 180, height = 146, dpi = 400, units = "mm", limitsize = TRUE, scale = 2, bg = "white"
)


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: section E burdenR_replot.Rout (lustre log dir)
# signal-types figure P (cd / ibd / uc): a 0.011 / 7.6e-4 / 7.3e-3; b 0.031 / 3.9e-3 / 0.13; c 0.013 / 4.0e-3 / 0.12;
# d 0.29 / 0.11 / 0.29 (same panels < 0.05 as before; descriptive only). Main figure a <1e-6 / <1e-6 / 2.0e-6; b <1e-6.
