# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### DO THE COLOC RANK-1 GENES CARRY MORE PATHWAY SIGNAL THAN THE OTHER COLOC GENES? (step 65, 2.3 (d) + (e))
###
### Batch version of step 65 section 2.3 (d) and (e), 2026-11-04. Same pathways (Hallmark + C2 CP, as in step 65
### task 2), same background (protein-coding genes in the IBD regions +/-500 kb) and same fora() call as step 65.
###
###   (b) record   in the pathways significant with the core genes (coloc rank 1, exonic, MR), are the non-core genes
###                also enriched (fold > 1)? Pathways are selected on core genes only, so this is not circular
###   (d)          annotation-matched null for the core and all-gene lists: random background genes with the same
###                distribution of the number of pathways per gene; 100 sets each (as in step 65)
###   (e) main     coloc genes only (exonic and MR genes removed): rank 1 (S9: 300) vs not rank 1 (S9: 304).
###                Statistic = n significant pathways (rank 1) - n significant (not rank 1); null from n_perm
###                permutations of the rank-1 label among the coloc-only genes WITHIN bins of annotation depth (the
###                number of rank-1 genes per bin is kept); one-sided P (does the rank-1 label pick genes with more
###                pathway signal than chance, given annotation depth?)
###   (e) also     annotation depth rank 1 vs not; fold enrichment of the non-rank-1 genes in the pathways
###                significant with rank 1; annotation-matched null for each list (100 sets)
###
### Exploratory: decided after the two pre-specified within-signal tests were null (burden r2 vs coloc rank,
### step 65 2.4 pathway connectivity: rank-1 percentile 0.56, P 0.12, 69 signals). Unpaired, so 2.4 stays the main
### result. Decision rule (fixed before running): keep coloc rank 1 as a priority label only if rank 1 gives clearly
### more significant pathways than the non-rank-1 coloc genes AND the (e) permutation P < 0.05; otherwise drop it as
### a selection criterion (pathway analysis on all nominated genes, coloc z-score/rank kept as S9 columns).
###
###   (f)          added 2026-11-05, same-signal version of (e): signals with >= 2 coloc-only candidates (ranks from
###                the coloc matrices); rank 1 vs the other candidates, bin label permutation (main) and within-signal
###                rank permutation (sensitivity); (f2) distinct genes driving the significant rank-1 pathways and
###                leave-top-k-drivers-out. (g) power check for (f1): rank-1 genes outside (f1) on their own, and
###                size- and annotation-matched subsets of the (e) rank-1 genes. (h) within-signal swap of the core
###                list: rank 1 at multi-gene signals replaced by random other coloc genes of the same signal; does
###                the ranking add pathway signal to the 109? Details in the sections. (b)-(e) unchanged, seeds unchanged: the rerun
###                must reproduce the 2026-11-04 values (n_sig_r1 53, diff_obs 53, P 0.001)
###
### Writes ~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_pathway_enrichment_coloc_rank1_vs_not_rank1.tsv
###        (long format: section, statistic, value)
###        ~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_pathway_enrichment_coloc_rank1_driver_genes.tsv
###
### Run (msigdbr, fgsea and rtracklayer are in the ubeR module; ~6,600 fora() calls, the 2026-11-04 run of
### (b)-(e) took ~10 min, so expect well under an hour):
#
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=12000
# path_gwas=/path/to/ibdgwas/IIBDGC/
# bsub -J"rank1_pathway_enrichment" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
# -e ${path_gwas}post_imputation/2022/log/test_pathway_enrichment_coloc_rank1_vs_not_rank1_stderr \
# -o ${path_gwas}post_imputation/2022/log/test_pathway_enrichment_coloc_rank1_vs_not_rank1_stdout \
# "Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/test_pathway_enrichment_coloc_rank1_vs_not_rank1.R > \
# ${path_gwas}post_imputation/2022/log/test_pathway_enrichment_coloc_rank1_vs_not_rank1.Rout"
#
### Check:
#
# grep "Successfully" ${path_gwas}post_imputation/2022/log/test_pathway_enrichment_coloc_rank1_vs_not_rank1_stdout
# grep -A140 "RESULTS" ${path_gwas}post_imputation/2022/log/test_pathway_enrichment_coloc_rank1_vs_not_rank1.Rout
#
# Expected: n_sig_core 109, n_sig_all 58 (as recorded in step 65); coloc-only lists 300 / 304 genes.
###############################################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(msigdbr)
  library(fgsea)
  library(rtracklayer)
})

rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_out <- "~/git/IIBDGC_GWAS/plots/paper_tables/"
n_perm_e <- 1000
n_matched <- 100


##############################################
# GENES (step 65, section 1)

list_genes <- as.data.frame(fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic.tsv.gz")))
stopifnot(all(c("list_genes", "exonic", "mr", "coloc_rank1") %in% colnames(list_genes)))
stopifnot(!anyDuplicated(list_genes$list_genes))
cat(sprintf("nominated genes: %d\n", nrow(list_genes)))


##############################################
# BACKGROUND (step 65, section 2 and task 1): protein-coding genes in the IBD regions +/-500 kb

gtf <- rtracklayer::import(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz"))
gene_type <- data.table(gene_name = gtf$gene_name, gene_type = gtf$gene_type)
rm(gtf)
protein_coding_genes <- unique(gene_type$gene_name[gene_type$gene_type == "protein_coding"])
rm(gene_type)

reg_exp <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/forward_regression/list_regions_420_cojo_supervised_plus_unsupervised_with_gene_names_expanded.tsv.gz"))
ibd_regions_exp_genes <- unlist(strsplit(reg_exp$genes_coding, "\\|"))
rm(reg_exp)

bg <- intersect(unique(ibd_regions_exp_genes), protein_coding_genes)
cat(sprintf("background genes: %d (step 65: 10138)\n", length(bg)))


##############################################
# PATHWAYS (step 65, task 2)

gs_categories <- c("C2", "H")
gs_subcategories <- c("CP", "CP:BIOCARTA", "CP:KEGG", "CP:PID", "CP:REACTOME", "CP:WIKIPATHWAYS")

get_selected_pathways <- function(gs_categories, gs_subcategories) {
  mm_sets <- rbindlist(lapply(gs_categories, function(cat) {
    tmp <- as.data.table(msigdbr(species = "Homo sapiens", category = cat))
    subcat_col <- intersect(c("gs_subcat", "gs_subcollection"), colnames(tmp))[1]
    tmp$category <- cat
    tmp$subcategory <- tmp[[subcat_col]]
    tmp[, c("gs_name", "gene_symbol", "category", "subcategory")]
  }))
  mm_sets <- mm_sets[which(mm_sets$subcategory == "" | mm_sets$subcategory %in% gs_subcategories), ]
  mm_sets$subcategory[which(mm_sets$subcategory == "")] <- mm_sets$category[which(mm_sets$subcategory == "")]
  mm_sets
}
mm_sets <- get_selected_pathways(gs_categories, gs_subcategories)
pathways_sel <- split(x = mm_sets$gene_symbol, f = mm_sets$gs_name)
pathway_annot <- unique(as.data.frame(mm_sets)[, c("gs_name", "category", "subcategory")])
colnames(pathway_annot)[1] <- "pathway"
rm(mm_sets)
cat(sprintf("pathways: %d\n", length(pathways_sel)))

run_fora_selected <- function(fg, bg, min_size = 2) {
  res <- fora(genes = fg, universe = bg, pathways = pathways_sel, minSize = min_size)
  n_fg <- length(intersect(fg, bg))
  res$fold_enrichment <- (res$overlap / n_fg) / (res$size / length(bg))
  merge(res, pathway_annot, by = "pathway")
}
n_sig <- function(fg) sum(run_fora_selected(fg = fg, bg = bg)$padj < 0.05)

# annotation depth: number of selected pathways each gene belongs to (step 65, 2.3 (d))
n_pathways_per_gene <- table(unlist(lapply(pathways_sel, unique)))
n_pathways_gene <- function(genes) {
  n <- as.numeric(n_pathways_per_gene[genes])
  n[is.na(n)] <- 0
  n
}
pathway_bins <- c(-1, 0, 2, 5, 10, 20, 50, Inf)
bg_bin <- cut(n_pathways_gene(bg), pathway_bins)
sample_matched <- function(genes) {
  genes <- intersect(genes, bg)
  n_bin <- table(cut(n_pathways_gene(genes), pathway_bins))
  unlist(lapply(names(n_bin)[n_bin > 0], function(b) {
    pool <- bg[which(bg_bin == b)]
    sample(pool, n_bin[[b]], replace = n_bin[[b]] > length(pool))
  }))
}

out <- list()
add <- function(section, statistic, value) out[[length(out) + 1]] <<- data.table(section = section, statistic = statistic, value = as.numeric(value))


##############################################
# CORE vs ALL vs NON-CORE: (b) record and (d)

genes_all <- list_genes$list_genes
genes_core <- list_genes$list_genes[which(list_genes$exonic == 1 | list_genes$mr == 1 | list_genes$coloc_rank1 == 1)]
genes_noncore <- setdiff(genes_all, genes_core)

path_core <- run_fora_selected(fg = genes_core, bg = bg)
path_noncore <- run_fora_selected(fg = genes_noncore, bg = bg)
n_sig_core <- sum(path_core$padj < 0.05)
n_sig_all <- n_sig(genes_all)
n_sig_noncore <- sum(path_noncore$padj < 0.05)

add("core_all", "n_genes_core", length(genes_core))
add("core_all", "n_genes_noncore", length(genes_noncore))
add("core_all", "n_sig_core", n_sig_core)
add("core_all", "n_sig_all", n_sig_all)
add("core_all", "n_sig_noncore", n_sig_noncore)

# (b) non-core fold enrichment in the pathways significant with core genes
sig_core <- path_core$pathway[path_core$padj < 0.05]
fe_noncore <- path_noncore$fold_enrichment[match(sig_core, path_noncore$pathway)]
add("b_noncore_in_sig_core", "median_fold_enrichment_noncore", median(fe_noncore, na.rm = TRUE))
add("b_noncore_in_sig_core", "frac_fold_enrichment_noncore_gt1", mean(fe_noncore > 1, na.rm = TRUE))
add("b_noncore_in_sig_core", "p_wilcox_gt1", if (sum(!is.na(fe_noncore)) > 0) wilcox.test(fe_noncore, mu = 1, alternative = "greater")$p.value else NA)

# (d) annotation depth and annotation-matched null
add("d_annotation", "frac_protein_coding_core", mean(genes_core %in% protein_coding_genes))
add("d_annotation", "frac_protein_coding_noncore", mean(genes_noncore %in% protein_coding_genes))
add("d_annotation", "median_n_pathways_core", median(n_pathways_gene(genes_core)))
add("d_annotation", "median_n_pathways_noncore", median(n_pathways_gene(genes_noncore)))
add("d_annotation", "p_wilcox_n_pathways_core_vs_noncore", wilcox.test(n_pathways_gene(genes_core), n_pathways_gene(genes_noncore))$p.value)

set.seed(1)
n_sig_matched_core <- sapply(1:n_matched, function(i) n_sig(sample_matched(genes_core)))
n_sig_matched_all <- sapply(1:n_matched, function(i) n_sig(sample_matched(genes_all)))
add("d_matched_null", "core_median_n_sig_matched", median(n_sig_matched_core))
add("d_matched_null", "core_max_n_sig_matched", max(n_sig_matched_core))
add("d_matched_null", "core_p_matched", mean(n_sig_matched_core >= n_sig_core))
add("d_matched_null", "all_median_n_sig_matched", median(n_sig_matched_all))
add("d_matched_null", "all_max_n_sig_matched", max(n_sig_matched_all))
add("d_matched_null", "all_p_matched", mean(n_sig_matched_all >= n_sig_all))


##############################################
# (e) COLOC GENES ONLY: RANK 1 vs NOT RANK 1

coloc_only <- list_genes[which(list_genes$exonic == 0 & list_genes$mr == 0), ]
genes_r1 <- coloc_only$list_genes[coloc_only$coloc_rank1 == 1]
genes_nr1 <- coloc_only$list_genes[coloc_only$coloc_rank1 == 0]
cat(sprintf("coloc-only genes: rank 1 %d, not rank 1 %d (S9: 300 / 304); in background %d / %d\n",
            length(genes_r1), length(genes_nr1), length(intersect(genes_r1, bg)), length(intersect(genes_nr1, bg))))

path_r1 <- run_fora_selected(fg = genes_r1, bg = bg)
path_nr1 <- run_fora_selected(fg = genes_nr1, bg = bg)
n_sig_r1 <- sum(path_r1$padj < 0.05)
n_sig_nr1 <- sum(path_nr1$padj < 0.05)

add("e_coloc_only", "n_genes_r1", length(genes_r1))
add("e_coloc_only", "n_genes_nr1", length(genes_nr1))
add("e_coloc_only", "n_genes_r1_in_bg", length(intersect(genes_r1, bg)))
add("e_coloc_only", "n_genes_nr1_in_bg", length(intersect(genes_nr1, bg)))
add("e_coloc_only", "n_sig_r1", n_sig_r1)
add("e_coloc_only", "n_sig_nr1", n_sig_nr1)

# annotation depth
add("e_annotation", "median_n_pathways_r1", median(n_pathways_gene(genes_r1)))
add("e_annotation", "median_n_pathways_nr1", median(n_pathways_gene(genes_nr1)))
add("e_annotation", "p_wilcox_n_pathways_r1_vs_nr1", wilcox.test(n_pathways_gene(genes_r1), n_pathways_gene(genes_nr1))$p.value)

# non-rank-1 fold enrichment in the pathways significant with rank 1 (selected on rank 1 only)
sig_r1 <- path_r1$pathway[path_r1$padj < 0.05]
fe_nr1 <- path_nr1$fold_enrichment[match(sig_r1, path_nr1$pathway)]
add("e_nr1_in_sig_r1", "median_fold_enrichment_nr1", if (length(sig_r1) > 0) median(fe_nr1, na.rm = TRUE) else NA)
add("e_nr1_in_sig_r1", "frac_fold_enrichment_nr1_gt1", if (length(sig_r1) > 0) mean(fe_nr1 > 1, na.rm = TRUE) else NA)
add("e_nr1_in_sig_r1", "p_wilcox_gt1", if (sum(!is.na(fe_nr1)) > 0) wilcox.test(fe_nr1, mu = 1, alternative = "greater")$p.value else NA)

# main: label permutation within annotation-depth bins
coloc_bg <- intersect(coloc_only$list_genes, bg)
is_r1 <- coloc_bg %in% genes_r1
bin_coloc <- cut(n_pathways_gene(coloc_bg), pathway_bins)
print(table(bin_coloc, is_r1))
diff_stat <- function(lab) n_sig(coloc_bg[lab]) - n_sig(coloc_bg[!lab])
diff_obs <- diff_stat(is_r1)

set.seed(1)
diff_perm <- sapply(1:n_perm_e, function(i) {
  lab <- is_r1
  for (b in unique(bin_coloc)) {
    idx <- which(bin_coloc == b)
    lab[idx] <- lab[idx][sample.int(length(idx))]
  }
  diff_stat(lab)
})
add("e_label_permutation", "diff_obs", diff_obs)
add("e_label_permutation", "diff_perm_mean", mean(diff_perm))
add("e_label_permutation", "diff_perm_q95", quantile(diff_perm, 0.95))
add("e_label_permutation", "n_perm", n_perm_e)
add("e_label_permutation", "p_one_sided", (1 + sum(diff_perm >= diff_obs)) / (1 + n_perm_e))

# annotation-matched null for each list
set.seed(1)
n_sig_matched_r1 <- sapply(1:n_matched, function(i) n_sig(sample_matched(genes_r1)))
n_sig_matched_nr1 <- sapply(1:n_matched, function(i) n_sig(sample_matched(genes_nr1)))
add("e_matched_null", "r1_median_n_sig_matched", median(n_sig_matched_r1))
add("e_matched_null", "r1_p_matched", mean(n_sig_matched_r1 >= n_sig_r1))
add("e_matched_null", "nr1_median_n_sig_matched", median(n_sig_matched_nr1))
add("e_matched_null", "nr1_p_matched", mean(n_sig_matched_nr1 >= n_sig_nr1))


##############################################
# (f) SAME-SIGNAL VERSION OF (e) (added 2026-11-05)
#
# (e) is not a same-signal comparison: S9 coloc_rank1 is per gene and ~half the rank-1 genes are the only coloc gene
# at their signal. Here the signal-level coloc ranks are rebuilt from the coloc matrices (score = max tissue z-score
# over the three phenotypes, rank 1 = highest, ties share the rank; as in step 53 and in
# test_coloc_rank1_pathway_connectivity.R) and only signals with >= 2 coloc-only candidates (exonic and MR genes
# removed, as in (e)), one of which is rank 1, are kept.
#   (f1) rank-1 genes vs the other coloc genes at those signals (a gene is rank 1 if rank 1 at any kept signal).
#        main = the (e) statistic and label permutation within annotation-depth bins;
#        sensitivity = permutation of the ranks within each signal (which candidate is rank 1), the paired null
#   (f2) distinct genes driving the significant rank-1 pathways ((e) and (f1) lists): union of overlap genes,
#        n significant pathways per gene, sole-candidate status; leave-top-k-driver-genes-out n significant

path_final <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_")
signals_f <- fread(paste0(path_final, "exonic_variants.tsv.gz"), select = "MarkerName")$MarkerName
zs <- rbindlist(lapply(c("ibd", "cd", "uc"), function(ph)
  fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_", ph, "_zscore_genes_tissue_noFM.tsv.gz"),
        select = c("IIBDGC_GWAS_index_variant", "gene_name", "score"))))
setnames(zs, "IIBDGC_GWAS_index_variant", "MarkerName")
zs <- zs[MarkerName %in% signals_f, .(score = max(score)), by = .(MarkerName, gene = gene_name)]
zs[, rank_zscore := frank(-score, ties.method = "min"), by = MarkerName]
zs[, n_coloc_signal := uniqueN(gene), by = MarkerName]

# check: the signal-level ranks reproduce S9 coloc_rank1 (reported, not enforced)
r1_s9 <- list_genes$list_genes[list_genes$coloc_rank1 == 1]
r1_matrix <- unique(zs[rank_zscore == 1, gene])
add("f_check", "n_signals_with_coloc", uniqueN(zs$MarkerName))
add("f_check", "n_signals_1_coloc_gene", zs[, .(n = n_coloc_signal[1]), by = MarkerName][n == 1, .N])
add("f_check", "n_signals_ge2_coloc_genes", zs[, .(n = n_coloc_signal[1]), by = MarkerName][n >= 2, .N])
add("f_check", "n_s9_rank1_not_rank1_in_matrix", length(setdiff(r1_s9, r1_matrix)))
add("f_check", "n_matrix_rank1_not_rank1_in_s9", length(setdiff(intersect(r1_matrix, list_genes$list_genes), r1_s9)))
add("f_check", "n_coloc_only_genes_not_in_matrix", length(setdiff(coloc_only$list_genes, zs$gene)))

# kept signals: >= 2 coloc-only candidates, one of them rank 1
cand_f <- zs[gene %in% coloc_only$list_genes]
sig_keep <- cand_f[, .(n = uniqueN(gene), has_r1 = any(rank_zscore == 1)), by = MarkerName][n >= 2 & has_r1, MarkerName]
cand_f <- cand_f[MarkerName %in% sig_keep]
lab_f <- cand_f[, .(r1 = any(rank_zscore == 1)), by = gene]
genes_r1_f <- lab_f[r1 == TRUE, gene]
genes_nr1_f <- lab_f[r1 == FALSE, gene]
cat(sprintf("\n(f) signals with >= 2 coloc-only candidates incl. rank 1: %d; rank 1 %d genes, not rank 1 %d genes; in background %d / %d\n",
            length(sig_keep), length(genes_r1_f), length(genes_nr1_f), length(intersect(genes_r1_f, bg)), length(intersect(genes_nr1_f, bg))))

path_r1_f <- run_fora_selected(fg = genes_r1_f, bg = bg)
path_nr1_f <- run_fora_selected(fg = genes_nr1_f, bg = bg)
n_sig_r1_f <- sum(path_r1_f$padj < 0.05)
n_sig_nr1_f <- sum(path_nr1_f$padj < 0.05)

add("f1_same_signal", "n_signals", length(sig_keep))
add("f1_same_signal", "n_candidates", nrow(cand_f))
add("f1_same_signal", "n_genes_r1", length(genes_r1_f))
add("f1_same_signal", "n_genes_nr1", length(genes_nr1_f))
add("f1_same_signal", "n_genes_r1_in_bg", length(intersect(genes_r1_f, bg)))
add("f1_same_signal", "n_genes_nr1_in_bg", length(intersect(genes_nr1_f, bg)))
add("f1_same_signal", "n_sig_r1", n_sig_r1_f)
add("f1_same_signal", "n_sig_nr1", n_sig_nr1_f)
add("f1_annotation", "median_n_pathways_r1", median(n_pathways_gene(genes_r1_f)))
add("f1_annotation", "median_n_pathways_nr1", median(n_pathways_gene(genes_nr1_f)))
add("f1_annotation", "p_wilcox_n_pathways_r1_vs_nr1", wilcox.test(n_pathways_gene(genes_r1_f), n_pathways_gene(genes_nr1_f))$p.value)

sig_r1_f <- path_r1_f$pathway[path_r1_f$padj < 0.05]
fe_nr1_f <- path_nr1_f$fold_enrichment[match(sig_r1_f, path_nr1_f$pathway)]
add("f1_nr1_in_sig_r1", "median_fold_enrichment_nr1", if (length(sig_r1_f) > 0) median(fe_nr1_f, na.rm = TRUE) else NA)
add("f1_nr1_in_sig_r1", "frac_fold_enrichment_nr1_gt1", if (length(sig_r1_f) > 0) mean(fe_nr1_f > 1, na.rm = TRUE) else NA)
add("f1_nr1_in_sig_r1", "p_wilcox_gt1", if (sum(!is.na(fe_nr1_f)) > 0) wilcox.test(fe_nr1_f, mu = 1, alternative = "greater")$p.value else NA)

# main: label permutation within annotation-depth bins (as in (e))
f_bg <- intersect(lab_f$gene, bg)
is_r1_f <- f_bg %in% genes_r1_f
bin_f <- cut(n_pathways_gene(f_bg), pathway_bins)
print(table(bin_f, is_r1_f))
diff_stat_f <- function(lab) n_sig(f_bg[lab]) - n_sig(f_bg[!lab])
diff_obs_f <- diff_stat_f(is_r1_f)
set.seed(2)
diff_perm_f <- sapply(1:n_perm_e, function(i) {
  lab <- is_r1_f
  for (b in unique(bin_f)) {
    idx <- which(bin_f == b)
    lab[idx] <- lab[idx][sample.int(length(idx))]
  }
  diff_stat_f(lab)
})
add("f1_label_permutation", "diff_obs", diff_obs_f)
add("f1_label_permutation", "diff_perm_mean", mean(diff_perm_f))
add("f1_label_permutation", "diff_perm_q95", quantile(diff_perm_f, 0.95))
add("f1_label_permutation", "n_perm", n_perm_e)
add("f1_label_permutation", "p_one_sided", (1 + sum(diff_perm_f >= diff_obs_f)) / (1 + n_perm_e))

# sensitivity: permute the ranks within each signal (the number of rank-1 genes per signal, incl. ties, is kept)
sig_idx <- split(seq_len(nrow(cand_f)), cand_f$MarkerName)
to_f <- unlist(sig_idx, use.names = FALSE)
set.seed(3)
diff_perm_sig <- sapply(1:n_perm_e, function(i) {
  rk <- cand_f$rank_zscore
  rk[to_f] <- rk[unlist(lapply(sig_idx, function(j) j[sample.int(length(j))]), use.names = FALSE)]
  r1 <- unique(cand_f$gene[rk == 1])
  diff_stat_f(f_bg %in% r1)
})
add("f1_within_signal_permutation", "diff_obs", diff_obs_f)
add("f1_within_signal_permutation", "diff_perm_mean", mean(diff_perm_sig))
add("f1_within_signal_permutation", "diff_perm_q95", quantile(diff_perm_sig, 0.95))
add("f1_within_signal_permutation", "n_perm", n_perm_e)
add("f1_within_signal_permutation", "p_one_sided", (1 + sum(diff_perm_sig >= diff_obs_f)) / (1 + n_perm_e))

# (f2) driver genes of the significant rank-1 pathways, and leave-top-k-drivers-out
sole_r1 <- setdiff(unique(zs[rank_zscore == 1 & n_coloc_signal == 1, gene]), unique(zs[rank_zscore == 1 & n_coloc_signal >= 2, gene]))
driver_genes <- function(path_res, list_name) {
  s <- path_res[path_res$padj < 0.05, ]
  # no significant pathways: empty table with the same columns (2026-11-05 run stopped here: (f1) rank 1 had none)
  if (nrow(s) == 0) return(data.table(list = character(0), gene = character(0), n_sig_pathways = integer(0),
                                      frac_sig_pathways = numeric(0), rank1_sole_coloc_gene = logical(0)))
  d <- data.table(gene = unlist(s$overlapGenes))[, .(n_sig_pathways = .N), by = gene]
  d[, `:=`(list = list_name, frac_sig_pathways = n_sig_pathways / nrow(s), rank1_sole_coloc_gene = gene %in% sole_r1)]
  setorder(d, -n_sig_pathways, gene)
  d[, .(list, gene, n_sig_pathways, frac_sig_pathways, rank1_sole_coloc_gene)]
}
drivers <- rbind(driver_genes(path_r1, "e_coloc_only_rank1"), driver_genes(path_r1_f, "f1_same_signal_rank1"))
for (l in c("e_coloc_only_rank1", "f1_same_signal_rank1")) {
  d <- drivers[list == l]
  genes_l <- if (l == "e_coloc_only_rank1") genes_r1 else genes_r1_f
  add(paste0("f2_drivers_", l), "n_distinct_driver_genes", nrow(d))
  add(paste0("f2_drivers_", l), "n_driver_genes_in_ge5_sig_pathways", sum(d$n_sig_pathways >= 5))
  add(paste0("f2_drivers_", l), "n_driver_genes_sole_coloc_gene", sum(d$rank1_sole_coloc_gene))
  add(paste0("f2_drivers_", l), "max_frac_sig_pathways_one_gene", if (nrow(d)) max(d$frac_sig_pathways) else NA)
  for (k in c(1, 3, 5, 10)) {
    add(paste0("f2_drivers_", l), paste0("n_sig_without_top", k, "_drivers"),
        if (nrow(d) >= k) n_sig(setdiff(genes_l, d$gene[1:k])) else NA)
  }
}
# (e) without the rank-1 genes that are the only coloc gene at their signal
add("f2_drivers_e_coloc_only_rank1", "n_sig_without_sole_coloc_genes", n_sig(setdiff(genes_r1, sole_r1)))
add("f2_drivers_e_coloc_only_rank1", "n_genes_without_sole_coloc_genes", length(setdiff(genes_r1, sole_r1)))
cat("\ndriver genes of the significant rank-1 pathways (top 15 per list):\n")
print(drivers[, head(.SD, 15), by = list])


##############################################
# (g) POWER CHECK FOR (f1) (added 2026-11-05)
#
# The first (f) run found 0 significant pathways for the (f1) rank-1 genes (136 in the background) vs 53 for the
# (e) rank-1 genes (253). Is that a smaller list (power) or are the (e) pathways carried by the rank-1 genes of signals
# with no competing coloc gene?
#   (g1) the rank-1 genes NOT in the (f1) list (signals without a coloc-only competitor), on their own; also the
#        rank-1 genes that are the only coloc gene of their signal (sole_r1, any coloc gene counted)
#   (g2) random subsets of the (e) rank-1 genes of the (f1) size, matched to the (f1) list on annotation-depth bins,
#        n_power draws (main), and unmatched subsets of the same size; n significant per draw. If the subsets usually
#        give several significant pathways, the (f1) 0 is a real deficit; if they usually give ~0, (f1) had no power

n_power <- 100
genes_r1_not_f <- setdiff(genes_r1, genes_r1_f)
genes_r1_sole <- intersect(genes_r1, sole_r1)
add("g1_rank1_not_in_f1", "n_genes", length(genes_r1_not_f))
add("g1_rank1_not_in_f1", "n_genes_in_bg", length(intersect(genes_r1_not_f, bg)))
add("g1_rank1_not_in_f1", "n_sig", n_sig(genes_r1_not_f))
add("g1_rank1_sole_coloc_gene", "n_genes", length(genes_r1_sole))
add("g1_rank1_sole_coloc_gene", "n_genes_in_bg", length(intersect(genes_r1_sole, bg)))
add("g1_rank1_sole_coloc_gene", "n_sig", n_sig(genes_r1_sole))
add("g1_check", "n_f1_rank1_not_in_e_rank1", length(setdiff(genes_r1_f, genes_r1)))

pool <- intersect(genes_r1, bg)
target <- intersect(genes_r1_f, bg)
n_target_bin <- table(cut(n_pathways_gene(target), pathway_bins))
pool_bin <- cut(n_pathways_gene(pool), pathway_bins)
set.seed(4)
n_sig_sub_matched <- sapply(1:n_power, function(i) n_sig(unlist(lapply(names(n_target_bin)[n_target_bin > 0], function(b) {
  p <- pool[which(pool_bin == b)]
  sample(p, n_target_bin[[b]], replace = n_target_bin[[b]] > length(p))
}))))
set.seed(5)
n_sig_sub_random <- sapply(1:n_power, function(i) n_sig(sample(pool, length(target))))
for (v in c("matched", "random")) {
  x <- if (v == "matched") n_sig_sub_matched else n_sig_sub_random
  add(paste0("g2_subsample_", v), "n_genes_subset", length(target))
  add(paste0("g2_subsample_", v), "n_draws", n_power)
  add(paste0("g2_subsample_", v), "median_n_sig", median(x))
  add(paste0("g2_subsample_", v), "q05_n_sig", quantile(x, 0.05))
  add(paste0("g2_subsample_", v), "q95_n_sig", quantile(x, 0.95))
  add(paste0("g2_subsample_", v), "frac_draws_n_sig_0", mean(x == 0))
  add(paste0("g2_subsample_", v), "frac_draws_n_sig_le_f1", mean(x <= n_sig_r1_f))
}
add("g2_subsample_matched", "n_bins_sampled_with_replacement",
    sum(sapply(names(n_target_bin)[n_target_bin > 0], function(b) n_target_bin[[b]] > sum(pool_bin == b, na.rm = TRUE))))
cat(sprintf("\n(g) rank 1 not in (f1): %d genes, %d significant; sole coloc gene: %d genes, %d significant\n",
            length(genes_r1_not_f), n_sig(genes_r1_not_f), length(genes_r1_sole), n_sig(genes_r1_sole)))
cat(sprintf("(g) subsets of the (e) rank-1 genes of %d genes: matched median %g (5-95%%: %g-%g, %.0f%% zero); random median %g (%.0f%% zero); (f1) %d\n",
            length(target), median(n_sig_sub_matched), quantile(n_sig_sub_matched, .05), quantile(n_sig_sub_matched, .95),
            100 * mean(n_sig_sub_matched == 0), median(n_sig_sub_random), 100 * mean(n_sig_sub_random == 0), n_sig_r1_f))


##############################################
# (h) WITHIN-SIGNAL SWAP OF THE CORE LIST (added 2026-11-05)
#
# Does choosing rank 1 among the coloc genes of a multi-gene signal add pathway signal to the core list (rank 1, exonic,
# MR; step 65: 109 significant pathways), or would any coloc gene of the same signal do? Each draw: at every signal
# with >= 2 coloc genes, the rank-1 gene(s) that are in the core list ONLY because of coloc rank 1 (not exonic or MR,
# and not rank 1 at a single-coloc-gene signal, where no choice is made) are replaced by the same number of randomly
# chosen other coloc genes of that signal. Exonic, MR and sole-candidate genes stay. n significant per draw, n_swap
# draws; one-sided P = fraction of draws with >= the observed n significant (does the ranking add signal?).
# Ranks from the coloc matrices (pooled, as S9 and (f)); observed core rebuilt with these ranks (f_check compares
# them with S9).

n_swap <- 100
in_core_other <- list_genes$list_genes[which(list_genes$exonic == 1 | list_genes$mr == 1)]
rank1_sole_any <- unique(zs[rank_zscore == 1 & n_coloc_signal == 1, gene])
core_h <- unique(c(in_core_other, intersect(unique(zs[rank_zscore == 1, gene]), list_genes$list_genes)))
removable <- setdiff(intersect(unique(zs[rank_zscore == 1 & n_coloc_signal >= 2, gene]), list_genes$list_genes),
                     c(in_core_other, rank1_sole_any))
swap_sig <- zs[n_coloc_signal >= 2 & MarkerName %in% zs[rank_zscore == 1 & gene %in% removable, MarkerName]]
swap_sig <- split(swap_sig, swap_sig$MarkerName)
n_sig_core_h <- n_sig(core_h)
cat(sprintf("\n(h) core rebuilt from matrix ranks: %d genes (S9 core %d), %d significant (S9 core %d); %d genes swappable at %d signals\n",
            length(core_h), length(genes_core), n_sig_core_h, n_sig_core, length(removable), length(swap_sig)))

set.seed(6)
swap_res <- t(sapply(1:n_swap, function(i) {
  add_genes <- unlist(lapply(swap_sig, function(s) {
    k <- sum(s$rank_zscore == 1 & s$gene %in% removable)
    others <- s$gene[s$rank_zscore != 1]
    if (k == 0 || length(others) == 0) return(character(0))
    others[sample.int(length(others), min(k, length(others)))]
  }))
  core_swap <- unique(c(setdiff(core_h, removable), add_genes))
  c(n_sig = n_sig(core_swap), n_genes = length(core_swap))
}))
add("h_swap", "n_genes_core_matrix_ranks", length(core_h))
add("h_swap", "n_sig_core_matrix_ranks", n_sig_core_h)
add("h_swap", "n_genes_swappable", length(removable))
add("h_swap", "n_signals_swapped", length(swap_sig))
add("h_swap", "n_genes_core_without_swappable", length(setdiff(core_h, removable)))
add("h_swap", "n_sig_core_without_swappable", n_sig(setdiff(core_h, removable)))
add("h_swap", "n_draws", n_swap)
add("h_swap", "median_n_genes_swapped_core", median(swap_res[, "n_genes"]))
add("h_swap", "median_n_sig_swapped", median(swap_res[, "n_sig"]))
add("h_swap", "q05_n_sig_swapped", quantile(swap_res[, "n_sig"], 0.05))
add("h_swap", "q95_n_sig_swapped", quantile(swap_res[, "n_sig"], 0.95))
add("h_swap", "max_n_sig_swapped", max(swap_res[, "n_sig"]))
add("h_swap", "p_one_sided", (1 + sum(swap_res[, "n_sig"] >= n_sig_core_h)) / (1 + n_swap))
cat(sprintf("(h) swapped cores: median %g significant (5-95%%: %g-%g, max %g) vs observed %d; without the swappable genes: %d; P %.3g\n",
            median(swap_res[, "n_sig"]), quantile(swap_res[, "n_sig"], .05), quantile(swap_res[, "n_sig"], .95),
            max(swap_res[, "n_sig"]), n_sig_core_h, n_sig(setdiff(core_h, removable)),
            (1 + sum(swap_res[, "n_sig"] >= n_sig_core_h)) / (1 + n_swap)))
# run 2026-11-05 (job 447171): core rebuilt 367 genes, 109 significant (= S9 core); 163 swappable genes at 151 signals.
# Swapped cores: median 140 significant (5-95%: 126-152, max 158; median 341 genes) vs observed 109, P 1 -> every
# swap gives MORE pathways than the real core, despite fewer genes. Ranking-free core (exonic + MR + sole coloc; 204
# genes): 191 significant. -> choosing rank 1 at multi-gene signals adds no pathway signal; it dilutes it.


##############################################
# OUTPUT

res <- rbindlist(out)
cat("\nRESULTS\n")
print(res, nrows = 200)
cat("\nsignificant pathways, coloc rank 1 only (top 20):\n")
top_r1 <- as.data.frame(path_r1)[path_r1$padj < 0.05, c("pathway", "overlap", "size", "fold_enrichment", "padj")]
print(head(top_r1[order(top_r1$padj), ], 20))

fwrite(res, paste0(path_out, "Source_data_pathway_enrichment_coloc_rank1_vs_not_rank1.tsv"), sep = "\t")
fwrite(drivers, paste0(path_out, "Source_data_pathway_enrichment_coloc_rank1_driver_genes.tsv"), sep = "\t")
