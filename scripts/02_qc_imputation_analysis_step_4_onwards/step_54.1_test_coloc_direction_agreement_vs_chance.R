# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 54.1 - IS THE AGREEMENT IN COLOC DIRECTION OF EFFECT ACROSS QTL DATASETS MORE THAN EXPECTED BY CHANCE?
###
### Step 54 gives one direction per (effector gene, QTL dataset) from the sign of mean_wald_ratio (positive,
### negative, or mixed when the coloc rows of that dataset disagree), and calls a gene with > 1 QTL dataset
### "agree" when all its datasets share the direction: 351 agree, 73 disagree, 424 genes (2026-12-02 run; 2026-12-01:
### 338 / 86; before: 318 / 76, 394 genes). Here, against the null that the
### direction of each (gene, dataset) is random:
###   1. analytic       Poisson-binomial: a gene with n datasets agrees with probability p^n + (1 - p)^n,
###                     p = overall fraction of positive (gene, dataset) directions; a gene with a mixed dataset
###                     cannot agree, observed or under the null
###   2. permutation    directions shuffled across genes within each QTL dataset (keeps each dataset's own
###                     positive/negative balance and the number of datasets per gene). Two statistics:
###                     number of genes that agree, and mean fraction of a gene's datasets in its majority
###                     direction (less harsh than "all agree" for genes with many datasets)
###   3. study level    as 2, after collapsing the datasets of a study to one direction per (gene, study) - the
###                     conditions / tissues of one study share donors, so their directions are not independent
###                     and the dataset-level tests overstate the evidence
###   4. cell type groups as 2, after collapsing the datasets to one direction per (gene, cell type group) - the
###                     same cell type is profiled by several studies (monocytes and CD4+ T cells by 9 each), so
###                     agreement across studies is partly the same biology measured again; this level asks
###                     whether the direction holds across different cell types / tissues
###   5. compartments   as 2, after collapsing the cell type groups to broad lineages (immune, epithelial, stromal):
###                     related cell types (T vs NK, monocyte vs macrophage) are expected to share direction, so
###                     the stricter test is across lineages. Immune vs epithelial alone, then split into the same
###                     study (Allegbe_Harris_2025 intestinal immune vs epithelial cells, same donors) and other
###                     studies (blood / macrophage immune datasets vs epithelial cells, no shared donors)
###
### Writes plots/paper_figures/Supplementary_Figure_coloc_direction_agreement_vs_chance.png
###############################################################################################################

# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=4000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q yesterday R

# or as a batch job:
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=4000
# path_gwas=/path/to/ibdgwas/IIBDGC/
# bsub -J"step_54.1" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
# -e ${path_gwas}scripts/logs/step_54.1_test_coloc_direction_agreement_vs_chance_stderr \
# -o ${path_gwas}scripts/logs/step_54.1_test_coloc_direction_agreement_vs_chance_stdout \
# "Rscript ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_54.1_test_coloc_direction_agreement_vs_chance.R > \
# ${path_gwas}scripts/logs/step_54.1_test_coloc_direction_agreement_vs_chance.Rout"

library(data.table)
library(ggplot2)
library(ggpubr)
rm(list = ls())
set.seed(1)

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_tables <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/")
n_perm <- 10000

list_genes <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"))
dim(list_genes)
# [1] 714  68   (2026-12-02 run; 2026-12-01: 715 68; before: 671 68)

# per-coloc table written by plot_direction_effect_QTL_risk_variant.R (step 54, section 3)
col <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz")
stopifnot(all(c("gene_name", "condition_name", "study_label", "quant_method", "mean_wald_ratio") %in% names(col)))
col[, qtl_type := fcase(quant_method == "aptamer", "pqtl", quant_method %in% c("ge", "microarray"), "eqtl")]

# one direction per (gene, QTL dataset), as in step 54
dir_of <- function(x) fcase(all(x == "positive"), "positive", all(x == "negative"), "negative", default = "mixed")
col_dir <- col[gene_name %in% list_genes$list_genes & !is.na(mean_wald_ratio) & mean_wald_ratio != 0,
               .(qtl_type = qtl_type[1], study_label = study_label[1],
                 cell_label = cell_label[1],
                 direction = dir_of(fifelse(mean_wald_ratio > 0, "positive", "negative"))),
               by = .(gene_name, condition_name)]
table(col_dir$qtl_type, col_dir$direction)
#        negative positive   (2026-12-02 run: no mixed datasets, so no mixed column; 2026-12-01: mixed eqtl 109 / pqtl 0)
#   eqtl     2642     3234   (2026-12-02 run; 2026-12-01 mixed / negative / positive: 109 / 2612 / 3161; before: 104 / 2328 / 2850)
#   pqtl       10        9   (2026-12-02 run; 2026-12-01: 0 / 12 / 9; before: 0 / 6 / 5)

# one direction per (gene, study): mixed if the datasets of the study disagree (or one of them is mixed)
col_study <- col_dir[, .(direction = dir_of(direction)), by = .(gene_name, study_label)]
table(col_study$direction)
#    mixed negative positive
#       36      825      800   (2026-12-02 run; 2026-12-01: 74 / 808 / 782; before: 65 / 703 / 673)

# cell type groups: the cell_label grouping of the direction-of-effect plots in
# ~/git/IIBDGC_GWAS/scripts/other/plot_and_explore_pathways_and_direction_effect.R, with the same
# datasets left out (non-intestinal GTEx tissues, the pQTL plasma proteome, LCL, unannotated clusters...)
excluded_cells <- c("unannotated", "", "artery (aorta)", "artery (coronary)", "artery (tibial)", "thyroid", "plasma", "stomach",
                    "esophagus (gej)", "esophagus (mucosa)", "esophagus (muscularis)", "hematopoietic precursor cell",
                    "sigmoid colon", "small intestine", "transverse colon", "LCL")
cell_groups <- list(
  "B cell"        = "B",
  "B cell memory" = "memory B cell",
  "Blood"         = "blood",
  "Monocyte"      = c("monocyte", "CD16+ monocyte"),
  "NK cell"       = c("NK cell", "CD56+ NK cell"),
  "Neutrophil"    = "neutrophil",
  "Macrophage"    = "macrophage",
  "T cell"        = c("T", "gdT cell", "Tfh cell", "Th1 cell", "Th17 cell", "Th2 cell", "MAIT cell",
                      "CD4+ CTL cell", "CD4+ memory T cell", "CD4+ T cell", "Treg memory", "Treg naive",
                      "CD4+ TCM cell", "CD4+ TEM cell", "CD8+ T cell", "CD8+ TCM cell", "CD8+ TEM cell"),
  "Fibroblast"    = "fibroblast",
  "Platelet"      = "platelet",
  "Ileum"         = "ileum",
  "Rectum"        = "rectum",
  "Plasmablast"   = "plasmablast"
)
cell_group_of <- setNames(rep(names(cell_groups), lengths(cell_groups)), unlist(cell_groups))
col_dir[, cell_group := fifelse(cell_label %in% names(cell_group_of), cell_group_of[cell_label], cell_label)]   # the rest keep their label
col_dir[cell_label %in% excluded_cells, cell_group := NA_character_]
col_dir[, .(datasets = uniqueN(condition_name)), keyby = cell_group]
#        cell_group datasets
#  1:          <NA>       28   (2026-12-02 and 2026-12-01 runs; before: 27)
#  2:        B cell       32
#  3: B cell memory        1
#  4:         Blood        3
#  5:    Colonocyte       18
#  6:    Enterocyte       12
#  7:    Fibroblast        2
#  8:         Ileum        1
#  9:    Macrophage       31
# 10:   Mesenchymal       12
# 11:      Monocyte       25   (2026-12-02 and 2026-12-01 runs; before: 24)
# 12:       Myeloid       27
# 13:       NK cell        9
# 14:    Neutrophil        3
# 15:        Plasma       12
# 16:   Plasmablast        1
# 17:      Platelet        1
# 18:        Rectum        1
# 19:     Secretory       32
# 20:          Stem       11
# 21:        T cell      157   (2026-12-02 and 2026-12-01 runs; before: 149)

col_group <- col_dir[!is.na(cell_group), .(direction = dir_of(direction)), by = .(gene_name, cell_group)]
table(col_group$direction)
#    mixed negative positive
#       18      657      663   (2026-12-02 run; 2026-12-01: 50 / 641 / 648; before: 47 / 592 / 589)

# broad compartments: closely related cell types (e.g. CD4+ T vs NK, monocyte vs macrophage) are expected to share
# direction, so the stricter question is whether direction holds across lineages - immune vs epithelial (vs stromal).
# Bulk intestinal tissue (ileum, rectum) is a mix of compartments and is left out, as are the cell types excluded above.
# NB: "Plasma" (capital) = plasma cells (Allegbe_Harris_2025); "plasma" = pQTL plasma proteome, already excluded
compartments <- list(
  "Immune"     = c("B cell", "B cell memory", "Blood", "Monocyte", "NK cell", "Neutrophil", "Macrophage", "T cell",
                   "Platelet", "Plasmablast", "Plasma", "Myeloid"),
  "Epithelial" = c("Colonocyte", "Enterocyte", "Secretory", "Stem"),
  "Stromal"    = c("Fibroblast", "Mesenchymal")
)
compartment_of <- setNames(rep(names(compartments), lengths(compartments)), unlist(compartments))
col_dir[, compartment := compartment_of[cell_group]]
stopifnot(all(col_dir[!is.na(cell_group) & !cell_group %in% c("Ileum", "Rectum"), !is.na(compartment)]))
col_dir[, .(datasets = uniqueN(condition_name), studies = uniqueN(study_label)), keyby = compartment]

col_comp <- col_dir[!is.na(compartment), .(direction = dir_of(direction)), by = .(gene_name, compartment)]
table(col_comp$compartment, col_comp$direction)

# all epithelial and stromal datasets come from one study (Allegbe_Harris_2025, intestinal scRNA-seq), which also
# profiles intestinal immune cells (T, B, Myeloid, Plasma). Two complementary immune vs epithelial contrasts:
#   same study  - intestinal immune vs epithelial cells from the same donors and tissue: differs only by lineage
#   other study - immune cells from the blood / macrophage studies vs epithelial cells: no shared donors, so
#                 agreement cannot come from donor overlap (but lineage and tissue / study both differ)
col_ie <- col_comp[compartment %in% c("Immune", "Epithelial")]
col_ie_same <- col_dir[compartment %in% c("Immune", "Epithelial") & study_label == "Allegbe_Harris_2025",
                       .(direction = dir_of(direction)), by = .(gene_name, compartment)]
col_ie_other <- col_dir[(compartment == "Immune" & study_label != "Allegbe_Harris_2025") | compartment == "Epithelial",
                        .(direction = dir_of(direction)), by = .(gene_name, compartment)]

# studies within cell type: most studies profile one or a few cell populations, so the study-level test above mixes
# agreement across studies with agreement across cell types. Here the cell type group is held fixed: one direction per
# (gene, cell type group, study), and the unit tested is a (gene, cell type group) pair profiled by > 1 study - does
# its direction hold across independent studies of the same cell type? Directions are shuffled within each
# (cell type group, study). NB the T cell / B cell groups pool intestinal (Allegbe_Harris_2025) and blood cells
col_cs <- col_dir[!is.na(cell_group), .(direction = dir_of(direction)), by = .(gene_name, cell_group, study_label)]
col_cs[, `:=`(gene = gene_name, gene_name = paste(gene_name, cell_group, sep = " | "),
              cell_study = paste(cell_group, study_label, sep = " | "))]
col_cs[, .(studies = uniqueN(study_label)), keyby = cell_group]


##############################################
# TESTS

# per gene: number of datasets, of positive / negative ones; agree = all positive or all negative;
# majority = fraction of the datasets in the majority direction (mixed ones never count)
gene_stats <- function(gene, direction) {
  g <- as.integer(gene)
  n <- tabulate(g, nlevels(gene))
  pos <- tabulate(g[direction == "positive"], nlevels(gene))
  neg <- tabulate(g[direction == "negative"], nlevels(gene))
  keep <- n > 1
  c(n_agree = sum((pos == n | neg == n)[keep]), mean_majority = mean((pmax(pos, neg) / n)[keep]))
}

# exact distribution of a sum of independent Bernoullis
poisson_binomial <- function(p) {
  dp <- 1
  for (pi in p) dp <- c(dp * (1 - pi), 0) + c(0, dp * pi)
  dp
}

# d: one row per (gene, unit); unit = the column the directions are shuffled within
test_agreement <- function(d, unit, label) {
  d <- copy(d)[, gene := factor(gene_name)]
  obs <- gene_stats(d$gene, d$direction)

  # 1. analytic
  p <- d[direction != "mixed", mean(direction == "positive")]
  g <- d[, .(n = .N, n_mixed = sum(direction == "mixed"),
             agree = all(direction == "positive") | all(direction == "negative")), by = gene][n > 1]
  g[, p_agree := fifelse(n_mixed > 0, 0, p^n + (1 - p)^n)]
  pb <- poisson_binomial(g$p_agree)
  p_analytic <- sum(pb[(obs[["n_agree"]] + 1):length(pb)])

  # observed vs expected by number of datasets
  g[, n_bin := cut(n, c(1, 2, 3, 5, 10, 20, Inf), labels = c("2", "3", "4-5", "6-10", "11-20", ">20"))]
  by_n <- g[, .(genes = .N, observed_agree = sum(agree), expected_agree = round(sum(p_agree), 1)), keyby = n_bin]

  # 2. permutation within unit
  idx <- split(seq_len(nrow(d)), d[[unit]])
  to <- unlist(idx, use.names = FALSE)
  null <- t(vapply(seq_len(n_perm), function(i) {
    dir <- d$direction
    dir[to] <- d$direction[unlist(lapply(idx, function(j) j[sample.int(length(j))]), use.names = FALSE)]
    gene_stats(d$gene, dir)
  }, numeric(2)))

  cat(sprintf("\n%s: %d genes with > 1 %s, p(positive) = %.3f\n", label, nrow(g), unit, p))
  print(by_n)

  res <- data.table(level = label, genes = nrow(g),
                    observed_agree = obs[["n_agree"]], expected_agree_analytic = sum(g$p_agree),
                    z_analytic = (obs[["n_agree"]] - sum(g$p_agree)) / sqrt(sum(g$p_agree * (1 - g$p_agree))),
                    p_analytic = p_analytic,
                    expected_agree_perm = mean(null[, "n_agree"]),
                    z_perm_agree = (obs[["n_agree"]] - mean(null[, "n_agree"])) / sd(null[, "n_agree"]),
                    p_perm_agree = (1 + sum(null[, "n_agree"] >= obs[["n_agree"]])) / (n_perm + 1),
                    observed_majority = obs[["mean_majority"]], expected_majority_perm = mean(null[, "mean_majority"]),
                    z_perm_majority = (obs[["mean_majority"]] - mean(null[, "mean_majority"])) / sd(null[, "mean_majority"]),
                    p_perm_majority = (1 + sum(null[, "mean_majority"] >= obs[["mean_majority"]])) / (n_perm + 1))
  list(res = res, null = data.table(level = label, null), obs = data.table(level = label, t(obs)))
}

t_dataset <- test_agreement(col_dir, "condition_name", "QTL datasets")
t_eqtl    <- test_agreement(col_dir[qtl_type == "eqtl"], "condition_name", "eQTL datasets")
t_study   <- test_agreement(col_study, "study_label", "QTL studies")
t_group   <- test_agreement(col_group, "cell_group", "cell type groups")
t_comp    <- test_agreement(col_comp, "compartment", "compartments")
t_ie      <- test_agreement(col_ie, "compartment", "immune vs epithelial")
t_ie_same <- test_agreement(col_ie_same, "compartment", "immune vs epithelial (same study)")
t_ie_oth  <- test_agreement(col_ie_other, "compartment", "immune (other studies) vs epithelial")
t_cs      <- test_agreement(col_cs, "cell_study", "studies within cell type")   # "genes" = (gene, cell type group) pairs
# pairs, distinct genes and agreeing pairs per cell type group
col_cs[, if (.N > 1) .(agree = all(direction == "positive") | all(direction == "negative")), by = .(gene_name, gene, cell_group)][
  , .(pairs = .N, genes = uniqueN(gene), agree = sum(agree)), keyby = cell_group][order(-pairs)]

tests <- rbind(t_dataset$res, t_eqtl$res, t_study$res, t_group$res, t_comp$res, t_ie$res, t_ie_same$res, t_ie_oth$res, t_cs$res)
print(tests)
fwrite(tests, "~/git/IIBDGC_GWAS/plots/paper_tables/coloc_direction_agreement_vs_chance_tests.tsv", sep = "\t")
# R2FIX RE-RUN 2026-12-02 (route 2 fix, tracker H7; log rerun_coloc_r2fix_s54_1.Rout). Brackets: RULE A RE-RUN 2026-12-01 (coloc score fix + proxy QTL lead for the LD rule, tracker H8; job ruleA_3c 85564), as agree / exp_analytic / exp_perm / z_perm / majority / exp_majority [; p_perm_agree / p_perm_majority]:
#                                   level genes agree exp_analytic exp_perm z_perm p_perm_agree majority exp_majority p_perm_majority
# 1:                         QTL datasets   424   351         70.4     72.3   42.8    9.999e-05    0.953        0.677       9.999e-05   (2026-12-01: 338 / 68.9 / 69.1 / 42.0 / 0.937 / 0.666)
# 2:                        eQTL datasets   423   351         70.1     72.0   43.6    9.999e-05    0.954        0.677       9.999e-05   (2026-12-01: 338 / 68.6 / 68.9 / 42.5 / 0.938 / 0.666)
# 3:                          QTL studies   293   221         72.8     70.5   23.2    9.999e-05    0.905        0.698       9.999e-05   (2026-12-01: 212 / 69.5 / 66.5 / 23.1 / 0.880 / 0.685)
# 4:                     cell type groups   259   202         63.9     63.2   22.3    9.999e-05    0.919        0.706       9.999e-05   (2026-12-01: 191 / 60.9 / 59.2 / 21.7 / 0.888 / 0.692)
# 5:                         compartments   132    93         52.0     54.6    6.9    9.999e-05    0.861        0.729       9.999e-05   (2026-12-01: 87 / 48.6 / 51.3 / 6.6 / 0.823 / 0.713)
# 6:                 immune vs epithelial   113    76         49.1     51.9    4.7    9.999e-05    0.836        0.729       9.999e-05   (2026-12-01: 70 / 45.1 / 48.8 / 4.1 / 0.796 / 0.714; p 9.999e-05 / 5.000e-04)
# 7:    immune vs epithelial (same study)    68    57         33.0     32.8    5.9    9.999e-05    0.919        0.741       9.999e-05   (2026-12-01: 53 / 31.0 / 30.9 / 5.5 / 0.875 / 0.726)
# 8: immune (other studies) vs epithelial   101    65         44.2     46.5    3.8    2.000e-04    0.822        0.730       2.000e-04   (2026-12-01: 60 / 40.7 / 43.6 / 3.4 / 0.787 / 0.714; p 3.000e-04 / 9.000e-04)
# 9:             studies within cell type   249   232         88.5     88.7   20.5    9.999e-05    0.973        0.735       9.999e-05   (2026-12-01: 219 / 83.2 / 83.3 / 19.7 / 0.941 / 0.719)
# (older records below: before rule A)
# (run 2026-11-04 after removing the stale PITPNC1 rows at chr17:66833937:C:T, all levels in one run; the older
#  records further down are from before that fix and differ by at most 1 gene)
#                                   level genes agree exp_analytic exp_perm z_perm p_perm_agree majority exp_majority p_perm_majority
# 1:                         QTL datasets   394   318         63.5     64.0   40.8    9.999e-05    0.942        0.668       9.999e-05
# 2:                        eQTL datasets   392   317         62.6     63.1   41.8    9.999e-05    0.942        0.668       9.999e-05
# 3:                          QTL studies   253   183         60.8     59.1   20.7    9.999e-05    0.881        0.688       9.999e-05
# 4:                     cell type groups   241   182         58.6     57.4   21.1    9.999e-05    0.894        0.694       9.999e-05
# 5:                         compartments   120    82         45.1     47.4    6.6    9.999e-05    0.829        0.714       9.999e-05
# 6:                 immune vs epithelial    99    65         39.6     42.7    4.6    9.999e-05    0.813        0.714       3.000e-04
# 7:    immune vs epithelial (same study)    68    53         31.0     31.0    5.5    9.999e-05    0.875        0.727       9.999e-05
# 8: immune (other studies) vs epithelial    84    54         34.7     36.4    4.0    9.999e-05    0.810        0.715       3.000e-04
# 9:             studies within cell type   203   178         70.4     72.2   16.4    9.999e-05    0.937        0.723       9.999e-05
# previous records (before the fix):
#               level genes observed_agree expected_agree_analytic z_analytic   p_analytic expected_agree_perm z_perm_agree p_perm_agree
# 1:     QTL datasets   394            317                63.49956   41.22836 0.000000e+00             64.0546     40.49012    9.999e-05
# 2:    eQTL datasets   392            316                62.53389   41.47857 0.000000e+00             62.9471     41.56570    9.999e-05
# 3:      QTL studies   253            182                60.25606   20.56798 4.368742e-94             58.8475     20.72271    9.999e-05
# 4: cell type groups   241            181                58.57160   20.82878 2.734079e-93             57.1636     21.00929    9.999e-05
#    observed_majority expected_majority_perm z_perm_majority p_perm_majority
# 1:         0.9402560              0.6673979        34.92063       9.999e-05
# 2:         0.9411870              0.6669143        35.23133       9.999e-05
# 3:         0.8789367              0.6879468        16.43950       9.999e-05
# 4:         0.8925608              0.6928779        16.65142       9.999e-05
# compartments (run 2026-11-04, seed 1 but after the four levels above, so their null draws differ slightly):
#                                   level genes observed_agree expected_agree_perm z_perm_agree p_perm_agree p_analytic
# 5:                         compartments   120             81                47.2          6.6    9.999e-05    1.1e-14
# 6:                 immune vs epithelial    99             64                42.6          4.5    9.999e-05    5.0e-09
# 7:    immune vs epithelial (same study)    68             52                30.7          5.3    9.999e-05    9.0e-09
# 8: immune (other studies) vs epithelial    84             53                36.2          3.7    3.000e-04    2.7e-06
# 9:             studies within cell type   203            178                72.2         16.6    9.999e-05    1.6e-78
#    (203 (gene, cell type group) pairs = 125 genes; analytic expected 70.4; T cell 59/68, monocyte 34/39, blood 34/36,
#     macrophage 29/33, NK 7/9, neutrophil 7/7, B cell 4/6, fibroblast 4/5; without Allegbe_Harris_2025: 160/183, 113 genes)
# p_perm = 1 / (n_perm + 1) means none of the permutations reached the observed value; p_analytic = 0 is
# below double precision (< 1e-308) - the z-scores (observed - null mean) / null sd give the size of the excess


##############################################
# DOES AGREEMENT ACROSS STUDIES OF THE SAME CELL TYPE DEPEND ON COLOC STRENGTH?
# If weaker colocalisations were noisier, their directions would be closer to random and agree less often with the
# other studies. Unit: one (gene, cell type group, study) call from col_cs, with its strongest evidence over its coloc
# rows (max PP.H4, min eQTL P). Leave-one-out: does its direction match the majority direction of the OTHER studies
# of the same gene and cell type group? Calls with no other non-mixed study or a tied majority are dropped; a mixed
# call counts as not agreeing. Chance per bin: directions shuffled within (cell type group, study), as for t_cs.

strength <- col[gene_name %in% list_genes$list_genes & !is.na(mean_wald_ratio) & mean_wald_ratio != 0,
                .(h4 = max(PP.H4.abf), log10p = max(-log10(Pvalue_eqtl))), by = .(gene_name, condition_name)]
strength <- merge(strength, col_dir[!is.na(cell_group), .(gene_name, condition_name, cell_group, study_label)],
                  by = c("gene_name", "condition_name"))
strength <- strength[, .(h4 = max(h4), log10p = max(log10p)), by = .(gene = gene_name, cell_group, study_label)]
el <- merge(col_cs[, .(gene, cell_group, study_label, pair = gene_name, cell_study, direction)], strength,
            by = c("gene", "cell_group", "study_label"))
stopifnot(nrow(el) == nrow(col_cs))
el[, `:=`(pair_i = as.integer(factor(pair)),
          h4_bin = cut(h4, c(0.8, 0.9, 0.95, 0.99, 1), include.lowest = TRUE,
                       labels = c("0.80-0.90", "0.90-0.95", "0.95-0.99", "0.99-1")),
          p_bin = cut(log10p, c(0, 6, 10, 20, Inf), labels = c("1e-6 to 3e-4", "1e-10 to 1e-6", "1e-20 to 1e-10", "< 1e-20")))]

loo_agree <- function(dir, pair_i) {
  pos <- dir == "positive"; neg <- dir == "negative"
  n_pos <- tabulate(pair_i[pos], max(pair_i))[pair_i] - pos
  n_neg <- tabulate(pair_i[neg], max(pair_i))[pair_i] - neg
  cons <- fifelse(n_pos > n_neg, "positive", fifelse(n_neg > n_pos, "negative", NA_character_))
  fifelse(is.na(cons), NA, dir == cons)
}
el[, agree := loo_agree(direction, pair_i)]
el_obs <- el[!is.na(agree)]
cat(sprintf("%d calls (%d genes) with a leave-one-out consensus; %d agree\n", nrow(el_obs), uniqueN(el_obs$gene), sum(el_obs$agree)))

# null: per-bin agreement after shuffling directions within (cell type group, study); the calls kept (non-NA) vary by permutation
idx_el <- split(seq_len(nrow(el)), el$cell_study)
to_el <- unlist(idx_el, use.names = FALSE)
bin_rates <- function(agree, bin) { k <- !is.na(agree); tapply(agree[k], bin[k], mean) }
null_bins <- lapply(seq_len(n_perm), function(i) {
  dir <- el$direction
  dir[to_el] <- el$direction[unlist(lapply(idx_el, function(j) j[sample.int(length(j))]), use.names = FALSE)]
  a <- loo_agree(dir, el$pair_i)
  list(h4 = bin_rates(a, el$h4_bin), p = bin_rates(a, el$p_bin), all = mean(a, na.rm = TRUE))
})

by_bin <- function(bin_col, key) {
  obs <- el_obs[, .(calls = .N, genes = uniqueN(gene), agree = sum(agree), pct_agree = round(100 * mean(agree), 1)),
                keyby = c(bin = bin_col)]
  null_mat <- do.call(rbind, lapply(null_bins, `[[`, key))
  obs[, pct_chance := round(100 * colMeans(null_mat, na.rm = TRUE)[as.character(bin)], 1)]
  obs[, p_perm := sapply(as.character(bin), function(b) (1 + sum(null_mat[, b] >= pct_agree / 100, na.rm = TRUE)) / (n_perm + 1))]
  obs
}
agree_h4 <- by_bin("h4_bin", "h4")
agree_p  <- by_bin("p_bin", "p")
print(agree_h4)
print(agree_p)
cat(sprintf("overall: %.1f%% agree, %.1f%% by chance\n", 100 * mean(el_obs$agree), 100 * mean(sapply(null_bins, `[[`, "all"))))
# R2FIX RE-RUN 2026-12-02: 698 calls (149 genes) with a leave-one-out consensus; 672 agree - overall 96.3%, 49.8% by chance   (2026-12-01 rule A: 684 calls; 646 agree - 94.4%, 48.4%)
#    PP.H4      calls genes agree pct_agree pct_chance  p_perm        eQTL P          calls genes agree pct_agree pct_chance
#    0.80-0.90    161    75   155      96.3       50.0  9.999e-05     1e-6 to 3e-4      44    38    42      95.5       50.0   (2026-12-01: 160 75 152 95.0 48.9 | 44 38 42 95.5 48.9)
#    0.90-0.95    146    67   136      93.2       49.7  9.999e-05     1e-10 to 1e-6    215   117   207      96.3       49.8   (2026-12-01: 141 66 129 91.5 48.1 | 211 115 200 94.8 48.4)
#    0.95-0.99    257    94   249      96.9       49.6  9.999e-05     1e-20 to 1e-10   250   109   238      95.2       49.8   (2026-12-01: 250 92 241 96.4 48.2 | 244 109 230 94.3 48.4)
#    0.99-1       134    45   132      98.5       49.7  9.999e-05     < 1e-20          189    66   185      97.9       49.6   (2026-12-01: 133 45 124 93.2 48.2 | 185 65 174 94.1 48.1)
# no bin below 93% agreement; all bins p_perm = 9.999e-05   (2026-12-02 run; 2026-12-01: no bin below 91%)
# (older records below: before rule A)
# (run 2026-11-04) 537 calls (125 genes) with a leave-one-out consensus; 508 agree - overall 94.6%, 48.8% by chance
#    PP.H4      calls genes agree pct_agree pct_chance  p_perm        eQTL P          calls genes agree pct_agree pct_chance
#    0.80-0.90    101    55    94      93.1       49.5  9.999e-05     1e-6 to 3e-4      27    24    25      92.6       48.7
#    0.90-0.95    105    50    96      91.4       48.6  9.999e-05     1e-10 to 1e-6    163    94   153      93.9       48.6
#    0.95-0.99    206    84   201      97.6       48.4  9.999e-05     1e-20 to 1e-10   193    93   184      95.3       49.1
#    0.99-1       125    44   117      93.6       49.0  9.999e-05     < 1e-20          154    57   146      94.8       48.8
# no bin below 91% agreement; all eQTL P bins p_perm = 9.999e-05
# rerun 2026-11-04 after the PITPNC1 fix: identical observed counts (508 / 537; PP.H4 bins 93.1 / 91.4 / 97.6 / 93.6%,
# eQTL P bins 92.6 / 93.9 / 95.3 / 94.8%); chance 48.4-49.4% (PITPNC1 rows were not in this analysis's calls)

# trend within the observed calls (calls of the same gene are not independent - indicative only)
summary(glm(agree ~ I(h4 * 10), family = binomial, data = el_obs))$coefficients
summary(glm(agree ~ log10p, family = binomial, data = el_obs))$coefficients
# OR per 0.1 PP.H4 = exp(0.358) = 1.43, P = 0.31; per unit -log10 eQTL P: estimate 0.0007, P = 0.92 - no trend
# R2FIX RE-RUN 2026-12-02: OR per 0.1 PP.H4 = exp(0.221) = 1.25, P = 0.55; per unit -log10 eQTL P: 0.046, P = 0.08 - no significant trend   (2026-12-01 rule A: exp(-0.015) = 0.98, P = 0.96; -0.0007, P = 0.92)

fwrite(rbind(cbind(stratifier = "PP.H4", agree_h4), cbind(stratifier = "eQTL P", agree_p)),
       "~/git/IIBDGC_GWAS/plots/paper_tables/coloc_direction_agreement_by_coloc_strength.tsv", sep = "\t")


##############################################
# PLOT: null distributions vs observed

lv <- c("QTL datasets", "QTL studies", "cell type groups", "immune vs epithelial")
null <- rbind(t_dataset$null, t_study$null, t_group$null, t_ie$null)[, level := factor(level, lv)]
obs <- rbind(t_dataset$obs, t_study$obs, t_group$obs, t_ie$obs)[, level := factor(level, lv)]
lab <- tests[level %in% lv][, level := factor(level, lv)]

hist_panel <- function(stat, xlab, p_col, z_col) {
  ggplot(null, aes(x = .data[[stat]])) +
    geom_histogram(bins = 50, fill = "grey70") +
    geom_vline(data = obs, aes(xintercept = .data[[stat]]), colour = "firebrick", linewidth = 0.8) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = sprintf("permutation p = %.2g, z = %.1f", .data[[p_col]], .data[[z_col]])),
              hjust = -0.1, vjust = 1.5, size = 3.5) +
    facet_wrap(~ level, scales = "free") +
    theme_bw() + labs(x = xlab, y = "permutations")
}

p <- ggarrange(hist_panel("n_agree", "genes with all datasets / studies / cell type groups / compartments in the same direction", "p_perm_agree", "z_perm_agree"),
               hist_panel("mean_majority", "mean fraction of datasets / studies / cell type groups / compartments in the majority direction", "p_perm_majority", "z_perm_majority"),
               ncol = 1, labels = c("a", "b"))

ggsave(
  paste0("~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_coloc_direction_agreement_vs_chance.png"),
  p, width = 360, height = 160, dpi = 600, units = "mm", limitsize = TRUE
)

# q("no")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_s54_1.Rout
# QTL datasets agree 351 / 424 (exp 72, z 43, perm P 1e-4; was 338 / 424). Levels (agree / n): studies 221/293,
# cell groups 202/259, compartments 93/132, immune vs epithelial 76/113, same study 57/68, other studies 65/101 (P 2e-4),
# within cell type 232/249; all other P 1e-4. LOO calls 672 / 698 (149 genes) = 96.3% vs chance 49.8%; PP.H4 bins
# 96.3 / 93.2 / 96.9 / 98.5%, eQTL P bins 95.5 / 96.3 / 95.2 / 97.9%; trend P 0.55 (PP.H4), 0.08 (eQTL P).
# Figure z (a) 42.8 / 23.2 / 22.3 / 4.7; (b) 36.8 / 19.1 / 18.5 / 4.7; all p 0.0001.
