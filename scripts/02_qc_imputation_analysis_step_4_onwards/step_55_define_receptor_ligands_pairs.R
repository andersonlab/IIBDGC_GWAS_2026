# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
##########################################################################
### DEFINE LIGAND-RECEPTOR PAIRS AMONG EFFECTOR GENES
###
### Retrieve a curated list of receptors and ligands, explore how many of
### these pairs are in our list of effector genes (coloc/MR/exonic), and
### test for enrichment against random sets of protein-coding genes.
###
### Database used as ref: http://tcm.zju.edu.cn/celltalkdb/
### Paper: https://academic.oup.com/bib/article-abstract/22/4/bbaa269/5955941
###
### Version downloaded:
### File               Description                               Statistics                Download times  Latest Download   License  Size
### human_lr_pair.txt  Human ligand-receptor interaction pairs   3,399 lines, 10 columns.  2624 times      2022-10-04 18:24  GPL-3.0  355.15 Kb
###
### Shell setup (run before launching R):
###
### 
###   # singularity exec iibdgc_postprocess_10_singularity.sif
###   MEM=6000
###   bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R
###
##########################################################################

library(data.table)

rm(list = ls())

path <- "/path/to/ibdgwas/IIBDGC/"

# -------------------------------------------------------------------------
# Load ligand-receptor pairs and effector genes
# -------------------------------------------------------------------------
reli <- fread(paste0(path, "resources/celltalkdb/human_lr_pair.txt"))
reli <- as.data.frame(reli)

# Effector genes (coloc/MR/exonic), written in step_54
list_genes <- fread(paste0(path, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction.tsv.gz"))
all_genes  <- unique(list_genes$list_genes)

# Column names kept as-is: used downstream in plot_ligand_receptor_pairs_and_protein_complexes.R
reli$ligand_ibd_mr_coloc_exonic_coding         <- as.integer(reli$ligand_gene_symbol   %in% all_genes)
reli$receptor_ibd_mr_coloc_exonic_coloc_coding <- as.integer(reli$receptor_gene_symbol %in% all_genes)

table(reli$ligand_ibd_mr_coloc_exonic_coding, reli$receptor_ibd_mr_coloc_exonic_coloc_coding)
#       0    1
#   0 2985  258   (2026-12-02 run; 2026-12-01: 2981 / 262 (rule A); was 3022 / 228)
#   1  130   25   (was 125 / 23)

is_pair <- reli$ligand_ibd_mr_coloc_exonic_coding == 1 & reli$receptor_ibd_mr_coloc_exonic_coloc_coding == 1
reli$lr_pair[is_pair]
# 25 pairs (unchanged 2026-12-02 run; rule A, 2026-12-01; was 23: + CCL2_CCR4, CCL21_CCR7), printed 4 per row:
# [1] "ICAM5_ITGAL" "CCL2_CCR4" "CCL2_CCR2" "CCL2_CCR5"
# [5] "CCL13_CCR2" "CCL13_CCR5" "VTN_ITGAV" "VTN_PLAUR"
# [9] "VTN_TNFRSF11B" "VCAM1_ITGA4" "CXCL5_CXCR2" "ADAM17_MUC1"
# [13] "ICAM4_ITGAL" "ICAM4_ITGA4" "GNAS_ADCY7" "TNFSF15_TNFRSF25"
# [17] "VTN_ITGB8" "CCL21_CCR7" "PLAU_ITGAV" "PDGFB_ITGAV"
# [21] "ICAM4_ITGAV" "ADAM15_ITGAV" "CXCL5_CXCR1" "TNFSF11_TNFRSF11B"
# [25] "PLAU_PLAUR"

# -------------------------------------------------------------------------
# Background: autosomal protein-coding genes (GENCODE v44)
# -------------------------------------------------------------------------
gtf  <- rtracklayer::import(paste0(path, "post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz"))
gene <- as.data.frame(gtf)
gene <- gene[!gene$seqnames %in% c("chrX", "chrY", "chrM") &
             gene$type == "exon" & gene$gene_type == "protein_coding", ]

# Unique gene names, so a random draw never contains the same gene twice
gene_names <- unique(gene$gene_name)
length(gene_names)
# [1] 19103

# -------------------------------------------------------------------------
# Permutations: draw random gene sets of the same size as the effector list
# -------------------------------------------------------------------------
set.seed(1234)
n_iter   <- 500000
n_sample <- length(all_genes)

ligand_vec   <- reli$ligand_gene_symbol
receptor_vec <- reli$receptor_gene_symbol

iter <- vapply(seq_len(n_iter), function(i) {
    gene_tmp     <- sample(gene_names, n_sample)
    ligand_hit   <- ligand_vec   %in% gene_tmp
    receptor_hit <- receptor_vec %in% gene_tmp
    c(N_pairs_receptor_ligand = sum(ligand_hit & receptor_hit),
      N_ligand                = sum(ligand_hit),
      N_receptor              = sum(receptor_hit))
}, integer(3))
iter <- as.data.frame(t(iter))

table(iter$N_pairs_receptor_ligand)
#     0     1     2     3     4     5     6     7     8     9    10    11    12   (2026-12-02 run, 714 genes; 2026-12-01 rule A, 715 genes, in brackets)
# 16303 43598 67483 77865 75361 63833 50042 36401 24858 16586 10734  6809  4056   (2026-12-01: 16125 43350 66649 77832 75521 64156 50368 36111 25085 16636 11009 6893 4205)
#    13    14    15    16    17    18    19    20    21    22    23    24    25
#  2445  1538   889   517   283   177   102    61    26    14    10     4     4   (2026-12-01: 2503 1449 896 527 315 161 94 44 33 19 9 5 1)
#    30   (2026-12-01: 26 27)
#     1   (2026-12-01: 3 1)

# -------------------------------------------------------------------------
# Empirical p-value ((n >= observed + 1) / (n_iter + 1)) and fold
# enrichment (observed / mean of permutations)
# -------------------------------------------------------------------------
observed <- c(
    N_pairs_receptor_ligand = sum(is_pair),
    N_ligand                = sum(reli$ligand_ibd_mr_coloc_exonic_coding == 1),
    N_receptor              = sum(reli$receptor_ibd_mr_coloc_exonic_coloc_coding == 1))

enrichment <- data.frame(
    test       = names(observed),
    observed   = observed,
    expected   = colMeans(iter)[names(observed)],
    pvalue     = (colSums(sweep(as.matrix(iter[, names(observed)]), 2, observed, ">=")) + 1) / (n_iter + 1),
    row.names  = NULL)
enrichment$fold_enrichment <- enrichment$observed / enrichment$expected
enrichment
#                      test observed   expected       pvalue fold_enrichment
# 1 N_pairs_receptor_ligand       25   4.50853  1.199998e-05        5.545045   (2026-12-02 run; 2026-12-01: exp 4.523908, FE 5.526195; was 23, P 1.4e-05)
# 2                N_ligand      155 123.62195  1.618637e-01        1.253823   (2026-12-02 run; 2026-12-01: exp 123.789634, P 0.162, FE 1.252124; was 148, P 0.155)
# 3              N_receptor      283 124.14388  2.163996e-03        2.279613   (2026-12-02 run; 2026-12-01: 287, exp 124.328708, P 1.73e-03, FE 2.308397; was 251, P 0.0055)

# -------------------------------------------------------------------------
# Same test in the prioritised (core) genes: exonic | MR | coloc rank 1
# (same definition as step 65 section 2.2). Added 2026-11-11 for the text
# ("... and in the prioritised genes"). Same background and permutation as
# above, random sets of the size of the core list.
# -------------------------------------------------------------------------
core_genes <- unique(list_genes$list_genes[which(list_genes$exonic == 1 | list_genes$mr == 1 | list_genes$coloc_rank1 == 1)])
length(core_genes)

set.seed(1234)
n_sample_core <- length(core_genes)

iter_core <- vapply(seq_len(n_iter), function(i) {
    gene_tmp     <- sample(gene_names, n_sample_core)
    ligand_hit   <- ligand_vec   %in% gene_tmp
    receptor_hit <- receptor_vec %in% gene_tmp
    c(N_pairs_receptor_ligand = sum(ligand_hit & receptor_hit),
      N_ligand                = sum(ligand_hit),
      N_receptor              = sum(receptor_hit))
}, integer(3))
iter_core <- as.data.frame(t(iter_core))

observed_core <- c(
    N_pairs_receptor_ligand = sum(ligand_vec %in% core_genes & receptor_vec %in% core_genes),
    N_ligand                = sum(ligand_vec   %in% core_genes),
    N_receptor              = sum(receptor_vec %in% core_genes))

enrichment_core <- data.frame(
    test       = names(observed_core),
    observed   = observed_core,
    expected   = colMeans(iter_core)[names(observed_core)],
    pvalue     = (colSums(sweep(as.matrix(iter_core[, names(observed_core)]), 2, observed_core, ">=")) + 1) / (n_iter + 1),
    row.names  = NULL)
enrichment_core$fold_enrichment <- enrichment_core$observed / enrichment_core$expected
enrichment_core
#                      test observed  expected       pvalue fold_enrichment
# 1 N_pairs_receptor_ligand       15  1.308406 5.999988e-06       11.464331   (core 385 genes, 2026-12-02 run; 2026-12-01: core 384, exp 1.302618, FE 11.515272; was 12 of 369)
# 2                N_ligand      107 66.687868 5.780788e-02        1.604490   (2026-12-02 run; 2026-12-01: exp 66.523288, P 0.0574, FE 1.608459; was 100, P 0.072)
# 3              N_receptor      250 66.893008 1.079998e-04        3.737311   (2026-12-02 run; 2026-12-01: exp 66.714808, P 1.06e-04, FE 3.747294; was 208, P 7.7e-04)

reli$lr_pair[ligand_vec %in% core_genes & receptor_vec %in% core_genes]
# 15 core pairs (unchanged 2026-12-02 run; rule A; was 12: + CCL2_CCR4, CXCL5_CXCR2, CCL21_CCR7), 5 per row:
# [1] "ICAM5_ITGAL" "CCL2_CCR4" "CCL2_CCR2" "CCL13_CCR2" "VTN_ITGAV"
# [6] "VTN_PLAUR" "VTN_TNFRSF11B" "VCAM1_ITGA4" "CXCL5_CXCR2" "TNFSF15_TNFRSF25"
# [11] "VTN_ITGB8" "CCL21_CCR7" "PDGFB_ITGAV" "CXCL5_CXCR1" "TNFSF11_TNFRSF11B"

# -------------------------------------------------------------------------
# (NOT RUN) Receptors whose ligands activate downstream JAK/STAT
# -------------------------------------------------------------------------
# Used as ref: A. Salas, C. Hernandez-Rocha, M. Duijvestein, W. Faubion, D. McGovern, S. Vermeire, et al.
# Nat Rev Gastroenterol Hepatol 2020 Vol. 17 Issue 6 Pages 323-337
# Accession Number: 32203403 DOI: 10.1038/s41575-020-0273-0

# CSF3 encodes for G-CSF
# CSF2 encodes for GM-CSF
# GH1 encodes for GH
# LEP encodes for leptin

# NOTE: ligand_ibd_region / receptor_ibd_region are not created in this
# script; they need to be added before running this block.

# ligands<-c("IL2","IL4","IL7","IL9","IL15","IL21","IL12","IL23","IL10","IL19","IL20","IL22","IL26","EPO","TPO","CSF3","CSF2","GH1","LEP",
#            "IL3","IL5","IL6","IL11","IL13","OSM","LIF",
#            "IFNA1","IFNA10","IFNA13","IFNA14","IFNA16","IFNA17","IFNA2","IFNA21","IFNA4","IFNA5","IFNA6","IFNA7","IFNA8",
#            "IFNB1","IFNG")

# reli$jak_stat<-0
# reli$jak_stat[which(reli$ligand_gene_symbol %in% ligands)]<-1

# reli[which(reli$jak_stat==1 & (reli$ligand_ibd_mr_coloc_exonic_coding==1 | reli$receptor_ibd_mr_coloc_exonic_coloc_coding==1)),
#      c("lr_pair","ligand_gene_symbol","receptor_gene_symbol",
#        "ligand_ibd_mr_coloc_exonic_coding","receptor_ibd_mr_coloc_exonic_coloc_coding","ligand_ibd_region","receptor_ibd_region")]

# reli[which(reli$ligand_ibd_mr_coloc_exonic_coding==1 & reli$receptor_ibd_mr_coloc_exonic_coloc_coding==0 & reli$receptor_ibd_region==1),]
# reli[which(reli$ligand_ibd_mr_coloc_exonic_coding==0 & reli$ligand_ibd_region==1 & reli$receptor_ibd_mr_coloc_exonic_coloc_coding==1),]

fwrite(reli, "~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_human_lr_pair_edited.txt",
    col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# -------------------------------------------------------------------------
# Flag ligands and receptors in the list of effector genes
# -------------------------------------------------------------------------
list_genes$ligand_gene   <- as.integer(list_genes$list_genes %in% reli$ligand_gene_symbol)
list_genes$receptor_gene <- as.integer(list_genes$list_genes %in% reli$receptor_gene_symbol)

table(list_genes$ligand_gene)
#   0   1
# 687  27   (2026-12-02 run; 2026-12-01: 688 / 27 (rule A); was 647 / 26)
table(list_genes$receptor_gene)
#   0   1
# 662  52   (2026-12-02 run; 2026-12-01: 662 / 53; was 626 / 47)

dim(list_genes)
# [1] 714  24   (2026-12-02 run; 2026-12-01: 715 x 24 (rule A); was 673 x 24)

fwrite(list_genes,
    paste0(path, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor.tsv.gz"),
    col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

q("no")


##########################################################################
# Plot these and step_56_define_protein_complexes.R outputs with:
# ~/git/IIBDGC_GWAS/scripts/other/plot_ligand_receptor_pairs_and_protein_complexes.R
##########################################################################

# 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
# plots/tmp_logs_scorefix/rerun_coloc_rule_A_s55.Rout (2026-12-01 12:39); previous values in brackets. Comment blocks were
# rewritten with the same number of lines (the chain runs lines 1-223); this note is at the end for the same reason.
# Pre-edit copy: scripts/deprecated/deprecated_step_55_define_receptor_ligands_pairs_before_H7_comments_2026_12_01.R


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_s55.Rout (lines 1-223)
# UNCHANGED by the fix: core 15 pairs (exp 1.31, FE 11.5, P 6e-6; core n 385); all genes 25 (exp 4.51, FE 5.55, P 1.2e-5)
