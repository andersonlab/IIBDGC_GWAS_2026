# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
##########################################################################
### CONTEXTUALIZE MONOGENIC GENES
###
### Test whether our effector genes (coloc/MR/exonic) are enriched for:
###   - monogenic IBD genes (Bolton, high and moderate penetrance)
###   - IBD-PID genes (Genomics England panel v8.75)
### against random sets of autosomal protein-coding genes, and annotate the
### effector gene list with monogenic status and effect direction.
###
### Shell setup (run before launching R):
###
###   # singularity exec iibdgc_postprocess_10_singularity.sif
###   MEM=8000
###   bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R
###
##########################################################################

library(data.table)
library(rtracklayer)

rm(list = ls())
set.seed(42)

path <- "/path/to/ibdgwas/IIBDGC/"

# -------------------------------------------------------------------------
# Background: autosomal protein-coding genes (GENCODE v44)
# -------------------------------------------------------------------------
gtf  <- import(paste0(path, "post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz"))
gene <- as.data.frame(gtf)
gene <- gene[!gene$seqnames %in% c("chrX", "chrY", "chrM") &
             gene$type == "exon" & gene$gene_type == "protein_coding", ]

all_gene_names <- unique(gene$gene_name)
length(all_gene_names)

# -------------------------------------------------------------------------
# Effector genes, written in step_56
# -------------------------------------------------------------------------
list_genes <- as.data.frame(fread(paste0(path, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes.tsv.gz")))

# -------------------------------------------------------------------------
# Monogenic IBD genes (Bolton, high and moderate penetrance)
# -------------------------------------------------------------------------
mono <- fread(paste0(path, "resources/monogenic_pid_genes/list_monogenic_ibd_list_20260201.csv"))
mono <- mono[mono$`list_2026 (based on Bolton high, moderate penetrance)` == "bolton_high_moderate_penetrance", ]
dim(mono)
# [1] 64 22

mono_genes <- unique(mono$Gene[mono$Gene != ""])

# -------------------------------------------------------------------------
# IBD-PID genes (Genomics England)
# -------------------------------------------------------------------------
pid <- fread(paste0(path, "resources/monogenic_pid_genes/IBD_PID_GenomicsEngland_v9.91_20261014.tsv"))
pid_genes <- unique(pid[[1]][pid[[1]] != ""])
pid_genes <- pid_genes[!pid_genes %in% c("ISCA-37446-Loss","ISCA-37433-Loss")]
length(pid_genes)
# [1] 612

# -------------------------------------------------------------------------
# Restrict everything to the background, so observed and permuted counts
# are drawn from the same gene universe
# -------------------------------------------------------------------------
effector_bg <- intersect(unique(list_genes$list_genes), all_gene_names)
mono_bg     <- intersect(mono_genes, all_gene_names)
pid_bg      <- intersect(pid_genes,  all_gene_names)

# Genes dropped because they are not autosomal protein-coding in GENCODE v44
length(unique(list_genes$list_genes)) - length(effector_bg)
setdiff(mono_genes, mono_bg)
setdiff(pid_genes,  pid_bg)

n_sample <- length(effector_bg)

observed <- c(
    N_monogenic = sum(mono_bg %in% effector_bg),
    N_PID       = sum(pid_bg  %in% effector_bg))
observed

# N_monogenic       N_PID 
#           7          48   (2026-12-02 run; 2026-12-01: 7 / 49 (rule A); was 7 / 47)


# -------------------------------------------------------------------------
# Permutation test (500,000 iterations)
# -------------------------------------------------------------------------
n_iter <- 500000

iter <- replicate(n_iter, {
    sampled <- sample(all_gene_names, n_sample)
    c(N_monogenic = sum(mono_bg %in% sampled),
      N_PID       = sum(pid_bg  %in% sampled))
})
iter <- as.data.frame(t(iter))

table(iter$N_monogenic)
table(iter$N_PID)

# Empirical p-value ((n >= observed + 1) / (n_iter + 1)) and fold
# enrichment (observed / mean of permutations)
enrichment <- data.frame(
    test       = names(observed),
    observed   = observed,
    expected   = colMeans(iter)[names(observed)],
    pvalue     = (colSums(sweep(as.matrix(iter[, names(observed)]), 2, observed, ">=")) + 1) / (n_iter + 1),
    row.names  = NULL)
enrichment$fold_enrichment <- enrichment$observed / enrichment$expected
enrichment

# 2026-12-02 run (pvalue = (n >= observed + 1) / (n_iter + 1)); 2026-12-01 (rule A): 7 / 1.623758 / 1.118e-03 / 4.310987 and 49 / 17.185274 / 2.0e-06 / 2.851278; before: 7 / 1.537 / 8.2e-04 and 47 / 16.28 / 2.0e-06:
#          test observed  expected       pvalue fold_enrichment
# 1 N_monogenic        7  1.621386 1.101998e-03        4.317294
# 2       N_PID       48 17.157208 1.999996e-06        2.797658

# -------------------------------------------------------------------------
# Same test in the prioritised (core) genes: exonic | MR | coloc rank 1
# (same definition as step 65 section 2.2). Added 2026-11-11 for the text
# ("... and in the prioritised genes"). Same background and permutation as
# above, random sets of the size of the core list (in the background).
# -------------------------------------------------------------------------
core_bg <- intersect(unique(list_genes$list_genes[which(list_genes$exonic == 1 | list_genes$mr == 1 | list_genes$coloc_rank1 == 1)]),
                     all_gene_names)
n_sample_core <- length(core_bg)
n_sample_core

observed_core <- c(
    N_monogenic = sum(mono_bg %in% core_bg),
    N_PID       = sum(pid_bg  %in% core_bg))
observed_core
intersect(mono_bg, core_bg)

set.seed(42)
iter_core <- replicate(n_iter, {
    sampled <- sample(all_gene_names, n_sample_core)
    c(N_monogenic = sum(mono_bg %in% sampled),
      N_PID       = sum(pid_bg  %in% sampled))
})
iter_core <- as.data.frame(t(iter_core))

enrichment_core <- data.frame(
    test       = names(observed_core),
    observed   = observed_core,
    expected   = colMeans(iter_core)[names(observed_core)],
    pvalue     = (colSums(sweep(as.matrix(iter_core[, names(observed_core)]), 2, observed_core, ">=")) + 1) / (n_iter + 1),
    row.names  = NULL)
enrichment_core$fold_enrichment <- enrichment_core$observed / enrichment_core$expected
enrichment_core
#          test observed expected       pvalue fold_enrichment
# 1 N_monogenic        5 0.919112 2.175996e-03        5.440033   (2026-12-02 run, core 331 in background; 2026-12-01: 0.916428 / 2.178e-03 / 5.455966, core 330 (rule A); was 6, P 2.6e-04: SLC9A3 left the core)
# 2       N_PID       40 9.724966 1.999996e-06        4.113125   (2026-12-02 run; 2026-12-01: 40 / 9.696148 / 4.125350; was 40 / 9.431)

# -------------------------------------------------------------------------
# Annotate list_genes with monogenic status and effect direction
# -------------------------------------------------------------------------
table(mono$`Effect  (Uhlig JPGN 2020)`, mono$`Effect Bolton (pre-publication)`)
#               ? GOF LOF
#            1  0   0  11
# GOF        0  0   1   4
# LOF        0  2   3  41
# LOF & GOF  0  0   0   1

# Prefer Uhlig effect; fall back to Bolton where Uhlig is blank
mono$monogenic_effect <- mono$`Effect  (Uhlig JPGN 2020)`
blank <- is.na(mono$monogenic_effect) | mono$monogenic_effect == ""
mono$monogenic_effect[blank] <- mono$`Effect Bolton (pre-publication)`[blank]

table(mono$monogenic_effect)
#         GOF       LOF LOF & GOF
#   1       5        57         1

mono_effect <- unique(mono[mono$Gene != "", c("Gene", "monogenic_effect")])
stopifnot(!anyDuplicated(mono_effect$Gene))

list_genes$monogenic_ibd     <- as.integer(list_genes$list_genes %in% mono_genes)
list_genes <- merge(list_genes, mono_effect, by.x = "list_genes", by.y = "Gene", all.x = TRUE)
list_genes$monogenic_ibd_pid <- as.integer(list_genes$list_genes %in% pid_genes)

fwrite(list_genes,
       paste0(path, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

q("no")

# 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
# plots/tmp_logs_scorefix/rerun_coloc_rule_A_s57.Rout (2026-12-01 12:44); previous values in brackets. Same number of
# lines (the chain runs lines 1-184); this note is after q("no") for the same reason. Other log values (not commented
# in the code): background 19103; 130 effector genes not autosomal protein-coding; core in background 331 (2026-12-02; 330 on 12-01, 321 before);
# monogenic core genes IL10RA, IL10RB, IL2RA, LACC1, STAT3.
# Pre-edit copy: scripts/deprecated/deprecated_step_57_contextualize_monogenic_genes_before_H7_comments_2026_12_01.R


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_s57.Rout (lines 1-184)
# all genes: PID 48 (was 49), FE 2.80, P 2e-6; monogenic 7 (FE 4.32). Core: monogenic 5 (FE 5.44, P 2.2e-3), PID 40 (FE 4.11)
