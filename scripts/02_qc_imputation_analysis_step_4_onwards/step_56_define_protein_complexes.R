# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
##########################################################################
### DEFINE PROTEIN COMPLEXES AMONG EFFECTOR GENES
###
### Retrieve a curated list of protein complexes (CORUM), explore how many
### complexes contain our effector genes (coloc/MR/exonic), and test each
### complex for enrichment of effector genes (hypergeometric test).
###
### Database used as ref: https://mips.helmholtz-muenchen.de/corum/
### Paper: https://academic.oup.com/nar/article/53/D1/D651/7889246
###
### Version downloaded: News (03.09.2024): The latest CORUM 5.0 release is now available, featuring 7,193 mammalian protein complexes derived from 5,299 unique genes. In this update, we have integrated drug targets from approved drugs,
### as provided by DrugCentral. Our current analysis includes 725 drug targets, identifying 1975 instances where drugs influence the formation or function of protein complexes.
###
### Shell setup (run before launching R):
###
###   # singularity exec iibdgc_postprocess_10_singularity.sif
###   MEM=6000
###   bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R
###
##########################################################################

library(data.table)
library(stringr)

rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"

# -------------------------------------------------------------------------
# Load protein complexes and effector genes
# -------------------------------------------------------------------------
pcom <- fread(paste0(path_gwas, "resources/corum/corum_humanComplexes.txt"))
pcom <- as.data.frame(pcom)
dim(pcom)
# [1] 5513   34   (2026-12-01 log)

# Complexes are identified downstream by their subunit string, so keep one
# row per (subunits, drugs) combination
pcom <- unique(pcom[, c("subunits_gene_name", "subunits_drugs")])
dim(pcom)

# Effector genes, written in step_55
list_genes <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor.tsv.gz"))
list_genes <- as.data.frame(list_genes)
effector_genes <- unique(list_genes$list_genes)

# -------------------------------------------------------------------------
# Hypergeometric background
# -------------------------------------------------------------------------
# Unique, non-empty subunit genes per complex
complex_genes <- lapply(str_split(pcom$subunits_gene_name, ";"), function(g) unique(g[g != ""]))

# Background: union of all genes in any complex
p_genes <- unique(unlist(complex_genes))
Np <- length(p_genes)

# Effector genes that are part of at least one complex
mp <- sum(effector_genes %in% p_genes)

# -------------------------------------------------------------------------
# Complex-centric table: one row per complex, P(X >= n_ibd_genes_complex)
# -------------------------------------------------------------------------
prc <- data.frame(
    protein_complex      = pcom$subunits_gene_name,
    n_ibd_genes_complex  = vapply(complex_genes, function(g) sum(g %in% effector_genes), integer(1)),
    n_genes_complex      = lengths(complex_genes),
    protein_complex_drug = pcom$subunits_drugs,
    stringsAsFactors     = FALSE
)
prc$p_value <- phyper(prc$n_ibd_genes_complex - 1, prc$n_genes_complex, Np - prc$n_genes_complex, mp,
                      lower.tail = FALSE)
prc$q_value <- p.adjust(prc$p_value, method = "BH")
dim(prc)
# [1] 5432    6 

summary(prc$q_value)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
#  0.4195  1.0000  1.0000  0.9943  1.0000  1.0000   (2026-12-02 run; 2026-12-01: min 0.4253, mean 0.9944 (rule A); min was 0.3540)

# NO SIGNIFICANT RESULTS AFTER MULTIPLE TEST CORRECTION

# dim(prc[prc$p_value < 0.05 & prc$n_ibd_genes_complex > 1, ])
# [1] 83  6

# dim(prc[prc$p_value < 0.05 & prc$n_ibd_genes_complex > 1 & prc$n_genes_complex > 2, ])
# [1] 73  6

dim(prc[prc$n_ibd_genes_complex > 1 & prc$n_genes_complex > 2, ])
# [1] 98  6   (rule A; was 91)

table(prc$n_ibd_genes_complex)
#    0    1    2    3    4
# 4651  673  102    5    1   (2026-12-02 run; 2026-12-01: 4647 677 102 5 1 (rule A); was 4666 665 96 4 1)

## how many different protein complexes with at least 1 IBD gene:
sum(prc$n_ibd_genes_complex > 0)
# [1] 781   (2026-12-02 run; 2026-12-01: 785 (rule A); was 766)

# how many complexes with at least 2 IBD genes:
sum(prc$n_ibd_genes_complex > 1)
# [1] 108   (rule A; was 101)

fwrite(prc, paste0(path_gwas, "post_imputation/2022/analysis/final_tables/protein_complexes_corum.txt.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
fwrite(prc, "~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_human_protein_complexes_corum.txt.gz",
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# -------------------------------------------------------------------------
# Gene-centric table: one row per gene in each complex with >= 1 IBD gene
# (IBD genes listed first within each complex)
# -------------------------------------------------------------------------
dat <- rbindlist(lapply(which(prc$n_ibd_genes_complex > 0), function(i) {
    g      <- complex_genes[[i]]
    is_ibd <- g %in% effector_genes
    data.table(
        list_genes           = c(g[is_ibd], g[!is_ibd]),
        ibd_gene             = c(rep(1L, sum(is_ibd)), rep(0L, sum(!is_ibd))),
        n_ibd_genes_complex  = prc$n_ibd_genes_complex[i],
        n_genes_complex      = prc$n_genes_complex[i],
        protein_complex      = prc$protein_complex[i],
        protein_complex_drug = prc$protein_complex_drug[i],
        p_value              = prc$p_value[i]
    )
}))
dim(dat)
# [1] 3963    7   (2026-12-02 run; 2026-12-01: 3978 (rule A); was 3781)

## how many different IBD proteins in any complex:
length(unique(dat$list_genes[dat$ibd_gene == 1]))
# [1] 219   (2026-12-02 run; 2026-12-01: 220 (rule A); was 207)

fwrite(dat, paste0(path_gwas, "post_imputation/2022/analysis/final_tables/protein_complexes_ibd_genes_corum.txt.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# -------------------------------------------------------------------------
# Flag protein complex membership in the effector genes table
# -------------------------------------------------------------------------
list_genes$protein_complex_gene <- as.integer(list_genes$list_genes %in% dat$list_genes[dat$ibd_gene == 1])

table(list_genes$protein_complex_gene)
#   0   1
# 495 219   (2026-12-02 run, 714 genes; 2026-12-01: 495 220 (rule A, 715 genes); was 466 207)

fwrite(list_genes, paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

q("no")


##########################################################################
# Plot these and step_55_define_receptor_ligands_pairs.R outputs with:
# ~/git/IIBDGC_GWAS/scripts/other/plot_ligand_receptor_pairs_and_protein_complexes.R
##########################################################################

# 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
# plots/tmp_logs_scorefix/rerun_coloc_rule_A_s56.Rout (2026-12-01 12:39); previous values in brackets. Same number of
# lines (the chain runs lines 1-148); this note is at the end for the same reason. The commented-out dim() lines
# (83 / 73) were not run and are unchanged.
# Pre-edit copy: scripts/deprecated/deprecated_step_56_define_protein_complexes_before_H7_comments_2026_12_01.R


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_s56.Rout (lines 1-148)
# CORUM complexes with an IBD gene 219 (was 220); protein_complexes_ibd_genes_corum 3,963 rows (was 3,978)
