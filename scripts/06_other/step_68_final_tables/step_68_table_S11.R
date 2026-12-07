# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S11: PATHWAY ENRICHMENT (IBD, CD, UC)
###
### Source: step 65 (step_65_run_pathway_enrichement_gsea.R, section 4.1), written to the repo:
###   ~/git/IIBDGC_GWAS/plots/pathways/gsea_enrichment_core_genes.txt.gz
### Over-representation test (fgsea::fora, hypergeometric, BH-adjusted within phenotype) of the candidate effector
### genes in MSigDB Hallmark and C2 canonical pathways (BioCarta, KEGG, PID, Reactome, WikiPathways), 2,994 pathways
### with >= 2 genes in the background (protein-coding genes in the IBD regions +/- 500 kb). Main analysis = core genes
### (exonic, MR or coloc rank 1); sensitivity = all candidate effector genes. Per phenotype: IBD = all genes; CD / UC =
### genes from IBD and CD (UC) signals.
### One row per phenotype and pathway, IBD / CD / UC stacked (filter on `phenotype`), sorted by phenotype then
### padj_core. The source's CD_ONLY / UC_ONLY rows (genes specific to one disease, for the CD vs UC comparison; no
### significant pathway) are left out. Missing values: empty gene lists (no overlap) are written NA.
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
### 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
### (plots/tmp_logs_scorefix/rerun_ruleA_S11.Rout, job of other/rerun_step68_after_rule_A_2026_12_01.sh); old values in
### brackets. Pre-edit copy: scripts/deprecated/deprecated_step_68_table_S11_before_H7_comments_2026_12_01.R
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

src <- "~/git/IIBDGC_GWAS/plots/pathways/gsea_enrichment_core_genes.txt.gz"
phenos <- c("IBD", "CD", "UC")

s10_cols <- c("phenotype", "pathway", "category", "subcategory", "size",
              "n_genes_core", "overlap_core", "fold_enrichment_core", "pval_core", "padj_core",
              "overlap_genes_core", "overlap_genes_core_novel",
              "n_genes_all", "overlap_all", "fold_enrichment_all", "pval_all", "padj_all",
              "overlap_genes_all", "overlap_genes_all_novel")

d <- fread(src, colClasses = list(character = c("overlap_genes_core", "overlap_genes_core_novel", "overlap_genes_all", "overlap_genes_all_novel")))
cat(sprintf("%d rows from %s (written %s)\n", nrow(d), src, format(file.mtime(path.expand(src)), tz = "UTC")))
print(d[, .N, by = phenotype])
cat("columns left out:", paste(setdiff(names(d), s10_cols), collapse = ", "), "\n")
s10 <- select_columns(d[phenotype %in% phenos], s10_cols, "Table S11")

# checks: one row per phenotype and pathway, the same pathways in each, padj = BH within phenotype, overlap counts
# match the gene lists, novel genes are a subset of the overlap
stopifnot(!anyDuplicated(s10[, .(phenotype, pathway)]), uniqueN(s10[, .N, by = phenotype]$N) == 1,
          s10[, uniqueN(n_genes_core) == 1 & uniqueN(n_genes_all) == 1, by = phenotype]$V1)
n_g <- function(x) fifelse(is.na(x) | x == "", 0L, lengths(strsplit(x, "|", fixed = TRUE)))
s10[, `:=`(bh_core = p.adjust(pval_core, "BH"), bh_all = p.adjust(pval_all, "BH")), by = phenotype]
stopifnot(s10[, all(abs(bh_core - padj_core) < 1e-10 & abs(bh_all - padj_all) < 1e-10)],
          s10[, all(n_g(overlap_genes_core) == overlap_core & n_g(overlap_genes_all) == overlap_all)],
          s10[, all(mapply(function(n, a) all(n %in% a), strsplit(fcoalesce(overlap_genes_core_novel, ""), "|", fixed = TRUE),
                           strsplit(fcoalesce(overlap_genes_core, ""), "|", fixed = TRUE)))])
s10[, c("bh_core", "bh_all") := NULL]

cat("\npathways per phenotype, significant (padj < 0.05) with the core genes (main) and all genes (sensitivity):\n")
print(s10[, .(pathways = .N, n_genes_core = n_genes_core[1], sig_core = sum(padj_core < 0.05),
              n_genes_all = n_genes_all[1], sig_all = sum(padj_all < 0.05)), by = phenotype])
# expected (step 65, stage 3 run 2026-12-01, after the score fix + rule A): 2,994 pathways; core 384 / 326 / 306
# genes, 113 / 79 / 99 significant; all 715 / 606 / 577 genes, 51 / 41 / 54 significant (IBD / CD / UC);
# Table_S11.tsv 8,982 x 19
# (chain B 2026-11-19: core 369 / 312 / 295, 108 / 74 / 95; all 673 / 571 / 546, 57 / 52 / 62)
# (2026-11-04: core 367 / 308 / 295, 109 / 85 / 98; all 671 / 561 / 543, 58 / 52 / 64)
print(s10[, .N, keyby = .(category, subcategory)][, .(category, subcategory, rows = N)])

s10[, phenotype := factor(phenotype, phenos)]
setorder(s10, phenotype, padj_core, pval_core, pathway)
s10[, phenotype := as.character(phenotype)]
write_table(s10, "Table_S11.tsv")
write_dictionary(s10, "S11")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_r2fix_S11.Rout
# 8,982 rows. core / significant: IBD 385 / 107, CD 325 / 79, UC 307 / 99; all genes: IBD 714 / 50, CD 603 / 38, UC 576 / 53
