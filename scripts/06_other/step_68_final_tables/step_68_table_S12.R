# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S12: PATHWAYS, CD VS UC
###
### Source: step 65 (step_65_run_pathway_enrichement_gsea.R, section 4.1, "CD vs UC across all pathways significant"),
### written to the repo: ~/git/IIBDGC_GWAS/plots/pathways/gsea_cd_vs_uc_all_significant_pathways.txt.gz
### Every pathway significant (padj_core < 0.05, Table S11) in CD or UC, with its CD and UC enrichment, and a direct
### CD vs UC contrast: genes shared by CD and UC count equally in both, so a difference can only come from the CD-only
### and UC-only genes; Fisher's exact test per pathway on (in pathway or not) x (CD-only or UC-only gene), within the
### background, BH across these pathways. Core genes (main) and all candidate effector genes (sensitivity).
### One row per pathway, sorted by fisher_p_core as in the source. Columns as in the source, reordered (pathway
### description, CD and UC enrichment, Fisher core, Fisher all). Missing values: empty gene lists written NA.
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
### 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
### (plots/tmp_logs_scorefix/rerun_ruleA_S12.Rout, job of other/rerun_step68_after_rule_A_2026_12_01.sh); old values in
### brackets. Pre-edit copy: scripts/deprecated/deprecated_step_68_table_S12_before_H7_comments_2026_12_01.R
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

src <- "~/git/IIBDGC_GWAS/plots/pathways/gsea_cd_vs_uc_all_significant_pathways.txt.gz"

fisher_cols <- function(s) paste0(c("n_cd_only_in_pathway_", "n_uc_only_in_pathway_", "cd_only_genes_in_pathway_",
                                    "uc_only_genes_in_pathway_", "fisher_or_", "fisher_p_", "fisher_fdr_"), s)
s11_cols <- c("pathway", "subcategory", "size", "significant_in",
              "padj_core_cd", "fold_enrichment_core_cd", "overlap_genes_core_cd",
              "padj_core_uc", "fold_enrichment_core_uc", "overlap_genes_core_uc",
              fisher_cols("core"), "fisher_more_in", fisher_cols("all"))

d <- fread(src, colClasses = list(character = grep("genes", c(s11_cols), value = TRUE),
                                  numeric = c("fisher_fdr_core", "fisher_fdr_all")))
cat(sprintf("%d rows from %s (written %s)\n", nrow(d), src, format(file.mtime(path.expand(src)), tz = "UTC")))
cat("columns left out:", paste(setdiff(names(d), s11_cols), collapse = ", "), "\n")
s11 <- select_columns(d, s11_cols, "Table S12")

# checks: one row per pathway; significant_in follows the CD / UC padj; FDR = BH of the Fisher P over these pathways;
# gene counts match the lists; fisher_more_in follows the core odds ratio
n_g <- function(x) fifelse(is.na(x) | x == "", 0L, lengths(strsplit(x, "|", fixed = TRUE)))
stopifnot(!anyDuplicated(s11$pathway),
          identical(s11$significant_in, fifelse(s11$padj_core_cd < 0.05 & s11$padj_core_uc < 0.05, "both",
                                                fifelse(s11$padj_core_cd < 0.05, "CD", fifelse(s11$padj_core_uc < 0.05, "UC", NA_character_)))),
          all(abs(p.adjust(s11$fisher_p_core, "BH") - s11$fisher_fdr_core) < 1e-10),
          all(abs(p.adjust(s11$fisher_p_all, "BH") - s11$fisher_fdr_all) < 1e-10),
          all(n_g(s11$cd_only_genes_in_pathway_core) == s11$n_cd_only_in_pathway_core),
          all(n_g(s11$uc_only_genes_in_pathway_core) == s11$n_uc_only_in_pathway_core),
          all(n_g(s11$cd_only_genes_in_pathway_all) == s11$n_cd_only_in_pathway_all),
          all(n_g(s11$uc_only_genes_in_pathway_all) == s11$n_uc_only_in_pathway_all),
          identical(s11$fisher_more_in, fifelse(s11$n_cd_only_in_pathway_core + s11$n_uc_only_in_pathway_core == 0, "none",
                                                fifelse(s11$fisher_or_core > 1, "CD", fifelse(s11$fisher_or_core < 1, "UC", "equal")))))

# the S11 source must give the same pathways: every pathway significant (core) in CD or UC
s10_src <- fread("~/git/IIBDGC_GWAS/plots/pathways/gsea_enrichment_core_genes.txt.gz", select = c("phenotype", "pathway", "padj_core"))
stopifnot(setequal(s11$pathway, s10_src[phenotype %in% c("CD", "UC") & padj_core < 0.05, unique(pathway)]))

cat("\npathways by where significant and by the phenotype with more of its specific genes (core):\n")
print(s11[, .N, keyby = .(significant_in, fisher_more_in)])
cat("Fisher P < 0.05 / FDR < 0.05: core", sum(s11$fisher_p_core < 0.05), "/", sum(s11$fisher_fdr_core < 0.05),
    "; all genes", sum(s11$fisher_p_all < 0.05), "/", sum(s11$fisher_fdr_all < 0.05), "\n")
print(s11[fisher_p_core < 0.05 | fisher_p_all < 0.05, .(pathway, significant_in, n_cd_only_in_pathway_core, n_uc_only_in_pathway_core, fisher_p_core, fisher_fdr_core, fisher_p_all)])
# expected (step 65, stage 3 run 2026-12-01, after the score fix + rule A): 114 pathways (both 64, CD 15, UC 35);
# Fisher core P < 0.05: 1 (REACTOME_LEISHMANIA_INFECTION, 0 CD-only vs 4 UC-only genes, P 0.035; all genes P 0.037),
# FDR < 0.05: 0, core and all genes; Table_S12.tsv 114 x 25
# (chain B 2026-11-19: 109 pathways, both 60 / CD 14 / UC 35, P 0.037 / 0.041; 2026-11-04: 117, 66 / 19 / 32, P 0.040)

write_table(s11, "Table_S12.tsv")
write_dictionary(s11, "S12")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_r2fix_S12.Rout
# 114 rows; significant_in x fisher_more_in: CD/CD 15, UC/UC 32, UC/none 3, both/CD 15 (was 14), both/UC 25 (was 26),
# both/none 24; Fisher P < 0.05 core 1 (REACTOME_LEISHMANIA_INFECTION, P 0.039, FDR 1), FDR < 0.05 none
