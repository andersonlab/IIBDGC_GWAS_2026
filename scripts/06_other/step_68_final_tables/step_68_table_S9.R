# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S9: GENES NOMINATED VIA MR (plasma pQTL -> IBD / CD / UC)
###
### Added 2026-11-10 (user). Source: plots/paper_tables/Source_data_mr_genes.tsv, written by
### scripts/other/source_data_mr_genes.R (step 45 MR selection rebuilt from lustre; run 2026-11-10 19:41), so this
### job only reads the repo and can run locally or on the farm. Rerun source_data_mr_genes.R first if the MR, the
### signals or Table S8 change.
###
### One row per MR result: gene x pQTL dataset x phenotype (166 rows, 117 genes). Changes from the source:
###   phenotype upper case (IBD / CD / UC, as S11); pqtl_source deCODE / UKB-PPP
###   coloc_rank1 added from Table S8 (gene level)
###   direction_concordance_mr_coloc added: 1 MR direction = coloc direction, 0 different, NA no coloc or coloc
###   directions mixed (opposite;same)
### Sorted: signal-linked first, then colocalising, then gene, phenotype, dataset.
### 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
### (plots/tmp_logs_scorefix/rerun_ruleA_S9.Rout, job of other/rerun_step68_after_rule_A_2026_12_01.sh); old values in
### brackets. Pre-edit copy: scripts/deprecated/deprecated_step_68_table_S9_before_H7_comments_2026_12_01.R
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

src <- paste0(path_out, "Source_data_mr_genes.tsv")
d <- fread(src, na.strings = c("", "NA"))
cat(sprintf("%d rows from %s (written %s)\n", nrow(d), src, format(file.mtime(src), tz = "UTC")))

s8 <- fread(paste0(path_out, "Table_S8.tsv"), select = c("list_genes", "mr", "coloc", "coloc_rank1"))
stopifnot(!anyDuplicated(s8$list_genes))

d[, phenotype := toupper(phenotype)]
d[, pqtl_source := fcase(pqtl_source == "decode", "deCODE", pqtl_source == "ukb", "UKB-PPP")]
stopifnot(!anyNA(d$pqtl_source), d$phenotype %in% c("IBD", "CD", "UC"))

d[, coloc_rank1 := s8$coloc_rank1[match(gene_name, s8$list_genes)]]
d[coloc == 0, coloc_rank1 := NA_integer_]
d[, direction_concordance_mr_coloc := fcase(is.na(coloc_direction) | !coloc_direction %in% c("same", "opposite"), NA_integer_,
                                            coloc_direction == direction_effect_mr, 1L, default = 0L)]

s9_cols <- c(
  "gene_name", "phenotype", "pqtl_source", "pqtl_assay",
  # forward MR (protein -> disease)
  "n_instruments", "beta_mr", "se_mr", "p_mr", "q_mr", "direction_effect_mr",
  # reverse MR (disease -> protein)
  "n_instruments_reverse_mr", "beta_reverse_mr", "se_reverse_mr", "p_reverse_mr", "q_reverse_mr",
  # regions and signal link
  "ibd_regions", "linked_to_signal", "linked_index_variants", "linked_signal_phenotypes", "linked_instruments_r2",
  # colocalisation of the same gene
  "coloc", "coloc_rank1", "coloc_qtl_types", "coloc_index_variants", "coloc_direction", "direction_concordance_mr_coloc"
)
cat("columns left out:", paste(setdiff(names(d), s9_cols), collapse = ", "), "\n")
s9 <- select_columns(d, s9_cols, "Table S9")

# checks: one row per gene x dataset x assay x phenotype; signal-linked genes = S8 mr; coloc genes are S8 coloc genes;
# MR direction follows the sign of beta
stopifnot(!anyDuplicated(s9[, .(gene_name, pqtl_assay, phenotype)]),
          setequal(s9[linked_to_signal == 1, unique(gene_name)], s8[mr == 1, list_genes]),
          all(s9[coloc == 1, unique(gene_name)] %in% s8[coloc == 1, list_genes]),
          identical(s9$direction_effect_mr, fifelse(s9$beta_mr > 0, "same", "opposite")),
          all(s9$q_mr < 0.05), all(s9$q_reverse_mr >= 0.05))

g <- s9[, .(linked = max(linked_to_signal), coloc = max(coloc)), by = gene_name]
cat(sprintf("\n%d rows, %d genes, %d regions; signal-linked: %d results, %d genes, %d signals; colocalising genes: %d (%d also signal-linked)\n",
            nrow(s9), uniqueN(s9$gene_name), uniqueN(unlist(strsplit(na.omit(s9$ibd_regions), ";"))),
            sum(s9$linked_to_signal), sum(g$linked), uniqueN(unlist(strsplit(na.omit(s9$linked_index_variants), ";"))),
            sum(g$coloc), sum(g$coloc & g$linked)))
cat("results per dataset / phenotype:\n"); print(table(s9$pqtl_source, s9$phenotype))
cat("MR vs coloc direction, per colocalising gene (1 agree, 0 disagree, NA coloc mixed):\n")
print(s9[coloc == 1, .(phenotypes = paste(phenotype, collapse = ","), mr = paste(direction_effect_mr, collapse = ","),
                        coloc_direction = coloc_direction[1],
                        concordance = paste(direction_concordance_mr_coloc, collapse = ",")), by = gene_name])
# expected (rule A run 2026-12-01): 166 rows, 117 genes, 89 regions; 20 / 18 / 14 linked; 15 colocalising (3 linked)
# (was 14: + IL1R1); agree 9 genes (BCL2L11, CD28, CD200R1, CXCL5, IL1R1, ITGAV, RNASET2, SMAD3, TIMD4), PDCD1 UC
# agree / CD disagree, disagree APOBR, GAL3ST2, KPNA1, OMD; IL1R2 coloc mixed (opposite;same). Results per dataset:
# deCODE CD 7 / IBD 23 / UC 19, UKB-PPP 41 / 42 / 34. Table_S9.tsv 166 x 26.

setorder(s9, -linked_to_signal, -coloc, gene_name, phenotype, pqtl_source, pqtl_assay)
write_table(s9, "Table_S9.tsv")
write_dictionary(s9, "S9")
