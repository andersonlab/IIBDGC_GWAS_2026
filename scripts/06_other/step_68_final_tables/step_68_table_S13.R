# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S13: DRUG TARGETS IN CLINICAL DEVELOPMENT FOR IBD
###
### Source: step 58 (step_58_annotate_drug_targets_from_otar_26.03.R, "Drug-target pairs with an IBD indication";
### write added 2026-11-10): final_tables/ibd_drug_target_pairs_clinical_stage_otar_26.03.tsv.gz
### Open Targets 26.03 clinical indications for IBD, Crohn's disease and ulcerative colitis (28 disease IDs), drugs
### mapped to their parent compound, targets to autosomal protein-coding genes (GENCODE v44). One row per drug-target
### pair, highest clinical stage. Pairs whose target is not an autosomal protein-coding gene (incl. drugs without an
### annotated target) are not in the table, as in the step 58 tests. Sorted by clinical stage (highest first), gene,
### drug name. study_support = target is a core gene (coloc rank 1, exonic or MR; as Table S8); complex_support =
### target shares a CORUM complex with a core gene (and is not one).
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
### 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
### (plots/tmp_logs_scorefix/rerun_ruleA_S13.Rout, job of other/rerun_step68_after_rule_A_2026_12_01.sh); old values in
### brackets. Pre-edit copy: scripts/deprecated/deprecated_step_68_table_S13_before_H7_comments_2026_12_01.R
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

src <- paste0(path_tables, "ibd_drug_target_pairs_clinical_stage_otar_26.03.tsv.gz")
s12_cols <- c("drugId", "drug_name", "targetId", "gene_name", "maxClinicalStage_rec", "phase_3_4",
              "study_support", "complex_support", "complex_core_genes",
              # complexes of <= 5 subunits only (2026-11-18): the support definition used in the text
              "complex_support_max5", "complex_core_genes_max5")

d <- fread(src, na.strings = c("", "NA"), colClasses = list(character = c("drug_name", "complex_core_genes", "complex_core_genes_max5")))
cat(sprintf("%d rows from %s\n", nrow(d), src))
cat("columns left out:", paste(setdiff(names(d), s12_cols), collapse = ", "), "\n")
s12 <- select_columns(d, s12_cols, "Table S13")

# core genes as in Table S8 / step 58: coloc rank 1, exonic or MR
eg <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"),
            select = c("list_genes", "coloc_rank1", "exonic", "mr"))
core <- eg[coloc_rank1 == 1 | exonic == 1 | mr == 1, list_genes]

stopifnot(!anyDuplicated(s12[, .(drugId, targetId)]), !anyNA(s12[, .(drugId, targetId, gene_name, maxClinicalStage_rec)]),
          all(s12$maxClinicalStage_rec %in% 1:4),
          identical(s12$phase_3_4, as.integer(s12$maxClinicalStage_rec >= 3)),
          identical(s12$study_support, as.integer(s12$gene_name %in% core)),
          all(s12$study_support + s12$complex_support <= 1),
          identical(is.na(s12$complex_core_genes), s12$complex_support == 0),
          all(unlist(strsplit(na.omit(s12$complex_core_genes), "|", fixed = TRUE)) %in% core),
          all(s12$complex_support_max5 <= s12$complex_support),
          identical(is.na(s12$complex_core_genes_max5), s12$complex_support_max5 == 0),
          all(unlist(strsplit(na.omit(s12$complex_core_genes_max5), "|", fixed = TRUE)) %in% core))
n_noname <- sum(is.na(s12$drug_name) | s12$drug_name == "")
cat("pairs without a drug name in OTAR drug_molecule:", n_noname, "\n")
if (n_noname) print(s12[is.na(drug_name) | drug_name == "", .(drugId, gene_name)])

cat(sprintf("\n%d drug-target pairs, %d drugs, %d target genes\n", nrow(s12), uniqueN(s12$drugId), uniqueN(s12$gene_name)))
cat("clinical stage:\n"); print(table(s12$maxClinicalStage_rec))
cat("phase 3/4 x study_support:\n"); print(table(phase_3_4 = s12$phase_3_4, study_support = s12$study_support))
cat("study_support x complex_support:\n"); print(table(study_support = s12$study_support, complex_support = s12$complex_support))
sup5 <- s12$study_support == 1 | s12$complex_support_max5 == 1
cat("supported, direct or complex <= 5 subunits (text):", sum(sup5), "pairs;", sum(s12$phase_3_4[sup5]), "phase 3/4 vs",
    sum(s12$phase_3_4[!sup5]), "of", sum(!sup5), "unsupported (expected 118, 55 vs 56 of 203)\n")
print(fisher.test(table(sup5, s12$phase_3_4)[2:1, 2:1]))
# expected (step 58, OTAR 26.03; rule A run 2026-12-01): 321 pairs, 146 drugs, 210 target genes; stage 1-4:
# 14 / 196 / 56 / 55; study_support 37 (phase 3/4: 15 of 37 vs 96 of 284) (was 34: 15 of 34 vs 96 of 287);
# complex_support 84 (was 87); supported direct or complex <= 5 subunits 118, 55 phase 3/4 vs 56 of 203 (unchanged),
# Fisher OR 2.29 (1.38-3.79), P 6.6e-4; Table_S13.tsv 321 x 11

setorder(s12, -maxClinicalStage_rec, gene_name, drug_name, drugId)
write_table(s12, "Table_S13.tsv")
write_dictionary(s12, "S13")
