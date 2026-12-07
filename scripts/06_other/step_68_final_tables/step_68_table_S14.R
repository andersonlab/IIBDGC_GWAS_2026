# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S14: DRUGS TARGETING CORE GENES IN TRIALS FOR OTHER DISEASES, NOT FOR IBD
###
### Source: step 58 (step_58_annotate_drug_targets_from_otar_26.03.R, "Drugs targeting effector genes with direct
### evidence, outside IBD"): final_tables/list_drugs_genes_pairs_noibd_clinical_trials.tsv.gz
### Open Targets 26.03 clinical indications of drugs whose target is a core gene (coloc rank 1, exonic or MR), for
### indications other than IBD / CD / UC, excluding any drug ever tested in IBD at any stage (those are in Table S13);
### drugs mapped to their parent compound. Mechanism of action matched on (drug, target), harmonised to activator /
### inhibitor / other, and compared with the direction of effect of the gene in IBD (coloc and MR, as S8
### direction_effect_combined). One row per drug, target and mechanism (a drug can have several mechanisms on one
### target), sorted by gene, concordance, drug name. Missing values: NA (no mechanism, conflicting or missing
### direction -> concordance NA).
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
### 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
### (plots/tmp_logs_scorefix/rerun_ruleA_S14.Rout, job of other/rerun_step68_after_rule_A_2026_12_01.sh); old values in
### brackets. Pre-edit copy: scripts/deprecated/deprecated_step_68_table_S14_before_H7_comments_2026_12_01.R
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

src <- paste0(path_tables, "list_drugs_genes_pairs_noibd_clinical_trials.tsv.gz")
s13_cols <- c("drugId", "drug_name", "targetId", "gene_name", "actionType", "mechanism_action_hm",
              "direction_ibd", "drug_ibd_direction_concordance")

d <- fread(src, na.strings = c("", "NA"))
cat(sprintf("%d rows from %s (written %s)\n", nrow(d), src, format(file.mtime(src), tz = "UTC")))
cat("columns left out:", paste(setdiff(names(d), s13_cols), collapse = ", "), "\n")
s13 <- select_columns(d, s13_cols, "Table S14")
s13 <- unique(s13)
cat("rows after dropping duplicates over the table's columns:", nrow(s13), "\n")

# core genes and IBD directions from the current S8 source (as step 58)
eg <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"),
            select = c("list_genes", "coloc_rank1", "exonic", "mr", "direction_effect_colocalization", "direction_effect_gsmr"))
core <- eg[coloc_rank1 == 1 | exonic == 1 | mr == 1, list_genes]
eg[, direction_ibd := vapply(strsplit(paste(direction_effect_colocalization, direction_effect_gsmr, sep = ";"), ";"),
                             function(x) { x <- sort(unique(x[x %in% c("opposite", "same")])); if (length(x)) paste(x, collapse = ";") else NA_character_ },
                             character(1))]

act <- c("ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "EXOGENOUS PROTEIN", "POSITIVE ALLOSTERIC MODULATOR")
inh <- c("ANTAGONIST", "ANTISENSE INHIBITOR", "BLOCKER", "INHIBITOR", "NEGATIVE ALLOSTERIC MODULATOR")
stopifnot(all(s13$gene_name %in% core),
          identical(s13$direction_ibd, eg$direction_ibd[match(s13$gene_name, eg$list_genes)]),
          identical(s13$mechanism_action_hm, fifelse(s13$actionType %in% act, "activator", fifelse(s13$actionType %in% inh, "inhibitor", "other"))),
          identical(s13$drug_ibd_direction_concordance,
                    fcase(s13$mechanism_action_hm == "activator" & s13$direction_ibd == "opposite", 1L,
                          s13$mechanism_action_hm == "inhibitor" & s13$direction_ibd == "same", 1L,
                          s13$mechanism_action_hm == "activator" & s13$direction_ibd == "same", 0L,
                          s13$mechanism_action_hm == "inhibitor" & s13$direction_ibd == "opposite", 0L,
                          default = NA_integer_)))
# no drug of Table S13 (drugs tested in IBD), when its source has been written
f12 <- paste0(path_tables, "ibd_drug_target_pairs_clinical_stage_otar_26.03.tsv.gz")
if (file.exists(f12)) {
  stopifnot(!any(s13$drugId %in% fread(f12, select = "drugId")$drugId))
  cat("no drug shared with the Table S13 source\n")
} else cat("Table S13 source not written yet: overlap with IBD drugs not checked\n")

multi <- s13[, .N, by = .(drugId, targetId)][N > 1]
if (nrow(multi)) { cat("drug-target pairs with more than one mechanism:\n"); print(s13[multi, on = .(drugId, targetId)]) }
n_noname <- sum(is.na(s13$drug_name))
cat("rows without a drug name:", n_noname, "\n")

cat(sprintf("\n%d rows, %d drug-target pairs, %d drugs, %d genes\n", nrow(s13), uniqueN(s13[, .(drugId, targetId)]),
            uniqueN(s13$drugId), uniqueN(s13$gene_name)))
cat("concordance:\n"); print(table(s13$drug_ibd_direction_concordance, useNA = "ifany"))
cat("concordant: drugs", s13[drug_ibd_direction_concordance == 1, uniqueN(drugId)], ", genes",
    s13[drug_ibd_direction_concordance == 1, uniqueN(gene_name)], "\n")
# expected (step 58, OTAR 26.03; rule A run 2026-12-01): 249 rows / pairs, 222 drugs, 50 genes; concordance 0 93,
# 1 85, NA 71; concordant 71 drugs, 21 genes; Table_S14.tsv 249 x 8
# (before: 237 rows, 214 drugs, 44 genes; 0 92, 1 83, NA 62; concordant 69 drugs, 19 genes)

setorder(s13, gene_name, -drug_ibd_direction_concordance, drug_name, drugId, na.last = TRUE)
write_table(s13, "Table_S14.tsv")
write_dictionary(s13, "S14")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_r2fix_S14.Rout
# 249 pairs, 222 drugs, 50 genes; concordance 0 / 1 / NA = 93 / 87 / 69; concordant drugs 73 (was 71), genes 22 (was 21)
# (S9 166 rows, S13 321 rows and Source_data_mr_genes are byte-identical to the pre-fix copies)
