# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S2: INDEPENDENT ASSOCIATION SIGNALS
###
### Source: joint-model table of all independent signals (step 60). One row per independent signal, sorted by
### MarkerName as in the source. Submitted as its own job by ../step_68_create_final_tables.md, which also
### describes the column groups.
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

s2_cols <- c(
  "MarkerName", "updated_region",
  "bJ_ibd", "bJ_se_ibd", "pJ_ibd", "bJ_cd", "bJ_se_cd", "pJ_cd", "bJ_uc", "bJ_se_uc", "pJ_uc",
  "phenotype", "previously_reported", "chr", "dbsnp154_eur_tier_1",
  # EUR tier 1
  "Position_b38_eur_tier_1", "A1_eur_tier_1", "A2_cd_eur_tier_1",
  "BETA_cd_eur_tier_1", "SE_cd_eur_tier_1", "P-value_cd_eur_tier_1", "Direction_ed_cd_eur_tier_1",
  "HetISq_cd_eur_tier_1", "HetChiSq_cd_eur_tier_1", "HetDf_cd_eur_tier_1", "HetPVal_cd_eur_tier_1", "rate_Neff_cd_eur_tier_1",
  "BETA_ibd_eur_tier_1", "SE_ibd_eur_tier_1", "P-value_ibd_eur_tier_1", "Direction_ed_ibd_eur_tier_1",
  "HetISq_ibd_eur_tier_1", "HetChiSq_ibd_eur_tier_1", "HetDf_ibd_eur_tier_1", "HetPVal_ibd_eur_tier_1", "rate_Neff_ibd_eur_tier_1",
  "BETA_uc_eur_tier_1", "SE_uc_eur_tier_1", "P-value_uc_eur_tier_1", "Direction_ed_uc_eur_tier_1",
  "HetISq_uc_eur_tier_1", "HetChiSq_uc_eur_tier_1", "HetDf_uc_eur_tier_1", "HetPVal_uc_eur_tier_1", "rate_Neff_uc_eur_tier_1",
  # EUR tier 2
  "Position_b38_eur_tier_2", "A1_eur_tier_2", "A2_eur_tier_2",
  "BETA_cd_eur_tier_2", "SE_cd_eur_tier_2", "P-value_cd_eur_tier_2", "Direction_ed_cd_eur_tier_2",
  "HetISq_cd_eur_tier_2", "HetChiSq_cd_eur_tier_2", "HetDf_cd_eur_tier_2", "HetPVal_cd_eur_tier_2", "rate_Neff_cd_eur_tier_2",
  "BETA_ibd_eur_tier_2", "SE_ibd_eur_tier_2", "P-value_ibd_eur_tier_2", "Direction_ed_ibd_eur_tier_2",
  "HetISq_ibd_eur_tier_2", "HetChiSq_ibd_eur_tier_2", "HetDf_ibd_eur_tier_2", "HetPVal_ibd_eur_tier_2", "rate_Neff_ibd_eur_tier_2",
  "BETA_uc_eur_tier_2", "SE_uc_eur_tier_2", "P-value_uc_eur_tier_2", "Direction_ed_uc_eur_tier_2",
  "HetISq_uc_eur_tier_2", "HetChiSq_uc_eur_tier_2", "HetDf_uc_eur_tier_2", "HetPVal_uc_eur_tier_2", "rate_Neff_uc_eur_tier_2",
  # SAS
  "Position_b38_sas", "A1_sas", "A2_sas",
  "BETA_cd_sas", "SE_cd_sas", "P-value_cd_sas", "Direction_ed_cd_sas",
  "HetISq_cd_sas", "HetChiSq_cd_sas", "HetDf_cd_sas", "HetPVal_cd_sas", "rate_Neff_cd_sas",
  "BETA_ibd_sas", "SE_ibd_sas", "P-value_ibd_sas", "Direction_ed_ibd_sas",
  "HetISq_ibd_sas", "HetChiSq_ibd_sas", "HetDf_ibd_sas", "HetPVal_ibd_sas", "rate_Neff_ibd_sas",
  "BETA_uc_sas", "SE_uc_sas", "P-value_uc_sas", "Direction_ed_uc_sas",
  "HetISq_uc_sas", "HetChiSq_uc_sas", "HetDf_uc_sas", "HetPVal_uc_sas", "rate_Neff_uc_sas",
  # EUR tier 2 + EAS + SAS (fixed effect)
  "Position_b38_eur_tier_2_eas_sas", "A1_eur_tier_2_eas_sas", "A2_eur_tier_2_eas_sas",
  "BETA_cd_eur_tier_2_eas_sas", "SE_cd_eur_tier_2_eas_sas", "P-value_cd_eur_tier_2_eas_sas", "Direction_ed_cd_eur_tier_2_eas_sas",
  "HetISq_cd_eur_tier_2_eas_sas", "HetChiSq_cd_eur_tier_2_eas_sas", "HetDf_cd_eur_tier_2_eas_sas", "HetPVal_cd_eur_tier_2_eas_sas", "rate_Neff_cd_eur_tier_2_eas_sas",
  "BETA_ibd_eur_tier_2_eas_sas", "SE_ibd_eur_tier_2_eas_sas", "P-value_ibd_eur_tier_2_eas_sas", "Direction_ed_ibd_eur_tier_2_eas_sas",
  "HetISq_ibd_eur_tier_2_eas_sas", "HetChiSq_ibd_eur_tier_2_eas_sas", "HetDf_ibd_eur_tier_2_eas_sas", "HetPVal_ibd_eur_tier_2_eas_sas", "rate_Neff_ibd_eur_tier_2_eas_sas",
  "BETA_uc_eur_tier_2_eas_sas", "SE_uc_eur_tier_2_eas_sas", "P-value_uc_eur_tier_2_eas_sas", "Direction_ed_uc_eur_tier_2_eas_sas",
  "HetISq_uc_eur_tier_2_eas_sas", "HetChiSq_uc_eur_tier_2_eas_sas", "HetDf_uc_eur_tier_2_eas_sas", "HetPVal_uc_eur_tier_2_eas_sas", "rate_Neff_uc_eur_tier_2_eas_sas",
  # MR-MEGA (EUR tier 2 + EAS + SAS)
  "Position_eur_tier_2_eas_sas_mrmega", "NEA_eur_tier_2_eas_sas_mrmega", "EA_eur_tier_2_eas_sas_mrmega",
  "P-value_association_cd_eur_tier_2_eas_sas_mrmega", "chisq_ancestry_het_cd_eur_tier_2_eas_sas_mrmega",
  "P-value_ancestry_het_cd_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_cd_eur_tier_2_eas_sas_mrmega",
  "Position_ibd_eur_tier_2_eas_sas_mrmega", "NEA_ibd_eur_tier_2_eas_sas_mrmega", "EA_ibd_eur_tier_2_eas_sas_mrmega",
  "P-value_association_ibd_eur_tier_2_eas_sas_mrmega", "chisq_ancestry_het_ibd_eur_tier_2_eas_sas_mrmega",
  "P-value_ancestry_het_ibd_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_ibd_eur_tier_2_eas_sas_mrmega",
  "Position_uc_eur_tier_2_eas_sas_mrmega", "NEA_uc_eur_tier_2_eas_sas_mrmega", "EA_uc_eur_tier_2_eas_sas_mrmega",
  "P-value_association_uc_eur_tier_2_eas_sas_mrmega", "chisq_ancestry_het_uc_eur_tier_2_eas_sas_mrmega",
  "P-value_ancestry_het_uc_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_uc_eur_tier_2_eas_sas_mrmega",
  # exonic variants in LD
  "exonic_variant_in_ld", "exonic_variant_in_ld_gene_aac", "exonic_variant_in_ld_status",
  # allele frequencies (step 60)
  "A2FREQ_ibd_sas_tier_2", "A2FREQ_CASES_ibd_sas_tier_2", "A2FREQ_CONTROLS_ibd_sas_tier_2",
  "A2FREQ_cd_sas_tier_2", "A2FREQ_CASES_cd_sas_tier_2", "A2FREQ_CONTROLS_cd_sas_tier_2",
  "A2FREQ_uc_sas_tier_2", "A2FREQ_CASES_uc_sas_tier_2", "A2FREQ_CONTROLS_uc_sas_tier_2",
  "A2FREQ_ibd_eur_tier_2", "A2FREQ_CASES_ibd_eur_tier_2", "A2FREQ_CONTROLS_ibd_eur_tier_2",
  "A2FREQ_cd_eur_tier_2", "A2FREQ_CASES_cd_eur_tier_2", "A2FREQ_CONTROLS_cd_eur_tier_2",
  "A2FREQ_uc_eur_tier_2", "A2FREQ_CASES_uc_eur_tier_2", "A2FREQ_CONTROLS_uc_eur_tier_2",
  # EAS (step 60)
  "Position_b38_eas", "A1_eas", "A2_eas", "A2FREQ_ibd_eas",
  "BETA_ibd_eas", "SE_ibd_eas", "P-value_ibd_eas",
  "BETA_cd_eas", "SE_cd_eas", "P-value_cd_eas",
  "BETA_uc_eas", "SE_uc_eas", "P-value_uc_eas"
)
length(s2_cols)
# [1] 190

s2_src <- fread(paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"))
print(dim(s2_src))
# [1] 619 227

# previously_reported, from class_signal_final_exome (step 44: the step 41 signal class updated with exome
# results) with the known / new classes of Figure 1 (scripts/other/plot_figure_1.R). A signal that is
# new but tags a previously reported exonic variant ("new_signal_known_exonic_variant", 7 signals since 2026-11-18: + IFIH1:A946T) counts as
# previously reported - this gives the 373 new signals of the main text (374 before 2026-11-18). Any other class stops the job.
known_classes <- c(
  "new_cojo_supervised_gw_significant_multiancestry_known_signal",
  "new_cojo_unsupervised_known_signal",
  "new_cojo_unsupervised_known_signal_known_exonic_variant",
  "new_cojo_unsupervised_new_signal_known_exonic_variant"
)
new_classes <- c(
  "new_cojo_supervised_gw_significant_multiancestry_new_signal",
  "new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant",
  "new_cojo_unsupervised_new_signal",
  "new_cojo_unsupervised_new_signal_new_exonic_variant"
)
stopifnot("class_signal_final_exome" %in% names(s2_src), !"previously_reported" %in% names(s2_src))
s2_src[, previously_reported := fcase(class_signal_final_exome %chin% known_classes, TRUE,
                                      class_signal_final_exome %chin% new_classes, FALSE, default = NA)]
cat("\nsignal classes (step 44) and previously_reported:\n")
print(s2_src[, .N, keyby = .(class_signal_final_exome, previously_reported)])
# step 44 (2026-11-18): known 5 + 232 + 2 + 7 = 246; new 373 (new-exonic classes 11 -> 14: + CPS1, HLX, FAM118A)
if (anyNA(s2_src$previously_reported))
  stop("signal classes not in known_classes / new_classes: ",
       paste(unique(s2_src[is.na(previously_reported)]$class_signal_final_exome), collapse = ", "), call. = FALSE)

cat("\nsource columns left out of the table:\n")
print(setdiff(names(s2_src), s2_cols))

s2 <- select_columns(s2_src, s2_cols, "Table S2")

cat("\nrows:", nrow(s2), " unique MarkerName:", uniqueN(s2$MarkerName), "\n")
print(s2[duplicated(MarkerName) | duplicated(MarkerName, fromLast = TRUE)][order(MarkerName), .(MarkerName, phenotype, updated_region)])

# numbers quoted in the main text (Supplementary Table 2): 619 signals, 373 not previously reported;
# 115 CD, 97 UC, 293 IBD unsaturated, 114 IBD saturated (step 68 run 2026-11-19, after the step 42 re-classification); before: 374 new, 121 / 108 / 285 / 105
cat("\nsignals by phenotype and previously_reported (text: 619; 373 new (374 before 2026-11-18); CD 115, UC 97, IBD unsaturated 293, IBD saturated 114 since 2026-11-19):\n")
print(addmargins(table(s2$phenotype, s2$previously_reported, useNA = "ifany")))

# P-value_<pheno>_eas = 10^-LOG10P underflows to 0 below ~1e-308 (step 60); LOG10P_<pheno>_eas is not in the table
cat("\nEAS P-values equal to 0:\n")
print(sapply(c("ibd", "cd", "uc"), function(ph) sum(s2[[paste0("P-value_", ph, "_eas")]] == 0, na.rm = TRUE)))

write_table(s2, "Table_S2.tsv")
write_dictionary(s2, "S2")
