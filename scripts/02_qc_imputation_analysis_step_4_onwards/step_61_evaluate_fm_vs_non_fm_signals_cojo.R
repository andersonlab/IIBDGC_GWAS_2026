# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 61 - FINE-MAPPED SIGNALS vs THE COJO INDEPENDENT SIGNALS
###
### Links every fine-mapping (SuSiE, tier 1 EUR array data) credible-set lead to the COJO independent
### index variants of the joint table (step 60), adds the conditional (final independent model) summary
### statistics of each lead, then the effector genes of the linked COJO signals, and the Table 1 subset.
###
###   1. FM lead -> COJO lead       the FM lead IS a COJO lead (r2 = 1), or is in LD (r2 >= 0.1) with one or
###                                 more: ld_cojo_lead_fm_lead = "fm_lead|cojo_lead|r2;..." and its r2s
###   2. credible set -> COJO lead  the best LD (largest r2) between ANY variant of the credible set and a
###                                 COJO lead: ld_cojo_lead_credible_set / _r2 (r2 = 1 where a credible-set
###                                 variant is itself a COJO lead)
###   3. conditional stats          bC, bC_se, pC of each FM lead in the final independent model, per phenotype
###   4. effector genes             of the COJO leads linked in 1 (exact match on the index variant lists),
###                                 all of them and those with MR, exonic or coloc rank-1 support
###
### Writes, in final_tables/ (names kept from the previous version; the numbers in them are historical):
###   fine_mapping_captured_by_cojo_631_indep.txt.gz     1-3, one row per FM lead
###   fine_mapping_captured_by_cojo_633_indep.txt.gz     the same plus MarkerName_indep_cojo and 4
###   table_1_finemapping_with_effector_genes.tsv.gz     the Table 1 FM signals with their linked COJO lead(s),
###                                                      effector genes and (2026-11-18) the populations of
###                                                      the linked signal(s): discovered in / supported in
###
### Before 2026-10-19 the second half read the 653-signal joint table and fine_mapping_captured_by_cojo_653_indep
### instead of the current ones, and an FM lead linked to no COJO lead was given every effector gene of the table
### (grep on an empty pattern); see the scratch copy of the previous version for the old code.
###
### 2026-12-01 (tracker H7): expected-output comments checked against the stage 3 re-run log (score fix + rule A;
### plots/tmp_logs_scorefix/rerun_coloc_score_fix_step61.Rout, other/rerun_chain_coloc_score_fix_2026_11_30_stage3.sh).
### Sections 1-3 unchanged; only the effector gene list (673 -> 715) and the FM leads with an effector gene (174 -> 175)
### changed. Pre-edit copy: scripts/deprecated/deprecated_step_61_evaluate_fm_vs_non_fm_signals_cojo_before_H7_comments_2026_12_01.R
###############################################################################################################


# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=15000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q yesterday R

library(data.table)
rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_tables <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/")
path_fm <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/fine_mapping/")
pheno <- c("ibd", "cd", "uc")

# the COJO independent signals (step 60)
all <- fread(paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"))
dim(all)
# [1] 619 227

leads <- unique(all$MarkerName)

# every credible-set variant of the fine-mapping, and the leads
fm_all <- fread(paste0(path_fm, "tier1_EUR_array_data_fine_mapping_results_08_16_2025_list_of_variants.csv"))
dim(fm_all)
# [1] 7221   51
fm_all[, region_signal := paste(region_label, CS_index, sep = "_")]
fm_all <- fm_all[, .(MarkerName, region_signal, CS_index, alpha_lead, lead)]
table(fm_all$lead)
# FALSE  TRUE
#  6953   268

fm <- fm_all[lead == TRUE]
if (anyDuplicated(fm$region_signal)) stop("more than one lead for a credible set")
dim(fm)
# [1] 268   5


##############################################
# LD (r2 >= 0.1) between the conditional variants and the fine-mapping variants
# see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_40_evaluate_fine_mapping_results.R

ld <- rbindlist(lapply(1:22, function(chr) {
  f <- paste0(path_gwas, "post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr", chr,
              "_list_tier_2_unsupervised_conditional_variants_for_ld_with_fm_with_old_data.ld")
  if (!file.exists(f)) stop("missing ", f)
  x <- fread(f, header = TRUE)
  x[R2 >= 0.1, .(SNP_A, SNP_B, R2)]
}))
dim(ld)
# [1] 1305    3

# both directions, the second variant a COJO lead: x = any variant, y = a COJO lead in LD with it
ld_to_lead <- rbind(ld[, .(x = SNP_A, y = SNP_B, R2)], ld[, .(x = SNP_B, y = SNP_A, R2)])[y %in% leads]


##############################################
# 1.- FM LEAD -> COJO LEAD

fm[, `:=`(ld_cojo_lead_fm_lead = NA_character_, ld_cojo_lead_fm_lead_r2 = NA_character_)]
fm[MarkerName %in% leads, `:=`(ld_cojo_lead_fm_lead = paste(MarkerName, "1", sep = "|"), ld_cojo_lead_fm_lead_r2 = "1")]

by_ld <- ld_to_lead[x %in% fm[!MarkerName %in% leads, MarkerName]][order(x, -R2)][
  , .(ids = paste(x, y, R2, sep = "|", collapse = ";"), r2 = paste(R2, collapse = ";")), by = x]
fm[by_ld, on = .(MarkerName = x), `:=`(ld_cojo_lead_fm_lead = i.ids, ld_cojo_lead_fm_lead_r2 = i.r2)]

cat(sprintf("FM leads: %d; a COJO lead itself %d, in LD with one %d, linked to none %d\n",
            nrow(fm), fm[MarkerName %in% leads, .N], nrow(by_ld), fm[is.na(ld_cojo_lead_fm_lead), .N]))
# FM leads: 268; a COJO lead itself 83, in LD with one 166, linked to none 19

table(fm$CS_index[is.na(fm$ld_cojo_lead_fm_lead)])
# 1 2 3 4 7 9
# 9 4 2 2 1 1


##############################################
# 2.- CREDIBLE SET -> COJO LEAD (best r2 over the whole credible set)

cs_ld <- merge(fm_all[, .(region_signal, MarkerName)], ld_to_lead, by.x = "MarkerName", by.y = "x")
# a credible-set variant that is itself a COJO lead is linked at r2 = 1
cs_self <- fm_all[MarkerName %in% leads, .(MarkerName, region_signal, y = MarkerName, R2 = 1)]
cs_ld <- rbind(cs_ld, cs_self, use.names = TRUE)
cs_best <- cs_ld[, .SD[R2 == max(R2)], by = region_signal][
  , .(ids = paste(unique(paste(MarkerName, y, R2, sep = "|")), collapse = ";"), r2 = max(R2)), by = region_signal]
fm[cs_best, on = "region_signal", `:=`(ld_cojo_lead_credible_set = i.ids, ld_cojo_lead_credible_set_r2 = i.r2)]
# the FM lead itself a COJO lead: that pair
fm[MarkerName %in% leads, `:=`(ld_cojo_lead_credible_set = paste(MarkerName, "1", sep = "|"), ld_cojo_lead_credible_set_r2 = 1)]

cat(sprintf("credible sets linked to a COJO lead: %d of %d (r2 = 1 in %d)\n",
            fm[!is.na(ld_cojo_lead_credible_set), .N], nrow(fm), fm[ld_cojo_lead_credible_set_r2 == 1, .N]))
# credible sets linked to a COJO lead: 249 of 268 (r2 = 1 in 203)


##############################################
# 3.- CONDITIONAL SUMMARY STATISTICS (final independent model) OF THE FM LEADS

for (ph in pheno) {
  d <- rbindlist(lapply(1:22, function(chr) {
    f <- paste0(path_gwas, "post_imputation/2022/analysis/conditional_analysis/final_independent_model/", chr, "_", ph,
                "_independent_index_variants_eur_tier_2_ld_allarrays_conditioning_on_final_independent_model_0.1_other_variants.cma.cojo")
    if (!file.exists(f)) stop("missing ", f)
    fread(f, header = TRUE)[SNP %in% fm$MarkerName, .(SNP, bC, bC_se, pC)]
  }))
  if (anyDuplicated(d$SNP)) stop(ph, ": duplicated SNP in the .cma.cojo files")
  setnames(d, c("bC", "bC_se", "pC"), paste(c("bC", "bC_se", "pC"), ph, sep = "_"))
  fm <- merge(fm, d, by.x = "MarkerName", by.y = "SNP", all.x = TRUE)
  cat(sprintf("conditional stats %s: %d of %d FM leads\n", ph, nrow(d), nrow(fm)))
}
# conditional stats ibd: 183 of 268 FM leads
# conditional stats cd: 185 of 268 FM leads
# conditional stats uc: 185 of 268 FM leads

# FM leads linked to no COJO lead but genome-wide significant conditional on the final model
fm[is.na(ld_cojo_lead_fm_lead) & (pC_ibd < 5e-8 | pC_cd < 5e-8 | pC_uc < 5e-8)]
# previous version: chr1:212839129:T:TTA, chr10:62617743:G:A, chr16:50537867:C:T, chr16:50712383:A:C, chr5:39999103:T:TA
# Key: <MarkerName>
#              MarkerName           region_signal CS_index alpha_lead   lead
#                  <char>                  <char>    <int>      <num> <lgcl>
# 1:   chr10:62617743:G:A  10_60240494_64101958_4        4 0.17661424   TRUE
# 2:   chr16:50537867:C:T  16_49599118_51605296_9        9 0.48880951   TRUE
# 3:   chr16:50712383:A:C  16_49599118_51605296_4        4 0.99998835   TRUE
# 4: chr1:212839129:T:TTA 1_212213971_213339130_1        1 0.69783623   TRUE
# 5:   chr5:39999103:T:TA   5_39390457_41455460_3        3 0.04942866   TRUE

fwrite(fm, paste0(path_tables, "fine_mapping_captured_by_cojo_631_indep.txt.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")


##############################################
# 4.- EFFECTOR GENES OF THE LINKED COJO LEADS

# the COJO leads each FM lead is linked to (itself, or in LD - step 1)
fm[, MarkerName_indep_cojo := vapply(ld_cojo_lead_fm_lead, function(s) {
  if (is.na(s)) return(NA_character_)
  ids <- unlist(strsplit(unlist(strsplit(s, ";", fixed = TRUE)), "|", fixed = TRUE))
  paste(intersect(leads, ids), collapse = "|")
}, character(1))]

list_genes <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"))
dim(list_genes)
# [1] 714  68   (2026-12-02 run; 2026-12-01: 715 (rule A); was 673)

stopifnot(all(c("list_genes", "independent_index_variants", "mr", "exonic", "coloc_rank1") %in% names(list_genes)))
# one row per (gene row, index variant), exact match on the variant
list_genes[, gene_row := .I]
gene_by_variant <- list_genes[, .(MarkerName = trimws(unlist(strsplit(independent_index_variants, ";", fixed = TRUE)))), by = gene_row]
gene_by_variant <- merge(gene_by_variant, list_genes[, .(gene_row, list_genes, mr, exonic, coloc_rank1)], by = "gene_row")

genes_of <- function(ids, strong) {
  g <- gene_by_variant[MarkerName %in% ids]
  if (strong) g <- g[mr == 1 | exonic == 1 | coloc_rank1 == 1]
  paste(unique(g$list_genes), collapse = "|")
}
fm[, effector_gene := vapply(MarkerName_indep_cojo, function(s)
  if (is.na(s) || s == "") NA_character_ else genes_of(strsplit(s, "|", fixed = TRUE)[[1]], FALSE), character(1))]
fm[, effector_gene_mr_exonic_rank1 := vapply(MarkerName_indep_cojo, function(s)
  if (is.na(s) || s == "") NA_character_ else genes_of(strsplit(s, "|", fixed = TRUE)[[1]], TRUE), character(1))]

cat(sprintf("FM leads with an effector gene: %d of %d (MR/exonic/coloc rank 1: %d)\n",
            fm[!is.na(effector_gene) & effector_gene != "", .N], nrow(fm),
            fm[!is.na(effector_gene_mr_exonic_rank1) & effector_gene_mr_exonic_rank1 != "", .N]))
# FM leads with an effector gene: 174 of 268 (MR/exonic/coloc rank 1: 174)   (2026-12-02 run; 2026-12-01: 175 / 175 (stage 3 run); was 174 / 174)

fwrite(fm, paste0(path_tables, "fine_mapping_captured_by_cojo_633_indep.txt.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# the FM signals highlighted in Table 1
t1 <- fread(paste0(path_fm, "table_1_finemapping.csv"))
n_t1 <- nrow(t1)
t1 <- merge(t1, fm[, .(MarkerName, MarkerName_indep_cojo, ld_cojo_lead_fm_lead, effector_gene, effector_gene_mr_exonic_rank1)],
            by = "MarkerName")
if (nrow(t1) != n_t1) cat(sprintf("NOTE: %d of %d Table 1 rows not among the FM leads\n", n_t1 - nrow(t1), n_t1))

# 2026-11-18 (user): populations of the linked COJO signal(s) - the meta-analysis the signal was discovered in
# (EUR, or EUR+EAS+SAS) and the populations where it is supported (P < 0.05, same direction as EUR, no
# heterogeneity, P_het >= 0.05/619), from the Figure 1d source data (step 67; in the repo). AFR is not in that
# file. One entry per linked COJO lead, | separated, in the order of MarkerName_indep_cojo.
anc <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_Figure_1d_support_per_ancestry.tsv",
             select = c("MarkerName", "discovered_in", "supported_EAS", "supported_SAS"))
anc[, supported_in := fcase(supported_EAS %in% TRUE & supported_SAS %in% TRUE, "EAS;SAS",
                            supported_EAS %in% TRUE, "EAS", supported_SAS %in% TRUE, "SAS", default = "none")]
stopifnot(!anyDuplicated(anc$MarkerName), all(leads %in% anc$MarkerName))
anc_of <- function(s, col) {
  if (is.na(s) || s == "") return(NA_character_)
  ids <- strsplit(s, "|", fixed = TRUE)[[1]]
  paste(anc[[col]][match(ids, anc$MarkerName)], collapse = "|")
}
t1[, cojo_discovered_in := vapply(MarkerName_indep_cojo, anc_of, "", col = "discovered_in")]
t1[, cojo_supported_in  := vapply(MarkerName_indep_cojo, anc_of, "", col = "supported_in")]
cat("Table 1 FM leads: linked to a COJO lead", t1[!is.na(MarkerName_indep_cojo) & MarkerName_indep_cojo != "", .N],
    "of", nrow(t1), "; with an effector gene", t1[!is.na(effector_gene) & effector_gene != "", .N], "\n")
# Table 1 FM leads: linked to a COJO lead 38 of 41 ; with an effector gene 25   (chain B run 2026-11-19, after the step 42
# re-classification; cojo_supported_in unchanged with the re-run step 67 Figure 1d source data; same counts in the
# stage 3 run 2026-12-01, score fix + rule A)
print(t1[, .(MarkerName, MarkerName_indep_cojo, effector_gene, effector_gene_mr_exonic_rank1, cojo_discovered_in, cojo_supported_in)])

fwrite(t1, paste0(path_tables, "table_1_finemapping_with_effector_genes.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

q("no")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_stage3_step61.Rout
# FM leads with an effector gene: 174 of 268 (was 175; MR/exonic/coloc rank 1: 174). Everything else unchanged.
