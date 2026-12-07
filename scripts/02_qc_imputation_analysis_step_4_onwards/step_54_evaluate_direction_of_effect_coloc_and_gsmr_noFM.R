# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
##########################################################################
### EVALUATE DIRECTION OF EFFECT (COLOC AND GSMR)
###
### Coloc results come from the snakemake_coloc pipeline
### (see ~/git/snakemake_colocalisation).
###
### Sections 1-3 are run in bash; section 5 is run in R.
###
##########################################################################

# singularity exec iibdgc_postprocess_10_singularity.sif

path_gwas="/path/to/ibdgwas/IIBDGC/"
pheno=(ibd cd uc)

# -------------------------------------------------------------------------
# 1.- EXTRACT ALL VARIANTS IN LD (R2 >= 0.6) WITH EACH FINAL INDEX VARIANT
# -------------------------------------------------------------------------
MEM=4500

index_file=${path_gwas}post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz

# Element 0 of each array is the header, so index variants are 1..n_index
mapfile -t variants    < <(zcat ${index_file} | cut -f1)
mapfile -t chromosomes < <(zcat ${index_file} | cut -f13)
n_index=$(( ${#variants[@]} - 1 ))
echo ${n_index}
# 619

for i in $(seq 1 ${n_index})
do
bsub -J"ld" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
-o ${path_gwas}post_imputation/2022/log/allarray_chr${chromosomes[i]}_${variants[i]}_final_index_ld_stdout \
-e ${path_gwas}post_imputation/2022/log/allarray_chr${chromosomes[i]}_${variants[i]}_final_index_ld_stderr \
"/path/to/software/username/plink_linux_x86_64_20181202/./plink \
--bfile ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr${chromosomes[i]}_subset_included_in_ibd_analysis \
--show-tags <(echo ${variants[i]}) \
--tag-r2 0.6 \
--tag-kb 2000 \
--out ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr${chromosomes[i]}_${variants[i]}_list_653_index_ld_r2_0.6"
done

# Report any job that did not complete successfully
for i in $(seq 1 ${n_index})
do
grep -q "Successfully completed" ${path_gwas}post_imputation/2022/log/allarray_chr${chromosomes[i]}_${variants[i]}_final_index_ld_stdout 2>/dev/null \
|| echo "FAILED/MISSING: ${i} ${variants[i]} chr${chromosomes[i]}"
done

# -------------------------------------------------------------------------
# 2.- FOR ALL VARIANTS IN LD WITH LEAD AT R2 = 0.6, ESTIMATE THE DIRECTION
#     OF EFFECT BY USING THE MEAN OF THE WALD TEST
# -------------------------------------------------------------------------
MEM=3800

for chr in {1..22}
do
for ph in ${pheno[@]}
do
bsub -J"ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
-e ${path_gwas}post_imputation/2022/log/add_direction_effect_${chr}_${ph}_stderr \
-o ${path_gwas}post_imputation/2022/log/add_direction_effect_${chr}_${ph}_stdout \
"Rscript ~/git/IIBDGC_GWAS/scripts/other/evaluate_direction_effect_QTL_risk_variant_noFM.R ${chr} ${ph} > \
${path_gwas}post_imputation/2022/log/evaluate_direction_effect_QTL_risk_variant_noFM_${chr}_${ph}.Rout"
done
done


# 1_ibd
# 1_cd
# 1_uc
# 5_ibd
# 11_ibd
# 11_cd

# Report any job that did not complete successfully
for chr in {1..22}
do
for ph in ${pheno[@]}
do
grep -q "Successfully completed" ${path_gwas}post_imputation/2022/log/add_direction_effect_${chr}_${ph}_stdout 2>/dev/null \
|| echo "FAILED/MISSING: ${chr}_${ph}"
done
done

for ph in ${pheno[@]}
do
echo ${ph} && wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/tmp_coloc_filtered_by_gwas_r2_0.6_allpheno_with_beta_with_wald_ratio_*_${ph}.tsv | tail -1
done

# ibd
#    6991 total
# cd
#    6152 total
# uc
#    5399 total

# 2026-11-04: the chr17 / ibd file predated step 41's exclusion of chr17:66833937:C:T (heterogeneity driven by
# one study) and still had 14 coloc rows at it (PITPNC1, opposite direction to its final signal
# chr17:67394529:A:G). Keep the old file and regenerate chr17 / ibd only:

# f=${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/tmp_coloc_filtered_by_gwas_r2_0.6_allpheno_with_beta_with_wald_ratio_17_ibd.tsv
# cp -p ${f} ${f%.tsv}_stale_pre_step41_exclusion.tsv
# chr=17; ph=ibd
# bsub -J"ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
# -e ${path_gwas}post_imputation/2022/log/add_direction_effect_${chr}_${ph}_stderr \
# -o ${path_gwas}post_imputation/2022/log/add_direction_effect_${chr}_${ph}_stdout \
# "Rscript ~/git/IIBDGC_GWAS/scripts/other/evaluate_direction_effect_QTL_risk_variant_noFM.R ${chr} ${ph} > \
# ${path_gwas}post_imputation/2022/log/evaluate_direction_effect_QTL_risk_variant_noFM_${chr}_${ph}.Rout"
# # check: no row left at the excluded variant, expected ibd total 6977 (6991 - 14)
# grep -c "chr17:66833937:C:T" ${f}
# # 0
# wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/tmp_coloc_filtered_by_gwas_r2_0.6_allpheno_with_beta_with_wald_ratio_*_ibd.tsv | tail -1
# # 6977 total

# -------------------------------------------------------------------------
# 3.- PLOT THE RESULTS, AND ADD DIRECTION OF EFFECT PER GENE VIA COLOC
# -------------------------------------------------------------------------
# Run interactively in R (writes ..._with_otar_evidence_with_coloc_direction.tsv.gz,
# used in section 5):
#   ~/git/IIBDGC_GWAS/scripts/other/plot_direction_effect_QTL_risk_variant.R


# -------------------------------------------------------------------------
# 4.- (NOT RUN) HOW MANY COLOCS WE RETAIN IF WE JUST USE THE GWAS LEAD (IF
#     PRESENT IN THE eQTL STUDY), AND HOW THE ESTIMATES COMPARE TO USING THE
#     MEAN OF VARIANTS IN LD
# -------------------------------------------------------------------------

# MEM=4500

# for chr in {1..2}
# do
# for ph in ${pheno[@]}
# do
# bsub -J"ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
# -e ${path_gwas}post_imputation/2022/log/add_direction_effect_keeping_only_gwas_lead_${chr}_${ph}_stderr \
# -o ${path_gwas}post_imputation/2022/log/add_direction_effect_keeping_only_gwas_lead_${chr}_${ph}_stdout \
# "Rscript ~/git/IIBDGC_GWAS/scripts/other/evaluate_direction_effect_QTL_risk_variant_keeping_only_gwas_lead.R ${chr} ${ph} > \
# ${path_gwas}post_imputation/2022/log/evaluate_direction_effect_QTL_risk_variant_keeping_only_gwas_lead_${chr}_${ph}.Rout"
# done
# done

# for chr in {1..22}
# do
# for ph in ${pheno[@]}
# do
# grep -q "Successfully completed" ${path_gwas}post_imputation/2022/log/add_direction_effect_keeping_only_gwas_lead_${chr}_${ph}_stdout 2>/dev/null \
# || echo "FAILED/MISSING: ${chr}_${ph}"
# done
# done

# for ph in ${pheno[@]}
# do
# echo ${ph} && wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/tmp_coloc_filtered_by_gwas_r2_0.6_allpheno_with_beta_with_wald_ratio_*_${ph}_only_gwas_lead.tsv | tail -1
# done

# # ibd
# #    7050 total
# # cd
# #    6211 total
# # uc
# #    5636 total


##########################################################################
### 5.- COMBINE DIRECTION OF EFFECT FROM GSMR AND COLOC
###
### Shell setup (run before launching R):
###
###   # singularity exec iibdgc_postprocess_10_singularity.sif
###   MEM=2000
###   bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R
###
##########################################################################

library(data.table)
library(stringr)

rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"

# -------------------------------------------------------------------------
# Genes prioritised by GSMR (noFM signals; written in step_45)
# -------------------------------------------------------------------------
mr <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_mr_results.tsv.gz"))

mr_genes <- unlist(strsplit(c(mr$mr_gene_ibd, mr$mr_gene_cd, mr$mr_gene_uc), "\\|"))
mr_genes <- unique(mr_genes[!is.na(mr_genes) & mr_genes != ""])

# -------------------------------------------------------------------------
# GSMR betas per gene
# -------------------------------------------------------------------------
# Each pqtl_mr_* cell holds "|"-separated entries of the form
# gene,source,bxy,bxy_pval,qval,bxy_pval_reverse_mr,qval_reverse_mr (see step_45)
reg <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_regions_420_cojo_supervised_plus_unsupervised_with_gene_names_with_GSMR_results.tsv.gz"))

gsmr <- c(reg$pqtl_mr_cd, reg$pqtl_mr_uc, reg$pqtl_mr_ibd)
gsmr <- unlist(strsplit(gsmr[!is.na(gsmr) & gsmr != ""], "\\|"))
gsmr <- str_split(gsmr, ",", simplify = TRUE)
gsmr <- data.table(list_genes = gsmr[, 1], beta_gsmr = as.numeric(gsmr[, 3]))
gsmr <- gsmr[list_genes %in% mr_genes & !is.na(beta_gsmr)]

# One row per gene; direction is "opposite;same" when betas disagree in sign
# across phenotypes/datasets. beta_gsmr keeps the maximum beta.
gsmr <- gsmr[, .(
    beta_gsmr             = max(beta_gsmr),
    direction_effect_gsmr = fcase(
        any(beta_gsmr > 0) & any(beta_gsmr < 0), "opposite;same",
        any(beta_gsmr > 0),                      "same",
        any(beta_gsmr < 0),                      "opposite",
        default = NA_character_)
), by = list_genes]

# -------------------------------------------------------------------------
# Combine with the list of effector genes and the coloc direction
# -------------------------------------------------------------------------
# Coloc direction counts (negative / positive), written by
# plot_direction_effect_QTL_risk_variant.R (section 3)
coloc_direction <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_direction.tsv.gz"))
coloc_direction <- as.data.frame(coloc_direction)[, c("list_genes", "negative", "positive")]

list_genes <- fread(paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence.tsv.gz"))
list_genes <- as.data.frame(list_genes)

list_genes <- merge(list_genes, coloc_direction, by = "list_genes", all.x = TRUE)
list_genes <- merge(list_genes, gsmr, by = "list_genes", all.x = TRUE)

colnames(list_genes)

list_genes$direction_effect_colocalization <- fcase(
    list_genes$positive > 0 & list_genes$negative > 0, "opposite;same",
    list_genes$positive > 0,                           "same",
    list_genes$negative > 0,                           "opposite",
    default = NA_character_)

table(list_genes$direction_effect_gsmr, useNA = "ifany")
    #  opposite opposite;same          same          <NA> 
    #         7             1            10           696   (2026-12-02 run, 714 genes; 2026-12-01 rule A: 697 of 715; was 655 of 673)

table(list_genes$direction_effect_colocalization, useNA = "ifany")
    #  opposite opposite;same          same          <NA> 
    #       315            73           278            48   (2026-12-02 run; 2026-12-01 rule A: 308 / 87 / 272 / 48; before: 294 / 77 / 254 / 48)
    # (2026-11-04, 671 genes, after removing the stale chr17:66833937:C:T rows; before: 294 / 78 / 253 / 46,
    #  PITPNC1 moved from opposite;same to same)

# -------------------------------------------------------------------------
# Number of independent colocs per gene (different QTL datasets), split
# by eQTL and pQTL
# -------------------------------------------------------------------------
# negative/positive above count coloc rows, and one QTL dataset can give
# several rows (ibd/cd/uc, GWAS index variants, QTL lead variants). Here
# each QTL dataset (condition_name) is counted once per gene.
# Per-coloc table with the map annotation, written by
# plot_direction_effect_QTL_risk_variant.R (section 3)
col <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz")
stopifnot(all(c("gene_name", "condition_name", "quant_method", "study_label") %in% colnames(col)))
table(col$quant_method)   # aptamer 69 / ge 19311 / microarray 899   (2026-12-02 run; 2026-12-01: 72 / 19624 / 912)

col$qtl_type <- fcase(
    col$quant_method == "aptamer",                  "pqtl",
    col$quant_method %in% c("ge", "microarray"),    "eqtl")

n_coloc <- col[, .(
    n_coloc_qtl_datasets  = uniqueN(condition_name),
    n_coloc_eqtl_datasets = uniqueN(condition_name[qtl_type == "eqtl"]),
    n_coloc_pqtl_datasets = uniqueN(condition_name[qtl_type == "pqtl"]),
    n_coloc_qtl_studies   = uniqueN(study_label)
), by = .(list_genes = gene_name)]

list_genes <- merge(list_genes, n_coloc, by = "list_genes", all.x = TRUE)
for (v in colnames(n_coloc)[-1]) list_genes[[v]][is.na(list_genes[[v]])] <- 0L

# Effector genes supported by > 1 coloc (different QTL datasets)
sum(list_genes$n_coloc_qtl_datasets > 1)
# [1] 424   (was 394)

# eQTL: genes with >= 1 and > 1 eQTL coloc
sum(list_genes$n_coloc_eqtl_datasets >= 1)
# [1] 659   (was 621)

sum(list_genes$n_coloc_eqtl_datasets > 1)
# [1] 423   (was 392)

# pQTL: genes with >= 1 and > 1 pQTL coloc
sum(list_genes$n_coloc_pqtl_datasets >= 1)
# [1] 19   (2026-12-02 run; 2026-12-01: 21; was 11)

sum(list_genes$n_coloc_pqtl_datasets > 1)
# [1] 0

# Genes with both eQTL and pQTL colocs
sum(list_genes$n_coloc_eqtl_datasets >= 1 & list_genes$n_coloc_pqtl_datasets >= 1)
# [1] 12   (2026-12-02 run; 2026-12-01: 13; was 7)

sum(list_genes$n_coloc_eqtl_datasets >= 1 | list_genes$n_coloc_pqtl_datasets >= 1)
# [1] 666   (2026-12-02 run; 2026-12-01: 667; was 625)

sum(list_genes$n_coloc_eqtl_datasets > 1 | list_genes$n_coloc_pqtl_datasets > 1 | (list_genes$n_coloc_eqtl_datasets == 1 & list_genes$n_coloc_pqtl_datasets == 1))
# [1] 424   (was 394)

# Genes supported by > 1 study (stricter than > 1 dataset)
sum(list_genes$n_coloc_qtl_studies > 1)
# [1] 293   (was 253)

# Distribution of the number of colocs per gene, by QTL type
table(cut(list_genes$n_coloc_eqtl_datasets, c(-1, 0, 1, 5, 10, Inf), labels = c("0", "1", "2-5", "6-10", ">10")))
#    0    1  2-5 6-10  >10 
#   55  236  211   75  137   (2026-12-02 run; 2026-12-01: 56 236 211 74 138; was 52 229 200 63 129)

table(cut(list_genes$n_coloc_pqtl_datasets, c(-1, 0, 1, 5, 10, Inf), labels = c("0", "1", "2-5", "6-10", ">10")))
#    0    1  2-5 6-10  >10 
#  695   19    0    0    0   (2026-12-02 run; 2026-12-01: 694 21; was 662 11)

# -------------------------------------------------------------------------
# Agreement in direction of effect across QTL datasets
# -------------------------------------------------------------------------
# One direction per (gene, QTL dataset) from the sign of mean_wald_ratio
# across its coloc rows (ibd/cd/uc, variants); "mixed" if the rows disagree
col_dir <- col[gene_name %in% list_genes$list_genes & !is.na(mean_wald_ratio) & mean_wald_ratio != 0, .(
    qtl_type  = qtl_type[1],
    direction = fcase(all(mean_wald_ratio > 0), "positive",
                      all(mean_wald_ratio < 0), "negative",
                      default = "mixed")
), by = .(gene_name, condition_name)]

# QTL datasets with conflicting directions within themselves
table(col_dir$qtl_type, col_dir$direction)
#        negative positive   (2026-12-02 run: no mixed datasets, so no mixed column; 2026-12-01: mixed eqtl 109 / pqtl 0)
#   eqtl     2642     3234   (2026-12-02 run; 2026-12-01 mixed / negative / positive: 109 / 2612 / 3161; was 95 / 2328 / 2859)
#   pqtl       10        9   (2026-12-02 run; 2026-12-01: 0 / 12 / 9; was 0 / 6 / 5)

# Per gene, among genes with > 1 QTL dataset: "agree" if every dataset has
# the same direction, "disagree" otherwise (including "mixed" datasets)
direction_agreement <- function(d) {
    d[, .(n_datasets = .N,
          agreement  = if (all(direction == "positive") | all(direction == "negative")) "agree" else "disagree"),
      by = gene_name][n_datasets > 1]
}

agree_qtl  <- direction_agreement(col_dir)
agree_eqtl <- direction_agreement(col_dir[qtl_type == "eqtl"])
agree_pqtl <- direction_agreement(col_dir[qtl_type == "pqtl"])

# All QTLs
table(agree_qtl$agreement)
#    agree disagree 
#     351       73   (2026-12-02 run; 2026-12-01: 338 / 86; was 318 / 76)

# eQTLs only
table(agree_eqtl$agreement)
#    agree disagree 
#      351       72   (2026-12-02 run; 2026-12-01: 338 / 85; was 317 / 75)

# pQTLs only
table(agree_pqtl$agreement)
# 0

# Genes with both eQTL and pQTL colocs: do the two QTL types agree?
# (each type summarised as positive / negative, or "mixed" if its datasets disagree)
by_type <- col_dir[, .(direction = if (all(direction == "positive")) "positive"
                                   else if (all(direction == "negative")) "negative"
                                   else "mixed"),
                   by = .(gene_name, qtl_type)]
by_type <- dcast(by_type, gene_name ~ qtl_type, value.var = "direction")
by_type <- by_type[!is.na(eqtl) & !is.na(pqtl)]
table(eqtl = by_type$eqtl, pqtl = by_type$pqtl)


#           pqtl
# eqtl       negative positive
#   mixed           0        4   (was 0 / 2)
#   negative        4        0   (2026-12-02 run; 2026-12-01: 5 / 0; was 3 / 0)
#   positive        1        3   (was 1 / 1)

# Add to the gene list (NA for genes with <= 1 QTL dataset)
list_genes$coloc_qtl_direction_agreement <- agree_qtl$agreement[match(list_genes$list_genes, agree_qtl$gene_name)]

fwrite(list_genes,
    paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction.tsv.gz"),
    col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

q("no")

### 2026-12-01 (tracker H7): expected-output comments of section 5 (lines 177-384, run by the chain) updated
### from the rule A re-run log plots/tmp_logs_scorefix/rerun_coloc_rule_A_s54s5.Rout (2026-12-01 12:29); previous values
### in brackets. Note kept at the END of the file so the chain line ranges stay valid. Pre-edit copy:
### scripts/deprecated/deprecated_step_54_evaluate_direction_of_effect_coloc_and_gsmr_noFM_before_H7_comments_2026_12_01.R


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_s54s5.Rout (lines 177-384)
# eQTL rows by direction: mixed 0 (was 109: all were the false double-attached colocs) / negative 2,642 / positive 3,234
# S8 (step 68): QTL datasets negative 2,652 / positive 3,243 / mixed 0
