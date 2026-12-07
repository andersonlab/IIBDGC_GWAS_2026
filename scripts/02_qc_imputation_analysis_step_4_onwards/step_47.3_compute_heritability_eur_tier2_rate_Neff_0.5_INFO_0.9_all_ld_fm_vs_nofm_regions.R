# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 47.3 - PARTITIONED h2 (LDSC, no baseline): FINE-MAPPED vs NON-FINE-MAPPED IBD REGIONS
###
### Same approach as step 47.1 (inside vs outside the IBD regions, Yengo et al. 2022 style), but the IBD
### regions are split in two:
###   ibd_regions_fm      updated_region with credible sets in the 2025 fine-mapping (reason_noCS == ".", n = 170)
###                       - same FM definition as step 41 (region_fm_2025 "Y") and step 62.2
###   ibd_regions_nofm    every other IBD region (filtered out pre- or post-fine-mapping); variants that fall in
###                       both an FM and a non-FM interval are assigned to FM, so the two are disjoint
###   outside_ibd_regions the rest of the genome - re-uses the annotation + LD scores from step 47.1
###                       (the union of FM + non-FM intervals is the same ibd_regions.bed used there)
### The three annotations partition the variants, and are run jointly in ldsc --h2 (no baseline), same
### sumstats (no HLA), weights and flags as step 47.1.
###
### Outputs (analysis_april2025/output/):
###   ${ph}.no_baseline_three_annotations.ibd_regions_fm_vs_nofm.files_version_april2025.{results,log,delete,part_delete}
###############################################################################################################

# singularity exec iibdgc_postprocess_10_singularity.sif
# singularity exec polyfun_2_singularity.sif

path_gwas="/path/to/ibdgwas/IIBDGC/"
pheno=(ibd cd uc)


##############################################################################
# 1.- define FM and non-FM IBD regions (bed files)

MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_fm <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/fine_mapping/")
path_reg <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/")

# same region list as step 47.1 (ibd_regions.bed)
all <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_new_and_old_index_gwas_variants_conditional_on_known_index_gwas_fm_2023_with_iibdgc_tier1_tier2_eas_sas_summary_stats_plus_unsupervised_conditional.tsv"), head = T)
all <- all[, c("updated_region", "chr", "min", "max")]
all <- all[!duplicated(all), ]
all <- all[which(!is.na(all$min)), ]
all$chr <- as.numeric(all$chr)
all <- all[order(all$chr, all$min, decreasing = F), ]
all$chr <- paste0("chr", all$chr)
all$interval <- all$max - all$min
dim(all)
length(unique(all$updated_region))
sum(all$interval)
# 582867541

# FM regions (as region_fm_2025 in step 41 / fm_region in step 62.2)
fm_reg <- fread(paste0(path_fm, "fine_mapping_region_reclassification.csv"))
table(fm_reg$reason_noCS)
#                                .              classA_no_significant
#                              170                                  1
#                    classB_purity classC1_nosignificant_after_filter
#                                1                                231
# classC2_significant_after_filter
#                               16
fm_ids <- fm_reg[reason_noCS == ".", region_label]
# region 2_229716690_230796312 was renamed 2_229716690_231482974 after fine-mapping (step 41 / 62.2):
# keep both labels so it matches whichever version is in the region list
if ("2_229716690_230796312" %in% fm_ids) fm_ids <- c(fm_ids, "2_229716690_231482974")
if ("2_229716690_231482974" %in% fm_ids) fm_ids <- c(fm_ids, "2_229716690_230796312")

all[, fm := updated_region %in% fm_ids]
table(all$fm)
length(unique(all[fm == TRUE, updated_region]))
stopifnot(length(unique(all[fm == TRUE, updated_region])) == 170)
# FM labels not found in the region list (should be none):
setdiff(fm_reg[reason_noCS == ".", region_label], all$updated_region)

# proportion of the genome (GRCh38 size, https://www.ncbi.nlm.nih.gov/grc/human/data)
all[, .(n_regions = uniqueN(updated_region), bp = sum(interval), prop_genome = sum(interval) / 3099734149), by = fm]

write.table(all[fm == TRUE, c("chr", "min", "max")], paste0(path_reg, "ibd_regions_fm.bed"),
            col.names = F, row.names = F, quote = F, sep = "\t")
write.table(all[fm == FALSE, c("chr", "min", "max")], paste0(path_reg, "ibd_regions_nofm_with_overlap.bed"),
            col.names = F, row.names = F, quote = F, sep = "\t")

q()
n


# non-FM minus any overlap with FM intervals (so FM and non-FM are disjoint; overlapping bp go to FM)

path_reg=${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/

bedtools subtract -a ${path_reg}ibd_regions_nofm_with_overlap.bed -b ${path_reg}ibd_regions_fm.bed \
> ${path_reg}ibd_regions_nofm.bed

# bp removed from non-FM due to overlap with FM:
awk '{s+=$3-$2} END {print s}' ${path_reg}ibd_regions_nofm_with_overlap.bed
awk '{s+=$3-$2} END {print s}' ${path_reg}ibd_regions_nofm.bed

# sanity check: FM + non-FM merged must equal ibd_regions.bed (step 47.1) merged
diff <(sort -k1,1 -k2,2n ${path_reg}ibd_regions.bed | bedtools merge) \
<(cat ${path_reg}ibd_regions_fm.bed ${path_reg}ibd_regions_nofm.bed | sort -k1,1 -k2,2n | bedtools merge) | wc -l
# expected 0


##############################################################################
# 2.- intersect each bed with the list of analysed variants (as in 47.1)

wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_rate_0.5_info_0.9_sorted.bed
# 12966826

for i in ibd_regions_fm ibd_regions_nofm
do
bedtools intersect -a ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_rate_0.5_info_0.9_sorted.bed \
-b ${path_reg}${i}.bed -c \
| awk -F'\t' 'BEGIN {OFS=FS} {if ($5>0) $5="1"; print $4,$5}' | awk -F'\t' -v OFS='\t' -v n=${i} 'BEGIN {print "variant",n}1' \
| gzip > ${path_reg}allchr_${i}_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz
done

for i in ibd_regions_fm ibd_regions_nofm
do
echo ${i} && zcat ${path_reg}allchr_${i}_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz | cut -f2 | sort | uniq -c
done

# ibd_regions_fm
# 11731606 0
# 1235220 1
#       1 ibd_regions_fm
# ibd_regions_nofm
# 11439596 0
# 1527230 1
#       1 ibd_regions_nofm


# FM + non-FM must equal the step 47.1 ibd_regions annotation (2762450 variants), and never both = 1
paste <(zcat ${path_reg}allchr_ibd_regions_fm_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz | cut -f2) \
<(zcat ${path_reg}allchr_ibd_regions_nofm_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz | cut -f2) \
<(zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/allchr_ibd_regions_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz | cut -f2) \
| awk 'NR>1 {n[$1+$2==$3]++; b+=($1==1 && $2==1)} END {print "consistent:", n[1], "inconsistent:", n[0]+0, "both:", b+0}'
# consistent: 12966826 inconsistent: 0 both: 0

# mv data to final folder
mv ${path_reg}allchr_ibd_regions_fm_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz \
${path_reg}allchr_ibd_regions_nofm_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz \
${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/


##############################################################################
# 3.- build thin annot files + LD scores (as in 47.1)

files_ibd=(ibd_regions_fm ibd_regions_nofm)

# compare order of variants with the template, skipping the header line
# (headers differ: template first-column name vs "variant"; only column 2 is pasted, so that is fine)
for i in ${files_ibd[*]}
do
echo ${i} && diff <(awk 'NR>1 {print $1}' ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/merged_files/template_variants_eur_tier2_rate_0.5_info_0.9) \
<(zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/allchr_${i}_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz | awk 'NR>1 {print $1}') | wc -l
done
# expected 0 for both
# (with the header line included: 4 for both = 1c1 header-only diff, checked 2026-11-27)

# paste together
MEM=300
for i in ${files_ibd[*]}
do
bsub -J"ldsc" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
-e ${path_gwas}post_imputation/log/allchr_${i}_paste_template_stderr \
-o ${path_gwas}post_imputation/log/allchr_${i}_paste_template_stdout \
"paste ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/merged_files/template_variants_eur_tier2_rate_0.5_info_0.9 \
<(gzip -cd ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/allchr_${i}_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz | cut -f2) \
| gzip > ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}.april2025.annot.gz"
done

for i in ${files_ibd[*]}
do
echo ${i} && tail -30 ${path_gwas}post_imputation/log/allchr_${i}_paste_template_stdout | grep "Successfully"
done

for i in ${files_ibd[*]}
do
echo ${i} && zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}.april2025.annot.gz | wc -l
done
# 12966827

# one folder per annotation
for i in ${files_ibd[*]}
do
mkdir ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/
done

# subset by chr
MEM=200
for i in ${files_ibd[*]}
do
bsub -J"ldsc" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
-e ${path_gwas}post_imputation/log/allchr_${i}_subset_per_chr_stderr \
-o ${path_gwas}post_imputation/log/allchr_${i}_subset_per_chr_stdout \
"zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}.april2025.annot.gz \
| awk '{print \$0 >> \"/path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.april2025.\"\$2\"_tmp\"}'"
done

for i in ${files_ibd[*]}
do
echo ${i} && tail -30 ${path_gwas}post_imputation/log/allchr_${i}_subset_per_chr_stdout | grep "Successfully"
done

for i in ${files_ibd[*]}
do
echo ${i} && ls ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.april2025.* | wc -l
done
# 23 (22 chr + CHR header)

# sort as the bim file, add header, thin annot
MEM=1000
for i in ${files_ibd[*]}
do
for chr in {1..22}
do
bsub -J"ldsc" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
-e ${path_gwas}post_imputation/log/allchr_${i}_${chr}_add_header_per_chr_stderr \
-o ${path_gwas}post_imputation/log/allchr_${i}_${chr}_add_header_per_chr_stdout \
"awk -F'\t' '{OFS=FS} NR==FNR {h[\$1] = \$0; next} {print h[\$2]}' \
${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.april2025.chr${chr}_tmp \
${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/plink_files_version_april2025/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.bim \
| cat <(cat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.april2025.CHR_tmp) - \
| cut -f 7 | gzip > ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.${chr}.annot.gz"
done
done

for i in ${files_ibd[*]}
do
for chr in {1..22}
do
tail -30 ${path_gwas}post_imputation/log/allchr_${i}_${chr}_add_header_per_chr_stdout | grep -E "Successfully|Exit"
done
done | sort | uniq -c
# 44 Successfully completed.

# n lines per chr must match the step 47.1 annotation (same bim files)
for chr in {1..22}
do
echo ${chr} $(zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/ibd_regions/ibd_regions.sorted.april2025.thin.${chr}.annot.gz | wc -l) \
$(for i in ${files_ibd[*]}; do zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.${chr}.annot.gz | wc -l; done)
done

# LD scores; memory tier scales with chromosome size (as 47.2)
for i in ${files_ibd[*]}
do
for chr in {1..22}
do
case ${chr} in
2) MEM=60000 ;;
1|3|4|5|6) MEM=55000 ;;
7|8|9) MEM=45000 ;;
10|11|12) MEM=40000 ;;
13|14|15|16) MEM=30000 ;;
17|18|19) MEM=25000 ;;
20|21|22) MEM=20000 ;;
esac
bsub -J"ldsc" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q week \
-e ${path_gwas}post_imputation/log/${chr}_${i}_ldsc_stderr \
-o ${path_gwas}post_imputation/log/${chr}_${i}_ldsc_stdout \
"ldsc.py \
--bfile ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/plink_files_version_april2025/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9 \
--l2 \
--ld-wind-kb 1000 \
--annot ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.${chr}.annot.gz \
--thin-annot \
--out ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.${chr}"
done
done


for i in ${files_ibd[*]}
do
for chr in {1..22}
do
echo ${i} ${chr} $(tail -30 ${path_gwas}post_imputation/log/${chr}_${i}_ldsc_stdout | grep -E "Successfully|Exited")
done
done

for i in ${files_ibd[*]}
do
echo ${i} && ls ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.*.l2.ldscore.gz | wc -l
done
# 22

# outside_ibd_regions LD scores from step 47.1 must exist:
ls ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/outside_ibd_regions/outside_ibd_regions.sorted.april2025.thin.*.l2.ldscore.gz | wc -l
# 22


##############################################################################
# 4.- partitioned h2: FM + non-FM + outside, jointly (same flags as 47.1)
# (all annotations need to be in the model: https://github.com/bulik/ldsc/issues/138)

ld_dir=${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/

MEM=75000
for ph in ${pheno[@]}
do
bsub -J"ldsc_pf" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group \
-e ${path_gwas}post_imputation/log/${ph}_ibd_regions_fm_vs_nofm_ldsc_pf_no_baseline_stderr \
-o ${path_gwas}post_imputation/log/${ph}_ibd_regions_fm_vs_nofm_ldsc_pf_no_baseline_stdout \
"ldsc.py \
--h2 ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/${ph}_eur_tier2_list_variants_rate_0.5_info_0.9_nohla_sumstats_munged.parquet \
--w-ld-chr ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/regression_weight_files/eur_tier2_rate_0.5_info_0.9_allarrays/weights.april2025. \
--ref-ld-chr ${ld_dir}ibd_regions_fm/ibd_regions_fm.sorted.april2025.thin.,${ld_dir}ibd_regions_nofm/ibd_regions_nofm.sorted.april2025.thin.,${ld_dir}outside_ibd_regions/outside_ibd_regions.sorted.april2025.thin. \
--overlap-annot \
--thin-annot \
--print-coefficients \
--print-delete-vals \
--not-M-5-50 \
--out ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/output/${ph}.no_baseline_three_annotations.ibd_regions_fm_vs_nofm.files_version_april2025"
done


# (2026-12-02: run, checked; results below)

for ph in ${pheno[@]}
do
echo ${ph} && tail -50 ${path_gwas}post_imputation/log/${ph}_ibd_regions_fm_vs_nofm_ldsc_pf_no_baseline_stdout | grep -E "Successfully|Exit"
done

# total h2 should be close to step 47.1 (observed scale, same sumstats / weights)
for ph in ${pheno[@]}
do
echo ${ph} && grep -E "Total Observed scale h2|Intercept|Ratio" ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/output/${ph}.no_baseline_three_annotations.ibd_regions_fm_vs_nofm.files_version_april2025.log
done
# 2026-12-02 (all 3 ldsc_pf jobs Successfully completed):
# ibd  Total Observed scale h2: 0.482 (0.0164)   Intercept: 1.0442 (0.0037)   Ratio: 0.0646 (0.0054)
# cd   Total Observed scale h2: 0.6779 (0.0237)  Intercept: 1.0258 (0.0033)   Ratio: 0.0536 (0.0067)
# uc   Total Observed scale h2: 0.5488 (0.0191)  Intercept: 1.0332 (0.0034)   Ratio: 0.0704 (0.0071)
# compare with the step 47.1 two-annotation run (no_baseline_both_annotations.ibd_regions, same sumstats / weights):
# total h2 and intercept should be ~identical (FM + non-FM = ibd_regions). Checked 2026-12-02 - consistent:
#        47.1 total h2 / intercept / ratio     inside Prop_h2 (SE)  | 47.3 total h2 / intercept / ratio   FM + non-FM Prop_h2
# ibd    0.4819 (0.0197) / 1.0457 / 0.0669     0.7945 (0.0135)      | 0.482  (0.0164) / 1.0442 / 0.0646   0.556 + 0.228 = 0.784
# cd     0.6764 (0.0277) / 1.027  / 0.056      0.7681 (0.0166)      | 0.6779 (0.0237) / 1.0258 / 0.0536   0.524 + 0.235 = 0.759
# uc     0.548  (0.022)  / 1.0342 / 0.0726     0.7718 (0.0152)      | 0.5488 (0.0191) / 1.0332 / 0.0704   0.522 + 0.241 = 0.763
# Prop_SNPs: inside 0.2130 = FM 0.0953 + non-FM 0.1178; outside 0.7868 in both. Splitting the IBD regions moves ~0.01 of
# Prop_h2 from inside to outside (within 1 SE); the FM share of the IBD-region h2 is 71% / 69% / 68% (ibd / cd / uc).
#
# Results (.results, read by step 62.2 panel g; source data plots/paper_tables/Source_data_h2_fm_vs_nonfm_regions.tsv):
#           Prop. SNPs   Prop. h2 (SE) IBD / CD / UC                   enrichment IBD / CD / UC (P)
# FM        0.095        0.556 (0.016) / 0.524 (0.020) / 0.522 (0.018) 5.84 / 5.50 / 5.48 (1e-38 / 2e-31 / 2e-34)
# non-FM    0.118        0.228 (0.011) / 0.235 (0.012) / 0.241 (0.012) 1.93 / 2.00 / 2.04 (8e-24 / 6e-21 / 2e-21)
# outside   0.787        0.216 (0.012) / 0.241 (0.015) / 0.237 (0.014) 0.27 / 0.31 / 0.30 (1e-54 / 2e-47 / 2e-49)
