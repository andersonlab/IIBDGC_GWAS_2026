# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# singularity exec iibdgc_postprocess_10_singularity.sif
# singularity exec polyfun_2_singularity.sif

# path_gwas="/path/to/ibdgwas/IIBDGC/"
path_gwas="/path/to/ibdgwas/IIBDGC/"
pheno=(ibd cd uc)

## to validate that results are not inflated by using the same cohort to derive summary stats and heritability:

# 1.- correct lead varians by winners course
/path/to/user/git/IIBDGC_GWAS/scripts/other/winners_curse_correction.R

/path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/list_ibd_regions_susceptible_winners_course.txt 

########################################################################################################################################
########################################################################################################################################
# follow the same approach as in 
# https://www.nature.com/articles/s41586-022-05275-y#Sec4

# To estimate the fraction of heritability that is explained by common variants within the 21% of the genome overlapping GWS loci, we calculated two genomic relationship matrices (GRMs)—one for SNPs within these loci and one for SNPs outside these loci—and then used both matrices to estimate a stratified SNP-based heritability (
# ) of height in eight independent samples of all five population groups represented in our METAFE (Fig. 3 and Methods). Altogether, our stratified estimation of SNP-based heritability shows that SNPs within these 7,209 GWS loci explain around 100% of 
#  in EUR and more than 90% of 
#  across all non-EUR groups, despite being drawn from less than 21% of the genome (Fig. 3). We also varied the window size used to define GWS loci and found that 35 kb was the smallest window size for which this level of saturation of SNP-based heritability could be achieved (Supplementary Fig. 18).


MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(ggplot2)
library(ggpubr)
library(colorspace)
library(rcartocolor)
library(qvalue)

# path_gwas="/path/to/ibdgwas/IIBDGC/"
path_gwas="/path/to/ibdgwas/IIBDGC/"

all<-fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_new_and_old_index_gwas_variants_conditional_on_known_index_gwas_fm_2023_with_iibdgc_tier1_tier2_eas_sas_summary_stats_plus_unsupervised_conditional.tsv"),head=T)

all<-all[,c("updated_region","chr","min","max")]
all<-all[!duplicated(all),]
head(all)

# all$start<-all$pos-35000
# all$end<-all$pos+35000
all$chr<-as.numeric(all$chr)

all<-all[order(all$chr,all$min,decreasing=F),]
all$chr<-paste("chr",all$chr,sep="")
# all<-all[,c("chr","start","end")]
all<-all[which(!is.na(all$min)),]

all$interval<-all$max-all$min
sum(all$interval)
# 582867541

# source genome size: https://www.ncbi.nlm.nih.gov/grc/human/data
 sum(all$interval)/(3099734149) 
# [1] 0.1880379

# exclude the potential winner's curse ones:
wc<-fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/list_ibd_regions_susceptible_winners_course.txt"),head=F)
dim(wc)
# [1] 55  1

dim(all)
# [1] 421   5

all<-all[which(!all$updated_region %in% wc$V1),]
# [1] 369   5

sum(all$interval)/(3099734149) 
# [1] 0.1692429


write.table(all[,2:4],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/ibd_regions_no_winners_curse.bed"),
col.names=F,row.names=F,quote=F,sep="\t")

##############################################################################
# # intersect each file with list of analysed variants, and add header


# 1.- define the list of variants, note that cd/uc/ibd analysis will include different cohorts, thus the N of variants is not the same as the 
# intersection of these

wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_rate_0.5_info_0.9_sorted.bed
# 12966826

path_gwas="/path/to/ibdgwas/IIBDGC/"


####################
# ALL REGIONS:

bedtools intersect -a ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_rate_0.5_info_0.9_sorted.bed \
-b ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/ibd_regions_no_winners_curse.bed -c \
| awk -F'\t' 'BEGIN {OFS=FS} {if ($5=="2") $5="1"; print $0}' | awk -F'\t' 'BEGIN {OFS=FS} {print $4,$5}' | awk -F'\t' -v OFS='\t' 'BEGIN {print "variant","ibd_regions_no_winners_curse"}1' \
> ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed

sed 's/\t[1-9]/\t1/gm' ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed \
> ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset_tmp.bed

# ## reverse

sed 's/\t1/\ta/gm' ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset_tmp.bed \
| sed 's/\t0/\tb/gm' | sed 's/\ta/\t0/gm' | sed 's/\tb/\t1/gm' | sed 's/\tibd_regions_no_winners_curse/\toutside_ibd_regions_no_winners_curse/gm' \
> ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_outside_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed

mv ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset_tmp.bed \
${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed

cut -f2 ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed | sort | uniq -c
# 10481510 0
# 2485316 1
#       1 ibd_regions_no_winners_curse

cut -f2 ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_outside_ibd_regions_no_winners_curse_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed | sort | uniq -c
# 2485316 0
# 10481510 1
#       1 outside_ibd_regions_no_winners_curse

gzip ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_*_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed

# mv data to final folder
mv ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ibd_regions/allchr_*_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz \
${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/



##########################

cd ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/

files_ibd=($(ls | grep -E 'winners_curse' | grep 'rate_0.5_info_0.9')) 
echo ${#files_ibd[@]}
# 2


files_ibd=($(echo ${files_ibd[*]} | sed 's/_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz//g' ))
files_ibd=($(echo ${files_ibd[*]} | sed 's/allchr_//g'))
echo ${#files_ibd[@]}

for i in ${files_ibd[*]}
do
echo ${i} && zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/allchr_${i}_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz \
| wc -l
done
# 12966827

# compare order of variants in file:
MEM=900

for i in ${files_ibd[*]}
do
bsub -J"ldsc" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group \
-e ${path_gwas}post_imputation/log/allchr_${i}_subset_check_stderr \
-o ${path_gwas}post_imputation/log/allchr_${i}_subset_check_stdout \
"diff <(awk '{print \$1}' ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/merged_files/template_variants_eur_tier2_rate_0.5_info_0.9) \
<(zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/allchr_${i}_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_rate_0.5_info_0.9_subset.bed.gz | awk '{print \$1}') \
>> ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/var_check_${i}"
done

for i in ${files_ibd[*]}
do
echo ${i} && tail -30 ${path_gwas}post_imputation/log/allchr_${i}_subset_check_stdout | grep Exited
done

rm ~/tmp.txt 
for i in ${files_ibd[*]}
do
echo ${i} >> ~/tmp.txt && tail ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/var_check_${i} >> ~/tmp.txt 
done
# all OK
rm ~/tmp.txt 

for i in ${files_ibd[*]}
do
rm ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/var_check_${i}
done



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
echo ${i} && tail -30  ${path_gwas}post_imputation/log/allchr_${i}_paste_template_stdout | grep "Successfully"
done

for i in ${files_ibd[*]}
do
echo ${i} && zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}.april2025.annot.gz \
| wc -l
done
# 12966827


# make a folder for each files (to avoid >1000 files per directory):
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
echo ${i} && ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.april2025.* | wc -l
done

for i in ${files_ibd[*]}
do
echo ${i} && wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.april2025.*
done

# # rm intermed file
for i in ${files_ibd[*]}
do
rm ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/files_version_april2025/allchr_${i}_b38_list_union_variants_cd_uc_ibd_eur_tier2_metaanalysis_eur_tier2_subset.bed.gz
done


# The .annot file must contain the same SNPs in the same order as the .bim file; 
# sort out file using as template the bim file (some multiallelic varaints causing trouble)
# compare with bim file and add header
# create thin annotation files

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


rm ~/tmp.txt
for i in ${files_ibd[*]}
do
echo ${i} >> ~/tmp.txt && for chr in {1..22}
do 
echo ${chr} >> ~/tmp.txt && tail -30 ${path_gwas}post_imputation/log/allchr_${i}_${chr}_add_header_per_chr_stdout | grep -E "Successfully|Exit" >> ~/tmp.txt
done
done

cat ~/tmp.txt | grep Exited | wc -l
# 0
cat ~/tmp.txt | grep Successfully | wc -l
# 44

rm ~/tmp.txt

for i in ${files_ibd[*]}
do
ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.1.annot.gz
done

for i in ${files_ibd[*]}
do
echo ${i} && ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.*.annot.gz | wc -l
done


for chr in {1..22}
do
for i in ${files_ibd[*]}
do
echo ${i} && zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.${chr}.annot.gz | wc -l
done
done

for i in ${files_ibd[*]}
do
for chr in {1..22}
do
# memory tier scales with chromosome size, so all chr can be submitted in one pass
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
echo ${chr} && tail -30 ${path_gwas}post_imputation/log/${chr}_${i}_ldsc_stdout | grep -E "Successfully|Exited|Max Memory"
done
done


for i in ${files_ibd[*]}
do
for chr in {1..22}
do
 ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.${chr}.*
done 
done

######################################################################


cd ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/

# all but encode
files=($(ls | grep -E 'winners_curse' | grep -v .april2025.annot.gz | sed 's/outside_//' | uniq))

echo ${#files[@]}
# 2


# submit the ldsc jobs

# issue with running this with only one annotation at a time stated here:
# https://github.com/bulik/ldsc/issues/138


MEM=75000
pheno=(ibd cd uc)

for i in ${files[*]}
do
for ph in ${pheno[@]}
do
bsub -J"ldsc_pf" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group \
-e ${path_gwas}post_imputation/log/${ph}_${i}_ldsc_pf_no_baseline_stderr \
-o ${path_gwas}post_imputation/log/${ph}_${i}_ldsc_pf_no_baseline_stdout \
"ldsc.py \
--h2 ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/${ph}_eur_tier2_list_variants_rate_0.5_info_0.9_nohla_sumstats_munged.parquet \
--w-ld-chr ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/regression_weight_files/eur_tier2_rate_0.5_info_0.9_allarrays/weights.april2025. \
--ref-ld-chr ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/${i}/${i}.sorted.april2025.thin.,${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/no_baseline_files/outside_${i}/outside_${i}.sorted.april2025.thin. \
--overlap-annot \
--thin-annot \
--print-coefficients \
--print-delete-vals \
--not-M-5-50 \
--out ${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/output/${ph}.no_baseline_both_annotations.${i}.files_version_april2025"
done
done


### CONTINUE HERE!!!!!


for i in ${files[*]}
do
for ph in ${pheno[@]}
do
echo ${i} && tail -50  ${path_gwas}post_imputation/log/${ph}_${i}_ldsc_pf_no_baseline_stdout  | grep -E "Successfully|Exit"
done
done

#### explore the results

MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(ggplot2)
library(ggpubr)
library(colorspace)
library(rcartocolor)
library(qvalue)

path_gwas="/path/to/ibdgwas/IIBDGC/"

files<-list.files(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/output/",sep=""))
files<-files[grep(".results",files)]
files<-files[grep("winners_curse",files)]


files<-files[grep("no_baseline_both_annotations",files)]
files<-files[!grepl("annotations.files",files)]




for (i in 1:length(files)) {

    tmp<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/output/",files[i],sep=""),head=T)
    tmp$pheno<-toupper(gsub(".no_baseline_both_annotations.*","",files[i]))
    tmp$class<-gsub(".*baseline_both_annotations.","",files[i])
    tmp$class<-gsub(".files_version_april2025.results","",tmp$class)
    tmp$class<-paste0(c("inside_","outside_"),tmp$class)
    # tmp<-tmp[which(tmp$Category %in% c("L2_1","L2_0")),]
    # tmp$Category<-gsub("L2_0","",tmp$Category)
    # tmp$Category<-gsub("L2_0","",tmp$Category)

    if(i==1) {
        enrich<-tmp
    } else {
        enrich<-rbind(enrich,tmp)
    }

}


enrich
#    Category Prop._SNPs Prop._h2 Prop._h2_std_error Enrichment
#      <char>      <num>    <num>              <num>      <num>
# 1:     L2_0    0.19167  0.72449           0.017603    3.78000
# 2:     L2_1    0.80820  0.27556           0.017605    0.34095
# 3:     L2_0    0.19167  0.76228           0.014679    3.97710
# 4:     L2_1    0.80820  0.23777           0.014681    0.29419
# 5:     L2_0    0.19167  0.73804           0.016551    3.85060
# 6:     L2_1    0.80820  0.26201           0.016553    0.32419
#    Enrichment_std_error Enrichment_p Coefficient Coefficient_std_error
#                   <num>        <num>       <num>                 <num>
# 1:             0.091839   1.9462e-36  1.9616e-07            1.1242e-08
# 2:             0.021783   1.9911e-36  1.7691e-08            1.0384e-09
# 3:             0.076584   1.9180e-41  1.4731e-07            7.8316e-09
# 4:             0.018165   1.9550e-41  1.0895e-08            6.1386e-10
# 5:             0.086352   2.0572e-40  1.6210e-07            8.6308e-09
# 6:             0.020482   2.1051e-40  1.3646e-08            8.1479e-10
#    Coefficient_z-score  pheno                                class
#                  <num> <char>                               <char>
# 1:              17.449     CD  inside_ibd_regions_no_winners_curse
# 2:              17.036     CD outside_ibd_regions_no_winners_curse
# 3:              18.809    IBD  inside_ibd_regions_no_winners_curse
# 4:              17.748    IBD outside_ibd_regions_no_winners_curse
# 5:              18.782     UC  inside_ibd_regions_no_winners_curse
# 6:              16.748     UC outside_ibd_regions_no_winners_curse

# COMPARED TO PREVIOUS RESULTS:


# enrich
#     Category Prop._SNPs Prop._h2 Prop._h2_std_error Enrichment
#       <char>      <num>    <num>              <num>      <num>
#  1:     L2_0    0.11176  0.58336           0.021811    5.21990
#  2:     L2_1    0.88811  0.41670           0.021814    0.46920
#  3:     L2_0    0.21304  0.76805           0.016558    3.60520
#  4:     L2_1    0.78683  0.23199           0.016561    0.29484
#  5:     L2_0    0.11176  0.60842           0.019017    5.44420
#  6:     L2_1    0.88811  0.39164           0.019020    0.44098
#  7:     L2_0    0.21304  0.79452           0.013502    3.72950
#  8:     L2_1    0.78683  0.20552           0.013504    0.26120
#  9:     L2_0    0.11176  0.56706           0.020203    5.07400
# 10:     L2_1    0.88811  0.43301           0.020206    0.48756
# 11:     L2_0    0.21304  0.77177           0.015188    3.62270
# 12:     L2_1    0.78683  0.22827           0.015191    0.29012
#     Enrichment_std_error Enrichment_p Coefficient Coefficient_std_error
#                    <num>        <num>       <num>                 <num>
#  1:             0.195160   1.8066e-29  2.6855e-07            1.8146e-08
#  2:             0.024562   1.8580e-29  2.4135e-08            1.2509e-09
#  3:             0.077725   5.3065e-39  1.8806e-07            1.0231e-08
#  4:             0.021048   5.4234e-39  1.5377e-08            9.6919e-10
#  5:             0.170170   1.0263e-32  1.9961e-07            1.2744e-08
#  6:             0.021417   1.0520e-32  1.6166e-08            8.0478e-10
#  7:             0.063377   2.1875e-43  1.3861e-07            7.1049e-09
#  8:             0.017162   2.2274e-43  9.7063e-09            5.6240e-10
#  9:             0.180780   4.0709e-30  2.1082e-07            1.4078e-08
# 10:             0.022752   4.1859e-30  2.0255e-08            1.0420e-09
# 11:             0.071293   1.0774e-41  1.5311e-07            7.9656e-09
# 12:             0.019306   1.1005e-41  1.2260e-08            7.3403e-10
#     Coefficient_z-score  pheno           class
#                   <num> <char>          <char>
#  1:              14.799     CD ibd_old_regions
#  2:              19.295     CD ibd_old_regions
#  3:              18.380     CD     ibd_regions
#  4:              15.866     CD     ibd_regions
#  5:              15.663    IBD ibd_old_regions
#  6:              20.087    IBD ibd_old_regions
#  7:              19.509    IBD     ibd_regions
#  8:              17.259    IBD     ibd_regions
#  9:              14.976     UC ibd_old_regions
# 10:              19.439     UC ibd_old_regions
# 11:              19.222     UC     ibd_regions
# 12:              16.702     UC     ibd_regions




######################################################################################################################################################################
######################################################################################################################################################################

## plot those results, plus output from:
IIBDGC_GWAS/scripts/other/investigate_effect_of_using_different_ld_hm3_in_genetic_correlation.R
IIBDGC_GWAS/scripts/other/plot_heritability_liability_scale_different_thresholds.R


# COMPLETED JUNE 25