# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# RUN META-ANALYSIS OF EUROPEAN SAMPLES WITH GENOTYPED DATA AVAILABLE

ph=$1
j=$2

path_gwas=/path/to/ibdgwas/IIBDGC/
path=/path/to/ibdgwas_bioresource/

## CREATE INPUT FILE PER CHROMOSOME
# ALLELELABELS NON-EFFECT-ALLELE EFFECT-ALLELE 

echo "
MARKERLABEL ID
ALLELELABELS ALLELE0 ALLELE1
EFFECT BETA
STDERR SE

# GENOMICCONTROL ON

SCHEME STDERR

ADDFILTER A1FREQ >= 0.001
ADDFILTER A1FREQ <= 0.999
ADDFILTER INFO >= 0.4

CUSTOMVARIABLE TotalSampleSize
LABEL TotalSampleSize as N

PROCESS ${path_gwas}post_imputation/2022/analysis/stage_2_summary_statistics/ukbb/${ph}/allchr_ukbb_eur_step2_${ph}_eur_sex_PCs_firthse_${ph}.regenie.gz
PROCESS ${path_gwas}post_imputation/2022/analysis/stage_2_summary_statistics/finngen/${ph}/allchr_finngen_r10_K11_${ph}.regenie.gz
PROCESS ${path_gwas}post_imputation/2022/analysis/stage_2_summary_statistics/decode/${ph}/allchr_decode_${ph}_30062021_edited_noMult.regenie.gz
PROCESS ${path_gwas}post_imputation/2022/analysis/stage_2_summary_statistics/danish/${ph}/allchr_danish_gsa_${ph}_eur_sex_10PCs_saige_spa.regenie.gz
PROCESS ${path_gwas}post_imputation/2022/analysis/stage_2_summary_statistics/ibdbioresource/${ph}/allchr_interval_ibdbioresource_eur_step2_${ph}_eur_sex_PCs_firthse_${ph}.regenie.gz

OUTFILE ${path_gwas}/post_imputation/2022/analysis/metaanalysis/${ph}/allchr_${j}_${ph}_meta_noGC_PCs_firthse_eur_tier_2_only_ .txt

ANALYZE HETEROGENEITY

QUIT" > ${path_gwas}/post_imputation/2022/analysis/metaanalysis/log/allchr_${j}_${ph}_metal_input_noGC_PCs_firthse_eur_tier_2_only.txt

# EXECUTE METAL
/path/to/software/metal/./metal ${path_gwas}/post_imputation/2022/analysis/metaanalysis/log/allchr_${j}_${ph}_metal_input_noGC_PCs_firthse_eur_tier_2_only.txt



