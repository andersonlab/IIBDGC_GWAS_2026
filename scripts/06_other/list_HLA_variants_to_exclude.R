# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# singularity exec iibdgc_postprocess_10_singularity.sif
MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R


path_gwas="/path/to/ibdgwas/IIBDGC/"

var<-read.table(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/plink_files_version_april2025/allarrays_chr6_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.bim"))

# HLA chr6: 28510120 - 33480577
# HLA extended: 23510120 - 38480577

var<-var[which(var$V4>=23510120 & var$V4<=38480577),]
# [1] 107699      6
summary(var$V4)
#     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
# 23510172 28160172 31226987 30899198 33380062 38480259 

write.table(var[,"V2",drop=F],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_nohla/list_variants_hla_expanded_region.txt"),col.names=F,row.names=F,sep="\t",quote=F)

q("no")
