# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=2000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R


path_gwas<-"/path/to/ibdgwas/IIBDGC/"

library(data.table)

args <- commandArgs(T)
chr <- as.numeric(args[1])

# to test
# chr<-22

print(chr)
lds_seg <- fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/ld_scores/allarrays_chr",chr,"_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score.ld"),header=T,colClasses=c("character",rep("numeric",8)))
quartiles <- summary(lds_seg$ldscore_SNP)

lb1 <- which(lds_seg$ldscore_SNP <= quartiles[2])
lb2 <- which(lds_seg$ldscore_SNP > quartiles[2] & lds_seg$ldscore_SNP <= quartiles[3])
lb3 <- which(lds_seg$ldscore_SNP > quartiles[3] & lds_seg$ldscore_SNP <= quartiles[5])
lb4 <- which(lds_seg$ldscore_SNP > quartiles[5])

lb1_snp <- lds_seg$SNP[lb1]
lb2_snp <- lds_seg$SNP[lb2]
lb3_snp <- lds_seg$SNP[lb3]
lb4_snp <- lds_seg$SNP[lb4]

write.table(lb1_snp, paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/snp_groups/allarrays_chr",chr,"_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group1.txt"), row.names=F, quote=F, col.names=F)
write.table(lb2_snp, paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/snp_groups/allarrays_chr",chr,"_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group2.txt"), row.names=F, quote=F, col.names=F)
write.table(lb3_snp, paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/snp_groups/allarrays_chr",chr,"_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group3.txt"), row.names=F, quote=F, col.names=F)
write.table(lb4_snp, paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/snp_groups/allarrays_chr",chr,"_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group4.txt"), row.names=F, quote=F, col.names=F)

q("no")
