# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=5000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

path_gwas="/path/to/ibdgwas/IIBDGC/"

library(data.table)

args <- commandArgs(T)
ph <- as.character(args[1])

# to test
# ph <- "uc"


array<-c("illumina370","affymetrix6","humanomniexpress","affymetrix500","humancoreexome","humanomni1","quad610","gsa","illuminaexome")

if(ph=="cd") {
    array<-c("illumina370","affymetrix6","affymetrix500","humancoreexome","humanomni1","quad610","gsa","illuminaexome")
}

fam<-fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/plink_files_version_april2025/allarrays_chr1_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.fam"))

for (i in 1:length(array)) {
    tmp<-fread(paste0(path_gwas,"post_imputation/2022/",array[i],"/phenotype_data/",array[i],"_all_studies_merged_eur_all_phenotype_",ph))
    if(i==1) {
        ph_dat<-tmp
    } else {
        ph_dat<-rbind(ph_dat,tmp)
    }
    rm(tmp)
}

ph_dat<-ph_dat[,c(1,3)]
colnames(ph_dat)<-c("V1","pheno")

for (i in 1:length(array)) {
    tmp<-fread(paste0(path_gwas,"post_imputation/2022/",array[i],"/phenotype_data/",array[i],"_all_studies_merged_eur_all_covariate_sex_PCs"))
    tmp$array<-array[i]
    if(i==1) {
        cov_dat<-tmp
    } else {
        cov_dat<-rbind(cov_dat,tmp,fill=TRUE)
    }
    rm(tmp)
}
cov_dat<-cov_dat[,c("FID","sex","array")]
colnames(cov_dat)[1]<-c("V1")

fam<-merge(fam[,1:2],ph_dat,by="V1",all.x=T)
fam<-merge(fam,cov_dat,by="V1",all.x=T)

# rather than using the PCs estimated per array, use the EUR PCs e
# for (i in 1:length(array)) {

#     # see step 29 for how this file was generated
#     tmp<-read.table(paste(path_gwas,"pre_imputation/QC/pca_1000gp/",array[i],"_all_studies_merged_eur_all_pruned_withDuplicates_ref_pcs_new_projection.sscore",sep=""),head=F)
#     colnames(tmp)<-c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM",paste("PC",seq(1:40),sep=""))

#     if(i==1) {
#         pcs<-tmp
#     } else {
#         pcs<-rbind(pcs,tmp,fill=TRUE)
#     }
#     rm(tmp)
# }

# pcs<-pcs[,c(1,6:11)]
# colnames(pcs)[1]<-c("V1")

# PCS on EUR subset, not informed by 1000GP - so first PC captures Askenazy Jewish ancestry
pcs<-read.table(paste(path_gwas,"pre_imputation/QC/pca_1000gp/iibdgc_EUR_withDuplicates_ref_pcs_new_projection_edited.sscore",sep=""),head=T,sep="\t")
pcs<-pcs[,c("FID",paste("PC",seq(1:10),sep=""))]

fam<-merge(fam,pcs,by.x="V1",by.y="FID",all.x=T)

# # add multiancestry PCs:
# pca<-read.table(paste(path_gwas,"pre_imputation/QC/pca_1000gp/1000GP_all_b37_plus_iibdgc_merged_withDuplicates_noHighLD_noassoclogP4_pruned_new_projection.sscore",sep=""),head=F)
# colnames(pca)<-c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM","PC1_AVG","PC2_AVG","PC3_AVG","PC4_AVG","PC5_AVG","PC6_AVG"
#                  ,"PC7_AVG","PC8_AVG","PC9_AVG","PC10_AVG")
# pca<-pca[,c("FID","PC1_AVG","PC2_AVG","PC3_AVG","PC4_AVG","PC5_AVG","PC6_AVG","PC7_AVG","PC8_AVG","PC9_AVG","PC10_AVG")]

# fam<-merge(fam,pca,by.x="V1",by.y="FID")

# recode missing covariates:
fam$sex[which(is.na(fam$pheno))]<-"NA"
fam$array[which(is.na(fam$array))]<-"NA"
fam$PC1[which(is.na(fam$PC1))]<-"NA"
fam$PC2[which(is.na(fam$PC2))]<-"NA"
fam$PC3[which(is.na(fam$PC3))]<-"NA"
fam$PC4[which(is.na(fam$PC4))]<-"NA"
fam$PC5[which(is.na(fam$PC5))]<-"NA"
fam$PC6[which(is.na(fam$PC6))]<-"NA"
fam$PC7[which(is.na(fam$PC7))]<-"NA"
fam$PC8[which(is.na(fam$PC8))]<-"NA"
fam$PC9[which(is.na(fam$PC9))]<-"NA"
fam$PC10[which(is.na(fam$PC10))]<-"NA"


# recode missing pheno:
fam$pheno[which(is.na(fam$pheno))]<-"-9"
table(fam$pheno)

# ibd
#     0     1 
# 40060 62501 

# cd
#    -9     0     1 
# 29727 37274 35560

# uc
#    -9     0     1 
# 38181 39248 25132

# recode sex:

fam$sex[which(fam$sex==1)]<-"M"
fam$sex[which(fam$sex==2)]<-"F"
table(fam$sex)


# retain only those participants included in the grm file (all related excluded)

keep<-fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms/unrelated_grm_allchr_0.1_pruned.grm.id"),head=F)
dim(fam)
# [1] 102561     11
dim(keep)
# [1] 79059     2

fam<-fam[which(fam$V1 %in% keep$V1),]
dim(fam)
# [1] 79059    11

## save phenotype file:
fwrite(fam[,c("V1","V2","pheno")],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms/phenotype_files/",ph,".phen"),col.names=F,row.names=F,quote=F,sep="\t")

## save discrete covariates:
fwrite(fam[,c("V1","V2","sex","array")],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms/phenotype_files/",ph,".covar"),col.names=F,row.names=F,quote=F,sep="\t")

## save quantitative covariates:
# fwrite(fam[,c("V1","V2","PC1","PC2","PC3","PC4","PC5","PC6","PC7","PC8","PC9","PC10","PC1_AVG","PC2_AVG","PC3_AVG","PC4_AVG","PC5_AVG","PC6_AVG","PC7_AVG","PC8_AVG","PC9_AVG","PC10_AVG")],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms/phenotype_files/",ph,".qcovar"),col.names=F,row.names=F,quote=F,sep="\t")
fwrite(fam[,c("V1","V2","PC1","PC2","PC3","PC4","PC5","PC6","PC7","PC8","PC9","PC10")],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/greml_ldms/phenotype_files/",ph,".qcovar"),col.names=F,row.names=F,quote=F,sep="\t")

q("no")
