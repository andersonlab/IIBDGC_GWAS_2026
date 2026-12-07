# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# 2026-12-02 ROUTE 2 FIX (tracker; checks/check_route2_half_condition_links.R, job 235609): the route 2 split (tmp2)
# tested only "GWAS local lead ~ index .y r2 >= 0.6", not "QTL lead ~ local lead r2 >= 0.6" (both are required in
# coloc_subset_results_by_ld_leads_noFM.R). A coloc kept via route 1 for one signal was thus ALSO attached to the
# signal tagged by its GWAS local lead: 23 false gene-signal-pheno links (297 coloc rows; e.g. ASCL2 / TSPAN32 / CD81
# at cd chr11:1852991). Both conditions now required. Indirect (true route 2) links are KEPT (user 2026-12-02).
# Old copy: scripts/deprecated/deprecated_evaluate_direction_effect_QTL_risk_variant_noFM_before_route2_fix_2026_12_02.R. Expected outputs below: before this fix.

 
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=8000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q cpu-interactive R

# 2026-12-01 (tracker H7): expected-output comments added from the 66 rule A re-run logs
# (plots/tmp_logs_scorefix/rerun_coloc_rule_A_wald_<chr>_<pheno>.Rout, jobs 943683-943757 + 962661 for 19_cd at 8 GB,
# 2026-11-30/12-01; all 66 OK per other/checks/check_rule_A_wald_jobs.sh). Pre-edit copy:
# scripts/deprecated/deprecated_evaluate_direction_effect_QTL_risk_variant_noFM_before_H7_comments_2026_12_01.R

# SPEED-UP 2026-12-01 (allele fix re-run, part B; rule A run took up to 7.8 h for chr 1): same output, faster:
#   (1) the GWAS summary statistics of this chr x pheno are read ONCE before the row loop (columns MarkerName, BETA, SE)
#       instead of once per row; the loop subsets them to the LD tags exactly as before;
#   (2) the +-2 Mb tabix lines are pre-filtered with a fixed-string match on the row's gene id before parsing (a superset
#       of the exact gene filter that follows, so the same rows survive); if no line matches, all lines are parsed as before.
# Old copy: scripts/deprecated/deprecated_evaluate_direction_effect_QTL_risk_variant_noFM_before_speedup_2026_12_01.R
library(data.table)
library(rtracklayer)
library(stringr)
library(qvalue)

rm(list=ls())

args<-commandArgs(trailingOnly=TRUE)

chr<-args[1]
ph<-args[2]

# for testing purposes
# chr<-1
# ph<-"ibd"


path_gwas<-"/path/to/ibdgwas/IIBDGC/"
path_eqtl<-"/path/to/project"


# LOAD THE INDEPENDENT SIGNALS - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_38_2_define_independent_signals_using_as_ref_cojo_agnostic_results.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 210

all<-all[which(all$chr==chr),]
dim(all)
# signals on this chr x 210, e.g. chr 1: 77, chr 2: 55, chr 21: 9

# LOAD THE COLOCALIZATION RESULTS - SEE ~/git/IIBDGC_GWAS/scripts/other/coloc_subset_results_by_ld_leads.R
coloc_results<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_filtered_by_gwas_r2_0.6_allpheno_noFM_with_beta.tsv",sep=""),head=T)
coloc_results<-as.data.frame(coloc_results)
coloc_results<-coloc_results[which(coloc_results$chr==chr),]
coloc_results<-coloc_results[which(coloc_results$pheno_coloc==ph),]
dim(coloc_results)
# per chr x pheno, 43 columns; e.g. chr 1: cd 604 / uc 708 / ibd 764; summed over the 22 chr: cd 3799 / uc 3433 /
# ibd 4343 (= 11,575 rows of the rule A coloc file)


# COMBINE BOTH
for (i in c(1:nrow(all))) {

    # IIBDGC_GWAS_index_variant in LD with local GWAS lead:
    tmp1<-coloc_results[which(coloc_results$IIBDGC_GWAS_index_variant.x==all$MarkerName[i] & coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.6),c("IIBDGC_GWAS_index_variant.x","pheno_coloc","qtl_lead","gene","gene_name","Beta_eqtl","SE_eqtl","Pvalue_eqtl","PP.H4.abf","cohort","study_label","condition_name","R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead")]

    # IIBDGC_GWAS_index_variant in LD with eQTL lead:
    tmp2<-coloc_results[which(coloc_results$IIBDGC_GWAS_index_variant.y==all$MarkerName[i] & coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead>=0.6 & (coloc_results$R2_MarkerName_gwas_local_lead_MarkerName_eqtl_lead>=0.6) %in% TRUE),c("IIBDGC_GWAS_index_variant.y","pheno_coloc","qtl_lead","PP.H4.abf","Beta_eqtl","SE_eqtl","Pvalue_eqtl","cohort","gene","gene_name","study_label","condition_name","R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead")]

    colnames(tmp1)[1]<-"IIBDGC_GWAS_index_variant"
    colnames(tmp2)[1]<-"IIBDGC_GWAS_index_variant"

    colnames(tmp1)[13]<-"R2"
    colnames(tmp2)[13]<-"R2"

    tmp<-rbind(tmp1,tmp2)
    tmp<-tmp[!duplicated(tmp),]

    if (i==1) {
        dat<-tmp
    } else {
        dat<-rbind(dat,tmp)
    }

}

dat<-as.data.frame(dat)
dat$Y<-paste(dat$condition_name,dat$pheno_coloc,sep="_")
dat$MarkerName_eqtl_lead<-gsub("_",":",dat$qtl_lead)

dat$chr<-gsub("chr","",dat$MarkerName_eqtl_lead)
dat$chr<-as.numeric(gsub(":.*","",dat$chr))

dat$position<-gsub(":[A-Z]*:[A-Z]*$","",dat$MarkerName_eqtl_lead)
dat$position<-as.numeric(gsub("chr[0-9]{1,2}:","",dat$position))
dim(dat)
# per chr x pheno, 17 columns; e.g. chr 1: cd 1009 / uc 1153 / ibd 1314 rows; summed over the 22 chr (= rows of the
# wald files without headers): cd 6919 / uc 5931 / ibd 7758 (rule A; before: cd 6130 / uc 5377 / ibd 6955)

# exclude chr12:110259525:G:A - not present in genotyping data
dat<-dat[which(dat$IIBDGC_GWAS_index_variant!="chr12:110259525:G:A"),]
dat$n_variants_in_ld_for_wr<-NA
dat$mean_wald_ratio<-NA
dat$sd_wald_ratio<-NA
dat$betas_wald_ratio<-NA

# 2026-12-01 speed-up (1): GWAS summary statistics of this chr x pheno read once (was: inside the loop, every row)
gwas_all<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/",ph,"/",chr,"_",ph,"_meta_eur_tier_2_noGC_PCs_firthse_formatted_A2_effect_and_alternative_with_per_sample_rate_and_avgA2freq_withNeff.txt.gz",sep=""),head=T,select=c("MarkerName","BETA","SE"))
cat("GWAS variants read once:", nrow(gwas_all), "| coloc rows to process:", nrow(dat), "\n")
t_start<-Sys.time()

for (i in 1:nrow(dat))  {

    file_name<-paste0("/path/to/project",dat$cohort[i],"/nominal/",dat$condition_name[i],"/",dat$condition_name[i],".tsv.gz")

    if (dat$cohort[i]=="IBDverse") {
        file_name<-paste0("/path/to/project",dat$condition_name[i],"/",dat$condition_name[i],".tsv.gz")
    } else if (dat$cohort[i]=="hu_2021") {
        file_name<-paste0("/path/to/project",dat$cohort[i],"/nominal/",dat$condition_name[i],"/",dat$condition_name[i],".tsv.gz")
    }

    if (!file.exists(file_name)) {
        print(i)
    }

    param<-GRanges(c(dat$chr[i]), IRanges((dat$position[i]-2000000):(dat$position[i]+2000000)))
    tbx<-Rsamtools::TabixFile(file_name)

    res <- Rsamtools::scanTabix(tbx, param=param)
    # 2026-12-01 speed-up (2): parse only lines containing the gene id (superset of the exact filter below)
    if (!is.na(dat$gene[i]) && nzchar(dat$gene[i])) {
        keep <- grepl(dat$gene[i], res[[1]], fixed=TRUE)
        if (any(keep)) res[[1]] <- res[[1]][keep]
    }

    tmp <- Map(function(elt) {
        read.csv(textConnection(elt), sep="\t", header=F)
        }, res)
    tmp<-as.data.frame(tmp[1])
    colnames(tmp)<-c("variant","r2","pvalue","molecular_trait_object_id","molecular_trait_id","maf",
                 "gene_id","median_tpm","beta","se","an","ac","chromosome","position","ref","alt","type","rsid")

    tmp$gene<-gsub("\\.[0-9]{1,2}$","",tmp$molecular_trait_object_id)
    tmp<-tmp[which(tmp$gene %in% dat$gene[i]),]
    
    tmp$eqtl_MarkerName<-gsub("_",":",tmp$variant)
    tmp$eqtl_MarkerName<-gsub("chr","",tmp$eqtl_MarkerName)
    tmp$eqtl_MarkerName<-paste0("chr",tmp$eqtl_MarkerName)

    # load ld:
    ld<-fread(paste0(path_gwas,"post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr",chr,"_",dat$IIBDGC_GWAS_index_variant[i],"_list_653_index_ld_r2_0.6.tags"),head=F)
    colnames(ld)<-"MarkerName"
    
    tmp<-tmp[which(tmp$eqtl_MarkerName %in% ld$MarkerName),]
    # print(dim(tmp))

    # load GWAS results:
    gwas<-gwas_all[which(gwas_all$MarkerName %in% ld$MarkerName),c("MarkerName","BETA","SE")]   # 2026-12-01: was fread() here
    colnames(gwas)[2:3]<-paste(colnames(gwas)[2:3],"gwas",sep="_")

    tmp<-merge(tmp,gwas,by.x="eqtl_MarkerName",by.y="MarkerName")

    tmp$wald_ratio<-tmp$beta/tmp$BETA_gwas

    dat$n_variants_in_ld_for_wr[i]<-nrow(tmp)
    dat$mean_wald_ratio[i]<-mean(tmp$wald_ratio)
    dat$sd_wald_ratio[i]<-sd(tmp$wald_ratio)
    dat$betas_wald_ratio[i]<-paste(tmp$wald_ratio,collapse="|")
    if (i %% 100 == 0) cat("row", i, "of", nrow(dat), "-", round(as.numeric(difftime(Sys.time(), t_start, units="mins")), 1), "min\n")

}
cat("Wald loop done:", nrow(dat), "rows in", round(as.numeric(difftime(Sys.time(), t_start, units="mins")), 1), "min\n")

fwrite(dat,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/tmp_coloc_filtered_by_gwas_r2_0.6_allpheno_with_beta_with_wald_ratio_",chr,"_",ph,".tsv"),
col.names=T,row.names=F,quote=F,sep="\t")

q("no")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_wald_*.Rout + rerun_coloc_r2fix_wald_compare.txt
# 66/66 jobs OK; 22 of 66 chr x pheno files changed, rows only REMOVED (none new), 297 rows in total = the colocs that
# were double-attached by the half condition (largest: 11_cd 1037 -> 940, 11_ibd 975 -> 927, 1_uc 1153 -> 1115,
# 4_ibd 167 -> 145). Unchanged files: identical to the _before_route2_fix_2026_12_02 backups.
