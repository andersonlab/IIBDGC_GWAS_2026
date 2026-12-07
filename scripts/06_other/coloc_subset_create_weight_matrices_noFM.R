# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# 2026-12-02 ROUTE 2 FIX (tracker; checks/check_route2_half_condition_links.R, job 235609): the route 2 split (tmp2)
# tested only "GWAS local lead ~ index .y r2 >= 0.6", not "QTL lead ~ local lead r2 >= 0.6" (both are required in
# coloc_subset_results_by_ld_leads_noFM.R). A coloc kept via route 1 for one signal was thus ALSO attached to the
# signal tagged by its GWAS local lead: 23 false gene-signal-pheno links (297 coloc rows; e.g. ASCL2 / TSPAN32 / CD81
# at cd chr11:1852991). Both conditions now required. Indirect (true route 2) links are KEPT (user 2026-12-02).
# Old copy: scripts/deprecated/deprecated_coloc_subset_create_weight_matrices_noFM_before_route2_fix_2026_12_02.R. Expected outputs below: before this fix.


# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=4000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q cpu-interactive R

# 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run logs
# (plots/tmp_logs_scorefix/rerun_coloc_rule_A_matrix_{cd,uc,ibd}.Rout, 2026-12-01 06:07); values before the score
# fix / rule A kept in brackets. Pre-edit copy: scripts/deprecated/deprecated_coloc_subset_create_weight_matrices_noFM_before_H7_comments_2026_12_01.R

library(data.table)
library(plyr)
library(dplyr)

rm(list=ls())

# provide PHENOTYPE
args = commandArgs(trailingOnly=TRUE)

pheno<-args[1]
# pheno<-"cd"
# pheno<-"ibd"

print(pheno)

path_gwas<-"/path/to/ibdgwas/IIBDGC/"
path_eqtl<-"/path/to/project"

# LOAD THE COLOCALIZATION RESULTS - SEE ~/git/IIBDGC_GWAS/scripts/other/coloc_subset_results_by_ld_leads.R
coloc_results<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_filtered_by_gwas_r2_0.6_allpheno_noFM_with_beta.tsv",sep=""),head=T)
coloc_results<-as.data.frame(coloc_results)
dim(coloc_results)
# [1] 11575    43   (rule A, 2026-12-01; was 10420 x 41)

# LOAD THE MAP FOR COLOCALIZATION RESULTS - SEE ~/git/snakemake_colocalisation/scripts/create_maps_for_IIBDGC.R
map<-fread("/path/to/project/map_files.txt.gz",head=T)
map<-as.data.frame(map)
map<-map[which(map$cohort!="edQTL_GTEX"),]
map<-map[which(map$quant_method %in% c("aptamer","ge","microarray")),]

# LOAD THE ENRICHMENT RESULTS - SEE ~/git/IIBDGC_GWAS/scripts/other/plot_enrichment_analyses.R
enrich<-fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_enrichment_analyses_eqtl_pqtl.tsv",head=T)
enrich<-as.data.frame(enrich)
enrich<-enrich[which(enrich$Category %in% map$id_map),]

enrich<-enrich[which(enrich$pheno==toupper(pheno)),]

dim(enrich)
# [1] 495  20   (cd, uc, ibd)

## only retain those singnificant
enrich<-enrich[which(enrich$Enrichment_p<=(0.05)),]
dim(enrich)
# cd 492 / uc 489 / ibd 491 (x 20)


# LOAD THE INDEPENDENT SIGNALS - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_38_2_define_independent_signals_using_as_ref_cojo_agnostic_results.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 210


# vec<-c("IIBDGC_GWAS_index_variant","MarkerName_eqtl_lead","gene","Beta_eqlt","SE_eqtl","Pvalue_eqtl","PP.H4.abf","cohort","study_label","condition_name",map$id_map)
# dat<-as.data.frame(matrix(nrow=1,ncol=length(vec)))
# colnames(dat)<-vec
# rm(vec)

dat_list <- vector("list", nrow(all))
for (i in seq_len(nrow(all))) {

    # IIBDGC_GWAS_index_variant in LD with local GWAS lead:
    tmp1<-coloc_results[coloc_results$IIBDGC_GWAS_index_variant.x==all$MarkerName[i] & coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.6, c("IIBDGC_GWAS_index_variant.x","qtl_lead","gene","gene_name","Beta_eqtl","SE_eqtl","Pvalue_eqtl","PP.H4.abf","cohort","study_label","condition_name","R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead")]

    # IIBDGC_GWAS_index_variant in LD with eQTL lead:
    tmp2<-coloc_results[coloc_results$IIBDGC_GWAS_index_variant.y==all$MarkerName[i] & coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead>=0.6 & (coloc_results$R2_MarkerName_gwas_local_lead_MarkerName_eqtl_lead>=0.6) %in% TRUE, c("IIBDGC_GWAS_index_variant.y","qtl_lead","PP.H4.abf","Beta_eqtl","SE_eqtl","Pvalue_eqtl","cohort","gene","gene_name","study_label","condition_name","R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead")]

    colnames(tmp1)[c(1, 12)] <- c("IIBDGC_GWAS_index_variant", "R2")
    colnames(tmp2)[c(1, 12)] <- c("IIBDGC_GWAS_index_variant", "R2")

    tmp <- rbind(tmp1, tmp2)
    dat_list[[i]] <- tmp[!duplicated(tmp), ]

}
dat <- do.call(rbind, dat_list)
rm(dat_list)

# relabel pqtl id:
dat$gene_name[which(is.na(dat$gene_name))]<-dat$gene[which(is.na(dat$gene_name))]


dat1<-dat[,c("IIBDGC_GWAS_index_variant","gene_name")]
dat1<-dat1[!duplicated(dat1),]

final_list <- vector("list", nrow(dat1))
for (i in seq_len(nrow(dat1))) {

    tmp <- dat[dat$IIBDGC_GWAS_index_variant==dat1$IIBDGC_GWAS_index_variant[i] & dat$gene_name==dat1$gene_name[i], ]

    tmp_enrich <- as.data.frame(t(enrich[enrich$Category %in% tmp$condition_name, c("Category","Coefficient_zscore")]))
    colnames(tmp_enrich) <- tmp_enrich[1, ]
    tmp_enrich <- tmp_enrich[-1, , drop=FALSE]

    row <- cbind(dat1[i, ], tmp_enrich)
    final_list[[i]] <- as.data.frame(row)

}
dat_final <- rbind.fill(final_list)
rm(final_list)

dim(dat_final)
# [1] 694 420   (cd, uc, ibd; rule A, 2026-12-01; before rule A cd 651 x 410)

# 2026-11-30: the context columns come from t() of a mixed data.frame, i.e. CHARACTER padded to a common
# width (" 2.5000", "-1.3957"); pmax on them compared alphabetically, so a negative z won over a positive one.
# Convert to numeric first, then take the max (NA if the gene has no enriched context, as before).
# Old version: scripts/deprecated/deprecated_<this script>_before_numeric_score_2026_11_30.R
dat_final[,3:ncol(dat_final)]<-lapply(dat_final[,3:ncol(dat_final),drop=F],function(x) as.numeric(as.character(x)))
dat_final$score<-do.call(pmax,c(dat_final[,3:ncol(dat_final)],na.rm=T))
dat_final$score<-as.numeric(dat_final$score)

summary(dat_final$score)
# rule A, 2026-12-01 (numeric max):
#      Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
# cd  -1.065   1.515   2.551   2.181   2.911   4.681
# uc  -0.677   2.157   3.089   2.884   3.853   4.118
# ibd -1.396   1.832   2.782   2.508   3.361   3.948
# (character pmax before 2026-11-30, ibd: -1.3957 0.5777 2.0593 1.7415 2.9672 3.9476)

fwrite(dat_final,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_",pheno,"_zscore_genes_tissue_noFM.tsv.gz"),col.names=T,row.names=F,quote=F,sep="\t")


q("no")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_matrix_{cd,uc,ibd}.Rout
# per pheno: colocs 11,558 x 44; signal-gene rows 671 x 420 contexts (was 693); signals 619
# score summary (min / median / max): cd -1.065 / 2.551 / 4.681; uc -0.677 / 3.072 / 4.118; ibd -1.396 / 2.782 / 3.948
