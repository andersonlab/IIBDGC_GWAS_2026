# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# singularity exec iibdgc_postprocess_10_singularity.sif


MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

library(winnerscurse)
library(data.table)

set.seed(1900)

ids<-fread("~/Desktop/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz")
ids<-as.data.frame(ids)
pheno<-c("ibd","cd","uc")

for (ph in pheno) {
  
  if (ph=="ibd") {
    col_ids<-c("MarkerName","BETA_ibd_eur_tier_2","SE_ibd_eur_tier_2","P-value_ibd_eur_tier_2","updated_region")
  } else if (ph=="cd") {
    col_ids<-c("MarkerName","BETA_cd_eur_tier_2","SE_cd_eur_tier_2","P-value_cd_eur_tier_2","updated_region")
  } else if (ph=="uc") {
    col_ids<-c("MarkerName","BETA_uc_eur_tier_2","SE_uc_eur_tier_2","P-value_uc_eur_tier_2","updated_region")
  }
  
  tmp<-ids[,col_ids]
  
  colnames(tmp)<-c("rsid", "beta", "se","pvalue","updated_region")
  tmp<-tmp[which(tmp$pvalue<5E-8),]
  
  tmp_bt_se <- se_adjust(summary_data = tmp[,c(1:3)], method = "BR_ss", n_boot=2500)
  head(tmp_bt_se)
  
  tmp_bt_se$adj_pval<-2 * pnorm(-abs(tmp_bt_se$beta_BR_ss/tmp_bt_se$adj_se))
  
  tmp<-merge(tmp_bt_se,tmp[,c("rsid","pvalue","updated_region")],by="rsid")

  if(ph=="ibd") {
    all<-tmp
  } else {
    all<-rbind(all,tmp)
  }
  
  rm(tmp_bt_se)
}


dim(all[which(all$adj_pval>=5E-8),])
# [1] 153   8
dim(all)
# [1] 1070    8

gws_regions<-names(table(all$updated_region[which(all$adj_pval<5E-8)]))
        
length(names(table(ids$updated_region)))  
# [1] 362              
       
all_regions<-names(table(ids$updated_region))      

length(all_regions)
# [1] 362

length(all_regions[which(!all_regions %in% gws_regions)])      
# [1] 55  

to_exclude<-all_regions[which(!all_regions %in% gws_regions)]

# regions to exclude from the heritability analysis:
write.table(to_exclude,"~/Desktop/list_ibd_regions_susceptible_winners_course.txt",col.names=F,row.names=F,sep="\t",quote=F)


table(ids$class_signal_final_exome[which(ids$updated_region %in% to_exclude)])
# new_cojo_supervised_gw_significant_multiancestry_known_signal                    new_cojo_supervised_gw_significant_multiancestry_new_signal new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant 
# 5                                                                                13                                                          1 
# new_cojo_unsupervised_known_signal                                               new_cojo_unsupervised_new_signal 
# 11                                                                               27 

