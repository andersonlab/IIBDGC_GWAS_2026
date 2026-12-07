# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# # # FOR EACH ONE OF THE ASSOCIATED variants, DEFINE PHENOTYPE


# # # 1.- EXTRACT VARIANTS FROM LIST OF INDEX VARIANTS DEFINED IN STEP 38:

# # # singularity exec iibdgc_postprocess_10_singularity.sif

# # path_gwas="/path/to/ibdgwas/IIBDGC/"
# # ph=ibd
# # array=(humancoreexome gsa)

# # # list of credible sets by Ruize:
# # /path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_results_06_01_2025_list_of_variants.csv
# # /path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_results_06_01_2025.xlsx

# # cut -d',' -f10  ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_results_06_01_2025_list_of_variants.csv > \
# # ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_results_06_01_2025_MarkerNames

# # wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_results_06_01_2025_MarkerNames
# # # 7222

# # # list of index variants from COJO:
# # zcat ${path_gwas}post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal.tsv.gz | cut -f1 > \
# # ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/list_tier_2_unsupervised_conditional_frequency_with_old_index_MarkerNames
# # wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/list_tier_2_unsupervised_conditional_frequency_with_old_index_MarkerNames
# # # 1375

# # # list of old variants:
# # cut -f3 /path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/forward_regression/list_known_index_gwas_fm_2023_with_iibdgc_tier1_eas_summary_stats.tsv > \
# # ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/list_old_index_variants_MarkerNames
# # wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/list_old_index_variants_MarkerNames
# # # 391

# # cat ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_results_06_01_2025_MarkerNames \
# # ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/list_tier_2_unsupervised_conditional_frequency_with_old_index_MarkerNames \
# # ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/list_old_index_variants_MarkerNames | sort | uniq > \
# # ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames
# # wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames
# # # 8123 /path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames

# # paste <(cat ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames) <(cut -d':' -f4 ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames| cat) > \
# # ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele
# # wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele
# # # 8123 /path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele


# # # retrieve variant frequency:

# # MEM=500

# # for i in ${array[@]}
# # do 
# # for chr in {1..22} X
# # do
# # bsub -J"bgen_bed" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group \
# # -o ${path_gwas}post_imputation/2022/log/${i}_${chr}_freq_new_and_old_index_gwas_variants_plus_credible_sets_stdout \
# # -e ${path_gwas}post_imputation/2022/log/${i}_${chr}_freq_new_and_old_index_gwas_variants_plus_credible_sets_stderr \
# # "plink2 \
# # --bfile ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_subset_included_in_${ph}_analysis \
# # --threads 4 \
# # --extract ${path_gwas}post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele \
# # --freq 'counts' --out ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_subset_eur_tier_1_fm_tier_2_unsupervised_conditional_old"
# # done
# # done



# # for i in ${array[@]}
# # do 
# # echo ${i} && for chr in {1..22} X
# # do
# # echo ${chr} && tail -50 ${path_gwas}post_imputation/2022/log/${i}_${chr}_freq_new_and_old_index_gwas_variants_plus_credible_sets_stdout | grep "Successfully"
# # done
# # done


# # ### Check out frequency (counts):

# # MEM=2000
# # bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal R 


# # library(data.table)


# # path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# # # keep only samples two largest arrays, including small ones and adjust by array does not allow to converge the model:
# # array<-c("humancoreexome","gsa")

# # rm(dat)
# # for (chr in c(1:22)) {

# #   for (i in 1:length(array)) {

# #     file_raw<-paste(path_gwas,"post_imputation/2022/analysis/conditional_analysis/eur/",array[i],"_chr",chr,"_subset_eur_tier_1_fm_tier_2_unsupervised_conditional_old.acount",sep="")
    
# #     if(file.exists(file_raw)) {

# #       tmp<-read.table(file_raw,head=F,check.names=F)
# #       tmp$min_freq<-pmin(tmp$V5,tmp$V6)/rowSums(tmp[,c(5:6)])
# #       tmp<-tmp[,c(2,7)]
# #       colnames(tmp)[2]<-paste(colnames(tmp)[2],array[i],sep="_")
      
# #       if(i==1){
# #         tmp1<-tmp
# #       } else {
# #         tmp1<-merge(tmp1,tmp,by="V2",all=T)
# #       }
# #     }
# #     rm(tmp)
# #   }

# #   if(file.exists(file_raw)) {
# #     if(!exists("dat")){
# #       dat<-tmp1
# #     }else{
# #       dat<-rbind(dat,tmp1)
# #     }
# #     rm(tmp1)
# #   } else {
# #     next
# #   }
  
# # }


# # min(dat$min_freq_humancoreexome,na.rm=T)
# # # [1] 0.00026826
# # min(dat$min_freq_gsa,na.rm=T)
# # # [1] 0.000778788

# # variants<-fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele"),head=F)
# # dim(variants)
# # # [1] 8122     1

# # variants<-variants[!duplicated(variants),]
# # dim(variants)
# # # [1] 8122    1

# # dim(dat)
# # # [1] 8108    3

# # variants$V1[which(!variants$V1 %in% dat$V2)]
# # #  [1] "chr10:101436625:AATAGATAGATAGATAG:AATAGATAGATAGATAGATAG"
# # #  [2] "chr10:98808605:C:T"                                     
# # #  [3] "chr11:118273990:A:G"                                    
# # #  [4] "chr1:151281565:T:A"                                     
# # #  [5] "chr11:73152652:A:G"                                     
# # #  [6] "chr12:110259525:G:A"                                    
# # #  [7] "chr1:28131939:C:T"                                      
# # #  [8] "chr14:105963206:C:A"                                    
# # #  [9] "chr14:105968520:G:A"                                    
# # # [10] "chr21:44193942:T:C"                                     
# # # [11] "chr6:32247045:T:G"                                      
# # # [12] "chr6:34550494-G-A"                                      
# # # [13] "chr7:5436753:C:T"   

# # # keep only present in boht

# # dat<-dat[which(!is.na(dat$min_freq_humancoreexome) & !is.na(dat$min_freq_gsa)),]
# # dim(dat)
# # # [1] 8070    3
# # variants$V1[which(!variants$V1 %in% dat$V2)]
# #  [1] "chr10:101436625:AATAGATAGATAGATAG:AATAGATAGATAGATAGATAG"
# #  [2] "chr10:98808605:C:T"                                     
# #  [3] "chr11:118273990:A:G"                                    
# #  [4] "chr1:151281565:T:A"                                     
# #  [5] "chr11:73152652:A:G"                                     
# #  [6] "chr12:110259525:G:A"                                    
# #  [7] "chr1:28131939:C:T"                                      
# #  [8] "chr14:105963206:C:A"                                    
# #  [9] "chr14:105968520:G:A"                                    
# # [10] "chr21:44193942:T:C"                                     
# # [11] "chr6:32247045:T:G"                                      
# # [12] "chr6:34550494-G-A"                                      
# # [13] "chr7:5436753:C:T"                                       
# # [14] "MarkerName"                                             
# # > dat<-dat[which(!is.na(dat$min_freq_humancoreexome) & !is.na(dat$min_freq_gsa)),]
# # > dim(dat)
# # [1] 8070    3
# # > variants$V1[which(!variants$V1 %in% dat$V2)]
# # #  [1] "chr10:101436625:AATAGATAGATAGATAG:AATAGATAGATAGATAGATAG"
# # #  [2] "chr10:105644358:TA:T"                                   
# # #  [3] "chr10:125821742:T:G"                                    
# # #  [4] "chr10:60750152:A:G"                                     
# # #  [5] "chr10:98808605:C:T"                                     
# # #  [6] "chr11:118273990:A:G"                                    
# # #  [7] "chr1:151281565:T:A"                                     
# # #  [8] "chr11:73152652:A:G"                                     
# # #  [9] "chr1:19814567:G:A"                                      
# # # [10] "chr12:110259525:G:A"                                    
# # # [11] "chr1:28131939:C:T"                                      
# # # [12] "chr14:105686797:A:G"                                    
# # # [13] "chr14:105702719:A:G"                                    
# # # [14] "chr14:105721972:C:T"                                    
# # # [15] "chr14:105722906:G:T"                                    
# # # [16] "chr14:105731743:G:A"                                    
# # # [17] "chr14:105737956:C:T"                                    
# # # [18] "chr14:105742782:T:C"                                    
# # # [19] "chr14:105749143:G:A"                                    
# # # [20] "chr14:105751077:G:T"                                    
# # # [21] "chr14:105753554:C:T"                                    
# # # [22] "chr14:105757817:A:G"                                    
# # # [23] "chr14:105760146:T:A"                                    
# # # [24] "chr14:105761095:T:C"                                    
# # # [25] "chr14:105761758:A:G"                                    
# # # [26] "chr14:105769791:T:A"                                    
# # # [27] "chr14:105772740:G:A"                                    
# # # [28] "chr14:105777786:C:A"                                    
# # # [29] "chr14:105778578:A:G"                                    
# # # [30] "chr14:105779242:C:A"                                    
# # # [31] "chr14:105779492:C:T"                                    
# # # [32] "chr14:105781212:A:G"                                    
# # # [33] "chr14:105781644:C:T"                                    
# # # [34] "chr14:105782062:G:A"                                    
# # # [35] "chr14:105783193:A:C"                                    
# # # [36] "chr14:105783627:T:C"                                    
# # # [37] "chr14:105785012:G:T"                                    
# # # [38] "chr14:105795065:A:T"                                    
# # # [39] "chr14:105963206:C:A"                                    
# # # [40] "chr14:105968520:G:A"                                    
# # # [41] "chr15:34731239:A:C"                                     
# # # [42] "chr15:44802938:T:C"                                     
# # # [43] "chr16:27384341:C:CT"                                    
# # # [44] "chr16:50716899:A:G"                                     
# # # [45] "chr21:44193942:T:C"                                     
# # # [46] "chr4:42396369:G:T"                                      
# # # [47] "chr4:42635348:ATATC:A"                                  
# # # [48] "chr5:4422049:C:T"                                       
# # # [49] "chr6:32247045:T:G"                                      
# # # [50] "chr6:34550494-G-A"                                      
# # # [51] "chr7:5436753:C:T"


# # # exclude as well those with very low freq:
# # dat[which(dat$min_freq_humancoreexome<0.001 | dat$min_freq_gsa<0.001),"V2"]
# # #  [1] "chr1:66914276:C:G"   "chr2:18792705:C:CT"  "chr7:4827597:G:C"   
# # #  [4] "chr7:4881854:T:C"    "chr7:4981470:C:G"    "chr7:5139807:G:A"   
# # #  [7] "chr11:117998788:C:T" "chr16:50476064:A:G"  "chr16:50500888:G:T" 
# # # [10] "chr16:50537867:C:T"  "chr16:50588216:A:G"  "chr16:50593427:A:G" 
# # # [13] "chr16:50699481:T:A"  "chr16:50787956:A:G"

# # dat[which(dat$V2=="chr16:50537867:C:T"),]
# # #                      V2 min_freq_humancoreexome min_freq_gsa
# # # 6578 chr16:50537867:C:T             0.000656535  0.004124066


# # dat<-dat[which(dat$min_freq_humancoreexome>=0.001 & dat$min_freq_gsa>=0.001),]
# # dim(dat)
# # # [1] 8056    3

# # variants<-variants[which(variants$V1 %in% dat$V2),]
# # dim(variants)
# # # [1] 8056    2

# # dat$alt<-gsub("chr[0-9]{1,2}:[0-9]*:[A-Z]*:","",dat$V2)

# # fwrite(dat[,c("V2","alt")],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele"),
# # col.names=T,row.names=F,quote=F,sep="\t")

# # fwrite(variants[,1,drop=F],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames"),
# # col.names=T,row.names=F,quote=F,sep="\t")

# # q("no")

# # ###########################################


# # MEM=900

# # for i in ${array[@]}
# # do 
# # for chr in {1..22}
# # do
# # bsub -J"bgen_bed" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -n 4 \
# # -o ${path_gwas}post_imputation/2022/log/${i}_${chr}_bed_to_raw_stdout \
# # -e ${path_gwas}post_imputation/2022/log/${i}_${chr}_bed_to_raw_stderr \
# # "plink2 \
# # --bfile ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_subset_included_in_${ph}_analysis \
# # --threads 4 \
# # --extract ${path_gwas}post_imputation/2022/analysis/metaanalysis/forward_regression/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames \
# # --export-allele ${path_gwas}post_imputation/2022/analysis/metaanalysis/forward_regression/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele \
# # --export A --out ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index"
# # done
# # done

# # # completed


# # for i in ${array[@]}
# # do 
# # echo ${i} && for chr in {1..22} X
# # do
# # echo ${chr} && tail -50 ${path_gwas}post_imputation/2022/log/${i}_${chr}_bed_to_raw_stdout | grep "Successfully"
# # done
# # done

# # for i in ${array[@]}
# # do 
# # for chr in {1..22}
# # do
# # ls -la ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index.raw
# # done
# # done

# # for i in ${array[@]}
# # do 
# # for chr in {1..22}
# # do
# # echo ${chr} && tail -100 ${path_gwas}post_imputation/2022/log/${i}_${chr}_bed_to_raw_stdout | grep "variants remaining"
# # done
# # done


# # # Define the phenotype using a multinomial model:


# # MEM=15000

# # for chr in {1..22}
# # do
# # bsub -J"ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -n 16 -q long \
# # -e ${path_gwas}post_imputation/2022/log/def_associated_ph_index_credible_set_${chr}_stderr \
# # -o ${path_gwas}post_imputation/2022/log/def_associated_ph_index_credible_set_${chr}_stdout \
# # "Rscript ~/git/IIBDGC_GWAS/scripts/other/define_associated_phenotype_index_variants_mc16.R ${chr} > \
# # ${path_gwas}post_imputation/2022/log/define_associated_phenotype_index_variants_mc16_${chr}.Rout"
# # done


# # for chr in {1..22}
# # do
# # echo ${chr} && tail -50 ${path_gwas}post_imputation/2022/log/def_associated_ph_index_credible_set_${chr}_stdout | grep -E "Successfully|Exited"
# # done



# # ########################################################################
# # # combine all summary stats to share with Rui

# # # MEM=5000
# # # bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R


# # library(data.table)

# # path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# # files<-list.files(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/"))

# # files<-files[grep("_tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_subphenotype_models_adjusted_by_array_mc16",files)]

# # rm(dat)

# # for (i in 1:length(files)) {

# #   tmp<-fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/",files[i]),head=T)
# #   tmp$MarkerName<-gsub("_[A-Z]*$","",tmp$var_id)

# #   if(i==1) {
# #     dat<-tmp
# #   }else{
# #     dat<-rbind(dat,tmp)
# #   }
# #   rm(tmp)

# # }

# # dim(dat)
# # # [1] 8055    11

# # dat<-dat[!duplicated(dat),]
# # dat[which(duplicated(dat$MarkerName)),]
# # # 0

# # dim(dat)
# # # [1] 8055    11

# # fwrite(dat,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/allchr_tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_subphenotype_models_adjusted_by_array_mc16.tsv.gz"),
# # col.names=T,row.names=F,quote=F,sep="\t")

# # q("no")



# ###########################################
# # === ACTIVE CODE (steps below are not commented out) ===
# ###########################################

# # singularity exec iibdgc_postprocess_10_singularity.sif


# # RE RUN THE MODELS WITH PCS JUST FOR THE FINAL LIST OF VARIANTS

# MEM=3000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q yesterday R

# library(data.table)
# rm(list=ls())

# path_gwas<-"/path/to/ibdgwas/IIBDGC/"


# all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model.tsv.gz",sep=""))
# all<-as.data.frame(all)
# dim(all)
# # [1] 689 163

# variants<-fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/fine_mapping/tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_markerNames_AltAllele"),head=F)
# dim(variants)

# variants<-variants[which(variants$V1 %in% all$MarkerName),]
# dim(variants)
# # [1] 689   2

# fwrite(variants,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_final_join_model_markerNames_AltAllele"),
# col.names=T,row.names=F,quote=F,sep="\t")

# fwrite(variants[,1,drop=F],paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_final_join_model_markerNames"),
# col.names=T,row.names=F,quote=F,sep="\t")

# q("no")

# ##########################################

# MEM=900


# path_gwas="/path/to/ibdgwas/IIBDGC/"
# ph=ibd
# array=(humancoreexome gsa)

# for i in ${array[@]}
# do 
# for chr in {1..22}
# do
# bsub -J"bgen_bed" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 4 \
# -o ${path_gwas}post_imputation/2022/log/${i}_${chr}_bed_to_raw_stdout \
# -e ${path_gwas}post_imputation/2022/log/${i}_${chr}_bed_to_raw_stderr \
# "plink2 \
# --bfile ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_subset_included_in_${ph}_analysis \
# --threads 4 \
# --extract ${path_gwas}post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_final_join_model_markerNames \
# --export-allele ${path_gwas}post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_final_join_model_markerNames_AltAllele \
# --export A --out ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_with_fm_signals_with_multiancestry_signals"
# done
# done




# for chr in {1..22}
# do 
# echo chr${chr} && for i in ${array[@]}
# do 
# head -1 ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_with_fm_signals_with_multiancestry_signals.raw | wc -w
# done
# done



# for chr in {1..22}
# do 
# echo chr${chr} && for i in ${array[@]}
# do 
# ls -la ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/${i}_chr${chr}_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_with_fm_signals_with_multiancestry_signals.raw 
# done
# done



# # chr1
# # 90
# # 91
# # chr2
# # 66
# # 66
# # chr3
# # 34
# # 34
# # chr4
# # 30
# # 32
# # chr5
# # 47
# # 47
# # chr6
# # 40
# # 40
# # chr7
# # 63
# # 63
# # chr8
# # 31
# # 31
# # chr9
# # 35
# # 35
# # chr10
# # 37
# # 40
# # chr11
# # 40
# # 40
# # chr12
# # 29
# # 29
# # chr13
# # 20
# # 20
# # chr14
# # 23
# # 24
# # chr15
# # 23
# # 24
# # chr16
# # 46
# # 47
# # chr17
# # 38
# # 38
# # chr18
# # 16
# # 16
# # chr19
# # 34
# # 34
# # chr20
# # 30
# # 30
# # chr21
# # 17
# # 17
# # chr22
# # 21
# # 21

# MEM=15000
# for chr in {1..22}
# do
# bsub -J"ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -n 16 -q normal \
# -e ${path_gwas}post_imputation/2022/log/def_associated_ph_index_credible_set_with_PCs_${chr}_stderr \
# -o ${path_gwas}post_imputation/2022/log/def_associated_ph_index_credible_set_with_PCs_${chr}_stdout \
# "Rscript ~/git/IIBDGC_GWAS/scripts/other/define_associated_phenotype_index_variants_mc16_with_PCs.R ${chr} > \
# ${path_gwas}post_imputation/2022/log/define_associated_phenotype_index_variants_mc16_with_PCs_${chr}.Rout"
# done

# for chr in {1..22}
# do
# echo ${chr} && tail -50 ${path_gwas}post_imputation/2022/log/def_associated_ph_index_credible_set_with_PCs_${chr}_stdout | grep -E "Successfully|Exited"
# done


# for chr in {1..22}
# do
# ls -la ${path_gwas}post_imputation/2022/log/def_associated_ph_index_credible_set_with_PCs_${chr}_stdout
# done

# ######################


# Batch version of this section (from library(data.table) to q("no")), with the bsub command in its header:
# ~/git/IIBDGC_GWAS/scripts/other/step_42_classify_signal_phenotype.R (2026-11-18; keep in sync)

# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q yesterday R

library(data.table)

rm(list=ls())

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

gwas_dat<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_no_subset_final_2.tsv.gz",sep=""))
gwas_dat<-as.data.frame(gwas_dat)
dim(gwas_dat)
# [1] 619 173


##########################################################################################################################################################
# SIGNAL PHENOTYPE (CD / UC / IBD_unsaturated / IBD_saturated)
#
# Two methods, one per signal:
# (a) Multinomial likelihood model (Liu et al. 2017), fitted on individual-level EUR tier 1 data from the two largest
#     datasets (HumanCoreExome + GSA, adjusted for array and PC1-3) by
#     scripts/other/define_associated_phenotype_index_variants_mc16_with_PCs.R. Four nested models: M1 CD only
#     (UC effect = 0), M2 UC only (CD effect = 0), M3 IBD unsaturated (CD = UC), M4 IBD saturated (both free).
#     IBD_saturated when the three likelihood-ratio tests M1/M2/M3 vs M4 all have P < 0.05; otherwise the best-fitting
#     of M1-M3. Used when the model could be fitted and its own association P (smallest of M1/M2/M3 vs the null model
#     M0, 1 df) is < 1e-3.
# (b) For the other signals, the same four models tested on the EUR tier 2 CD and UC summary statistics (section
#     below), with IBD_saturated at Bonferroni (0.05/619).
# Finally, a likelihood-model CD (UC) call is reassigned to UC (CD) when the summary-statistics test rejects the called
# subtype-only model and favours the other subtype in both the full EUR tier 1 and the EUR tier 2 data (2 signals).
##########################################################################################################################################################

# likelihood-model results, one file per chromosome
ph_files <- paste0(path_gwas,
  "post_imputation/2022/analysis/metaanalysis/chr", 1:22,
  "_tier1_EUR_array_data_fine_mapping_tier_2_unsupervised_conditional_old_index_subphenotype_models_adjusted_by_array_by_pcs_mc16_with_PCs.tsv.gz")
ph <- rbindlist(lapply(ph_files, fread))

ph$MarkerName<-gsub("_[A-Z]*$","",ph$var_id)
dim(ph)
# [1] 686  15

dim(gwas_dat[which(gwas_dat$MarkerName %in% ph$MarkerName),])
# [1] 618 173

gwas_dat$MarkerName[which(!gwas_dat$MarkerName %in% ph$MarkerName)]
# [1] "chr1:66934185:C:T"

gwas_dat<-merge(gwas_dat,ph,by="MarkerName",all.x=T)

# the likelihood-model call (all fitted signals, before the 1e-3 rule)
table(gwas_dat$phenotype,useNA="ifany")
            #  CD   IBD_saturated IBD_unsaturated              UC            <NA>
            # 132             114             277              95               1

# Bonferroni threshold for the summary-statistics tests (the likelihood model keeps its own 0.05)
alpha_class<-0.05/nrow(gwas_dat)

# signals for the summary-statistics test: the model could not be fitted (list_ids_1), or its own association
# P >= 1e-3 (list_ids_2). The association P is the smallest of M1/M2/M3 vs M0, from the stored model output (no re-fit).
list_ids_1<-gwas_dat$MarkerName[which(is.na(gwas_dat$phenotype))]
num_<-function(x) suppressWarnings(as.numeric(x))
if (all(c("pvalue_m1_m0","pvalue_m2_m0","pvalue_m3_m0") %in% names(gwas_dat))) {
  p_m10<-num_(gwas_dat$pvalue_m1_m0); p_m20<-num_(gwas_dat$pvalue_m2_m0); p_m30<-num_(gwas_dat$pvalue_m3_m0)
} else if (all(paste0("deviance_model_",0:3) %in% names(gwas_dat))) {
  d0<-num_(gwas_dat$deviance_model_0)
  p_m10<-pchisq(d0-num_(gwas_dat$deviance_model_1),1,lower.tail=FALSE)
  p_m20<-pchisq(d0-num_(gwas_dat$deviance_model_2),1,lower.tail=FALSE)
  p_m30<-pchisq(d0-num_(gwas_dat$deviance_model_3),1,lower.tail=FALSE)
} else stop("model output has neither pvalue_m1_m0..m3_m0 nor deviance_model_0..3: cannot apply the 1e-3 rule")
p_thr_multinomial<-1E-3
# smallest of the three, ignoring missing ones; no P at all (not fitted) -> Inf -> summary-statistics test
p_min_model<-suppressWarnings(pmin(p_m10,p_m20,p_m30,na.rm=TRUE)); p_min_model[is.na(p_min_model)]<-Inf
gwas_dat$pvalue_model_association_min<-p_min_model
list_ids_2<-gwas_dat$MarkerName[which(p_min_model>=p_thr_multinomial)]
length(list_ids_2)
# [1] 185

# for reference: the same threshold on the EUR tier 1 meta-analysis P (smallest of IBD, CD, UC), which includes more
# samples than the model
p_min_t1<-suppressWarnings(pmin(num_(gwas_dat$'P-value_ibd_eur_tier_1'),num_(gwas_dat$'P-value_cd_eur_tier_1'),num_(gwas_dat$'P-value_uc_eur_tier_1'),na.rm=TRUE))
table(model_lt_1e3=p_min_model<p_thr_multinomial,tier1_meta_lt_1e3=p_min_t1<p_thr_multinomial,useNA="ifany")
#             tier1_meta_lt_1e3
# model_lt_1e3 FALSE TRUE
#        FALSE    50  135
#        TRUE     10  424
summary(-log10(p_min_model[is.finite(p_min_model)]))
#    Min.  1st Qu.   Median     Mean  3rd Qu.     Max.
#  0.1489   2.6147   4.4478   7.8545   7.8150 266.6309

list_ids<-unique(c(list_ids_1,list_ids_2))

# provisional call for these signals (smallest tier 2 P), replaced below by the summary-statistics test wherever the
# tier 2 CD and UC estimates exist
p_cols_eur   <- c("P-value_uc_eur_tier_2",        "P-value_cd_eur_tier_2",        "P-value_ibd_eur_tier_2")
p_cols_multi <- c("P-value_uc_eur_tier_2_eas_sas", "P-value_cd_eur_tier_2_eas_sas", "P-value_ibd_eur_tier_2_eas_sas")
ph_labels    <- c("UC", "CD", "IBD_unsaturated")

assign_phenotype_fallback <- function(row) {
  p_vals <- suppressWarnings(as.numeric(row[p_cols_eur]))
  if (all(is.na(p_vals))) {
    p_vals <- suppressWarnings(as.numeric(row[p_cols_multi]))
  }
  if (all(is.na(p_vals))) return(NA_character_)
  ph_labels[which.min(p_vals)]
}

idx <- gwas_dat$MarkerName %in% list_ids
gwas_dat$phenotype[idx] <- apply(gwas_dat[idx, ], 1, assign_phenotype_fallback)

table(gwas_dat$phenotype,useNA="ifany")
            #  CD   IBD_saturated IBD_unsaturated              UC
            # 123             114             276             106

dim(gwas_dat)
# [1] 619 188


##########################################################################################################################################################
# SUMMARY-STATISTICS TEST (EUR TIER 2) FOR THE SIGNALS THE LIKELIHOOD MODEL IS NOT USED FOR (list_ids)
#
# The same four models as the likelihood model, tested on the EUR tier 2 CD and UC meta-analyses. With (b_cd, b_uc)
# bivariate normal and M4 the free model, each nested model vs M4 is a 1-df chi2:
#   M1 (UC = 0):  (b_uc/se_uc)^2
#   M2 (CD = 0):  (b_cd/se_cd)^2
#   M3 (CD = UC): (b_cd - b_uc)^2 / (se_cd^2 + se_uc^2 - 2*rho*se_cd*se_uc)
# rho is the correlation between the CD and UC estimates induced by the controls the two scans share, taken from the
# LDSC CD-UC cross-trait intercept (step_48) scaled by the two single-trait intercepts.
# IBD_saturated when M1, M2 and M3 are all rejected at alpha_class (Bonferroni over the signals: with the power of
# tier 2, the nominal 0.05 of the likelihood model would call many signals with small CD-UC differences saturated);
# otherwise the best-fitting of M1-M3 (smallest chi2).
# phenotype_previous keeps the call before this step (likelihood model, or the provisional smallest-P call for
# list_ids); phenotype_method records which method gave the final call.

gwas_dat$phenotype_previous<-gwas_dat$phenotype

# rho from the LDSC rg log: the three "Intercept:" lines are h2 of trait 1, h2 of trait 2, and the genetic covariance
ldsc_log<-paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/genetic_correlation/cd_uc_gc.log")
ldsc_int<-as.numeric(sub("^Intercept: *([-0-9.eE]+).*$","\\1",grep("^Intercept:",readLines(ldsc_log),value=TRUE)))
ldsc_int
# [1] 1.0227 1.0352 0.2414
rho_cd_uc<-ldsc_int[3]/sqrt(ldsc_int[1]*ldsc_int[2])
rho_cd_uc
# [1] 0.2346124

stopifnot(alpha_class==0.05/nrow(gwas_dat))   # defined above

b_cd<-suppressWarnings(as.numeric(gwas_dat$BETA_cd_eur_tier_2)); se_cd<-suppressWarnings(as.numeric(gwas_dat$SE_cd_eur_tier_2))
b_uc<-suppressWarnings(as.numeric(gwas_dat$BETA_uc_eur_tier_2)); se_uc<-suppressWarnings(as.numeric(gwas_dat$SE_uc_eur_tier_2))

gwas_dat$chisq_cd_only<-(b_uc/se_uc)^2                                             # M1 vs M4
gwas_dat$chisq_uc_only<-(b_cd/se_cd)^2                                             # M2 vs M4
gwas_dat$chisq_cd_eq_uc<-(b_cd-b_uc)^2/(se_cd^2+se_uc^2-2*rho_cd_uc*se_cd*se_uc)    # M3 vs M4
gwas_dat$pvalue_cd_only<-pchisq(gwas_dat$chisq_cd_only,1,lower.tail=FALSE)
gwas_dat$pvalue_uc_only<-pchisq(gwas_dat$chisq_uc_only,1,lower.tail=FALSE)
gwas_dat$pvalue_cd_eq_uc<-pchisq(gwas_dat$chisq_cd_eq_uc,1,lower.tail=FALSE)

chi<-as.matrix(gwas_dat[,c("chisq_cd_only","chisq_uc_only","chisq_cd_eq_uc")])
ok<-rowSums(is.na(chi))==0
saturated<-ok & gwas_dat$pvalue_cd_only<alpha_class & gwas_dat$pvalue_uc_only<alpha_class & gwas_dat$pvalue_cd_eq_uc<alpha_class

gwas_dat$phenotype_sumstats<-NA_character_
gwas_dat$phenotype_sumstats[ok]<-c("CD","UC","IBD_unsaturated")[apply(chi[ok,,drop=FALSE],1,which.min)]
gwas_dat$phenotype_sumstats[saturated]<-"IBD_saturated"

# replace only the calls of list_ids (idx); a list_ids signal without tier 2 CD and UC estimates would keep its
# smallest-P call (none in this run)
use_sumstats<-idx & !is.na(gwas_dat$phenotype_sumstats)
gwas_dat$phenotype[use_sumstats]<-gwas_dat$phenotype_sumstats[use_sumstats]
gwas_dat$phenotype_method<-ifelse(!idx,"multinomial",ifelse(use_sumstats,"tier2_sumstats","fallback_min_p"))


##########################################################################################################################################################
# CD <-> UC REASSIGNMENT OF LIKELIHOOD-MODEL CALLS CONTRADICTED BY BOTH META-ANALYSES
#
# A signal the likelihood model assigns to one subtype (CD or UC) is reassigned to the other subtype when the
# summary-statistics test, in BOTH the full EUR tier 1 and the EUR tier 2 data, rejects the called subtype-only model
# at alpha_class and favours the other subtype. Tier 1 contains the samples of the likelihood model, so a contradiction
# in both is not explained by the larger tier 2 sample. Input data of the 2 reassigned signals were checked (one variant
# per position, typed on both arrays, < 1% missing, similar allele frequency on the two arrays).
local({
  num<-function(x) suppressWarnings(as.numeric(x))
  b1c<-num(gwas_dat$BETA_cd_eur_tier_1); s1c<-num(gwas_dat$SE_cd_eur_tier_1)
  b1u<-num(gwas_dat$BETA_uc_eur_tier_1); s1u<-num(gwas_dat$SE_uc_eur_tier_1)
  t1<-cbind((b1u/s1u)^2,(b1c/s1c)^2,(b1c-b1u)^2/(s1c^2+s1u^2-2*rho_cd_uc*s1c*s1u))
  ok1<-rowSums(is.na(t1))==0
  p1<-pchisq(t1,1,lower.tail=FALSE)
  c1<-rep(NA_character_,nrow(gwas_dat)); c1[ok1]<-c("CD","UC","IBD_unsaturated")[max.col(-t1[ok1,,drop=FALSE],ties.method="first")]
  c1[ok1 & p1[,1]<alpha_class & p1[,2]<alpha_class & p1[,3]<alpha_class]<-"IBD_saturated"
  gwas_dat$phenotype_tier1_sumstats<<-c1
  m<-gwas_dat$phenotype_method=="multinomial"; ph<-gwas_dat$phenotype; s2<-gwas_dat$phenotype_sumstats
  cd_to_uc<-m & ph=="CD" & c1=="UC" & s2=="UC" & p1[,1]<alpha_class & gwas_dat$pvalue_cd_only<alpha_class
  uc_to_cd<-m & ph=="UC" & c1=="CD" & s2=="CD" & p1[,2]<alpha_class & gwas_dat$pvalue_uc_only<alpha_class
  cd_to_uc[is.na(cd_to_uc)]<-FALSE; uc_to_cd[is.na(uc_to_cd)]<-FALSE
  cat("\nReassigned CD -> UC:",sum(cd_to_uc),"; UC -> CD:",sum(uc_to_cd),"\n")
  print(gwas_dat[cd_to_uc|uc_to_cd,c("MarkerName","phenotype","phenotype_sumstats","pvalue_cd_only","pvalue_uc_only")])
  gwas_dat$phenotype[cd_to_uc]<<-"UC"; gwas_dat$phenotype[uc_to_cd]<<-"CD"
  gwas_dat$phenotype_method[cd_to_uc|uc_to_cd]<<-"multinomial_reassigned_meta"
})
# Reassigned CD -> UC: 2 ; UC -> CD: 0
#             MarkerName phenotype phenotype_sumstats pvalue_cd_only pvalue_uc_only
#     chr2:100146324:T:G        CD                 UC   9.029828e-08      0.2740646
#     chr6:116447754:A:G        CD                 UC   3.055815e-09      0.5656511
# (full EUR tier 1: CD-only model rejected at P = 5.4e-05 and 2.9e-05, UC-only model favoured)

table(gwas_dat$phenotype_method,useNA="ifany")
#                 multinomial multinomial_reassigned_meta              tier2_sumstats
#                         432                           2                         185

# calls of the summary-statistics test vs the provisional smallest-P calls, for list_ids
table(previous=gwas_dat$phenotype_previous[idx],new=gwas_dat$phenotype[idx],useNA="ifany")
#                  new
# previous           CD IBD_unsaturated  UC
#   CD               29               6   0
#   IBD_unsaturated   0             103   0
#   UC                0              11  36

table(gwas_dat$phenotype,useNA="ifany")
#              CD   IBD_saturated IBD_unsaturated              UC
#             115             114             293              97


##########################################################################################################################################################
# CONCORDANCE OF THE TWO METHODS WHERE BOTH CAN BE APPLIED (the 434 signals of the likelihood model; printed only)
# (1) likelihood-ratio statistic of each nested model vs M4 against the matching summary-statistics chi2, in tier 2
#     and in tier 1 (Spearman, so the difference in sample size does not matter);
# (2) agreement of the calls: all four classes, subtype-specific (CD / UC) vs shared (IBD), and CD <-> UC swaps;
# (3) the summary-statistics test on tier 1 at 0.05, i.e. the decision rule of the likelihood model.

table(multinomial=gwas_dat$phenotype_previous[!idx],sumstats=gwas_dat$phenotype_sumstats[!idx],useNA="ifany")
#                  sumstats
# multinomial        CD IBD_saturated IBD_unsaturated  UC
#   CD               70             4              12   2
#   IBD_saturated    20            31              44  19
#   IBD_unsaturated  12             5             152   4
#   UC                0             2              15  42

local({
  both<-which(!idx & !is.na(gwas_dat$phenotype_sumstats))
  num<-function(x) suppressWarnings(as.numeric(x))
  # LRT statistics recovered from the stored P-values (p = 0 gives Inf, still ranked highest by Spearman)
  lrt<-cbind(cd_only=qchisq(num(gwas_dat$pvalue_m1_m4),1,lower.tail=FALSE),
             uc_only=qchisq(num(gwas_dat$pvalue_m2_m4),1,lower.tail=FALSE),
             cd_eq_uc=qchisq(num(gwas_dat$pvalue_m3_m4),1,lower.tail=FALSE))[both,]
  b1c<-num(gwas_dat$BETA_cd_eur_tier_1); s1c<-num(gwas_dat$SE_cd_eur_tier_1)
  b1u<-num(gwas_dat$BETA_uc_eur_tier_1); s1u<-num(gwas_dat$SE_uc_eur_tier_1)
  t1<-cbind((b1u/s1u)^2,(b1c/s1c)^2,(b1c-b1u)^2/(s1c^2+s1u^2-2*rho_cd_uc*s1c*s1u))[both,]
  t2<-as.matrix(gwas_dat[both,c("chisq_cd_only","chisq_uc_only","chisq_cd_eq_uc")])
  sp<-function(a,b) setNames(sapply(1:3,function(k) cor(a[,k],b[,k],method="spearman",use="complete.obs")),c("CD_only(UC=0)","UC_only(CD=0)","CD=UC"))
  cat("\nSignals with both methods:",length(both),"\n")
  print(round(rbind(likelihood_vs_tier2=sp(lrt,t2),likelihood_vs_tier1=sp(lrt,t1)),3))
  mm<-gwas_dat$phenotype_previous[both]; ss<-gwas_dat$phenotype_sumstats[both]
  grp<-function(x) ifelse(x %in% c("CD","UC"),"specific","shared")
  cat(sprintf("Agreement, 4 classes: %.1f%%; specific vs shared: %.1f%%; CD<->UC swaps: %d\n",
      100*mean(mm==ss),100*mean(grp(mm)==grp(ss)),sum((mm=="CD"&ss=="UC")|(mm=="UC"&ss=="CD"))))
  p1<-pchisq(t1,1,lower.tail=FALSE); c1<-c("CD","UC","IBD_unsaturated")[max.col(-t1,ties.method="first")]
  c1[p1[,1]<0.05&p1[,2]<0.05&p1[,3]<0.05]<-"IBD_saturated"
  cat(sprintf("Tier 1 summary statistics (0.05) vs likelihood model: %.1f%%\n",100*mean(mm==c1,na.rm=TRUE)))
  print(table(likelihood=mm,tier1_sumstats_005=c1,useNA="ifany"))
})
# Signals with both methods: 434
#                     CD_only(UC=0) UC_only(CD=0) CD=UC
# likelihood_vs_tier2         0.805         0.843 0.818
# likelihood_vs_tier1         0.868         0.880 0.874
# Agreement, 4 classes: 68.0%; specific vs shared: 79.7%; CD<->UC swaps: 2
# Tier 1 summary statistics (0.05) vs likelihood model: 71.4%
#                  tier1_sumstats_005
# likelihood         CD IBD_saturated IBD_unsaturated  UC
#   CD               60            19               8   1
#   IBD_saturated    14            66              19  15
#   IBD_unsaturated   4            23             144   2
#   UC                0            10               9  40

# example signal classified by the summary-statistics test
gwas_dat[which(gwas_dat$MarkerName=="chr11:117998788:C:T"),
         c("MarkerName","phenotype_method","phenotype_previous","phenotype","chisq_cd_only","chisq_uc_only","chisq_cd_eq_uc")]
#              MarkerName phenotype_method phenotype_previous       phenotype chisq_cd_only chisq_uc_only chisq_cd_eq_uc
#     chr11:117998788:C:T   tier2_sumstats    IBD_unsaturated IBD_unsaturated      25.68485      27.62292     0.09064113

dim(gwas_dat)
# [1] 619 198

table(gwas_dat$phenotype)
#              CD   IBD_saturated IBD_unsaturated              UC
#             115             114             293              97

fwrite(gwas_dat,paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_pheno.tsv.gz",sep=""),
col.names=T,row.names=F,quote=F,sep="\t")

q("no")
