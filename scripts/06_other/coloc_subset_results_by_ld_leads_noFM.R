# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# # singularity exec iibdgc_postprocess_10_singularity.sif
#
# 2026-11-30 RULE A (user; tracker section H8): a coloc whose QTL lead variant is NOT in the EUR LD genotype data
# (2,682 of 24,676 colocs with PP.H4 >= 0.8, 1,135 QTL leads) used to get R2 = NA and was dropped. It now uses a PROXY
# QTL lead for the LD steps only: the most significant QTL variant of the same condition x gene that IS in the genotype
# data (+-1 Mb; other/coloc_qtl_lead_proxy_for_ld.R part 1), with its LD from part 2 of that script. The same r2 >= 0.6
# rules (routes 1 and 2 below) are applied to MarkerName_eqtl_lead_for_ld (= proxy when used, else the QTL lead).
# MarkerName_eqtl_lead / qtl_lead stay the TRUE QTL lead (used downstream for betas / direction); new columns
# MarkerName_eqtl_lead_for_ld and qtl_lead_proxy_used. The R2_..._MarkerName_eqtl_lead column names are kept for the
# downstream scripts, but now hold the r2 of MarkerName_eqtl_lead_for_ld.
# Checked before: other/checks/check_coloc_qtl_lead_missing_ld.R (job 932403), check_coloc_lost_qtl_lead_proxy_via_tags.R
# (job 932872: 46 of the 112 lost gene-signal links recovered). Expected-output comments: see the 2026-12-01 note.
# rule A until re-run. Old version: scripts/deprecated/deprecated_coloc_subset_results_by_ld_leads_noFM_before_rule_A_proxy_2026_11_30.R
#
# 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
# (plots/tmp_logs_scorefix/rerun_coloc_rule_A_link.Rout, job 943682, 2026-11-30 18:34); values before rule A in
# brackets. Pre-edit copy: scripts/deprecated/deprecated_coloc_subset_results_by_ld_leads_noFM_before_H7_comments_2026_12_01.R
# 2026-12-01 ALLELE ORDER FIX (see the header of other/coloc_qtl_lead_proxy_for_ld.R): the proxy table now has
# proxy_type. "lead_allele_order" = the QTL lead IS genotyped, with its alleles in the other order: MarkerName_eqtl_lead_for_ld
# = the lead under its .bim ID (its own r2), qtl_lead_proxy_used FALSE, new column qtl_lead_allele_order TRUE.
# "proxy" = truly absent, proxy as before. Fixes the false IL1R1 SPARC uc link (proxy r2 >= 0.6, lead r2 0.011).
# Old copy: scripts/deprecated/deprecated_coloc_subset_results_by_ld_leads_noFM_before_allele_order_fix_2026_12_01.R
# Expected outputs: from the run BEFORE this fix (to update after the re-run).
# MEM=6000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q cpu-interactive R

library(data.table)
library(rtracklayer)
library(stringr)

rm(list=ls())

pheno<-c("ibd","cd","uc")

print(pheno)

path_gwas  <- "/path/to/ibdgwas/IIBDGC/"
path_eqtl  <- "/path/to/project"
R2_THRESHOLD <- 0.6

# Get gene names
gtf<-rtracklayer::import(paste(path_gwas,'post_imputation/2022/analysis/metaanalysis/annotation/gencode.v39.annotation.gtf.gz',sep=""))
gene<-as.data.frame(gtf)
gene<-gene[,c("gene_id","gene_name")]
gene$gene<-gsub("\\.[0-9]*","",gene$gene_id)
gene<-gene[!duplicated(gene$gene),]
rm(gtf)

# map to rename conditions:
map<-fread(paste0(path_eqtl,"map_files.txt.gz"),head=T)
map<-as.data.frame(map)

# GET LD DATA

ld_file <- paste0(path_gwas, "post_imputation/2022/analysis/conditional_analysis/eur/chr%d_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld.ld")
ld <- rbindlist(lapply(1:22, function(chr) fread(sprintf(ld_file, chr))))
ld <- as.data.frame(ld)
dim(ld)
# [1] 1330481       7

# 2026-11-30 RULE A: add the LD of the proxy QTL leads (other/coloc_qtl_lead_proxy_for_ld.R part 2: proxies x the
# step 52 LD set, all pairs); identical pairs present in both files are kept once
ld_proxy <- rbindlist(lapply(1:22, function(chr) fread(sprintf(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_qtl_lead_proxy_for_ld_chr%d.ld"), chr))))
dim(ld_proxy)
# [1] 1626845       7
ld <- as.data.frame(unique(rbind(as.data.table(ld), ld_proxy)))
rm(ld_proxy)
dim(ld)
# [1] 1626845       7

# merge coloc data by ld
ld$ID1 <- paste0(ld$SNP_A, "_", ld$SNP_B)
ld$ID2 <- paste0(ld$SNP_B, "_", ld$SNP_A)

for (i in 1:length(pheno)) {

    print(pheno[i])


    tmp1<-fread(paste("/path/to/project",toupper(pheno[i]),".gz",sep=""),head=F)
    tmp2<-fread(paste("/path/to/project",toupper(pheno[i]),".gz",sep=""),head=F)
    # do not include edQTL data
    # tmp3<-fread(paste("/path/to/project",toupper(pheno[i]),".gz",sep=""),head=F)
    tmp4<-fread(paste("/path/to/project",toupper(pheno[i]),".gz",sep=""),head=F)
    tmp5<-fread(paste("/path/to/project",(pheno[i]),".gz",sep=""),head=F,skip=1)
    tmp6<-fread(paste("/path/to/project",toupper(pheno[i]),".gz",sep=""),head=F)
    tmp7<-fread(paste("/path/to/project",toupper(pheno[i]),".gz",sep=""),head=F)

    tmp7$V3<-paste0("chr",tmp7$V3)
    tmp7$V13<-paste0("chr",tmp7$V13)
    tmp7$V14<-paste0("chr",tmp7$V14)

    tmp<-rbind(tmp1,tmp2,tmp4,tmp5,tmp6,tmp7)
    rm(tmp1,tmp2,tmp4,tmp5,tmp6,tmp7)

    tmp<-as.data.frame(tmp)

    colnames(tmp)<-c("condition_name","phenotype_id","snp_id",".row","nsnps","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf","qtl_pval","gwas_pval","qtl_lead","gwas_lead","chr","gwas_lead_pos","qtl_lead_pos","gwas_trait")
    tmp$condition_name<-gsub("-","_",tmp$condition_name)
    tmp<-merge(tmp,map,by.x="condition_name",by.y="id_map")
    
    print(nrow(tmp))
    tmp$PP.H4.abf<-as.numeric(tmp$PP.H4.abf)
    tmp<-tmp[which(tmp$PP.H4.abf>=0.8),]
    print(nrow(tmp))
    
    tmp$gene<-gsub("\\.[0-9]{1,2}$","",tmp$phenotype_id)
    tmp<-merge(tmp,gene,by="gene",all.x=T,sort=F)

    # create a merge ID by combining gene and variant
    tmp$X<-paste(tmp$condition_name,tmp$phenotype_id,tmp$qtl_lead,sep="_")

    tmp$pheno_coloc<-pheno[i]
    
    if (i==1) {
        coloc<-tmp
    } else{
        coloc<-rbind(coloc,tmp)
    }
    rm(tmp)
}

table(coloc$pheno_coloc)
#   cd  ibd   uc 
# 8206 9138 7332

coloc<-as.data.frame(coloc)

table(coloc$study_label)
#           Alasoo_2018   Allegbe_Harris_2025             BLUEPRINT 
#                   195                 12173                   545 
# Bossini-Castillo_2019                   CAP                 CEDAR 
#                   140                   113                   364 
#            Cytoimmgen          Eldjarn_2023          Fairfax_2012 
#                   996                    40                    51 
#          Fairfax_2014               GENCORD              GEUVADIS 
#                   341                   237                   133 
#        Gilchrist_2021                  GTEx               Hu_2021 
#                    50                  1866                    48 
#           Kasela_2017     Kim-Hellmuth_2017            Lepik_2017 
#                    75                   162                   325 
#        Naranbhai_2015           Nathan_2022          Nedelec_2016 
#                    29                   553                   214 
#                OneK1K         Panousis_2025            Perez_2022 
#                   745                  3102                   133 
#            Quach_2016         Randolph_2021        Schmiedel_2018 
#                   613                    99                   894 
#                 sparc              Sun_2018               TwinsUK 
#                    18                    23                   399 

coloc[which(coloc$cohort=="pQTL_sparc"),]

table(coloc$cohort)
# eQTL_catalogue        hu_2021       IBDverse       macromap    pQTL_decode 
#           9295             48          12173           3102             40 
#     pQTL_sparc 
#             18 

coloc$MarkerName_gwas_local_lead<-gsub("_",":",coloc$gwas_lead)
coloc$MarkerName_eqtl_lead<-gsub("_",":",coloc$qtl_lead)

# 2026-11-30 RULE A: variant used for LD = proxy when the QTL lead is not in the LD genotype data, else the QTL lead
norm_chr <- function(x) paste0("chr", sub("^chr", "", x))
proxy <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_qtl_lead_proxy_for_ld.tsv"))
cat("QTL leads not in the LD data:", nrow(proxy), "| with a proxy:", sum(!is.na(proxy$MarkerName_eqtl_lead_proxy) & proxy$MarkerName_eqtl_lead_proxy != ""), "\n")
proxy <- proxy[!is.na(MarkerName_eqtl_lead_proxy) & MarkerName_eqtl_lead_proxy != ""]
k <- match(paste(coloc$condition_name, coloc$phenotype_id, norm_chr(coloc$MarkerName_eqtl_lead)),
           paste(proxy$condition_name, proxy$phenotype_id, proxy$MarkerName_eqtl_lead))
coloc$MarkerName_eqtl_lead_for_ld <- coloc$MarkerName_eqtl_lead
coloc$MarkerName_eqtl_lead_for_ld[!is.na(k)] <- proxy$MarkerName_eqtl_lead_proxy[k[!is.na(k)]]
if (!"proxy_type" %in% names(proxy)) proxy[, proxy_type := "proxy"]   # 2026-12-01: proxy table written before the allele order fix
coloc$qtl_lead_proxy_used <- !is.na(k) & proxy$proxy_type[k] %in% "proxy"                      # 2026-12-01: only true proxies
coloc$qtl_lead_allele_order <- !is.na(k) & proxy$proxy_type[k] %in% "lead_allele_order"        # 2026-12-01: lead itself, .bim ID
table(coloc$qtl_lead_proxy_used, coloc$pheno_coloc)
table(coloc$qtl_lead_allele_order, coloc$pheno_coloc)
# QTL leads not in the LD data: 1744 | with a proxy: 1744
#           cd  ibd   uc
#   FALSE 7305 8075 6614
#   TRUE   901 1063  718
rm(proxy, k)

coloc$qtl_pval<-as.numeric(coloc$qtl_pval)
coloc$gwas_pval<-as.numeric(coloc$gwas_pval)


coloc$gwas_eqtl_lead_pairs<-paste0(coloc$MarkerName_gwas_local_lead,"_",coloc$MarkerName_eqtl_lead_for_ld)   # 2026-11-30 rule A: _for_ld

ld_tmp<-ld[which( (ld$ID1 %in% coloc$gwas_eqtl_lead_pairs) | (ld$ID2 %in% coloc$gwas_eqtl_lead_pairs)),]
dim(ld_tmp)
# [1] 8610    9   (7583 9)

# ld[which(ld$SNP_A %in% c("chr5:159387525:A:C","chr5:159356215:G:T") & ld$SNP_B %in% c("chr5:159387525:A:C","chr5:159356215:G:T")),]


# merge list of colocs with ld data:

tmp1<-merge(coloc,ld_tmp[,c("ID1","R2")],by.x="gwas_eqtl_lead_pairs",by.y="ID1")
tmp2<-merge(coloc,ld_tmp[,c("ID2","R2")],by.x="gwas_eqtl_lead_pairs",by.y="ID2")

tmp3<-coloc[which(!coloc$gwas_eqtl_lead_pairs %in% ld_tmp$ID1 & !coloc$gwas_eqtl_lead_pairs %in% ld_tmp$ID2),]
tmp3$R2<-NA

coloc_results<-rbind(tmp1,tmp2,tmp3)
print(nrow(coloc_results)==nrow(coloc))
rm(tmp1,tmp2,tmp3)
nrow(coloc_results)
# [1] 24676

# fill in the cases where MarkerName_gwas_local_lead==MarkerName_eqtl_lead
coloc_results$R2[which(coloc_results$MarkerName_gwas_local_lead==coloc_results$MarkerName_eqtl_lead_for_ld)]<-1   # 2026-11-30 rule A: _for_ld
colnames(coloc_results)[colnames(coloc_results)=="R2"]<-"R2_MarkerName_gwas_local_lead_MarkerName_eqtl_lead"

rm(ld_tmp)

######################################################################################
## merge any GWAS lead variant, as defined by consensus leads, with eQTL variants

# LOAD THE INDEPENDENT SIGNALS - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_38_2_define_independent_signals_using_as_ref_cojo_agnostic_results.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 210   (631 182)


markernames<-c(all$MarkerName,coloc$MarkerName_eqtl_lead_for_ld)   # 2026-11-30 rule A: _for_ld
markernames<-markernames[!duplicated(markernames)]
length(markernames)
# [1] 6976   (7387)

ld<-as.data.frame(ld)
ld_tmp<-ld[which( (ld$SNP_A %in% markernames) | (ld$SNP_B %in% markernames)),]
dim(ld_tmp)
# [1] 1617143       9   (1324328)

ld_tmp1<-ld_tmp[which(ld_tmp$SNP_A %in% coloc$MarkerName_eqtl_lead_for_ld & ld_tmp$SNP_B %in% all$MarkerName),]   # 2026-11-30 rule A: _for_ld
ld_tmp1<-ld_tmp1[,c("SNP_A","SNP_B","R2")]
dim(ld_tmp1)
# [1] 115746       3   (104093)

ld_tmp2<-ld_tmp[which(ld_tmp$SNP_B %in% coloc$MarkerName_eqtl_lead_for_ld & ld_tmp$SNP_A %in% all$MarkerName),]   # 2026-11-30 rule A: _for_ld
ld_tmp2<-ld_tmp2[,c("SNP_B","SNP_A","R2")]
dim(ld_tmp2)
# [1] 110644       3   (100010)

rm(ld_tmp)

colnames(ld_tmp1)<-c("MarkerName_eqtl_lead_for_ld","IIBDGC_GWAS_index_variant","R2")
colnames(ld_tmp2)<-c("MarkerName_eqtl_lead_for_ld","IIBDGC_GWAS_index_variant","R2")

ld_tmp<-rbind(ld_tmp1,ld_tmp2)
rm(ld_tmp1,ld_tmp2)

ld_tmp<-ld_tmp[order(ld_tmp$R2,decreasing=T),]
ld_tmp_1<-ld_tmp[!duplicated(ld_tmp$MarkerName_eqtl_lead_for_ld),]

dim(ld_tmp_1)
# [1] 6489    3   (5743)

dim(coloc_results)
# [1] 24676   36   (24676 34)


coloc_results<-merge(coloc_results,ld_tmp_1,by="MarkerName_eqtl_lead_for_ld",all.x=T)   # 2026-11-30 rule A: _for_ld
rm(ld_tmp_1)

coloc_results<-as.data.frame(coloc_results)
dim(coloc_results[which(coloc_results$MarkerName_eqtl_lead_for_ld %in% all$MarkerName),])
# [1] 1355   38   (1253 36)

# fill in those where lead eQTL is the same as the consensus index variant (2026-11-30 rule A: lead or its proxy):
coloc_results$IIBDGC_GWAS_index_variant[which(coloc_results$MarkerName_eqtl_lead_for_ld %in% all$MarkerName)]<-coloc_results$MarkerName_eqtl_lead_for_ld[which(coloc_results$MarkerName_eqtl_lead_for_ld %in% all$MarkerName)]
coloc_results$R2[which(coloc_results$MarkerName_eqtl_lead_for_ld %in% all$MarkerName)]<-1

table(coloc_results$IIBDGC_GWAS_index_variant[which(coloc_results$MarkerName_eqtl_lead_for_ld %in% all$MarkerName)]==coloc_results$MarkerName_eqtl_lead_for_ld[which(coloc_results$MarkerName_eqtl_lead_for_ld %in% all$MarkerName)])
# TRUE 
# 1355   (1253)

colnames(coloc_results)[colnames(coloc_results)=="R2"]<-"R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead"

dim(coloc_results[which(!is.na(coloc_results$IIBDGC_GWAS_index_variant)),])
# [1] 24676    38   (21994 36; with rule A every QTL lead / proxy is in the LD data, so all get an index variant)

dim(coloc_results[which(!coloc_results$IIBDGC_GWAS_index_variant %in% all$MarkerName),])
# [1]  0 38   (2682 36)
table(coloc_results$IIBDGC_GWAS_index_variant[which(!coloc_results$IIBDGC_GWAS_index_variant %in% all$MarkerName)],useNA="ifany")
# < table of extent 0 >   (before rule A: <NA> 2682)

######################################################################################
## merge any GWAS lead variant, as defined by consensus leads, with local GWAS lead variants

markernames<-c(all$MarkerName,all$MarkerName_gwas_local_lead)
markernames<-markernames[!duplicated(markernames)]

ld<-as.data.frame(ld)
ld_tmp<-ld[which( (ld$SNP_A %in% markernames) | (ld$SNP_B %in% markernames)),]
dim(ld_tmp)
# [1] 253638      9   (233238)

ld_tmp1<-ld_tmp[which(ld_tmp$SNP_A %in% coloc$MarkerName_gwas_local_lead),]
ld_tmp1<-ld_tmp1[,c("SNP_A","SNP_B","R2")]
dim(ld_tmp1)
# [1] 69422       3   (64432)
ld_tmp2<-ld_tmp[which(ld_tmp$SNP_B %in% coloc$MarkerName_gwas_local_lead),]
ld_tmp2<-ld_tmp2[,c("SNP_B","SNP_A","R2")]
dim(ld_tmp2)
# [1] 70930       3   (66558)

rm(ld_tmp)

colnames(ld_tmp1)<-c("MarkerName_gwas_local_lead","IIBDGC_GWAS_index_variant","R2")
colnames(ld_tmp2)<-c("MarkerName_gwas_local_lead","IIBDGC_GWAS_index_variant","R2")

ld_tmp<-rbind(ld_tmp1,ld_tmp2)
rm(ld_tmp1,ld_tmp2)

ld_tmp<-ld_tmp[order(ld_tmp$R2,decreasing=T),]
ld_tmp_1<-ld_tmp[!duplicated(ld_tmp$MarkerName_gwas_local_lead),]

dim(ld_tmp_1)
# [1] 1133   3

dim(coloc_results)
# [1] 24676   38

coloc_results<-merge(coloc_results,ld_tmp_1,by="MarkerName_gwas_local_lead",all.x=T)

coloc_results<-as.data.frame(coloc_results)
dim(coloc_results[which(coloc_results$MarkerName_gwas_local_lead %in% all$MarkerName),])
# [1] 7158   40   (7177 38)

coloc_results$IIBDGC_GWAS_index_variant.y[which(coloc_results$MarkerName_gwas_local_lead %in% all$MarkerName)]<-coloc_results$MarkerName_gwas_local_lead[which(coloc_results$MarkerName_gwas_local_lead %in% all$MarkerName)]
coloc_results$R2[which(coloc_results$MarkerName_gwas_local_lead %in% all$MarkerName)]<-1

table(coloc_results$IIBDGC_GWAS_index_variant.y[which(coloc_results$MarkerName_gwas_local_lead %in% all$MarkerName)]==coloc_results$MarkerName_gwas_local_lead[which(coloc_results$MarkerName_gwas_local_lead %in% all$MarkerName)])
# TRUE 
# 7158   (7177)

colnames(coloc_results)[colnames(coloc_results)=="R2"]<-"R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead"

table(coloc_results$IIBDGC_GWAS_index_variant.y[which(!coloc_results$IIBDGC_GWAS_index_variant %in% all$MarkerName)],useNA="ifany")
# < table of extent 0 >

# harmonise the IIBDG_GWAS_index variant
dim(coloc_results[which(!is.na(coloc_results$IIBDGC_GWAS_index_variant.x) & !is.na(coloc_results$IIBDGC_GWAS_index_variant.y)),])
# [1] 24656    40   (21993 38)


dim(all[which(all$MarkerName %in% coloc_results$IIBDGC_GWAS_index_variant.x | all$MarkerName %in% coloc_results$IIBDGC_GWAS_index_variant.y),])
# [1] 537 210   (534 192)
dim(all)
# [1] 619 210   (631 192)

dim(all[which(!all$MarkerName %in% coloc_results$IIBDGC_GWAS_index_variant.x & !all$MarkerName %in% coloc_results$IIBDGC_GWAS_index_variant.y),])
# [1]  82 210   (97 192)

table(all$class_signal_final[which(!all$MarkerName %in% coloc_results$IIBDGC_GWAS_index_variant.x & !all$MarkerName %in% coloc_results$IIBDGC_GWAS_index_variant.y)])
# new_cojo_supervised_gw_significant_multiancestry_new_signal 
#                                                           2   (3)
#                          new_cojo_unsupervised_known_signal 
#                                                          19   (22)
#                            new_cojo_unsupervised_new_signal 
#                                                          61   (72)



########################

dim(coloc_results)
# [1] 24676   40   (24676 38)

table(coloc_results$cohort)
# eQTL_catalogue        hu_2021       IBDverse       macromap    pQTL_decode 
#           9295             48          12173           3102             40 
#     pQTL_sparc 
#             18 


# retain only colocs from signals with leads (IIBDGC and eQTL) in LD:

# EXAMPLES FOR CD
dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=R2_THRESHOLD),])
dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.5),])
dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.4),])
dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.3),])

# > dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.6),])
# [1] 11489    40   (10340 38)
# > dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.5),])
# [1] 12837    40   (11507 38)
# > dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.4),])
# [1] 13680    40   (12224 38)
# > dim(coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.3),])
# [1] 14390    40   (12823 38)

tmp1<-coloc_results[which(coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=R2_THRESHOLD),]
dim(tmp1)
# [1] 11489  40   (10340 38)
tmp1<-tmp1[which(tmp1$IIBDGC_GWAS_index_variant.x %in% all$MarkerName),]
dim(tmp1)
# [1] 11489    40   (10340 38)

summary(tmp1$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
#  0.6001  0.8594  0.9509  0.9070  0.9912  1.0000   (0.6001 0.8604 0.9509 0.9071 0.9907 1.0000)

tmp2<-coloc_results[which(coloc_results$R2_MarkerName_gwas_local_lead_MarkerName_eqtl_lead>=R2_THRESHOLD & coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead>=R2_THRESHOLD),]
dim(tmp2)
# [1] 10530  40   (8296 38)
tmp2<-tmp2[which(tmp2$IIBDGC_GWAS_index_variant.y %in% all$MarkerName),]
dim(tmp2)
# [1] 10530  40   (8296 38)

summary(tmp2$R2_MarkerName_gwas_local_lead_MarkerName_eqtl_lead)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#  0.6001  0.8494  0.9509  0.9106  0.9944  1.0000   (0.6001 0.8451 0.9487 0.9083 0.9944 1.0000)
summary(tmp2$R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#  0.6103  0.9556  0.9996  0.9689  1.0000  1.0000   (0.6103 0.9612 0.9996 0.9672 1.0000 1.0000)



coloc_results<-rbind(tmp1,tmp2)
rm(tmp1,tmp2)
coloc_results<-coloc_results[!duplicated(coloc_results),]
dim(coloc_results)
# [1] 11573    40   (10420 38)
# 2026-11-30 RULE A re-run (job 943682, log rerun_coloc_rule_A_link.Rout): 11573 kept (+1153), of which qtl_lead_proxy_used
#   = 1153 (cd 411, ibd 433, uc 309) = 43.0% of the 2682 colocs (PP.H4 >= 0.8) whose QTL lead is not in the LD data



summary(coloc_results$PP.H4.abf)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#  0.8000  0.8844  0.9431  0.9302  0.9842  1.0000   (0.8000 0.8858 0.9449 0.9312 0.9851 1.0000)


table(coloc_results$study_label)
#           Alasoo_2018   Allegbe_Harris_2025             BLUEPRINT 
#                   109                  5787                   262 
# Bossini-Castillo_2019                   CAP                 CEDAR 
#                    59                    53                   172 
#            Cytoimmgen          Eldjarn_2023          Fairfax_2012 
#                   470                    21                    23 
#          Fairfax_2014               GENCORD              GEUVADIS 
#                   142                   133                    59 
#        Gilchrist_2021                  GTEx               Hu_2021 
#                    25                   871                    26 
#           Kasela_2017     Kim-Hellmuth_2017            Lepik_2017 
#                    30                    93                   151 
#        Naranbhai_2015           Nathan_2022          Nedelec_2016 
#                    12                   140                   107 
#                OneK1K         Panousis_2025            Perez_2022 
#                   290                  1553                    50 
#            Quach_2016         Randolph_2021        Schmiedel_2018 
#                   258                    60                   388 
#                 sparc              Sun_2018               TwinsUK 
#                     6                    15                   208 
# (before rule A: 89 5783 200 / 42 41 100 / 316 15 15 / 122 94 50 / 15 845 25 / 16 42 148 / 9 83 93 / 225 1286 45 /
#  205 57 294 / no sparc, Sun_2018 10, TwinsUK 155)

table(coloc_results$cohort)
# eQTL_catalogue        hu_2021       IBDverse       macromap    pQTL_decode 
#           4180             26           5787           1553             21 
#     pQTL_sparc 
#              6 
# (before rule A: 3311 25 5783 1286 15, no pQTL_sparc)

write.table(coloc_results,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_filtered_by_gwas_r2_0.6_allpheno_noFM.tsv"),
       col.names=T,row.names=F,quote=F,sep="\t")

q("no")



##############################################################################################################################
##############################################################################################################################

