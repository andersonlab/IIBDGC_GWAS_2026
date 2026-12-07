# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
## ADD COLOC RESULTS FROM SNAKEMAKE_COLOC PIPELINE
# See ~/git/snakemake_colocalisation   ||| 2026-12-01 (tracker H7): expected-output comments of the parts run by the rule A chain (lines run: section 1 and section 2 as in other/rerun_chain_coloc_rule_A_2026_11_30.sh) updated from plots/tmp_logs_scorefix/ rerun_coloc_rule_A_step53_s1.Rout and _s2.Rout (2026-12-01 06:08 / 06:18); old values in brackets. The burden permutation part (between sections 1 and 2) was not re-checked here. Code unchanged. Pre-edit copy: scripts/deprecated/deprecated_step_53_combine_all_effector_gene_evidence_noFM_before_H7_comments_2026_12_01.R

# cd /path/to/ibdgwas/IIBDGC/resources/otar/
# wget --recursive --no-parent --no-host-directories --cut-dirs 6 ftp://ftp.ebi.ac.uk/pub/databases/opentargets/platform/25.12/output/association_overall_direct .
# wget --recursive --no-parent --no-host-directories --cut-dirs 6 ftp://ftp.ebi.ac.uk/pub/databases/opentargets/platform/25.12/output/disease .
# wget --recursive --no-parent --no-host-directories --cut-dirs 6 ftp://ftp.ebi.ac.uk/pub/databases/opentargets/platform/25.12/output/association_by_datasource_direct .

# Breakdown by cohort (tested / with a coloc):

# ┌──────────────────────────────────────────────┬──────┬────────┬──────────────┐
# │                    Cohort                    │ Type │ Tested │ With a coloc │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ IBDverse                                     │ eQTL │ 252    │ 210          │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ eQTL_catalogue, ge                           │ eQTL │ 189    │ 147          │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ eQTL_catalogue, microarray                   │ eQTL │ 25     │ 24           │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ macromap                                     │ eQTL │ 24     │ 24           │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ hu_2021                                      │ eQTL │ 1      │ 1            │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ pQTL_decode (Eldjarn_2023, Olink + SomaScan) │ pQTL │ 2      │ 2            │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ eQTL_catalogue (Sun_2018)                    │ pQTL │ 1      │ 1            │
# ├──────────────────────────────────────────────┼──────┼────────┼──────────────┤
# │ pQTL_sparc                                   │ pQTL │ 1      │ 0            │
# └──────────────────────────────────────────────┴──────┴────────┴──────────────┘

# singularity exec iibdgc_postprocess_10_singularity.sif

###############################################################

# 1.-  COMBINE THE RESULTS:

MEM=4000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R

library(data.table)
library(rtracklayer)
library(stringr)
library(arrow)


rm(list=ls())

path_gwas<-"/path/to/ibdgwas/IIBDGC/"


# LOAD THE INDEPENDENT SIGNALS - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_38_2_define_independent_signals_using_as_ref_cojo_agnostic_results.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 210

length(table(all$updated_region))
# [1] 362

table(all$phenotype,useNA="ifany")
            #  CD   IBD_saturated IBD_unsaturated              UC 
            # 115             114             293              97

# LOAD THE MAP FOR COLOCALIZATION RESULTS - SEE ~/git/snakemake_colocalisation/scripts/create_maps_for_IIBDGC.R
map<-fread("/path/to/project",head=T)
map<-as.data.frame(map)
map<-map[which(map$cohort!="edQTL_GTEX"),]
map<-map[which(map$quant_method %in% c("aptamer","ge","microarray")),]

# LOAD THE COLOCALIZATION RESULTS - SEE ~/git/IIBDGC_GWAS/scripts/other/coloc_subset_results_by_ld_leads.R
coloc_results<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_filtered_by_gwas_r2_0.6_allpheno_noFM_with_beta.tsv",sep=""),head=T)
dim(coloc_results)
# [1] 11558    44   (was 11575 43 in the 2026-12-01 run)

# LOAD THE NEAREST GENE - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_44_add_closest_gene_names_to_variants.R
ng<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_closest_gene.tsv.gz",sep=""))
ng<-as.data.frame(ng)
ng<-merge(ng,all[,c("MarkerName","phenotype")],all.x=T)


# COMBINE BOTH
dat <- rbindlist(lapply(seq_len(nrow(all)), function(i) {
    # IIBDGC_GWAS_index_variant in LD with local GWAS lead:
    tmp1 <- coloc_results[which(coloc_results$IIBDGC_GWAS_index_variant.x==all$MarkerName[i] & coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead>=0.6),c("IIBDGC_GWAS_index_variant.x","pheno_coloc","qtl_lead","gene","gene_name","Beta_eqtl","SE_eqtl","Pvalue_eqtl","PP.H4.abf","cohort","study_label","condition_name","R2_IIBDGC_GWAS_index_variant_MarkerName_eqtl_lead")]
    # IIBDGC_GWAS_index_variant in LD with eQTL lead:
    tmp2 <- coloc_results[which(coloc_results$IIBDGC_GWAS_index_variant.y==all$MarkerName[i] & coloc_results$R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead>=0.6 & (coloc_results$R2_MarkerName_gwas_local_lead_MarkerName_eqtl_lead>=0.6) %in% TRUE),c("IIBDGC_GWAS_index_variant.y","pheno_coloc","qtl_lead","PP.H4.abf","Beta_eqtl","SE_eqtl","Pvalue_eqtl","cohort","gene","gene_name","study_label","condition_name","R2_IIBDGC_GWAS_index_variant_MarkerName_gwas_local_lead")]   # 2026-12-02 route 2 fix: + QTL lead ~ local lead >= 0.6 (see note at the end of this file)
    colnames(tmp1)[1] <- "IIBDGC_GWAS_index_variant"
    colnames(tmp2)[1] <- "IIBDGC_GWAS_index_variant"
    colnames(tmp1)[13] <- "R2"
    colnames(tmp2)[13] <- "R2"
    unique(rbind(tmp1, tmp2))
}))
dat <- unique(dat)

dat<-as.data.frame(dat)
dat$Y<-paste(dat$condition_name,dat$pheno_coloc,sep="_")

# keep track of the QTL source: pQTLs are cohort pQTL_decode plus any aptamer dataset in
# eQTL_catalogue (Sun_2018, QTS000035_QTD000584); everything else (ge, microarray) eQTLs
pqtl_datasets<-map$id_map[which(map$quant_method=="aptamer")]
dat$qtl_type<-ifelse(dat$cohort=="pQTL_decode" | dat$condition_name %in% pqtl_datasets,"pQTL","eQTL")
table(dat$cohort,dat$qtl_type)

## add the score per gene:

# LOAD THE ENRICHMENT RESULTS - SEE ~/git/IIBDGC_GWAS/scripts/other/plot_enrichment_analyses.R
enrich<-fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_enrichment_analyses_eqtl_pqtl.tsv",head=T)
enrich<-as.data.frame(enrich)
enrich<-enrich[which(enrich$Category %in% map$id_map),]

enrich$pheno<-tolower(enrich$pheno)
enrich<-enrich[which(enrich$pheno %in% c("ibd","cd","uc")),]
dim(enrich)
enrich<-enrich[which(enrich$Enrichment_p<=(0.05)),]
dim(enrich)
# [1] 1472   20

enrich$Y<-paste(enrich$Category,enrich$pheno,sep="_")

dim(dat[which(!dat$condition_name %in% enrich$Category),])
# [1]  4 15
dim(dat[which(dat$condition_name %in% enrich$Category),])
# [1] 20275    15   (was 20604 15 in the 2026-12-01 run)

dat<-merge(dat,enrich[,c("Y","Coefficient_zscore")],by="Y",all.x=T)
colnames(dat)[which(colnames(dat)=="Coefficient_zscore")]<-"tissue_coefficient_zscore"
dat<-as.data.frame(dat)

# relabel pqtl id:
dat$gene_name[which(is.na(dat$gene_name))]<-dat$gene[which(is.na(dat$gene_name))]

all<-as.data.frame(all)

all$eqtl_ibd<-""
all$eqtl_cd<-""
all$eqtl_uc<-""

all$eqtl_gene_ibd<-""
all$eqtl_gene_cd<-""
all$eqtl_gene_uc<-""

# same genes as eqtl_gene_<ph>, split by whether the coloc came from an eQTL or a pQTL
all$eqtl_gene_from_eqtl_ibd<-""
all$eqtl_gene_from_eqtl_cd<-""
all$eqtl_gene_from_eqtl_uc<-""
all$eqtl_gene_from_pqtl_ibd<-""
all$eqtl_gene_from_pqtl_cd<-""
all$eqtl_gene_from_pqtl_uc<-""

pheno<-c("ibd","cd","uc")

all_tmp<-all[,"MarkerName",drop=F]

for (i in 1:nrow(all_tmp)) {

    tmp_region<-dat[which(dat$IIBDGC_GWAS_index_variant==all_tmp$MarkerName[i]),]

    if (nrow(tmp_region)>0) {

        for (ph in pheno) {

            tmp<-tmp_region[which(tmp_region$pheno_coloc==ph),]

            if (nrow(tmp)>0) {
                tmp$eqtl<-paste(tmp$cohort,tmp$study_label,tmp$condition_name,tmp$tissue_cell_condition_label,tmp$gene_name,tmp$qtl_lead,formatC(tmp$Beta_eqtl,format="f",digits=2),formatC(tmp$SE_eqtl,format="f",digits=2),formatC(tmp$Pvalue_eqtl,format="E",digits=2),formatC(tmp$PP.H4.abf,format="f",digits=2),formatC(tmp$tissue_coefficient_zscore,format="f",digits=2),sep=";")
                tmp$eqtl_gene<-paste(tmp$gene_name[!duplicated(tmp$gene_name)],collapse="|")
                all[i,paste0("eqtl_",ph)]<-paste(tmp$eqtl,collapse="|")
                all[i,paste0("eqtl_gene_",ph)]<-paste(tmp$gene_name[!duplicated(tmp$gene_name)],collapse="|")
                g_e<-tmp$gene_name[tmp$qtl_type=="eQTL"]
                g_p<-tmp$gene_name[tmp$qtl_type=="pQTL"]
                all[i,paste0("eqtl_gene_from_eqtl_",ph)]<-paste(g_e[!duplicated(g_e)],collapse="|")
                all[i,paste0("eqtl_gene_from_pqtl_",ph)]<-paste(g_p[!duplicated(g_p)],collapse="|")
                rm(tmp)
            }

        }
    }

}

dim(all)
# [1] 619 222

dim(all[which(all$eqtl_ibd!="" | all$eqtl_cd!="" | all$eqtl_uc!=""),])
# [1] 303 222   (was 311 222 in the 2026-12-01 run)

all<-all[,c("MarkerName","phenotype","updated_region","BETA_cd_eur_tier_2","SE_cd_eur_tier_2","P-value_cd_eur_tier_2","BETA_ibd_eur_tier_2","P-value_ibd_eur_tier_2","BETA_uc_eur_tier_2","SE_uc_eur_tier_2","P-value_uc_eur_tier_2","eqtl_ibd","eqtl_gene_ibd","eqtl_cd","eqtl_uc","eqtl_gene_cd","eqtl_gene_uc",
"eqtl_gene_from_eqtl_ibd","eqtl_gene_from_eqtl_cd","eqtl_gene_from_eqtl_uc","eqtl_gene_from_pqtl_ibd","eqtl_gene_from_pqtl_cd","eqtl_gene_from_pqtl_uc")]

exo<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz",sep=""),
head=T)
exo<-exo[,c("MarkerName","exonic_variant_in_ld",
"exonic_variant_in_ld_gene_aac","exonic_variant_in_ld_status","exonic_variant_in_ld_associated_phenotype","class_signal_final_exome")]


all<-merge(all,exo,by="MarkerName",all.x=T)

mr<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_mr_results.tsv.gz",sep=""),
head=T)
colnames(mr)[which(colnames(mr) %in% colnames(all))]
mr<-mr[,c("MarkerName","mr_cd","mr_ibd","mr_uc","mr_gene_cd","mr_gene_ibd","mr_gene_uc")]

all<-merge(all,mr,by="MarkerName",all.x=T)

fwrite(all,paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_effector_genes_coloc_mr.tsv.gz",sep=""),
col.names=T,row.names=F,quote=F,sep="\t")

# for how many signals we find a coloc, a MR, or coding

dim(all)
# [1] 619  34

## through MR:

dim(all[which((all$mr_gene_cd!="") | (all$mr_gene_ibd!="") | (all$mr_gene_uc!="")),])
# [1] 14 34

mr_genes<-c(all$mr_gene_cd,all$mr_gene_uc,all$mr_gene_ibd)
mr_genes<-mr_genes[mr_genes!=""]
mr_genes<-mr_genes[which(!is.na(mr_genes))]
mr_genes<-unlist(strsplit(mr_genes,"\\|"))
mr_genes<-mr_genes[!duplicated(mr_genes)]
length(mr_genes)
# [1] 18

## through ExWAS:

dim(all[which(all$exonic_variant_in_ld_gene_aac!=""),c("exonic_variant_in_ld_gene_aac"),drop=F])
# [1] 65  1

exo_genes<-c(all$exonic_variant_in_ld_gene_aac)
exo_genes<-exo_genes[!is.na(exo_genes) & exo_genes!=""]
length(exo_genes)
# [1] 65

# a signal can carry several exonic variants separated by ";" (see step_44). Fix the entries
# whose gene symbol itself contains ";" or a repeated gene first, then split one per variant
exo_genes<-gsub("TSPO;TTLL12:TSPO:Thr147Ala","TSPO:Thr147Ala",exo_genes,fixed=TRUE)
exo_genes<-gsub("MFNG:MFNG:Arg302Cys","MFNG:Arg302Cys",exo_genes,fixed=TRUE)
exo_genes<-unlist(strsplit(exo_genes,";",fixed=TRUE))
length(exo_genes)
# 71

# anything not of the form GENE:AAC needs a manual fix like the two above
exo_genes[!grepl("^[^:;]+:[^:;]+$",exo_genes)]
# [1] "TSPO:TSPO:Thr147Ala"

exo_genes<-exo_genes[!duplicated(exo_genes)]
length(exo_genes)
# [1] 70

exo_genes
# [1] "PTPN22:W620R"        "SLAMF8:G99S"         "FCGR2A:H167R"       
#  [4] "HLX:A387G"           "PLEKHG5:A414T"       "PLEKHG5:."          
#  [7] "IL23R:G149R"         "IL23R:V362I"         "IL23R:R381Q"        
# [10] "BTBD8:V60I"          "NXPE1:G353R"         "IL10RA:S159G"       
# [13] "IL10RA:P295L"        "SH2B3:W262R"         "MUC19:."            
# [16] "LACC1:I254V"         "PTGER2:C83G"         "GPR65:I231L"        
# [19] "ADCY7:D439E"         "NOD2:S431L"          "NOD2:V793M"         
# [22] "NOD2:R702W"          "NOD2:R703C"          "NOD2:A755V"         
# [25] "NOD2:G908R"          "NOD2:."              "CARMIL2:V181M"      
# [28] "PLCG2:H244R"         "PLCG2:R268W"         "CCR7:M7V"           
# [31] "TYK2:P1104A"         "TYK2:A928V"          "TYK2:I684S"         
# [34] "PLAUR:L317P"         "FUT2:."              "IFIH1:A946T"        
# [37] "IFIH1:I923V"         "IFIH1:."             "CPS1:T1406N"        
# [40] "GPR35:T108M"         "GCKR:L446P"          "ARHGAP25:."         
# [43] "ADAM17:."            "ZNF831:S1513P"       "IL10RB:K47E"        
# [46] "MFNG:Arg302Cys"      "TSPO:TSPO:Thr147Ala" "FAM118A:R239H"      
# [49] "IL17REL:G70R"        "MST1:."              "BSN:A741T"          
# [52] "SLC39A8:A391T"       "HGFAC:R509H"         "SLC22A4:L503F"      
# [55] "DUSP1:A56T"          "DUSP1:Y187H"         "TRAF3IP2:D19N"      
# [58] "TRAF3IP2:R83W"       "ZC3H12D:K106R"       "ORC3:."             
# [61] "PTCD1:R113W"         "ZNF655:."            "RCC1L:G30R"         
# [64] "SHARPIN:S17F"        "DOK2:L138S"          "DOK2:P274L"         
# [67] "RIPK2:I259T"         "CARD9:."             "CARD9:S12N"         
# [70] "SPATA31F1:R1083S"

length(exo_genes)
# [1] 70

exo_genes<-gsub(":.*","",exo_genes)
table(exo_genes)[order(table(exo_genes))]
exo_genes
#  [1] "PTPN22"    "SLAMF8"    "FCGR2A"    "HLX"       "PLEKHG5"   "PLEKHG5"  
#  [7] "IL23R"     "IL23R"     "IL23R"     "BTBD8"     "NXPE1"     "IL10RA"   
# [13] "IL10RA"    "SH2B3"     "MUC19"     "LACC1"     "PTGER2"    "GPR65"    
# [19] "ADCY7"     "NOD2"      "NOD2"      "NOD2"      "NOD2"      "NOD2"     
# [25] "NOD2"      "NOD2"      "CARMIL2"   "PLCG2"     "PLCG2"     "CCR7"     
# [31] "TYK2"      "TYK2"      "TYK2"      "PLAUR"     "FUT2"      "IFIH1"    
# [37] "IFIH1"     "IFIH1"     "CPS1"      "GPR35"     "GCKR"      "ARHGAP25" 
# [43] "ADAM17"    "ZNF831"    "IL10RB"    "MFNG"      "TSPO"      "FAM118A"  
# [49] "IL17REL"   "MST1"      "BSN"       "SLC39A8"   "HGFAC"     "SLC22A4"  
# [55] "DUSP1"     "DUSP1"     "TRAF3IP2"  "TRAF3IP2"  "ZC3H12D"   "ORC3"     
# [61] "PTCD1"     "ZNF655"    "RCC1L"     "SHARPIN"   "DOK2"      "DOK2"     
# [67] "RIPK2"     "CARD9"     "CARD9"     "SPATA31F1"


exo_genes<-exo_genes[!duplicated(exo_genes)]
length(exo_genes)
# [1] 51


### through coloc:
dim(all[which((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!="")),])
# [1] 303  34   (was 311 34 in the 2026-12-01 run)
coloc_genes<-c(all$eqtl_gene_ibd,all$eqtl_gene_cd,all$eqtl_gene_uc)
coloc_genes<-coloc_genes[coloc_genes!=""]
coloc_genes<-coloc_genes[which(!is.na(coloc_genes))]
coloc_genes<-unlist(strsplit(coloc_genes,"\\|"))
coloc_genes<-coloc_genes[!duplicated(coloc_genes)]
length(coloc_genes)
# [1] 666   (was 667 in the 2026-12-01 run)

split_genes<-function(x) {
    x<-x[which(!is.na(x) & x!="")]
    x<-unlist(strsplit(x,"\\|"))
    x[!duplicated(x)]
}
coloc_genes_eqtl<-split_genes(c(all$eqtl_gene_from_eqtl_ibd,all$eqtl_gene_from_eqtl_cd,all$eqtl_gene_from_eqtl_uc))
coloc_genes_pqtl<-split_genes(c(all$eqtl_gene_from_pqtl_ibd,all$eqtl_gene_from_pqtl_cd,all$eqtl_gene_from_pqtl_uc))
length(coloc_genes_eqtl)
# [1] 659   (was 621)

length(coloc_genes_pqtl)
# [1] 19   (was 21 in the 2026-12-01 run)

coloc_genes_pqtl[!coloc_genes_pqtl %in% coloc_genes_eqtl]
# SLAMF8, IL23R, MFNG, DLD, CCL21, CA14, ECM1   (2026-12-02; IL1R1 left with the allele fix 2026-12-01)
# (expected counts from Source_data_coloc_results_beta_wald.tsv.gz; previously 624 / 6 / SLAMF8
# when the eQTL_catalogue aptamer dataset Sun_2018 was counted as eQTL - re-check after re-running)

list_genes<-c(coloc_genes,mr_genes,exo_genes)
list_genes<-list_genes[!duplicated(list_genes)]
list_genes<-as.data.frame(list_genes)
list_genes<-list_genes[order(list_genes$list_genes),,drop=F]

list_genes$mr<-"0"
list_genes$mr[which(list_genes$list_genes %in% mr_genes)]<-"1"
table(list_genes$mr)
#   0   1 
# 696  18   (was 697 in the 2026-12-01 run)

list_genes$exonic<-"0"
list_genes$exonic[which(list_genes$list_genes %in% exo_genes)]<-"1"
table(list_genes$exonic)
#   0   1 
# 663  51   (was 664 in the 2026-12-01 run)

list_genes$coloc<-0
list_genes$coloc[which(list_genes$list_genes %in% coloc_genes)]<-"1"
table(list_genes$coloc)
#   0   1 
#  48 666   (was 667 in the 2026-12-01 run)

# source of the coloc evidence (a gene can have both)
list_genes$coloc_eqtl<-"0"
list_genes$coloc_eqtl[which(list_genes$list_genes %in% coloc_genes_eqtl)]<-"1"
list_genes$coloc_pqtl<-"0"
list_genes$coloc_pqtl[which(list_genes$list_genes %in% coloc_genes_pqtl)]<-"1"
table(list_genes$coloc_eqtl,list_genes$coloc_pqtl)
#       0   1
#   0  48   7   (was 8 in the 2026-12-01 run)
#   1 647  12   (was 646 / 13 in the 2026-12-01 run)

dim(list_genes)
# [1] 714   6   (was 715 6 in the 2026-12-01 run)

### continue here

dim(list_genes[which( 
    (list_genes$mr==1 & list_genes$exonic==0 & list_genes$coloc==0) |
    (list_genes$mr==0 & list_genes$exonic==1 & list_genes$coloc==0) | 
    (list_genes$mr==0 & list_genes$exonic==0 & list_genes$coloc==1)),])
# [1] 693   6   (was 694 6 in the 2026-12-01 run)

nrow(list_genes)-sum(((list_genes$mr==1)+(list_genes$exonic==1)+(list_genes$coloc==1))==1)   # 2026-12-02: computed (was hard-coded 673-652)
# [1] 21   (714 - 693; genes with > 1 line of evidence)

table(list_genes$mr,list_genes$coloc)
#       0   1
#   0  33 663   (was 664 in the 2026-12-01 run)
#   1  15   3

table(list_genes$exonic,list_genes$coloc)
#       0   1
#   0  15 648   (was 649 in the 2026-12-01 run)
#   1  33  18

table(list_genes$exonic,list_genes$mr)
#       0   1
#   0 645  18   (was 646 in the 2026-12-01 run)
#   1  51   0

list_genes[which(list_genes$mr==1 & list_genes$coloc==1),]
#     list_genes mr exonic coloc coloc_eqtl coloc_pqtl
# 274       CD28  1      0     1          1          0
# 284      PDCD1  1      0     1          1          0
# 370      TIMD4  1      0     1          1          1

list_genes[which(list_genes$exonic==1 & list_genes$coloc==1),]


#     list_genes mr exonic coloc coloc_eqtl coloc_pqtl   (row numbers: 2026-12-02 run; same 18 genes)
# 609      ADCY7  0      1     1          1          0
# 443      CARD9  0      1     1          1          1 - two signals, coloc exonic
# 249       FUT2  0      1     1          1          0
# 631     IL10RB  0      1     1          1          0
# 323    IL17REL  0      1     1          1          0
# 49       IL23R  0      1     1          0          1 - one signal, pqtl (Sun_2018), coding
# 135      LACC1  0      1     1          1          0
# 313       MFNG  0      1     1          0          1 - one signal, pqtl (Sun_2018), coding
# 343       MST1  0      1     1          1          0
# 90       NXPE1  0      1     1          1          0
# 571       ORC3  0      1     1          1          0
# 614      PLAUR  0      1     1          1          0
# 428      RCC1L  0      1     1          1          0
# 576      RIPK2  0      1     1          1          0
# 14      SLAMF8  0      1     1          0          1
# 362    SLC22A4  0      1     1          1          0
# 319       TSPO  0      1     1          1          0
# 293     ZNF831  0      1     1          1          0



fwrite(list_genes,paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_noFM.tsv.gz",sep=""),
col.names=T,row.names=F,quote=F,sep="\t")


# for how many loci we find a coloc:
length(table(all$updated_region))
# [1] 362

length(table(all$updated_region[which((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!=""))]))
# [1] 257   (was 253)

length(table(all$updated_region[which((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!=""))]))/length(table(all$updated_region))   # 2026-12-02: computed (was hard-coded 253/362)
# [1] 0.7099448   (257 / 362; the hard-coded 253/362 printed a stale 0.698895)


length(table(all$updated_region[which((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!=""))]))
# [1] 257   (was 253)



## split per signal:

# exonic:
dim(all[which(all$exonic_variant_in_ld_gene_aac!=""),])
# [1] 65 34

# coloc:
dim(all[which((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!="")),])
# [1] 303 34   (was 311 34 in the 2026-12-01 run)

# mr:
dim(all[which((all$mr_gene_cd!="") | (all$mr_gene_ibd!="") | (all$mr_gene_uc!="")),])
# [1] 14 34


dim(all[which( (all$exonic_variant_in_ld_gene_aac!="") |
(all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!="") | 
(all$mr_gene_cd!="") | (all$mr_gene_ibd!="") | (all$mr_gene_uc!="")) ,])
# [1] 346  34   (was 352 34 in the 2026-12-01 run)


## signals only exonic:
dim(all[which( ( (all$exonic_variant_in_ld_gene_aac!="")) 
& ((all$eqtl_ibd=="") & (all$eqtl_cd=="") & (all$eqtl_uc=="")) 
& ((all$mr_gene_cd=="") & (all$mr_gene_ibd=="") & (all$mr_gene_uc=="")) ),])
# [1] 38 34   (was 36 34 in the 2026-12-01 run)

## signals only coloc:
dim(all[which( ( (all$exonic_variant_in_ld_gene_aac=="")) 
& ((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!="")) 
& ((all$mr_gene_cd=="") & (all$mr_gene_ibd=="") & (all$mr_gene_uc=="")) ),])
# [1] 268  34   (was 274 34 in the 2026-12-01 run)


## signals only coloc eqtl
dim(all[which( ( (all$exonic_variant_in_ld_gene_aac=="")) 
& ((all$eqtl_gene_from_eqtl_ibd!="") | (all$eqtl_gene_from_eqtl_cd!="") | (all$eqtl_gene_from_eqtl_uc!="")) 
& ((all$mr_gene_cd=="") & (all$mr_gene_ibd=="") & (all$mr_gene_uc=="")) ),])
# [1] 268  34   (was 274 34 in the 2026-12-01 run)

## signals only coloc pqtl
dim(all[which( ( (all$exonic_variant_in_ld_gene_aac=="")) 
& ((all$eqtl_gene_from_pqtl_ibd!="") | (all$eqtl_gene_from_pqtl_cd!="") | (all$eqtl_gene_from_pqtl_uc!="")) 
& ((all$mr_gene_cd=="") & (all$mr_gene_ibd=="") & (all$mr_gene_uc=="")) ),])
# [1] 13 34   (was 14 34 in the 2026-12-01 run)


dim(all[which( ( (all$exonic_variant_in_ld_gene_aac=="")) 
& ((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!="")) 
& ((all$mr_gene_cd=="") & (all$mr_gene_ibd=="") & (all$mr_gene_uc=="")) ),])
# [1] 268  34   (was 274 34 in the 2026-12-01 run)


## signals only MR:
dim(all[which( ((all$exonic_variant_in_ld_gene_aac=="")) 
& ((all$eqtl_ibd=="") & (all$eqtl_cd=="") & (all$eqtl_uc=="")) 
& ((all$mr_gene_cd!="") | (all$mr_gene_ibd!="") | (all$mr_gene_uc!="")) ),])
# [1]  4 34
sig_e<-(all$exonic_variant_in_ld_gene_aac!="") %in% TRUE; sig_c<-((all$eqtl_ibd!="") | (all$eqtl_cd!="") | (all$eqtl_uc!="")) %in% TRUE   # 2026-12-02: replaces the hard-coded counts below
sig_m<-((all$mr_gene_cd!="") | (all$mr_gene_ibd!="") | (all$mr_gene_uc!="")) %in% TRUE; n_one<-sum(sig_e+sig_c+sig_m==1)
# number of singals with evidence from > 1 method
sum(sig_e|sig_c|sig_m)-n_one
# [1] 36   (346 - 38 only exonic - 268 only coloc - 4 only MR; the hard-coded 347-37-269-4 printed 37)

# number of singals with evidence from only 1 method
n_one
# [1] 310   (38 + 268 + 4)

# rate of singals with evidence from only 1 method
n_one/sum(sig_e|sig_c|sig_m)
# [1] 0.8959538   (310 / 346; the hard-coded 310/347 printed 0.8933718)


#######################################################################
## Option 1: create an unique list of genes_index variant

dat <- unique(rbindlist(lapply(pheno, function(ph) {
    tmp <- fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_",ph,"_zscore_genes_tissue_noFM.tsv.gz"),head=T)
    unique(as.data.frame(tmp[,c("IIBDGC_GWAS_index_variant","gene_name")]))
})))

# add phenotype as defined in file:
dat<-merge(dat,all[,c("MarkerName","phenotype")],by.x="IIBDGC_GWAS_index_variant",by.y="MarkerName",all.x=T)

# add nearest gene:
dat<-merge(dat,ng[,c("MarkerName","closest_gene")],by.x="IIBDGC_GWAS_index_variant",by.y="MarkerName",all.x=T)

dat_all_colocs<-dat
dim(dat_all_colocs)
# [1] 671   4   (was 694 4 in the 2026-12-01 run)

####################################################################################################
# Option 2: from coloc, only retain the gene with the largest tissue a score (rank1 in the tests)

# normalize score (values 0-1) per phenotype:
scale_values <- function(x){(x-min(x))/(max(x)-min(x))}

dat <- rbindlist(lapply(pheno, function(ph) {
    dat_final <- fread(paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_",ph,"_zscore_genes_tissue_noFM.tsv.gz"),head=T)
    dat_final <- as.data.frame(dat_final[,c("IIBDGC_GWAS_index_variant","gene_name","score")])
    dat_final$score_norm <- scale_values(dat_final$score)
    dat_final
}))

dim(dat)
# [1] 2013    4   (was 2082 4 in the 2026-12-01 run)

# add phenotype as defined in file:
dat<-merge(dat,all[,c("MarkerName","phenotype")],by.x="IIBDGC_GWAS_index_variant",by.y="MarkerName",all.x=T)

# add nearest gene:
dat<-merge(dat,ng[,c("MarkerName","closest_gene")],by.x="IIBDGC_GWAS_index_variant",by.y="MarkerName",all.x=T)

length(table(dat$gene_name))
# [1] 666   (was 667 in the 2026-12-01 run)
length(table(dat$closest_gene))
# [1] 298   (was 304 in the 2026-12-01 run)



dat_colocs_rank1 <- as.data.table(dat)[, .SD[score == max(score)], by=IIBDGC_GWAS_index_variant]
dat_colocs_rank1 <- as.data.frame(dat_colocs_rank1)
dim(dat_colocs_rank1)
# [1] 333   6   (was 342 6 in the 2026-12-01 run)

# coloc_signals vs non coloc signals 
signals_coloc<-dat_all_colocs$IIBDGC_GWAS_index_variant[!duplicated(dat_all_colocs$IIBDGC_GWAS_index_variant)]
signals_no_coloc<-all$MarkerName[which(!all$MarkerName %in% signals_coloc)]

length(signals_coloc)
# [1] 303   (was 311 in the 2026-12-01 run)

length(signals_no_coloc)
# [1] 316   (was 308 in the 2026-12-01 run)

305+314
# [1] 619


# Codign signals and genes:
exo<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz",sep=""),
head=T)
exo<-as.data.frame(exo)


exo<-exo[which(exo$exonic_variant_in_ld_gene_aac!=""),]
# some signals have >1 exonic variant/gene, separated by ";" (e.g. "BSN:A741T;MST1:."):
# split into one row per signal-gene and drop duplicated genes within a signal (e.g. "DUSP1:A56T;DUSP1:Y187H")
# (same manual fix as for exo_genes above, so TTLL12 is not picked up as a separate gene)
exo$exonic_variant_in_ld_gene_aac<-gsub("TSPO;TTLL12:TSPO:Thr147Ala","TSPO:Thr147Ala",exo$exonic_variant_in_ld_gene_aac,fixed=TRUE)
exo_split<-strsplit(exo$exonic_variant_in_ld_gene_aac,";",fixed=TRUE)
exo<-data.frame(MarkerName=rep(exo$MarkerName,lengths(exo_split)),
gene=gsub(":.*","",unlist(exo_split)),stringsAsFactors=F)
rm(exo_split)

exo<-exo[which(exo$gene!=""),c("MarkerName","gene")]
exo<-exo[!duplicated(exo),]

exo<-merge(exo,all[,c("MarkerName","phenotype")],by="MarkerName")


exo_genes<-exo$gene
# exo_genes<-exo_genes[!duplicated(exo_genes)]
length(exo_genes)
# [1] 67



############################
# MR signals and genes:
# one row per signal-gene; mr_gene_<ph> can hold several "|"-separated genes in any phenotype
mr<-as.data.frame(mr)
mr<-rbindlist(lapply(c("mr_gene_cd","mr_gene_uc","mr_gene_ibd"), function(v) {
    x<-mr[which(!is.na(mr[[v]]) & mr[[v]]!=""),c("MarkerName",v)]
    g<-strsplit(x[[v]],"\\|")
    data.table(MarkerName=rep(x$MarkerName,lengths(g)),gene=unlist(g))
}))
mr<-unique(mr)
mr<-merge(mr,all[,c("MarkerName","phenotype")],by="MarkerName")

###############################

dim(dat_all_colocs)
# [1] 671   4   (was 694 4 in the 2026-12-01 run)

# dat_all_colocs<-dat_all_colocs[which(!dat_all_colocs$IIBDGC_GWAS_index_variant %in% exo$MarkerName),]
# dim(dat_all_colocs)
# # [1] 607   4

dim(dat_colocs_rank1)
# [1] 333   6   (was 342 6 in the 2026-12-01 run)
# dat_colocs_rank1<-dat_colocs_rank1[which(!dat_colocs_rank1$IIBDGC_GWAS_index_variant %in% exo$MarkerName),]
# dim(dat_colocs_rank1)
# # [1] 302   6

dim(dat)
# [1] 2013    6   (was 2082 6 in the 2026-12-01 run)
# dat<-dat[which(!dat$IIBDGC_GWAS_index_variant %in% exo$MarkerName),]
# dim(dat)
# # [1] 1821    6

dim(ng)
# [1] 619   3

# coloc_signals vs non coloc signals 
signals_coloc<-dat_all_colocs$IIBDGC_GWAS_index_variant[!duplicated(dat_all_colocs$IIBDGC_GWAS_index_variant)]
signals_no_coloc<-all$MarkerName[which(!all$MarkerName %in% signals_coloc)]

length(signals_coloc)
# [1] 303   (was 311 in the 2026-12-01 run)
length(signals_no_coloc)
# [1] 316   (was 308 in the 2026-12-01 run)

305+314
# [1] 619


# ### GET THE NUMBER OF SIGNALS WITH ONLY ONE EFFECTOR GENE NOMINAGED:

# list_pheno_signals<-c("IBD_unsaturated","IBD_saturated","CD","UC")
# genes1<-dat[which(dat$phenotype %in% list_pheno_signals),c("IIBDGC_GWAS_index_variant","gene_name")]
# genes1$category<-"coloc"
# colnames(genes1)<-c("MarkerName","gene","category")
# genes2<-exo[which(exo$phenotype %in% list_pheno_signals),c("MarkerName","gene")]
# genes2$category<-"exonic"
# genes3<-mr[which(mr$phenotype %in% list_pheno_signals),c("MarkerName","gene")]
# genes3$category<-"mr"
# genes3<-as.data.frame(genes3)

# genes1<-genes1[!duplicated(genes1),]
# genes2<-genes2[!duplicated(genes2),]
# genes3<-genes3[!duplicated(genes3),]

# all_genes<-rbind(genes1,genes2,genes3)
# all_genes<-all_genes[!duplicated(all_genes),]

# length(all_genes$gene[!duplicated(all_genes$gene)])
# # [1] 671

# tmp<-all_genes$gene[!duplicated(all_genes$gene)]
# tmp[which(!tmp %in% list_genes$list_genes)]
# # 0


# all_genes<-all_genes[which(all_genes$gene!="TSPO;TTLL12"),]
# length(all_genes$gene[!duplicated(all_genes$gene)])
# # [1] 671 - OK

# dim(all_genes)
# # [1] 734   3

# # more than one gene:
# tmp<-all_genes$MarkerName[which(duplicated(all_genes$MarkerName))]
# tmp<-tmp[!duplicated(tmp)]
# length(tmp)
# # 172

# for (i in 1:length(tmp)) {

#     tmp_keep<-as.data.frame(table(all_genes$category[which(all_genes$MarkerName==tmp[i])]))
#     tmp_keep$N<-i

#     if (i==1) {
#         keep<-tmp_keep
#     } else {
#         keep<-rbind(keep,tmp_keep)
#     }

# }

# x<-as.data.frame.matrix(table(keep$N,keep$Var1))

# dim(x[which(x$coloc==1 & x$exonic==0 & x$mr==0),])
# # [1] 135   3

# dim(x[which(x$coloc==1 & (x$exonic==1 | x$mr==1)),])
# # [1] 34  3

# dim(x[which(x$coloc==0 & (x$exonic==1 | x$mr==1)),])
# # [1] 3 3

# 135+34+3
# # [1] 172

# x[which(x$coloc==1 & (x$exonic==1 | x$mr==1)),]

# # only one gene:
# tmp2<-all_genes$MarkerName[which(!all_genes$MarkerName %in% tmp)]
# length(tmp2)
# # [1] 173





for (ph in pheno) {

    print(ph)

    if (ph=="ibd") {
        list_pheno_signals<-c("IBD_unsaturated","IBD_saturated","CD","UC")
    } else if (ph=="cd") {
        list_pheno_signals<-c("IBD_unsaturated","IBD_saturated","CD")
    } else if (ph=="uc") {
        list_pheno_signals<-c("IBD_unsaturated","IBD_saturated","UC")
    }

    ######################### 

    print("list of all genes")

    genes1<-dat[which(dat$phenotype %in% list_pheno_signals),c("IIBDGC_GWAS_index_variant","gene_name")]
    genes2<-exo[which(exo$phenotype %in% list_pheno_signals),c("MarkerName","gene")]
    genes3<-mr[which(mr$phenotype %in% list_pheno_signals),c("MarkerName","gene")]

    genes<-rbind(genes1,setNames(genes2,colnames(genes1)),setNames(genes3,colnames(genes1)))
    rm(genes1,genes2,genes3)

    genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    genes<-genes$gene_name[!duplicated(genes$uniq_pair)]

    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_mr_exo_",ph),col.names=F,row.names=F,sep="\t")


    ######################### 

    print("list of all genes, coloc rank1")

    genes1<-dat_colocs_rank1[which(dat_colocs_rank1$phenotype %in% list_pheno_signals),c("IIBDGC_GWAS_index_variant","gene_name")]
    genes2<-exo[which(exo$phenotype %in% list_pheno_signals),c("MarkerName","gene")]
    genes3<-mr[which(mr$phenotype %in% list_pheno_signals),c("MarkerName","gene")]

    genes<-rbind(genes1,setNames(genes2,colnames(genes1)),setNames(genes3,colnames(genes1)))
    rm(genes1,genes2,genes3)

    genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    genes<-genes$gene_name[!duplicated(genes$uniq_pair)]

    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_rank1_mr_exo_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of all coloc genes")

    genes<-dat_all_colocs[which(dat_all_colocs$phenotype %in% list_pheno_signals),]
    genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    genes<-genes$gene_name[!duplicated(genes$uniq_pair)]

    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of all coloc genes, no coding")

    genes<-dat_all_colocs[which(dat_all_colocs$phenotype %in% list_pheno_signals & !dat_all_colocs$IIBDGC_GWAS_index_variant %in% exo$MarkerName),]
    genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    genes<-genes$gene_name[!duplicated(genes$uniq_pair)]

    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_no_coding_",ph),col.names=F,row.names=F,sep="\t")

    #########################

    # 2026-11-05: coloc genes that are not rank 1 in their signal = genes_coloc minus genes_coloc_rank1, matched on
    # (signal, gene); signals with a single coloc gene contribute nothing. Ties for the top score count as rank 1.
    print("list of all coloc genes, not rank1")

    genes<-dat_all_colocs[which(dat_all_colocs$phenotype %in% list_pheno_signals),]
    genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    rank1_pairs<-paste(dat_colocs_rank1$IIBDGC_GWAS_index_variant,dat_colocs_rank1$gene_name,sep="_")
    genes<-genes[which(!genes$uniq_pair %in% rank1_pairs),]
    genes<-genes$gene_name[!duplicated(genes$uniq_pair)]

    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_not_rank1_",ph),col.names=F,row.names=F,sep="\t")

    #########################

    # 2026-11-05: rank 1 coloc genes of multi-gene signals only = the signals that contribute to genes_coloc_not_rank1
    # (>= 1 coloc gene that is not rank 1). Same signals as genes_coloc_not_rank1, so the two sets compare the top gene
    # with the other genes of the same signals; genes_coloc_rank1 also includes single-gene signals.
    print("list of rank1 genes, multi-gene signals")

    genes<-dat_all_colocs[which(dat_all_colocs$phenotype %in% list_pheno_signals),]
    genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    signals_multi<-unique(genes$IIBDGC_GWAS_index_variant[which(!genes$uniq_pair %in% rank1_pairs)])
    genes<-genes[which(genes$uniq_pair %in% rank1_pairs & genes$IIBDGC_GWAS_index_variant %in% signals_multi),]
    genes<-genes$gene_name[!duplicated(genes$uniq_pair)]

    print(length(signals_multi))
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_rank1_multigene_",ph),col.names=F,row.names=F,sep="\t")

    #########################

    # 2026-11-06: coloc genes by signal type (same pooled ranking as dat_colocs_rank1 / S9 coloc_signal_type):
    #   sole   = the only coloc gene of the signal
    #   tied   = >= 2 coloc genes, all sharing the top score (same top QTL dataset, no choice)
    #   ranked = >= 2 coloc genes with different scores: ranked_top = top-score gene(s), ranked_all = all coloc genes of
    #            these signals (ranked_all minus ranked_top = genes_coloc_not_rank1, already written above)
    #   ranked_top_gap_ge1 / _lt1 = ranked_top split by the gap between the top score and the best other score (z)
    # Expected (signal, gene) pairs, rule A re-run 2026-12-01 (step53_s1 log; before the score fix / rule A in brackets):
    #   ibd: sole 149 (148), tied 16 (8), ranked_top 177 (165), ranked_all 529 (495), gap_ge1 67 (78), gap_lt1 110 (87)
    #   cd:  sole 121 (120), tied 16 (8), ranked_top 148 (138), ranked_all 446 (414), gap_ge1 56 (67), gap_lt1 92 (71)
    #   uc:  sole 117 (117), tied 8 (6), ranked_top 147 (134), ranked_all 437 (405), gap_ge1 50 (59), gap_lt1 97 (75)
    print("lists of coloc genes by signal type (sole / tied / ranked)")

    sc<-as.data.table(dat)[phenotype %in% list_pheno_signals, .(score=max(score)), by=.(IIBDGC_GWAS_index_variant,gene_name)]
    sc[, top:=score==max(score), by=IIBDGC_GWAS_index_variant]
    sc[, `:=`(n_coloc=.N, n_top=sum(top)), by=IIBDGC_GWAS_index_variant]
    sc[, signal_type:=fifelse(n_coloc==1,"sole",fifelse(n_top==n_coloc,"tied","ranked"))]
    sc[, gap:=if (any(!top)) max(score)-max(score[!top]) else NA_real_, by=IIBDGC_GWAS_index_variant]
    stopifnot(all(paste(sc$IIBDGC_GWAS_index_variant,sc$gene_name,sep="_")[sc$top] %in% rank1_pairs))

    sets<-list(genes_coloc_sole=sc[signal_type=="sole"],
               genes_coloc_tied=sc[signal_type=="tied"],
               # 2026-11-06: sole + tied = signals where the score makes no choice (expected 165 / 137 / 125 pairs; was 156 / 128 / 123)
               genes_coloc_sole_tied=sc[signal_type %in% c("sole","tied")],
               genes_coloc_ranked_top=sc[signal_type=="ranked" & top],
               genes_coloc_ranked_all=sc[signal_type=="ranked"],
               genes_coloc_ranked_top_gap_ge1=sc[signal_type=="ranked" & top & gap>=1],
               genes_coloc_ranked_top_gap_lt1=sc[signal_type=="ranked" & top & gap<1])
    for (nm in names(sets)) {
        genes<-sets[[nm]]$gene_name
        print(paste(nm, length(genes)))
        write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/",nm,"_",ph),col.names=F,row.names=F,sep="\t")
    }
    rm(sc,sets)


    # ######################### 

    # print("list of all coloc genes by 0.5 score")

    # genes<-dat[which(dat$phenotype %in% list_pheno_signals),]
    # genes<-genes[which(genes$score_norm>=0.5),]
    # genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    # genes<-genes$gene_name[!duplicated(genes$uniq_pair)]
    # print(length(genes))

    # write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_score_0.5_",ph),col.names=F,row.names=F,sep="\t")

    # ######################### 

    # print("list of all coloc genes by 0.6 score")

    # genes<-dat[which(dat$phenotype %in% list_pheno_signals),]
    # genes<-genes[which(genes$score_norm>=0.6),]
    # genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    # genes<-genes$gene_name[!duplicated(genes$uniq_pair)]
    # print(length(genes))

    # write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_score_0.6_",ph),col.names=F,row.names=F,sep="\t")

    # ######################### 

    # print("list of all coloc genes by 0.7 score")

    # genes<-dat[which(dat$phenotype %in% list_pheno_signals),]
    # genes<-genes[which(genes$score_norm>=0.7),]
    # genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    # genes<-genes$gene_name[!duplicated(genes$uniq_pair)]
    # print(length(genes))

    # write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_score_0.7_",ph),col.names=F,row.names=F,sep="\t")


    # ######################### 

    # print("list of all coloc genes by 0.8 score")

    # genes<-dat[which(dat$phenotype %in% list_pheno_signals),]
    # genes<-genes[which(genes$score_norm>=0.8),]
    # genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    # genes<-genes$gene_name[!duplicated(genes$uniq_pair)]
    # print(length(genes))

    # write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_score_0.8_",ph),col.names=F,row.names=F,sep="\t")

    # ######################### 

    # print("list of all coloc genes by 0.9 score")

    # genes<-dat[which(dat$phenotype %in% list_pheno_signals),]
    # genes<-genes[which(genes$score_norm>=0.9),]
    # genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    # genes<-genes$gene_name[!duplicated(genes$uniq_pair)]
    # print(length(genes))

    # write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_score_0.9_",ph),col.names=F,row.names=F,sep="\t")

    # ######################### 

    # print("list of all coloc genes by 1 score")

    # genes<-dat[which(dat$phenotype %in% list_pheno_signals),]
    # genes<-genes[which(genes$score_norm>=1),]
    # genes$uniq_pair<-paste(genes$IIBDGC_GWAS_index_variant,genes$gene_name,sep="_")
    # genes<-genes$gene_name[!duplicated(genes$uniq_pair)]
    # print(length(genes))

    # write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_score_1_",ph),col.names=F,row.names=F,sep="\t")


    ######################### 
    
    print("list of rank1 genes")

    genes<-dat_colocs_rank1$gene_name[which(dat_colocs_rank1$phenotype %in% list_pheno_signals)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_rank1_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 
    
    print("list of rank1 genes, no coding")

    genes<-dat_colocs_rank1$gene_name[which(dat_colocs_rank1$phenotype %in% list_pheno_signals & !dat_colocs_rank1$IIBDGC_GWAS_index_variant %in% exo$MarkerName)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_rank1_no_coding_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of all closest genes, no coding")

    genes<-ng$closest_gene[which(ng$phenotype %in% list_pheno_signals & !ng$MarkerName %in% exo$MarkerName)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_closest_no_coding_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of all closest genes")

    genes<-ng$closest_gene[which(ng$phenotype %in% list_pheno_signals)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_closest_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of closest genes from coloc signals ")

    genes<-ng[which(ng$MarkerName %in% signals_coloc),]
    genes<-genes$closest_gene[which(genes$phenotype %in% list_pheno_signals)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_closest_coloc_signals_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of closest genes from non-coloc signals ")

    genes<-ng[which(ng$MarkerName %in% signals_no_coloc),]
    genes<-genes$closest_gene[which(genes$phenotype %in% list_pheno_signals)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_closest_no_coloc_signals_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of closest genes from coloc signals, no coding")

    genes<-ng[which(ng$MarkerName %in% signals_coloc & !ng$MarkerName %in% exo$MarkerName),]
    genes<-genes$closest_gene[which(genes$phenotype %in% list_pheno_signals)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_closest_coloc_signals_no_coding_",ph),col.names=F,row.names=F,sep="\t")

    ######################### 

    print("list of closest genes from non-coloc signals, no coding")

    genes<-ng[which(ng$MarkerName %in% signals_no_coloc & !ng$MarkerName %in% exo$MarkerName),]
    genes<-genes$closest_gene[which(genes$phenotype %in% list_pheno_signals)]
    print(length(genes))

    write.table(genes,paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_closest_no_coloc_signals_no_coding_",ph),col.names=F,row.names=F,sep="\t")


    rm(list_pheno_signals)

}
# [1] "ibd"
# [1] "list of all genes"
# [1] 742   (was 765 in the 2026-12-01 run)
# [1] "list of all genes, coloc rank1"
# [1] 411   (was 420 in the 2026-12-01 run)
# [1] "list of all coloc genes"
# [1] 671   (was 694 in the 2026-12-01 run)
# [1] "list of all coloc genes, no coding"
# [1] 608   (was 628 in the 2026-12-01 run)
# [1] "list of all coloc genes, not rank1"
# [1] 338   (was 352 in the 2026-12-01 run)
# [1] "list of rank1 genes, multi-gene signals"
# [1] 147   (was 155 in the 2026-12-01 run)
# [1] 168   (was 177 in the 2026-12-01 run)
# [1] "lists of coloc genes by signal type (sole / tied / ranked)"
# [1] "genes_coloc_sole 149"   (was 148)
# [1] "genes_coloc_tied 16"   (was 8)
# [1] "genes_coloc_sole_tied 165"   (was 156)
# [1] "genes_coloc_ranked_top 168"   (was "genes_coloc_ranked_top 177" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_all 506"   (was "genes_coloc_ranked_all 529" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top_gap_ge1 62"   (was "genes_coloc_ranked_top_gap_ge1 67" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top_gap_lt1 106"   (was "genes_coloc_ranked_top_gap_lt1 110" in the 2026-12-01 run)
# [1] "list of rank1 genes"
# [1] 333   (was 342 in the 2026-12-01 run)
# [1] "list of rank1 genes, no coding"
# [1] 304   (was 311 in the 2026-12-01 run)
# [1] "list of all closest genes, no coding"
# [1] 554
# [1] "list of all closest genes"
# [1] 619
# [1] "list of closest genes from coloc signals "
# [1] 303   (was 311 in the 2026-12-01 run)
# [1] "list of closest genes from non-coloc signals "
# [1] 316   (was 308 in the 2026-12-01 run)
# [1] "list of closest genes from coloc signals, no coding"
# [1] 277   (was 283 in the 2026-12-01 run)
# [1] "list of closest genes from non-coloc signals, no coding"
# [1] 277   (was 271 in the 2026-12-01 run)
# [1] "cd"
# [1] "list of all genes"
# [1] 627   (was 647 in the 2026-12-01 run)
# [1] "list of all genes, coloc rank1"
# [1] 348   (was 355 in the 2026-12-01 run)
# [1] "list of all coloc genes"
# [1] 563   (was 583 in the 2026-12-01 run)
# [1] "list of all coloc genes, no coding"
# [1] 503   (was 521 in the 2026-12-01 run)
# [1] "list of all coloc genes, not rank1"
# [1] 285   (was 298 in the 2026-12-01 run)
# [1] "list of rank1 genes, multi-gene signals"
# [1] 120   (was 127 in the 2026-12-01 run)
# [1] 140   (was 148 in the 2026-12-01 run)
# [1] "lists of coloc genes by signal type (sole / tied / ranked)"
# [1] "genes_coloc_sole 122"   (was "genes_coloc_sole 121" in the 2026-12-01 run)
# [1] "genes_coloc_tied 16"   (was 8)
# [1] "genes_coloc_sole_tied 138"   (was "genes_coloc_sole_tied 137" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top 140"   (was "genes_coloc_ranked_top 148" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_all 425"   (was "genes_coloc_ranked_all 446" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top_gap_ge1 52"   (was "genes_coloc_ranked_top_gap_ge1 56" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top_gap_lt1 88"   (was "genes_coloc_ranked_top_gap_lt1 92" in the 2026-12-01 run)
# [1] "list of rank1 genes"
# [1] 278   (was 285 in the 2026-12-01 run)
# [1] "list of rank1 genes, no coding"
# [1] 251   (was 257 in the 2026-12-01 run)
# [1] "list of all closest genes, no coding"
# [1] 461
# [1] "list of all closest genes"
# [1] 522
# [1] "list of closest genes from coloc signals "
# [1] 249   (was 255 in the 2026-12-01 run)
# [1] "list of closest genes from non-coloc signals "
# [1] 273   (was 267 in the 2026-12-01 run)
# [1] "list of closest genes from coloc signals, no coding"
# [1] 225   (was 230 in the 2026-12-01 run)
# [1] "list of closest genes from non-coloc signals, no coding"
# [1] 236   (was 231 in the 2026-12-01 run)
# [1] "uc"
# [1] "list of all genes"
# [1] 595   (was 615 in the 2026-12-01 run)
# [1] "list of all genes, coloc rank1"
# [1] 324   (was 332 in the 2026-12-01 run)
# [1] "list of all coloc genes"
# [1] 542   (was 562 in the 2026-12-01 run)
# [1] "list of all coloc genes, no coding"
# [1] 485   (was 502 in the 2026-12-01 run)
# [1] "list of all coloc genes, not rank1"
# [1] 278   (was 290 in the 2026-12-01 run)
# [1] "list of rank1 genes, multi-gene signals"
# [1] 126   (was 132 in the 2026-12-01 run)
# [1] 140   (was 147 in the 2026-12-01 run)
# [1] "lists of coloc genes by signal type (sole / tied / ranked)"
# [1] "genes_coloc_sole 116"   (was "genes_coloc_sole 117" in the 2026-12-01 run)
# [1] "genes_coloc_tied 8"   (was 6)
# [1] "genes_coloc_sole_tied 124"   (was "genes_coloc_sole_tied 125" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top 140"   (was "genes_coloc_ranked_top 147" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_all 418"   (was "genes_coloc_ranked_all 437" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top_gap_ge1 47"   (was "genes_coloc_ranked_top_gap_ge1 50" in the 2026-12-01 run)
# [1] "genes_coloc_ranked_top_gap_lt1 93"   (was "genes_coloc_ranked_top_gap_lt1 97" in the 2026-12-01 run)
# [1] "list of rank1 genes"
# [1] 264   (was 272 in the 2026-12-01 run)
# [1] "list of rank1 genes, no coding"
# [1] 241   (was 247 in the 2026-12-01 run)
# [1] "list of all closest genes, no coding"
# [1] 453
# [1] "list of all closest genes"
# [1] 504
# [1] "list of closest genes from coloc signals "
# [1] 246   (was 253 in the 2026-12-01 run)
# [1] "list of closest genes from non-coloc signals "
# [1] 258   (was 251 in the 2026-12-01 run)
# [1] "list of closest genes from coloc signals, no coding"
# [1] 225   (was 230 in the 2026-12-01 run)
# [1] "list of closest genes from non-coloc signals, no coding"
# [1] 228   (was 223 in the 2026-12-01 run)

## add the rank to the list of genes:

list_genes<-fread(paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_noFM.tsv.gz"))
list_genes<-as.data.frame(list_genes)
dim(list_genes)
# [1] 714   6   (was 715 6 in the 2026-12-01 run)

# list_genes<-fread(paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"))
# list_genes<-as.data.frame(list_genes)
# dim(list_genes)

list_genes$coloc_rank1<-0
list_genes$coloc_rank1[which(list_genes$list_genes %in% dat_colocs_rank1$gene_name)]<-1
table(list_genes$coloc_rank1)
#   0   1 
# 384 330   (was 386 329 in the 2026-12-01 run; +FAM13A, IL1R1 left)

# list of genes:
dim(list_genes)
# [1] 714   7   (was 715 7 in the 2026-12-01 run)

dim(list_genes[which( (list_genes$mr!=0 | list_genes$exonic!=0) & list_genes$coloc!=0),])
# [1] 21  7


## add the signals:
dat_all_colocs<-dat_all_colocs[,1:3]
colnames(dat_all_colocs)<-colnames(exo)
dat_all<-rbind(exo,dat_all_colocs,mr)
dim(dat_all)
# [1] 759   3   (was 782 3 in the 2026-12-01 run)

variants_by_gene <- tapply(dat_all$MarkerName, dat_all$gene, function(x) paste(unique(x), collapse=";"))
list_genes$independent_index_variants <- variants_by_gene[list_genes$list_genes]

# genes nominated by more than one signal:
dim(list_genes[grep(";",list_genes$independent_index_variants),])
# [1] 19  8   (was 40 8 in the 2026-12-01 run)
list_genes[grep(";",list_genes$independent_index_variants),]
#          list_genes mr exonic coloc coloc_eqtl coloc_pqtl coloc_rank1   <- 2026-12-02 (route 2 fix): 19 genes (was 40)
# 16            ADCY7  0      1     1          1          0           1
# 53          BCL2L11  0      0     1          1          0           1
# 72            CARD9  0      1     1          1          1           1 ####
# 93             CD28  1      0     1          1          0           1
# 147            DOK2  0      1     0          0          0           0
# 222 ENSG00000272449  0      0     1          1          0           0
# 272           FOXO1  0      0     1          1          0           1
# 316           IFIH1  0      1     0          0          0           0
# 330          IL10RA  0      1     0          0          0           0
# 334           IL23R  0      1     1          0          1           1 ####
# 350            IRF8  0      0     1          1          0           1
# 432            MST1  0      1     1          1          0           0 ####
# 449            NCR1  1      0     0          0          0           0
# 454            NEU4  0      0     1          1          0           1
# 461            NOD2  0      1     0          0          0           0
# 487           PDCD1  1      0     1          1          0           1 ####
# 506           PLCG2  0      1     0          0          0           0
# 632           TIMD4  1      0     1          1          1           1 ####
# 672            TYK2  0      1     0          0          0           0
# The 21 genes no longer listed had a second signal only through a false route 2 link (half-condition bug, fixed
# 2026-12-02): ABTB2, ASCL2, ATL3, C11orf21, CD244, CD81, DCBLD1, EHF, ENSG00000272432, ETS1, GPRIN3, ITLN1, LINC00266-1,
# MACO1, PLAAT3, PVT1, RHD, STK10, TMEM50A, TSPAN32, ZFP90 (each keeps its other signal).
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#



## MR effect cis or trans: MR genes are linked to a signal when one of their (genome-wide) GSMR
## instruments is in LD (r2>=0.6) with the GWAS index variant (see step_45). The link is "cis" if the
## index variant is within 1 Mb of the gene TSS, "trans" otherwise; a gene is "cis" if any of its links is
gtf<-rtracklayer::import(paste(path_gwas,'post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz',sep=""))
gtf<-as.data.frame(gtf[gtf$type=="gene"])
tss<-data.frame(gene=gtf$gene_name,gene_chr=as.character(gtf$seqnames),tss=ifelse(gtf$strand=="+",gtf$start,gtf$end))
tss<-tss[!duplicated(tss$gene),]
rm(gtf)

mr_cis<-as.data.frame(merge(mr,tss,by="gene",all.x=T))
mr_cis$signal_chr<-sub(":.*","",mr_cis$MarkerName)
mr_cis$signal_pos<-as.numeric(sapply(strsplit(mr_cis$MarkerName,":"),"[",2))
mr_cis$cis<-!is.na(mr_cis$gene_chr) & mr_cis$signal_chr==mr_cis$gene_chr & abs(mr_cis$signal_pos-mr_cis$tss)<=1e6
mr_cis[,c("gene","MarkerName","phenotype","gene_chr","tss","cis")]

list_genes$mr_effect<-NA_character_
list_genes$mr_effect[which(list_genes$mr==1)]<-ifelse(list_genes$list_genes[which(list_genes$mr==1)] %in% mr_cis$gene[mr_cis$cis],"cis","trans")
# genes without a TSS in gencode stay NA rather than being called trans
list_genes$mr_effect[which(list_genes$list_genes %in% mr_cis$gene[is.na(mr_cis$gene_chr)] & !list_genes$list_genes %in% mr_cis$gene[mr_cis$cis])]<-NA

table(list_genes$mr,list_genes$mr_effect,useNA="ifany")
#     trans <NA>
#   0      0  696   (was 697 in the 2026-12-01 run)
#   1    18    0

# (expected: all 23 MR instrument-signal links are trans, checked in step_45 output)
rm(tss,mr_cis)

fwrite(list_genes,paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM.tsv.gz"),col.names=T,row.names=F,quote=F,sep="\t")


q("no")

################################################################################################################################

path_gwas="/path/to/ibdgwas/IIBDGC/"

number_of_permutation=1000000
MEM=20000

tests=("genes_coloc" "genes_coloc_rank1" "genes_closest" "genes_closest_coloc_signals" "genes_closest_no_coloc_signals" "genes_coloc_mr_exo" "genes_coloc_rank1_mr_exo" "genes_closest_no_coding" "genes_coloc_rank1_no_coding" "genes_coloc_no_coding" "genes_closest_no_coloc_signals_no_coding" "genes_closest_coloc_signals_no_coding" "genes_coloc_not_rank1" "genes_coloc_rank1_multigene" "genes_coloc_sole" "genes_coloc_tied" "genes_coloc_ranked_top" "genes_coloc_ranked_all" "genes_coloc_ranked_top_gap_ge1" "genes_coloc_ranked_top_gap_lt1" "genes_coloc_sole_tied")


pheno=(ibd cd uc)


for ph in ${pheno[@]}
do
echo ${ph} && \
for test in ${tests[@]}
do
echo ${test} && wc -l ${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/test/${test}_${ph}
done
done


# without NOD2

for ph in ${pheno[@]}
do
for test in ${tests[@]}
do
bsub -J"permut" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
-e ${path_gwas}post_imputation/2022/log/test_heritability_${test}_${ph}_nod2_exclussion_list_stderr \
-o ${path_gwas}post_imputation/2022/log/test_heritability_${test}_${ph}_nod2_exclussion_list_stdout \
"Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/burden_heritability_enrichment_no_filter_with_exclussion_list.R \
${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/test/${test}_${ph} \
${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/test/${test}_${ph}_nod2_exclussion_list_output \
${number_of_permutation} \
${ph} \
${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/test/nod2_exclussion_list > \
${path_gwas}post_imputation/2022/log/burden_heritability_enrichment_${test}_${ph}_nod2_exclussion_list.Rout"
done
done

# CONTINUE HERE

for ph in ${pheno[@]}
do
echo ${ph} && for test in ${tests[@]}
do
echo ${test} && \
tail -50 ${path_gwas}post_imputation/2022/log/test_heritability_${test}_${ph}_nod2_exclussion_list_stdout | grep "Successfully"
done
done

for ph in ${pheno[@]}
do
for test in ${tests[@]}
do
ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/test/${test}_${ph}_nod2_exclussion_list_output
done
done

# plot the gene-set tests (Extended Data Fig. 5) with
# ~/git/IIBDGC_GWAS/scripts/other/plot_comparisons_mean_burden_heritability_and_coloc_ranks_noFM.R

# 2026-11-10: re-draw only the two gene-set figures (Supplementary_Figure_burden_heritability_tissue_zscore_allgenes_rank.png
# without old panel e, and Supplementary_Figure_burden_heritability_coloc_signal_types.png with the new panel titles),
# without the rest of the plot script above (pooled score export, all other gene sets). Needs the module with ggpubr
# (# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=16000
bsub -J"replot_burden_sets" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
-e ${path_gwas}post_imputation/2022/log/replot_burden_heritability_gene_set_figures_stderr \
-o ${path_gwas}post_imputation/2022/log/replot_burden_heritability_gene_set_figures_stdout \
"Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/replot_burden_heritability_coloc_signal_types.R > \
${path_gwas}post_imputation/2022/log/replot_burden_heritability_gene_set_figures.Rout"


# 2026-11-04: high-priority gene (coloc rank 1 / exonic / MR) vs closest gene, paired within signal. The gene-set
# tests above compare each set with random nearby genes, not the sets with each other; this asks, at signals where the
# two disagree, which of the two genes has the higher burden r2 (sign test on the discordant signals is the main
# result; NOD2 excluded). Reads the same inputs as section 1 (final tables, coloc matrices, burden references) and
# rebuilds the per-signal genes itself, so it does not need the R session above.
# Writes ~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_burden_heritability_high_priority_vs_closest_tests.tsv
#        and ..._per_signal.tsv.gz

# singularity exec iibdgc_postprocess_10_singularity.sif
MEM=8000
bsub -J"hp_vs_closest" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
-e ${path_gwas}post_imputation/2022/log/test_burden_heritability_high_priority_vs_closest_gene_stderr \
-o ${path_gwas}post_imputation/2022/log/test_burden_heritability_high_priority_vs_closest_gene_stdout \
"Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/test_burden_heritability_high_priority_vs_closest_gene.R > \
${path_gwas}post_imputation/2022/log/test_burden_heritability_high_priority_vs_closest_gene.Rout"

# check:
grep "Successfully" ${path_gwas}post_imputation/2022/log/test_burden_heritability_high_priority_vs_closest_gene_stdout
grep -A12 "^ *pheno *signals" ${path_gwas}post_imputation/2022/log/test_burden_heritability_high_priority_vs_closest_gene.Rout
# (run 2026-11-04) discordant signals (closest gene not a high-priority gene); same = 133 / 113 / 107 signals
#   pheno  n  hp_higher closest_higher  p_sign  p_wilcoxon  p_signflip  mean_r2_hp  mean_r2_closest
#   ibd  122         62             60    0.93        0.68        0.46     2.94e-06         3.82e-06
#   cd    98         52             46    0.61        0.38        0.56     3.26e-06         4.23e-06
#   uc   103         59             44    0.17        0.56        0.47     2.64e-06         3.09e-06
# -> no difference: where the two disagree, the high-priority and the closest gene are equally likely to have the
#    higher burden r2 (51% / 53% / 57%); the closest gene's higher mean is driven by a few signals (TNFRSF6B, SBNO2,
#    CXCR2, ...) - without the 5 largest |d| per phenotype the mean difference is ~0
# 2026-11-04: section 2 of the same script adds the gold-standard comparison (monogenic IBD genes, IBD drug targets
# phase >= 3, IBD-PID panel): resubmit the bsub above (section 1 is rerun too, same seed, same result). Also writes
#   Source_data_gold_standard_high_priority_vs_closest_tests.tsv and ..._per_signal.tsv.gz
grep -A28 "gold_standard *subset" ${path_gwas}post_imputation/2022/log/test_burden_heritability_high_priority_vs_closest_gene.Rout





####################################################################################
####################################################################################

# 2.-  USE OTAR TO LABEL :

MEM=15000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R

library(data.table)
library(rtracklayer)
library(stringr)
library(arrow)

rm(list=ls())

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

list_genes<-fread(paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM.tsv.gz"))
list_genes<-as.data.frame(list_genes)


dir_list_files<-"/path/to/ibdgwas/IIBDGC/resources/otar/26.03/"

disease<-read_parquet(paste0(dir_list_files,"disease/disease.parquet"))

(disease[grep("bowel disease|Crohn|ulcerative colitis",disease$name),"name"])
#  [1] "Crohn jejunoileitis"                                                              
#  [2] "Crohn ileitis"                                                                    
#  [3] "gastroduodenal Crohn disease"                                                     
#  [4] "inflammatory bowel disease 1"                                                     
#  [5] "inflammatory bowel disease 5"                                                     
#  [6] "inflammatory bowel disease 10"                                                    
#  [7] "inflammatory bowel disease 13"                                                    
#  [8] "inflammatory bowel disease 14"                                                    
#  [9] "inflammatory bowel disease 17"                                                    
# [10] "inflammatory bowel disease 19"                                                    
# [11] "inflammatory bowel disease 25"                                                    
# [12] "inflammatory skin and bowel disease, neonatal, 2"                                 
# [13] "IL10-related early-onset inflammatory bowel disease"                              
# [14] "neonatal inflammatory skin and bowel disease"                                     
# [15] "Crohn jejunitis"                                                                  
# [16] "Crohn disease of the esophagus"                                                   
# [17] "inflammatory bowel disease (infantile ulcerative colitis) 31, autosomal recessive"
# [18] "inflammatory bowel disease 30"                                                    
# [19] "inflammatory bowel disease 29"                                                    
# [20] "Crohn's disease"                                                                  
# [21] "ulcerative colitis"                                                               
# [22] "inflammatory bowel disease"                                                       
# [23] "Crohn's colitis"                                                                  
# [24] "oral Crohn's disease"                                                             
# [25] "perianal Crohn's disease"                                                         
# [26] "small bowel Crohn's disease"                                                      
# [27] "inflammatory bowel disease, immunodeficiency, and encephalopathy"                 
# [28] "Autosomal recessive early-onset inflammatory bowel disease"

map_disease_ids<-disease[grep("bowel disease|Crohn|ulcerative colitis",disease$name),c("name","id")]
dim(map_disease_ids)
# [1] 28  2


read_otar_parquets <- function(subdir, disease_ids) {
    list_files <- setdiff(list.files(paste0(dir_list_files, subdir)), "_SUCCESS")
    rbindlist(lapply(list_files, function(f) {
        tmp <- read_parquet(paste0(dir_list_files, subdir, f))
        tmp[tmp$diseaseId %in% disease_ids, ]
    }))
}

distar <- read_otar_parquets("association_overall_direct/", map_disease_ids$id)

dim(distar)
# [1] 23532     8


# merge with gene ID:
gtf<-rtracklayer::import(paste(path_gwas,'post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz',sep=""))
gene<-as.data.frame(gtf)
gene<-gene[,c("gene_id","gene_name")]
gene<-gene[!duplicated(gene),]
rm(gtf)

gene$targetId<-gsub("\\.[0-9]{1,2}","",gene$gene_id)

distar<-merge(distar,gene,by="targetId",all.x=T)
dim(distar)
# [1] 23532     10

head(distar[duplicated(distar$targetId),])

# when duplicated entrances, retain the one with the larger score:
distar<-distar[order(distar$associationScore,decreasing=T),]
distar<-distar[!duplicated(distar$gene_name),]

list_genes$otar_evidence<-0
list_genes$otar_evidence[which(list_genes$list_genes %in% distar$gene_name)]<-1

table(list_genes$otar_evidence)
#   0   1 
# 226 488   (was 226 489 in the 2026-12-01 run)

table(list_genes$otar_evidence,list_genes$coloc_rank1)
#       0   1
#   0 138  88   (was 124 85)
#   1 246 242   (was 248 241 in the 2026-12-01 run)

rm(distar)

################################################
# evaluate genetic support

distar <- read_otar_parquets("association_by_datasource_direct/", map_disease_ids$id)

dim(distar)
# [1] 28809     8

# OLD CATEGORIES
# table(distar$datatypeId)
#     #    animal_model genetic_association  genetic_literature          known_drug 
#     #            2454                2745                  55                 435 
#     #      literature      rna_expression    somatic_mutation 
#     #           13161                9672                  86 

table(distar$aggregationValue)

#  cancer_gene_census             clingen clinical_precedence           europepmc 
#                  85                   7                 361               13403 
#                 eva         eva_somatic    expression_atlas         gene_burden 
#                  36                   1                9672                   7 
#      gene2phenotype    genomics_england  gwas_credible_sets                impc 
#                   3                  31                2718                2454 
#            orphanet  uniprot_literature    uniprot_variants 
#                   8                  15                   8 

distar<-merge(distar,gene,by="targetId",all.x=T)
dim(distar)
# [1] 28809     10   (was 28608)

# distar<-distar[which(distar$datatypeId=="genetic_association"),]
# dim(distar)
# # [1] 2745    8

distar<-distar[which(distar$aggregationValue %in% c("genomics_england","gwas_credible_sets","clingen","gene_burden")),]
dim(distar)
# [1] 2763   10

list_genes$otar_evidence_genetic_association<-0
list_genes$otar_evidence_genetic_association[which(list_genes$list_genes %in% distar$gene_name)]<-1


table(list_genes$otar_evidence_genetic_association)
#   0   1 
# 422 292   (was 422 293 in the 2026-12-01 run)

table(list_genes$otar_evidence_genetic_association,list_genes$coloc_rank1)
#       0   1
#   0 235 187   (was 208 185)
#   1 149 143   (was 151 142 in the 2026-12-01 run)

dim(list_genes[which(list_genes$otar_evidence_genetic_association==0 & (list_genes$coloc_rank1==1 | list_genes$exonic==1 | list_genes$mr==1)),])
# [1] 209   11   (was 207 x 10)


# no otar evidence and high priority evidence
tmp0<-list_genes[which(list_genes$otar_evidence_genetic_association==1),]
dim(tmp0)
# [1] 292   11   (was 293 in the 2026-12-01 run)

tmp1<-list_genes[which(list_genes$otar_evidence_genetic_association==0 & (list_genes$coloc_rank1==1
 | list_genes$exonic==1 | list_genes$mr==1)),]
dim(tmp1)
# [1] 209   11   (was 207 x 10)

tmp2<-list_genes[which(list_genes$otar_evidence_genetic_association==0 & (list_genes$coloc_rank1==0
 & list_genes$exonic==0 & list_genes$mr==0)),]
dim(tmp2)
# [1] 213   11   (was 186 x 10)

vec<-c(tmp0$list_genes,tmp1$list_genes,tmp2$list_genes)

table(tmp1$otar_evidence)
#   0   1 
#  92 117   (was 89 118)
table(tmp2$otar_evidence)
#   0   1 
# 134  79   (was 120 66)

# among genes without OTAR genetic association evidence, are high priority genes (tmp1) more
# often supported by any other OTAR evidence than the rest (tmp2)? 2x2 table built from the data:
tab<-rbind(high_priority=c(sum(tmp1$otar_evidence==1),sum(tmp1$otar_evidence==0)),
other=c(sum(tmp2$otar_evidence==1),sum(tmp2$otar_evidence==0)))
colnames(tab)<-c("otar_evidence_1","otar_evidence_0")
tab
#               otar_evidence_1 otar_evidence_0
# high_priority             117              92   (was 118 / 89)
# other                      79             134   (was 66 / 120)

chisq.test(tab)
#         Pearson's Chi-squared test with Yates' continuity correction
# data:  tab
# X-squared = 14.386, df = 1, p-value = 0.0001489   (was 17.37, 3.077e-05)

fisher.test(tab)
#         Fisher's Exact Test for Count Data

# data:  tab
# p-value = 0.0001352   (was 2.105e-05)
# alternative hypothesis: true odds ratio is not equal to 1
# 95 percent confidence interval:
#  1.433994 3.246859   (was 1.572242 3.699990)
# sample estimates:
# odds ratio 
#   2.153109   (was 2.405071)

# OR = A*D/(B*C)
(tab[1,1]*tab[2,2])/(tab[1,2]*tab[2,1])
# [1] 2.157127   (was 2.410623)

rm(distar)

################################################
# evaluate genetic support
# reload again to keep track of the source of the evidence:


distar <- read_otar_parquets("association_by_datasource_direct/", map_disease_ids$id)

distar<-merge(distar,gene,by="targetId",all.x=T)
dim(distar)
# [1] 28809     10


otar_source_by_gene <- tapply(distar$aggregationValue, distar$gene_name, function(x) paste(unique(x), collapse="|"))
list_genes$otar_evidence_source <- otar_source_by_gene[list_genes$list_genes]

list_genes[which(list_genes$list_genes %in% c("PDGFA","PDGFB")),]
# 2026-12-02 run, one row per gene (row gene mr exonic coloc coloc_eqtl coloc_pqtl coloc_rank1 | index variant | otar_evidence otar_evidence_genetic_association | otar_evidence_source):
# 488 PDGFA 0 0 1 1 0 1 | chr7:592301:G:A    | 1 0 | europepmc|impc
# 489 PDGFB 0 0 1 1 0 1 | chr22:39263768:C:T | 1 1 | expression_atlas|europepmc|gwas_credible_sets
# (before: rows 499 / 500, same coloc_rank1 / otar_evidence / genetic association; sources were named
#  animal_model|literature and genetic_association|rna_expression|literature in the older OTAR release)
#
#
#
#


list_genes[which(list_genes$list_genes %in% c("RGS14")),]
# 2026-12-02 run (row gene mr exonic coloc coloc_eqtl coloc_pqtl coloc_rank1 | index variant | otar_evidence otar_evidence_genetic_association | otar_evidence_source):
# 550 RGS14 0 0 1 1 0 1 | chr5:177372991:T:C | 1 1 | expression_atlas|gwas_credible_sets|europepmc
# (before: row 564, coloc_rank1 0 -> now 1 after the score fix)
#
#
#

list_genes[which(list_genes$list_genes %in% c("KPNA1")),]
# 2026-12-02 run (row gene mr exonic coloc coloc_eqtl coloc_pqtl coloc_rank1 | index variant | otar_evidence otar_evidence_genetic_association | otar_evidence_source):
# 372 KPNA1 0 0 1 1 0 1 | chr3:122386581:A:G | 1 0 | europepmc
# (before: row 375, source literature)
#

fwrite(list_genes,paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence.tsv.gz"),col.names=T,row.names=F,quote=F,sep="\t")

q("no")


###################################################################################################################

## showcase the results without NOD2, better background estimations not biased by the selection of NOD2; and the results including duplicated genes (nominated by different signals) - larger h2 and smaller pvalues; the overall results are similar otherwise



### CREATE AN UNIQUE FIGURE WITH TWO PANELS, INCLUDING THESE RESULTS AND THE RANK COMPARISON
/path/to/user/git/IIBDGC_GWAS/scripts/other/plot_comparisons_mean_burden_heritability_and_coloc_ranks_noFM.R



# 2026-12-02 ROUTE 2 FIX (tracker; checks/check_route2_half_condition_links.R, job 235609): the route 2 split (tmp2)
# tested only "GWAS local lead ~ index .y r2 >= 0.6", not "QTL lead ~ local lead r2 >= 0.6" (both are required in
# coloc_subset_results_by_ld_leads_noFM.R). A coloc kept via route 1 for one signal was thus ALSO attached to the
# signal tagged by its GWAS local lead: 23 false gene-signal-pheno links (297 coloc rows; e.g. ASCL2 / TSPAN32 / CD81
# at cd chr11:1852991). Both conditions now required. Indirect (true route 2) links are KEPT (user 2026-12-02).
# Old copy: scripts/deprecated/deprecated_step_53_combine_all_effector_gene_evidence_noFM_before_route2_fix_2026_12_02.R. Inline expected outputs updated to the post-fix run on 2026-12-02 (see the block below).


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_step53_s1.Rout + _s2.Rout (lines 39-1267 / 1390-1644)
# colocs kept after the LD rule 11,558 (unchanged); coloc genes 666 (unchanged); signals with a coloc gene 303 (was 311;
#   the log also prints 316 next to it, as in earlier runs); (signal, gene) coloc pairs 671 (was 693/694); rank-1 pairs 333
# gene list 714 (unchanged; independent_index_variants changed for 21 genes, coloc_rank1 for 1 = FAM13A)
# signals with >= 1 gene 346 (was 352); > 1 method 36, one method 310 (310/346 = 0.896). The hard-coded 347-37 / 310/347
#   arithmetic was replaced by computed values on 2026-12-02 (same lines; inline comments updated to this run)
# core (exonic | MR | coloc rank 1) 385 (was 384; + FAM13A, rank 1 at chr4:89015925 after the false GPRIN3 link went)
# MR genes 18 (3 also coloc); exonic genes 51; OTAR no genetic-association evidence 422 (209 high priority / 213 other);
#   high priority vs other OTAR Fisher OR 2.15, P 1.35e-4 (unchanged)
