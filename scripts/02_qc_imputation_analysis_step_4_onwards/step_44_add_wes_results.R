# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
############################################################################################################################
############################################################################################################################

# different versions of resutls stored here:
# /path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/exome/

# latest:

## PREVIOUSLY USED: 
# STb_Aug16_Aug27_scores_update_region.csv
# IBDexome_ASHG2025_shared_tier1_tier2 
# wes_2023_S3.csv
# sequencing_s4_81_20260424.csv
# 109_final_indep_variants_exome_gwas_tier1_tier2_annotation_notes.xlsx




# 1.- ADD THE NEW wes RESULTS FROM Ruifei:

# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(readxl)

rm(list=ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_final <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/")
path_ld    <- paste0(path_gwas, "post_imputation/2022/analysis/conditional_analysis/eur/")
ld_prefix  <- "allarrays_chr%d_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld_with_exome"
out_file   <- paste0(path_final, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz")

all <- fread(paste0(path_final, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_pheno.tsv.gz"))
all <- as.data.frame(all)
dim(all)
# [1]  619 198


# exo<-fread("/path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/exome/IBDexome_ASHG2025_shared_tier1_tier2.txt")
# exo<-as.data.frame(exo)
# dim(exo)
# # 109
# class(exo$accept)

# var_tier2<-c("chr1:6469122:TTCC:T","chr1:6471529:C:T","chr5:172770787:C:T","chr5:172769749:A:G","chr6:111591867:G:A","chr6:111592059:C:T","chr7:99434906:G:A","chr7:99563862:G:A","chr8:81753241:TGTGA:T","chr8:81758536:G:A","chr22:31139886:G:C","chr22:31137810:G:C","chr5:132340627:C:T","chr2:241816853:C:T","chr1:2556714:A:G","chr1:155133751:A:T","chr1:160882036:A:T","chr16:28502082:A:G","chr12:40346884:A:G","chr11:61008737:C:T","chr20:63569223:G:A","chr19:1127616:G:C","chr19:1127721:G:A","chr10:73913343:T:C","chr4:3448188:A:G","chr2:97725153:C:T","chr15:67165360:A:G","chr2:213147743:T:C","chr6:159041392:C:T","chr5:40959520:C:A","chr9:5126343:G:A")
# exo$tier_exome<-"tier_1"
# exo$tier_exome[which(exo$ID %in% var_tier2)]<-"tier_2"

# table(exo$tier_exome)
# # tier_1  tier2 
# #     78     31 

# exo<-exo[which( (exo$tier_exome=="tier_1") | (exo$tier_exome=="tier_2" & exo$overall_ld_decision=="pass" & exo$accept>0.5 )),]
# dim(exo)
# # [1] 90 31

# table(exo$tier_exome)
# # tier_1 tier_2 
# #     78     12

f <- paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/exome/108_final_indep.xlsx",sep="")
exo<-read_excel(f,sheet=1)
exo <- as.data.frame(exo)
# this version of the sheet calls it best_associated_trait; the rest of the script uses Most_Associated_Trait
colnames(exo)[colnames(exo)=="best_associated_trait"] <- "Most_Associated_Trait"
exo <- exo[exo$chr != "",]
exo <- exo[!is.na(exo$chr), ]
dim(exo)
# [1] 108 16

dim(exo[which(exo$ID %in% all$MarkerName),])
# [1] 42 35

exo[which(exo$ID %in% all$MarkerName),"Gene_symbol"]
#  [1] "IL23R"    "IL23R"    "IL23R"    "PTPN22"   "SLAMF8"   "FCGR2A"  
#  [7] "ADAM17"   "GCKR"     "ARHGAP25" "IFIH1"    "CPS1"     "SLC39A8" 
# [13] "DUSP1"    "TRAF3IP2" "RCC1L"    "DOK2"     "SHARPIN"  "CARD9"   
# [19] "NXPE1"    "IL10RA"   "IL10RA"   "SH2B3"    "PTGER2"   "ADCY7"   
# [25] "NOD2"     "NOD2"     "NOD2"     "NOD2"     "NOD2"     "NOD2"    
# [31] "CARMIL2"  "PLCG2"    "CCR7"     "TYK2"     "TYK2"     "TYK2"    
# [37] "PLAUR"    "FUT2"     "IL10RB"   "MFNG"     "TSPO"     "IL17REL" 

# TRAF3IP2 JAK2 lost from prvious version - wes_2023_S3.csv
# TRAF3IP2 recovered in this last version

exo[which(!exo$ID %in% all$MarkerName),"Gene_symbol"]
#  [1] "PLEKHG5"   "PLEKHG5"   "MAP3K6"    "PTAFR"     "ATG4C"     "BTBD8"    
#  [7] "HLX"       "IFIH1"     "IFIH1"     "IFIH1"     "GPR35"     "FAM240C"  
# [13] "BSN"       "MST1"      "MST1"      "HGFAC"     "HGFAC"     "MAN2B2"   
# [19] "SLC22A4"   "DUSP1"     "ORC3"      "TRAF3IP2"  "ZC3H12D"   "PTCD1"    
# [25] "ZNF655"    "MUC12"     "CFTR"      "CFTR"      "DOK2"      "CHMP4C"   
# [31] "CHMP4C"    "RIPK2"     "SPATA31F1" "CARD9"     "CD6"       "VPS37C"   
# [37] "RELA"      "ARHGDIB"   "MUC19"     "NFE2"      "CMKLR1"    "LACC1"    
# [43] "SEL1L"     "GPR65"     "NOD2"      "NOD2"      "NOD2"      "NOD2"     
# [49] "NOD2"      "NOD2"      "NOD2"      "NOD2"      "ELMO3"     "PLCG2"    
# [55] "ARHGAP45"  "ZNF101"    "DMWD"      "ZNF831"    "TNFRSF6B"  "TNFRSF6B" 
# [61] "NRIP1"     "DNAJC28"   "PLA2G3"    "PLA2G3"    "CSF2RB"    "FAM118A" 

# previous
#  [1] "PLEKHG5"   "MAP3K6"    "PTAFR"     "ATG4C"     "BTBD8"     "IFIH1"    
#  [7] "IFIH1"     "GPR35"     "MST1"      "MST1"      "HGFAC"     "HGFAC"    
# [13] "MAN2B2"    "ORC3"      "TRAF3IP2"  "ZC3H12D"   "PTCD1"     "MUC12"    
# [19] "CFTR"      "CFTR"      "DOK2"      "CHMP4C"    "RIPK2"     "SPATA31F1"
# [25] "CARD9"     "VPS37C"    "RELA"      "ARHGDIB"   "NFE2"      "CMKLR1"   
# [31] "LACC1"     "SEL1L"     "GPR65"     "NOD2"      "NOD2"      "NOD2"     
# [37] "NOD2"      "NOD2"      "NOD2"      "NOD2"      "ELMO3"     "PLCG2"    
# [43] "ARHGAP45"  "ZNF101"    "DMWD"      "TNFRSF6B"  "TNFRSF6B"  "PLA2G3"   
# [49] "CSF2RB"    "PLEKHG5"   "DUSP1"     "ZNF655"    "CHMP4C"    "PLA2G3"   
# [55] "NOD2" 


# BORROW THE STATUS (NOVEL, KNOWN AS REPORTED BY EXOME PAPER BEFORE)
exo_tmp <- fread("/path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/metaanalysis/exome/STb_Aug16_Aug27_scores_update_region.csv")
exo_tmp$variant_status

exo <- merge(exo, exo_tmp[, c("ID", "variant_status")], by = "ID", all.x = TRUE)
table(exo$variant_status,useNA="ifany")
  #  Novel_variant Reported_variant             <NA> 
  #             36               58               14 
exo[which(is.na(exo$variant_status)),c("ID","Gene_symbol")]
#                         ID Gene_symbol
# 4       chr1:220884397:C:G         HLX
# 15     chr11:117993348:A:G      IL10RA # Reported_variant
# 21     chr12:111446804:T:C       SH2B3
# 23      chr12:40426406:G:A       MUC19
# 54      chr19:43648948:A:G       PLAUR
# 57      chr2:162267541:C:T       IFIH1
# 61      chr2:210675783:C:A        CPS1
# 63      chr2:241897212:G:C     FAM240C # Novel_variant
# 67      chr20:59254246:T:C      ZNF831
# 70      chr21:14966851:G:C       NRIP1
# 71      chr21:33268483:A:G      IL10RB
# 72 chr21:33488442:CAATTA:C     DNAJC28
# 78      chr22:45332489:G:A     FAM118A
# 79      chr22:50000765:C:T     IL17REL

# 2026-11-18 (user): fill the missing statuses here, by exonic variant ID, so every section below (lead = exonic,
# LD, fine-mapping) and every table downstream (S2, S10) gets the same status. Status = whether the coding variant
# was reported as associated with IBD before this study. CPS1:T1406N and IL17REL:G70R are NOVEL (the old hand fill
# below set them to Reported_variant against the comments; corrected the same day). FAM240C, NRIP1 and DNAJC28 are
# assigned to no signal and stay NA.
status_fill <- c("chr11:117993348:A:G" = "Reported_variant",   # IL10RA:S159G
                 "chr12:111446804:T:C" = "Reported_variant",   # SH2B3:W262R
                 "chr19:43648948:A:G"  = "Reported_variant",   # PLAUR:L317P
                 "chr21:33268483:A:G"  = "Reported_variant",   # IL10RB:K47E
                 "chr2:162267541:C:T"  = "Reported_variant",   # IFIH1:A946T
                 "chr2:210675783:C:A"  = "Novel_variant",      # CPS1:T1406N
                 "chr22:50000765:C:T"  = "Novel_variant",      # IL17REL:G70R
                 "chr12:40426406:G:A"  = "Novel_variant",      # MUC19 splice (locus known, variant novel)
                 "chr1:220884397:C:G"  = "Novel_variant",      # HLX:A387G
                 "chr20:59254246:T:C"  = "Novel_variant",      # ZNF831:S1513P (UC locus known, variant novel)
                 "chr22:45332489:G:A"  = "Novel_variant")      # FAM118A:R239H
stopifnot(all(names(status_fill) %in% exo$ID), all(is.na(exo$variant_status[match(names(status_fill), exo$ID)])))
exo$variant_status[match(names(status_fill), exo$ID)] <- status_fill
table(exo$variant_status, useNA = "ifany")
# expected: Novel_variant 42, Reported_variant 63, NA 3 (FAM240C, NRIP1, DNAJC28)


list_ids<-c(all$MarkerName,exo$ID)
length(list_ids)
# [1] 728
list_ids<-list_ids[!duplicated(list_ids)]
length(list_ids)
# [1] 686

fwrite(data.table(list_ids), paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld_with_exome_data.tsv"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# # # #############################################################################

# path_gwas=/path/to/ibdgwas/IIBDGC/
# ph=ibd

# # note this will creat hardcalls, and those will be used for ld estimation, all variants good imputation, it should not be biased...

# MEM=2000
# for chr in {1..22} 
# do
# bsub -J"cojo_i" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
# -o ${path_gwas}post_imputation/2022/log/cojo_eur_${ph}_${chr}_ld1_final_model_stdout \
# -e ${path_gwas}post_imputation/2022/log/cojo_eur_${ph}_${chr}_ld1_final_model_stderr \
# "/path/to/software/username/./plink2 \
# --bfile ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr${chr}_subset_included_in_${ph}_analysis \
# --extract ${path_gwas}post_imputation/2022/analysis/metaanalysis/forward_regression/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld_with_exome_data.tsv \
# --make-bed --out ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr${chr}_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld_with_exome"
# done

# for chr in {1..22} 
# do
# echo ${chr} && tail -50 ${path_gwas}post_imputation/2022/log/cojo_eur_${ph}_${chr}_ld1_final_model_stdout | grep "Successfully"
# done

# for chr in {1..22} 
# do
# bsub -J"cojo_i" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
# -o ${path_gwas}post_imputation/2022/log/cojo_eur_${ph}_${chr}_ld2_final_model_stdout \
# -e ${path_gwas}post_imputation/2022/log/cojo_eur_${ph}_${chr}_ld2_final_model_stderr \
# "/path/to/software/username/plink_linux_x86_64_20181202/./plink \
# --bfile ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr${chr}_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld_with_exome \
# --r2 --ld-window-kb '1000000000' --ld-window '1000000000' --ld-window-r2 '0' --out ${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr${chr}_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld_with_exome"
# done

# for chr in {1..22} 
# do
# echo ${chr} && tail -50 ${path_gwas}post_imputation/2022/log/cojo_eur_${ph}_${chr}_ld2_final_model_stdout | grep "Successfully"
# done

# ######################################################################
# add those where the lead is the coding variant:

exo_same_index<-exo[which(exo$ID %in% all$MarkerName),]
dim(exo_same_index)
# [1] 42 39

all$exonic_variant_in_ld <- NA_character_
all$exonic_variant_in_ld_gene_aac <- NA_character_
all$exonic_variant_in_ld_status <- NA_character_
all$exonic_variant_in_ld_associated_phenotype <- NA_character_

idx <- match(exo_same_index$ID, all$MarkerName)
valid <- !is.na(idx)
all$exonic_variant_in_ld[idx[valid]]                     <- paste(exo_same_index$ID[valid], exo_same_index$ID[valid], 1, sep = "|")
all$exonic_variant_in_ld_gene_aac[idx[valid]]            <- paste(exo_same_index$Gene_symbol[valid], exo_same_index$AAC[valid], sep = ":")
all$exonic_variant_in_ld_status[idx[valid]]              <- exo_same_index$variant_status[valid]
all$exonic_variant_in_ld_associated_phenotype[idx[valid]] <- exo_same_index$Most_Associated_Trait[valid]

all[!is.na(all$exonic_variant_in_ld),c("exonic_variant_in_ld_gene_aac","exonic_variant_in_ld_status")]
#     exonic_variant_in_ld_gene_aac exonic_variant_in_ld_status
# 2                    PTPN22:W620R            Reported_variant
# 13                    SLAMF8:G99S            Reported_variant
# 17                   FCGR2A:H167R            Reported_variant
# 64                    IL23R:G149R            Reported_variant
# 67                    IL23R:V362I            Reported_variant
# 68                    IL23R:R381Q            Reported_variant
# 111                   NXPE1:G353R            Reported_variant
# 112                  IL10RA:S159G                        <NA> <-Reported_variant
# 113                  IL10RA:P295L            Reported_variant
# 138                   SH2B3:W262R                        <NA> <-Reported_variant
# 178                   PTGER2:C83G               Novel_variant
# 215                   ADCY7:D439E            Reported_variant
# 220                    NOD2:S431L            Reported_variant
# 221                    NOD2:R702W            Reported_variant
# 222                    NOD2:R703C            Reported_variant
# 223                    NOD2:A755V            Reported_variant
# 224                    NOD2:G908R            Reported_variant
# 225                        NOD2:.            Reported_variant
# 228                 CARMIL2:V181M            Reported_variant
# 239                   PLCG2:R268W            Reported_variant
# 252                      CCR7:M7V            Reported_variant
# 283                   TYK2:P1104A            Reported_variant
# 284                    TYK2:A928V            Reported_variant
# 285                    TYK2:I684S            Reported_variant
# 299                   PLAUR:L317P                        <NA> <-Reported_variant
# 304                        FUT2:.            Reported_variant
# 325                   IFIH1:I923V            Reported_variant
# 337                   CPS1:T1406N                        <NA> <-Novel_variant
# 354                    GCKR:L446P            Reported_variant
# 361                    ARHGAP25:.            Reported_variant
# 363                      ADAM17:.            Reported_variant
# 390                   IL10RB:K47E                        <NA> <-Reported_variant
# 403           MFNG:MFNG:Arg302Cys            Reported_variant
# 407           TSPO:TSPO:Thr147Ala            Reported_variant
# 409                  IL17REL:G70R                        <NA> <-Novel_variant
# 439                 SLC39A8:A391T            Reported_variant
# 479                    DUSP1:A56T               Novel_variant
# 498                 TRAF3IP2:D19N            Reported_variant
# 565                    RCC1L:G30R            Reported_variant
# 580                  SHARPIN:S17F            Reported_variant
# 582                    DOK2:P274L            Reported_variant
# 601                       CARD9:.            Reported_variant

# status missing from the exome status file: fill it in (previously this overwrote exonic_variant_in_ld by mistake)
all$exonic_variant_in_ld_status[which(all$exonic_variant_in_ld_gene_aac %in% c("IL10RA:S159G","SH2B3:W262R","PLAUR:L317P","IL10RB:K47E"))]<-"Reported_variant"
# 2026-11-18: CPS1 and IL17REL are Novel_variant (user); these two lines are now redundant with status_fill above
all$exonic_variant_in_ld_status[which(all$exonic_variant_in_ld_gene_aac %in% c("CPS1:T1406N","IL17REL:G70R"))]<-"Novel_variant"

dim(all[which(!is.na(all$exonic_variant_in_ld)),])
# [1]  42 200


###########################################################
# Recover additional variants (if they are in LD)

ld <- rbindlist(lapply(1:22, function(chr) {
  f <- sprintf("%s%s.ld", path_ld, sprintf(ld_prefix, chr))
  tmp <- fread(f)
  tmp[tmp$R2 >= 0.6, ]
}))

dim(ld)
# [1] 32  7

ld1<-ld[which(ld$SNP_A %in% exo$ID),c("SNP_A","SNP_B","R2")]
ld2<-ld[which(ld$SNP_B %in% exo$ID),c("SNP_B","SNP_A","R2")]

colnames(ld1)<-c("SNP_exome","SNP","R2")
colnames(ld2)<-c("SNP_exome","SNP","R2")

ld<-rbind(ld1,ld2)
dim(ld)
# [1] 40  3

ld<-ld[which(ld$SNP %in% all$MarkerName),]
dim(ld)
# [1] 27    3

# An index lead can be in LD with several exonic variants (and can also be an exonic variant
# itself, assigned above). Instead of letting later rows overwrite earlier ones, keep one row
# per lead and list all its exonic variants separated by ";", ordered by R2 (the lead's own
# exonic variant first). The four exonic columns stay aligned entry by entry.
# data.table() silently drops NULL columns, so check every column used below exists
stopifnot(all(c("ID", "Gene_symbol", "AAC", "variant_status", "Most_Associated_Trait") %in% colnames(exo)),
          all(c("SNP_exome", "SNP", "R2") %in% colnames(ld)))

idx <- match(ld$SNP, all$MarkerName)
valid <- !is.na(idx)
exo_sub <- exo[match(ld$SNP_exome[valid], exo$ID), ]

ex_new <- data.table(row_i     = idx[valid],
                     variant   = paste(ld$SNP_exome[valid], ld$SNP[valid], ld$R2[valid], sep = "|"),
                     gene_aac  = paste(exo_sub$Gene_symbol, exo_sub$AAC, sep = ":"),
                     status    = exo_sub$variant_status,
                     phenotype = exo_sub$Most_Associated_Trait,
                     R2        = ld$R2[valid])

prev_i <- which(!is.na(all$exonic_variant_in_ld))
ex_prev <- data.table(row_i     = prev_i,
                      variant   = all$exonic_variant_in_ld[prev_i],
                      gene_aac  = all$exonic_variant_in_ld_gene_aac[prev_i],
                      status    = all$exonic_variant_in_ld_status[prev_i],
                      phenotype = all$exonic_variant_in_ld_associated_phenotype[prev_i],
                      R2        = 1)

ex_all <- rbind(ex_prev, ex_new)
ex_all <- unique(ex_all, by = c("row_i", "variant"))
setorder(ex_all, row_i, -R2)

collapse_multi <- function(x) if (all(is.na(x))) NA_character_ else paste(x, collapse = ";")
ex_all <- ex_all[, .(variant   = collapse_multi(variant),
                     gene_aac  = collapse_multi(gene_aac),
                     status    = collapse_multi(status),
                     phenotype = collapse_multi(phenotype),
                     n_exonic  = .N), by = row_i]

all$exonic_variant_in_ld[ex_all$row_i]                      <- ex_all$variant
all$exonic_variant_in_ld_gene_aac[ex_all$row_i]             <- ex_all$gene_aac
all$exonic_variant_in_ld_status[ex_all$row_i]               <- ex_all$status
all$exonic_variant_in_ld_associated_phenotype[ex_all$row_i] <- ex_all$phenotype

dim(all)
# index leads with more than one exonic variant
table(ex_all$n_exonic)
all[ex_all$row_i[ex_all$n_exonic > 1], c("MarkerName", "exonic_variant_in_ld_gene_aac", "exonic_variant_in_ld_status")]

all[!is.na(all$exonic_variant_in_ld),c("exonic_variant_in_ld_gene_aac","exonic_variant_in_ld_status")]
#     exonic_variant_in_ld_gene_aac       exonic_variant_in_ld_status
# 2                    PTPN22:W620R                  Reported_variant
# 13                    SLAMF8:G99S                  Reported_variant
# 17                   FCGR2A:H167R                  Reported_variant
# 45                      HLX:A387G                              <NA>
# 60        PLEKHG5:A414T;PLEKHG5:.       Novel_variant;Novel_variant
# 64                    IL23R:G149R                  Reported_variant
# 67                    IL23R:V362I                  Reported_variant
# 68                    IL23R:R381Q                  Reported_variant
# 111                   NXPE1:G353R                  Reported_variant
# 112                  IL10RA:S159G                              <NA>
# 113                  IL10RA:P295L                  Reported_variant
# 138                   SH2B3:W262R                              <NA>
# 146                       MUC19:.                              <NA>
# 167                   LACC1:I254V                  Reported_variant
# 178                   PTGER2:C83G                     Novel_variant
# 185                   GPR65:I231L                  Reported_variant
# 215                   ADCY7:D439E                  Reported_variant
# 220         NOD2:S431L;NOD2:V793M Reported_variant;Reported_variant
# 221                    NOD2:R702W                  Reported_variant
# 222                    NOD2:R703C                  Reported_variant
# 223                    NOD2:A755V                  Reported_variant
# 224                    NOD2:G908R                  Reported_variant
# 225                        NOD2:.                  Reported_variant
# 228                 CARMIL2:V181M                  Reported_variant
# 238                   PLCG2:H244R                  Reported_variant
# 239                   PLCG2:R268W                  Reported_variant
# 252                      CCR7:M7V                  Reported_variant
# 283                   TYK2:P1104A                  Reported_variant
# 284                    TYK2:A928V                  Reported_variant
# 285                    TYK2:I684S                  Reported_variant
# 299                   PLAUR:L317P                              <NA>
# 304                        FUT2:.                  Reported_variant
# 324                   IFIH1:A946T                              <NA>
# 325                   IFIH1:I923V                  Reported_variant
# 327                       IFIH1:.                     Novel_variant
# 337                   CPS1:T1406N                              <NA>
# 348                   GPR35:T108M                  Reported_variant
# 354                    GCKR:L446P                  Reported_variant
# 361                    ARHGAP25:.                  Reported_variant
# 363                      ADAM17:.                  Reported_variant
# 381                 ZNF831:S1513P                              <NA>
# 390                   IL10RB:K47E                              <NA>
# 403           MFNG:MFNG:Arg302Cys                  Reported_variant
# 407    TSPO;TTLL12:TSPO:Thr147Ala                  Reported_variant
# 408                 FAM118A:R239H                              <NA>
# 409                  IL17REL:G70R                              <NA>
# 433                        MST1:.                  Reported_variant
# 434              BSN:A741T;MST1:. Reported_variant;Reported_variant
# 439                 SLC39A8:A391T                  Reported_variant
# 461                 SLC22A4:L503F                  Reported_variant
# 479        DUSP1:A56T;DUSP1:Y187H       Novel_variant;Novel_variant
# 498   TRAF3IP2:D19N;TRAF3IP2:R83W Reported_variant;Reported_variant
# 511                 ZC3H12D:K106R                     Novel_variant
# 526                        ORC3:.                     Novel_variant
# 529          PTCD1:R113W;ZNF655:.       Novel_variant;Novel_variant
# 565                    RCC1L:G30R                  Reported_variant
# 580                  SHARPIN:S17F                  Reported_variant
# 581                    DOK2:L138S                     Novel_variant
# 582                    DOK2:P274L                  Reported_variant
# 591                   RIPK2:I259T                     Novel_variant
# 601                       CARD9:.                  Reported_variant
# 603                    CARD9:S12N                  Reported_variant
# 611              SPATA31F1:R1083S                  Reported_variant



###########################################################


###########################################################
# 2.- NEW LINE OF EVIDENCE: EXONIC VARIANTS IN THE FINE-MAPPING CREDIBLE SETS
#
# Same rationale as section 1, restricted to the exome variants (108_final_indep) that are in a SuSiE credible set
# (tier 1 EUR array data, 08_16_2025; regions kept as in step_40, reason_noCS == "."):
#   set 1: exonic credible-set variant that is an index lead (r2 = 1) or in LD with one at r2 >= 0.6
#          -> exonic_variant_in_cs* columns of `all`
#          + FORCED: HGFAC:R509H and BTBD8:V60I (index lead in the same region at r2 ~0.5) linked to their best
#            lead and flagged (gene "_forced_best_lead", exonic_variant_in_cs_link = "forced_best_lead_r2_below_0.6")
#   set 2: the remaining exonic credible-set variants -> only listed for now (with their best r2 to any index lead)
# Both sets are written to cs_exo_file. Separate line of evidence: exonic_variant_in_ld*, class_signal_final_exome
# and the step_53 exonic flag are NOT changed by this section.
#
# LD: the section 1 panel (index leads + all exome variants, full r2 matrix), so no new LD run is needed.

r2_cs       <- 0.6
path_fm     <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/fine_mapping/")
cs_exo_file <- paste0(path_final, "fine_mapping_credible_sets_with_exonic_variants_linked_to_index_variants.tsv.gz")

fm <- fread(paste0(path_fm, "tier1_EUR_array_data_fine_mapping_results_08_16_2025_list_of_variants.csv"))
fm_reg <- fread(paste0(path_fm, "fine_mapping_region_reclassification.csv"))
fm_reg[region_label == "2_229716690_230796312", region_label := "2_229716690_231482974"]
fm <- fm[region_label %in% fm_reg[reason_noCS == ".", region_label]]
fm[, region_signal := paste(region_label, CS_index, sep = "_")]
cat(sprintf("FM: %d variants, %d credible sets\n", nrow(fm), uniqueN(fm$region_signal)))
# step_40: 7221 variants, 268 credible sets

# exome variants in a credible set (exact chr:pos:ref:alt; same position with other alleles printed as a check)
exo_pos <- sub(":[^:]+:[^:]+$", "", exo$ID)
fm_pos  <- sub(":[^:]+:[^:]+$", "", fm$MarkerName)
cat(sprintf("exome variants in a credible set: %d of %d (another allele coding at the same position: %d)\n",
            sum(exo$ID %in% fm$MarkerName), nrow(exo), sum(!exo$ID %in% fm$MarkerName & exo_pos %in% fm_pos)))
exo[!exo$ID %in% fm$MarkerName & exo_pos %in% fm_pos, c("ID", "Gene_symbol")]

# one row per (credible set, exonic variant); a variant can sit in more than one credible set
cs_exo <- unique(fm[MarkerName %in% exo$ID, .(region_signal, exonic = MarkerName, exonic_is_fm_lead = lead == TRUE)])
i_exo <- match(cs_exo$exonic, exo$ID)
cs_exo[, `:=`(gene_aac  = paste(exo$Gene_symbol[i_exo], exo$AAC[i_exo], sep = ":"),
              status    = exo$variant_status[i_exo],
              phenotype = exo$Most_Associated_Trait[i_exo])]
# status filled in section 1 for the variants missing from the exome status file
# (2026-11-18: redundant with status_fill at the top; CPS1 and IL17REL are Novel_variant)
cs_exo[gene_aac %in% c("IL10RA:S159G", "SH2B3:W262R", "PLAUR:L317P", "IL10RB:K47E"), status := "Reported_variant"]
cs_exo[gene_aac %in% c("CPS1:T1406N", "IL17REL:G70R"), status := "Novel_variant"]
cat(sprintf("exonic credible-set variants: %d in %d credible sets\n", uniqueN(cs_exo$exonic), uniqueN(cs_exo$region_signal)))

# LD between the exonic credible-set variants and the index leads (section 1 panel, any r2)
leads <- all$MarkerName
ld_exo <- rbindlist(lapply(1:22, function(chr) {
  f <- sprintf("%s%s.ld", path_ld, sprintf(ld_prefix, chr))
  if (!file.exists(f)) stop("missing ", f)
  fread(f)[, .(SNP_A, SNP_B, R2)]
}))
ld_exo <- rbind(ld_exo[, .(exonic = SNP_A, lead = SNP_B, R2)], ld_exo[, .(exonic = SNP_B, lead = SNP_A, R2)])
ld_exo <- ld_exo[exonic %in% cs_exo$exonic & lead %in% leads]
# the exonic variant is the index lead itself
ld_exo <- rbind(ld_exo, data.table(exonic = intersect(cs_exo$exonic, leads), lead = intersect(cs_exo$exonic, leads), R2 = 1))
ld_exo <- ld_exo[, .(R2 = max(R2)), by = .(exonic, lead)]
cat(sprintf("exonic credible-set variants not in the section 1 LD panel: %d\n",
            sum(!unique(cs_exo$exonic) %in% c(ld_exo$exonic, leads))))

# set 1: every (exonic variant, index lead) pair at r2 >= 0.6, as in section 1
cs_long <- merge(cs_exo, ld_exo[R2 >= r2_cs], by = "exonic", allow.cartesian = TRUE)
cs_long[, row_i := match(lead, all$MarkerName)]
stopifnot(!anyNA(cs_long$row_i))
cs_long[, same_region := sub("_[0-9]+$", "", region_signal) == all$updated_region[row_i]]

cs_long[, link := "index_lead_or_r2_0.6"]

set1 <- unique(cs_long$exonic)
set2 <- setdiff(unique(cs_exo$exonic), set1)
cat(sprintf("exonic credible-set variants: set 1 (index lead or r2 >= %.1f with one) %d; set 2 (remaining) %d\n",
            r2_cs, length(set1), length(set2)))

# FORCED LINKS: set 2 variants with an index lead in the same region at r2 < 0.6, linked to that best lead and
# flagged ("_forced_best_lead" on the gene name, link = "forced_best_lead_r2_below_0.6") so the text can say how
# they were mapped. NOD2:. (16_49599118_51605296_9) is not forced: no index lead in LD with it (best r2 0.001).
forced_cs <- c("chr4:3447925:G:A",    # HGFAC:R509H, best index lead chr4:3445027:G:A (r2 0.49)
               "chr1:92088726:G:A")   # BTBD8:V60I,  best index lead chr1:92460097:G:C (r2 0.47)
stopifnot(all(forced_cs %in% set2))
best_forced <- ld_exo[exonic %in% forced_cs][order(exonic, -R2)][, .SD[1], by = exonic]
cs_forced <- merge(cs_exo[exonic %in% forced_cs], best_forced, by = "exonic", allow.cartesian = TRUE)
cs_forced[, row_i := match(lead, all$MarkerName)]
cs_forced[, same_region := sub("_[0-9]+$", "", region_signal) == all$updated_region[row_i]]
stopifnot(!anyNA(cs_forced$row_i), all(cs_forced$same_region))
cs_forced[, `:=`(gene_aac = paste0(gene_aac, "_forced_best_lead"), link = "forced_best_lead_r2_below_0.6")]
cs_forced[, .(exonic, gene_aac, region_signal, lead, R2)]
cs_long <- rbind(cs_long, cs_forced, use.names = TRUE)
set2 <- setdiff(set2, forced_cs)
cat(sprintf("after forcing: set 1 %d exonic variants (%d forced); set 2 %d\n",
            uniqueN(cs_long$exonic), length(forced_cs), length(set2)))
cat(sprintf("set 1: %d index leads; credible set in another region than the lead: %d\n",
            uniqueN(cs_long$lead), sum(!cs_long$same_region)))
cs_long[same_region == FALSE, .(lead, updated_region = all$updated_region[row_i], region_signal, exonic, R2, gene_aac)]

setorder(cs_long, row_i, -R2, exonic, region_signal)
# an exonic variant in more than one credible set (e.g. SLC22A4:L503F): one entry, credible sets joined by ","
cs_lead <- cs_long[, .(region_signal     = paste(region_signal, collapse = ","),
                       exonic_is_fm_lead = paste(exonic_is_fm_lead, collapse = ",")),
                   by = .(row_i, lead, exonic, R2, gene_aac, status, phenotype, link)]
setorder(cs_lead, row_i, -R2, exonic)
cs_col <- cs_lead[, .(variant   = paste(exonic, lead, R2, region_signal, sep = "|", collapse = ";"),
                      gene_aac  = paste(gene_aac, collapse = ";"),
                      status    = collapse_multi(status),
                      phenotype = collapse_multi(phenotype),
                      fm_lead   = paste(exonic_is_fm_lead, collapse = ";"),
                      link      = paste(link, collapse = ";")), by = row_i]

# entries aligned as in the exonic_variant_in_ld* columns; variant = exonic|index_lead|r2|region_signal
all$exonic_variant_in_cs                      <- NA_character_
all$exonic_variant_in_cs_gene_aac             <- NA_character_
all$exonic_variant_in_cs_status               <- NA_character_
all$exonic_variant_in_cs_associated_phenotype <- NA_character_
all$exonic_variant_in_cs_is_fm_lead           <- NA_character_
all$exonic_variant_in_cs_link                 <- NA_character_
all$exonic_variant_in_cs_link[cs_col$row_i]                 <- cs_col$link
all$exonic_variant_in_cs[cs_col$row_i]                      <- cs_col$variant
all$exonic_variant_in_cs_gene_aac[cs_col$row_i]             <- cs_col$gene_aac
all$exonic_variant_in_cs_status[cs_col$row_i]               <- cs_col$status
all$exonic_variant_in_cs_associated_phenotype[cs_col$row_i] <- cs_col$phenotype
all$exonic_variant_in_cs_is_fm_lead[cs_col$row_i]           <- cs_col$fm_lead

# CARRY THE FORCED LINKS THROUGH AS EXONIC EVIDENCE (user, 2026-11-13): HGFAC and BTBD8 are appended to the
# exonic_variant_in_ld* columns, which step_53 (exonic effector genes and their index variants), step 60 / S2, S10,
# the burden, pathway and Figure 1 scripts all read. exonic_variant_in_ld_assignment, aligned entry by entry with
# exonic_variant_in_ld, says how each exonic variant was assigned: "LD" (section 1, index variant or r2 >= 0.6) or
# "fine_mapping_credible_set" (forced, r2 < 0.6). The other set 1 entries are not appended: section 1 already has them.
n_ld_entries <- lengths(strsplit(all$exonic_variant_in_ld, ";", fixed = TRUE))
all$exonic_variant_in_ld_assignment <- ifelse(is.na(all$exonic_variant_in_ld), NA_character_,
                                              vapply(n_ld_entries, function(n) paste(rep("LD", n), collapse = ";"), ""))
append_entry <- function(old, new) ifelse(is.na(old), new, paste(old, new, sep = ";"))
fc <- cs_lead[link == "forced_best_lead_r2_below_0.6"]
stopifnot(nrow(fc) == length(forced_cs), !anyDuplicated(fc$exonic))
# a forced exonic variant must not already be in the LD line (it would then not be in set 2)
stopifnot(!mapply(function(v, s) !is.na(s) && v %in% sub("\\|.*", "", strsplit(s, ";", fixed = TRUE)[[1]]),
                  fc$exonic, all$exonic_variant_in_ld[fc$row_i]))
all$exonic_variant_in_ld[fc$row_i]                      <- append_entry(all$exonic_variant_in_ld[fc$row_i], paste(fc$exonic, fc$lead, fc$R2, sep = "|"))
all$exonic_variant_in_ld_gene_aac[fc$row_i]             <- append_entry(all$exonic_variant_in_ld_gene_aac[fc$row_i], sub("_forced_best_lead", "", fc$gene_aac, fixed = TRUE))
all$exonic_variant_in_ld_status[fc$row_i]               <- append_entry(all$exonic_variant_in_ld_status[fc$row_i], fc$status)
all$exonic_variant_in_ld_associated_phenotype[fc$row_i] <- append_entry(all$exonic_variant_in_ld_associated_phenotype[fc$row_i], fc$phenotype)
all$exonic_variant_in_ld_assignment[fc$row_i]           <- append_entry(all$exonic_variant_in_ld_assignment[fc$row_i], "fine_mapping_credible_set")
cat(sprintf("signals with an exonic variant (LD + fine-mapping): %d (fine-mapping only: %d)\n",
            sum(!is.na(all$exonic_variant_in_ld)), sum(all$exonic_variant_in_ld_assignment == "fine_mapping_credible_set", na.rm = TRUE)))
# expected 63 + 2 = 65
all[fc$row_i, c("MarkerName", "exonic_variant_in_ld", "exonic_variant_in_ld_gene_aac", "exonic_variant_in_ld_status",
                "exonic_variant_in_ld_assignment", "class_signal_final")]

all[!is.na(all$exonic_variant_in_cs), c("MarkerName", "exonic_variant_in_cs_gene_aac", "exonic_variant_in_cs_status",
                                        "exonic_variant_in_cs_is_fm_lead", "exonic_variant_in_cs_link", "exonic_variant_in_cs")]

# set 2: listed, with the best r2 to any index lead (below 0.6)
best <- ld_exo[exonic %in% set2][order(exonic, -R2)][, .SD[1], by = exonic]
cs_set2 <- merge(cs_exo[exonic %in% set2], best, by = "exonic", all.x = TRUE)
cs_set2[order(region_signal)]

cs_out <- rbind(cs_long[, .(set = paste0("1_", link), region_signal, exonic, gene_aac, status, phenotype,
                            exonic_is_fm_lead, index_variant = lead, R2, same_region)],
                cs_set2[, .(set = "2_remaining", region_signal, exonic, gene_aac, status, phenotype,
                            exonic_is_fm_lead, index_variant = lead, R2)], fill = TRUE)
fwrite(cs_out, cs_exo_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")


# EXOME VARIANTS NOT LINKED TO ANY SIGNAL (neither section 1 LD nor section 2): best index lead in LD, any r2
# (section 1 panel: full r2 matrix of the index leads + all exome variants, same chromosome only). Printed and written
# to unlinked_exo_file; nothing added to `all`. NA lead = no index lead on the chromosome / variant not in the panel.
unlinked_exo_file <- paste0(path_final, "exome_variants_not_linked_to_index_variants_best_ld.tsv.gz")
linked_exo <- unique(c(sub("\\|.*", "", unlist(strsplit(all$exonic_variant_in_ld[!is.na(all$exonic_variant_in_ld)], ";", fixed = TRUE))),
                       cs_long$exonic))
unlinked <- setdiff(exo$ID, linked_exo)
ld_unl <- rbindlist(lapply(1:22, function(chr) {
  f <- sprintf("%s%s.ld", path_ld, sprintf(ld_prefix, chr))
  if (!file.exists(f)) stop("missing ", f)
  fread(f)[, .(SNP_A, SNP_B, R2)]
}))
ld_unl <- rbind(ld_unl[, .(exonic = SNP_A, lead = SNP_B, R2)], ld_unl[, .(exonic = SNP_B, lead = SNP_A, R2)])[
  exonic %in% unlinked & lead %in% all$MarkerName]
best_unl <- ld_unl[order(exonic, -R2)][, .SD[1], by = exonic]
unl <- data.table(exonic = unlinked, gene = exo$Gene_symbol[match(unlinked, exo$ID)],
                  aac = exo$AAC[match(unlinked, exo$ID)], in_fm_credible_set = unlinked %in% fm$MarkerName)
unl <- merge(unl, best_unl, by = "exonic", all.x = TRUE)
pos_of <- function(x) as.numeric(sapply(strsplit(x, ":", fixed = TRUE), `[`, 2))
unl[, `:=`(lead_region = all$updated_region[match(lead, all$MarkerName)],
           distance_kb = round(abs(pos_of(exonic) - pos_of(lead)) / 1000, 1))]
setorder(unl, -R2)
cat(sprintf("exome variants not linked to any signal: %d of %d (best r2 >= 0.1: %d)\n",
            nrow(unl), nrow(exo), unl[R2 >= 0.1, .N]))
print(unl, nrows = 200)
fwrite(unl, unlinked_exo_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")


dim(all[which(!is.na(all$exonic_variant_in_ld)),])
# [1]  65 207

all$class_signal_final_exome<-all$class_signal_final

### RECLASSIFY THE SIGNALS BASED ON THE EXONIC DATA

table(all$class_signal_final,all$exonic_variant_in_ld_status)
  #                                                               Novel_variant
  # new_cojo_supervised_gw_significant_multiancestry_known_signal             0
  # new_cojo_supervised_gw_significant_multiancestry_new_signal               1
  # new_cojo_unsupervised_known_signal                                        4
  # new_cojo_unsupervised_new_signal                                          7
                                                               
  #                                                               Novel_variant;Novel_variant
  # new_cojo_supervised_gw_significant_multiancestry_known_signal                           0
  # new_cojo_supervised_gw_significant_multiancestry_new_signal                             0
  # new_cojo_unsupervised_known_signal                                                      1
  # new_cojo_unsupervised_new_signal                                                        2
                                                               
  #                                                               Reported_variant
  # new_cojo_supervised_gw_significant_multiancestry_known_signal                0
  # new_cojo_supervised_gw_significant_multiancestry_new_signal                  0
  # new_cojo_unsupervised_known_signal                                          31
  # new_cojo_unsupervised_new_signal                                            16
                                                               
  #                                                               Reported_variant;Reported_variant
  # new_cojo_supervised_gw_significant_multiancestry_known_signal                                 0
  # new_cojo_supervised_gw_significant_multiancestry_new_signal                                   0
  # new_cojo_unsupervised_known_signal                                                            3
  # new_cojo_unsupervised_new_signal                                                              0



all[which( (all$class_signal_final %in% c("new_cojo_supervised_gw_significant_multiancestry_new_signal") & 
all$exonic_variant_in_ld_status %in% c("Novel_variant","","Novel_variant;Novel_variant"))),
c("exonic_variant_in_ld_gene_aac","exonic_variant_in_ld","exonic_variant_in_ld_status")]
#     exonic_variant_in_ld_gene_aac                         exonic_variant_in_ld
# 546                        ORC3:. chr6:87657917:A:G|chr6:87705790:C:T|0.832395
#     exonic_variant_in_ld_status
# 546               Novel_variant

all$class_signal_final_exome[which(all$exonic_variant_in_ld_gene_aac %in% c("ORC3:."))]<-
paste0(all$class_signal_final[which(all$exonic_variant_in_ld_gene_aac %in% c("ORC3:."))],"_new_exonic_variant")



# RETAIN AS KNOWN

# retain as known GWAS signal

all[which( (all$class_signal_final %in% c("new_cojo_unsupervised_known_signal") & 
all$exonic_variant_in_ld_status %in% c("Novel_variant","","Novel_variant;Novel_variant"))),
c("exonic_variant_in_ld_gene_aac","exonic_variant_in_ld","exonic_variant_in_ld_status")]
#     exonic_variant_in_ld_gene_aac
# 60        PLEKHG5:A414T;PLEKHG5:.
# 591                   RIPK2:I259T
#                                                                         exonic_variant_in_ld
# 60  chr1:6471529:C:T|chr1:6459964:C:A|0.624958;chr1:6469122:TTCC:T|chr1:6459964:C:A|0.623905
# 591                                             chr8:89772751:T:C|chr8:89834754:G:A|0.658084
#     exonic_variant_in_ld_status
# 60  Novel_variant;Novel_variant
# 591               Novel_variant



# retain as novel GWAS signal/

all[which( (all$class_signal_final %in% c("new_cojo_unsupervised_new_signal") & 
all$exonic_variant_in_ld_status %in% c("Novel_variant","","Novel_variant;Novel_variant"))),
c("exonic_variant_in_ld_gene_aac","exonic_variant_in_ld","exonic_variant_in_ld_status")]
#     exonic_variant_in_ld_gene_aac
# 178                   PTGER2:C83G
# 327                       IFIH1:.
# 479        DUSP1:A56T;DUSP1:Y187H
# 511                 ZC3H12D:K106R
# 529          PTCD1:R113W;ZNF655:.
# 581                    DOK2:L138S                                         exonic_variant_in_ld
# 178                                                     chr14:52314795:T:G|chr14:52314795:T:G|1
# 327                                              chr2:162279995:C:G|chr2:162280432:A:G|0.995039
# 479       chr5:172770787:C:T|chr5:172770787:C:T|1;chr5:172769749:A:G|chr5:172770787:C:T|0.99862
# 511                                              chr6:149461959:T:C|chr6:149413099:A:G|0.938823
# 529 chr7:99434906:G:A|chr7:100021222:G:A|0.657185;chr7:99563862:G:A|chr7:100021222:G:A|0.639379
# 581                                                chr8:21911921:A:G|chr8:21853230:T:G|0.889599
#     exonic_variant_in_ld_status
# 178               Novel_variant
# 327               Novel_variant
# 479 Novel_variant;Novel_variant
# 511               Novel_variant
# 529 Novel_variant;Novel_variant
# 581               Novel_variant

all$class_signal_final_exome[which(all$exonic_variant_in_ld_gene_aac %in% c("PTGER2:C83G","IFIH1:.","DUSP1:A56T;DUSP1:Y187H","ZC3H12D:K106R","PTCD1:R113W;ZNF655:.","DOK2:L138S"))]<-
paste0(all$class_signal_final[which(all$exonic_variant_in_ld_gene_aac %in% c("PTGER2:C83G","IFIH1:.","DUSP1:A56T;DUSP1:Y187H","ZC3H12D:K106R","PTCD1:R113W;ZNF655:.","DOK2:L138S"))],"_new_exonic_variant")



all[which( (all$class_signal_final %in% c("new_cojo_unsupervised_new_signal") 
& all$exonic_variant_in_ld_status=="Reported_variant")),
c("exonic_variant_in_ld_gene_aac","exonic_variant_in_ld","exonic_variant_in_ld_status")]
#     exonic_variant_in_ld_gene_aac                          exonic_variant_in_ld
# 112                  IL10RA:S159G     chr11:117993348:A:G|chr11:117993348:A:G|1
# 113                  IL10RA:P295L     chr11:117998788:C:T|chr11:117998788:C:T|1
# 222                    NOD2:R703C       chr16:50712018:C:T|chr16:50712018:C:T|1
# 228                 CARMIL2:V181M       chr16:67646903:G:A|chr16:67646903:G:A|1
# 252                      CCR7:M7V       chr17:40558934:T:C|chr17:40558934:T:C|1
# 284                    TYK2:A928V       chr19:10354167:G:A|chr19:10354167:G:A|1
# 285                    TYK2:I684S       chr19:10359299:A:C|chr19:10359299:A:C|1
# 299                   PLAUR:L317P       chr19:43648948:A:G|chr19:43648948:A:G|1
# 324                   IFIH1:A946T chr2:162267541:C:T|chr2:162254026:A:G|0.90674
# 361                    ARHGAP25:.         chr2:68813372:G:A|chr2:68813372:G:A|1
# 363                      ADAM17:.           chr2:9521321:A:G|chr2:9521321:A:G|1
# 390                   IL10RB:K47E       chr21:33268483:A:G|chr21:33268483:A:G|1
# 403           MFNG:MFNG:Arg302Cys       chr22:37470025:G:A|chr22:37470025:G:A|1
# 407           TSPO:TSPO:Thr147Ala       chr22:43162920:A:G|chr22:43162920:A:G|1
# 565                    RCC1L:G30R         chr7:75073650:C:T|chr7:75073650:C:T|1
# 582                    DOK2:P274L         chr8:21909729:G:A|chr8:21909729:G:A|1

all$class_signal_final_exome[which(all$exonic_variant_in_ld_gene_aac %in% c("IL10RA:P295L","TYK2:I684S","DOK2:P274L","CCR7:M7V","NOD2:R703C","TYK2:A928V","NOD2:.","GPR35:T108M"))]<-
paste0(all$class_signal_final[which(all$exonic_variant_in_ld_gene_aac %in% c("IL10RA:P295L","TYK2:I684S","DOK2:P274L","CCR7:M7V","NOD2:R703C","TYK2:A928V","NOD2:.","GPR35:T108M"))],"_known_exonic_variant")

all$class_signal_final_exome[which(all$exonic_variant_in_ld_gene_aac %in% c("ARHGAP25:E254K","ADAM17:.","MFNG:MFNG:Arg302Cys","CARMIL2:V181M","IL27:L119P","NEU4:.","TSPO;TTLL12:TSPO:Thr147Ala","RCC1L:G30R"))]<-
paste0(all$class_signal_final[which(all$exonic_variant_in_ld_gene_aac %in% c("ARHGAP25:E254K","ADAM17:.","MFNG:MFNG:Arg302Cys","CARMIL2:V181M","IL27:L119P","NEU4:.","TSPO;TTLL12:TSPO:Thr147Ala","RCC1L:G30R"))],"_new_exonic_variant")


all[which( (all$class_signal_final %in% c("new_cojo_unsupervised_new_signal") 
& all$exonic_variant_in_ld_status=="Reported_variant")),
c("exonic_variant_in_ld_gene_aac","exonic_variant_in_ld","exonic_variant_in_ld_status","class_signal_final_exome")]
#     exonic_variant_in_ld_gene_aac                          exonic_variant_in_ld
# 112                  IL10RA:S159G     chr11:117993348:A:G|chr11:117993348:A:G|1
# 113                  IL10RA:P295L     chr11:117998788:C:T|chr11:117998788:C:T|1
# 222                    NOD2:R703C       chr16:50712018:C:T|chr16:50712018:C:T|1
# 228                 CARMIL2:V181M       chr16:67646903:G:A|chr16:67646903:G:A|1
# 252                      CCR7:M7V       chr17:40558934:T:C|chr17:40558934:T:C|1
# 284                    TYK2:A928V       chr19:10354167:G:A|chr19:10354167:G:A|1
# 285                    TYK2:I684S       chr19:10359299:A:C|chr19:10359299:A:C|1
# 299                   PLAUR:L317P       chr19:43648948:A:G|chr19:43648948:A:G|1
# 324                   IFIH1:A946T chr2:162267541:C:T|chr2:162254026:A:G|0.90674
# 361                    ARHGAP25:.         chr2:68813372:G:A|chr2:68813372:G:A|1
# 363                      ADAM17:.           chr2:9521321:A:G|chr2:9521321:A:G|1
# 390                   IL10RB:K47E       chr21:33268483:A:G|chr21:33268483:A:G|1
# 403           MFNG:MFNG:Arg302Cys       chr22:37470025:G:A|chr22:37470025:G:A|1
# 407           TSPO:TSPO:Thr147Ala       chr22:43162920:A:G|chr22:43162920:A:G|1
# 565                    RCC1L:G30R         chr7:75073650:C:T|chr7:75073650:C:T|1
# 582                    DOK2:P274L         chr8:21909729:G:A|chr8:21909729:G:A|1
#     exonic_variant_in_ld_status
# 112            Reported_variant
# 113            Reported_variant
# 222            Reported_variant
# 228            Reported_variant
# 252            Reported_variant
# 284            Reported_variant
# 285            Reported_variant
# 299            Reported_variant
# 324            Reported_variant
# 361            Reported_variant
# 363            Reported_variant
# 390            Reported_variant
# 403            Reported_variant
# 407            Reported_variant
# 565            Reported_variant
# 582            Reported_variant
#                                  class_signal_final_exome
# 112                      new_cojo_unsupervised_new_signal
# 113 new_cojo_unsupervised_new_signal_known_exonic_variant
# 222 new_cojo_unsupervised_new_signal_known_exonic_variant
# 228   new_cojo_unsupervised_new_signal_new_exonic_variant
# 252 new_cojo_unsupervised_new_signal_known_exonic_variant
# 284 new_cojo_unsupervised_new_signal_known_exonic_variant
# 285 new_cojo_unsupervised_new_signal_known_exonic_variant
# 299                      new_cojo_unsupervised_new_signal
# 324                      new_cojo_unsupervised_new_signal
# 361                      new_cojo_unsupervised_new_signal
# 363   new_cojo_unsupervised_new_signal_new_exonic_variant
# 390                      new_cojo_unsupervised_new_signal
# 403   new_cojo_unsupervised_new_signal_new_exonic_variant
# 407                      new_cojo_unsupervised_new_signal
# 565   new_cojo_unsupervised_new_signal_new_exonic_variant
# 582 new_cojo_unsupervised_new_signal_known_exonic_variant


# 2026-11-18 (user), after the status_fill at the top:
# - IFIH1:A946T is now Reported_variant and tags a NEW signal (chr2:162254026) -> "_known_exonic_variant", i.e. the
#   signal counts as previously reported (S2 rule; new signals 374 -> 373, known 245 -> 246)
# - CPS1:T1406N, HLX:A387G, FAM118A:R239H are Novel_variant at NEW signals -> "_new_exonic_variant" (stay new)
# Only signals whose class is a new-signal class are changed, and the resulting class must be one the downstream
# known / new lists (S2, Figure 1, ...) know, so the job stops rather than write an unknown class.
upd_known <- which(all$exonic_variant_in_ld_gene_aac %in% c("IFIH1:A946T"))
upd_new   <- which(all$exonic_variant_in_ld_gene_aac %in% c("CPS1:T1406N", "HLX:A387G", "FAM118A:R239H"))
print(all[c(upd_known, upd_new), c("MarkerName", "exonic_variant_in_ld_gene_aac", "exonic_variant_in_ld_status", "class_signal_final", "class_signal_final_exome")])
stopifnot(length(upd_known) == 1, length(upd_new) == 3,
          all$class_signal_final_exome[c(upd_known, upd_new)] == all$class_signal_final[c(upd_known, upd_new)],
          grepl("_new_signal$", all$class_signal_final[c(upd_known, upd_new)]))
all$class_signal_final_exome[upd_known] <- paste0(all$class_signal_final[upd_known], "_known_exonic_variant")
all$class_signal_final_exome[upd_new]   <- paste0(all$class_signal_final[upd_new], "_new_exonic_variant")
known_ok <- c("new_cojo_unsupervised_new_signal_known_exonic_variant")
new_ok   <- c("new_cojo_unsupervised_new_signal_new_exonic_variant",
              "new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant")
if (!all$class_signal_final_exome[upd_known] %in% known_ok || !all(all$class_signal_final_exome[upd_new] %in% new_ok))
  stop("reclassified signal has a class the downstream known/new lists do not hold: ",
       paste(all$class_signal_final_exome[c(upd_known, upd_new)], collapse = ", "), call. = FALSE)
# expected below: new_cojo_unsupervised_new_signal_known_exonic_variant 7 (was 6); new-exonic classes 14 (was 11);
# known 246 = 5 + 232 + 2 + 7, new 373


table(all$class_signal_final_exome,useNA="ifany")
#                  new_cojo_supervised_gw_significant_multiancestry_known_signal 
#                                                                              5 
#                    new_cojo_supervised_gw_significant_multiancestry_new_signal 
#                                                                             14 
# new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant 
#                                                                              1 
#                                             new_cojo_unsupervised_known_signal 
#                                                                            232 
#                        new_cojo_unsupervised_known_signal_known_exonic_variant 
#                                                                              2 
#                                               new_cojo_unsupervised_new_signal 
#                                                                            345 
#                          new_cojo_unsupervised_new_signal_known_exonic_variant 
#                                                                              7 
#                            new_cojo_unsupervised_new_signal_new_exonic_variant 
#                                                                             13 

all[which(all$class_signal_final_exome=="new_cojo_unsupervised_new_signal_known_exonic_variant"),c("exonic_variant_in_ld","exonic_variant_in_ld_gene_aac","class_signal_final_exome")]
#                              exonic_variant_in_ld exonic_variant_in_ld_gene_aac
# 113     chr11:117998788:C:T|chr11:117998788:C:T|1                  IL10RA:P295L
# 222       chr16:50712018:C:T|chr16:50712018:C:T|1                    NOD2:R703C
# 252       chr17:40558934:T:C|chr17:40558934:T:C|1                      CCR7:M7V
# 284       chr19:10354167:G:A|chr19:10354167:G:A|1                    TYK2:A928V
# 285       chr19:10359299:A:C|chr19:10359299:A:C|1                    TYK2:I684S
# 324 chr2:162267541:C:T|chr2:162254026:A:G|0.90674                   IFIH1:A946T
# 582         chr8:21909729:G:A|chr8:21909729:G:A|1                    DOK2:P274L
#                                  class_signal_final_exome
# 113 new_cojo_unsupervised_new_signal_known_exonic_variant
# 222 new_cojo_unsupervised_new_signal_known_exonic_variant
# 252 new_cojo_unsupervised_new_signal_known_exonic_variant
# 284 new_cojo_unsupervised_new_signal_known_exonic_variant
# 285 new_cojo_unsupervised_new_signal_known_exonic_variant
# 324 new_cojo_unsupervised_new_signal_known_exonic_variant
# 582 new_cojo_unsupervised_new_signal_known_exonic_variant

dim(all[which(all$class_signal_final_exome %in% c("new_cojo_unsupervised_new_signal_new_exonic_variant","new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant")),c("exonic_variant_in_ld","exonic_variant_in_ld_gene_aac","class_signal_final_exome")])
# [1] 14  3

all[which(all$class_signal_final_exome %in% c("new_cojo_unsupervised_new_signal_new_exonic_variant","new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant")),c("exonic_variant_in_ld","exonic_variant_in_ld_gene_aac","class_signal_final_exome")]
#     exonic_variant_in_ld_gene_aac
# 45                      HLX:A387G
# 178                   PTGER2:C83G
# 228                 CARMIL2:V181M
# 327                       IFIH1:.
# 337                   CPS1:T1406N
# 363                      ADAM17:.
# 403           MFNG:MFNG:Arg302Cys
# 408                 FAM118A:R239H
# 479        DUSP1:A56T;DUSP1:Y187H
# 511                 ZC3H12D:K106R
# 526                        ORC3:.
# 529          PTCD1:R113W;ZNF655:.
# 565                    RCC1L:G30R
# 581                    DOK2:L138S
                                    


# # using most associated trait as reported by Exome - no longer reported
# table(all$exonic_variant_in_ld_associated_phenotype[which(!is.na(all$exonic_variant_in_ld))],all$phenotype[which(!is.na(all$exonic_variant_in_ld))])
#   #     CD IBD_saturated IBD_unsaturated UC
#   # CD  12             7               1  0
#   # IBD  4             5              15  3
#   # UC   0             4               0  1

table(all$class_signal_final_exome,all$class_signal_final,useNA="ifany")



table(all$class_signal_final_exome,useNA="ifany")

#                  new_cojo_supervised_gw_significant_multiancestry_known_signal 
#                                                                              5 
#                    new_cojo_supervised_gw_significant_multiancestry_new_signal   # new
#                                                                             14 
# new_cojo_supervised_gw_significant_multiancestry_new_signal_new_exonic_variant   # new
#                                                                              1 
#                                             new_cojo_unsupervised_known_signal 
#                                                                            232 
#                        new_cojo_unsupervised_known_signal_known_exonic_variant 
#                                                                              2 
#                                               new_cojo_unsupervised_new_signal  # new
#                                                                            345 
#                          new_cojo_unsupervised_new_signal_known_exonic_variant 
#                                                                              7 
#                            new_cojo_unsupervised_new_signal_new_exonic_variant  # new
#                                                                             13 


# novel
14+1+345+13
# [1] 373
# known:
5+232+2+7
# [1] 246



exonic<-all[which(!is.na(all$exonic_variant_in_ld)),c("MarkerName","phenotype",
"exonic_variant_in_ld","exonic_variant_in_ld_gene_aac" ,"exonic_variant_in_ld_status" ,"class_signal_final_exome")]

dim(exonic)
# [1] 65  6

# fwrite(exonic, out_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")


dim(all[grep("new_exonic",all$class_signal_final_exome),])
# 14

fwrite(all, out_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")


# create report table for Ruifei:

f <- paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/exome/108_final_indep.xlsx",sep="")
exo<-read_excel(f,sheet=1)
exo <- as.data.frame(exo)

# full exonic table: one row per index lead x exonic variant in LD (entries separated by ";",
# variant entries formatted SNP_exome|SNP|R2, columns aligned entry by entry)
exonic_full <- exonic
exonic_long <- rbindlist(lapply(seq_len(nrow(exonic_full)), function(i) {
  data.table(row_i                       = i,
             exonic_variant_in_ld_single = strsplit(exonic_full$exonic_variant_in_ld[i], ";")[[1]],
             exonic_gene_aac_single      = strsplit(exonic_full$exonic_variant_in_ld_gene_aac[i], ";")[[1]])
}))
exonic_long$ID        <- sub("\\|.*", "", exonic_long$exonic_variant_in_ld_single)
exonic_long$R2_exonic <- as.numeric(sub(".*\\|", "", exonic_long$exonic_variant_in_ld_single))
exonic_long <- cbind(exonic_long, exonic_full[exonic_long$row_i, ])
exonic_long$row_i <- NULL
table(is.na(exonic_long$ID))

# merge with exo, keeping all exome variants and all GWAS index leads
exo_gwas <- merge(exo, exonic_long, by = "ID", all = TRUE, suffixes = c("_exome", "_gwas"))
dim(exo_gwas)
# exome variants not in LD with any GWAS index lead
table(is.na(exo_gwas$MarkerName))
# GWAS exonic entries not matched to an exome variant
exo_gwas[which(!exo_gwas$ID %in% exo$ID), c("ID", "MarkerName", "exonic_variant_in_ld_single", "exonic_gene_aac_single")]

write.table(exo_gwas,paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/exome/108_final_indep_edited.tsv",sep=""),col.names=T,row.names=F,quote=F,sep="\t")


q("no")

# plot these results using:
# /path/to/user/git/IIBDGC_GWAS/scripts/other/plot_effect_sizes_CD_vs_UC_known_new_regions_consensus_list.R
# /path/to/user/git/IIBDGC_GWAS/scripts/other/plot_figure_1.R



