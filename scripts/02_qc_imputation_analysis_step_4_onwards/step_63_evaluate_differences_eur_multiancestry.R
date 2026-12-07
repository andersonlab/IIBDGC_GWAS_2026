# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 63 - EUR vs MULTI-ANCESTRY (EUR + EAS + SAS) EFFECTS OF THE INDEPENDENT SIGNALS
###
### For the 619 independent signals (step 60's joint table):
###   - replication in SAS and EAS at 5e-8;
###   - EUR heterogeneity (METAL HetPVal) and MR-MEGA ancestry-correlated and residual heterogeneity of the
###     EUR + EAS + SAS meta-analysis, at 0.05/619;
###   - figures: EUR vs EAS and EUR vs SAS effects (independent samples; EAS alleles harmonised to the EUR A2 in
###     step 60), MR-MEGA ancestry and residual heterogeneity, and CD vs UC effects per signal class:
###       plots/paper_figures/Supplementary_Figure_effect_size_eur_multiancestry.png
###       plots/paper_figures/Supplementary_Figure_effect_size_cd_vs_uc_per_signal_class.png
###       plots/paper_figures/Supplementary_Figure_effect_size_eur_eas_and_cd_vs_uc.png   (both combined)
###   - per-study summary statistics of the heterogeneous variants, and the variants less significant in the
###     multi-ancestry meta-analysis than in EUR (plots/tmp_figures/).
### Part 2 (separate session): LD in UK Biobank WGS between the index variants and exonic variants.
###
### Each signal is read in the trait it was defined on: IBD_unsaturated -> IBD, CD -> CD, UC -> UC, and
### IBD_saturated -> whichever of CD/UC is more significant (chosen separately for the EUR and for the
### multi-ancestry columns - see the NOTE at zscore_diff).
###############################################################################################################

# LD estimated in UKBB between rare varians and GWAS index:

# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=12000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R

library(data.table)
library(ggplot2)
library(ggrepel)
library(ggpubr)

rm(list=ls())

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# LOAD THE INDEPENDENT SIGNALS - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_38_2_define_independent_signals_using_as_ref_cojo_agnostic_results.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 227 (chain B run 2026-11-19, after the step 42 re-classification); was 209 before later step 60 columns

# fail loudly on a renamed column instead of letting `$` partial-match the wrong one (or return NULL)
required_cols<-c("MarkerName","phenotype","chr",
                 unlist(lapply(c("ibd","cd","uc"),function(tr) c(
                   paste0(c("BETA_","SE_","P-value_","HetPVal_"),tr,"_eur_tier_2"),
                   paste0(c("BETA_","SE_","P-value_"),tr,"_eur_tier_2_eas_sas"),
                   paste0(c("chisq_ancestry_het_","P-value_residual_het_"),tr,"_eur_tier_2_eas_sas_mrmega"),
                   paste0(c("BETA_","SE_","P-value_"),tr,"_eas"),
                   paste0(c("BETA_","SE_","P-value_"),tr,"_sas")))))
missing_cols<-setdiff(required_cols,colnames(all))
if(length(missing_cols)) stop("joint table lacks: ",paste(missing_cols,collapse=", "))

pval_threshold<-0.05/nrow(all)
pval_threshold
# [1] 8.077544e-05 - P-value threshold


#########################################################################################

## get numbers replicated in SAS:

class(all$"P-value_ibd_sas")
class(all$"P-value_cd_sas")
class(all$"P-value_uc_sas")

dim(all[which(all$"P-value_ibd_sas"<5E-8 | all$"P-value_cd_sas"<5E-8 | all$"P-value_uc_sas"<5E-8 ),])
# [1]   0 227

all[which(all$"P-value_ibd_sas"<5E-8 | all$"P-value_cd_sas"<5E-8 | all$"P-value_uc_sas"<5E-8),c("MarkerName","phenotype",
"BETA_cd_eur_tier_2","BETA_uc_eur_tier_2",
"BETA_cd_sas","P-value_cd_sas","BETA_uc_sas","P-value_uc_sas")]
#

#########################################################################################

## get numbers replicated in EAS:


class(all$"P-value_ibd_eas")
class(all$"P-value_cd_eas")
class(all$"P-value_uc_eas")

dim(all[which(all$"P-value_ibd_eas"<5E-8 | all$"P-value_cd_eas"<5E-8 | all$"P-value_uc_eas"<5E-8 ),])
# [1]  36 227



################################################################
## evaluate consistency of effect size between EUR and non-EUR, retain the MR mega results

all$"P-value_cd_eur_tier_2"<-as.numeric(all$"P-value_cd_eur_tier_2")
all$"P-value_uc_eur_tier_2"<-as.numeric(all$"P-value_uc_eur_tier_2")
all$"P-value_ibd_eur_tier_2"<-as.numeric(all$"P-value_ibd_eur_tier_2")

all$"P-value_cd_eur_tier_2_eas_sas"<-as.numeric(all$"P-value_cd_eur_tier_2_eas_sas")
all$"P-value_uc_eur_tier_2_eas_sas"<-as.numeric(all$"P-value_uc_eur_tier_2_eas_sas")
all$"P-value_ibd_eur_tier_2_eas_sas"<-as.numeric(all$"P-value_ibd_eur_tier_2_eas_sas")



# Helper: assign phenotype-specific source columns into destination columns
assign_by_pheno <- function(df, rows, dest_cols, src_cols) {
  for (i in seq_along(dest_cols)) {
    df[[dest_cols[i]]][rows] <- df[[src_cols[i]]][rows]
  }
  df
}

all$Effect_eur    <- NA
all$StdErr_eur    <- NA
all$pvalue_eur    <- NA
all$pvalue_eur_het <- NA

eur_dest <- c("Effect_eur", "StdErr_eur", "pvalue_eur", "pvalue_eur_het")
all <- assign_by_pheno(all, all$phenotype=="IBD_unsaturated", eur_dest,
  c("BETA_ibd_eur_tier_2", "SE_ibd_eur_tier_2", "P-value_ibd_eur_tier_2", "HetPVal_ibd_eur_tier_2"))
all <- assign_by_pheno(all, all$phenotype=="CD", eur_dest,
  c("BETA_cd_eur_tier_2",  "SE_cd_eur_tier_2",  "P-value_cd_eur_tier_2",  "HetPVal_cd_eur_tier_2"))
all <- assign_by_pheno(all, all$phenotype=="UC", eur_dest,
  c("BETA_uc_eur_tier_2",  "SE_uc_eur_tier_2",  "P-value_uc_eur_tier_2",  "HetPVal_uc_eur_tier_2"))


test<-all[which(all$phenotype=="IBD_saturated"),c("MarkerName","P-value_ibd_eur_tier_2","P-value_cd_eur_tier_2","P-value_uc_eur_tier_2")]
test$model<-NA
test$model[which(test$"P-value_cd_eur_tier_2"<test$"P-value_uc_eur_tier_2")]<-"CD"
test$model[which(test$"P-value_cd_eur_tier_2">test$"P-value_uc_eur_tier_2")]<-"UC"
table(test$model)
# CD UC 
# 70 44 
# (chain B run 2026-11-19, after the step 42 re-classification)
cd_model<-test$MarkerName[which(test$model=="CD")]
uc_model<-test$MarkerName[which(test$model=="UC")]
# kept for the EUR vs EAS panel: cd_model/uc_model are overwritten by the multi-ancestry split below, and
# the EAS effect must come from the same trait as the EUR one
cd_model_eur<-cd_model
uc_model_eur<-uc_model


# list of IBD-sat variants more significant for CD
all <- assign_by_pheno(all, all$MarkerName %in% cd_model, eur_dest,
  c("BETA_cd_eur_tier_2", "SE_cd_eur_tier_2", "P-value_cd_eur_tier_2", "HetPVal_cd_eur_tier_2"))

# list of IBD-sat variants more significant for UC
all <- assign_by_pheno(all, all$MarkerName %in% uc_model, eur_dest,
  c("BETA_uc_eur_tier_2", "SE_uc_eur_tier_2", "P-value_uc_eur_tier_2", "HetPVal_uc_eur_tier_2"))

all$MarkerName[which(all$pvalue_eur_het<=pval_threshold)]
# [1] "chr10:125794381:G:A" "chr16:50712015:C:T"  "chr1:1748597:C:G"   
# [4] "chr1:67240275:G:A"   "chr2:233274822:G:A"  "chr5:159402286:C:T" 
# [7] "chr7:5433979:G:C"    "chr9:136365140:C:G" 



#### multiancestry:

all$Effect_eur_eas_sas              <- NA
all$StdErr_eur_eas_sas              <- NA
all$pvalue_eur_eas_sas              <- NA
all$chisq_eur_eas_sas_ancestry_het  <- NA
all$pvalue_eur_eas_sas_ancestry_het <- NA
all$pvalue_eur_eas_sas_het          <- NA

ma_dest <- c("Effect_eur_eas_sas", "StdErr_eur_eas_sas", "pvalue_eur_eas_sas",
             "chisq_eur_eas_sas_ancestry_het", "pvalue_eur_eas_sas_het")
all <- assign_by_pheno(all, all$phenotype=="IBD_unsaturated", ma_dest,
  c("BETA_ibd_eur_tier_2_eas_sas", "SE_ibd_eur_tier_2_eas_sas", "P-value_ibd_eur_tier_2_eas_sas",
    "chisq_ancestry_het_ibd_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_ibd_eur_tier_2_eas_sas_mrmega"))
all <- assign_by_pheno(all, all$phenotype=="CD", ma_dest,
  c("BETA_cd_eur_tier_2_eas_sas", "SE_cd_eur_tier_2_eas_sas", "P-value_cd_eur_tier_2_eas_sas",
    "chisq_ancestry_het_cd_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_cd_eur_tier_2_eas_sas_mrmega"))
all <- assign_by_pheno(all, all$phenotype=="UC", ma_dest,
  c("BETA_uc_eur_tier_2_eas_sas", "SE_uc_eur_tier_2_eas_sas", "P-value_uc_eur_tier_2_eas_sas",
    "chisq_ancestry_het_uc_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_uc_eur_tier_2_eas_sas_mrmega"))



test<-all[which(all$phenotype=="IBD_saturated"),c("MarkerName","P-value_ibd_eur_tier_2_eas_sas","P-value_cd_eur_tier_2_eas_sas","P-value_uc_eur_tier_2_eas_sas")]
test$model<-NA
test$model[which(test$"P-value_cd_eur_tier_2_eas_sas"<test$"P-value_uc_eur_tier_2_eas_sas")]<-"CD"
test$model[which(test$"P-value_cd_eur_tier_2_eas_sas">test$"P-value_uc_eur_tier_2_eas_sas")]<-"UC"
table(test$model)
# CD UC 
# 69 45 
# (chain B run 2026-11-19, after the step 42 re-classification)
cd_model<-test$MarkerName[which(test$model=="CD")]
uc_model<-test$MarkerName[which(test$model=="UC")]


# list of IBD-sat variants more significant for CD
all <- assign_by_pheno(all, all$MarkerName %in% cd_model, ma_dest,
  c("BETA_cd_eur_tier_2_eas_sas", "SE_cd_eur_tier_2_eas_sas", "P-value_cd_eur_tier_2_eas_sas",
    "chisq_ancestry_het_cd_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_cd_eur_tier_2_eas_sas_mrmega"))

# list of IBD-sat variants more significant for UC
all <- assign_by_pheno(all, all$MarkerName %in% uc_model, ma_dest,
  c("BETA_uc_eur_tier_2_eas_sas", "SE_uc_eur_tier_2_eas_sas", "P-value_uc_eur_tier_2_eas_sas",  # BUG FIX: was pvalue_eur_eas_sas_ancestry_het
    "chisq_ancestry_het_uc_eur_tier_2_eas_sas_mrmega", "P-value_residual_het_uc_eur_tier_2_eas_sas_mrmega"))



# 1 df: the MR-MEGA results used here are the --pc 1 run (step 35; step 38 reads ..._allchr_pc1.result), and
# the ancestry-correlated heterogeneity chi-square has as many df as axes of genetic variation
all$pvalue_eur_eas_sas_ancestry_het<-pchisq(all$chisq_eur_eas_sas_ancestry_het,1,lower.tail = FALSE)
summary(all$pvalue_eur_eas_sas_ancestry_het)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#  0.0000  0.1020  0.3351  0.4014  0.7023  0.9969 


all$zscore_eur_eas_sas<-all$Effect_eur_eas_sas/all$StdErr_eur_eas_sas
all$zscore_eur<-all$Effect_eur/all$StdErr_eur

all$zscore_diff<-(all$zscore_eur_eas_sas-all$zscore_eur)

# NOTE: for IBD_saturated signals zscore_eur and zscore_eur_eas_sas can come from different traits (CD vs
# UC is chosen separately by the EUR and by the multi-ancestry p-value above), so zscore_diff mixes traits there
low_lim<-mean(all$zscore_diff,na.rm=TRUE)-4*sd(all$zscore_diff,na.rm=TRUE)
upp_lim<-mean(all$zscore_diff,na.rm=TRUE)+4*sd(all$zscore_diff,na.rm=TRUE)

all$zscore_variants<-NA
all$zscore_variants[which(all$zscore_diff>upp_lim | all$zscore_diff<low_lim)]<-all$MarkerName[which(all$zscore_diff>upp_lim | all$zscore_diff<low_lim)]

all$zscore_variants[which(!is.na(all$zscore_variants))]
# [1] "chr10:62710915:C:T" "chr1:67182913:G:A"  "chr4:38333446:G:A" 
# [4] "chr7:5433979:G:C"   "chr9:114801407:T:G"

all[which(!is.na(all$zscore_variants)),]


#### number of index variants with significat heterogeneity due to ancestry:

dim(all[which(all$pvalue_eur_eas_sas_ancestry_het<pval_threshold),])
# [1]  20 241

619-20
# [1] 599


all$het_variants_eur<-NA
all$het_variants_eur[which(all$pvalue_eur_het<pval_threshold)]<-all$MarkerName[which(all$pvalue_eur_het<pval_threshold)]
all$MarkerName[which(all$pvalue_eur_het<pval_threshold)]
# [1] "chr10:125794381:G:A" "chr16:50712015:C:T"  "chr1:1748597:C:G"   
# [4] "chr1:67240275:G:A"   "chr2:233274822:G:A"  "chr5:159402286:C:T" 
# [7] "chr7:5433979:G:C"    "chr9:136365140:C:G" 
all[which(all$pvalue_eur_het<pval_threshold),c("MarkerName","pvalue_eur_het","phenotype")]
#             MarkerName pvalue_eur_het       phenotype
# 3   chr10:125794381:G:A      2.717e-13 IBD_unsaturated
# 144  chr16:50712015:C:T      3.668e-05   IBD_saturated
# 257    chr1:1748597:C:G      1.161e-05 IBD_unsaturated
# 300   chr1:67240275:G:A      1.271e-08   IBD_saturated
# 391  chr2:233274822:G:A      1.572e-05              CD
# 473  chr5:159402286:C:T      6.539e-05 IBD_unsaturated
# 560    chr7:5433979:G:C      9.217e-18 IBD_unsaturated
# 601  chr9:136365140:C:G      1.324e-10 IBD_unsaturated
# (chain B run 2026-11-19, after the step 42 re-classification): chr1:25386842:AACACAC:A (earlier list) is no longer among the 619 signals; chr1:1748597:C:G added


all$het_variants_multiancestry<-NA
all$het_variants_multiancestry[which(all$pvalue_eur_eas_sas_het<pval_threshold)]<-all$MarkerName[which(all$pvalue_eur_eas_sas_het<pval_threshold)]

all$MarkerName[which(all$pvalue_eur_eas_sas_het<pval_threshold)]
# [1] "chr10:125794381:G:A" "chr16:50712015:C:T"  "chr1:1748597:C:G"   
# [4] "chr1:67240275:G:A"   "chr2:233274822:G:A"  "chr7:5433979:G:C"   
# [7] "chr9:136365140:C:G" 

all[which(all$pvalue_eur_eas_sas_ancestry_het<pval_threshold),"MarkerName"]
#  [1] "chr10:110425838:G:A" "chr10:62710915:C:T"  "chr12:40337211:A:G" 
#  [4] "chr13:26957130:T:C"  "chr16:50500888:G:T"  "chr17:42345821:G:C" 
#  [7] "chr19:1127616:G:C"   "chr1:161547427:G:A"  "chr1:67214256:C:CT" 
# [10] "chr4:38333446:G:A"   "chr5:150872803:G:A"  "chr5:159402286:C:T" 
# [13] "chr5:40498420:T:TG"  "chr5:59021173:A:G"   "chr7:27192143:C:T"  
# [16] "chr7:5433979:G:C"    "chr9:114801407:T:G"  "chr9:114845889:A:G" 
# [19] "chr9:114851353:GA:G" "chr9:136395559:G:A" 

all$het_variants_multiancestry[which(!is.na(all$het_variants_multiancestry))]
# [1] "chr10:125794381:G:A" "chr16:50712015:C:T"  "chr1:1748597:C:G"   
# [4] "chr1:67240275:G:A"   "chr2:233274822:G:A"  "chr7:5433979:G:C"   
# [7] "chr9:136365140:C:G" 

all$het_ancestry_variants_multiancestry<-NA
all$het_ancestry_variants_multiancestry[which(all$pvalue_eur_eas_sas_ancestry_het<pval_threshold)]<-all$MarkerName[which(all$pvalue_eur_eas_sas_ancestry_het<pval_threshold)]

all[which(!is.na(all$het_ancestry_variants_multiancestry)),c("MarkerName","pvalue_eur_eas_sas_ancestry_het")]
# (chr8:15592628:A:C, listed here in an earlier run, is no longer among the 619 signals, so 20 remain)
#              MarkerName pvalue_eur_eas_sas_ancestry_het
# 2   chr10:110425838:G:A                    1.179665e-05
# 18   chr10:62710915:C:T                    5.157739e-06
# 68   chr12:40337211:A:G                    1.348097e-05
# 82   chr13:26957130:T:C                    1.302431e-07
# 140  chr16:50500888:G:T                    7.702614e-06
# 178  chr17:42345821:G:C                    4.036603e-05
# 211   chr19:1127616:G:C                    3.407317e-05
# 251  chr1:161547427:G:A                    4.478709e-05
# 298  chr1:67214256:C:CT                    9.869727e-16
# 452   chr4:38333446:G:A                    2.315243e-10
# 470  chr5:150872803:G:A                    4.577539e-05
# 473  chr5:159402286:C:T                    4.724379e-06
# 487  chr5:40498420:T:TG                    1.445898e-05
# 490   chr5:59021173:A:G                    1.055971e-05
# 549   chr7:27192143:C:T                    8.142125e-06
# 560    chr7:5433979:G:C                    4.521393e-38
# 594  chr9:114801407:T:G                    1.490668e-36
# 595  chr9:114845889:A:G                    4.237494e-06
# 596 chr9:114851353:GA:G                    5.319543e-08
# 603  chr9:136395559:G:A                    3.476275e-07
# (chain B run 2026-11-19, after the step 42 re-classification); chr7:5433979:G:C now IBD_unsaturated (was CD, 9.306888e-18)


dim(all[which(!is.na(all$het_variants_eur) | !is.na(all$het_variants_multiancestry) | !is.na(all$het_ancestry_variants_multiancestry)),c("MarkerName","pvalue_eur_het","pvalue_eur_eas_sas_het","pvalue_eur_eas_sas_ancestry_het","phenotype")])
# [1] 26  5   (chain B run 2026-11-19, after the step 42 re-classification)


### PLOT 1, effect size and stderr estimates for EUR and multiancestry study

# Consistent colours
phenotype_colors <- c(
  CD    = "#004488",
  UC    = "#BB5566",
  'IBD_saturated' = "#DDAA33",
  'IBD_unsaturated'      = "#db7107"
)

theme_gwas <- theme(
  legend.position="right", legend.title=element_blank(), legend.key=element_blank(),
  panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
  panel.background=element_blank(), axis.line=element_line(colour="darkgrey"),
  plot.title=element_text(face="bold", size=12),
  plot.margin=margin(t=0.5, b=0.2, r=0.2, l=0.6, unit="cm")
)

## multiancestry heterogeneity: p1 is built further down, after n_label_het / label_variants,
## so that it is labelled by the same rule as the EUR vs EAS / SAS panels

# ## EUR tier 2 heterogeneity
# p2 <- ggplot(all, aes(x=zscore_eur, y=-log10(pvalue_eur_het), color=phenotype)) +
#   geom_point(shape=20) +
#   xlim(-50, 50) +
#   ylim(0, 40) +
#   geom_hline(yintercept=-log10(pval_threshold), linetype="dashed", color="grey", linewidth=0.5) +
#   geom_label_repel(aes(label=het_variants_eur), show.legend=FALSE, fontface="italic") +
#   theme_gwas +
#   scale_color_manual(values=phenotype_colors) +
#   xlab("Zscore EUR EAS SAS") +
#   ylab("-log10(Ancestry Het Pvalue)")


## EUR vs EAS and EUR vs SAS effect size, EUR genome-wide significant index variants
# Replaces the EUR vs EUR+EAS+SAS z-score panel: EUR is part of the multi-ancestry meta-analysis, so those
# two axes were not independent (part-whole) and much of their agreement was built in. EAS and SAS are
# independent samples. Both effects come from the trait the EUR effect was taken from (Effect_eur above,
# IBD_saturated split by the EUR p-value) and are oriented to the EUR risk-increasing allele, so x > 0.
# Labelled: the variants with significant ancestry heterogeneity in MR-MEGA (het_ancestry_variants_multiancestry).
all$trait_eur<-NA_character_
all$trait_eur[which(all$phenotype=="IBD_unsaturated")]<-"ibd"
all$trait_eur[which(all$phenotype=="CD" | all$MarkerName %in% cd_model_eur)]<-"cd"
all$trait_eur[which(all$phenotype=="UC" | all$MarkerName %in% uc_model_eur)]<-"uc"
table(all$trait_eur,all$phenotype,useNA="ifany")

for (anc in c("eas","sas")) {
  effect<-stderr<-pvalue<-rep(NA_real_,nrow(all))
  for (tr in c("ibd","cd","uc")) {
    i<-which(all$trait_eur==tr)
    effect[i]<-all[[paste0("BETA_",tr,"_",anc)]][i]
    stderr[i]<-all[[paste0("SE_",tr,"_",anc)]][i]
    pvalue[i]<-all[[paste0("P-value_",tr,"_",anc)]][i]
  }
  all[[paste0("Effect_",anc)]]<-effect
  all[[paste0("StdErr_",anc)]]<-stderr
  all[[paste0("pvalue_",anc)]]<-pvalue
}

# inverse-variance weighted correlation, with the weights of the slope shown on the panels: the plain
# Pearson r is dominated by a few rare variants with large, noisy effects (e.g. r = -0.17 for CD signals
# with 81% of them concordant with UC), so it misrepresents the agreement the slope and concordance show
wcor<-function(x,y,w) cov.wt(cbind(x,y),wt=w/sum(w),cor=TRUE)$cor[1,2]

# Which variants are flagged on the EUR vs EAS / SAS panels. MR-MEGA tests ancestry heterogeneity across
# EUR, EAS and SAS jointly, so flagging all its hits on both panels names the same ~20 variants twice,
# including on the panel of an ancestry that does not differ. Instead:
#  - every MR-MEGA ancestry-heterogeneous variant (het_ancestry_variants_multiancestry) gets a black ring,
#    on both panels, so the whole set stays visible and matches the table in the text;
#  - only the n_label_het variants with the most significant ancestry heterogeneity are named, the same
#    ones on the EAS, SAS and heterogeneity panels, so a named variant can be followed across all three.
#    The pairwise test of beta_anc = beta_eur, z = (b_anc - b_eur)/sqrt(se_anc^2 + se_eur^2), is printed
#    per ancestry for every ringed variant, to show which ancestry drives each one.
n_label_het<-3
label_variants<-all$MarkerName[which(!is.na(all$het_ancestry_variants_multiancestry))]
label_variants<-head(label_variants[order(all$pvalue_eur_eas_sas_ancestry_het[match(label_variants,all$MarkerName)])],n_label_het)
all[match(label_variants,all$MarkerName),c("MarkerName","phenotype","pvalue_eur_eas_sas_ancestry_het")]

# one panel per non-EUR ancestry, with its inverse-variance weighted slope through the origin (anc on EUR),
# weighted correlation and direction concordance
eur_vs_anc_panel<-function(anc){
  d<-all[which(all$pvalue_eur<5e-8 & !is.na(all[[paste0("Effect_",anc)]]) & !is.na(all[[paste0("StdErr_",anc)]])),]
  flip<-sign(d$Effect_eur)
  d$x<-d$Effect_eur*flip
  d$y<-d[[paste0("Effect_",anc)]]*flip
  d$sy<-d[[paste0("StdErr_",anc)]]
  d$het<-!is.na(d$het_ancestry_variants_multiancestry)
  d$p_diff_eur<-2*pnorm(-abs((d$y-d$x)/sqrt(d$sy^2+d$StdErr_eur^2)))
  d$label<-ifelse(d$MarkerName %in% label_variants,d$MarkerName,NA)
  print(d[which(d$het),c("MarkerName","x","y","p_diff_eur","label")][order(d$p_diff_eur[which(d$het)]),])
  fit<-lm(y~0+x,data=d,weights=1/d$sy^2)
  stats<-c(n=nrow(d),r=wcor(d$x,d$y,1/d$sy^2),slope=unname(coef(fit)[1]),
           slope_lo=confint(fit)[1,1],slope_hi=confint(fit)[1,2],concordant=mean(d$y>0))
  print(c(ancestry=toupper(anc),round(stats,3)))
  ggplot(d, aes(x=x, y=y, color=phenotype)) +
    geom_hline(yintercept=0, color="lightgrey", linewidth=0.3) +
    geom_abline(intercept=0, slope=1, linetype=2, color="grey50") +
    geom_errorbar(aes(ymin=y-1.96*sy, ymax=y+1.96*sy), width=0, alpha=0.3, linewidth=0.3) +
    geom_errorbarh(aes(xmin=x-1.96*StdErr_eur, xmax=x+1.96*StdErr_eur), height=0, alpha=0.3, linewidth=0.3) +
    geom_point(shape=20) +
    geom_point(data=d[which(d$het),], shape=21, fill=NA, color="black", size=2.4, stroke=0.6) +
    geom_abline(intercept=0, slope=stats[["slope"]], color="black", linewidth=0.4) +
    geom_label_repel(data=d[which(!is.na(d$label)),], aes(label=label), size=3,
                     show.legend=FALSE, min.segment.length=0, max.overlaps=Inf, seed=13) +
    # the stats go in the subtitle, not annotate(): ggrepel does not avoid annotated text, so a label near
    # the top of the panel could land on it
    labs(subtitle=sprintf("n = %d; weighted r = %.2f; same direction: %.1f%%\nslope = %.2f (95%% CI %.2f-%.2f)",
                          stats[["n"]], stats[["r"]], 100*stats[["concordant"]],
                          stats[["slope"]], stats[["slope_lo"]], stats[["slope_hi"]])) +
    theme_gwas +
    theme(plot.subtitle=element_text(size=10)) +
    scale_color_manual(values=phenotype_colors) +
    xlab("EUR effect size (log OR, EUR risk allele)") +
    ylab(paste0(toupper(anc), " effect size (log OR)"))
}
## multiancestry heterogeneity
# Named: the same label_variants as on the EUR vs EAS / SAS panels, with max.overlaps=Inf so that none is
# dropped (with the ggrepel default of 10, labelling all 20 heterogeneous variants silently left 16 out).
# The dashed line is still the 0.05/619 threshold that defines the full set of 20.
all$het_label<-ifelse(all$MarkerName %in% label_variants,all$MarkerName,NA)

# coord_cartesian, not xlim()/ylim(): those drop every point outside the range from the plot silently
p1 <- ggplot(all, aes(x=zscore_eur_eas_sas, y=-log10(pvalue_eur_eas_sas_ancestry_het), color=phenotype)) +
  geom_point(shape=20) +
  coord_cartesian(xlim=c(-50, 50), ylim=c(0, 40)) +
  geom_hline(yintercept=-log10(pval_threshold), linetype="dashed", color="grey", linewidth=0.5) +
  geom_label_repel(data=all[which(!is.na(all$het_label)),], aes(label=het_label),
                   size=3, show.legend=FALSE, min.segment.length=0, max.overlaps=Inf, seed=13) +
  theme_gwas +
  scale_color_manual(values=phenotype_colors) +
  xlab("Zscore EUR EAS SAS") +
  ylab("-log10(Ancestry Het Pvalue)")

## MR-MEGA residual heterogeneity of the EUR+EAS+SAS meta-analysis (pvalue_eur_eas_sas_het), the counterpart
## of p1: p1 is the part of the heterogeneity correlated with ancestry, this the residual part. Same axes,
## so the two read against each other, and its own n_label_het most heterogeneous variants named
res_het_label_variants<-all$MarkerName[which(all$pvalue_eur_eas_sas_het<pval_threshold)]
res_het_label_variants<-head(res_het_label_variants[order(all$pvalue_eur_eas_sas_het[match(res_het_label_variants,all$MarkerName)])],n_label_het)
all$res_het_label<-ifelse(all$MarkerName %in% res_het_label_variants,all$MarkerName,NA)
all[match(res_het_label_variants,all$MarkerName),c("MarkerName","phenotype","pvalue_eur_eas_sas_het")]

p_res_het <- ggplot(all, aes(x=zscore_eur_eas_sas, y=-log10(pvalue_eur_eas_sas_het), color=phenotype)) +
  geom_point(shape=20) +
  coord_cartesian(xlim=c(-50, 50), ylim=c(0, 40)) +
  geom_hline(yintercept=-log10(pval_threshold), linetype="dashed", color="grey", linewidth=0.5) +
  geom_label_repel(data=all[which(!is.na(all$res_het_label)),], aes(label=res_het_label),
                   size=3, show.legend=FALSE, min.segment.length=0, max.overlaps=Inf, seed=13) +
  theme_gwas +
  scale_color_manual(values=phenotype_colors) +
  xlab("Zscore EUR EAS SAS") +
  ylab("-log10(Residual Het Pvalue)")

p_eas<-eur_vs_anc_panel("eas")
p_sas<-eur_vs_anc_panel("sas")


p<-ggarrange(p_eas,p_sas,p1,p_res_het,ncol=2,nrow=2,labels=c("a","b","c","d"),common.legend=T,legend="bottom")


ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_effect_size_eur_multiancestry.png",
  p,
  width = 180,
  height = 160,
  dpi = 600,
  units = c("mm"),
  limitsize = T,scale=2,bg="white"
)



### CD vs UC effect sizes per signal class, EUR tier 2
#  a) CD signals:      CD effect (x) vs UC effect (y)
#  b) UC signals:      UC effect (x) vs CD effect (y)
#  c) IBD_saturated:   CD effect (x) vs UC effect (y)
#  d) IBD_unsaturated: CD effect (x) vs UC effect (y)
# Oriented to the risk-increasing allele of the trait the signal was defined on: the x-axis trait in a and
# b, IBD in c and d (an IBD_unsaturated signal can have a CD effect near zero, whose sign is arbitrary).
# Axes are equal, so the dashed y = x line is the diagonal; the solid line is the inverse-variance
# weighted slope through the origin (y on x).
# label_rule: which signals to name, as a function of the plotted (oriented) x and y, NULL for none.
#  - CD and UC panels: |log OR| > effect_threshold for BOTH CD and UC, i.e. CD signals with a large effect
#    on UC too and vice versa (0.25 is OR ~1.28)
#  - IBD saturated panel: CD effect > cd_opposite_threshold with a UC effect in the opposite direction
#    (x > 0.5 and y < 0, in the orientation of the IBD risk allele)
effect_threshold<-0.25
cd_opposite_threshold<-0.5
rule_both<-function(x,y) abs(x)>effect_threshold & abs(y)>effect_threshold
rule_cd_up_uc_down<-function(x,y) x>cd_opposite_threshold & y<0
cd_uc_panel<-function(cls,x_tr,y_tr,orient_tr,label_rule=NULL){
  d<-all[which(all$phenotype==cls),]
  flip<-sign(d[[paste0("BETA_",orient_tr,"_eur_tier_2")]])
  d<-data.frame(MarkerName=d$MarkerName,
                x=d[[paste0("BETA_",x_tr,"_eur_tier_2")]]*flip, sx=d[[paste0("SE_",x_tr,"_eur_tier_2")]],
                y=d[[paste0("BETA_",y_tr,"_eur_tier_2")]]*flip, sy=d[[paste0("SE_",y_tr,"_eur_tier_2")]],
                p_x=d[[paste0("P-value_",x_tr,"_eur_tier_2")]], p_y=d[[paste0("P-value_",y_tr,"_eur_tier_2")]])
  d<-d[which(!is.na(d$x) & !is.na(d$y) & !is.na(d$sx) & !is.na(d$sy)),]
  d$label<-if(!is.null(label_rule)) ifelse(label_rule(d$x,d$y),d$MarkerName,NA) else NA_character_
  if(!is.null(label_rule)){
    cat(sprintf("%s signals labelled: %d of %d\n",cls,sum(!is.na(d$label)),nrow(d)))
    print(d[which(!is.na(d$label)),c("MarkerName","x","sx","p_x","y","sy","p_y")])
  }
  fit<-lm(y~0+x,data=d,weights=1/d$sy^2)
  stats<-c(n=nrow(d),r=wcor(d$x,d$y,1/d$sy^2),slope=unname(coef(fit)[1]),concordant=mean(sign(d$x)==sign(d$y)))
  print(c(class=cls,round(stats,3)))
  lim<-range(c(0,d$x-1.96*d$sx,d$x+1.96*d$sx,d$y-1.96*d$sy,d$y+1.96*d$sy))
  ggplot(d, aes(x=x, y=y)) +
    geom_hline(yintercept=0, color="lightgrey", linewidth=0.3) +
    geom_vline(xintercept=0, color="lightgrey", linewidth=0.3) +
    geom_abline(intercept=0, slope=1, linetype=2, color="grey50") +
    geom_errorbar(aes(ymin=y-1.96*sy, ymax=y+1.96*sy), width=0, alpha=0.3, linewidth=0.3, color=phenotype_colors[[cls]]) +
    geom_errorbarh(aes(xmin=x-1.96*sx, xmax=x+1.96*sx), height=0, alpha=0.3, linewidth=0.3, color=phenotype_colors[[cls]]) +
    geom_point(shape=20, color=phenotype_colors[[cls]]) +
    geom_abline(intercept=0, slope=stats[["slope"]], color="black", linewidth=0.4) +
    geom_label_repel(data=d[which(!is.na(d$label)),], aes(label=label), size=3,
                     color=phenotype_colors[[cls]], show.legend=FALSE, min.segment.length=0,
                     max.overlaps=Inf, seed=13) +
    # stats in the subtitle, not annotate(), so that no label can land on them
    labs(subtitle=sprintf("%s signals, n = %d; weighted r = %.2f\nslope = %.2f; same direction: %.1f%%",
                          gsub("_"," ",cls), stats[["n"]], stats[["r"]], stats[["slope"]], 100*stats[["concordant"]])) +
    coord_equal(xlim=lim, ylim=lim) +
    theme_gwas +
    theme(plot.subtitle=element_text(size=10)) +
    xlab(paste0(toupper(x_tr), " effect size (log OR)")) +
    ylab(paste0(toupper(y_tr), " effect size (log OR)"))
}

cd_uc_panels<-list(cd_uc_panel("CD","cd","uc","cd",label_rule=rule_both),
                   cd_uc_panel("UC","uc","cd","uc",label_rule=rule_both),
                   cd_uc_panel("IBD_saturated","cd","uc","ibd",label_rule=rule_cd_up_uc_down),
                   cd_uc_panel("IBD_unsaturated","cd","uc","ibd"))
p_cd_uc<-ggarrange(plotlist=cd_uc_panels,ncol=2,nrow=2,labels=c("a","b","c","d"))

ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_effect_size_cd_vs_uc_per_signal_class.png",
  p_cd_uc,
  width = 180,
  height = 180,
  dpi = 600,
  units = c("mm"),
  limitsize = T,scale=2,bg="white"
)


### combined figure, 2 columns x 4 rows:
###   a EUR vs EAS             b EUR vs SAS
###   c ancestry het (MR-MEGA) d residual het (MR-MEGA)  <- phenotype legend below this row
###   e CD signals             f UC signals
###   g IBD saturated          h IBD unsaturated
### Nature size limits: 180 mm wide, at most 247 mm deep for a full page with the legend on the facing text
p_top<-ggarrange(p_eas,p_sas,p1,p_res_het,ncol=2,nrow=2,labels=c("a","b","c","d"),common.legend=T,legend="bottom")
p_bottom<-ggarrange(plotlist=cd_uc_panels,ncol=2,nrow=2,labels=c("e","f","g","h"))
p_all<-ggarrange(p_top,p_bottom,nrow=2,heights=c(1.05,1))

ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_effect_size_eur_eas_and_cd_vs_uc.png",
  p_all,
  width = 180,
  height = 240,
  dpi = 600,
  units = c("mm"),
  limitsize = T,scale=2,bg="white"
)


#####################################
### explore some of those results:


################################################################################################################################################################################
# TNRC18 variant 7-5397122-C-T - variant dropped from analyses, but tag by the following index as reported by Mark


finngen<-c("chr7:4468400:T:G","chr7:4827597:G:C","chr7:4881854:T:C","chr7:4981470:C:G","chr7:5139807:G:A","chr7:5147785:G:A","chr7:5266889:G:T","chr7:5285792:A:T","chr7:5319942:C:T","chr7:5333452:G:A","chr7:5433979:G:C","chr7:5453006:C:T","chr7:5611768:C:T","chr7:6161112:CCAAT:C","chr7:6352123:G:C")
all[which(all$MarkerName %in% finngen),c("MarkerName","phenotype","pvalue_eur_eas_sas_ancestry_het","P-value_residual_het_ibd_eur_tier_2_eas_sas_mrmega","P-value_residual_het_cd_eur_tier_2_eas_sas_mrmega","P-value_residual_het_uc_eur_tier_2_eas_sas_mrmega")]
#           MarkerName       phenotype pvalue_eur_eas_sas_ancestry_het
# 560 chr7:5433979:G:C IBD_unsaturated                    4.521393e-38
#     P-value_residual_het_ibd_eur_tier_2_eas_sas_mrmega
# 560                                        1.84314e-16
#     P-value_residual_het_cd_eur_tier_2_eas_sas_mrmega
# 560                                       2.28257e-05
#     P-value_residual_het_uc_eur_tier_2_eas_sas_mrmega
# 560                                       5.26792e-14
# (chain B run 2026-11-19, after the step 42 re-classification); was CD with 9.306888e-18


# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=2000
# bsub -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
#   -e ${path_gwas}post_imputation/2022/log/variant_lookup_stderr \
#   -o ${path_gwas}post_imputation/2022/log/variant_lookup_stdout \
#   "Rscript /path/to/user/git/IIBDGC_GWAS/requests/lookup_requests.R chr7:5397122:C:T"

# bsub -J"ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
#   -e ${path_gwas}post_imputation/2022/log/subset_files_by_ld_leads_allpheno_stderr \
#   -o ${path_gwas}post_imputation/2022/log/subset_files_by_ld_leads_allpheno_stdout \
#   "Rscript ~/git/IIBDGC_GWAS/scripts/other/coloc_subset_results_by_ld_leads_noFM.R ${ph} > \
#   ${path_gwas}post_imputation/2022/log/coloc_subset_results_by_ld_leads_noFM.Rout"

################################################################################################################################################################################

# define those variants with high heterogenetiy p-val and extract the sumamry statistics for each study:
high_het<-all[which(!is.na(all$het_variants_eur) | !is.na(all$het_variants_multiancestry) | !is.na(all$het_ancestry_variants_multiancestry)),c("MarkerName","chr","pvalue_eur_het","pvalue_eur_eas_sas_het","pvalue_eur_eas_sas_ancestry_het","phenotype")]
dim(high_het)

array<-c("illumina370","affymetrix6","humanomniexpress","affymetrix500","humancoreexome","humanomni1","quad610","gsa","illuminaexome","ukbb","finngen","decode","danish","eas","ukbb_sas","ibdbioresource","ibdbioresource_sas")

pheno<-c("ibd","cd","uc")

chrs<-high_het$chr
chrs<-chrs[!duplicated(chrs)]

rm(list = intersect(ls(), c("tmp", "tmp1", "tmp11", "ibd", "cd", "uc")))

for (ph in pheno) {

  print(ph)
  
  tmp <- NULL
  cache_allchr <- list()   # genome-wide files, read once per phenotype

  for (chr in chrs) {

    print(chr)

    tmp1 <- NULL

    for (jj in 1:length(array)) {
      
      print(array[jj])

      file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/regenie/",array[jj],"/",ph,"/chr",chr,"_",array[jj],"_eur_all_step2_",ph,"_eur_sex_PCs_firthse_",ph,".regenie.gz",sep="")
      
      if (array[jj]=="ukbb") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/ukbb/",ph,"/chr",chr,"_ukbb_eur_step2_",ph,"_eur_sex_PCs_firthse_",ph,".regenie.gz",sep="")
      } else if (array[jj]=="ukbb_sas") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/ukbb/",ph,"/chr",chr,"_ukbb_sas_step2_",ph,"_sas_sex_PCs_firthse_",ph,".regenie.gz",sep="")
      } else if (array[jj]=="finngen") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/finngen/",ph,"/allchr_finngen_r10_K11_",ph,".regenie.gz",sep="")
      } else if (array[jj]=="ibdbioresource") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/ibdbioresource/",ph,"/",chr,"_interval_ibdbioresource_eur_step2_",ph,"_eur_sex_PCs_firthse_",ph,".regenie.gz",sep="")
      } else if (array[jj]=="ibdbioresource_sas") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/ibdbioresource/",ph,"/",chr,"_interval_ibdbioresource_noneur_step2_",ph,"_sas_sex_PCs_firthse_",ph,".regenie.gz",sep="")
      } else if (array[jj]=="decode") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/decode/",ph,"/allchr_decode_",ph,"_30062021_edited_noMult.regenie.gz",sep="")
      } else if (array[jj]=="danish") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/danish/",ph,"/allchr_danish_gsa_",ph,"_eur_sex_10PCs_saige_spa.regenie.gz",sep="")
      } else if (array[jj]=="eas") {
        file_tmp11<-paste(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/eas_iibdgc/",ph,"/ibd_EAS_SiKJ_meta_",ph,".regenie.gz",sep="")
      }

      if(!file.exists(file_tmp11)) next

      # the genome-wide files (finngen, decode, danish, eas) have the same path for every chr: read each once per
      # phenotype, keep all high_het variants, and reuse it for the other chromosomes (2026-11-19; was ~2.5 h)
      if (!is.null(cache_allchr[[file_tmp11]])) {
        tmp11<-cache_allchr[[file_tmp11]]
      } else {
        tmp11<-as.data.frame(fread(file_tmp11))
        # each study's BETA is for its own ALLELE1, and the allele order differs between files: keep the alleles
        for (al in setdiff(c("ALLELE0","ALLELE1"),colnames(tmp11))) {
          warning(array[jj]," ",ph,": no ",al," in ",basename(file_tmp11),"; its beta orientation is unknown in the output")
          tmp11[[al]]<-NA_character_
        }
        tmp11<-tmp11[which(tmp11$ID %in% high_het$MarkerName),c("ID","ALLELE0","ALLELE1","BETA","SE","LOG10P")]
        if (!grepl(paste0("/chr",chr,"_|/",chr,"_interval_"),file_tmp11)) cache_allchr[[file_tmp11]]<-tmp11
      }
      # only this chromosome's variants: keeping all high_het variants from the genome-wide files added one partial
      # row per variant per chr, which !duplicated() did not remove and the cd/uc/ibd merges multiplied
      # (208 rows for 26 variants in chain B, 2026-11-19)
      tmp11<-tmp11[which(tmp11$ID %in% high_het$MarkerName[high_het$chr==chr]),]

      if (array[jj]=="decode") {
        tmp11$pvalue<-10^(tmp11$LOG10P)     # the deCODE file stores log10(p), not -log10(p)
      } else {
        tmp11$pvalue<-10^(-tmp11$LOG10P)
      }
      tmp11<-tmp11[,c("ID","ALLELE0","ALLELE1","BETA","SE","pvalue")]
      colnames(tmp11)<-c("MarkerName","allele0","allele1","beta","se","pvalue")
      colnames(tmp11)[2:ncol(tmp11)]<-paste(colnames(tmp11)[2:ncol(tmp11)],ph,array[jj],sep="_")

      if(is.null(tmp1)) {
        tmp1<-tmp11
      } else {
        tmp1<-merge(tmp11,tmp1,by="MarkerName",all=T)
      }

      rm(tmp11)
    }


    if(is.null(tmp1)) next

    if(is.null(tmp)) {
      tmp<-tmp1
    } else {
      all_cols <- union(names(tmp), names(tmp1))
      tmp[setdiff(all_cols, names(tmp))] <- NA
      tmp1[setdiff(all_cols, names(tmp1))] <- NA
      tmp<-rbind(tmp,tmp1)
    }
    rm(tmp1)

  }
  
  assign(ph,tmp)

}

cd<-cd[!duplicated(cd),]
uc<-uc[!duplicated(uc),]
ibd<-ibd[!duplicated(ibd),]

# outer joins: a variant missing from one phenotype's files keeps the other two
dat<-merge(cd,uc,by="MarkerName",all=TRUE)
dat<-merge(dat,ibd,by="MarkerName",all=TRUE)
dat<-dat[!duplicated(dat),]
dim(dat)

fwrite(dat,"/path/to/user/git/IIBDGC_GWAS/plots/tmp_figures/index_variants_high_het_multiancestry_summary_stats.txt",col.names=T,row.names=F,quote=F,sep="\t")
fwrite(high_het,"/path/to/user/git/IIBDGC_GWAS/plots/tmp_figures/index_variants_high_het_multiancestry.txt",col.names=T,row.names=F,quote=F,sep="\t")

################################################################################################################################################################################

# inspect variants that have their significance dropped in the multiancestry analyses

dim(all[which(all$pvalue_eur_eas_sas>all$pvalue_eur),])
# [1] 189 253   (chain B run 2026-11-19, after the step 42 re-classification)


tmp<-all[which(all$pvalue_eur_eas_sas>all$pvalue_eur),
c("MarkerName","phenotype",
"bJ_ibd","bJ_se_ibd","pJ_ibd","bJ_cd","bJ_se_cd","pJ_cd","bJ_uc","bJ_se_uc","pJ_uc","Effect_eur","pvalue_eur","Effect_eur_eas_sas","pvalue_eur_eas_sas",
"BETA_ibd_eur_tier_2","P-value_ibd_eur_tier_2","BETA_cd_eur_tier_2","P-value_cd_eur_tier_2","BETA_uc_eur_tier_2","P-value_uc_eur_tier_2",
"BETA_ibd_eur_tier_2_eas_sas","P-value_ibd_eur_tier_2_eas_sas","BETA_cd_eur_tier_2_eas_sas","P-value_cd_eur_tier_2_eas_sas","BETA_uc_eur_tier_2_eas_sas","P-value_uc_eur_tier_2_eas_sas")]

fwrite(tmp,"/path/to/user/git/IIBDGC_GWAS/plots/tmp_figures/index_variants_lower_pvalue_multiancestry.txt",col.names=T,row.names=F,quote=F,sep="\t")

q("no")


################################################################################################################################################################################
# PART 2: LD between index variants and exonic variants
# (Run as a separate session, or remove the q("no") above)
#
# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=2000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R

library(data.table)
library(ggplot2)
library(ggrepel)
library(ggpubr)

rm(list=ls())

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# LOAD THE INDEPENDENT SIGNALS - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_38_2_define_independent_signals_using_as_ref_cojo_agnostic_results.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 209


ld<-fread("/path/to/ibdgwas/IIBDGC/post_imputation/2022/analysis/final_tables/ukbb_wgs_5mb.ld")
ld<-ld[which(ld$SNP_A %in% all$MarkerName | ld$SNP_B %in% all$MarkerName),]
ld<-ld[which(! (ld$SNP_A %in% all$MarkerName & ld$SNP_B %in% all$MarkerName)),]
dim(ld)
# [1] 1107    7



tmp<-all[,c("MarkerName","updated_region")]
tmp$best_exonic_variant_ld_ukb<-NA
tmp$best_exonic_variant_ld_r2_ukb<-NA


for (i in 1:nrow(tmp)) {

  ld_tmp<-ld[which(ld$SNP_A==tmp$MarkerName[i] | ld$SNP_B==tmp$MarkerName[i]),]

  
  if(nrow(ld_tmp)>0) {

    ld_tmp<-ld_tmp[which(ld_tmp$R2==max(ld_tmp$R2)),]

    vars<-c(ld_tmp$SNP_A,ld_tmp$SNP_B)
    vars<-vars[which(!vars %in% tmp$MarkerName)]

    tmp$best_exonic_variant_ld_ukb[i]<-paste(vars,collapse="|")
    tmp$best_exonic_variant_ld_r2_ukb[i]<-ld_tmp$R2[1]

  }

}


dim(tmp[which(!is.na(tmp$best_exonic_variant_ld_ukb)),])
# [1] 298   4

exo<-all[,c("MarkerName","exonic_variant_in_ld","exonic_variant_in_ld_gene_aac")]

tmp<-merge(tmp,exo,by="MarkerName",all=T)

fwrite(tmp,
paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model_UKB_LD_exome.tsv.gz"),
col.names=T,row.names=F,quote=F,sep="\t")
