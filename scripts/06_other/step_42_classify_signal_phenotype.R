# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# Step 42, last section: phenotype per signal (CD / UC / IBD_unsaturated / IBD_saturated).
# Extracted 2026-11-18 from qc_imputation_analysis_step_4_onwards/step_42_define_phenotype_associated_for_new_independent_index_variants.R
# (the block from "library(data.table)" to q("no")), to run as a batch job. Keep the two in sync if either is edited.
#
# Rule: multinomial likelihood model (Liu et al. 2017; saturated if all three LRTs < 0.05) when the model could be
# fitted and its own association P (smallest of M1/M2/M3 vs M0) < 1e-3; otherwise the EUR tier 2 summary-statistics
# test (saturated if all three tests < 0.05/619). Likelihood-model CD/UC calls contradicted by the summary-statistics
# test in both the full EUR tier 1 and tier 2 data are reassigned to the other subtype. Details in the comments below.
# Final run 2026-11-18: likelihood model 434 signals (2 reassigned CD -> UC), summary-statistics test 185;
# CD 115 / UC 97 / IBD_unsaturated 293 / IBD_saturated 114.
#
# Submit (back up the previous output first; nothing is deleted):
#
# # singularity exec iibdgc_postprocess_10_singularity.sif
# path_gwas="/path/to/ibdgwas/IIBDGC/"
# f=${path_gwas}post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_pheno.tsv.gz
# cp -p ${f} ${f%.tsv.gz}_before_<date>.tsv.gz
# MEM=4000
# bsub -J"step42_ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
# -e ${path_gwas}post_imputation/2022/log/step_42_classify_signal_phenotype_stderr \
# -o ${path_gwas}post_imputation/2022/log/step_42_classify_signal_phenotype_stdout \
# "Rscript ~/git/IIBDGC_GWAS/scripts/other/step_42_classify_signal_phenotype.R > \
# ${path_gwas}post_imputation/2022/log/step_42_classify_signal_phenotype.Rout 2>&1"
#
# Check: tail ${path_gwas}post_imputation/2022/log/step_42_classify_signal_phenotype_stdout | grep -E "Successfully|Exited"
#        less ${path_gwas}post_imputation/2022/log/step_42_classify_signal_phenotype.Rout

options(width=200)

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
