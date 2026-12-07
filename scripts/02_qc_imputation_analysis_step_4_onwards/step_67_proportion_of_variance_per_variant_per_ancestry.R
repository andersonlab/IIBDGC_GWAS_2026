# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 67 - PROPORTION OF PHENOTYPIC VARIANCE EXPLAINED PER INDEX VARIANT, PER ANCESTRY
###
### For every independent signal, take the effect size / MAF from the GWAS the signal belongs to and convert
### it into the proportion of variance explained, on the observed and on the liability scale, in EUR, SAS and EAS.
### Ends with the total variance explained per ancestry, broken down into the per-variant contributions, and
### then repeats the same figure for EUR vs AFR using the NIDDK African American scan (read from stage 2,
### since step_60 never merged it into the joint table).
###
### The sankeys colour each signal by SUPPORT (2026-11-03): supported (P < 0.05, same direction as EUR,
### P_het >= 0.05/619), P < 0.05 same direction but heterogeneous, P < 0.05 opposite direction, not detected
### (P > 0.05) or absent - see set_support_flags. The legends give the number of signals in each class.
###
### Also counts how many index variants replicate in SAS, EAS and AFR together (section "replication in
### SAS, EAS and AFR together", after the AFR replication classes): P < 0.05, then also the same direction as
### EUR, then also no heterogeneity against EUR (two-estimate Cochran's Q at P_het >= 0.05 and >= 0.05/619),
### per population and in at least one, over all 619 signals (the 20 found only in the EUR+EAS+SAS meta-analysis,
### step 41, are flagged for a footnote: their support in SAS/EAS is not independent of discovery). Written to
###     plots/paper_figures/Supplementary_Table_replication_eur_index_variants_sas_eas_afr.tsv
### and the main table - support per ancestry: signals tested, same direction (sign test), supported (P < 0.05,
### same direction, P_het >= 0.05/619), expected from power, heterogeneous - to
###     plots/paper_figures/Supplementary_Table_support_per_ancestry_eur_index_variants_sas_eas_afr.tsv
###
### Counts only, without re-drawing the SAS/EAS figures and the Figure 1 sankey (.rds) - in the R session.
### The names are s67_*, not f/L: this script assigns f itself (the AFR file loop) and starts with
### rm(list=ls()), so set the path again every time:
###   s67_f <- "~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_67_proportion_of_variance_per_variant_per_ancestry.R"
###   s67_L <- readLines(s67_f)
###   s67_keep <- setdiff(seq_len(grep("^# EUR and AFR effect, 95% CI", s67_L) - 1),
###                       grep("^# written with the legend labels, so the table does not say", s67_L)[1]:(grep("^### EUR vs AFR - the same two panels", s67_L) - 2))
###   s67_tmp <- tempfile(fileext = ".R"); writeLines(s67_L[s67_keep], s67_tmp); source(s67_tmp, print.eval = FALSE)
###   print(replication_3pop, row.names = FALSE, right = FALSE); print(conc_tab, row.names = FALSE); print(conc_wp, row.names = FALSE)
###
### The liability scale conversion needs a population prevalence, which differs by an order of magnitude
### between Europe and South/East Asia, so an ancestry-specific prevalence is used (see pop_prevalence).
###
### refs: observed scale     https://cloufield.github.io/gwaslab/PerSNPh2/
###       liability scale    Lee, Goddard, Wray & Visscher (2012) Genet Epidemiol 36:214-224
###       prevalence         Lewis 2023 Gastroenterology (EUR); Japanese MoH National IBD Registry 2013 via
###                          Kaplan & Ng, Intest Res 2016 (EAS); Wang 2025 J Transl Autoimmun / GBD 2021
###                          with the UC:CD split from Niriella 2025 (SAS)
###
### REMINDER: the sankey (p3) is also panel d of Figure 1. It is saved as an .rds next to its PNG; after
###           re-running this script, re-run ~/git/IIBDGC_GWAS/scripts/other/plot_figure_1.R
###           to regenerate Figure_1_version_6.pdf with the updated panel.
###
### 2026-12-01 (tracker H7): stage 3 re-run log (coloc score fix + rule A;
### plots/tmp_logs_scorefix/rerun_coloc_score_fix_step67.Rout) diffed against the chain B log
### (plots/tmp_logs_chainB/rerun_step67_figure1_after_step42_step67.Rout): identical except the effector gene block
### (715 genes, 352 index variants with a gene; expected values added below dim(eff)) and the gene order of the
### chr5:40424324:A:C label (PTGER4 is now coloc rank 1, so it is listed first: "PTGER4, ENSG00000283286").
### Pre-edit copy: scripts/deprecated/deprecated_step_67_proportion_of_variance_per_variant_per_ancestry_before_H7_comments_2026_12_01.R
###############################################################################################################

# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=15000   # genome-wide African American scans, so ask for more if you run the whole script
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q cpu-interactive R

# updated with eur tier 2 results


library(data.table)
library(ggplot2)
library(ggtext)   # geom_richtext, so the gene line of the slice labels can be set in italic
library(ggpubr)
rm(list=ls())

path_gwas<-"/path/to/ibdgwas/IIBDGC/"
path_plots<-"~/git/IIBDGC_GWAS/plots/paper_figures/"
# the stacked bar + boxplot figures (p1/p2, p4/p5) are not needed any more, only the sankeys (p3, p7);
# set to TRUE to draw them again
make_bar_plots<-FALSE

# LOAD THE INDEPENDENT SIGNALS - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_60_consolidate_table_with_all_independent_signals.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 227


##################################################################
### where the summary statistics of each ancestry live in the joint table

# EUR comes from the tier 2 meta-analysis; SAS and EAS columns carry no tier suffix.
# %s is the trait tag of the GWAS the signal was taken from (ibd / cd / uc, see below).
# The allele frequency is always taken from the IBD scan of that ancestry: control frequencies are
# essentially identical across the IBD/CD/UC subsets and only the IBD columns exist for every ancestry.
# EUR/SAS carry control frequencies, EAS only the all-sample A1FREQ from regenie (see step_60) - the
# population frequency wanted here is better approximated by the control one, see the caveats below.
ancestries<-list(
  eur=list(label="EUR",
           beta="BETA_%s_eur_tier_2", se="SE_%s_eur_tier_2", pvalue="P-value_%s_eur_tier_2",
           freq="A2FREQ_CONTROLS_ibd_eur_tier_2"),
  sas=list(label="SAS",
           beta="BETA_%s_sas", se="SE_%s_sas", pvalue="P-value_%s_sas",
           freq="A2FREQ_CONTROLS_ibd_sas_tier_2"),
  eas=list(label="EAS",
           beta="BETA_%s_eas", se="SE_%s_eas", pvalue="P-value_%s_eas",
           freq="A2FREQ_ibd_eas")
)

traits<-c("ibd","cd","uc")

# fail loudly on a renamed column instead of letting `$` partial-match the wrong one
required_cols<-c("MarkerName","phenotype",
                 "P-value_cd_eur_tier_2","P-value_uc_eur_tier_2",
                 unlist(lapply(ancestries,function(cfg)
                   c(sprintf(cfg$beta,traits),sprintf(cfg$se,traits),sprintf(cfg$pvalue,traits),cfg$freq))))

missing_cols<-setdiff(required_cols,names(all))
if(length(missing_cols)>0) stop("columns missing from the joint table:\n  ",paste(missing_cols,collapse="\n  "))


##################################################################
### which GWAS each signal is taken from

#  IBD_unsaturated -> IBD scan
#  CD / UC         -> CD / UC scan
#  IBD_saturated   -> whichever of CD/UC is more significant in EUR tier 2 (ties and missing p-values stay NA)

all$trait<-NA
all$trait[which(all$phenotype=="IBD_unsaturated")]<-"ibd"
all$trait[which(all$phenotype=="CD")]<-"cd"
all$trait[which(all$phenotype=="UC")]<-"uc"

sat<-which(all$phenotype=="IBD_saturated")
p_cd_sat<-all[["P-value_cd_eur_tier_2"]][sat]
p_uc_sat<-all[["P-value_uc_eur_tier_2"]][sat]
all$trait[sat]<-ifelse(p_cd_sat<p_uc_sat,"cd",ifelse(p_uc_sat<p_cd_sat,"uc",NA_character_))

table(all$trait,all$phenotype,useNA="ifany")
#        CD IBD_saturated IBD_unsaturated  UC
  # cd  115            70               0   0
  # ibd   0             0             293   0
  # uc    0            44               0  97
  # (chain B run 2026-11-19, after the step 42 re-classification)

##################################################################
### effect size, standard error, p-value and MAF per ancestry

for(anc in names(ancestries)){
  cfg<-ancestries[[anc]]

  effect<-rep(NA_real_,nrow(all))
  stderr<-rep(NA_real_,nrow(all))
  pvalue<-rep(NA_real_,nrow(all))

  for(tr in traits){
    idx<-which(all$trait==tr)
    if(length(idx)==0) next
    effect[idx]<-all[[sprintf(cfg$beta,tr)]][idx]
    stderr[idx]<-all[[sprintf(cfg$se,tr)]][idx]
    pvalue[idx]<-all[[sprintf(cfg$pvalue,tr)]][idx]
  }

  freq<-all[[cfg$freq]]

  all[[paste0("Effect_",anc)]]<-effect
  all[[paste0("StdErr_",anc)]]<-stderr
  all[[paste0("pvalue_",anc)]]<-pvalue
  all[[paste0("maf_",anc)]]<-pmin(freq,1-freq)
}

# signals with usable effect size and MAF in each ancestry
sapply(names(ancestries),function(anc)
  sum(!is.na(all[[paste0("Effect_",anc)]]) & !is.na(all[[paste0("maf_",anc)]])))
# eur sas eas 
# 619 584 510 

##################################################################
### additive contribution of proportion of variance explained

# b_logit: beta estimate from logistic regression
# maf: minor allele frequency of the variant
# k: population prevalence of the disease
# p: sample case proportion (cases / total in your sample)
# b_se: standard error of b_logit. Left at 0 for the published plug-in estimates; passing it returns the
#       sampling-noise-corrected companion estimate instead - see b_sq below.

# Both formulas use the effect size only through b_logit^2, and they are written for the TRUE beta, so
# substituting bhat gives a biased estimate: E[bhat^2] = beta^2 + SE^2, i.e. a noisier scan is credited
# with more variance explained for the same true effect. bhat^2 - SE^2 is unbiased for beta^2 and removes
# it. In chi-square units this is just (chi2 - 1)*SE^2 - the same noise term LD score regression takes out
# through its intercept, and hence the same correction the EUR heritability in step_47.1 already relies on.
#
# Two things to keep in mind when using it:
#  - it is unbiased for beta^2, and only approximately so after the nonlinear liability transform below
#    (exact to first order; the R2obs*C*theta term is small here);
#  - it goes NEGATIVE for a variant whose effect is small relative to its standard error. That is expected,
#    it is meaningless per variant, and the negatives MUST be kept when summing - truncating them at zero
#    puts the bias straight back. So the corrected quantity is only interpretable as a total.
# It also does nothing about the winner's curse: for the SAS/EAS bars, which exist because of a p<0.05
# filter in that same ancestry, E[bhat^2 - SE^2 | p<0.05] still exceeds beta^2, so even the corrected
# totals there are upper bounds. See the noise block after `totals`.
b_sq<-function(b_logit,b_se) b_logit^2-b_se^2

#### no liability: variance explained on the observed (0/1) scale.
#### pi^2/3 is the residual variance of the logistic model.
b_logit_to_r2_obs<-function(b_logit,maf,b_se=0){
 snp_variance <- 2*maf*(1-maf)*b_sq(b_logit,b_se)
 R2obs <- snp_variance/(snp_variance + pi^2/3)
 return(R2obs)
}

#### liability
# Lee, Goddard, Wray & Visscher (2012) Genet Epidemiol 36:214-224, eq. for R2 on the liability scale:
#   C     = K(1-K)/z^2 * K(1-K)/(P(1-P))
#   theta = m(P-K)/(1-K) * [ m(P-K)/(1-K) - t ],  m = z/K
#   R2lib = R2obs*C / (1 + R2obs*C*theta)
# R2obs is the observed (0/1) scale R2 in the ascertained sample; it comes from the logistic beta using
# the small-effect approximation beta_linear ~ beta_logit*P(1-P), so
#   R2obs = 2*maf*(1-maf)*beta_linear^2/(P(1-P)) = 2*maf*(1-maf)*beta_logit^2*P(1-P)
b_logit_to_r2_lib<-function(b_logit,maf,k,p,b_se=0){
 R2obs <- b_sq(b_logit,b_se)*p*(1-p)*2*maf*(1-maf)
 t<-qnorm(1-k)
 z<-dnorm(t)
 C <- (k*(1-k))^2/(z^2 * p*(1-p))
 theta <- z*(p-k)/(k*(1-k))*(z*(p-k)/(k*(1-k))-t)
 R2lib <- R2obs*C/(1 + R2obs*C*theta)
 return(R2lib)
}

# Population prevalence per ancestry and per trait. R2lib depends on the prevalence of the population the
# sample is drawn from, and IBD is an order of magnitude rarer in South and East Asia than in Europe, so a
# single (European) k would inflate the SAS/EAS estimates - see caveat 3 below.
#
# Population	IBD	CD	UC	Source
# EUR (Europe/USA)	0.00700	0.00300	0.00400	Lewis et al. 2023, Gastroenterology
# African American	0.00504	0.00229	0.00275	Lewis et al. 2023, Gastroenterology (overall rate stated directly; CD/UC split derived from stated 1.2:1 UC:CD ratio)
# EAS (living in East Asia)	0.00150	0.00030	0.00120	Japanese National IBD Registry, 2013, via Kaplan/Ng 2016
# SAS (living in South Asia)	0.00046	0.00015	0.00031	Wang et al. 2025 (GBD 2021), UC:CD split approximated 2:1
# 
# The EAS/SAS figures are prevalences in people living in East/South Asia; they are the right reference for
# the in-region cohorts that make up those scans, but not for diaspora cohorts, where the incidence is known
# to rise towards the European rate.
#
# rbind, not list: it is indexed as pop_prevalence[ancestry, trait] below, which a list cannot do.
# The afr row is the African American rate and is used by the EUR vs AFR section at the end.
pop_prevalence <- rbind(
  eur = c(ibd = 0.00700, cd = 0.00300, uc = 0.00400),
  afr = c(ibd = 0.00504, cd = 0.00229, uc = 0.00275),
  eas = c(ibd = 0.00150, cd = 0.00030, uc = 0.00120),
  sas = c(ibd = 0.00046, cd = 0.00015, uc = 0.00031)
)
pop_prevalence
#         ibd      cd      uc
# eur 0.00700 0.00300 0.00400
# afr 0.00504 0.00229 0.00275
# eas 0.00150 0.00030 0.00120
# sas 0.00046 0.00015 0.00031

# Sample case proportion. It barely matters here: beta_logit is invariant to case/control ascertainment,
# so the p(1-p) in R2obs cancels against the 1/(p(1-p)) in C and p only survives in theta, which is
# negligible while R2obs*C is small. Checked at beta=0.1, maf=0.3 over the whole range of prevalences used
# below (k = 0.007 down to 0.00015): R2lib moves by <0.1% over p = 0.1 to 0.7, and the dependence only
# reaches ~5-6% at beta=1, at every one of those k. Kept at 0.5 to match the Neff-based --samp-prev used
# for the LDSC liability conversion in step_47.1.
sample_prevalence<-0.5

stopifnot(all(names(ancestries) %in% rownames(pop_prevalence)),
          all(traits %in% colnames(pop_prevalence)))

# r2obs_/r2lib_  : the plug-in estimates, i.e. the published formulas evaluated at bhat - these stay the
#                  primary numbers, and everything that is plotted as a slice uses them
# r2obs_unb_/r2lib_unb_ : the same formulas with bhat^2 - SE^2 in place of bhat^2, as a companion estimate
#                  of the same quantity with the sampling noise taken out (see b_sq above). Negative for
#                  the weakest variants by construction; only the sums are interpretable.
for(anc in names(ancestries)){
  effect<-all[[paste0("Effect_",anc)]]
  stderr<-all[[paste0("StdErr_",anc)]]
  maf<-all[[paste0("maf_",anc)]]
  # prevalence of the trait the signal was taken from, in the population of this ancestry
  # (indexed row-first so that signals with an undefined trait stay NA instead of erroring)
  k<-as.numeric(pop_prevalence[anc,][all$trait])
  all[[paste0("k_",anc)]]<-k
  all[[paste0("r2obs_",anc)]]<-b_logit_to_r2_obs(effect,maf)
  all[[paste0("r2lib_",anc)]]<-b_logit_to_r2_lib(effect,maf,k,sample_prevalence)
  all[[paste0("r2obs_unb_",anc)]]<-b_logit_to_r2_obs(effect,maf,stderr)
  all[[paste0("r2lib_unb_",anc)]]<-b_logit_to_r2_lib(effect,maf,k,sample_prevalence,stderr)
  all[[paste0("z_",anc)]]<-effect/stderr
}

summary(all$r2lib_eur)
summary(all$r2lib_sas)
summary(all$r2lib_eas)

# total variance explained by the independent signals, per ancestry, plug-in and noise-corrected.
# The gap between the two rows is the sampling noise in the plug-in totals; it widens as the scan gets
# smaller, which is caveat 1 below made numeric.
rbind(plug_in=sapply(names(ancestries),function(anc) sum(all[[paste0("r2lib_",anc)]],na.rm=TRUE)),
      corrected=sapply(names(ancestries),function(anc) sum(all[[paste0("r2lib_unb_",anc)]],na.rm=TRUE)))

# CAVEATS when comparing the totals across ancestries:
#
# 1. The SAS/EAS estimates re-use the EUR index variants with the SAS/EAS effect sizes, which carry much
#    larger standard errors - they quantify how much of the non-EUR liability these variants capture, they
#    are not an ancestry-matched discovery. R2 goes with beta^2, so that noise inflates the non-EUR totals.
#    The r2lib_unb_ columns and the noise block after `totals` quantify how much: the correction is exact
#    for beta^2 but leaves the winner's curse on the p<0.05-selected SAS/EAS sets untouched, so those
#    corrected totals are upper bounds rather than the right answer.
#
# 2. These are the marginal effect sizes. Where a region carries more than one independent signal they are
#    inflated by LD with the other signals in the region, so summing them over-counts. The joint COJO
#    estimates (BETA_cond_ibd / BETA_cond_cd / BETA_cond_uc, from step_38) are the right input for a total,
#    but they only exist for EUR tier 2 - there is no SAS/EAS equivalent in this table.
#
# 3. The prevalence is now ancestry-specific (see pop_prevalence above), which matters: R2lib scales with
#    (k(1-k))^2/z^2, and that multiplier falls with k (0.127 at k=0.007, 0.088 at k=0.001), so the SAS/EAS
#    estimates are considerably smaller than they were under the European prevalence. The SAS and EAS
#    figures are themselves uncertain - registry/GBD based, with the SAS UC:CD split only approximated -
#    and they describe people living in South/East Asia, so they understate the liability scale for any
#    diaspora participants in those scans.
#
# 4. The EUR and SAS frequencies are control frequencies, the EAS one is the all-sample A1FREQ from regenie
#    (step_60 has no EAS control frequency to use), so it is shifted towards the case frequency.
#


##################################################################
### total variance explained per ancestry, broken down per variant

# one row per variant and ancestry, so each variant can be drawn as its own slice of the ancestry total
per_variant<-function(dat,anc){
  res<-data.frame(MarkerName=dat$MarkerName,
                  phenotype=dat$phenotype,
                  trait=dat$trait,
                  maf=dat[[paste0("maf_",anc)]],
                  k=dat[[paste0("k_",anc)]],
                  pvalue=dat[[paste0("pvalue_",anc)]],
                  z=dat[[paste0("z_",anc)]],
                  r2obs=dat[[paste0("r2obs_",anc)]],
                  r2lib=dat[[paste0("r2lib_",anc)]],
                  r2obs_unb=dat[[paste0("r2obs_unb_",anc)]],
                  r2lib_unb=dat[[paste0("r2lib_unb_",anc)]],
                  ancestry=ancestries[[anc]]$label,
                  stringsAsFactors=FALSE)
  res<-res[which(!is.na(res$r2lib)),]
  res<-res[order(res$r2lib,decreasing=TRUE),]
  return(res)
}

pv<-do.call(rbind,lapply(names(ancestries),function(anc) per_variant(all,anc)))
pv$ancestry<-factor(pv$ancestry,levels=sapply(ancestries,function(cfg) cfg$label))

# variants with an estimate in every ancestry - the totals are only comparable on this subset,
# otherwise EUR is ahead partly because more of its variants have summary statistics at all
n_anc<-table(pv$MarkerName)
shared<-names(n_anc)[which(n_anc==length(ancestries))]
length(shared)
# [1] 493

pv$shared_across_ancestries<-pv$MarkerName %in% shared
# [1] 493

##################################################################
### replication of the EUR index variants in SAS / EAS

# replicated_* = nominally significant (P < 0.05) in that ancestry, whatever the direction. The name is
# internal only (the paper avoids "replicated"); it is still what the P < 0.05 rows of the support tables use.
all$replicated_sas<-!is.na(all$pvalue_sas) & all$pvalue_sas<0.05
all$replicated_eas<-!is.na(all$pvalue_eas) & all$pvalue_eas<0.05

# The figure classes (2026-11-03) use SUPPORT instead of P < 0.05 alone, and split the nominally significant
# variants that are not supported by why they are not:
#   supported_*     P < 0.05, same direction as EUR, no heterogeneity against EUR (P_het >= 0.05/619)
#   heterogeneous_* P < 0.05, same direction as EUR, but heterogeneous (P_het < 0.05/619) - e.g. TNFSF15 in EAS
#   opposite_*      P < 0.05 in the opposite direction to EUR
# so that every P < 0.05 variant is in exactly one of the three (checked below). Heterogeneity is the
# two-estimate Cochran's Q of the support tables further down (het_p, het_bonf are defined here and reused
# there), so the figure and the "supported" column of the tables are the same definition.
het_p<-function(b1,s1,b2,s2) pchisq((b1-b2)^2/(s1^2+s2^2),df=1,lower.tail=FALSE)
het_bonf<-0.05/nrow(all)
set_support_flags<-function(a){
  nom<-all[[paste0("replicated_",a)]]
  same<-(sign(all[[paste0("Effect_",a)]])==sign(all$Effect_eur)) %in% TRUE
  ph<-het_p(all[[paste0("Effect_",a)]],all[[paste0("StdErr_",a)]],all$Effect_eur,all$StdErr_eur)
  all[[paste0("supported_",a)]]    <<- nom & same & !is.na(ph) & ph>=het_bonf
  all[[paste0("heterogeneous_",a)]]<<- nom & same & !is.na(ph) & ph<het_bonf
  all[[paste0("opposite_",a)]]     <<- nom & !same
  left<-nom & !(all[[paste0("supported_",a)]] | all[[paste0("heterogeneous_",a)]] | all[[paste0("opposite_",a)]])
  if(any(left)) stop(sprintf("%d variant(s) at P < 0.05 in %s with no heterogeneity P (missing effect or SE)",sum(left),a))
}
set_support_flags("sas"); set_support_flags("eas")
sapply(c(sas="sas",eas="eas"),function(a) c(P05=sum(all[[paste0("replicated_",a)]]),
                                            supported=sum(all[[paste0("supported_",a)]]),
                                            heterogeneous=sum(all[[paste0("heterogeneous_",a)]]),
                                            opposite=sum(all[[paste0("opposite_",a)]])))

# A variant that is absent from the non-EUR scan, or too rare to carry any power there, never had the
# chance to replicate - that is a different statement from failing to replicate, so it gets its own colour.
#
# A variant with no row at all in a scan (e.g. chr1:67240275:G:A in EAS) is assumed to sit below the MAF
# floor in that population rather than to be of unknown frequency: not being called there is itself the
# evidence that it is rare or monomorphic. So a missing MAF counts as not testable, exactly like an
# observed MAF under maf_floor - which is what the is.na() below does.
#
# The floor is 0.1%, i.e. the frequency down to which these variants are still called and tested in the
# non-EUR scans, rather than a stricter power-based 1%. A 1% floor was tried and rejected: only three SAS
# variants sit between the two cutoffs (chr17:40608272:T:A at MAF 0.0074, chr16:50729867:G:GC at 0.0019,
# chr4:102267552:C:T at 0.0018), all three are nominally significant in SAS, and the stricter floor would
# have called them absent in a population that did in fact test them - while leaving them in the SAS bar,
# since the replicated classes below take priority.
# The class labels below quote the value, so change both together.
maf_floor<-0.001
all$testable_sas<-!is.na(all$maf_sas) & all$maf_sas>=maf_floor
all$testable_eas<-!is.na(all$maf_eas) & all$maf_eas>=maf_floor

# The non-replicated variants are split by how many non-EUR populations could actually test them, because
# "failed in both" and "failed in the only one that could test it" are different statements:
#   2 populations testable -> Not replicated                      (a genuine non-replication in both)
#   1 population  testable -> Not replicated, absent in one population
#                             (tested and not significant in that one, absent / MAF<0.001 in the other)
#   0 populations testable -> Absent / MAF<0.001 in SAS and EAS  (never had the chance at all)
all$n_testable<-all$testable_sas+all$testable_eas

# One class per variant, for the ribbons. Priority: supported (in either population) > heterogeneous >
# opposite direction > the not-detected classes. Every P < 0.05 variant falls in one of the first five, so
# the three not-detected classes (and nd, the power check below) are exactly the P > 0.05 ones, as before.
all$replication<-ifelse(all$supported_sas & all$supported_eas,"Supported in SAS and EAS",
                ifelse(all$supported_sas,"Supported in SAS only",
                ifelse(all$supported_eas,"Supported in EAS only",
                ifelse(all$heterogeneous_sas | all$heterogeneous_eas,"Heterogeneous",
                ifelse(all$opposite_sas | all$opposite_eas,"Opposite direction",
                ifelse(all$n_testable==2,"Not replicated",
                ifelse(all$n_testable==1,"Not replicated, absent in one population",
                       "Absent / MAF<0.001 in SAS and EAS")))))))

replication_levels<-c("Supported in SAS and EAS","Supported in SAS only",
                     "Supported in EAS only","Heterogeneous","Opposite direction",
                     "Not replicated",
                     "Not replicated, absent in one population",
                     "Absent / MAF<0.001 in SAS and EAS")
all$replication<-factor(all$replication,levels=replication_levels)
stopifnot(!any(all$replication %in% c("Not replicated","Not replicated, absent in one population",
                                      "Absent / MAF<0.001 in SAS and EAS") &
               (all$replicated_sas | all$replicated_eas)))

# Which variants go into the SAS and EAS bars (and get a ribbon): those supported in that population, and
# those in the heterogeneous class that are heterogeneous in that population - they were detected there,
# with a different effect, and TNFSF15 in EAS is one of them. Opposite-direction variants are left out of
# the bars.
# 2026-11-18 (user): every variant heterogeneous in a population is drawn in that population's bar, whatever
# its colour class. Before, a variant supported in one population and heterogeneous in the other was left out
# of the other bar (2 variants heterogeneous in EAS and supported in SAS: chr1:67214256:C:CT, chr5:159402286:C:T),
# so the EAS bar showed 227 of the 229 variants at P < 0.05 in EAS. They keep their "Supported in SAS only"
# colour, which stays correct, and now also get an EUR -> EAS ribbon. The EAS bar is all 229 nominally
# significant EAS variants (none is in the opposite direction); the SAS bar is 61 (65 nominal minus 4 opposite).
# Same rule as in_bar_afr below.
for(a in c("sas","eas"))
  all[[paste0("in_bar_",a)]]<-all[[paste0("supported_",a)]] | all[[paste0("heterogeneous_",a)]]
# 2026-11-18 (user, option A): the colour on the SAS and EAS side (their bar blocks, and the EUR -> SAS / EUR -> EAS
# ribbons) is the variant's status IN THAT POPULATION, not its joint class: a variant heterogeneous there is drawn
# as "Heterogeneous" there, whatever its joint class. Otherwise the 2 variants supported in SAS and heterogeneous in
# EAS (above) entered the EAS bar in the "Supported in SAS only" colour, which reads as "not detected in EAS".
# The EUR bar keeps the joint class (all$replication), and so do the legend counts (n = signals per joint class),
# so on the SAS/EAS side a class can hold a few more or fewer variants than its legend n - say so in the caption.
# Every variant in a SAS/EAS bar is supported or heterogeneous there, and a supported one already has a joint class
# that names that population, so only the heterogeneous ones change colour.
for(a in c("sas","eas"))
  all[[paste0("class_",a)]]<-factor(ifelse(all[[paste0("heterogeneous_",a)]],"Heterogeneous",as.character(all$replication)),
                                    levels=levels(all$replication))
print(table(joint=droplevels(all$replication[all$in_bar_eas]),EAS_side=droplevels(all$class_eas[all$in_bar_eas])))
print(table(joint=droplevels(all$replication[all$in_bar_sas]),SAS_side=droplevels(all$class_sas[all$in_bar_sas])))
cat(sprintf("heterogeneous in one population but supported in the other (now drawn in both bars): SAS %d, EAS %d\n",
            sum(all$heterogeneous_sas & all$supported_eas),sum(all$heterogeneous_eas & all$supported_sas)))
cat(sprintf("bars: SAS %d (nominal %d, opposite %d), EAS %d (nominal %d, opposite %d)\n",
            sum(all$in_bar_sas),sum(all$replicated_sas),sum(all$opposite_sas),
            sum(all$in_bar_eas),sum(all$replicated_eas),sum(all$opposite_eas)))
stopifnot(sum(all$in_bar_sas)==sum(all$replicated_sas)-sum(all$opposite_sas),
          sum(all$in_bar_eas)==sum(all$replicated_eas)-sum(all$opposite_eas))

# What the legends and the source data tables show. The classes above keep their names (the code tests
# them). "Not replicated" reads as a verdict on the EUR signal, while a variant at P > 0.05 in a much
# smaller non-EUR scan may simply not have been detectable there, so those classes are shown as
# "Not detected (P > 0.05)". ASCII only ("P > 0.05" for "not P < 0.05"): Figure 1 is written with the pdf() device, which cannot draw a ">=" sign.
# "Supported" = P < 0.05, same direction as EUR and P_het >= 0.05/619 - too long for the legend, so the
# definition goes in the caption.
# These labels go into the sankey .rds too, so Figure 1 (plot_figure_1.R) picks them up.
replication_labels <- c(
  'Supported in SAS and EAS'                 = "Supported in SAS and EAS",
  'Supported in SAS only'                    = "Supported in SAS only",
  'Supported in EAS only'                    = "Supported in EAS only",
  'Heterogeneous'                            = sprintf("P < 0.05, same direction, heterogeneous (P_het < 0.05/%d)",nrow(all)),
  'Opposite direction'                       = "P < 0.05, opposite direction to EUR",
  'Not replicated'                           = "Not detected (P > 0.05) in SAS and EAS",
  'Not replicated, absent in one population' = "Not detected (P > 0.05) in one, absent or MAF < 0.001 in the other",
  'Absent / MAF<0.001 in SAS and EAS'        = "Absent or MAF < 0.001 in SAS and EAS"
)
# the labels travel inside the function (local copy), so the sankey .rds renders in the Figure 1 session,
# where replication_labels does not exist. label_replication (no counts) is for the source data tables;
# label_replication_n adds the number of signals in each class, for the legends.
label_replication <- local({ lab <- replication_labels; function(x) unname(lab[x]) })
label_replication_n <- local({
  n <- table(all$replication)
  lab <- setNames(sprintf("%s (n = %d)",replication_labels,as.integer(n[names(replication_labels)])),
                  names(replication_labels))
  function(x) unname(lab[x])
})
table(all$replication,useNA="ifany")

### Power of the non-detected variants (reported, not plotted)
# "Not detected" (P > 0.05) can mean too little power or a real difference. For each not-detected variant, the
# power of each non-EUR scan that could test it to reach P < 0.05 (two-sided) if the true effect there were the
# EUR one: z = |beta_EUR| / SE_anc, power = Phi(z - 1.96) + Phi(-z - 1.96). SE_anc is that scan's own standard
# error, so it already reflects its sample size, case fraction and the variant's allele frequency there.
# The EUR beta carries winner's curse, so these powers are if anything overstated: "well powered" is generous,
# and the count of variants that should have been detected is an upper bound.
power_at<-function(b_eur,se_anc,alpha=0.05){
  z<-abs(b_eur)/se_anc; q<-qnorm(1-alpha/2)
  pnorm(z-q)+pnorm(-z-q)
}
power_threshold<-0.8
for(anc in c("sas","eas"))
  all[[paste0("power_",anc)]]<-ifelse(all[[paste0("testable_",anc)]],
                                     power_at(all$Effect_eur,all[[paste0("StdErr_",anc)]]),NA_real_)
nd<-all[which(all$replication %in% c("Not replicated","Not replicated, absent in one population")),]
nd$power_max<-pmax(nd$power_sas,nd$power_eas,na.rm=TRUE)
nd$well_powered<-!is.na(nd$power_max) & nd$power_max>=power_threshold
cat(sprintf("Not detected in SAS/EAS: %d variants; %d (%.1f%%) with >= %.0f%% power in at least one population that tested them (SAS %d, EAS %d, both %d); %d with power between 50%% and %.0f%%; %d below 50%%\n",
            nrow(nd), sum(nd$well_powered), 100*mean(nd$well_powered), 100*power_threshold,
            sum(nd$power_sas>=power_threshold,na.rm=TRUE), sum(nd$power_eas>=power_threshold,na.rm=TRUE),
            sum(nd$power_sas>=power_threshold & nd$power_eas>=power_threshold,na.rm=TRUE),
            sum(nd$power_max>=0.5 & nd$power_max<power_threshold,na.rm=TRUE), 100*power_threshold,
            sum(nd$power_max<0.5,na.rm=TRUE)))
# by class, and the median power per population
print(table(class=droplevels(nd$replication),well_powered=nd$well_powered))
print(sapply(c(sas="power_sas",eas="power_eas"),function(v) summary(nd[[v]])))
# the well-powered ones: EUR effect, the non-EUR effect and p, and the power - the candidates for a real
# difference (differential LD with the causal variant, or a different effect)
wp<-nd[which(nd$well_powered),c("MarkerName","phenotype","trait","Effect_eur","StdErr_eur",
                                 "Effect_sas","pvalue_sas","power_sas","Effect_eas","pvalue_eas","power_eas")]
wp[order(-pmax(wp$power_sas,wp$power_eas,na.rm=TRUE)),]
#              MarkerName       phenotype trait Effect_eur StdErr_eur  Effect_sas
# 560    chr7:5433979:G:C IBD_unsaturated   ibd     0.4400     0.0246  0.01570000
# 211   chr19:1127616:G:C              CD    cd     0.1642     0.0113 -0.13533800
# 68   chr12:40337211:A:G   IBD_saturated    cd     0.3097     0.0300  0.18559600
# 603  chr9:136395559:G:A   IBD_saturated    cd     0.1310     0.0095  0.14259000
# 170  chr17:34263990:C:T   IBD_saturated    cd    -0.1190     0.0119          NA
# 139  chr16:50358483:C:T              CD    cd    -0.1228     0.0137 -0.11345300
# 399   chr2:24946331:A:G   IBD_saturated    cd     0.0982     0.0092 -0.03214050
# 251  chr1:161547427:G:A   IBD_saturated    uc     0.1469     0.0131  0.06560000
# 490   chr5:59021173:A:G              CD    cd    -0.1044     0.0188 -0.00925792
# 402   chr2:28404762:C:T   IBD_saturated    cd    -0.1211     0.0095 -0.00128101
# 237    chr1:1337898:A:G IBD_unsaturated   ibd    -0.0791     0.0084 -0.02660000
# 549   chr7:27192143:C:T              UC    uc    -0.0865     0.0103  0.01310000
# 354  chr22:50000765:C:T   IBD_saturated    uc    -0.0992     0.0092 -0.13760000
# 189  chr17:72643045:G:A   IBD_saturated    uc    -0.1239     0.0129 -0.04100000
# 69   chr12:40426830:T:G   IBD_saturated    cd    -0.0747     0.0095 -0.09532090
# 181 chr17:46019298:AG:A IBD_unsaturated   ibd     0.0638     0.0095  0.03720000
# 164  chr16:85985665:G:A   IBD_saturated    cd    -0.1222     0.0133          NA
# 527   chr6:90189842:G:A   IBD_saturated    cd     0.0686     0.0102 -0.00609771
# 344  chr22:26641724:G:C   IBD_saturated    cd    -0.0813     0.0109          NA
# 57   chr11:76669693:C:T IBD_unsaturated   ibd    -0.0691     0.0099 -0.01860000
# 88   chr13:42346854:G:A              CD    cd     0.0919     0.0132 -0.02395300
# 358  chr2:101997084:G:C IBD_unsaturated   ibd    -0.0667     0.0068  0.02550000
# 378 chr2:197827962:G:GT              CD    cd    -0.0758     0.0100  0.07928030
#     pvalue_sas  power_sas Effect_eas pvalue_eas power_eas
# 560  0.8871000 0.97877883    -0.0518    0.05711 1.0000000
# 211  0.2180238 0.32107298     0.0468    0.09057 0.9999669
# 68   0.2210172 0.53279213     0.0387    0.48450 0.9998584
# 603  0.1527858 0.25953648    -0.0092    0.71850 0.9993069
# 170         NA         NA    -0.0318    0.17190 0.9991762
# 139  0.3002154 0.20186451    -0.0269    0.32700 0.9941620
# 399  0.7383019 0.17526002     0.0058    0.80000 0.9895449
# 251  0.6141000 0.20403795    -0.0045    0.89710 0.9881297
# 490  0.9560478 0.09529321     0.0394    0.14180 0.9735391
# 402  0.9889502 0.25815209    -0.0525    0.09951 0.9668415
# 237  0.6869000 0.22397852    -0.0315    0.13470 0.9645957
# 549  0.9023000 0.12801755     0.0235    0.31990 0.9544693
# 354  0.4334000 0.08724498    -0.0356    0.21730 0.9295654
# 189  0.6380000 0.29527287    -0.0438    0.22680 0.9282236
# 69   0.3160763 0.12315817     0.0080    0.72160 0.9154122
# 181  0.6665000 0.11442497     0.0127    0.52930 0.8846296
# 164         NA         NA    -0.0421    0.27640 0.8844752
# 527  0.9501188 0.10838863    -0.0015    0.94460 0.8737109
# 344         NA         NA    -0.0062    0.82200 0.8456752
# 57   0.8056000 0.15036528    -0.0247    0.28900 0.8427208
# 88   0.8340187 0.12669829     0.0033    0.91730 0.8355025
# 358  0.6826000 0.18767751    -0.0076    0.74410 0.8133922
# 378  0.4266925 0.11833570    -0.0270    0.31730 0.8016269


# how many EUR index variants replicate (p<0.05) in both, exactly one, at least one, or neither of SAS/EAS
n_replicated<-all$replicated_sas+all$replicated_eas
replication_summary<-data.frame(
  replication=c("In both SAS and EAS","In one only","  SAS only","  EAS only","In at least one",
                "In neither","Total"),
  n=c(sum(n_replicated==2),sum(n_replicated==1),
      sum(all$replicated_sas & !all$replicated_eas),sum(all$replicated_eas & !all$replicated_sas),
      sum(n_replicated>=1),sum(n_replicated==0),nrow(all)))
replication_summary$pct<-round(100*replication_summary$n/nrow(all),1)
replication_summary
#           replication   n   pct
# 1 In both SAS and EAS  39   6.3
# 2         In one only 216  34.9
# 3            SAS only  26   4.2
# 4            EAS only 190  30.7
# 5     In at least one 255  41.2
# 6          In neither 364  58.8
# 7               Total 619 100.0

# how the non-replicated variants split, and which population was the one that could not test them
table(n_testable=all$n_testable,
      polymorphic_sas=all$testable_sas,polymorphic_eas=all$testable_eas)

pv$replication<-factor(all$replication[match(pv$MarkerName,all$MarkerName)],levels=replication_levels)
# SAS and EAS slices take the class in that population (class_sas / class_eas, option A above), as in the sankey
m_pv<-match(pv$MarkerName,all$MarkerName)
pv$replication[pv$ancestry=="SAS"]<-all$class_sas[m_pv][pv$ancestry=="SAS"]
pv$replication[pv$ancestry=="EAS"]<-all$class_eas[m_pv][pv$ancestry=="EAS"]

# The plotted set: EUR keeps every variant, so the bar shows how much of the EUR total each class
# accounts for; SAS and EAS keep only their in_bar_* variants (supported there, or heterogeneous there -
# see in_bar_* above), the same set as the sankey bars.
in_bar<-ifelse(pv$ancestry=="SAS",all$in_bar_sas[match(pv$MarkerName,all$MarkerName)],
        ifelse(pv$ancestry=="EAS",all$in_bar_eas[match(pv$MarkerName,all$MarkerName)],FALSE))
pv_plot<-pv[which(pv$ancestry=="EUR" | in_bar %in% TRUE),]

# total variance explained per ancestry on the plotted set, and the split by replication status
totals<-aggregate(r2lib~ancestry,data=pv_plot,FUN=sum)
totals$n_variants<-aggregate(r2lib~ancestry,data=pv_plot,FUN=length)$r2lib
totals

##################################################################
### how much of each bar is sampling noise

# The bars are plug-in estimates, so part of each one is the sampling variance of its own effect sizes
# rather than variance explained (see b_sq). This block puts a number on that per ancestry:
#
#  total      the bar as plotted, sum of the plug-in r2lib
#  total_unb  the same sum with bhat^2 - SE^2 in place of bhat^2, negatives kept
#  noise_pct  the share of the bar that is sampling noise, 100*(1 - total_unb/total)
#  median_z   median |bhat/SE| of the variants in the bar; the per-variant noise share is roughly 1/z^2,
#             so this is what drives noise_pct
#  pct_z_lt_3 share of the bar carried by variants at |z|<3, i.e. by variants close enough to the p<0.05
#             cut for the winner's curse to matter. The correction above does NOT remove that, so where
#             this is large the corrected total is still an upper bound.
#
# EUR is a whole-scan total at genome-wide significance, so its noise share is small; the SAS and EAS bars
# are 66 and 228 variants kept at p<0.05 in much smaller scans, and theirs is not. This is the numeric
# version of caveat 1, and it is why the bar totals should not be read off against each other directly.
noise<-do.call(rbind,lapply(split(pv_plot,pv_plot$ancestry,drop=TRUE),function(d) data.frame(
  ancestry   = d$ancestry[1],
  n_variants = nrow(d),
  n_no_se    = sum(is.na(d$r2lib_unb)),          # variants with no SE, dropped from total_unb only
  total      = sum(d$r2lib),
  total_unb  = sum(d$r2lib_unb,na.rm=TRUE),
  noise_pct  = 100*(1-sum(d$r2lib_unb,na.rm=TRUE)/sum(d$r2lib)),
  median_z   = median(abs(d$z),na.rm=TRUE),
  pct_z_lt_3 = 100*sum(d$r2lib[which(abs(d$z)<3)])/sum(d$r2lib))))
noise

# carried onto the bars, for the dashed line in p1
totals$r2lib_unb<-noise$total_unb[match(as.character(totals$ancestry),as.character(noise$ancestry))]

##################################################################
### stacking geometry of the bars, so that a single slice can be outlined and named

# The bars are drawn as explicit rectangles rather than letting geom_col stack them: only then is the
# y position of one variant's slice known, which is what the highlight below needs. The slice order is
# the one geom_col used - replication class (first class on top), then contribution descending - so the
# bars look the same as before.
pv_plot<-pv_plot[order(pv_plot$ancestry,-as.integer(pv_plot$replication),-pv_plot$r2lib),]
pv_plot$xpos<-as.integer(pv_plot$ancestry)
pv_plot<-do.call(rbind,lapply(split(pv_plot,pv_plot$ancestry,drop=TRUE),function(d){
  d$ymax<-cumsum(d$r2lib)
  d$ymin<-d$ymax-d$r2lib
  d
}))
bar_half<-0.35                                    # half width of a bar (geom_col used width=0.7)
totals$xpos<-match(as.character(totals$ancestry),levels(pv_plot$ancestry))

##################################################################
### effector gene(s) per index variant, for the slice labels
###
### Used by the sankey (p3) and by both EUR vs AFR panels at the end; p1 is left on variant-only labels,
### since its slices are already named in three bars side by side. To put the gene on p1 as well, add the
### same gene_label() line to its `label` (see how top_slices_afr builds its own, further down).

# The effector gene table is keyed by gene, with every index variant that gene was assigned to in one
# semicolon separated field, so it is exploded to one row per gene x variant and collapsed the other way
# round here.
#
# A variant can have several effector genes. They are ordered by how direct the evidence is - exonic
# first, then MR, then the rank 1 colocalisation, then any colocalisation - and the list is capped at
# max_genes_label, with "+n" standing for the rest, so that a label cannot run away from the panel.
# Raise max_genes_label to name them all; a variant with no effector gene keeps its variant-only label.
eff<-fread(paste0(path_gwas,"post_imputation/2022/analysis/final_tables/",
                  "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_",
                  "with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic.tsv.gz"),
           select=c("list_genes","independent_index_variants","mr","exonic","coloc","coloc_rank1"))
dim(eff)
# [1] 714   6   (2026-12-02 run; stage 3 run 2026-12-01: 715; chain B 673)

max_genes_label<-3

eff<-eff[!is.na(independent_index_variants) & independent_index_variants!=""]
eff_long<-eff[,.(MarkerName=trimws(unlist(strsplit(independent_index_variants,";",fixed=TRUE)))),
              by=.(list_genes,mr,exonic,coloc,coloc_rank1)]
eff_long<-eff_long[MarkerName %in% all$MarkerName]
setorder(eff_long,MarkerName,-exonic,-mr,-coloc_rank1,-coloc,list_genes)

genes_per_variant<-eff_long[,.(genes=if(.N>max_genes_label)
                                 paste0(paste(head(list_genes,max_genes_label),collapse=", "),
                                        ", +",.N-max_genes_label)
                               else paste(list_genes,collapse=", "),
                               n_genes=.N),by=MarkerName]

# how many index variants have an effector gene at all, and how many genes they carry
nrow(genes_per_variant)
sum(all$MarkerName %in% genes_per_variant$MarkerName)
table(genes_per_variant$n_genes)
# 2026-12-02 run (route 2 fix): 346 / 346 variants with an effector gene (stage 3 run 2026-12-01, score fix + rule A: 352 / 352; chain B 347)
#   1   2   3   4   5   6   7   8   9  19   (2026-12-01: 1-9, 11, 19 -> 176 82 33 30 14 5 6 2 2 1 1)
# 179  75  33  28  14   5   7   2   2   1
# (chain B: 1-9, 11, 17 -> 177 83 37 23 12 6 5 1 1 1 1)

# NA for a variant with no effector gene, which every label construction below falls back on
gene_label<-function(mk) genes_per_variant$genes[match(mk,genes_per_variant$MarkerName)]

##################################################################
### which variants to highlight

# Every variant explaining more than highlight_threshold of the liability variance in that ancestry, plus
# the single largest contribution in each bar (n_highlight=1, so a bar whose slices all sit below the
# threshold is still named), plus any variant named in highlight_extra, which is highlighted in every
# ancestry where it is plotted. The largest EUR contribution is chr16:30760683:GAA:G; print top_slices to
# confirm what got picked in each ancestry.

highlight_threshold<-0.0025
n_highlight<-1
highlight_extra<-character(0)                     # e.g. c("chr16:30760683:GAA:G") to follow it everywhere

top_slices<-do.call(rbind,lapply(split(pv_plot,pv_plot$ancestry,drop=TRUE),function(d){
  d<-d[order(d$r2lib,decreasing=TRUE),]
  rbind(head(d,n_highlight),
        d[which(d$r2lib>highlight_threshold),],
        d[which(d$MarkerName %in% highlight_extra),])
}))
top_slices<-top_slices[!duplicated(top_slices[,c("ancestry","MarkerName")]),]
top_slices$ymid<-(top_slices$ymin+top_slices$ymax)/2
top_slices$bar_total<-totals$r2lib[match(as.character(top_slices$ancestry),as.character(totals$ancestry))]
top_slices$label<-sprintf("%s\n%.3f (%.0f%%)",top_slices$MarkerName,top_slices$r2lib,
                          100*top_slices$r2lib/top_slices$bar_total)

# The threshold picks several slices per bar, and the thin ones sit almost on top of each other, so the
# labels are pushed apart vertically: keep the order of the slices, then walk up the bar forcing a minimum
# gap between consecutive labels. Only the label and its leader line move, the outlined slice stays put.
# min_label_gap is in r2lib units, taken off the tallest bar so it scales with the axis.
spread_labels<-function(y,gap){
  o<-order(y)
  ys<-y[o]
  for(i in seq_along(ys)[-1]) ys[i]<-max(ys[i],ys[i-1]+gap)
  ys[order(o)]-y                                  # returned as an offset, to add to any manual nudge
}

min_label_gap<-0.045*max(totals$r2lib)
top_slices<-do.call(rbind,lapply(split(top_slices,top_slices$ancestry,drop=TRUE),function(d){
  d$spread_y<-spread_labels(d$ymid,min_label_gap)
  d
}))

# per label offsets, for when a label lands on the neighbouring bar - x in bar units, y in r2lib units
# (added on top of the automatic spreading above)
top_slices$nudge_x<-0
top_slices$nudge_y<-top_slices$spread_y

top_slices[,c("ancestry","MarkerName","trait","maf","pvalue","r2lib","bar_total")]

aggregate(r2lib~ancestry+replication,data=pv_plot,FUN=function(x) c(n=length(x),total=sum(x)))

# is the per-variant contribution really larger in EUR? paired over the shared variants
wide<-reshape(pv[which(pv$MarkerName %in% shared),c("MarkerName","ancestry","r2lib")],
              idvar="MarkerName",timevar="ancestry",direction="wide")
wilcox.test(wide$r2lib.EUR,wide$r2lib.SAS,paired=TRUE)
wilcox.test(wide$r2lib.EUR,wide$r2lib.EAS,paired=TRUE)

# written with the legend labels, so the table does not say "Not replicated" where the figure does not
fwrite(transform(pv,replication=label_replication(as.character(replication))),
       paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_per_ancestry.tsv.gz"),
       col.names=TRUE,row.names=FALSE,quote=FALSE,sep="\t")

# ---- Source data, Figure 1d (added 2026-11-18) ------------------------------------------------------------------
# One row per index variant (all 619): the EUR, SAS and EAS association used by the panel (scan of the signal's
# trait), the liability-scale variance explained (r2lib = bar height), and for SAS and EAS the support flags
# behind the colours: nominal (P < 0.05), same direction as EUR, heterogeneity vs EUR (two-estimate Cochran's Q,
# het_p above), supported (P < 0.05, same direction, P_het >= 0.05/619), heterogeneous, opposite, and in_bar
# (drawn in that population's bar: supported or heterogeneous there). class = the legend label. discovered_in flags the 20 signals found in the
# EUR+EAS+SAS meta-analysis (their SAS/EAS support is not independent of discovery; footnote).
# Checks: the class counts must equal the legend (n per class printed), and the bar sizes SAS 61 / EAS 227.
src1d<-data.frame(MarkerName=all$MarkerName,
                  genes=gene_label(all$MarkerName),
                  phenotype=all$phenotype,
                  trait=all$trait,
                  discovered_in=ifelse(grepl("multiancestry",all$class_signal_final_exome),"EUR+EAS+SAS","EUR"),
                  class=label_replication(as.character(all$replication)),
                  check.names=FALSE)
for(a in c("eur","sas","eas")){
  A<-toupper(a)
  src1d[[paste0("maf_",A)]]   <-all[[paste0("maf_",a)]]
  src1d[[paste0("beta_",A)]]  <-all[[paste0("Effect_",a)]]
  src1d[[paste0("se_",A)]]    <-all[[paste0("StdErr_",a)]]
  src1d[[paste0("P_",A)]]     <-all[[paste0("pvalue_",a)]]
  src1d[[paste0("r2lib_",A)]] <-all[[paste0("r2lib_",a)]]
  if(a!="eur"){
    src1d[[paste0("nominal_",A)]]        <-all[[paste0("replicated_",a)]]
    src1d[[paste0("same_direction_",A)]] <-sign(all[[paste0("Effect_",a)]])==sign(all$Effect_eur)
    src1d[[paste0("P_het_vs_EUR_",A)]]   <-het_p(all[[paste0("Effect_",a)]],all[[paste0("StdErr_",a)]],all$Effect_eur,all$StdErr_eur)
    src1d[[paste0("supported_",A)]]      <-all[[paste0("supported_",a)]]
    src1d[[paste0("heterogeneous_",A)]]  <-all[[paste0("heterogeneous_",a)]]
    src1d[[paste0("opposite_",A)]]       <-all[[paste0("opposite_",a)]]
    src1d[[paste0("in_bar_",A)]]         <-all[[paste0("in_bar_",a)]]
    # colour of the variant in that population's bar and ribbon (NA if not in the bar); differs from class only
    # for variants heterogeneous there but supported in the other population
    src1d[[paste0("class_in_",A,"_bar")]]<-ifelse(all[[paste0("in_bar_",a)]],
                                                 label_replication(as.character(all[[paste0("class_",a)]])),NA)
  }
}
stopifnot(nrow(src1d)==619, !anyDuplicated(src1d$MarkerName), !anyNA(src1d$class))
print(table(src1d$class))
cat(sprintf("Figure 1d source data: bars SAS %d, EAS %d (expected 61 / 229 since 2026-11-18); nominal SAS %d, EAS %d, either %d; supported SAS %d, EAS %d, either %d\n",
            sum(src1d$in_bar_SAS),sum(src1d$in_bar_EAS),sum(src1d$nominal_SAS),sum(src1d$nominal_EAS),
            sum(src1d$nominal_SAS|src1d$nominal_EAS),sum(src1d$supported_SAS),sum(src1d$supported_EAS),
            sum(src1d$supported_SAS|src1d$supported_EAS)))
fwrite(src1d,"~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_Figure_1d_support_per_ancestry.tsv",
       sep="\t",quote=FALSE,na="NA")


### PLOTS

# The replication classes no longer reuse the step_63 colours (#004488/#BB5566/#DDAA33): the sankey is
# panel d of Figure 1, where those colours (plus #db7107 and #1b9e77) mean CD/UC/IBD subtypes/controls.
# Plum / lavender / teal (ColorBrewer PRGn and BrBG) are hue-distinct from all five: the darkest, plum,
# marks replication in both populations, and the three stay apart from each other under protan/deutan
# simulation. Greys are unchanged.
# The two P < 0.05-but-not-supported classes (added 2026-11-03) take BrBG browns: dark brown for
# heterogeneous (detected, different effect size), pale tan for opposite direction. Both are away from the
# Figure 1 orange (#db7107) and mustard (#DDAA33) in lightness, but check the tan next to the mustard.
replication_colors <- c(
  'Supported in SAS and EAS'           = "#40004B",
  'Supported in SAS only'              = "#9970AB",
  'Supported in EAS only'              = "#5AB4AC",
  'Heterogeneous'                      = "#8C510A",
  'Opposite direction'                 = "#DFC27D",
  'Not replicated'                     = "#BBBBBB",
  # mid grey: tested in one non-EUR population only, so it sits between "failed in both" (light grey)
  # and "never testable in either" (dark grey)
  'Not replicated, absent in one population' = "#8C8C8C",
  'Absent / MAF<0.001 in SAS and EAS' = "#4D4D4D"
)

stopifnot(setequal(names(replication_labels), names(replication_colors)))
ancestry_colors <- c(
  EUR = "#004488",
  SAS = "#BB5566",
  EAS = "#DDAA33"
)

theme_gwas <- theme(
  legend.position="right", legend.title=element_blank(), legend.key=element_blank(),
  panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
  panel.background=element_blank(), axis.line=element_line(colour="darkgrey"),
  plot.title=element_text(face="bold", size=12),
  plot.margin=margin(t=0.5, b=0.2, r=0.2, l=0.6, unit="cm")
)

if(make_bar_plots){
  ## total variance explained per ancestry: bar height is the total, each slice is one index variant,
  ## coloured by whether that variant is nominally significant (p<0.05) in SAS, in EAS, or in both.
  ## EUR shows every index variant, in three shades of grey by how much of a chance to replicate the variant
  ## had: light grey is variance carried by variants testable in both SAS and EAS that did not replicate in
  ## either, mid grey by variants testable in only one of the two (tested and not significant there, absent
  ## or MAF<0.001 in the other - e.g. chr1:67240275:G:A, which has no EAS data), and dark grey by variants
  ## absent or too rare in both non-EUR populations, which never had the chance at all.
  ## The SAS and EAS bars contain only their own replicated variants.
  ## Every variant explaining more than 0.0025 of the variance in that ancestry (plus the largest one, which
  ## is always named even when it sits below that) is outlined in black and named to the right of the bar,
  ## with its contribution and its share of that bar's total (see top_slices and highlight_threshold above).
  ## The dashed line across each bar is that bar's total with the sampling noise in the effect sizes removed
  ## (bhat^2 - SE^2); the distance from it to the top of the bar is noise, and it is much larger in the two
  ## smaller scans - so a caption sentence is needed if this panel goes in the paper as is.
  p1 <- ggplot(pv_plot) +
    geom_rect(aes(xmin=xpos-bar_half, xmax=xpos+bar_half, ymin=ymin, ymax=ymax, fill=replication),
              colour="white", linewidth=0.05) +
    geom_rect(data=top_slices, aes(xmin=xpos-bar_half, xmax=xpos+bar_half, ymin=ymin, ymax=ymax),
              fill=NA, colour="black", linewidth=0.45) +
    geom_segment(data=top_slices, aes(x=xpos+bar_half, xend=xpos+bar_half+0.07+nudge_x,
                                      y=ymid, yend=ymid+nudge_y),
                 colour="black", linewidth=0.25) +
    # white filled label so it stays readable if it overlaps the next bar; nudge_x/nudge_y move it
    geom_label(data=top_slices, aes(x=xpos+bar_half+0.09+nudge_x, y=ymid+nudge_y, label=label),
               hjust=0, size=2.2, lineheight=0.9,
               fill="white", colour="black", label.size=0, label.padding=unit(0.2,"lines")) +
    # dashed line: where the bar would end with the sampling noise taken out of the effect sizes (see the
    # noise block). It cannot be drawn as slices - the per-variant corrected values go negative - so it is
    # a line across the bar, and the gap above it is the part of the total that is noise.
    geom_segment(data=totals, aes(x=xpos-bar_half, xend=xpos+bar_half, y=r2lib_unb, yend=r2lib_unb),
                 linetype="22", linewidth=0.35, colour="black") +
    geom_text(data=totals, aes(x=xpos, y=r2lib, label=sprintf("%.3f\n(n=%d)",r2lib,n_variants)),
              vjust=-0.3, size=3, lineheight=0.9) +
    scale_x_continuous(breaks=seq_along(levels(pv_plot$ancestry)), labels=levels(pv_plot$ancestry),
                       expand=expansion(add=c(0.6,1.1))) +
    scale_y_continuous(expand=expansion(mult=c(0,0.15))) +
    theme_gwas +
    scale_fill_manual(values=replication_colors, labels=label_replication_n, drop=FALSE) +
    guides(fill=guide_legend(nrow=4)) +                # eight classes: one row of labels this long is too wide
    xlab("Ancestry") +
    ylab("Variance explained (liability scale)")

  ## where the difference comes from: per-variant contribution of the same variants in each ancestry
  p2 <- ggplot(pv[which(pv$MarkerName %in% shared),], aes(x=ancestry, y=r2lib, color=ancestry)) +
    geom_boxplot(outlier.shape=NA, width=0.5) +
    geom_jitter(shape=20, width=0.15, alpha=0.5) +
    scale_y_log10() +
    theme_gwas +
    scale_color_manual(values=ancestry_colors) +
    xlab("Ancestry") +
    ylab("Variance explained per variant (liability scale)")

  p<-ggarrange(p1,p2,ncol=2,widths=c(2,1),labels=c("a","b"),legend="bottom")
  print(p)

  ggsave(
    paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_per_ancestry.png"),
    p,
    width = 180,
    height = 80,
    dpi = 600,
    units = c("mm"),
    limitsize = T,scale=2
  )
}


##################################################################
### SANKEY VERSION OF PANEL a - bar heights are each ancestry's OWN variance explained
###
### Same information as p1, drawn as flows. A textbook Sankey conserves flow, so every ribbon would have
### to keep one width across the whole figure and the SAS/EAS bars could only show the EUR-weighted split.
### Here the ribbons are deliberately NOT conserving: each one enters at that replication category's EUR
### total and leaves at its SAS (or EAS) total, so every bar keeps its own ancestry's variance explained
### and the taper of the ribbon IS the attenuation from EUR to the non-EUR scan. This needs the ribbons
### drawn directly (no ggalluvial), which is what the two helpers below do.
###
### EUR sits in the centre with SAS to the left and EAS to the right, so each ribbon has exactly two
### widths. A single EUR -> SAS -> EAS chain would force the SAS-only and EAS-only ribbons to pinch to
### zero at the middle axis and re-expand, which reads as if variance disappears and comes back.
### As in p1, the SAS and EAS bars hold only the variants replicated in that ancestry, so the three grey
### EUR blocks have no ribbon leaving them - that is the variance which does not carry over.

gap_frac<-0.012      # white space between stacked blocks, as a fraction of the bar total
half<-0.17           # half width of a bar
axis_x<-c(SAS=-2, EUR=0, EAS=2)

# "variant"  : one slice and one ribbon per index variant, so each variant's own contribution and its own
#              attenuation from EUR to SAS/EAS stay visible (as the slices in p1 do)
# "category" : one slice and one ribbon per replication class - one clean ribbon per class, no per-variant
#              detail (only the three replicated classes get a ribbon, see above)
sankey_unit<-"variant"
slice_id<-if(sankey_unit=="variant") all$MarkerName else as.character(all$replication)

# One fixed slice order reused on every axis: replication class, then EUR contribution descending. Because
# the order is identical on all three axes a ribbon never crosses its neighbours - only its width changes.
all$slice_rank<-order(order(all$replication,-ifelse(is.na(all$r2lib_eur),0,all$r2lib_eur)))

# stacked blocks for one axis; heights come from that ancestry's own r2lib, with a gap at each class change
# cls: the class each slice is coloured and stacked by on this axis - the joint class on EUR, the class in that
# population on SAS/EAS (class_sas / class_eas, option A)
blocks<-function(r2,keep,axis_label,cls=all$replication){
  use<-which(keep & !is.na(r2) & r2>0)
  d<-data.frame(id=slice_id[use],replication=cls[use],
                h=r2[use],rank=all$slice_rank[use],n=1)
  agg<-aggregate(cbind(h,n)~id+replication,data=d,FUN=sum)
  agg$rank<-aggregate(rank~id+replication,data=d,FUN=min)$rank
  agg<-agg[order(agg$replication,agg$rank),]
  gap<-gap_frac*sum(agg$h)
  off<-c(0,head(cumsum(agg$h),-1))+cumsum(c(0,as.numeric(diff(as.integer(agg$replication))!=0)))*gap
  data.frame(axis=axis_label,x=as.numeric(axis_x[axis_label]),
             id=agg$id,replication=agg$replication,
             total=agg$h,n=agg$n,ymin=off,ymax=off+agg$h)
}

# smoothstep ribbons between matching blocks on two axes, vectorised over slices.
# Thickness is free to differ end to end - that taper is the EUR -> SAS/EAS attenuation.
ribbon<-function(b1,b2,x1,x2,np=36){
  tt<-seq(0,1,length.out=np); s<-3*tt^2-2*tt^3; x<-x1+(x2-x1)*tt
  top<-outer(b1$ymax,rep(1,np))+outer(b2$ymax-b1$ymax,s)
  bot<-outer(b1$ymin,rep(1,np))+outer(b2$ymin-b1$ymin,s)
  data.frame(x=rep(c(x,rev(x)),times=nrow(b1)),                    # out along the top, back along the bottom
             y=as.vector(t(cbind(top,bot[,np:1,drop=FALSE]))),
             grp=rep(as.character(b1$id),each=2*np),
             replication=rep(as.character(b1$replication),each=2*np))
}

bar<-rbind(blocks(all$r2lib_eur,rep(TRUE,nrow(all)),"EUR"),
           blocks(all$r2lib_sas,all$in_bar_sas,"SAS",all$class_sas),
           blocks(all$r2lib_eas,all$in_bar_eas,"EAS",all$class_eas))

rib<-do.call(rbind,lapply(c("SAS","EAS"),function(tgt){
  b1<-bar[bar$axis=="EUR",]
  b2<-bar[bar$axis==tgt,]
  keep<-intersect(b1$id,b2$id)                    # only slices present on both axes get a ribbon
  if(length(keep)==0) return(NULL)
  b1<-b1[match(keep,b1$id),]; b2<-b2[match(keep,b2$id),]
  xs<-if(tgt=="SAS") c(-half,axis_x["SAS"]+half) else c(half,axis_x["EAS"]-half)
  r<-ribbon(b1,b2,xs[1],xs[2])
  # the ribbon takes the colour of the block it ends in (the class in SAS / EAS, option A), not of its EUR block
  r$replication<-rep(as.character(b2$replication),each=nrow(r)/nrow(b2))
  r$grp<-paste(tgt,r$grp)                         # keep the two branches' groups distinct
  r
}))
rib$replication<-factor(rib$replication,levels=replication_levels)

# per-ancestry totals for the bar labels. The printed number is the sum of the slices, but the label has
# to be placed at the real top of the bar (max ymax), not at that sum: the blocks carry a gap at every
# class change, so the bar is taller than the variance it stacks and a label at y=total would sit inside
# the topmost blocks - the dark grey ones, since the classes stack in replication_levels order.
tot_lab<-aggregate(cbind(total,n)~axis+x,data=bar,FUN=sum)
bar_top<-aggregate(ymax~axis,data=bar,FUN=max)
tot_lab$ytop<-bar_top$ymax[match(tot_lab$axis,bar_top$axis)]
tot_lab

# the same slices highlighted as in p1 - only possible when the blocks are single variants,
# so with sankey_unit=="category" this is empty and nothing is outlined
bar_hl<-bar[if(sankey_unit=="variant")
              which(paste(bar$axis,bar$id) %in%
                    paste(as.character(top_slices$ancestry),top_slices$MarkerName))
            else integer(0),]
bar_hl$ymid<-(bar_hl$ymin+bar_hl$ymax)/2
# variant, then its effector gene(s) on a second line; a variant with none keeps the variant-only label,
# and with sankey_unit=="category" the ids are class names, which have no gene and so fall back as well
bar_hl$genes<-gene_label(bar_hl$id)
# the labels are drawn with geom_richtext, so the line break is <br> and the gene names are in <i>
bar_hl$label<-ifelse(is.na(bar_hl$genes),bar_hl$id,paste0(bar_hl$id,"<br><i>",bar_hl$genes,"</i>"))
# same automatic spreading as in p1, but on this panel's geometry (the blocks are stacked with gaps here,
# so the y positions differ); add to nudge_y to move a label off its neighbour by hand. The gap is wider
# than p1's 0.045 because the labels are two lines high now that they carry the gene.
# text_scale multiplies every text size in the panel. The gap between labels and the room kept to the right
# of the last bar grow with it, so larger labels neither overlap nor get clipped. 1 is the supplementary
# figure; Figure 1 uses fig1_text_scale (below) to match the text size of its panels a-c.
spread_hl<-function(hl,text_scale=1){
  hl$nudge_y<-0
  if(nrow(hl)>0) hl<-do.call(rbind,lapply(split(hl,hl$axis,drop=TRUE),function(d){
    d$nudge_y<-spread_labels(d$ymid,0.07*text_scale*max(tot_lab$total))
    d
  }))
  hl
}
bar_hl<-spread_hl(bar_hl)
bar_hl

# Every position and colour is precomputed into the data, so no aes() refers to an object of this session
# (half, replication_levels): the ggplot can then be saved as an .rds and read back by the Figure 1 script.
make_p3<-function(text_scale=1,legend_position="right"){
  hl<-spread_hl(bar_hl,text_scale)
  bar_p<-bar[which(bar$total>0),]
  bar_p$xmin<-bar_p$x-half; bar_p$xmax<-bar_p$x+half
  hl$xmin<-hl$x-half; hl$xmax<-hl$x+half
  hl$outline<-ifelse(as.character(hl$replication) %in%
                       c("Supported in SAS and EAS","Heterogeneous","Absent / MAF<0.001 in SAS and EAS"),"white","black")
  hl$seg_xend<-hl$x+half+0.09
  hl$lab_x<-hl$x+half+0.12
  hl$lab_y<-hl$ymid+hl$nudge_y
  tot_p<-tot_lab
  tot_p$label<-sprintf("%s\n(n=%d)",tot_p$axis,tot_p$n)
  ggplot() +
  geom_polygon(data=rib, aes(x,y,group=grp,fill=replication), alpha=0.7) +
  # no lines between the per-variant slices: with ~600 slices per bar, PDF viewers draw any line at least a
  # pixel wide, so the lines cover the bar (white washes it out, black darkens it); each class is a solid block
  geom_rect(data=bar_p,
            aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=replication),
            colour=if(sankey_unit=="variant") NA else "white", linewidth=0.2) +
  # highlighted slices are outlined in black, except on the three darkest fills - the plum of "Supported in SAS and EAS",
  # the dark brown of the heterogeneous class and the dark grey of the absent class - where the outline is white
  geom_rect(data=hl, aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,colour=outline),
            fill=NA, linewidth=0.4) +
  scale_colour_identity() +
  geom_segment(data=hl, aes(x=xmax, xend=seg_xend, y=ymid, yend=lab_y),
               colour="black", linewidth=0.25) +
  # padding is top, right, bottom, left: the extra on the right is because gridtext under-measures italic
  # text, so a label whose widest line is the gene line would otherwise run into its right border
  geom_richtext(data=hl, aes(x=lab_x, y=lab_y, label=label),
             hjust=0, size=2*text_scale, fill="white", colour="black",
             label.size=0.1, label.padding=unit(c(0.2,0.45,0.2,0.2),"lines")) +
  geom_text(data=tot_p, aes(x=x, y=ytop, label=label),
            size=2.7*text_scale, lineheight=0.95, vjust=-0.45) +
  scale_fill_manual(values=replication_colors, labels=label_replication_n, drop=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(0.01,0.16))) +
  # the right-hand expansion is only room for the labels of the rightmost bar (they reach ~0.55 units past
  # its edge at text_scale 1); raise the 0.55 if a longer label gets clipped, lower it to pull the legend in
  scale_x_continuous(breaks=NULL, expand=expansion(add=c(0.3,0.3+0.55*text_scale))) +
  theme_gwas +
  theme(text=element_text(size=11*text_scale),
        legend.position=legend_position, legend.text=element_text(size=7*text_scale),
        legend.box.spacing=unit(2,"pt"), legend.margin=margin(0,0,0,0)) +
  # no y axis: the variance explained is on each ancestry's own liability scale (own prevalence), so the
  # bar heights are not directly comparable between ancestries - which is also why the label above each bar
  # gives only the ancestry and the number of variants, not the total
  theme(axis.line.y=element_blank(), axis.ticks.y=element_blank(), axis.text.y=element_blank()) +
  # one column at the side, two rows of three underneath
  guides(fill=if(legend_position %in% c("top","bottom")) guide_legend(nrow=2) else guide_legend(ncol=1)) +
  xlab("") +
  ylab(NULL)
}
p3<-make_p3()


ggsave(
  paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_per_ancestry_sankey.png"),
  p3,
  width = 150,
  height = 95,
  dpi = 600,
  units = c("mm"),
  limitsize = T,scale=2
)
# the plot itself, so scripts/other/plot_figure_1.R can use it as panel d in vector form
# REMINDER: whenever the data or the geometry of p3 change, re-run scripts/other/plot_figure_1.R
# Saved as the ggplot (make_p3 keeps it self-contained), so the legend position, margins and any other
# theme() setting are set in the Figure 1 script and need no re-run of this one.
# fig1_text_scale brings the text up to panels a-c (base 14pt, gene labels 11pt): 1.7 gives ~9.7pt variant
# labels, a ~12pt legend and ~13pt ancestry labels. It sets the label sizes and the room kept for them, so
# it stays here: changing it does need a re-run of this script.
fig1_text_scale<-1.7
saveRDS(make_p3(fig1_text_scale),
        paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_per_ancestry_sankey.rds"))


###############################################################################################################
### EUR vs AFR - the same two panels as p1/p2, with the NIDDK African American scan in place of SAS and EAS
###
### The African American summary statistics are not in the joint table (step_60 never merged them in), so
### this section reads them straight from the stage 2 directory, one file per trait, and lines them up on
### the EUR index variants itself. Everything downstream - the liability conversion, the noise correction,
### the slice geometry, the highlighting - is the same as above, only with two bars instead of three and a
### replication class that refers to AFR alone.
###
### The AFR prevalence used for the liability scale is the African American rate from Lewis et al. 2023
### (pop_prevalence["afr",]): close to the European one, so unlike SAS/EAS the two bars here are on almost
### the same footing in that respect. Caveats 1, 2 and 4 from above carry over unchanged - the AFR bar
### re-uses the EUR index variants with much noisier effect sizes, the effects are marginal rather than
### joint, and the AFR frequency is an all-sample frequency (the file has no case/control split).
###############################################################################################################

path_afr<-paste0(path_gwas,"post_imputation/2022/analysis/stage_2_summary_statistics/niddk_african_american/")

# one file per trait, keyed by the same trait tag as all$trait (check the IBD/UC file names if this errors)
afr_files<-c(ibd="GAP_IBD_summary_statistics.tsv.gz",
             cd ="GAP_CD_summary_statistics.tsv.gz",
             uc ="GAP_UC_summary_statistics.tsv.gz")
stopifnot(all(traits %in% names(afr_files)))
stopifnot(file.exists(paste0(path_afr,afr_files[traits])))

##################################################################
### lining the African American scan up on the index variants

# MarkerName is chr<chr>:<pos>:<A1>:<A2> on b38, and A2 is the effect allele of every BETA_* column in the
# joint table (see other/format_metal_files_eur_tier_2_withNeff.R, where BETA is signed onto the MarkerName
# alleles). The AFR effect therefore has to be expressed relative to A2 as well - that is what the flip
# below does, and it is the only place the orientation of the AFR file matters. The file's own variant_id
# (1_14671_G_C) and its ref_allele flag ("OA", i.e. the other allele is the reference) are not used: the
# match is on chr:pos plus the unordered allele pair, which does not depend on either.
idx<-data.table(MarkerName=all$MarkerName)
idx[,c("chr","pos","A1","A2"):=tstrsplit(MarkerName,":",fixed=TRUE)]
idx[,chr:=sub("^chr","",chr)]
idx[,A1:=toupper(A1)][,A2:=toupper(A2)]
idx[,key:=paste(chr,pos,sep=":")]
stopifnot(!any(is.na(idx$A2)))

# The AFR files are genome-wide, so they are subset to the index positions as soon as they are read.
# No strand flipping is attempted: the two scans are both b38 forward-strand, and allowing a strand flip
# would silently match the wrong allele at the A/T and C/G variants among the index set.
read_afr<-function(f){
  d<-fread(f,select=c("chromosome","base_pair_location","effect_allele","other_allele",
                      "odds_ratio","standard_error","effect_allele_frequency","p_value","n"))
  d[,chromosome:=sub("^chr","",as.character(chromosome))]
  d[chromosome=="23",chromosome:="X"]
  d[,key:=paste(chromosome,base_pair_location,sep=":")]
  d<-d[key %in% idx$key]
  d[,effect_allele:=toupper(effect_allele)][,other_allele:=toupper(other_allele)]
  d[]
}

match_afr<-function(d){
  m<-merge(idx,d,by="key",allow.cartesian=TRUE)
  m<-m[(effect_allele==A2 & other_allele==A1) | (effect_allele==A1 & other_allele==A2)]
  m[,flipped:=effect_allele==A1]
  # beta on the log-odds scale, signed onto A2; the frequency is turned into an A2 frequency the same way
  m[,beta:=ifelse(flipped,-log(odds_ratio),log(odds_ratio))]
  m[,a2freq:=ifelse(flipped,1-effect_allele_frequency,effect_allele_frequency)]
  m[,se:=standard_error][,p:=p_value]
  m<-m[!is.na(beta) & is.finite(beta)]
  m[!duplicated(MarkerName)]
}

# standard_error is on the log-odds scale, not the odds ratio scale: the first row of the CD file
# (OR 0.772501, SE 0.423409) gives z = log(OR)/SE = -0.610 and 2*pnorm(-|z|) = 0.542, which is the p-value
# the file reports. The check below re-does that for every matched index variant, so a file that ever
# changes convention fails loudly instead of quietly halving every AFR effect size.
afr<-list()
for(tr in traits){
  f<-paste0(path_afr,afr_files[tr])
  cat("reading",f,"\n")
  d<-read_afr(f)
  m<-match_afr(d)

  cat(sprintf("AFR %s: %d of %d index variants at a matching chr:pos, %d allele-matched (%d allele-flipped)\n",
              tr,sum(idx$key %in% d$key),nrow(idx),nrow(m),sum(m$flipped)))
  chk<-m[p>0 & se>0]
  cat(sprintf("   log(OR)/SE reproduces the reported p-value to max |log10 ratio| = %.3f over %d variants\n",
              max(abs(log10(2*pnorm(-abs(chk$beta/chk$se))/chk$p))),nrow(chk)))

  afr[[tr]]<-m
}

# a low match rate here is the thing to check first: it would mean the AFR file is not on b38, or that its
# indels are represented differently, rather than that the variants are genuinely absent in this scan
sapply(afr,nrow)
# ibd  cd  uc 
# 526 526 526 

##################################################################
### effect size, standard error, p-value and MAF in AFR

# Same construction as the per-ancestry loop above: effect/SE/p come from the scan of the trait the signal
# was taken from, the frequency always from the IBD scan (the three files carry essentially the same
# control frequencies, and this keeps one frequency per variant).
effect<-rep(NA_real_,nrow(all))
stderr<-rep(NA_real_,nrow(all))
pvalue<-rep(NA_real_,nrow(all))

for(tr in traits){
  i<-which(all$trait==tr)
  if(length(i)==0) next
  j<-match(all$MarkerName[i],afr[[tr]]$MarkerName)
  effect[i]<-afr[[tr]]$beta[j]
  stderr[i]<-afr[[tr]]$se[j]
  pvalue[i]<-afr[[tr]]$p[j]
}

j<-match(all$MarkerName,afr[["ibd"]]$MarkerName)
freq<-afr[["ibd"]]$a2freq[j]

all$Effect_afr<-effect
all$StdErr_afr<-stderr
all$pvalue_afr<-pvalue
all$maf_afr<-pmin(freq,1-freq)
all$n_afr<-afr[["ibd"]]$n[j]          # per variant sample size, for the record - not used in the formulas

# signals with usable effect size and MAF in AFR
sum(!is.na(all$Effect_afr) & !is.na(all$maf_afr))
summary(all$n_afr)

# prevalence of the trait the signal was taken from, in the African American population
k<-as.numeric(pop_prevalence["afr",][all$trait])
all$k_afr<-k
all$r2obs_afr<-b_logit_to_r2_obs(all$Effect_afr,all$maf_afr)
all$r2lib_afr<-b_logit_to_r2_lib(all$Effect_afr,all$maf_afr,k,sample_prevalence)
all$r2obs_unb_afr<-b_logit_to_r2_obs(all$Effect_afr,all$maf_afr,all$StdErr_afr)
all$r2lib_unb_afr<-b_logit_to_r2_lib(all$Effect_afr,all$maf_afr,k,sample_prevalence,all$StdErr_afr)
all$z_afr<-all$Effect_afr/all$StdErr_afr

summary(all$r2lib_afr)

rbind(plug_in  =c(EUR=sum(all$r2lib_eur,na.rm=TRUE),    AFR=sum(all$r2lib_afr,na.rm=TRUE)),
      corrected=c(EUR=sum(all$r2lib_unb_eur,na.rm=TRUE),AFR=sum(all$r2lib_unb_afr,na.rm=TRUE)))

##################################################################
### replication of the EUR index variants in AFR

# Same definitions as for SAS/EAS: "replicated" is nominally significant (p<0.05) in AFR, and a variant
# that is absent from the AFR scan or sits below the frequency floor never had the chance to replicate,
# so it gets its own class. With a single non-EUR population there is no "absent in one of two" class.
#
# The floor is 0.5% here, not the 0.001 used for SAS/EAS. The African American scan has n ~3,800, so MAF
# 0.001 is about 8 copies of the minor allele in the whole scan: a variant just above that floor would be
# counted as tested and not replicated while having essentially no power to replicate, which would move
# variance out of the "never had the chance" class and into "not replicated". The AFR files are not
# filtered on frequency themselves (they carry rows at effect_allele_frequency 0), so this is entirely a
# choice made here - set it back to maf_floor to get the SAS/EAS convention.
# 0.5% rather than 1%: at 1%, two convincing AFR replications fall below the floor (chr16:50712015:C:T, NOD2,
# MAF 0.0098, p=0.0035; chr1:161532189:A:G, MAF 0.0070, p=0.0020), i.e. they would be called replicated
# in a population the floor says could not test them. At 0.5% three replicated variants are still below
# it (chr1:67182913:G:A, IL23R, MAF 0.0015; chr17:5337424:G:A, 0.0005; chr8:80201954:A:C, 0.00025) and
# stay replicated, since the replicated class takes priority over the floor, as in SAS/EAS.
maf_floor_afr<-0.005

all$replicated_afr<-!is.na(all$pvalue_afr) & all$pvalue_afr<0.05
all$testable_afr<-!is.na(all$maf_afr) & all$maf_afr>=maf_floor_afr
# supported / heterogeneous / opposite direction, as for SAS and EAS (set_support_flags above). As there,
# these classes take priority over the MAF floor, so the AFR figure counts the 3 nominally significant
# variants below 0.5% and can be 1-2 higher than the "supported" column of the per-ancestry table, which
# counts only the variants AFR could test.
set_support_flags("afr")

# the class name quotes the floor, so the legend cannot drift from the number actually used
absent_class_afr<-sprintf("Absent / MAF<%s in AFR",format(maf_floor_afr))
all$replication_afr<-ifelse(all$supported_afr,"Supported in AFR",
                     ifelse(all$heterogeneous_afr,"Heterogeneous",
                     ifelse(all$opposite_afr,"Opposite direction",
                     ifelse(all$testable_afr,"Not replicated",absent_class_afr))))
replication_levels_afr<-c("Supported in AFR","Heterogeneous","Opposite direction","Not replicated",absent_class_afr)
all$replication_afr<-factor(all$replication_afr,levels=replication_levels_afr)
# legend and source data labels, as replication_labels above
replication_labels_afr <- setNames(c("Supported in AFR",
                                     sprintf("P < 0.05, same direction, heterogeneous (P_het < 0.05/%d)",nrow(all)),
                                     "P < 0.05, opposite direction to EUR",
                                     "Not detected (P > 0.05) in AFR",
                                     sprintf("Absent or MAF < %s in AFR", format(maf_floor_afr))),
                                   replication_levels_afr)
label_replication_afr <- local({ lab <- replication_labels_afr; function(x) unname(lab[x]) })
label_replication_afr_n <- local({
  n <- table(all$replication_afr)
  lab <- setNames(sprintf("%s (n = %d)",replication_labels_afr,as.integer(n[names(replication_labels_afr)])),
                  names(replication_labels_afr))
  function(x) unname(lab[x])
})
table(all$replication_afr,useNA="ifany")
        #  Supported in AFR             Heterogeneous        Opposite direction 
        #                64                         0                         6 
        #    Not replicated Absent / MAF<0.005 in AFR 
        #               416                       133 

# power of the AFR non-detected variants, as for SAS/EAS (power_at, power_threshold above)
all$power_afr<-ifelse(all$testable_afr,power_at(all$Effect_eur,all$StdErr_afr),NA_real_)
nd_afr<-all[which(all$replication_afr=="Not replicated"),]
cat(sprintf("Not detected in AFR: %d variants; %d (%.1f%%) with >= %.0f%% power; %d between 50%% and %.0f%%; %d below 50%%\n",
            nrow(nd_afr), sum(nd_afr$power_afr>=power_threshold,na.rm=TRUE),
            100*mean(nd_afr$power_afr>=power_threshold,na.rm=TRUE), 100*power_threshold,
            sum(nd_afr$power_afr>=0.5 & nd_afr$power_afr<power_threshold,na.rm=TRUE), 100*power_threshold,
            sum(nd_afr$power_afr<0.5,na.rm=TRUE)))
summary(nd_afr$power_afr)
nd_afr[which(nd_afr$power_afr>=power_threshold),c("MarkerName","phenotype","Effect_eur","Effect_afr","pvalue_afr","power_afr")]

# how the index variants sit relative to the floor, to see what the choice is doing
summary(all$maf_afr)
table(cut(all$maf_afr,c(0,0.001,0.01,0.05,0.5),include.lowest=TRUE),useNA="ifany")

# of the AFR variants at p<0.05, how many point the same way as EUR
table(concordant=sign(all$Effect_afr)==sign(all$Effect_eur),replicated=all$replicated_afr)
#           replicated
# concordant FALSE TRUE
#      FALSE   143    6
#      TRUE    313   64

##################################################################
### replication in SAS, EAS and AFR together, with no heterogeneity against EUR (added 2026-11-03)

# The 41.2% above ("In at least one") is P < 0.05 in SAS or EAS, with no condition on the effect itself.
# Here AFR is added, and the definition is tightened step by step: the same direction as EUR, then no
# heterogeneity between the EUR and that population's effect. Heterogeneity is a two-estimate Cochran's
# Q on 1 df, Q = (b_anc - b_eur)^2 / (se_anc^2 + se_eur^2), on the same allele (A2) and the same trait
# scan per signal (all$trait) as everything above. It is tested at P >= 0.05 (no heterogeneity at the
# nominal level - the strict reading) and at P >= 0.05/619, step 63's threshold for the MR-MEGA
# heterogeneity. Two caveats: EUR is the discovery scan, so its effects carry some winner's curse and a
# smaller non-EUR effect is partly expected; and a P_het >= threshold is absence of evidence - in the small
# AFR scan (n ~3,800) wide SEs make heterogeneity hard to detect, so the no-het condition removes little
# there.
# het_p and het_bonf are defined with the figure classes (set_support_flags) near the top.
pops<-c(sas="SAS",eas="EAS",afr="AFR")
for(a in names(pops)){
  all[[paste0("p_het_",a)]]<-het_p(all[[paste0("Effect_",a)]],all[[paste0("StdErr_",a)]],all$Effect_eur,all$StdErr_eur)
  all[[paste0("concordant_",a)]]<-sign(all[[paste0("Effect_",a)]])==sign(all$Effect_eur)
}
stopifnot(het_bonf==0.05/nrow(all))   # set with the figure classes; nrow(all) must not have changed since

# Which signals are counted. 20 of the 619 (classes new_cojo_supervised_gw_significant_multiancestry_*,
# step 41's "recapture") were selected because they reach 5e-8 in the EUR+EAS+SAS meta-analysis and not in
# EUR alone, so SAS/EAS data are part of their discovery and their support there is not independent of it.
# Decision (2026-11-03): the tables describe SUPPORT per ancestry, not replication, and count all 619 - the
# same denominator as Figure 1's sankey - with the 20 given on a line of their own for the footnote
# ("20 signals were identified in the EUR+EAS+SAS meta-analysis; their support in SAS and EAS is not
# independent of their discovery"). To restrict to the signals discovered in EUR alone instead, set
# sel<-which(all$discovered_eur_only).
if(!"class_signal_final_exome" %in% names(all))
  stop("class_signal_final_exome is not in the joint table - it is needed to set aside the signals discovered in EUR+EAS+SAS")
all$discovered_eur_only<-!grepl("multiancestry",all$class_signal_final_exome)
sel<-seq_len(nrow(all)); n_sel<-length(sel)
cat(sprintf("signals counted: %d; of them discovered in EUR+EAS+SAS only (footnote): %d\n",
            n_sel,sum(!all$discovered_eur_only)))
rep_defs<-c(p05="P < 0.05",
            dir="P < 0.05, same direction as EUR",
            het05="P < 0.05, same direction, no heterogeneity (P_het >= 0.05)",
            hetbonf=sprintf("P < 0.05, same direction, no heterogeneity (P_het >= 0.05/%d)",nrow(all)))
rep_in<-function(a,d){
  r<-all[[paste0("replicated_",a)]]
  if(d=="p05") return(r)
  r<-r & (all[[paste0("concordant_",a)]] %in% TRUE)
  if(d=="dir") return(r)
  ph<-all[[paste0("p_het_",a)]]
  r & !is.na(ph) & ph>=(if(d=="het05") 0.05 else het_bonf)
}
# the figures' "Supported" classes and the tables' supported column must be the same definition
for(a in names(pops)) stopifnot(identical(rep_in(a,"hetbonf"),all[[paste0("supported_",a)]]))
n_all<-nrow(all)
fmt<-function(x) sprintf("%d (%.1f%%)",sum(x),100*sum(x)/n_sel)
replication_3pop<-do.call(rbind,lapply(names(rep_defs),function(d){
  r<-sapply(names(pops),function(a) rep_in(a,d))[sel,,drop=FALSE]
  data.frame(definition=rep_defs[[d]],
             SAS=fmt(r[,"sas"]),EAS=fmt(r[,"eas"]),AFR=fmt(r[,"afr"]),
             `SAS or EAS`=fmt(r[,"sas"]|r[,"eas"]),
             `SAS, EAS or AFR`=fmt(rowSums(r)>=1),
             `AFR only (not SAS/EAS)`=fmt(r[,"afr"] & !(r[,"sas"]|r[,"eas"])),
             `all three`=fmt(rowSums(r)==3),
             check.names=FALSE)
}))
cat(sprintf("Support for the %d signals in SAS, EAS and AFR, by definition (%% of %d) - the cross-ancestry columns are secondary:\n",n_sel,n_sel))
print(replication_3pop,row.names=FALSE,right=FALSE)
# the 20 discovered in EUR+EAS+SAS, for the footnote: how many of them are supported (P < 0.05, same direction,
# P_het >= 0.05/619) in each ancestry - in SAS/EAS partly built in by their discovery, in AFR independent
multi<-which(!all$discovered_eur_only)
cat(sprintf("of the %d signals discovered in EUR+EAS+SAS, supported in SAS %d, EAS %d (not independent of discovery), AFR %d\n",
            length(multi),sum(rep_in("sas","hetbonf")[multi]),sum(rep_in("eas","hetbonf")[multi]),sum(rep_in("afr","hetbonf")[multi])))
# FIRST RUN, superseded: on all 619 signals, before the 20 multi-ancestry-discovered ones were set aside
# (the first row's "SAS or EAS", 255 (41.2%), is the "In at least one" of replication_summary above, which
# also counts all 619). 2026-11-03 (n = 619):
#  definition                                             SAS        EAS         AFR        SAS or EAS  SAS, EAS or AFR AFR only all three
#  P < 0.05                                               65 (10.5%) 229 (37.0%) 70 (11.3%) 255 (41.2%) 285 (46.0%)     30       8
#  P < 0.05, same direction as EUR                        61 (9.9%)  229 (37.0%) 64 (10.3%) 251 (40.5%) 279 (45.1%)     28       8
#  P < 0.05, same direction, no het (P_het >= 0.05)       52 (8.4%)  173 (27.9%) 54 (8.7%)  199 (32.1%) 230 (37.2%)     31       4
#  P < 0.05, same direction, no het (P_het >= 0.05/619)   61 (9.9%)  216 (34.9%) 64 (10.3%) 240 (38.8%) 270 (43.6%)     30       6
# (superseded) 270 (43.6%) - nominal in at least one of SAS/EAS/AFR, same direction, P_het >= 0.05/619 (step 63's
# threshold). Heterogeneous at 0.05/619: SAS 0, EAS 13 (10 of them with a LARGER EAS effect, e.g.
# chr9:114801407 0.39 vs 0.12 - not winner's curse), AFR 1 (chr21:35350264, opposite direction).
# "AFR only" is against SAS/EAS under the same definition, so it can grow as the definition tightens.
# (chain B run 2026-11-19, after the step 42 re-classification):
# Support for the 619 signals in SAS, EAS and AFR, by definition (% of 619) - the cross-ancestry columns are secondary:
#  definition                                                     SAS
#  P < 0.05                                                       66 (10.7%)
#  P < 0.05, same direction as EUR                                62 (10.0%)
#  P < 0.05, same direction, no heterogeneity (P_het >= 0.05)     53 (8.6%)
#  P < 0.05, same direction, no heterogeneity (P_het >= 0.05/619) 61 (9.9%)
#  EAS         AFR        SAS or EAS  SAS, EAS or AFR AFR only (not SAS/EAS)
#  227 (36.7%) 70 (11.3%) 255 (41.2%) 286 (46.2%)     31 (5.0%)
#  227 (36.7%) 64 (10.3%) 251 (40.5%) 279 (45.1%)     28 (4.5%)
#  172 (27.8%) 54 (8.7%)  199 (32.1%) 230 (37.2%)     31 (5.0%)
#  214 (34.6%) 64 (10.3%) 239 (38.6%) 269 (43.5%)     30 (4.8%)
#  all three
#  8 (1.3%)
#  8 (1.3%)
#  4 (0.6%)
#  6 (1.0%)
# of the 20 signals discovered in EUR+EAS+SAS, supported in SAS 2, EAS 16 (not independent of discovery), AFR 2
fwrite(replication_3pop,paste0(path_plots,"Supplementary_Table_replication_eur_index_variants_sas_eas_afr.tsv"),
       sep="\t",quote=FALSE)

# how many of the 619 each population could test at all (MAF floors 0.001 SAS/EAS, 0.005 AFR), to read
# the percentages against
sapply(c(sas="testable_sas",eas="testable_eas",afr="testable_afr"),function(v) sum(all[[v]]))
sum(all$testable_sas | all$testable_eas | all$testable_afr)

# the variants nominally significant but heterogeneous against EUR (P_het < 0.05/619), per population
for(a in names(pops)){
  h<-intersect(sel,which(all[[paste0("replicated_",a)]] & all[[paste0("p_het_",a)]]<het_bonf))
  cat(sprintf("%s: %d variant(s) at P < 0.05 but heterogeneous against EUR (P_het < 0.05/%d)\n",pops[[a]],length(h),n_all))
  if(length(h)) print(all[h,c("MarkerName","phenotype",paste0(c("Effect_","StdErr_","pvalue_"),"eur"),
                              paste0(c("Effect_","StdErr_","pvalue_","p_het_"),a))])
}

##################################################################
### direction concordance and observed vs expected replication, per population (added 2026-11-03)

# The main table: support per ancestry, over the signals in sel (all 619, above). A count at P < 0.05 mixes chance with power: with no true effect, 2.5% of the tested variants
# reach P < 0.05 in the EUR direction, and how many of the rest reach it depends mostly on the size of each
# scan. So, per population, over the variants it could test (testable_*: MAF floor 0.001 SAS/EAS, 0.005 AFR,
# and an effect estimate present):
#   concordant  - same sign as EUR, whatever the p-value; sign test against 50% (one-sided, binom.test).
#                 Uses every tested variant and no threshold, so it does not depend on power the same way.
#   observed    - P < 0.05 and the same sign as EUR.
#   supported   - observed, and no heterogeneity against EUR (P_het >= 0.05/619): the column to report.
#   expected    - the number of those expected if the EUR effect held in that population: the sum over the
#                 tested variants of the power to reach P < 0.05 in the EUR direction, pnorm(|b_eur|/se_anc
#                 - 1.96). EUR is the discovery scan, so its effects carry some winner's curse: this is an
#                 upper bound, and observed/expected somewhat below 1 is expected even with shared effects.
#   by chance   - 0.025 x tested: the observed count if no variant had any effect in that population.
#   heterogeneous - P_het < 0.05/619 against EUR among all tested variants (not only the replicated ones),
#                 and how many of those have the larger |effect| in that population.
conc_tab<-do.call(rbind,lapply(names(pops),function(a){
  b<-all[[paste0("Effect_",a)]]; se<-all[[paste0("StdErr_",a)]]
  t<-intersect(sel,which(all[[paste0("testable_",a)]] & !is.na(b) & !is.na(se) & se>0))
  same<-sign(b[t])==sign(all$Effect_eur[t])
  obs<-sum(all[[paste0("replicated_",a)]][t] & same)
  sup<-sum(rep_in(a,"hetbonf")[t])
  expd<-sum(pnorm(abs(all$Effect_eur[t])/se[t]-qnorm(0.975)))
  ph<-all[[paste0("p_het_",a)]][t]; het<-which(!is.na(ph) & ph<het_bonf)
  bt<-binom.test(sum(same),length(t),0.5,alternative="greater")
  data.frame(population=pops[[a]],tested=length(t),
             concordant=sprintf("%d (%.1f%%)",sum(same),100*mean(same)),sign_test_P=signif(bt$p.value,3),
             same_direction_P05=obs,supported=sprintf("%d (%.1f%%)",sup,100*sup/length(t)),
             expected_from_power=round(expd,1),supported_over_expected=round(sup/expd,2),
             expected_by_chance=round(0.025*length(t),1),
             heterogeneous=length(het),
             het_larger_in_pop=sum(abs(b[t][het])>abs(all$Effect_eur[t][het])),
             check.names=FALSE)
}))
cat(sprintf("Support per ancestry for the %d signals (%% of the signals each ancestry could test):\n",n_sel))
print(conc_tab,row.names=FALSE)
#  population tested  concordant sign_test_P same_direction_P05   supported
#         SAS    584 408 (69.9%)    1.67e-22                 62  61 (10.4%)
#         EAS    510 433 (84.9%)    1.79e-61                227 214 (42.0%)
#         AFR    483 351 (72.7%)    2.77e-24                 62  62 (12.8%)
#  expected_from_power supported_over_expected expected_by_chance heterogeneous
#                 78.7                    0.78               14.6             1
#                272.5                    0.79               12.8            19
#                112.7                    0.55               12.1             0
#  het_larger_in_pop
#                  1
#                 10
#                  0
# (chain B run 2026-11-19, after the step 42 re-classification)
fwrite(conc_tab,paste0(path_plots,"Supplementary_Table_support_per_ancestry_eur_index_variants_sas_eas_afr.tsv"),
       sep="\t",quote=FALSE)

# the same, restricted to the variants each population had >= 80% power for: concordance there is the
# cleanest test of shared effects, since a well-powered variant that is discordant is a real difference
conc_wp<-do.call(rbind,lapply(names(pops),function(a){
  b<-all[[paste0("Effect_",a)]]; se<-all[[paste0("StdErr_",a)]]
  t<-intersect(sel,which(all[[paste0("testable_",a)]] & !is.na(b) & !is.na(se) & se>0))
  t<-t[pnorm(abs(all$Effect_eur[t])/se[t]-qnorm(0.975))>=0.8]
  same<-sign(b[t])==sign(all$Effect_eur[t])
  data.frame(population=pops[[a]],well_powered=length(t),
             concordant=sprintf("%d (%.1f%%)",sum(same),100*mean(same)),
             replicated_same_direction=sum(all[[paste0("replicated_",a)]][t] & same),check.names=FALSE)
}))
cat("Restricted to variants with >= 80% power in that population:\n")
print(conc_wp,row.names=FALSE)

# EUR and AFR effect, 95% CI and p-value of chosen index variants, on the log-odds and the OR scale.
# The effect is of the EUR effect allele in both (AFR is allele-matched above) and comes from the scan of
# the trait the signal was taken from (all$trait). Add variants to the vector to look up more.
effect_ci<-function(markers,anc=c("eur","afr")){
  i<-match(markers,all$MarkerName)
  do.call(rbind,lapply(anc,function(a){
    b<-all[[paste0("Effect_",a)]][i]; se<-all[[paste0("StdErr_",a)]][i]
    data.frame(MarkerName=markers,ancestry=toupper(a),trait=all$trait[i],
               maf=all[[paste0("maf_",a)]][i],beta=b,se=se,beta_lo95=b-qnorm(0.975)*se,beta_hi95=b+qnorm(0.975)*se,
               OR=exp(b),OR_lo95=exp(b-qnorm(0.975)*se),OR_hi95=exp(b+qnorm(0.975)*se),
               pvalue=all[[paste0("pvalue_",a)]][i])
  }))
}
effect_ci(c("chr2:240628909:C:T"))
# chr2:240628909:C:T (GPR35), uc scan
#   EUR  beta 0.1647 (95% CI 0.1451 to 0.1843), OR 1.179 (1.156 to 1.202), p 5.13e-61
#   AFR  beta 0.3145 (95% CI 0.1816 to 0.4475), OR 1.370 (1.199 to 1.564), p 3.52e-06

##################################################################
### per variant table and the plotted set

# per_variant() with the label passed in rather than looked up in `ancestries`, so it also works for AFR,
# which is not one of the three ancestries in that list
per_variant_labelled<-function(dat,anc,label){
  res<-data.frame(MarkerName=dat$MarkerName,
                  phenotype=dat$phenotype,
                  trait=dat$trait,
                  maf=dat[[paste0("maf_",anc)]],
                  k=dat[[paste0("k_",anc)]],
                  pvalue=dat[[paste0("pvalue_",anc)]],
                  z=dat[[paste0("z_",anc)]],
                  r2obs=dat[[paste0("r2obs_",anc)]],
                  r2lib=dat[[paste0("r2lib_",anc)]],
                  r2obs_unb=dat[[paste0("r2obs_unb_",anc)]],
                  r2lib_unb=dat[[paste0("r2lib_unb_",anc)]],
                  ancestry=label,
                  stringsAsFactors=FALSE)
  res<-res[which(!is.na(res$r2lib)),]
  res<-res[order(res$r2lib,decreasing=TRUE),]
  return(res)
}

pv_afr<-rbind(per_variant_labelled(all,"eur","EUR"),
              per_variant_labelled(all,"afr","AFR"))
pv_afr$ancestry<-factor(pv_afr$ancestry,levels=c("EUR","AFR"))

# variants with an estimate in both scans - the only subset on which panel b is a paired comparison
n_anc_afr<-table(pv_afr$MarkerName)
shared_afr<-names(n_anc_afr)[which(n_anc_afr==2)]
length(shared_afr)

pv_afr$shared_across_ancestries<-pv_afr$MarkerName %in% shared_afr
pv_afr$replication<-factor(all$replication_afr[match(pv_afr$MarkerName,all$MarkerName)],
                           levels=replication_levels_afr)

# EUR keeps every index variant, AFR keeps the ones supported or heterogeneous in AFR (as in_bar_* for SAS/EAS;
# with one non-EUR population there is no conflict between classes, so this is all the detected ones in the
# EUR direction)
all$in_bar_afr<-all$supported_afr | all$heterogeneous_afr
pv_plot_afr<-pv_afr[which(pv_afr$ancestry=="EUR" |
                          (pv_afr$ancestry=="AFR" & all$in_bar_afr[match(pv_afr$MarkerName,all$MarkerName)] %in% TRUE)),]

totals_afr<-aggregate(r2lib~ancestry,data=pv_plot_afr,FUN=sum)
totals_afr$n_variants<-aggregate(r2lib~ancestry,data=pv_plot_afr,FUN=length)$r2lib
totals_afr

# how much of each bar is sampling noise - same columns as the `noise` block above
noise_afr<-do.call(rbind,lapply(split(pv_plot_afr,pv_plot_afr$ancestry,drop=TRUE),function(d) data.frame(
  ancestry   = d$ancestry[1],
  n_variants = nrow(d),
  n_no_se    = sum(is.na(d$r2lib_unb)),
  total      = sum(d$r2lib),
  total_unb  = sum(d$r2lib_unb,na.rm=TRUE),
  noise_pct  = 100*(1-sum(d$r2lib_unb,na.rm=TRUE)/sum(d$r2lib)),
  median_z   = median(abs(d$z),na.rm=TRUE),
  pct_z_lt_3 = 100*sum(d$r2lib[which(abs(d$z)<3)])/sum(d$r2lib))))
noise_afr

totals_afr$r2lib_unb<-noise_afr$total_unb[match(as.character(totals_afr$ancestry),
                                                as.character(noise_afr$ancestry))]

# stacking geometry, exactly as for p1: replication class first (first class on top), then contribution
pv_plot_afr<-pv_plot_afr[order(pv_plot_afr$ancestry,-as.integer(pv_plot_afr$replication),-pv_plot_afr$r2lib),]
pv_plot_afr$xpos<-as.integer(pv_plot_afr$ancestry)
pv_plot_afr<-do.call(rbind,lapply(split(pv_plot_afr,pv_plot_afr$ancestry,drop=TRUE),function(d){
  d$ymax<-cumsum(d$r2lib)
  d$ymin<-d$ymax-d$r2lib
  d
}))
totals_afr$xpos<-match(as.character(totals_afr$ancestry),levels(pv_plot_afr$ancestry))

# same highlighting rule as p1 (highlight_threshold / n_highlight / highlight_extra above)
top_slices_afr<-do.call(rbind,lapply(split(pv_plot_afr,pv_plot_afr$ancestry,drop=TRUE),function(d){
  d<-d[order(d$r2lib,decreasing=TRUE),]
  rbind(head(d,n_highlight),
        d[which(d$r2lib>highlight_threshold),],
        d[which(d$MarkerName %in% highlight_extra),])
}))
top_slices_afr<-top_slices_afr[!duplicated(top_slices_afr[,c("ancestry","MarkerName")]),]

# Effect, 95% CI and p-value in EUR, SAS, EAS and AFR of every highlighted variant, i.e. those explaining
# the most variance in at least one ancestry (top_slices for EUR/SAS/EAS, top_slices_afr for AFR).
# highlighted_in lists the bars the variant is named in; NA rows are variants absent from that scan.
top_markers<-unique(c(as.character(top_slices$MarkerName),as.character(top_slices_afr$MarkerName)))
top_hl<-rbind(top_slices[,c("MarkerName","ancestry")],
              top_slices_afr[top_slices_afr$ancestry=="AFR",c("MarkerName","ancestry")])
top_effects<-effect_ci(top_markers,anc=c("eur","sas","eas","afr"))
top_effects<-top_effects[order(match(top_effects$MarkerName,top_markers)),]
top_effects$highlighted_in<-sapply(top_effects$MarkerName,function(m)
  paste(unique(as.character(top_hl$ancestry[top_hl$MarkerName==m])),collapse=","))
top_effects$genes<-gene_label(top_effects$MarkerName)

# How far each non-EUR effect is from EUR, and how much of each slice allele frequency alone explains.
#  p_diff_eur     two-sided test of beta_anc = beta_eur, z = (b_anc - b_eur)/sqrt(se_anc^2 + se_eur^2).
#                 These variants were picked for being the largest slice in their bar, so a nominal p here
#                 is expected from the winner's curse alone; judge it against the number of tests.
#  r2lib          liability variance explained in that ancestry, as plotted (plug-in, own beta)
#  r2lib_eur_beta the same with the EUR beta in place of the ancestry's own, i.e. with that ancestry's MAF
#                 and prevalence only: what the slice would be if the effect were the EUR one
#  freq_share     r2lib_eur_beta / r2lib - the part of the slice that allele frequency and prevalence
#                 alone account for; well below 1 means the slice rests on a larger effect estimate
i_eur<-match(top_effects$MarkerName,all$MarkerName)
b_eur<-all$Effect_eur[i_eur]; se_eur<-all$StdErr_eur[i_eur]
top_effects$p_diff_eur<-ifelse(top_effects$ancestry=="EUR",NA_real_,
  2*pnorm(-abs((top_effects$beta-b_eur)/sqrt(top_effects$se^2+se_eur^2))))
anc_lc<-tolower(top_effects$ancestry)
top_effects$k<-sapply(seq_len(nrow(top_effects)),function(r) all[[paste0("k_",anc_lc[r])]][i_eur[r]])
top_effects$r2lib<-b_logit_to_r2_lib(top_effects$beta,top_effects$maf,top_effects$k,sample_prevalence)
top_effects$r2lib_eur_beta<-b_logit_to_r2_lib(b_eur,top_effects$maf,top_effects$k,sample_prevalence)
top_effects$freq_share<-top_effects$r2lib_eur_beta/top_effects$r2lib
top_effects

# Cochran's Q across the ancestries in which each variant was tested (inverse-variance weights, fixed
# effect), with I^2 = max(0,(Q-df)/Q). A small p_Q means the effect genuinely differs between ancestries.
top_het<-do.call(rbind,lapply(split(top_effects,top_effects$MarkerName),function(d){
  d<-d[!is.na(d$beta) & !is.na(d$se) & d$se>0,]
  w<-1/d$se^2; b_fe<-sum(w*d$beta)/sum(w)
  Q<-sum(w*(d$beta-b_fe)^2); df<-nrow(d)-1
  data.frame(MarkerName=d$MarkerName[1],genes=d$genes[1],highlighted_in=d$highlighted_in[1],
             n_ancestries=nrow(d),ancestries=paste(d$ancestry,collapse=","),
             beta_fe=b_fe,Q=Q,df=df,p_Q=if(df>0) pchisq(Q,df,lower.tail=FALSE) else NA_real_,
             I2=if(Q>0) max(0,(Q-df)/Q) else 0)
}))
top_het<-top_het[match(top_markers,top_het$MarkerName),]
top_het$p_Q_bonf<-pmin(1,top_het$p_Q*sum(!is.na(top_het$p_Q)))
top_het

#                              MarkerName                   genes highlighted_in
# chr1:67240275:G:A     chr1:67240275:G:A                   IL23R            EUR
# chr16:50729867:G:GC chr16:50729867:G:GC                    NOD2        EUR,SAS
# chr1:67214256:C:CT   chr1:67214256:C:CT                    <NA>        EUR,SAS
# chr5:40424324:A:C     chr5:40424324:A:C PTGER4, ENSG00000283286        EUR,AFR   (chain B: ENSG00000283286, PTGER4)
# chr1:19839478:C:T     chr1:19839478:C:T                    <NA>            EUR
# chr16:50712015:C:T   chr16:50712015:C:T                    NOD2            EUR
# chr2:102349607:G:A   chr2:102349607:G:A                    <NA>            SAS
# chr17:40608272:T:A   chr17:40608272:T:A                    <NA>            SAS
# chr20:44436388:A:C   chr20:44436388:A:C                    <NA>            SAS
# chr1:6459964:C:A       chr1:6459964:C:A       PLEKHG5, TNFRSF25            SAS
# chr10:62674522:A:G   chr10:62674522:A:G             ADO, ZNF365            SAS
# chr9:114801407:T:G   chr9:114801407:T:G                 TNFSF15            EAS
# chr12:116320361:C:G chr12:116320361:C:G                    <NA>            EAS
# chr1:67182913:G:A     chr1:67182913:G:A                   IL23R            EAS
# chr13:26957130:T:C   chr13:26957130:T:C                    <NA>            EAS
# chr4:38333446:G:A     chr4:38333446:G:A                    <NA>            EAS
# chr2:240628909:C:T   chr2:240628909:C:T                   GPR35            AFR
#                     n_ancestries      ancestries     beta_fe           Q df
# chr1:67240275:G:A              3     EUR,SAS,AFR -0.76365690   0.2706011  2
# chr16:50729867:G:GC            3     EUR,SAS,AFR  1.10398777   5.9472893  2
# chr1:67214256:C:CT             4 EUR,SAS,EAS,AFR  0.26876194  71.6698834  3
# chr5:40424324:A:C              4 EUR,SAS,EAS,AFR  0.23750469  12.6196097  3
# chr1:19839478:C:T              4 EUR,SAS,EAS,AFR  0.21416044   7.5286454  3
# chr16:50712015:C:T             3     EUR,SAS,AFR  0.60039678   0.7422235  2
# chr2:102349607:G:A             4 EUR,SAS,EAS,AFR -0.10759738  12.7843964  3
# chr17:40608272:T:A             3     EUR,SAS,AFR  0.34662283   5.6847966  2
# chr20:44436388:A:C             4 EUR,SAS,EAS,AFR  0.18263646   4.5094124  3
# chr1:6459964:C:A               4 EUR,SAS,EAS,AFR -0.09123402  21.0644225  3
# chr10:62674522:A:G             4 EUR,SAS,EAS,AFR  0.16842837   4.5005920  3
# chr9:114801407:T:G             4 EUR,SAS,EAS,AFR  0.15379753 166.1635071  3
# chr12:116320361:C:G            4 EUR,SAS,EAS,AFR -0.06076146  24.3752202  3
# chr1:67182913:G:A              4 EUR,SAS,EAS,AFR -0.48123220  12.0387634  3
# chr13:26957130:T:C             4 EUR,SAS,EAS,AFR  0.14489428  29.5171304  3
# chr4:38333446:G:A              4 EUR,SAS,EAS,AFR  0.16101908  44.5373003  3
# chr2:240628909:C:T             4 EUR,SAS,EAS,AFR  0.16760838   4.7894807  3
#                              p_Q        I2     p_Q_bonf
# chr1:67240275:G:A   8.734533e-01 0.0000000 1.000000e+00
# chr16:50729867:G:GC 5.111667e-02 0.6637123 8.689834e-01
# chr1:67214256:C:CT  1.873392e-15 0.9581414 3.184766e-14
# chr5:40424324:A:C   5.535783e-03 0.7622747 9.410830e-02
# chr1:19839478:C:T   5.682698e-02 0.6015219 9.660587e-01
# chr16:50712015:C:T  6.899668e-01 0.0000000 1.000000e+00
# chr2:102349607:G:A  5.126836e-03 0.7653389 8.715622e-02
# chr17:40608272:T:A  5.828571e-02 0.6481844 9.908571e-01
# chr20:44436388:A:C  2.114523e-01 0.3347249 1.000000e+00
# chr1:6459964:C:A    1.020823e-04 0.8575798 1.735399e-03
# chr10:62674522:A:G  2.122375e-01 0.3334210 1.000000e+00
# chr9:114801407:T:G  8.567443e-36 0.9819455 1.456465e-34
# chr12:116320361:C:G 2.085613e-05 0.8769242 3.545541e-04
# chr1:67182913:G:A   7.251546e-03 0.7508050 1.232763e-01
# chr13:26957130:T:C  1.743585e-06 0.8983641 2.964095e-05
# chr4:38333446:G:A   1.160359e-09 0.9326407 1.972610e-08
# chr2:240628909:C:T  1.878776e-01 0.3736273 1.000000e+00


fwrite(top_het,paste0(path_plots,"Supplementary_Table_top_variance_variants_heterogeneity_eur_sas_eas_afr.tsv.gz"),
       col.names=T,row.names=F,quote=F,sep="\t")
fwrite(top_effects,paste0(path_plots,"Supplementary_Table_top_variance_variants_effect_eur_sas_eas_afr.tsv.gz"),
       col.names=T,row.names=F,quote=F,sep="\t")
top_slices_afr$ymid<-(top_slices_afr$ymin+top_slices_afr$ymax)/2
top_slices_afr$bar_total<-totals_afr$r2lib[match(as.character(top_slices_afr$ancestry),
                                                 as.character(totals_afr$ancestry))]
# variant, then its effector gene(s), then the contribution - the gene line is dropped for a variant that
# has none, so those labels stay two lines as in p1
top_slices_afr$genes<-gene_label(top_slices_afr$MarkerName)
# (drawn with geom_richtext: <br> breaks the line, <i> sets the gene names in italic)
top_slices_afr$label<-sprintf("%s<br>%s%.3f (%.0f%%)",top_slices_afr$MarkerName,
                              ifelse(is.na(top_slices_afr$genes),"",
                                     paste0("<i>",top_slices_afr$genes,"</i><br>")),
                              top_slices_afr$r2lib,
                              100*top_slices_afr$r2lib/top_slices_afr$bar_total)

# a bit more than p1's 0.045: the labels are three lines high now that they carry the gene
min_label_gap_afr<-0.06*max(totals_afr$r2lib)
top_slices_afr<-do.call(rbind,lapply(split(top_slices_afr,top_slices_afr$ancestry,drop=TRUE),function(d){
  d$spread_y<-spread_labels(d$ymid,min_label_gap_afr)
  d
}))
top_slices_afr$nudge_x<-0
top_slices_afr$nudge_y<-top_slices_afr$spread_y

top_slices_afr[,c("ancestry","MarkerName","genes","trait","maf","pvalue","r2lib","bar_total")]

aggregate(r2lib~ancestry+replication,data=pv_plot_afr,FUN=function(x) c(n=length(x),total=sum(x)))

# is the per-variant contribution larger in EUR? paired over the variants estimated in both
wide_afr<-reshape(pv_afr[which(pv_afr$MarkerName %in% shared_afr),c("MarkerName","ancestry","r2lib")],
                  idvar="MarkerName",timevar="ancestry",direction="wide")
wilcox.test(wide_afr$r2lib.EUR,wide_afr$r2lib.AFR,paired=TRUE)

pv_afr$genes<-gene_label(pv_afr$MarkerName)      # carried into the source data as well as onto the labels

fwrite(transform(pv_afr,replication=label_replication_afr(as.character(replication))),
       paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_eur_afr.tsv.gz"),
       col.names=TRUE,row.names=FALSE,quote=FALSE,sep="\t")


### PLOTS - EUR vs AFR

# AFR gets its own colour (teal) for the ancestry points. The supported class uses the same plum as
# "Supported in SAS and EAS" above rather than the teal, which is too close to the Figure 1 controls green;
# heterogeneous and opposite direction take the same browns as in the SAS/EAS figure.
# named off replication_levels_afr rather than spelled out, so the absent class keeps its colour when
# maf_floor_afr changes the text of that level
replication_colors_afr <- setNames(c("#40004B","#8C510A","#DFC27D","#BBBBBB","#4D4D4D"),replication_levels_afr)

ancestry_colors_afr <- c(
  EUR = "#004488",
  AFR = "#009988"
)

if(make_bar_plots){
  ## as p1, with two bars: bar height is the total liability variance explained by the index variants in that
  ## scan, each slice is one variant, coloured by whether it is nominally significant (p<0.05) in AFR. EUR
  ## shows every index variant - light grey is variance carried by variants the AFR scan could test and that
  ## did not replicate, dark grey by variants absent or below MAF 0.001 in AFR, which never had the chance.
  ## The AFR bar contains only its own replicated variants. The dashed line is that bar's total with the
  ## sampling noise in the effect sizes removed (bhat^2 - SE^2); the gap above it is noise, and it is much
  ## wider on the AFR bar, which is a p<0.05 selection in a scan of ~3,800 samples (see noise_afr).
  p4 <- ggplot(pv_plot_afr) +
    geom_rect(aes(xmin=xpos-bar_half, xmax=xpos+bar_half, ymin=ymin, ymax=ymax, fill=replication),
              colour="white", linewidth=0.05) +
    geom_rect(data=top_slices_afr, aes(xmin=xpos-bar_half, xmax=xpos+bar_half, ymin=ymin, ymax=ymax),
              fill=NA, colour="black", linewidth=0.45) +
    geom_segment(data=top_slices_afr, aes(x=xpos+bar_half, xend=xpos+bar_half+0.07+nudge_x,
                                          y=ymid, yend=ymid+nudge_y),
                 colour="black", linewidth=0.25) +
    geom_richtext(data=top_slices_afr, aes(x=xpos+bar_half+0.09+nudge_x, y=ymid+nudge_y, label=label),
               hjust=0, size=2.2, lineheight=0.9,
               fill="white", colour="black", label.size=0.1, label.padding=unit(c(0.2,0.45,0.2,0.2),"lines")) +
    geom_segment(data=totals_afr, aes(x=xpos-bar_half, xend=xpos+bar_half, y=r2lib_unb, yend=r2lib_unb),
                 linetype="22", linewidth=0.35, colour="black") +
    geom_text(data=totals_afr, aes(x=xpos, y=r2lib, label=sprintf("%.3f\n(n=%d)",r2lib,n_variants)),
              vjust=-0.3, size=3, lineheight=0.9) +
    scale_x_continuous(breaks=seq_along(levels(pv_plot_afr$ancestry)), labels=levels(pv_plot_afr$ancestry),
                       expand=expansion(add=c(0.6,1.1))) +
    scale_y_continuous(expand=expansion(mult=c(0,0.15))) +
    theme_gwas +
    scale_fill_manual(values=replication_colors_afr, labels=label_replication_afr_n, drop=FALSE) +
    guides(fill=guide_legend(nrow=1)) +
    xlab("Ancestry") +
    ylab("Variance explained (liability scale)")

  ## where the difference comes from: per-variant contribution of the same variants in the two scans
  p5 <- ggplot(pv_afr[which(pv_afr$MarkerName %in% shared_afr),], aes(x=ancestry, y=r2lib, color=ancestry)) +
    geom_boxplot(outlier.shape=NA, width=0.5) +
    geom_jitter(shape=20, width=0.15, alpha=0.5) +
    scale_y_log10() +
    theme_gwas +
    scale_color_manual(values=ancestry_colors_afr) +
    xlab("Ancestry") +
    ylab("Variance explained per variant (liability scale)")

  p6<-ggarrange(p4,p5,ncol=2,widths=c(2,1),labels=c("a","b"),legend="bottom")
  print(p6)

  ggsave(
    paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_eur_afr.png"),
    p6,
    width = 180,
    height = 80,
    dpi = 600,
    units = c("mm"),
    limitsize = T,scale=2
  )
}


##################################################################
### SANKEY VERSION OF THE EUR vs AFR PANEL

# As p3, with one branch instead of two: EUR on the left, AFR on the right, one ribbon per index variant
# replicated in AFR, entering at its EUR contribution and leaving at its AFR one. The ribbons do not
# conserve flow - the taper IS the attenuation from EUR to AFR - and the two grey EUR blocks have no
# ribbon leaving them, that being the variance which does not carry over.
axis_x_afr<-c(EUR=0, AFR=2)

# one fixed slice order on both axes (replication class, then EUR contribution descending), so no ribbon
# crosses its neighbours; `half`, `gap_frac`, ribbon() and spread_labels() are the ones defined for p3
slice_rank_afr<-order(order(all$replication_afr,-ifelse(is.na(all$r2lib_eur),0,all$r2lib_eur)))

blocks_afr<-function(r2,keep,axis_label){
  use<-which(keep & !is.na(r2) & r2>0)
  d<-data.frame(id=all$MarkerName[use],replication=all$replication_afr[use],
                h=r2[use],rank=slice_rank_afr[use],n=1)
  agg<-aggregate(cbind(h,n)~id+replication,data=d,FUN=sum)
  agg$rank<-aggregate(rank~id+replication,data=d,FUN=min)$rank
  agg<-agg[order(agg$replication,agg$rank),]
  gap<-gap_frac*sum(agg$h)
  off<-c(0,head(cumsum(agg$h),-1))+cumsum(c(0,as.numeric(diff(as.integer(agg$replication))!=0)))*gap
  data.frame(axis=axis_label,x=as.numeric(axis_x_afr[axis_label]),
             id=agg$id,replication=agg$replication,
             total=agg$h,n=agg$n,ymin=off,ymax=off+agg$h)
}

bar_afr<-rbind(blocks_afr(all$r2lib_eur,rep(TRUE,nrow(all)),"EUR"),
               blocks_afr(all$r2lib_afr,all$in_bar_afr,"AFR"))

b1<-bar_afr[bar_afr$axis=="EUR",]
b2<-bar_afr[bar_afr$axis=="AFR",]
keep_afr<-intersect(b1$id,b2$id)                  # only slices present on both axes get a ribbon
b1<-b1[match(keep_afr,b1$id),]; b2<-b2[match(keep_afr,b2$id),]
rib_afr<-ribbon(b1,b2,half,axis_x_afr["AFR"]-half)
rib_afr$replication<-factor(rib_afr$replication,levels=replication_levels_afr)

# bar labels sit at the real top of the bar (max ymax), not at the sum of the slices: the blocks carry a
# gap at every class change, so the bar is taller than the variance it stacks
tot_lab_afr<-aggregate(cbind(total,n)~axis+x,data=bar_afr,FUN=sum)
bar_top_afr<-aggregate(ymax~axis,data=bar_afr,FUN=max)
tot_lab_afr$ytop<-bar_top_afr$ymax[match(tot_lab_afr$axis,bar_top_afr$axis)]
tot_lab_afr

# the same slices highlighted as in p4
bar_hl_afr<-bar_afr[which(paste(bar_afr$axis,bar_afr$id) %in%
                          paste(as.character(top_slices_afr$ancestry),top_slices_afr$MarkerName)),]
bar_hl_afr$ymid<-(bar_hl_afr$ymin+bar_hl_afr$ymax)/2
# variant plus its effector gene(s), as on p4 but without the contribution, which the block area shows
bar_hl_afr$genes<-gene_label(bar_hl_afr$id)
bar_hl_afr$label<-ifelse(is.na(bar_hl_afr$genes),bar_hl_afr$id,
                         paste0(bar_hl_afr$id,"<br><i>",bar_hl_afr$genes,"</i>"))
bar_hl_afr$nudge_y<-0
if(nrow(bar_hl_afr)>0) bar_hl_afr<-do.call(rbind,lapply(split(bar_hl_afr,bar_hl_afr$axis,drop=TRUE),function(d){
  d$nudge_y<-spread_labels(d$ymid,0.07*max(tot_lab_afr$total))
  d
}))
bar_hl_afr

p7 <- ggplot() +
  geom_polygon(data=rib_afr, aes(x,y,group=grp,fill=replication), alpha=0.7) +
  # no lines between the per-variant slices: with ~600 slices per bar, PDF viewers draw any line at least a
  # pixel wide, so the lines cover the bar (white washes it out, black darkens it); each class is a solid block
  geom_rect(data=bar_afr[which(bar_afr$total>0),],
            aes(xmin=x-half,xmax=x+half,ymin=ymin,ymax=ymax,fill=replication),
            colour=NA) +
  # highlighted slices are outlined in black, except on the three darkest fills - the plum of "Supported in AFR",
  # the dark brown of the heterogeneous class and the dark grey of the absent class - where the outline is white
  geom_rect(data=bar_hl_afr, aes(xmin=x-half,xmax=x+half,ymin=ymin,ymax=ymax,
                            colour=ifelse(as.character(replication) %in% c("Supported in AFR","Heterogeneous",absent_class_afr),"white","black")),
            fill=NA, linewidth=0.4) +
  scale_colour_identity() +
  geom_segment(data=bar_hl_afr, aes(x=x+half, xend=x+half+0.09, y=ymid, yend=ymid+nudge_y),
               colour="black", linewidth=0.25) +
  geom_richtext(data=bar_hl_afr, aes(x=x+half+0.12, y=ymid+nudge_y, label=label),
             hjust=0, size=2, fill="white", colour="black",
             label.size=0.1, label.padding=unit(c(0.2,0.45,0.2,0.2),"lines")) +
  geom_text(data=tot_lab_afr, aes(x=x, y=ytop, label=sprintf("%s\n(n=%d)",axis,n)),
            size=2.7, lineheight=0.95, vjust=-0.45) +
  scale_fill_manual(values=replication_colors_afr, labels=label_replication_afr_n, drop=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(0.01,0.16))) +
  # the right-hand expansion is only room for the labels of the rightmost bar (they reach ~0.55 units past
  # its edge); raise it if a longer label gets clipped, lower it to pull the legend in closer
  scale_x_continuous(breaks=NULL, expand=expansion(add=c(0.3,0.85))) +
  theme_gwas +
  theme(legend.position="right", legend.text=element_text(size=7),
        legend.box.spacing=unit(2,"pt"), legend.margin=margin(0,0,0,0)) +
  # no y axis: the variance explained is on each ancestry's own liability scale (own prevalence), so the
  # bar heights are not directly comparable between ancestries - which is also why the label above each bar
  # gives only the ancestry and the number of variants, not the total
  theme(axis.line.y=element_blank(), axis.ticks.y=element_blank(), axis.text.y=element_blank()) +
  guides(fill=guide_legend(ncol=1)) +
  xlab("") +
  ylab(NULL)

ggsave(
  paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_eur_afr_sankey.png"),
  p7,
  width = 130,
  height = 95,
  dpi = 600,
  units = c("mm"),
  limitsize = T,scale=2
)


##################################################################
### Heterogeneity of the variants that explain the most variance in some population (reported, not plotted)
#
# The variants highlighted in any bar (top_slices: EUR/SAS/EAS, top_slices_afr: EUR/AFR - more than
# highlight_threshold of the liability variance in that ancestry, or the largest in the bar). For each, in the
# trait the signal is read in (all$trait):
#   - MR-MEGA (EUR + EAS + SAS, --pc 1, step 35): ancestry-correlated heterogeneity (chi-square, 1 df) and
#     residual heterogeneity, at 0.05/n signals as in step 63. AFR is not in the MR-MEGA meta-analysis.
#   - pairwise test of beta_anc = beta_EUR, z = (b_anc - b_eur)/sqrt(se_anc^2 + se_eur^2), per non-EUR
#     ancestry, to show which population drives a heterogeneous signal - and, for AFR, the only test there is.
# A large share of the variance in one population with no heterogeneity says the effect is shared and the
# difference in variance explained comes from allele frequency; heterogeneity says the effect itself differs
# (or the lead variant tags the causal one differently).
het_threshold<-0.05/nrow(all)
mrmega_col<-function(stem) vapply(seq_len(nrow(all)),function(i)
  if(is.na(all$trait[i])) NA_real_ else as.numeric(all[[sprintf(stem,all$trait[i])]][i]),numeric(1))
all$p_ancestry_het_mrmega<-pchisq(mrmega_col("chisq_ancestry_het_%s_eur_tier_2_eas_sas_mrmega"),1,lower.tail=FALSE)
all$p_residual_het_mrmega<-mrmega_col("P-value_residual_het_%s_eur_tier_2_eas_sas_mrmega")
for(anc in c("sas","eas","afr"))
  all[[paste0("p_diff_eur_",anc)]]<-2*pnorm(-abs((all[[paste0("Effect_",anc)]]-all$Effect_eur)/
                                                  sqrt(all[[paste0("StdErr_",anc)]]^2+all$StdErr_eur^2)))

hl_all<-rbind(top_slices[,c("ancestry","MarkerName")],top_slices_afr[,c("ancestry","MarkerName")])
hl_vars<-unique(hl_all$MarkerName)
highlighted_in<-tapply(as.character(hl_all$ancestry),hl_all$MarkerName,function(x) paste(sort(unique(x)),collapse=","))

het_tab<-all[match(hl_vars,all$MarkerName),
             c("MarkerName","phenotype","trait","r2lib_eur","r2lib_sas","r2lib_eas","r2lib_afr",
               "Effect_eur","Effect_sas","Effect_eas","Effect_afr",
               "p_ancestry_het_mrmega","p_residual_het_mrmega","p_diff_eur_sas","p_diff_eur_eas","p_diff_eur_afr")]
het_tab$genes<-gene_label(het_tab$MarkerName)            # the effector genes, as on the sankey labels
het_tab$highlighted_in<-highlighted_in[het_tab$MarkerName]
het_tab$heterogeneous<-ifelse(!is.na(het_tab$p_ancestry_het_mrmega) & het_tab$p_ancestry_het_mrmega<het_threshold,"ancestry (MR-MEGA)",
                       ifelse(!is.na(het_tab$p_residual_het_mrmega) & het_tab$p_residual_het_mrmega<het_threshold,"residual only (MR-MEGA)",
                       ifelse(pmin(het_tab$p_diff_eur_sas,het_tab$p_diff_eur_eas,het_tab$p_diff_eur_afr,na.rm=TRUE)<0.05/length(hl_vars),
                              "pairwise vs EUR only","none")))
het_tab<-het_tab[order(het_tab$heterogeneous=="none",het_tab$p_ancestry_het_mrmega),]

cat(sprintf("Highlighted variants: %d; heterogeneous: %d by MR-MEGA ancestry heterogeneity, %d residual only, %d only in a pairwise test against EUR (P < 0.05/%d), %d none\n",
            nrow(het_tab), sum(het_tab$heterogeneous=="ancestry (MR-MEGA)"), sum(het_tab$heterogeneous=="residual only (MR-MEGA)"),
            sum(het_tab$heterogeneous=="pairwise vs EUR only"), length(hl_vars), sum(het_tab$heterogeneous=="none")))
print(format(het_tab[,c("MarkerName","genes","phenotype","highlighted_in","r2lib_eur","r2lib_sas","r2lib_eas","r2lib_afr",
                        "Effect_eur","Effect_sas","Effect_eas","Effect_afr","p_ancestry_het_mrmega","p_residual_het_mrmega",
                        "p_diff_eur_sas","p_diff_eur_eas","p_diff_eur_afr","heterogeneous")],digits=3),row.names=FALSE)
fwrite(het_tab,paste0(path_plots,"Supplementary_Figure_proportion_variance_per_variant_highlighted_heterogeneity.tsv"),sep="\t")

# Highlighted variants: 16; heterogeneous: 4 by MR-MEGA ancestry heterogeneity, 2 residual only, 4 only in a pairwise test against EUR (P < 0.05/16), 6 none
#           MarkerName                   genes       phenotype highlighted_in
#   chr9:114801407:T:G                 TNFSF15 IBD_unsaturated            EAS
#   chr1:67214256:C:CT                      NA   IBD_saturated        EUR,SAS
#    chr4:38333446:G:A                      NA   IBD_saturated            EAS
#   chr13:26957130:T:C                      NA   IBD_saturated            EAS
#    chr5:40424324:A:C PTGER4, ENSG00000283286   IBD_saturated        AFR,EUR   (chain B: ENSG00000283286, PTGER4)
#  chr12:116320361:C:G                      NA IBD_unsaturated            EAS
#     chr1:6459964:C:A       PLEKHG5, TNFRSF25   IBD_saturated            SAS
#   chr2:102349607:G:A                      NA              CD            SAS
#    chr1:67240275:G:A                   IL23R   IBD_saturated            EUR
#   chr16:50712015:C:T                    NOD2   IBD_saturated            EUR
#    chr1:67182913:G:A                   IL23R IBD_unsaturated            EAS
#  chr16:50729867:G:GC                    NOD2   IBD_saturated        EUR,SAS
#   chr10:62674522:A:G             ADO, ZNF365   IBD_saturated            SAS
#    chr1:19839478:C:T                      NA   IBD_saturated            EUR
#   chr20:44436388:A:C                      NA   IBD_saturated            SAS
#   chr2:240628909:C:T                   GPR35   IBD_saturated            AFR
#  r2lib_eur r2lib_sas r2lib_eas r2lib_afr Effect_eur Effect_sas Effect_eas
#   0.000768  6.35e-05  0.006810  2.42e-04     0.1218     0.0471      0.394
#   0.003946  4.30e-03  0.000406  9.25e-04     0.3027     0.3568      0.105
#   0.000171  2.79e-04  0.002604  2.07e-04     0.1157     0.1067      0.328
#   0.000528  4.09e-04  0.002614  1.86e-04     0.1263     0.1167      0.285
#   0.003175  7.96e-04  0.000391  3.56e-03     0.2467     0.1543      0.140
#   0.000115  5.41e-04  0.003621  1.69e-04    -0.0581     0.1584     -0.396
#   0.000121  4.91e-03  0.000136  2.33e-07    -0.0825    -0.6847     -0.274
#   0.000536  5.77e-03  0.000673  3.00e-04    -0.1002    -0.4122     -0.138
#   0.006909  7.20e-04        NA  1.34e-03    -0.7649    -0.6602         NA
#   0.002568        NA        NA  6.73e-04     0.6004     2.3364         NA
#   0.000198  4.92e-04  0.002791  1.74e-03    -0.3707    -1.1309     -0.569
#   0.004467  3.73e-03        NA  2.18e-04     1.1070     3.8228         NA
#   0.001386  2.70e-03  0.001447  3.37e-04     0.1651     0.2933      0.199
#   0.002602  1.68e-03  0.002302  1.59e-04     0.2141     0.2209      0.257
#   0.001825  3.50e-03  0.000828  9.96e-04     0.1798     0.3204      0.218
#   0.001052  3.75e-04  0.001055  4.62e-03     0.1647     0.1578      0.166
#  Effect_afr p_ancestry_het_mrmega p_residual_het_mrmega p_diff_eur_sas
#     0.12510              1.49e-36              1.47e-02       3.37e-01
#     0.14649              9.87e-16              4.44e-02       5.59e-01
#     0.07147              2.32e-10              1.57e-01       9.39e-01
#     0.09784              1.30e-07              3.00e-01       9.02e-01
#     0.27053              6.31e-04              2.93e-01       3.19e-01
#    -0.16187              2.99e-03              2.02e-03       1.55e-02
#    -0.00383              3.37e-02              2.42e-03       2.64e-05
#    -0.08838              8.22e-02              3.16e-02       1.11e-03
#    -0.66056              1.19e-01              3.46e-08       8.22e-01
#     0.58322              7.65e-01              1.85e-05       3.91e-01
#    -2.20165              4.42e-03              1.38e-01       2.11e-01
#     0.53382              1.01e-01              1.03e-04       1.02e-01
#     0.10310              2.05e-01              8.25e-03       1.75e-01
#     0.05530              2.25e-01              3.17e-03       9.31e-01
#     0.15636              3.84e-01              2.35e-02       5.76e-02
#     0.31455              8.84e-01              7.74e-02       9.49e-01
#  p_diff_eur_eas p_diff_eur_afr           heterogeneous
#        1.42e-37        0.96931      ancestry (MR-MEGA)
#        1.04e-15        0.00171      ancestry (MR-MEGA)
#        1.55e-10        0.41152      ancestry (MR-MEGA)
#        6.64e-08        0.78393      ancestry (MR-MEGA)
#        7.61e-04        0.62672    pairwise vs EUR only
#        2.60e-05        0.43592    pairwise vs EUR only
#        1.77e-01        0.50615    pairwise vs EUR only
#        1.23e-01        0.82918    pairwise vs EUR only
#              NA        0.63831 residual only (MR-MEGA)
#              NA        0.93169 residual only (MR-MEGA)
#        3.85e-03        0.09131                    none
#              NA        0.07098                    none
#        2.32e-01        0.28508                    none
#        2.19e-01        0.01567                    none
#        3.55e-01        0.75717                    none
# (chain B run 2026-11-19, after the step 42 re-classification); was 17 variants (chr17:40608272:T:A no longer highlighted, chr1:6459964:C:A now IBD_saturated)


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_stage3_step67.Rout
# index variants with an effector gene 346 (was 352); genes per signal 1: 179, 2: 75, 3: 33, 4: 28, 5: 14, 6: 5, 7: 7,
# 8: 2, 9: 2, 19: 1. Variance / ancestry results unchanged.
