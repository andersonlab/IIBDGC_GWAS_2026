# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 60 - CONSOLIDATE THE TABLE OF ALL INDEPENDENT SIGNALS
###
### Adds to the joint table of independent signals:
###   - SAS and EUR tier 2 allele frequencies (all samples, cases, controls) for IBD, CD and UC, from the
###     per-chromosome meta-analysis files;
###   - the EAS (SiKJ, regenie) summary statistics for IBD, CD and UC - alleles harmonised to the joint
###     table's A1/A2, so that BETA_<pheno>_eas and A2FREQ_ibd_eas are for the same A2 as the EUR columns.
### and writes the "_join_conditinal_model" table read by steps 61-63, 67 and scripts/other/.
###
### Output columns are those of the previous version of this script, plus:
###   LOG10P_<pheno>_eas    regenie's -log10 p: P-value_<pheno>_eas = 10^-LOG10P underflows to 0 beyond ~1e-308
###   eas_alleles_flipped   TRUE where the EAS file had the alleles the other way round (BETA negated,
###                         A2FREQ complemented); NA where its alleles did not match A1/A2 at all, in which
###                         case the EAS columns are set to NA
###
### Rows are sorted by MarkerName, as merge() left them in the previous version. The African American (NIDDK) scan is not merged here - step 67
### reads it from stage 2 with its own allele matching.
###############################################################################################################

# Setup (run in shell before starting R):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=8000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R

library(data.table)

rm(list = ls())

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_tables <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/")
pheno <- c("ibd", "cd", "uc")

# LOAD THE INDEPENDENT SIGNALS
# see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_38_2_define_independent_signals_using_as_ref_cojo_agnostic_results.R
in_file <- paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz")
out_file <- paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz")

all <- fread(in_file)
dim(all)
# [1] 619 210

stopifnot(all(c("MarkerName", "chr") %in% names(all)))
n_in <- nrow(all)

# The joint table has no plain A1/A2 columns (only per-ancestry ones, e.g. A1_eur_tier_2 / A2_eur_tier_2), so the
# alleles used to harmonise the EAS statistics are taken from MarkerName (chr<chr>:<pos>:<A1>:<A2>, A1 reference,
# A2 alternative = effect allele of the EUR columns), checked against the EUR tier 2 alleles where present, and
# dropped again before writing (fixed 2026-11-13: the A1/A2 check stopped the script, so it had never written).
had_a1a2 <- all(c("A1", "A2") %in% names(all))
if (!had_a1a2) {
  ma <- tstrsplit(all$MarkerName, ":", fixed = TRUE)
  stopifnot(length(ma) == 4, !anyNA(ma[[3]]), !anyNA(ma[[4]]))
  all[, `:=`(A1 = ma[[3]], A2 = ma[[4]])]
  rm(ma)
  if (all(c("A1_eur_tier_2", "A2_eur_tier_2") %in% names(all))) {
    chk_eur <- all[!is.na(A1_eur_tier_2) & !is.na(A2_eur_tier_2)]
    cat(sprintf("MarkerName alleles vs A1/A2_eur_tier_2: %d markers compared, %d same order, %d swapped, %d other\n",
                nrow(chk_eur), chk_eur[A1 == A1_eur_tier_2 & A2 == A2_eur_tier_2, .N],
                chk_eur[A1 == A2_eur_tier_2 & A2 == A1_eur_tier_2, .N],
                chk_eur[!(A1 == A1_eur_tier_2 & A2 == A2_eur_tier_2) & !(A1 == A2_eur_tier_2 & A2 == A1_eur_tier_2), .N]))
    # expected: all in the same order
    rm(chk_eur)
  }
}

cols_to_drop <- c("exclude", "var_id", "deviance_model_0", "deviance_model_1", "deviance_model_2",
  "deviance_model_3", "deviance_model_4", "pvalue_m1_m4", "pvalue_m2_m4", "pvalue_m3_m4",
  "pvalue_m1_m0", "pvalue_m2_m0", "pvalue_m3_m0", "model_1", "class", "class_signal",
  "class_signal_final", "variants_in_ld_r2_0.1")
drop <- intersect(cols_to_drop, names(all))
if (length(drop)) all[, (drop) := NULL]

markers <- unique(all$MarkerName)


##############################################
# 1.- SAS AND EUR TIER 2 ALLELE FREQUENCIES

# one ancestry: the A2 frequency (all, cases, controls) of every marker of the table, for each phenotype,
# from the per-chromosome meta-analysis files <chr>_<pheno>_<file_pattern>
load_freq_by_ancestry <- function(markers, chrs, file_pattern, suffix) {
  dat <- NULL
  for (ph in pheno) {
    files <- sprintf("%spost_imputation/2022/analysis/metaanalysis/%s/%d_%s_%s", path_gwas, ph, chrs, ph, file_pattern)
    miss <- files[!file.exists(files)]
    if (length(miss)) stop(suffix, " ", ph, ": missing ", paste(basename(miss), collapse = ", "))
    tmp <- rbindlist(lapply(files, function(f) {
      x <- fread(f, header = TRUE)
      x[MarkerName %in% markers,
        .(MarkerName, A2FREQ = avgA2FREQ, A2FREQ_CASES = avgA2FREQ_CASES, A2FREQ_CONTROLS = avgA2FREQ_CONTROLS)]
    }))
    if (anyDuplicated(tmp$MarkerName)) stop(suffix, " ", ph, ": duplicated MarkerName in the frequency files")
    setnames(tmp, 2:4, paste(names(tmp)[2:4], ph, suffix, sep = "_"))
    # keep a marker present for any phenotype (an inner join would drop its other phenotypes' frequencies)
    dat <- if (is.null(dat)) tmp else merge(dat, tmp, by = "MarkerName", all = TRUE)
    cat(sprintf("%s %s: %d of %d markers\n", suffix, ph, nrow(tmp), length(markers)))
  }
  dat
}

chrs <- sort(unique(all$chr[!is.na(all$chr)]))

dat_sas <- load_freq_by_ancestry(markers, chrs,
  file_pattern = "meta_sas_tier_2_noGC_PCs_firthse_formatted_A2_effect_and_alternative_with_per_sample_rate_and_avgA2freq_withNeff.txt.gz",
  suffix = "sas_tier_2")
all <- merge(all, dat_sas, by = "MarkerName", all.x = TRUE)

dat_eur <- load_freq_by_ancestry(markers, chrs,
  file_pattern = "meta_eur_tier_2_noGC_PCs_firthse_formatted_A2_effect_and_alternative_with_per_sample_rate_and_avgA2freq_withNeff.txt.gz",
  suffix = "eur_tier_2")
all <- merge(all, dat_eur, by = "MarkerName", all.x = TRUE)


##############################################
# 2.- EAS SUMMARY STATISTICS (SiKJ, regenie)

# regenie: ALLELE1 is the tested allele, BETA and A1FREQ are for it, LOG10P is -log10 p. ALLELE1 is
# called A2 here (the effect allele of the joint table), then checked against the table's A1/A2 below.
eas <- NULL
for (ph in pheno) {
  f <- paste0(path_gwas, "post_imputation/2022/analysis/stage_2_summary_statistics/eas_iibdgc/",
              ph, "/ibd_EAS_SiKJ_meta_", ph, ".regenie.gz")
  if (!file.exists(f)) stop("missing ", f)
  tmp <- fread(f, header = TRUE)[ID %in% markers]
  if (anyDuplicated(tmp$ID)) stop("EAS ", ph, ": duplicated ID")
  tmp <- tmp[, .(MarkerName = ID, Position_b38 = GENPOS, A1 = ALLELE0, A2 = ALLELE1,
                 A2FREQ = A1FREQ, BETA, SE, `P-value` = 10^(-LOG10P), LOG10P)]
  if (is.null(eas)) {
    setnames(tmp, c("Position_b38", "A1", "A2"), paste0(c("Position_b38", "A1", "A2"), "_eas"))
    stat <- setdiff(names(tmp), c("MarkerName", "Position_b38_eas", "A1_eas", "A2_eas"))
  } else {
    # alleles and position come from the IBD file; the other phenotypes must agree with it
    chk <- merge(eas[, .(MarkerName, A1_eas, A2_eas)], tmp[, .(MarkerName, A1, A2)], by = "MarkerName")
    n_bad <- chk[A1_eas != A1 | A2_eas != A2, .N]
    if (n_bad > 0) stop("EAS ", ph, ": ", n_bad, " marker(s) with alleles ordered differently from the IBD file")
    fill <- tmp[, .(MarkerName, f_pos = Position_b38, f_a1 = A1, f_a2 = A2)]   # for markers not in the IBD file
    tmp[, c("Position_b38", "A1", "A2", "A2FREQ") := NULL]
    stat <- setdiff(names(tmp), "MarkerName")
  }
  setnames(tmp, stat, paste(stat, ph, "eas", sep = "_"))
  if (is.null(eas)) eas <- tmp else {
    eas <- merge(eas, tmp, by = "MarkerName", all = TRUE)
    eas[fill, on = "MarkerName", `:=`(Position_b38_eas = fcoalesce(Position_b38_eas, i.f_pos),
                                      A1_eas = fcoalesce(A1_eas, i.f_a1), A2_eas = fcoalesce(A2_eas, i.f_a2))]
  }
  cat(sprintf("EAS %s: %d of %d markers\n", ph, nrow(tmp), length(markers)))
}

# harmonise to the joint table's A1/A2: same order kept, swapped flipped, anything else set to NA
al <- merge(unique(all[, .(MarkerName, A1, A2)]), eas[, .(MarkerName, A1_eas, A2_eas)], by = "MarkerName")
if (anyDuplicated(al$MarkerName)) stop("a MarkerName with more than one A1/A2 in the joint table")
al[, eas_alleles_flipped := fifelse(A1_eas == A1 & A2_eas == A2, FALSE,
                            fifelse(A1_eas == A2 & A2_eas == A1, TRUE, NA))]
eas <- merge(eas, al[, .(MarkerName, eas_alleles_flipped)], by = "MarkerName", all.x = TRUE)
cat(sprintf("EAS alleles: %d as in the joint table, %d swapped (flipped), %d not matching (set to NA)\n",
            eas[eas_alleles_flipped == FALSE, .N], eas[eas_alleles_flipped == TRUE, .N], eas[is.na(eas_alleles_flipped), .N]))

beta_cols <- paste("BETA", pheno, "eas", sep = "_")
eas_stat_cols <- grep("_eas$", names(eas), value = TRUE)
for (b in intersect(beta_cols, names(eas))) eas[eas_alleles_flipped == TRUE, (b) := -get(b)]
eas[eas_alleles_flipped == TRUE, A2FREQ_ibd_eas := 1 - A2FREQ_ibd_eas]
eas[eas_alleles_flipped == TRUE, c("A1_eas", "A2_eas") := .(A2_eas, A1_eas)]
eas[is.na(eas_alleles_flipped), (setdiff(eas_stat_cols, c("Position_b38_eas", "A1_eas", "A2_eas"))) := NA]

all <- merge(all, eas, by = "MarkerName", all.x = TRUE)


##############################################
# 3.- CHECKS AND WRITE

stopifnot(nrow(all) == n_in)
if (!had_a1a2) all[, c("A1", "A2") := NULL]

# how much of each ancestry made it in, per phenotype
cover <- rbindlist(lapply(pheno, function(ph) data.table(
  pheno = ph,
  eur_freq = sum(!is.na(all[[paste0("A2FREQ_CONTROLS_", ph, "_eur_tier_2")]])),
  sas_freq = sum(!is.na(all[[paste0("A2FREQ_CONTROLS_", ph, "_sas_tier_2")]])),
  eas_beta = sum(!is.na(all[[paste0("BETA_", ph, "_eas")]])))))
cat(sprintf("rows: %d; markers with data, per phenotype:\n", nrow(all)))
print(cover)

fwrite(all, out_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
cat("written:", out_file, "\n")

q("no")
