# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S1: COHORTS, ARRAYS, SAMPLES AND VARIANTS FROM PRE-QC TO ANALYSIS
###
### One row per genotyping batch (user, 2026-11-10). Base: s1_cohorts_curated.tsv (next to this script): the cohort
### table as supplied by the user (cohort, ancestry, data shared, array, array group, tier, build, pre-QC variants and
### samples), with continuation rows' cohort / ancestry / data shared filled down. The Tier column is carried
### verbatim (user: do not relabel tiers). Two curation columns link each batch to the QC pipeline:
###   qc_study       the study name used in QC (steps 10-30); Tier 2 rows have none
###   subcohort_fam  pre-QC .fam file(s) of the batch, relative to pre_imputation/QC/, ";"-separated, when one QC study
###                  holds several batches (ANZIBDC, UKIBDGC HCE, Kiel / Austria / SIBDCS, NIDDK old GWAS); counts are
###                  then split by sample membership. Empty = all samples of the QC study
### Rows that share both qc_study and subcohort_fam (NIDDK UC 317 + 550; Sweden IBD x2) share their counts:
### counts_shared_rows says how many rows; do not sum them.
###
### Counts added (Tier 1; samples by IID):
###   per study / batch (all ancestries):
###     n_samples_postqc        after per-study sample and variant QC (step 24 .fam)
###     n_dup_within_study      removed as duplicates / MZ twins within the study (step 25)
###     n_dup_across_studies    removed as duplicates across studies (KING kinship > 0.45; steps 12.3 / 25, evaluate_relatedness_IIBDGC_step25.R
###                             hierarchy: discordant phenotype -> all removed; else newer GWAS > older; good > bad array;
###                             cohort rules (CCFA / McCauley / CEDARS, Kiel); then lower missingness)
###     n_samples_postqc_dedup  after both (step 25 _interstudy .fam); n_variants_postqc: its .bim (QC study level)
###   European, pre-imputation:
###     n_samples_eur_postqc_preimp / n_variants_eur_postqc_preimp: step 27 <study>_postqc_preimp_eur (samples
###                             restricted to the deduplicated set)
###     n_related_across_arrays relatives (kinship > 0.177) removed across array groups (step 28: kept on the higher-priority
###                             array, gsa > affymetrix6 > humancoreexome > affymetrix500 > humanomni1 > quad610 >
###                             illumina550 > illumina370 > illuminaexome)
###     n_excluded_other        other step 30 exclusions (Finnish studies - FinnGen overlap; Johns Hopkins samples; sex 0;
###                             no phenotype; incomplete covariates): n_samples_eur_postqc_preimp - related - analysed
###     n_analysed, n_ibd_cases, n_controls, n_cd_cases, n_uc_cases: REGENIE input (step 31, eur_all): phenotype files
###                             <array>_all_studies_merged_eur_all_phenotype_{ibd,cd,uc} with a complete covariate row
###   per array group (the group the study was merged into; European):
###     array_group_merged      from the step 27 / 28 study lists; checked against the curated array_group
###     array_n_samples_postqc_preimp / array_n_variants_postqc_preimp: merged genotyped data
###                             <array>_all_studies_merged_eur (.fam restricted to the deduplicated set; .bim = variants
###                             shared across the group's studies, the imputation input)
###     array_n_analysed, array_n_ibd_cases, array_n_controls, array_n_cd_cases, array_n_uc_cases
### Tier 2 rows: computed columns NA (summary statistics only), except n_analysed / n_ibd_cases / n_controls / n_cd_cases /
### n_uc_cases, filled from the curated counts used in the meta-analysis (t2_* columns; East Asian studies: Liu, Liu, Gao et
### al., Nat Genet; deCODE: scripts/tier_2_datasets/decode.R). duplicate_resolution: see the block below.
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

path_qc  <- paste0(path_gwas, "pre_imputation/QC/")
path_imp <- paste0(path_gwas, "post_imputation/2022/")
qc_base  <- "_hg19_noind_posstr_nodup_flip_sexcheck_missinghh_nochry_scr0.8_vcr0.8_scr0.95_vcr0.95_vcr0.98maf0.01_nomissidiscrep_perstudy_hwe_het_sexcheck_step24"

# array groups and their studies (step 28)
array_studies <- list(
  illumina370 = c("belgium_inf1_old_gwas", "belgium_inf2_old_gwas", "swedish_uc_old_gwas", "niddk_old_gwas"),
  affymetrix6 = c("german_affy6_old_gwas", "norway_affy6_old_gwas", "gwas2"),
  humanomniexpress = "australia_omniexome", affymetrix500 = "gwas1", humancoreexome = "all_hce",
  humanomni1 = "pittsburgh_gsa", quad610 = "spain_gsa",
  gsa = c("italy_gsa", "kiel_austria_sibdcs_gsa", "netherlands_gsa", "slovenia_gsa", "sweden_gsa", "niddk_broad_gsa",
          "niddk_feinstein_gsa", "basque_gsa", "prism_nfe_gsa", "lithuania_gsa", "belgium_louis_gsa", "belgium_franchimont_gsa",
          "belgium_vermeire_gsa", "mccauley_gsa", "ccfa_gsa", "cedars_gsa", "bernstein_gsa", "farkkila_gsa", "franchimont_gsa",
          "franke_gsa", "hyams_protect_gsa", "lewis_sparc_gsa", "mccauley_new_gsa", "mcgovern_gsa", "moayyedi_imagine_gsa",
          "newberry_share_gsa", "niddk_cho_gsa", "niddk_duerr_gsa", "niddk_rioux_gsa", "niddk_silverberg_gsa", "palotie_hus_gsa",
          "pekow_share_gsa", "rioux_igenomed_gsa", "sands_msccr_gsa", "stampfer_gsa", "vermeire_gsa", "weersma_gsa",
          "xavier_prism_gsa", "xavier_share_gsa"),
  illuminaexome = c("prism_nfe_gwas", "helmsley_prism_gsa", "helmsley_xavier_prism_gsa"))
study_array <- setNames(rep(names(array_studies), lengths(array_studies)), unlist(array_studies))
stopifnot(!anyDuplicated(names(study_array)))
# curated array_group labels that differ from the pipeline names
array_label <- c("Illumina Infinium Exome" = "illuminaexome")

cur <- fread(file.path(script_dir, "s1_cohorts_curated.tsv"), sep = "\t", colClasses = "character", na.strings = c("", "NA"))
stopifnot(identical(names(cur), c("cohort", "ancestry", "sharable_data", "array", "array_group", "tier", "build",
                                  "n_variants_preqc", "n_samples_preqc", "qc_study", "subcohort_fam", "note",
                                  "reference", "t2_n_ibd_cases", "t2_n_controls", "t2_n_cd_cases", "t2_n_uc_cases", "imputation_panel",
                                  "t2_n_cd_controls", "t2_n_uc_controls")))
cur[, row_id := .I]
cat(sprintf("curated rows: %d (%d with a QC study)\n", nrow(cur), sum(!is.na(cur$qc_study))))
bad_study <- setdiff(na.omit(cur$qc_study), names(study_array))
if (length(bad_study)) stop("S1: qc_study not in any array group: ", paste(bad_study, collapse = ", "), call. = FALSE)

# readers: stop with the full list of missing files at the end of each block rather than at the first one
missing_files <- character(0)
read_ids <- function(f, col = 2) {
  if (!file.exists(f)) { missing_files <<- c(missing_files, f); return(NULL) }
  as.character(fread(f, header = FALSE, select = col, colClasses = "character")[[1]])
}
n_lines <- function(f) {
  if (!file.exists(f)) { missing_files <<- c(missing_files, f); return(NA_integer_) }
  as.integer(system(paste("wc -l <", shQuote(f)), intern = TRUE))
}
stop_if_missing <- function(what) {
  if (length(missing_files)) stop("S1 (", what, "): ", length(missing_files), " input file(s) missing:\n  ",
                                  paste(unique(missing_files), collapse = "\n  "), call. = FALSE)
}

# ---- per study: sample sets through QC and deduplication -------------------------------------------------------
studies <- unique(na.omit(cur$qc_study))
ids <- list()
for (s in studies) {
  f24   <- paste0(path_qc, s, "/", s, qc_base, ".fam")
  fwith <- paste0(path_qc, s, "/", s, qc_base, "_step25_nodupsample_perstudy.fam")
  finter <- paste0(path_qc, s, "/", s, qc_base, "_step25_nodupsample_perstudy_interstudy.fam")
  feur  <- paste0(path_qc, s, "/", s, "_postqc_preimp_eur.fam")
  ids[[s]] <- list(postqc = read_ids(f24), within = read_ids(fwith),
                   # ccfa_gsa was replaced entirely by lewis_sparc_gsa (step 30): no _interstudy file is expected
                   dedup = if (s == "ccfa_gsa" && !file.exists(finter)) character(0) else read_ids(finter),
                   eur = if (s == "ccfa_gsa" && !file.exists(feur)) character(0) else read_ids(feur),
                   n_var_dedup = if (s == "ccfa_gsa" && !file.exists(sub("fam$", "bim", finter))) NA_integer_ else n_lines(sub("fam$", "bim", finter)),
                   n_var_eur = if (s == "ccfa_gsa" && !file.exists(sub("fam$", "bim", feur))) NA_integer_ else n_lines(sub("fam$", "bim", feur)))
}
# sub-cohort membership (pre-QC .fam, IID = column 2)
sub_ids <- lapply(seq_len(nrow(cur)), function(i) {
  if (is.na(cur$subcohort_fam[i])) return(NULL)
  unique(unlist(lapply(strsplit(cur$subcohort_fam[i], ";")[[1]], function(f) read_ids(paste0(path_qc, f)))))
})
# related across arrays (step 28; column V1 = sample ID, as used by step 30) and the REGENIE inputs (step 31)
f_rel <- paste0(path_imp, "analysis/list_related_samples_across_arrays_toexclude_eur")
rel <- if (file.exists(f_rel)) as.character(fread(f_rel, colClasses = "character")$V1) else { missing_files <- c(missing_files, f_rel); NULL }
groups <- unique(study_array[studies])
analysed <- list(); arr <- list()
for (a in groups) {
  pf <- function(ph) paste0(path_imp, a, "/phenotype_data/", a, "_all_studies_merged_eur_all_phenotype_", ph)
  fcov <- paste0(path_imp, a, "/phenotype_data/", a, "_all_studies_merged_eur_all_covariate_sex_PCs")
  fs <- c(sapply(c("ibd", "cd", "uc"), pf), fcov)
  miss <- fs[!file.exists(fs)]
  if (length(miss)) { missing_files <- c(missing_files, miss); next }
  ph <- Reduce(function(x, y) merge(x, y, by = c("FID", "IID"), all = TRUE),
               lapply(c("ibd", "cd", "uc"), function(p) fread(pf(p), colClasses = list(character = c("FID", "IID")))))
  cov <- fread(fcov, colClasses = list(character = c("FID", "IID")))
  cov_ok <- cov$IID[complete.cases(cov)]
  ph[, analysed := !is.na(ibd) & IID %in% cov_ok]
  cat(sprintf("%s: phenotype rows %d, IBD non-missing %d, with complete covariates %d\n", a, nrow(ph), sum(!is.na(ph$ibd)), sum(ph$analysed)))
  analysed[[a]] <- ph[analysed == TRUE]
  fgeno <- paste0(path_imp, a, "/genotyped_data/", a, "_all_studies_merged_eur")
  arr[[a]] <- list(fam = read_ids(paste0(fgeno, ".fam")), n_var = n_lines(paste0(fgeno, ".bim")))
}
stop_if_missing("QC / phenotype inputs")

# ---- duplicate resolution (2026-11-10, user): for the samples a study lost as cross-study duplicates, the study where
# the copy was kept, and for the copies a study kept, the studies that lost theirs. From the KING table of all post-QC
# samples after within-study deduplication (iibdgc_merged_step25_plink.kin0, as evaluate_relatedness_IIBDGC_step25.R),
# duplicate pairs = kinship > 0.45. A removed sample with no kept copy anywhere was removed in all studies (discordant
# phenotype). Not written as a separate table (user: state the method in the legend)
f_kin <- paste0(path_qc, "relatedness/iibdgc_merged_step25_plink.kin0")
if (!file.exists(f_kin)) stop("S1: KING table missing: ", f_kin, call. = FALSE)
kin <- fread(f_kin, header = FALSE, colClasses = list(character = c(2, 4)))
setnames(kin, c("FID1", "IID1", "FID2", "IID2", "NSNP", "HETHET", "IBS0", "KINSHIP"))
kin <- kin[KINSHIP > 0.45]
id_study <- rbindlist(lapply(names(ids), function(s) data.table(IID = ids[[s]]$within, study = s)))
cat(sprintf("\nKING duplicate pairs (kinship > 0.45): %d; samples in more than one study's set: %d\n", nrow(kin), sum(duplicated(id_study$IID))))
id_study <- id_study[!duplicated(IID)]
dedup_all <- data.table(IID = unlist(lapply(ids, `[[`, "dedup")))
pairs <- rbind(kin[, .(a = IID1, b = IID2)], kin[, .(a = IID2, b = IID1)])
pairs[id_study, on = .(a = IID), study_a := i.study]
pairs[id_study, on = .(b = IID), study_b := i.study]
pairs <- pairs[!is.na(study_a) & !is.na(study_b) & study_a != study_b]
pairs[, a_kept := a %in% dedup_all$IID]
pairs[, b_kept := b %in% dedup_all$IID]
coh <- unique(cur[!is.na(qc_study), .(cohorts = paste(unique(cohort), collapse = " / ")), by = qc_study])
coh_name <- setNames(coh$cohorts, coh$qc_study)
fmt_n <- function(x) formatC(x, big.mark = ",", format = "d")
n_unpaired_total <- 0L
resolve <- function(s, k) {
  removed <- setdiff(ids[[s]]$within, ids[[s]]$dedup)
  if (!is.null(k)) removed <- intersect(removed, k)
  kept_here <- ids[[s]]$dedup
  if (!is.null(k)) kept_here <- intersect(kept_here, k)
  out <- character(0)
  if (length(removed)) {
    p <- pairs[a %in% removed]
    where <- p[b_kept == TRUE, .(study = study_b[1]), by = a]          # one kept copy per removed sample
    n_nopair <- length(setdiff(removed, p$a))                         # no duplicate pair in the KING table: check
    n_none <- length(setdiff(removed, where$a)) - n_nopair             # paired, but no copy kept anywhere
    if (is.null(k)) n_unpaired_total <<- n_unpaired_total + n_nopair
    tab <- where[, .N, by = study][order(-N)]
    n_base <- if (is.null(k)) length(ids[[s]]$within) else length(intersect(ids[[s]]$within, k))
    lead <- if (length(removed) == n_base && n_none == 0 && n_nopair == 0 && nrow(tab) == 1) paste0("fully contained in ", coh_name[[tab$study]], ": ") else ""
    parts <- c(if (nrow(tab)) paste0(fmt_n(tab$N), " kept in ", coh_name[tab$study]),
               if (n_none) paste0(fmt_n(n_none), " removed from all studies (discordant phenotype)"),
               if (n_nopair) paste0(fmt_n(n_nopair), " with no duplicate pair in the KING table"))
    out <- c(out, paste0(lead, fmt_n(length(removed)), " duplicate(s) removed: ", paste(parts, collapse = "; ")))
  }
  q <- pairs[a %in% kept_here & a_kept == TRUE & b_kept == FALSE, .(n = uniqueN(b)), by = study_b][order(-n)]
  if (nrow(q)) out <- c(out, paste0("kept here for duplicates removed from ", paste0(coh_name[q$study_b], " (", fmt_n(q$n), ")", collapse = ", ")))
  if (length(out)) paste(out, collapse = ". ") else NA_character_
}

# ---- counts per row ----------------------------------------------------------------------------------------------------
cnt <- function(x, keep) if (is.null(keep)) length(unique(x)) else length(intersect(unique(x), keep))
all_dedup <- unique(unlist(lapply(ids, `[[`, "dedup")))
res <- rbindlist(lapply(seq_len(nrow(cur)), function(i) {
  s <- cur$qc_study[i]
  if (is.na(s)) return(data.table(row_id = i))
  k <- sub_ids[[i]]
  if (!is.null(k)) {
    found <- length(intersect(k, ids[[s]]$postqc)) / length(k)
    cat(sprintf("row %d %s / %s: sub-cohort .fam %d samples (curated pre-QC %s), %.0f%% found after QC\n",
                i, cur$cohort[i], s, length(k), cur$n_samples_preqc[i], 100 * found))
  }
  a <- unname(study_array[s])
  eur <- intersect(ids[[s]]$eur, ids[[s]]$dedup)
  an <- analysed[[a]][IID %in% ids[[s]]$dedup]
  n_out <- sum(!an$IID %in% eur)
  if (n_out) cat(sprintf("row %d %s: %d analysed sample(s) of the study not in its European post-QC set - not counted\n", i, s, n_out))
  an <- an[IID %in% eur]
  if (!is.null(k)) an <- an[IID %in% k]
  data.table(
    row_id = i, array_group_merged = a, duplicate_resolution = resolve(s, k),
    n_samples_postqc = cnt(ids[[s]]$postqc, k),
    n_dup_within_study = cnt(ids[[s]]$postqc, k) - cnt(ids[[s]]$within, k),
    n_dup_across_studies = cnt(ids[[s]]$within, k) - cnt(ids[[s]]$dedup, k),
    n_samples_postqc_dedup = cnt(ids[[s]]$dedup, k), n_variants_postqc = ids[[s]]$n_var_dedup,
    n_samples_eur_postqc_preimp = cnt(eur, k), n_variants_eur_postqc_preimp = ids[[s]]$n_var_eur,
    n_related_across_arrays = cnt(intersect(eur, rel), k),
    n_analysed = nrow(an), n_ibd_cases = sum(an$ibd == 1), n_controls = sum(an$ibd == 0),
    n_cd_cases = sum(an$cd == 1, na.rm = TRUE), n_cd_controls = sum(an$cd == 0, na.rm = TRUE),
    n_uc_cases = sum(an$uc == 1, na.rm = TRUE), n_uc_controls = sum(an$uc == 0, na.rm = TRUE))
}), fill = TRUE)
res[, n_excluded_other := n_samples_eur_postqc_preimp - n_related_across_arrays - n_analysed]
cat("cross-study duplicates removed with no pair in the KING table (expected 0; >0 means the KING table and the step 25\n",
    "removal lists differ):", n_unpaired_total, "\n")

# per array group
arr_tab <- rbindlist(lapply(names(analysed), function(a) {
  an <- analysed[[a]]
  data.table(array_group_merged = a,
             array_n_samples_postqc_preimp = length(intersect(arr[[a]]$fam, all_dedup)),
             array_n_variants_postqc_preimp = arr[[a]]$n_var,
             array_n_analysed = nrow(an), array_n_ibd_cases = sum(an$ibd == 1), array_n_controls = sum(an$ibd == 0),
             array_n_cd_cases = sum(an$cd == 1, na.rm = TRUE), array_n_cd_controls = sum(an$cd == 0, na.rm = TRUE),
             array_n_uc_cases = sum(an$uc == 1, na.rm = TRUE), array_n_uc_controls = sum(an$uc == 0, na.rm = TRUE))
}))

s1 <- merge(cur, res, by = "row_id", all.x = TRUE)
s1 <- merge(s1, arr_tab, by = "array_group_merged", all.x = TRUE, sort = FALSE)
setorder(s1, row_id)
s1[!is.na(qc_study), counts_shared_rows := .N, by = .(qc_study, subcohort_fam)]
# Tier 2: case / control counts as used in the meta-analysis (curated from scripts/tier_2_datasets), into the same columns
t2 <- s1[is.na(qc_study) & !is.na(t2_n_ibd_cases)]
s1[is.na(qc_study), `:=`(n_ibd_cases = as.integer(t2_n_ibd_cases), n_controls = as.integer(t2_n_controls),
                         n_cd_cases = as.integer(t2_n_cd_cases), n_uc_cases = as.integer(t2_n_uc_cases),
                         n_cd_controls = as.integer(t2_n_cd_controls), n_uc_controls = as.integer(t2_n_uc_controls))]
s1[is.na(qc_study), n_analysed := n_ibd_cases + n_controls]
cat("\nTier 2 rows with case / control counts:", nrow(t2), "of", s1[is.na(qc_study), .N], "; without:",
    paste(s1[is.na(qc_study) & is.na(t2_n_ibd_cases), cohort], collapse = ", "), "\n")

# ---- per array group, from the summary table of the analyses (user, 2026-11-10): s1_array_groups_curated.tsv, European
# (eur_all) REGENIE inputs: step 30 exclusions, analysed cases / controls, sex, REGENIE step 1 (pruned) and post-imputation
# variants (info >= 0.4, MAF >= 0.001, HWE), lambda GC and lambda GC 1000. Tier 1 rows by array_group_merged; the UK Biobank
# and IBD-BioResource European rows by cohort (their own values). Used for columns and as expected values for the counts
# computed above
ag <- fread(file.path(script_dir, "s1_array_groups_curated.tsv"), sep = "\t", na.strings = c("", "NA"))
ag_cols <- c("n_no_pheno", "n_finnish", "n_duplicates", "n_jh", "n_related", "n_sex0", "n_female", "n_male", "n_variants_regenie_step1",
             "n_variants_postimp_ibd", "n_variants_postimp_cd", "n_variants_postimp_uc", "lambda_gc_ibd", "lambda_gc_cd", "lambda_gc_uc",
             "lambda_gc1000_ibd", "lambda_gc1000_cd", "lambda_gc1000_uc")
stopifnot(all(c("group", ag_cols) %in% names(ag)), setequal(intersect(ag$group, names(array_studies)), names(array_studies)))
s1[, ag_key := fifelse(!is.na(qc_study), array_group_merged, fifelse(grepl("^European", ancestry), cohort, NA_character_))]
agx <- ag[, c("group", ag_cols), with = FALSE]
setnames(agx, ag_cols, paste0("array_", ag_cols))
s1 <- merge(s1, agx, by.x = "ag_key", by.y = "group", all.x = TRUE, sort = FALSE)
setorder(s1, row_id)
cat("\nrows with array-group summary values:", s1[!is.na(array_lambda_gc_ibd), .N], "(Tier 2:", paste(unique(s1[is.na(qc_study) & !is.na(array_lambda_gc_ibd), cohort]), collapse = ", "), ")\n")
# computed vs the summary table
cmp <- merge(arr_tab, ag[, .(array_group_merged = group, exp_samples_incl_dup_rel = n_samples_incl_dup_rel, exp_variants = n_variants_shared_postqc,
                             exp_ibd_cases = ibd_cases, exp_ibd_controls = ibd_controls, exp_cd_cases = cd_cases, exp_cd_controls = cd_controls,
                             exp_uc_cases = uc_cases, exp_uc_controls = uc_controls)], by = "array_group_merged", all.x = TRUE)
cmp[, n_merged_fam := vapply(array_group_merged, function(a) length(arr[[a]]$fam), integer(1))]
cat("\narray groups, computed vs the summary table (expected values exp_*):\n")
print(cmp[, .(array_group_merged, n_merged_fam, exp_samples_incl_dup_rel, array_n_variants_postqc_preimp, exp_variants,
              array_n_ibd_cases, exp_ibd_cases, array_n_controls, exp_ibd_controls, array_n_cd_cases, exp_cd_cases,
              array_n_cd_controls, exp_cd_controls, array_n_uc_cases, exp_uc_cases, array_n_uc_controls, exp_uc_controls)])
off <- cmp[array_n_ibd_cases != exp_ibd_cases | array_n_controls != exp_ibd_controls | array_n_cd_cases != exp_cd_cases |
           array_n_cd_controls != exp_cd_controls | array_n_uc_cases != exp_uc_cases | array_n_uc_controls != exp_uc_controls]
cat(if (nrow(off)) paste("ANALYSED COUNTS DIFFER from the summary table in:", paste(off$array_group_merged, collapse = ", ")) else "analysed counts match the summary table in every array group", "\n")
# totals of the paper (user, 2026-11-10): IIBDGC genotyped meta-analysis IBD 62,501 / 40,060; CD 35,560 / 37,863; UC 25,132 / 39,248
cat(sprintf("Tier 1 totals: IBD %d / %d, CD %d / %d, UC %d / %d (paper: 62501 / 40060, 35560 / 37863, 25132 / 39248)\n",
            sum(arr_tab$array_n_ibd_cases), sum(arr_tab$array_n_controls), sum(arr_tab$array_n_cd_cases), sum(arr_tab$array_n_cd_controls),
            sum(arr_tab$array_n_uc_cases), sum(arr_tab$array_n_uc_controls)))
t2tot <- s1[is.na(qc_study), .(ibd = sum(n_ibd_cases, na.rm = TRUE), ctrl = sum(n_controls, na.rm = TRUE)), by = .(eas = !grepl("^European|^South Asian", ancestry))]
cat("Tier 2 East Asian rows: IBD", t2tot[eas == TRUE, ibd], "/", t2tot[eas == TRUE, ctrl], "(paper EAS meta-analysis: 14393 / 15456)\n")

# ---- checks -------------------------------------------------------------------------------------------------------------
lab <- fifelse(cur$array_group %chin% names(array_label), array_label[cur$array_group], cur$array_group)
mism <- s1[!is.na(qc_study) & lab[row_id] != array_group_merged, .(row_id, cohort, array_group, array_group_merged)]
if (nrow(mism)) { cat("\ncurated array_group differs from the group the study was merged into:\n"); print(mism) }
stopifnot(s1[!is.na(qc_study), all(n_dup_within_study >= 0 & n_dup_across_studies >= 0 & n_excluded_other >= 0)])
# whole studies (rows without a sub-cohort split, counted once) add up to each array group's analysed total
whole <- unique(s1[!is.na(qc_study) & is.na(subcohort_fam), .(qc_study, array_group_merged, n_analysed)])
split_studies <- unique(s1[!is.na(subcohort_fam), qc_study])
chk <- rbindlist(lapply(names(analysed), function(a) {
  st <- intersect(array_studies[[a]], studies)
  data.table(array_group = a,
             analysed_in_s1_studies = sum(vapply(st, function(s) nrow(analysed[[a]][IID %in% intersect(ids[[s]]$eur, ids[[s]]$dedup)]), integer(1))),
             analysed_in_group = nrow(analysed[[a]]),
             studies_not_in_s1 = paste(setdiff(array_studies[[a]], studies), collapse = ","))
}))
cat("\nanalysed samples: S1 studies vs array group (a difference = samples of studies not in S1, e.g. palotie_hus_gsa):\n"); print(chk)
cat("\nsplit studies: analysed per batch vs whole study\n")
for (s in split_studies) {
  rows <- unique(s1[qc_study == s, .(subcohort_fam, n_analysed)])
  whole_n <- nrow(analysed[[study_array[[s]]]][IID %in% intersect(ids[[s]]$eur, ids[[s]]$dedup)])
  cat(sprintf("  %s: batches %s (sum %d) vs study %d\n", s, paste(rows$n_analysed, collapse = " + "), sum(rows$n_analysed), whole_n))
}
cat("\ntotals (Tier 1, European, analysed): ", sum(arr_tab$array_n_analysed), " samples, ", sum(arr_tab$array_n_ibd_cases),
    " IBD cases (", sum(arr_tab$array_n_cd_cases), " CD, ", sum(arr_tab$array_n_uc_cases), " UC), ", sum(arr_tab$array_n_controls), " controls\n", sep = "")
print(arr_tab)

int_cols <- c("n_variants_preqc", "n_samples_preqc")
for (cl in int_cols) set(s1, j = cl, value = as.integer(s1[[cl]]))

# ---- output (user, 2026-11-10): two tables
#   S1a  one row per genotyping batch, columns up to n_analysed (array_group_merged links each batch to its S1b row)
#   S1b  one row per array (as analysed), as the summary table of the analyses: the 9 Tier 1 array groups (European,
#        eur_all; analysed counts computed above, exclusions / sex / variants / lambda from s1_array_groups_curated.tsv),
#        then UK Biobank and IBD-BioResource, European and South Asian (counts as used in the meta-analysis)
#        2026-11-18: plus every other Tier 2 summary-statistics dataset (DAN-IBD, deCODE, FinnGen R10 and the four East
#        Asian studies), cases / controls per phenotype from the curated t2_* columns, so S1b holds the paper's totals
#        (IBD 125,992 / 1,262,229; CD 59,734; UC 57,565; EAS 14,393 / 15,456). Columns they do not have are NA.
s1a_cols <- c("cohort", "ancestry", "sharable_data", "array", "array_group", "array_group_merged", "tier", "build",
              "n_variants_preqc", "n_samples_preqc", "note", "reference", "imputation_panel", "qc_study", "counts_shared_rows",
              "n_samples_postqc", "n_dup_within_study", "n_dup_across_studies", "duplicate_resolution", "n_samples_postqc_dedup", "n_variants_postqc",
              "n_samples_eur_postqc_preimp", "n_variants_eur_postqc_preimp", "n_related_across_arrays", "n_excluded_other", "n_analysed")
s1a <- select_columns(s1, s1a_cols, "Table S1a")
write_table(s1a, "Table_S1a.tsv")

array_order <- c("illumina370", "affymetrix6", "humanomniexpress", "affymetrix500", "humancoreexome", "humanomni1", "quad610", "gsa", "illuminaexome")
t1 <- merge(arr_tab, ag[, c("group", ag_cols), with = FALSE], by.x = "array_group_merged", by.y = "group", all.x = TRUE)
coh_by_array <- s1[!is.na(qc_study), .(cohorts = paste(unique(cohort), collapse = "; ")), by = array_group_merged]
t1 <- merge(t1, coh_by_array, by = "array_group_merged", all.x = TRUE)
t1[, `:=`(tier = "Tier 1", ancestry = "European", imputation_panel = "TOPMed",
          n_analysed = array_n_analysed, n_ibd_cases = array_n_ibd_cases, n_ibd_controls = array_n_controls,
          n_cd_cases = array_n_cd_cases, n_cd_controls = array_n_cd_controls, n_uc_cases = array_n_uc_cases, n_uc_controls = array_n_uc_controls,
          n_samples_postqc_preimp = array_n_samples_postqc_preimp, n_variants_postqc_preimp = array_n_variants_postqc_preimp)]
t1 <- t1[match(array_order, array_group_merged)]
t2_units <- c("UK Biobank", "IBD-BioResource (+ Interval Controls)",
              "DAN-IBD_GWAS", "DeCode", "FinnGen (R10)",                                                     # added 2026-11-18
              "Korean GWAS (KOR1)", "Japanese GWAS (JPN1)", "IBD_Shanghai (SHA1)", "East Asian Immunochip (ICH1)")
t2b <- s1[is.na(qc_study) & cohort %in% t2_units]
stopifnot(nrow(t2b) == 11, !anyNA(t2b$n_ibd_cases), setequal(t2b$cohort, t2_units),
          nrow(t2b) == s1[is.na(qc_study), .N])   # every Tier 2 row of S1a is in S1b
t2b <- t2b[, .(array_group_merged = cohort, tier,
               ancestry = fifelse(grepl("^European", ancestry), "European", fifelse(ancestry == "South Asian", "South Asian", "East Asian")),
               cohorts = cohort,
               imputation_panel, n_analysed, n_ibd_cases, n_ibd_controls = n_controls, n_cd_cases, n_cd_controls, n_uc_cases, n_uc_controls,
               ag_key = fifelse(grepl("^European", ancestry), cohort, NA_character_))]
t2b <- merge(t2b, ag[, c("group", ag_cols), with = FALSE], by.x = "ag_key", by.y = "group", all.x = TRUE, sort = FALSE)
t2b[, `:=`(n_samples_postqc_preimp = NA_integer_, n_variants_postqc_preimp = NA_integer_)]
t2b <- t2b[order(match(array_group_merged, t2_units), ancestry != "European")]
s1b_cols <- c("array_group_merged", "tier", "ancestry", "cohorts", "imputation_panel", "n_samples_postqc_preimp", "n_variants_postqc_preimp",
              "n_no_pheno", "n_finnish", "n_duplicates", "n_jh", "n_related", "n_sex0",
              "n_analysed", "n_ibd_cases", "n_ibd_controls", "n_cd_cases", "n_cd_controls", "n_uc_cases", "n_uc_controls",
              "n_female", "n_male", "n_variants_regenie_step1", "n_variants_postimp_ibd", "n_variants_postimp_cd", "n_variants_postimp_uc",
              "lambda_gc_ibd", "lambda_gc_cd", "lambda_gc_uc", "lambda_gc1000_ibd", "lambda_gc1000_cd", "lambda_gc1000_uc")
s1b <- rbind(select_columns(t1, s1b_cols, "Table S1b Tier 1"), select_columns(t2b, s1b_cols, "Table S1b Tier 2"))
# Tier 1 totals must reproduce the paper's genotyped meta-analysis (user, 2026-11-10)
cat("\nTable S1b (one row per array):\n"); print(s1b[, .(array_group_merged, ancestry, n_analysed, n_ibd_cases, n_ibd_controls, n_cd_cases, n_cd_controls, n_uc_cases, n_uc_controls)])
# 2026-11-18: S1b totals must reproduce the paper's sample sizes (all ancestries, Tier 1 + Tier 2)
tot <- s1b[, .(ibd = sum(n_ibd_cases), ctrl = sum(n_ibd_controls), cd = sum(n_cd_cases, na.rm = TRUE), uc = sum(n_uc_cases, na.rm = TRUE))]
eas <- s1b[ancestry == "East Asian", .(ibd = sum(n_ibd_cases), ctrl = sum(n_ibd_controls))]
sas <- s1b[ancestry == "South Asian", .(ibd = sum(n_ibd_cases), ctrl = sum(n_ibd_controls))]
cat(sprintf("\nS1b totals: IBD %d / %d controls, CD %d, UC %d (paper: 125992 / 1262229, 59734, 57565); EAS %d / %d (14393 / 15456); SAS %d / %d (1207 / 6992)\n",
            tot$ibd, tot$ctrl, tot$cd, tot$uc, eas$ibd, eas$ctrl, sas$ibd, sas$ctrl))
stopifnot(tot$ibd == 125992, tot$ctrl == 1262229, tot$cd == 59734, tot$uc == 57565,
          eas$ibd == 14393, eas$ctrl == 15456, sas$ibd == 1207, sas$ctrl == 6992)
write_table(s1b, "Table_S1b.tsv")

# one data dictionary for both tables (user, 2026-11-10): data_dictionary_S1.tsv, entries labelled S1a / S1b / both; checked
# against the union of the two tables' columns (array_group_merged is the key linking them); written as Table_S1_data_dictionary.tsv
both_cols <- unique(c(names(s1a), names(s1b)))
write_dictionary(setnames(data.table(matrix(nrow = 0, ncol = length(both_cols))), both_cols), "S1")
