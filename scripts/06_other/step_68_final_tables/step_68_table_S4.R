# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S4: CLASSICAL HLA ALLELES (CD AND UC)
### 2026-11-18: renumbered S5 -> S4 (final table list); script, dictionary and outputs renamed (mv), content unchanged.
###
### Sources (IIBDGC_GWAS_HLA_2026, README steps 7 and 7b; European, four-digit HIBAG calls, MAF > 1%):
###   marginal association = round 1 (no conditioning) of hla_independent_signals_stepwise.R
###     HLA/metaanalysis/European_<pheno>_4D_stepwise_round1.tsv.gz
###     (columns allele, beta_meta, se_meta, pvalue_meta, het_pvalue_meta; the Fig. 1e results)
###   allele frequency only (AF_ALL: all arrays, cases and controls) = part A of hla_alleles_dominance.R
###     HLA/metaanalysis/European_<pheno>_4D_dominance_all_alleles.tsv.gz
### One row per phenotype and allele, CD and UC stacked; filter on the column `phenotype`. Sorted by phenotype,
### gene, allele. Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
###
### 2026-11-18: the departure from additivity (dominance term D, homozygote counts) is no longer reported in the
### paper, so its columns were removed from S4 (previous 18-column version: git history / Table_S5.tsv of
### 2026-11-10). The dominance file is still read, for AF_ALL only (it is not a dominance result) and for the
### allele-set check. Its BETA_ADD / SE_ADD / P_ADD are not used: the additive effect reported is the marginal
### one (all arrays), as in Fig. 1e.
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

path_hla <- paste0(path_gwas, "HLA/metaanalysis/")
phenos <- c(cd = "CD", uc = "UC")

marg_cols <- c("allele", "beta_meta", "se_meta", "pvalue_meta", "het_pvalue_meta")
dom_cols <- c("allele", "AF_ALL")   # 2026-11-18: AF only, dominance columns no longer reported

s4 <- rbindlist(lapply(names(phenos), function(ph) {
  marg <- fread(paste0(path_hla, "European_", ph, "_4D_stepwise_round1.tsv.gz"))
  dom <- fread(paste0(path_hla, "European_", ph, "_4D_dominance_all_alleles.tsv.gz"))
  cat(sprintf("\n%s: marginal %d rows, dominance %d rows\n", ph, nrow(marg), nrow(dom)))
  cat("marginal columns left out:", paste(setdiff(names(marg), marg_cols), collapse = ", "), "\n")
  cat("dominance columns left out:", paste(setdiff(names(dom), dom_cols), collapse = ", "), "\n")
  marg <- select_columns(marg, marg_cols, paste("S4", ph, "marginal"))
  dom <- select_columns(dom, dom_cols, paste("S4", ph, "dominance"))

  # same allele set in both files (both: every allele at MAF > 1% in the same arrays and samples)
  stopifnot(!anyDuplicated(marg$allele), !anyDuplicated(dom$allele))
  only_marg <- setdiff(marg$allele, dom$allele)
  only_dom <- setdiff(dom$allele, marg$allele)
  if (length(only_marg) || length(only_dom))
    stop("S4 ", ph, ": allele sets differ. marginal only: ", paste(only_marg, collapse = ", "),
         "; dominance only: ", paste(only_dom, collapse = ", "), call. = FALSE)

  d <- merge(marg, dom, by = "allele")
  stopifnot(!anyNA(d$AF_ALL))
  cat(sprintf("%s: %d alleles, %d with a marginal P\n", ph, nrow(d), sum(!is.na(d$pvalue_meta))))
  d[, phenotype := phenos[[ph]]]
  d
}))

s4[, allele := sub("^HLA-4D-", "", allele)]
s4[, gene := paste0("HLA-", sub("\\*.*", "", allele))]
setnames(s4,
         c("AF_ALL", "beta_meta", "se_meta", "pvalue_meta", "het_pvalue_meta"),
         c("AF", "BETA", "SE", "P", "P_HET"))

out_cols <- c("phenotype", "gene", "allele", "AF", "BETA", "SE", "P", "P_HET")
s4 <- select_columns(s4, out_cols, "S4")
setorder(s4, phenotype, gene, allele)

stopifnot(!anyDuplicated(s4[, .(phenotype, allele)]))
cat("\nalleles per phenotype and gene:\n"); print(dcast(s4[, .N, by = .(gene, phenotype)], gene ~ phenotype, value.var = "N"))
# expected (README step 7): 115 alleles per phenotype; 8 columns

write_table(s4, "Table_S4.tsv")
write_dictionary(s4, "S4")
