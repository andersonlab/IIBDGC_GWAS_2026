# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S6: AMINO ACID OMNIBUS STEPWISE SEARCH (CD AND UC)
###
### Source (IIBDGC_GWAS_HLA_2026, hla_fine_mapping_README.md section 2.1; European samples): the table of the
### stepwise conditional omnibus search (conditioning through OMNIBUS_LOGISTIC --condition), built by
### scripts/hla_selected_aa_summary_table_condition.sh:
###   <fine_mapping dir>/condition/<pheno>_eur_selected_aa_all_rounds.txt
### 2026-11-18: read from the live run (HLA/result/fine_mapping/condition/). The park (fine_mapping_parked_20261017),
### previously the source, was deleted by the user on 2026-11-12; the clean re-run had reproduced every round of it
### (omnibus and haplo byte-identical) and its 2.1 tables were cmp-identical to the park's (cd 270, uc 281 rows), so
### the numbers are unchanged. The park-vs-re-run comparison block was removed (it would compare the file with itself).
###
### One row per round x marker x background (from round 1 a residue appears once per conditioned background it
### occurs on), CD and UC stacked; filter on `phenotype`. Every round of the search is included, the last one being
### the round that did not pass 1e-5 (SELECTED = no). Rows kept in the source order (by round).
### Columns as in the source, except PHENO -> phenotype (CD / UC) and ANC upper case, as in S4. Missing values: the
### source's "-" (REASON: marker has a haplotype row; TIER: round not selected; BACKGROUND: round 0) are written NA.
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

path_fm   <- paste0(path_gwas, "HLA/result/fine_mapping/condition/")   # source (live run; park deleted 2026-11-12)
phenos <- c(cd = "CD", uc = "UC")
pval_thresh <- 1e-5          # stopping rule of the search = SELECTED threshold (PVAL_THRESH in the 2.1 script)

src_cols <- c("PHENO", "ANC", "ROUND", "GENE", "AA_POS", "POS", "EXON", "RESIDUE", "MARKER", "FREQ", "BETA", "OR",
              "SE", "PVALUE", "OMNIBUS_PVALUE", "AF_VCF", "AR2_VCF", "HAPLO_ROW", "REASON", "SELECTED", "TIER",
              "BASELINE", "BASELINE_FREQ", "OMNIBUS_PCTEXP", "HAPLO", "N_POS", "BACKGROUND", "N_COND", "N_HAPLO",
              "N_HAPLO_ADD")

read_src <- function(f) fread(f, sep = "\t", colClasses = list(character = c("BASELINE_FREQ", "REASON", "TIER", "BACKGROUND")),
                              na.strings = "NA")

s6 <- rbindlist(lapply(names(phenos), function(ph) {
  f <- paste0(path_fm, ph, "_eur_selected_aa_all_rounds.txt")
  d <- read_src(f)
  cat(sprintf("\n%s: %d rows from %s\n", ph, nrow(d), f))
  cat("columns left out:", paste(setdiff(names(d), src_cols), collapse = ", "), "\n")
  d <- select_columns(d, src_cols, paste("S6", ph))
  stopifnot(all(d$PHENO == ph), all(d$ANC == "eur"))
  d
}))

# one code for missing / not applicable: the source writes "-" in REASON, TIER and BACKGROUND
for (cl in c("REASON", "TIER", "BACKGROUND")) {
  n <- sum(s6[[cl]] == "-", na.rm = TRUE)
  cat(sprintf("%s: %d '-' written as NA\n", cl, n))
  set(s6, which(s6[[cl]] == "-"), cl, NA_character_)
}

s6[, phenotype := phenos[PHENO]]
s6[, ANC := toupper(ANC)]
s6[, PHENO := NULL]
setcolorder(s6, "phenotype")

# checks: one omnibus P per round, SELECTED / TIER follow it, a haplotype row has no REASON (except an unparsed one)
per_round <- s6[, .(n_pos = uniqueN(paste(GENE, AA_POS)), n_p = uniqueN(OMNIBUS_PVALUE), n_sel = uniqueN(SELECTED),
                    GENE = GENE[1], AA_POS = AA_POS[1], OMNIBUS_PVALUE = OMNIBUS_PVALUE[1], SELECTED = SELECTED[1],
                    TIER = TIER[1], N_COND = N_COND[1], N_HAPLO = N_HAPLO[1], rows_haplo = sum(HAPLO_ROW == "yes"),
                    rows_no_haplo = sum(HAPLO_ROW == "no")), by = .(phenotype, ROUND)]
stopifnot(all(per_round$n_pos == 1), all(per_round$n_p == 1), all(per_round$n_sel == 1),
          all(per_round$N_COND == per_round$ROUND),
          identical(per_round$SELECTED == "yes", per_round$OMNIBUS_PVALUE < pval_thresh),
          identical(is.na(per_round$TIER), per_round$SELECTED == "no"),
          all(s6$HAPLO_ROW %in% c("yes", "no")),
          all(is.na(s6$REASON[s6$HAPLO_ROW == "yes"]) | s6$REASON[s6$HAPLO_ROW == "yes"] == "haplo_no_tested_field"),
          all(!is.na(s6$REASON[s6$HAPLO_ROW == "no"])))
stopifnot(!anyDuplicated(s6[, .(phenotype, ROUND, MARKER, HAPLO)]))
cat("\nrounds (one line per round):\n")
print(per_round[, .(phenotype, ROUND, GENE, AA_POS, OMNIBUS_PVALUE, SELECTED, TIER, N_HAPLO, rows_haplo, rows_no_haplo)])
off <- per_round[!is.na(N_HAPLO) & rows_haplo != N_HAPLO - 1]
if (nrow(off)) { cat("rounds whose haplotype rows are not N_HAPLO - 1:\n"); print(off) }
# expected (README 2.2): CD rounds 0-9, selected 0-8 (DRB1 70, DQB1 37, DRB1 85, DRB1 96, B 80, B 116, DRB1 37,
# DRB1 26, A 163), round 9 C 152 P 2.93e-05 not selected; UC rounds 0-8, selected 0-7 (DRB1 11, DRB1 70, DQB1 57,
# DRB1 86, C 275, DRB1 47, A 74, B 114), round 8 C 163 P 8.56e-05 not selected; all selected rounds robust
cat("\nREASON by phenotype:\n"); print(s6[HAPLO_ROW == "no", .N, by = .(phenotype, REASON)])

write_table(s6, "Table_S6.tsv")
write_dictionary(s6, "S6")
