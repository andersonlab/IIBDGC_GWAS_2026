# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S7: JOINT HAPLOTYPES OF THE FINAL AMINO ACID MODELS (CD AND UC)
###
### Source (IIBDGC_GWAS_HLA_2026, hla_fine_mapping_README.md steps 13b / 13d, Result 13b; European samples): the
### results table of each disease's final-model joint haplotype fit, built by scripts/hla_haplotype_results_table.R:
###   HLA/result/fine_mapping/condition/own_list/final_haplotype_results_table.tsv (+ .footnote.txt)
### 2026-11-18: path moved from the park (fine_mapping_parked_20261017/own_list/, deleted by the user 2026-11-12) to
### the live run; the park's own_list was copied there and cmp-verified (297/297 files) on 2026-11-12.
### One row per phenotype and haplotype (CD and UC already stacked in the source; filter on `phenotype`). Reference
### haplotype first, then by P, as in the source. The source's footnote (fit, samples dropped) is printed in the log.
### Columns as in the source, except PHENO -> phenotype, as in S4 / S6. Missing values: the source writes empty cells
### (reference GW_SIG, a gene with no final-model position, no allele named, no note); written NA.
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

src <- paste0(path_gwas, "HLA/result/fine_mapping/condition/own_list/final_haplotype_results_table")
genes <- c("A", "C", "B", "DRB1", "DQB1")     # final-model genes, along chromosome 6 (C in UC only)
gw <- 5e-8

d <- fread(paste0(src, ".tsv"), sep = "\t", quote = "", na.strings = c("", "NA"), colClasses = list(character = c("GW_SIG", "NOTES")))
cat(sprintf("%d rows from %s.tsv\n", nrow(d), src))
cat("\nsource footnote:\n"); writeLines(readLines(paste0(src, ".footnote.txt"))); cat("\n")

gcols <- unlist(lapply(genes, function(g) paste0(g, c("_RESIDUES", "_ALLELE", "_ALLELE_BASIS"))))
src_cols <- c("PHENO", "HAPLOTYPE", "ROLE", "FREQ", "OR", "OR_L95", "OR_U95", "PVALUE", "GW_SIG", "LABEL",
              gcols, "NOTES", "BETA", "SE", "HAPLO_ID")
other_genes <- setdiff(sub("_RESIDUES$", "", grep("_RESIDUES$", names(d), value = TRUE)), genes)
if (length(other_genes)) stop("S7: source has genes not in the table: ", paste(other_genes, collapse = ", "), call. = FALSE)
cat("columns left out:", paste(setdiff(names(d), src_cols), collapse = ", "), "\n")
s7 <- select_columns(d, src_cols, "S7")

stopifnot(all(s7$PHENO %in% c("CD", "UC")), !anyDuplicated(s7[, .(PHENO, HAPLO_ID)]), !anyDuplicated(s7[, .(PHENO, HAPLOTYPE)]),
          s7[, sum(ROLE == "reference"), by = PHENO]$V1 == 1, all(s7$ROLE %in% c("reference", "haplotype")))
# reference: OR 1, no BETA / SE / P / GW_SIG; others: GW_SIG follows P, OR = exp(BETA)
stopifnot(s7[ROLE == "reference", all(OR == 1 & is.na(BETA) & is.na(SE) & is.na(PVALUE) & is.na(GW_SIG))],
          s7[ROLE == "haplotype", all(GW_SIG == ifelse(PVALUE < gw, "yes", "no"))],
          s7[ROLE == "haplotype", all(abs(OR - exp(BETA)) <= 1e-6 * OR)])
basis_ok <- c("single", "dominant", "two", "mostly", "broad", "no_allele", "note_rarer")
for (g in genes) {
  b <- s7[[paste0(g, "_ALLELE_BASIS")]]
  stopifnot(all(is.na(b) | b %in% basis_ok))
  # an allele is named only for single / dominant / two / mostly
  stopifnot(identical(!is.na(s7[[paste0(g, "_ALLELE")]]), !is.na(b) & b %in% c("single", "dominant", "two", "mostly")))
}
cat("haplotypes per phenotype (expected 13d: CD 41 / UC 50, at P < 5e-8 10 / 18):\n")
print(s7[, .(haplotypes = .N, gw_sig = sum(GW_SIG == "yes", na.rm = TRUE), freq_sum = round(sum(FREQ), 4)), by = PHENO])
cat("final-model genes per phenotype (rows with residues; expected CD no C):\n")
print(s7[, lapply(.SD, function(x) sum(!is.na(x))), by = PHENO, .SDcols = paste0(genes, "_RESIDUES")])

setnames(s7, "PHENO", "phenotype")
write_table(s7, "Table_S7.tsv")
write_dictionary(s7, "S7")
