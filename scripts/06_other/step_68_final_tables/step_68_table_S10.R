# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S10: ASSOCIATION SIGNALS THAT MAY BE DRIVEN BY AN EXONIC VARIANT
###
### Source: the joint-model table of all independent signals written by step 60 (same file as Table S2). One row per
### signal with an exonic variant (validated by IIBDGC WES) assigned to it, i.e. the S2 rows with a non-missing
### exonic_variant_in_ld; source order (MarkerName), as in S2. Columns as in S2, plus exonic_variant_in_ld_assignment.
### Missing values: the source's "." in exonic_variant_in_ld_gene_aac is written NA (one missing code), and counted in
### the log.
### Since 2026-11-13 (step_44 section 2) exonic_variant_in_ld also holds the two exome variants assigned through
### fine-mapping: in a SuSiE credible set with no index variant at r2 >= 0.6, assigned to the index variant of the same
### region with the highest LD (HGFAC:R509H r2 0.49, BTBD8:V60I r2 0.47). exonic_variant_in_ld_assignment, aligned entry
### by entry, says "LD" or "fine_mapping_credible_set" for each exonic variant.
### Submitted as its own job by ../step_68_create_final_tables.md, which also describes the columns.
### 2026-12-04: seven amino acid changes corrected by hand (one-letter style) (aac_fill, after the checks below; user: the xlsx values are
### correct). Pre-edit copy: scripts/deprecated/deprecated_step_68_table_S10_before_aac_fill_2026_12_04.R
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

s10_cols <- c("MarkerName", "phenotype", "exonic_variant_in_ld", "exonic_variant_in_ld_gene_aac",
              "exonic_variant_in_ld_status", "exonic_variant_in_ld_assignment")

# Status = whether the coding variant was reported as associated with IBD before this study. Source: the exome
# study's variant_status (step 44, STb_Aug16_Aug27_scores_update_region.csv). Since 2026-11-18 step 44 fills every
# missing status itself (its own status_fill, incl. CPS1:T1406N and IL17REL:G70R as Novel_variant), so after the step 44
# + step 60 re-run nothing is left to fill here; this block is kept as a guard (same values as step 44) and only
# applies to entries still NA. Every entry must be "Reported_variant" or "Novel_variant".
status_fill <- c(
  # filled 2026-11-18 (user); status is per variant, so a variant in a known locus can still be novel
  "chr12:40426406:G:A" = "Novel_variant",      # MUC19 (splice): locus known, this splice variant novel
  "chr1:220884397:C:G" = "Novel_variant",      # HLX:A387G: gene and variant not previously reported
  "chr20:59254246:T:C" = "Novel_variant",      # ZNF831:S1513P: UC locus known, this coding variant novel
  "chr22:45332489:G:A" = "Novel_variant",      # FAM118A:R239H: gene and variant not previously reported
  "chr2:162267541:C:T" = "Reported_variant"    # IFIH1:A946T: previously reported (IBD / UC)
)

src <- fread(paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"))
cat(sprintf("source: %d signals\n", nrow(src)))
s10 <- select_columns(src, s10_cols, "Table S10")

# empty strings and "." are missing
for (cl in c("exonic_variant_in_ld", "exonic_variant_in_ld_gene_aac", "exonic_variant_in_ld_status")) {
  x <- trimws(s10[[cl]])
  n <- sum(!is.na(x) & x %in% c("", "."))
  cat(sprintf("%s: %d empty or '.' written as NA\n", cl, n))
  set(s10, which(!is.na(x) & x %in% c("", ".")), cl, NA_character_)
}
s10 <- s10[!is.na(exonic_variant_in_ld)]
cat(sprintf("\nsignals with an exonic variant: %d (expected 65 = 63 LD + 2 fine-mapping)\n", nrow(s10)))
print(s10[, .N, keyby = phenotype])
cat("exonic variants by assignment (expected LD 69, fine_mapping_credible_set 2):\n")
print(table(unlist(strsplit(s10$exonic_variant_in_ld_assignment, ";", fixed = TRUE)), useNA = "ifany"))
cat("assigned through fine-mapping:\n")
print(s10[grepl("fine_mapping_credible_set", exonic_variant_in_ld_assignment)])
cat("by exonic_variant_in_ld_status (not in the table; NA = status missing in the source):\n")
print(s10[, .N, keyby = exonic_variant_in_ld_status])
miss <- s10[is.na(exonic_variant_in_ld_gene_aac) | is.na(exonic_variant_in_ld_status)]
if (nrow(miss)) { cat("signals with a missing amino acid change or status:\n"); print(miss) }

# every exonic|lead|r2 entry names this signal's lead variant; aac and assignment have one entry per exonic variant
parts <- strsplit(s10$exonic_variant_in_ld, ";", fixed = TRUE)
lead_ok <- mapply(function(p, m) all(vapply(strsplit(p, "|", fixed = TRUE), `[`, "", 2) == m), parts, s10$MarkerName)
if (!all(lead_ok)) { cat("rows whose exonic_variant_in_ld lead is not MarkerName:\n"); print(s10[!lead_ok]) }
n_aac <- lengths(strsplit(s10$exonic_variant_in_ld_gene_aac, ";", fixed = TRUE))
off <- s10[!is.na(exonic_variant_in_ld_gene_aac) & n_aac != lengths(parts)]
if (nrow(off)) { cat("rows with a different number of exonic variants and amino acid changes:\n"); print(off) }
stopifnot(!anyNA(s10$exonic_variant_in_ld_assignment),
          lengths(strsplit(s10$exonic_variant_in_ld_assignment, ";", fixed = TRUE)) == lengths(parts),
          !anyDuplicated(s10[, .(MarkerName, phenotype)]))

# Amino acid changes corrected by hand (user, 2026-12-04; the values in manuscript/05_Supplementary_tables_review.xlsx
# sheet Table_S10_exonic are the correct ones). The source (step 44: Gene_symbol:AAC from the exome results) gives
# "GENE:." when the exome file has no amino acid change (frameshift, stop gain), and "TSPO:TSPO:Thr147Ala" /
# "MFNG:MFNG:Arg302Cys" (gene symbol repeated, three-letter code); all changes are written in one-letter style (user). Keyed by exonic variant ID, replaced entry by entry in the order of
# exonic_variant_in_ld; every key must be found exactly once. Only S10 uses this (S2 keeps the source values).
# Other source entries still "GENE:." (MUC19, PLEKHG5, IFIH1, ADAM17, ORC3, ZNF655, CARD9) are left as they are, as in
# the xlsx (user).
aac_fill <- c(
  "chr16:50729867:G:GC" = "NOD2:L980Profs*2",   # signal chr16:50729867:G:GC (source NOD2:.)
  "chr19:48703417:G:A"  = "FUT2:W154*",         # signal chr19:48703417:G:A (source FUT2:.)
  "chr2:68813372:G:A"   = "ARHGAP25:E254K",     # signal chr2:68813372:G:A (source ARHGAP25:.)
  "chr3:49684379:G:A"   = "MST1:R651*",         # signal chr3:48444356:T:G (source MST1:.)
  "chr3:49684099:G:A"   = "MST1:R703C",         # signal chr3:49668079:T:A, 2nd entry after BSN:A741T (source MST1:.)
  "chr22:43162920:A:G"  = "TSPO:T147A",         # signal chr22:43162920:A:G (source TSPO:TSPO:Thr147Ala; one-letter, user)
  "chr22:37470025:G:A"  = "MFNG:R302C"          # signal chr22:37470025:G:A (source MFNG:MFNG:Arg302Cys; one-letter, user)
)
aac_used <- character(0)
fix_aac <- function(variants, aac) {
  if (is.na(aac)) return(aac)
  v <- sub("\\|.*", "", strsplit(variants, ";", fixed = TRUE)[[1]])
  a <- strsplit(aac, ";", fixed = TRUE)[[1]]
  if (length(a) != length(v)) stop("amino acid entries do not match exonic variants: ", variants, " / ", aac, call. = FALSE)
  hit <- v %in% names(aac_fill)
  aac_used <<- c(aac_used, v[hit])
  a[hit] <- aac_fill[v[hit]]
  paste(a, collapse = ";")
}
aac_before <- s10$exonic_variant_in_ld_gene_aac
s10[, exonic_variant_in_ld_gene_aac := mapply(fix_aac, exonic_variant_in_ld, exonic_variant_in_ld_gene_aac, USE.NAMES = FALSE)]
if (!setequal(aac_used, names(aac_fill)) || anyDuplicated(aac_used))
  stop("aac_fill keys not found exactly once: ", paste(setdiff(names(aac_fill), aac_used), collapse = ", "), call. = FALSE)
cat("\namino acid changes corrected from aac_fill (expected 7 rows):\n")
print(data.table(MarkerName = s10$MarkerName, before = aac_before, after = s10$exonic_variant_in_ld_gene_aac)[before != after])

# status, entry by entry in the order of exonic_variant_in_ld: fill the missing ones from status_fill, then require
# one valid status per exonic variant
fill_status <- function(variants, status) {
  v <- sub("\\|.*", "", strsplit(variants, ";", fixed = TRUE)[[1]])
  s <- if (is.na(status)) rep(NA_character_, length(v)) else strsplit(status, ";", fixed = TRUE)[[1]]
  if (length(s) != length(v)) stop("status entries do not match exonic variants: ", variants, " / ", status, call. = FALSE)
  s[s %in% c("NA", "")] <- NA_character_
  todo <- is.na(s) & v %in% names(status_fill)
  s[todo] <- status_fill[v[todo]]
  if (anyNA(s)) stop("exonic variant(s) without a status - add to status_fill: ", paste(v[is.na(s)], collapse = ", "), call. = FALSE)
  paste(s, collapse = ";")
}
s10[, exonic_variant_in_ld_status := mapply(fill_status, exonic_variant_in_ld, exonic_variant_in_ld_status)]
stopifnot(all(unlist(strsplit(s10$exonic_variant_in_ld_status, ";", fixed = TRUE)) %in% c("Reported_variant", "Novel_variant")))
st <- data.table(gene_aac = unlist(strsplit(s10$exonic_variant_in_ld_gene_aac, ";", fixed = TRUE)),
                 status   = unlist(strsplit(s10$exonic_variant_in_ld_status, ";", fixed = TRUE)))
cat("\nexonic variants by status:\n"); print(st[, .N, keyby = status])
cat("signals with >= 1 novel exonic variant:", sum(grepl("Novel_variant", s10$exonic_variant_in_ld_status)), "\n")
cat("novel exonic variants:", paste(st[status == "Novel_variant", gene_aac], collapse = ", "), "\n")

s10 <- select_columns(s10, s10_cols, "Table S10")
write_table(s10, "Table_S10.tsv")
write_dictionary(s10, "S10")
