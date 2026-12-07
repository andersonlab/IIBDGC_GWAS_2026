# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - SHARED SETUP FOR THE FINAL SUPPLEMENTARY TABLES
###
### Sourced by every step_68_table_<n>.R script (see ../step_68_create_final_tables.md): paths and the
### helpers each table uses.
###   select_columns()  columns by name, in the requested order; stops (job fails) listing any missing name
###                     with its closest names in the source, so a renamed column is never silently dropped
###   write_table()     tab-separated, to plots/paper_tables/. Missing values (2026-11-10, user): one code, NA,
###                     in every column of every table: empty strings in text columns are written as NA (counts
###                     per column printed); table-specific codes (e.g. -99 in S8 gps_doe_*) are recoded in the
###                     table script before writing
###   write_dictionary() the table's data dictionary, checked against its columns (see below)
###############################################################################################################

library(data.table)

path_gwas   <- "/path/to/ibdgwas/IIBDGC/"
path_tables <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/")
path_out    <- "~/git/IIBDGC_GWAS/plots/paper_tables/"

select_columns <- function(dt, cols, table_name) {
  dup <- cols[duplicated(cols)]
  if (length(dup)) stop(table_name, ": duplicated requested columns: ", paste(dup, collapse = ", "), call. = FALSE)
  missing <- setdiff(cols, names(dt))
  if (length(missing)) {
    hints <- vapply(missing, function(m) {
      near <- agrep(m, names(dt), max.distance = 0.15, value = TRUE)
      if (length(near)) paste(head(near, 3), collapse = " | ") else "-"
    }, character(1))
    stop(table_name, ": ", length(missing), " requested column(s) not in the source:\n",
         paste(sprintf("  %-55s closest: %s", missing, hints), collapse = "\n"), call. = FALSE)
  }
  dt[, ..cols]
}

# Data dictionary (2026-11-10): data_dictionary_<id>.tsv sits next to the table scripts, columns Column,
# Description, Value, Meaning; a row with an empty Column continues the entry above (one row per category value).
# Column may be a pattern: [a|b|c] means one of a, b, c (e.g. BETA_[cd|ibd|uc]). The job stops if a table column
# matches no entry, if a column matches more than one entry, or if an entry matches no column, so the dictionary
# always describes exactly the columns written. Written as Table_<id>_data_dictionary.tsv.
write_dictionary <- function(dt, id, dict_dir = script_dir) {
  dict <- fread(file.path(dict_dir, paste0("data_dictionary_", id, ".tsv")), sep = "\t", colClasses = "character",
                na.strings = NULL, quote = "")
  stopifnot(identical(names(dict), c("Column", "Description", "Value", "Meaning")), nzchar(dict$Column[1]))
  pats <- dict$Column[nzchar(dict$Column)]
  if (anyDuplicated(pats)) stop("dictionary ", id, ": duplicated entries: ", paste(pats[duplicated(pats)], collapse = ", "), call. = FALSE)
  to_regex <- function(p) {
    p <- gsub("([.(){}*+?^$\\\\])", "\\\\\\1", p)
    paste0("^", gsub("\\[([^]]*)\\]", "(\\1)", p), "$")
  }
  hits <- vapply(pats, function(p) grepl(to_regex(p), names(dt)), logical(ncol(dt)))
  hits <- matrix(hits, nrow = ncol(dt), dimnames = list(names(dt), pats))
  none <- rownames(hits)[rowSums(hits) == 0]
  multi <- rownames(hits)[rowSums(hits) > 1]
  unused <- colnames(hits)[colSums(hits) == 0]
  if (length(none) || length(multi) || length(unused))
    stop("dictionary ", id, " does not match the table:",
         if (length(none)) paste0("\n  columns with no entry: ", paste(none, collapse = ", ")),
         if (length(multi)) paste0("\n  columns with several entries: ", paste(multi, collapse = ", ")),
         if (length(unused)) paste0("\n  entries matching no column: ", paste(unused, collapse = ", ")), call. = FALSE)
  n_confirm <- sum(grepl("to confirm", unlist(dict), ignore.case = TRUE))
  if (n_confirm) cat(sprintf("dictionary %s: %d cell(s) still marked [to confirm]\n", id, n_confirm))
  fwrite(dict, paste0(path_out, "Table_", id, "_data_dictionary.tsv"), sep = "\t", quote = FALSE)
  cat(sprintf("wrote Table_%s_data_dictionary.tsv: %d entries covering %d columns\n", id, length(pats), ncol(dt)))
}

write_table <- function(dt, file) {
  dt <- copy(dt)
  chr_cols <- names(dt)[vapply(dt, is.character, logical(1))]
  n_empty <- vapply(chr_cols, function(cl) sum(!is.na(dt[[cl]]) & trimws(dt[[cl]]) == ""), integer(1))
  for (cl in chr_cols[n_empty > 0]) set(dt, which(trimws(dt[[cl]]) == ""), cl, NA_character_)
  if (any(n_empty > 0)) {
    cat("empty strings written as NA:\n")
    print(n_empty[n_empty > 0])
  }
  fwrite(dt, paste0(path_out, file), sep = "\t", na = "NA", quote = FALSE)
  cat(sprintf("wrote %s: %d rows x %d columns\n", file, nrow(dt), ncol(dt)))
}
