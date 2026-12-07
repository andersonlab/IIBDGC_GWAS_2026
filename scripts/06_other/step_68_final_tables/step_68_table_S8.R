# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### STEP 68 - TABLE S8: CANDIDATE EFFECTOR GENES: SUPPORTING EVIDENCE, DIRECTION OF EFFECT, CELL TYPES AND TISSUES, AND DRUG TARGET INFORMATION
###
### Source: effector gene list written by step 58 (714 genes x 68 columns (2026-12-02 run; 2026-12-01: 715); 673 before rule A, 671 before 2026-11-13), one row per gene. Submitted as its
### own job by ../step_68_create_final_tables.md, which also describes where each column comes from.
###
### "protein_complex" in the requested header is not a column of the step 58 table: step 58 writes
### protein_complex_all (all CORUM complexes of the gene) and protein_complex_with_drug (only complexes with a
### listed drug). protein_complex_drug is aligned position by position with protein_complex_with_drug, so that
### pair is used. Swap in protein_complex_all to list every complex.
###
### Direction of effect columns, changed from the step 58 table:
###   negative / positive (step 54) count coloc ROWS - one QTL dataset gives several rows (ibd/cd/uc, GWAS index
###   variants, QTL lead variants). They are replaced by the number of QTL datasets (condition_name) per direction,
###   recomputed from the per-coloc table as in step 54.1: one direction per (gene, QTL dataset) from the sign of
###   mean_wald_ratio, "mixed" when the rows of one dataset disagree:
###     n_qtl_datasets_negative, n_qtl_datasets_positive, n_qtl_datasets_mixed (NA: no colocalisation)
###   direction_effect_gsmr / beta_gsmr are renamed direction_effect_mr / beta_mr
###   direction_effect_combined: coloc and MR directions combined, as direction_ibd in step 58 (drug concordance)
### 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
### (plots/tmp_logs_scorefix/rerun_ruleA_S8.Rout, job of other/rerun_step68_after_rule_A_2026_12_01.sh); old values in
### brackets. Pre-edit copy: scripts/deprecated/deprecated_step_68_table_S8_before_H7_comments_2026_12_01.R
### The printed labels '(expected ... = 1, ... = 0)', '(expected no genetic evidence: ... high, ... other)' and '(step 53: ...)'
### are code; on 2026-12-02 they were updated to the route 2 fix run (385 / 329; 209 / 213; 303 / 671 / 149).
###############################################################################################################

# step_68_common.R sits next to this script: found from Rscript's --file=, or from the repo path when run interactively
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
script_dir <- if (length(script_file)) dirname(normalizePath(script_file)) else "~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables"
source(file.path(script_dir, "step_68_common.R"))

gps_phecodes <- c(335, 371, 495, 502, 555, 565, 575, 696, 714, 715, 939)

s8_cols <- c(
  "list_genes", "independent_index_variants", "mr", "exonic", "coloc", "coloc_rank1",
  # high-priority candidate effector gene (computed below, 2026-11-18): coloc rank 1, MR or exonic
  "high_priority",
  # number of coloc genes at the gene's coloc signals (computed below, 2026-11-05)
  "coloc_signals", "n_coloc_genes_signal", "coloc_signal_type", "coloc_sole_gene",
  # major cell types / tissues of the QTL evidence (computed below, 2026-11-10)
  "evidence_cell_types_tissues",
  "otar_evidence", "otar_evidence_genetic_association", "otar_evidence_source",
  # direction of effect: QTL datasets per direction (computed below), MR (step 54; renamed below), coloc (step 54)
  "n_qtl_datasets_negative", "n_qtl_datasets_positive", "n_qtl_datasets_mixed",
  "direction_effect_gsmr", "beta_gsmr", "direction_effect_colocalization", "direction_effect_combined",
  # ligand-receptor, protein complexes, monogenic (steps 55-57)
  "ligand_gene", "receptor_gene", "protein_complex_gene",
  "monogenic_ibd", "monogenic_effect", "monogenic_ibd_pid",
  # OTAR therapy groups (step 58)
  "targetId", "clinicalPhase", "clinicalStatus", "diseaseFromSource", "score", "directionOnTarget",
  "drugId", "drugMechAction",
  "ibd_score", "ibd_disease", "ibd_clinicalPhase", "ibd_clinicalStatus", "ibd_directionOnTarget",
  "ibd_drugId", "ibd_drugMechAction",
  # protein complexes with a drug (step 58; requested as "protein_complex", see header)
  "protein_complex_with_drug", "protein_complex_drug",
  # Gene GPS (step 58)
  paste0("gps_", gps_phecodes),
  paste0("gps_doe_", gps_phecodes)
)
length(s8_cols)
# [1] 67 (66 before high_priority, 2026-11-18; 61 before the four coloc-signal columns of 2026-11-05; 65 before evidence_cell_types_tissues, 2026-11-10)

# output names for renamed columns
s8_rename <- c(direction_effect_gsmr = "direction_effect_mr", beta_gsmr = "beta_mr")

s8_src <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"))
print(dim(s8_src))
# [1] 714  68   (2026-12-02 run; 2026-12-01: 715 (rule A); was 673)

# QTL datasets per direction (see header)
col <- fread(paste0(path_out, "Source_data_coloc_results_beta_wald.tsv.gz"))
col_dir <- col[!is.na(mean_wald_ratio) & mean_wald_ratio != 0,
               .(direction = fcase(all(mean_wald_ratio > 0), "positive",
                                   all(mean_wald_ratio < 0), "negative", default = "mixed")),
               by = .(gene_name, condition_name)]
qtl_n <- col_dir[, .(n_qtl_datasets_negative = sum(direction == "negative"),
                     n_qtl_datasets_positive = sum(direction == "positive"),
                     n_qtl_datasets_mixed    = sum(direction == "mixed")),
                 by = .(list_genes = gene_name)]
cat("\nQTL datasets per direction, summed over the table's genes:\n")
print(colSums(qtl_n[list_genes %in% s8_src$list_genes, -1]))

stopifnot(!any(names(qtl_n)[-1] %in% names(s8_src)))
s8_src <- merge(s8_src, qtl_n, by = "list_genes", all.x = TRUE, sort = FALSE)

# major cell types / tissues the QTL evidence comes from (2026-11-10, user). Each colocalising QTL dataset is mapped
# to one category: cell types for cell-type-resolved datasets (IBDverse single-cell clusters from the condition_name,
# e.g. dMean__T_3_ti_all -> T cells; purified / sorted cells and LCLs from tissue_label), tissues for bulk data and
# for IBDverse "unannotated" cells (by sampling site). pQTL datasets (plasma proteins: Eldjarn 2023 Olink and SomaScan,
# Sun 2018) and MR (plasma pQTLs, deCODE and UKB; step 45) -> "Blood plasma" (user, 2026-11-10); Blood = bulk whole-blood
# eQTLs and unannotated blood cells.
# The job stops on a dataset with no category, so a new QTL dataset has to be mapped here first.
category_order <- c("T cells", "NK cells", "B cells", "Myeloid cells", "Platelets", "Haematopoietic progenitors",
                    "Epithelial cells", "Mesenchymal cells", "Fibroblasts", "Blood", "Blood plasma", "Intestine",
                    "Oesophagus/stomach", "Artery", "Thyroid")
ibdverse_cell <- c(T = "T cells", B = "B cells", Plasma = "B cells", Myeloid = "Myeloid cells", Mast = "Myeloid cells",
                   Platelet = "Platelets", Colonocyte = "Epithelial cells", Enterocyte = "Epithelial cells",
                   Epithelial = "Epithelial cells", Secretory = "Epithelial cells", Stem = "Epithelial cells",
                   Mesenchymal = "Mesenchymal cells")
tissue_category <- function(tl) fcase(
  grepl("T cell|^Treg|^Th[0-9]+ cell|^Tfh|^gdT|CTL cell|TCM cell|TEM cell", tl), "T cells",
  grepl("NK cell", tl), "NK cells",
  grepl("B cell|^plasmablast$|^LCL$", tl), "B cells",
  grepl("monocyte|^macrophage$|^neutrophil$", tl), "Myeloid cells",
  tl == "platelet", "Platelets",
  tl == "hematopoietic precursor cell", "Haematopoietic progenitors",
  tl == "fibroblast", "Fibroblasts",
  tl == "blood", "Blood",
  tl == "plasma", "Blood plasma",
  tl %in% c("ileum", "rectum", "transverse colon", "sigmoid colon", "small intestine", "intestinal_mucosa_colon_ileum"), "Intestine",
  grepl("^esophagus|^stomach$", tl), "Oesophagus/stomach",
  grepl("^artery", tl), "Artery",
  tl == "thyroid", "Thyroid",
  default = NA_character_)
ds <- unique(col[, .(condition_name, cohort, study_label, tissue_label, cell_label, quant_method)])
stopifnot(!anyDuplicated(ds$condition_name))
ds[, ibdv_cell := fifelse(cohort == "IBDverse", sub("_[0-9]+$", "", sub("_(blood|ct|r|ti)_all$", "", sub("^dMean__", "", condition_name))), NA_character_)]
ds[, ibdv_site := fifelse(cohort == "IBDverse", sub(".*_(blood|ct|r|ti)_all$", "\\1", condition_name), NA_character_)]
ds[, category := fifelse(cohort == "IBDverse",
                         fifelse(ibdv_cell == "unannotated", fifelse(ibdv_site == "blood", "Blood", "Intestine"), unname(ibdverse_cell[ibdv_cell])),
                         tissue_category(tissue_label))]
if (anyNA(ds$category)) stop("S8: QTL datasets with no cell type / tissue category:\n",
                             paste(capture.output(print(ds[is.na(category)])), collapse = "\n"), call. = FALSE)
stopifnot(all(ds$category %in% category_order))
stopifnot(ds[quant_method == "aptamer" | grepl("^pQTL", cohort), all(category == "Blood plasma")])
cat("\nQTL datasets per cell type / tissue category:\n")
print(ds[, .(datasets = .N, examples = paste(head(unique(fifelse(cohort == "IBDverse", ibdv_cell, tissue_label)), 6), collapse = ", ")),
         keyby = .(category = factor(category, category_order))])
gene_cat <- unique(merge(unique(col[, .(gene_name, condition_name)]), ds[, .(condition_name, category)], by = "condition_name")[, .(list_genes = gene_name, category)])
gene_cat <- rbind(gene_cat, data.table(list_genes = s8_src[mr == 1, list_genes], category = "Blood plasma"))
evid <- unique(gene_cat)[, .(evidence_cell_types_tissues = paste(category_order[category_order %in% category], collapse = "; ")), by = list_genes]
stopifnot(!"evidence_cell_types_tissues" %in% names(s8_src))
s8_src <- merge(s8_src, evid, by = "list_genes", all.x = TRUE, sort = FALSE)
cat("genes with coloc or MR but no category:", s8_src[(coloc == 1 | mr == 1) & is.na(evidence_cell_types_tissues), .N],
    "; genes with a category but no coloc or MR:", s8_src[coloc != 1 & mr != 1 & !is.na(evidence_cell_types_tissues), .N], "\n")
stopifnot(s8_src[(coloc == 1 | mr == 1) & is.na(evidence_cell_types_tissues), .N] == 0,
          s8_src[coloc != 1 & mr != 1 & !is.na(evidence_cell_types_tissues), .N] == 0)
cat("genes per category (a gene counts in each of its categories):\n")
print(s8_src[!is.na(evidence_cell_types_tissues), .(category = unlist(strsplit(evidence_cell_types_tissues, "; ", fixed = TRUE)))][, .N, keyby = .(category = factor(category, category_order))])

# consistency with step 54's row counts: a gene has positive (negative) rows if and only if it has a positive
# (negative) or a mixed dataset
chk <- s8_src[, .(list_genes, coloc,
                  pos_rows = fcoalesce(as.numeric(positive), 0) > 0, neg_rows = fcoalesce(as.numeric(negative), 0) > 0,
                  pos_ds = fcoalesce(n_qtl_datasets_positive + n_qtl_datasets_mixed, 0L) > 0,
                  neg_ds = fcoalesce(n_qtl_datasets_negative + n_qtl_datasets_mixed, 0L) > 0)]
cat("\ngenes where QTL dataset counts disagree with step 54's row counts:", chk[pos_rows != pos_ds | neg_rows != neg_ds, .N], "\n")
print(chk[pos_rows != pos_ds | neg_rows != neg_ds])
cat("coloc genes with no row in the per-coloc table:", s8_src[coloc == 1 & is.na(n_qtl_datasets_positive), .N], "\n")

# number of coloc genes at the signal (2026-11-05). independent_index_variants lists the signals linked to a gene by
# any evidence, so the coloc signals are taken from the coloc matrices: (signal, gene) pairs pooled over the ibd, cd
# and uc matrices, final signals only, as step 53 (dat_all_colocs, 2026-12-02 run: 303 signals, 671 pairs; 149 signals (2026-12-01, rule A: 311 / 694 / 149)
# with one coloc gene; before: 305 / 651 / 148). Signal types: ranked 147, sole 149, tied 7 (2026-12-02 run; 2026-12-01: 155 / 149 / 7). Per gene, ";"-separated in the same order:
#   coloc_signals         the gene's coloc signals
#   n_coloc_genes_signal  number of coloc genes at each of those signals
#   coloc_signal_type     per signal: "sole" (one coloc gene), "tied" (several coloc genes, all rank 1: they share
#                         the top QTL dataset, so the ranking makes no choice), "ranked" (coloc genes with different
#                         scores: rank 1 chosen by the tissue-heritability score). Score = max heritability-enrichment
#                         z of the gene's coloc QTL datasets, pooled over the three matrices as step 53
#   coloc_sole_gene       1 if the gene is the only coloc gene at >= 1 of its signals (rank 1 by default, no ranking
#                         involved), 0 if a coloc gene at multi-gene signals only, NA if not a coloc gene
final_signals <- fread(paste0(path_tables, "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"),
                       select = "MarkerName")$MarkerName
coloc_pairs <- rbindlist(lapply(c("ibd", "cd", "uc"), function(ph)
  fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_", ph, "_zscore_genes_tissue_noFM.tsv.gz"),
        select = c("IIBDGC_GWAS_index_variant", "gene_name", "score"))))
setnames(coloc_pairs, c("signal", "gene", "score"))
coloc_pairs <- coloc_pairs[signal %in% final_signals, .(score = max(score)), by = .(signal, gene)]
coloc_pairs[, n_genes := uniqueN(gene), by = signal]
coloc_pairs[, rank1 := score == max(score), by = signal]
coloc_pairs[, signal_type := fifelse(n_genes == 1, "sole", fifelse(all(rank1), "tied", "ranked")), by = signal]
cat("\ncoloc signal types:\n"); print(coloc_pairs[, .(signal_type = signal_type[1]), by = signal][, .N, keyby = signal_type])
# matrix rank 1 must reproduce S8 coloc_rank1 (step 53 uses the same pooled max)
stopifnot(setequal(unique(coloc_pairs[rank1 == TRUE, gene]), s8_src[coloc_rank1 == 1, list_genes]))
cat(sprintf("\ncoloc pairs: %d signals, %d (signal, gene) pairs, %d signals with one coloc gene (step 53: 303 / 671 / 149)\n",
            uniqueN(coloc_pairs$signal), nrow(coloc_pairs), coloc_pairs[, n_genes[1], by = signal][V1 == 1, .N]))
setorder(coloc_pairs, gene, signal)
coloc_sig <- coloc_pairs[, .(coloc_signals = paste(signal, collapse = ";"),
                             n_coloc_genes_signal = paste(n_genes, collapse = ";"),
                             coloc_signal_type = paste(signal_type, collapse = ";"),
                             coloc_sole_gene = as.integer(any(n_genes == 1))), by = .(list_genes = gene)]
stopifnot(!any(c("coloc_signals", "n_coloc_genes_signal", "coloc_signal_type", "coloc_sole_gene") %in% names(s8_src)))
s8_src <- merge(s8_src, coloc_sig, by = "list_genes", all.x = TRUE, sort = FALSE)
cat("coloc genes without coloc pairs:", s8_src[coloc == 1 & is.na(coloc_signals), .N],
    "; genes with coloc pairs but coloc != 1:", s8_src[coloc != 1 & !is.na(coloc_signals), .N], "\n")
stopifnot(s8_src[coloc == 1 & is.na(coloc_signals), .N] == 0, s8_src[coloc != 1 & !is.na(coloc_signals), .N] == 0)
cat("coloc_sole_gene by coloc_rank1:\n")
print(s8_src[coloc == 1, .N, keyby = .(coloc_rank1, coloc_sole_gene)])
# 2026-12-02 run: rank1 0 / sole 0: 336; rank1 1 / sole 0: 182; rank1 1 / sole 1: 148 (666 coloc genes)   (2026-12-01, rule A: 338 / 185 / 144, 667)
# a sole coloc gene is rank 1 by definition
stopifnot(s8_src[coloc_sole_gene == 1 & coloc_rank1 != 1, .N] == 0)

# high-priority candidate effector gene (2026-11-18, user): coloc rank 1 at >= 1 of its signals, MR or exonic, as in
# step 53 and the OTAR paragraph (genes without OTAR genetic evidence: 209 high priority vs 213 other; 2026-12-02 run, was 207 / 186 before rule A)
stopifnot(!"high_priority" %in% names(s8_src), !anyNA(s8_src[, .(coloc_rank1, mr, exonic)]))
s8_src[, high_priority := as.integer(coloc_rank1 == 1 | mr == 1 | exonic == 1)]
cat("\nhigh_priority (expected 385 = 1, 329 = 0):\n"); print(table(s8_src$high_priority, useNA = "ifany"))
cat("high_priority by OTAR genetic association evidence (expected no genetic evidence: 209 high, 213 other):\n")
print(s8_src[, .N, keyby = .(otar_evidence_genetic_association, high_priority)])
# 2026-12-02 run: high_priority 385 = 1, 329 = 0 (2026-12-01: 384 / 331; was 369 / 304); no OTAR genetic evidence: 209 high, 213 other
# (was 207 / 186); with genetic evidence: 176 high, 116 other (2026-12-01: 175 / 118)
stopifnot(s8_src[high_priority == 0, all(coloc == 1)])

# combined direction from coloc and MR, as direction_ibd in step 58 (used for the drug concordance there):
# the sorted union of the two, so "opposite;same" when they (or the datasets within one) disagree
stopifnot(!"direction_effect_combined" %in% names(s8_src))
s8_src[, direction_effect_combined := vapply(
  strsplit(paste(direction_effect_colocalization, direction_effect_gsmr, sep = ";"), ";"),
  function(d) { d <- sort(unique(d[d %in% c("opposite", "same")])); if (length(d)) paste(d, collapse = ";") else NA_character_ },
  character(1))]
cat("\ncombined direction of effect:\n")
print(table(s8_src$direction_effect_combined, useNA = "ifany"))
# 2026-12-02 run: opposite 321, opposite;same 74, same 286, <NA> 33   (2026-12-01: 314 / 88 / 280 / 33; was 300 / 79 / 261 / 31)

cat("\nsource columns left out of the table:\n")
print(setdiff(names(s8_src), s8_cols))

cat("\nGPS phecodes in the source but not in the table:\n")
print(setdiff(grep("^gps_", names(s8_src), value = TRUE), s8_cols))

s8 <- select_columns(s8_src, s8_cols, "Table S8")
stopifnot(!any(s8_rename %in% names(s8)))
setnames(s8, names(s8_rename), s8_rename)

cat("\nrows:", nrow(s8), " unique genes:", uniqueN(s8$list_genes), "\n")
stopifnot(!anyDuplicated(s8$list_genes))

# missing values: one code, NA, in all tables (2026-11-10, user). Gene GPS uses -99 for missing in gps_doe_*
gps_cols <- grep("^gps_", names(s8), value = TRUE)
cat("\n-99 (missing) recoded to NA in the GPS columns:\n")
print(vapply(gps_cols, function(cl) sum(s8[[cl]] == -99, na.rm = TRUE), integer(1)))
for (cl in gps_cols) set(s8, which(s8[[cl]] == -99), cl, NA)

write_table(s8, "Table_S8.tsv")
write_dictionary(s8, "S8")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_r2fix_S8.Rout
# 714 genes x 67 columns; signals 346; coloc signals 303, pairs 671, 149 signals with one coloc gene; signal types ranked 147 /
# sole 149 / tied 7; QTL datasets negative 2,652 / positive 3,243 / mixed 0; high priority 385 (329 other);
# no OTAR genetic evidence 213 other / 209 high, with evidence 116 / 176; direction opposite 321 / both 74 / same 286 / NA 33
