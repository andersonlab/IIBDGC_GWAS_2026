# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### SOURCE DATA: ALL GENES PRIORITISED BY MENDELIAN RANDOMISATION (pQTL -> IBD / CD / UC)
###
### Added 2026-11-10 (user: "a source data table with all genes linked via MR"). Read-only: rebuilds the MR result
### set of step 45 (qc_imputation_analysis_step_4_onwards/step_45_add_results_from_gsmr_to_final_list_signals_noFM.R)
### from the same lustre files and writes one table, nothing in step 45 is changed or overwritten.
###
### Same selection as step 45:
###   forward GSMR (deCODE and UKB plasma pQTL -> ibd / cd / uc), N_instruments >= 10, q-value per phenotype and
###   pQTL dataset; kept if MR q < 0.05 and reverse MR (IBD -> protein) q >= 0.05   -> 166 results, 117 genes
###   IBD region: gene name is an element of genes_coding of the region (420 regions)        -> 89 regions
###   signal link: an MR instrument in LD r2 > 0.6 (EUR) with a GWAS index variant (619 signals; LD files of step 45)
###                                                                                          -> 14 signals, 18 genes
### Colocalisation columns come from the final tables in plots/paper_tables (Table S8, coloc source data), so the
### MR genes that also colocalise can be read off the table: 15 of 117 (rule A run 2026-12-01; 14 on 2026-11-10,
### + IL1R1); 3 of them (CD28, PDCD1, TIMD4) among the 18 signal-linked genes.
###
### One row per MR result: gene x pQTL dataset (source + protein assay) x phenotype.
### Writes plots/paper_tables/Source_data_mr_genes.tsv (source of Supplementary Table S9, step 68: step_68_table_S9.R)
###
### Submit on the farm (lustre), same module and log folder style as step 68:
###
###   # singularity exec iibdgc_postprocess_10_singularity.sif
###   path_gwas="/path/to/ibdgwas/IIBDGC/"
###   logs=${path_gwas}scripts/logs/source_data_mr_genes
###   mkdir -p ${logs}
###   MEM=4000
###   bsub -J"source_data_mr_genes" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
###   -o ${logs}/source_data_mr_genes.out \
###   -e ${logs}/source_data_mr_genes.err \
###   "Rscript ~/git/IIBDGC_GWAS/scripts/other/source_data_mr_genes.R"
###
###   LSF appends to existing logs: check the end of the .out (counts vs step 45, PDCD1 rows) and that .err is empty
###
### 2026-12-01 (tracker H7): expected values checked against the rule A re-run log
### (plots/tmp_logs_scorefix/rerun_ruleA_mr_src.Rout, other/rerun_step68_after_rule_A_2026_12_01.sh): 1904 forward MR
### results; 166 kept, 117 genes, 89 regions; 619 signals; 14 index variant - instrument pairs; 20 results / 18 genes /
### 14 signals linked; 15 colocalising MR genes (was 14: + IL1R1); 166 x 24 written. Only the colocalising count changed.
### Pre-edit copy: scripts/deprecated/deprecated_source_data_mr_genes_before_H7_comments_2026_12_01.R
###############################################################################################################

library(data.table)
library(stringr)
library(qvalue)

# paths can be overridden (env PATH_GWAS / PATH_OUT) for a mock test
path_gwas <- Sys.getenv("PATH_GWAS", "/path/to/ibdgwas/IIBDGC/")
path_mr   <- paste0(path_gwas, "post_imputation/2022/analysis/mendelian_randomization/")
path_out  <- Sys.getenv("PATH_OUT", "~/git/IIBDGC_GWAS/plots/paper_tables/")

pheno    <- c("ibd", "cd", "uc")
datasets <- c("decode", "sparc")

# -------------------------------------------------------------------------------------------------------------
# MR results (as step 45)
# -------------------------------------------------------------------------------------------------------------
pt <- rbind(fread(paste0(path_mr, "raw_pqtl_decode/list_proteins_somascan_in_ibd_regions.tsv.gz")),
            fread(paste0(path_mr, "raw_pqtl_decode/list_proteins_olink_in_ibd_regions.tsv.gz")))
pt[, condition := gsub(".txt.gz", "", files, fixed = TRUE)]
pt <- unique(pt[, .(condition, gene_symbol, source)])

mr <- rbindlist(lapply(pheno, function(ph) rbindlist(lapply(datasets, function(ds) {
  tmp <- fread(paste0(path_mr, ph, "/pqtl_", ds, "_results/output_files/", ph, "_ld_0.01.tsv.gz"))
  tmp <- tmp[N_instruments >= 10]
  if (!nrow(tmp)) return(NULL)
  tmp[, `:=`(pheno = ph, qval = qvalue(bxy_pval)$qval)]
}))))
cat("forward MR results:", nrow(mr), "(step 45: 1904)\n")

rmr <- unique(rbindlist(lapply(pheno, function(ph) {
  tmp <- fread(paste0(path_mr, "reverse_mr/", ph, "/pqtl_results/output_files/", ph, "_reverse_mr_ld_0.01.tsv.gz"))
  tmp[, `:=`(pheno = ph, qval = qvalue(bxy_pval)$qval)]
})))

mr[,  condition_pheno := paste(condition, pheno, sep = "_")]
rmr[, condition_pheno := paste(condition, pheno, sep = "_")]
rmr <- rmr[condition_pheno %in% mr$condition_pheno,
           .(condition_pheno, N_instruments_reverse_mr = N_instruments, bxy_reverse_mr = bxy,
             bxy_se_reverse_mr = bxy_se, bxy_pval_reverse_mr = bxy_pval, qval_reverse_mr = qval)]

mr <- merge(mr, rmr, by = "condition_pheno")
mr <- merge(pt, mr, by = "condition", all.y = TRUE)
mr <- mr[qval < 0.05 & qval_reverse_mr >= 0.05]
cat("MR results kept:", nrow(mr), "(step 45: 166); genes:", uniqueN(mr$gene_symbol), "(step 45: 117)\n")
stopifnot(!any(is.na(mr$gene_symbol)))

# -------------------------------------------------------------------------------------------------------------
# IBD regions containing the gene (as step 45: exact element of genes_coding)
# -------------------------------------------------------------------------------------------------------------
reg <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/forward_regression/",
                    "list_regions_420_cojo_supervised_plus_unsupervised_with_gene_names.tsv.gz"))
reg_long <- reg[!is.na(genes_coding), .(gene_symbol = unlist(str_split(genes_coding, "\\|"))), by = updated_region]
gene_reg <- reg_long[gene_symbol %in% mr$gene_symbol,
                     .(ibd_regions = paste(sort(unique(updated_region)), collapse = ";")), by = gene_symbol]
mr <- merge(mr, gene_reg, by = "gene_symbol", all.x = TRUE)
cat("genes in >= 1 IBD region:", uniqueN(mr[!is.na(ibd_regions), gene_symbol]),
    "; regions:", uniqueN(unlist(str_split(na.omit(mr$ibd_regions), ";"))), "(step 45: 89)\n")

# -------------------------------------------------------------------------------------------------------------
# Signal link: instrument in LD r2 > 0.6 with a GWAS index variant (LD files written by step 45)
# -------------------------------------------------------------------------------------------------------------
sig <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/",
  "list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz"),
  select = c("MarkerName", "phenotype"))
cat("signals:", nrow(sig), "(619)\n")

ld <- rbindlist(lapply(1:22, function(chr) {
  f <- paste0(path_gwas, "post_imputation/2022/analysis/conditional_analysis/eur/allarrays_chr", chr,
              "_list_strong_instruments_for_ld.ld")
  as.data.table(read.table(f, header = TRUE))[R2 > 0.6, .(SNP_A, SNP_B, R2)]
}))
ld <- unique(rbind(ld[SNP_A %in% sig$MarkerName, .(MarkerName = SNP_A, SNP_mr = SNP_B, R2)],
                   ld[SNP_B %in% sig$MarkerName, .(MarkerName = SNP_B, SNP_mr = SNP_A, R2)]))
cat("index variant - instrument pairs with r2 > 0.6:", nrow(ld), "(step 45: 14)\n")

mr[, `:=`(linked_index_variants = NA_character_, linked_instruments_r2 = NA_character_)]
instr <- str_split(mr$index_snps, "\\|")
for (i in seq_len(nrow(ld))) {
  # as step 45: the index variant itself or its LD proxy is an instrument
  hits <- which(vapply(instr, function(s) any(c(ld$MarkerName[i], ld$SNP_mr[i]) %in% s), logical(1)))
  for (h in hits) {
    v <- mr$linked_index_variants[h]
    if (is.na(v) || !ld$MarkerName[i] %in% strsplit(v, ";")[[1]])
      set(mr, h, "linked_index_variants", if (is.na(v)) ld$MarkerName[i] else paste(v, ld$MarkerName[i], sep = ";"))
    new <- paste(ld$MarkerName[i], ld$SNP_mr[i], signif(ld$R2[i], 3), sep = "|")
    w <- mr$linked_instruments_r2[h]
    set(mr, h, "linked_instruments_r2", if (is.na(w)) new else paste(w, new, sep = ";"))
  }
}
mr[, linked_to_signal := as.integer(!is.na(linked_index_variants))]

# phenotype of the linked signals (as given in the signals table)
sig_ph <- setNames(sig$phenotype, sig$MarkerName)
mr[, linked_signal_phenotypes := vapply(linked_index_variants, function(v)
  if (is.na(v)) NA_character_ else paste(sig_ph[strsplit(v, ";")[[1]]], collapse = ";"), character(1))]

cat("MR results linked to a signal:", sum(mr$linked_to_signal), "(step 45: 20); genes:",
    uniqueN(mr[linked_to_signal == 1, gene_symbol]), "(18); signals:",
    uniqueN(unlist(str_split(na.omit(mr$linked_index_variants), ";"))), "(14)\n")

# -------------------------------------------------------------------------------------------------------------
# Colocalisation of the same gene (final tables)
# -------------------------------------------------------------------------------------------------------------
s8 <- fread(paste0(path_out, "Table_S8.tsv"), select = c("list_genes", "mr", "coloc", "coloc_signals",
                                                           "direction_effect_colocalization"))
col <- fread(paste0(path_out, "Source_data_coloc_results_beta_wald.tsv.gz"),
             select = c("condition_name", "gene_name", "IIBDGC_GWAS_index_variant", "quant_method", "cohort"))
col[, qtl_type := fifelse(quant_method == "aptamer" | grepl("^pQTL", cohort), "pQTL", "eQTL")]
col_gene <- col[gene_name %in% mr$gene_symbol,
                .(coloc_qtl_types = paste(sort(unique(qtl_type)), collapse = ";"),
                  coloc_index_variants = paste(sort(unique(IIBDGC_GWAS_index_variant)), collapse = ";")),
                by = .(gene_symbol = gene_name)]
mr <- merge(mr, col_gene, by = "gene_symbol", all.x = TRUE)
mr <- merge(mr, s8[, .(gene_symbol = list_genes, coloc_direction = direction_effect_colocalization)],
            by = "gene_symbol", all.x = TRUE)
mr[, coloc := as.integer(!is.na(coloc_qtl_types))]

# checks against Table S8: signal-linked MR genes = S8 mr == 1
stopifnot(setequal(mr[linked_to_signal == 1, unique(gene_symbol)], s8[mr == 1, list_genes]))
both <- mr[coloc == 1, unique(gene_symbol)]
cat("MR genes that also colocalise:", paste(sort(both), collapse = ", "), "(run 2026-11-10: 14 genes; CD28, PDCD1, TIMD4 among the signal-linked)\n")

# -------------------------------------------------------------------------------------------------------------
# Output
# -------------------------------------------------------------------------------------------------------------
mr[, direction_effect_mr := fifelse(bxy > 0, "same", "opposite")]
out <- mr[, .(gene_name = gene_symbol, pqtl_source = source, pqtl_assay = condition, phenotype = pheno,
              n_instruments = N_instruments, beta_mr = bxy, se_mr = bxy_se, p_mr = bxy_pval, q_mr = qval,
              direction_effect_mr,
              n_instruments_reverse_mr = N_instruments_reverse_mr, beta_reverse_mr = bxy_reverse_mr,
              se_reverse_mr = bxy_se_reverse_mr, p_reverse_mr = bxy_pval_reverse_mr, q_reverse_mr = qval_reverse_mr,
              ibd_regions, linked_to_signal, linked_index_variants, linked_signal_phenotypes, linked_instruments_r2,
              coloc, coloc_qtl_types, coloc_index_variants, coloc_direction)]
setorder(out, -linked_to_signal, -coloc, gene_name, phenotype, pqtl_source)

# the three genes of the text: MR direction per phenotype vs coloc direction
cat("\nCD28 / PDCD1 / TIMD4:\n")
print(out[gene_name %in% c("CD28", "PDCD1", "TIMD4"),
          .(gene_name, pqtl_source, phenotype, beta_mr, q_mr, direction_effect_mr, linked_index_variants,
            coloc_index_variants, coloc_qtl_types, coloc_direction)])

fwrite(out, paste0(path_out, "Source_data_mr_genes.tsv"), sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("\nwrote Source_data_mr_genes.tsv: %d rows x %d columns, %d genes\n",
            nrow(out), ncol(out), uniqueN(out$gene_name)))
