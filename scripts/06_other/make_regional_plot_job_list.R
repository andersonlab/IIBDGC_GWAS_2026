# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### JOB LIST FOR THE REGIONAL MANHATTAN PLOTS OF EVERY SIGNAL (step 64, section "ALL SIGNALS"; 2026-11-10)
###
### One row per final independent signal (Table S2 source, step 60): the phenotype it is plotted for (signal class
### CD -> cd, UC -> uc, IBD_unsaturated / IBD_saturated -> ibd), its region and index variant, and - for signals with a
### colocalisation - one QTL panel per coloc gene: the gene's colocalising dataset with the highest PP.H4 at that signal
### (any of the ibd / cd / uc colocs; coloc rows from plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz,
### written by plot_direction_effect_QTL_risk_variant.R). Panels are ordered by PP.H4. Datasets and genes are written
### ";"-separated for draw_locus_zoom_plot.R (study = "from_map"); no field contains a tab or a space.
###
### 2026-11-23: new last column coloc_qtl_leads = the coloc QTL lead variant (MarkerName_eqtl_lead) of each panel's
### dataset row, highlighted in the QTL panel (previous version: scripts/deprecated/
### deprecated_make_regional_plot_job_list_before_coloc_lead_2026_11_23.R). Added last so the other columns keep their
### positions in run_regional_plot_job.sh.
### 2026-11-23 (user): ONE PLOT PER SIGNAL AND COLOC GWAS. A signal with colocs gets one coloc job per GWAS (ibd / cd / uc)
### it colocalises in (PP.H4 > 0.8): that GWAS plotted, and one panel per gene colocalising with THAT GWAS (its dataset with the highest
### PP.H4 in that GWAS's colocs), so the GWAS panel, QTL panels, PP.H4 and QTL lead all come from the same coloc. A coloc
### signal with no coloc in the GWAS of its class also gets a GWAS-only job for its class, so every signal keeps a plot
### for its class trait. Signals with no coloc: one GWAS-only job for their class, as before. Column signal_has_coloc
### marks the jobs of coloc signals (the ones re-run on 2026-11-23).
###
### Usage: Rscript make_regional_plot_job_list.R <out_file>
### Output columns: job, pheno, region, index_snp, n_coloc_genes, coloc_genes, coloc_datasets, coloc_pp_h4, signal_class,
###                 coloc_qtl_leads, signal_has_coloc, class_trait (2026-12-03; not read by run_regional_plot_job.sh)
### 2026-12-01: only the printed note on pQTL panels changed (they are now drawn by draw_locus_zoom_plot.R from the
###             pQTL_sparc / pQTL_decode nominal files); job list logic unchanged. Old copy in scripts/deprecated/.
### 2026-12-01 (evening, user): a coloc linked to its signal through a rule A PROXY lead (QTL lead truly absent from the
###             EUR genotypes; proxy_type "proxy" in coloc_results/coloc_qtl_lead_proxy_for_ld.tsv, matched on
###             condition_name + gene + QTL lead) is plotted with the PROXY highlighted: coloc_qtl_leads gives
###             "<proxy ID>~proxy" for that panel (draw_locus_zoom_plot.R reads the suffix). Leads genotyped with their
###             alleles in the other order (proxy_type "lead_allele_order") keep the lead. Needs the proxy table written
###             AFTER the allele order fix (stops otherwise). Old copy:
###             scripts/deprecated/deprecated_make_regional_plot_job_list_before_proxy_lead_2026_12_01.R
### 2026-12-03 (user): EVERY SIGNAL GETS THREE PLOTS, one per GWAS (ibd, cd, uc): a coloc plot (GWAS + QTL panels) for
###             each GWAS where the signal has a coloc (PP.H4 > 0.8, linked to the signal by LD r2 = the rows of the
###             coloc source data), a GWAS-only plot for each other GWAS (before: GWAS-only for the class trait only).
###             Job list = 3 x signals rows. Old copy:
###             scripts/deprecated/deprecated_make_regional_plot_job_list_before_all_phenos_2026_12_03.R
###############################################################################################################

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript make_regional_plot_job_list.R <out_file>")
out_file <- args[1]

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
sig <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants_join_conditinal_model.tsv.gz"),
             select = c("MarkerName", "updated_region", "phenotype"))
cat("signals:", nrow(sig), "\n"); print(sig[, .N, keyby = phenotype])
sig[, pheno := fcase(phenotype == "CD", "cd", phenotype == "UC", "uc", grepl("^IBD", phenotype), "ibd", default = NA_character_)]
if (anyNA(sig$pheno)) stop("signal classes with no phenotype mapping: ", paste(unique(sig[is.na(pheno), phenotype]), collapse = ", "))
stopifnot(all(grepl("^[0-9]{1,2}_[0-9]+_[0-9]+$", sig$updated_region)), all(grepl("^chr[0-9]{1,2}:[0-9]+:", sig$MarkerName)))
# the index variant must be inside its region
pos <- as.numeric(sub("^chr[0-9]+:([0-9]+):.*", "\\1", sig$MarkerName))
reg <- tstrsplit(sig$updated_region, "_", type.convert = TRUE)
outside <- sig[!(sub("^chr", "", sub(":.*", "", MarkerName)) == reg[[1]] & pos >= reg[[2]] & pos <= reg[[3]])]
if (nrow(outside)) { cat("index variants outside their region:\n"); print(outside); stop("fix the regions first") }
sig <- unique(sig[, .(pheno, region = updated_region, index_snp = MarkerName, signal_class = phenotype)])
stopifnot(!anyDuplicated(sig[, .(pheno, region, index_snp)]))

col <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz",
             select = c("IIBDGC_GWAS_index_variant", "gene_name", "condition_name", "PP.H4.abf", "pheno_coloc", "cohort", "quant_method",
                        "MarkerName_eqtl_lead", "gene"))
# colocalisation = PP.H4 > 0.8 (the source data holds only those rows; kept explicit so a plot is made only for a coloc)
n_all <- nrow(col); col <- col[PP.H4.abf > 0.8]
if (nrow(col) < n_all) cat("coloc rows with PP.H4 <= 0.8 dropped:", n_all - nrow(col), "\n")
cat("coloc rows:", nrow(col), "; signals:", uniqueN(col$IIBDGC_GWAS_index_variant), "; genes:", uniqueN(col$gene_name), "\n")
stopifnot(!any(grepl("[\t ;]", c(col$gene_name, col$condition_name, col$MarkerName_eqtl_lead))), !anyNA(col$MarkerName_eqtl_lead))
not_final <- setdiff(col$IIBDGC_GWAS_index_variant, sig$index_snp)
if (length(not_final)) cat("coloc signals not in the signal list (dropped):", length(not_final), "\n")
# 2026-12-01: rule A proxy leads -> the panel highlights the proxy ("<ID>~proxy")
px <- fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_qtl_lead_proxy_for_ld.tsv"))
if (!"proxy_type" %in% names(px)) stop("proxy table has no proxy_type: re-run other/coloc_qtl_lead_proxy_for_ld.R (allele order fix) first")
px <- px[proxy_type == "proxy" & !is.na(MarkerName_eqtl_lead_proxy) & MarkerName_eqtl_lead_proxy != ""]
px[, gene := sub("\\.[0-9]+$", "", phenotype_id)]
norm <- function(v) paste0("chr", sub("^chr", "", gsub("_", ":", v)))
k <- match(paste(col$condition_name, col$gene, norm(col$MarkerName_eqtl_lead)), paste(px$condition_name, px$gene, norm(px$MarkerName_eqtl_lead)))
col[, qtl_lead_plot := ifelse(is.na(k), MarkerName_eqtl_lead, paste0(px$MarkerName_eqtl_lead_proxy[k], "~proxy"))]
cat("coloc rows linked through a rule A proxy lead (proxy highlighted):", sum(!is.na(k)), "\n")
best <- col[IIBDGC_GWAS_index_variant %in% sig$index_snp][order(-PP.H4.abf)][, .SD[1], by = .(IIBDGC_GWAS_index_variant, pheno_coloc, gene_name)]
cat("signal x coloc GWAS x gene panels:", nrow(best), "; datasets by cohort:\n"); print(best[, .N, keyby = .(cohort, quant_method)])
cat("(pQTL / aptamer panels: since 2026-12-01 drawn from <cohort>/nominal/<id_map>/<id_map>.tsv.gz of pQTL_sparc / pQTL_decode)\n")
setorder(best, IIBDGC_GWAS_index_variant, pheno_coloc, -PP.H4.abf)
pan <- best[, .(n_coloc_genes = .N, coloc_genes = paste(gene_name, collapse = ";"),
                coloc_datasets = paste(condition_name, collapse = ";"),
                coloc_pp_h4 = paste(sprintf("%.3f", PP.H4.abf), collapse = ";"),
                coloc_qtl_leads = paste(qtl_lead_plot, collapse = ";")),   # 2026-12-01: proxy when the link used one
            by = .(index_snp = IIBDGC_GWAS_index_variant, pheno = pheno_coloc)]

# coloc jobs: one per signal x coloc GWAS (plotted for that GWAS); GWAS-only jobs (2026-12-03): every signal x each of
# ibd / cd / uc without a coloc job -> three plots per signal
if (anyDuplicated(sig$index_snp)) stop("index variant in more than one signal row: ", paste(sig$index_snp[duplicated(sig$index_snp)], collapse = ", "))
coloc_jobs <- merge(pan, sig[, .(index_snp, region, signal_class)], by = "index_snp")
all_pheno  <- sig[, .(pheno = c("ibd", "cd", "uc")), by = .(region, index_snp, signal_class)]
gwas_jobs  <- all_pheno[!coloc_jobs, on = .(index_snp, pheno)][, n_coloc_genes := 0L]
jobs <- rbind(coloc_jobs, gwas_jobs, fill = TRUE)
jobs[, signal_has_coloc := index_snp %in% pan$index_snp]
jobs[, class_trait := pheno == sig$pheno[match(index_snp, sig$index_snp)]]   # plot for the signal's class trait
stopifnot(!anyDuplicated(jobs[, .(pheno, index_snp)]), nrow(jobs) == 3 * nrow(sig), all(jobs[, .N, by = index_snp]$N == 3))
setorder(jobs, pheno, region, index_snp)
jobs[, job := .I]
setcolorder(jobs, c("job", "pheno", "region", "index_snp", "n_coloc_genes", "coloc_genes", "coloc_datasets", "coloc_pp_h4", "signal_class",
                   "coloc_qtl_leads", "signal_has_coloc", "class_trait"))
cat("panels highlighting a rule A proxy lead:", best[grepl("~proxy$", qtl_lead_plot), .N], "\n")
cat("panels where the coloc QTL lead is the GWAS index variant:", best[MarkerName_eqtl_lead == IIBDGC_GWAS_index_variant, .N], "\n")
cat(sprintf("\njobs: %d for %d signals; %d coloc jobs (%d signals; %d panels; max %d per plot); %d GWAS-only (%d of coloc signals, for their class)\n",
            nrow(jobs), uniqueN(jobs$index_snp), sum(jobs$n_coloc_genes > 0), uniqueN(jobs[n_coloc_genes > 0, index_snp]),
            sum(jobs$n_coloc_genes), max(jobs$n_coloc_genes), sum(jobs$n_coloc_genes == 0), sum(jobs$n_coloc_genes == 0 & jobs$signal_has_coloc)))
print(jobs[, .N, keyby = .(pheno, has_coloc = n_coloc_genes > 0)])
cat("GWAS-only jobs outside the class trait (new 2026-12-03):", jobs[n_coloc_genes == 0 & !class_trait, .N], "\n")
cat("jobs of coloc signals (re-run 2026-11-23):", sum(jobs$signal_has_coloc), "\n")
# the array reads line job + 1; empty fields are written as "" so the columns stay aligned
fwrite(jobs, out_file, sep = "\t", quote = FALSE, na = "")
cat("written:", out_file, "\n")
