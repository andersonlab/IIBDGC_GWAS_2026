# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# Rule A (user 2026-11-30): colocs whose QTL lead variant is NOT in the EUR LD genotype data
# (allarrays_chr*_subset_included_in_ibd_analysis; 2,682 of 24,676 colocs with PP.H4 >= 0.8) get a PROXY QTL lead:
# the most significant QTL variant for the same condition and gene (molecular trait) that IS in the genotype data,
# searched within +-1 Mb of the QTL lead. The proxy then goes through the same LD rule (r2 >= 0.6) in
# coloc_subset_results_by_ld_leads_noFM.R. Checked first in other/checks/check_coloc_lost_qtl_lead_proxy_via_tags.R
# (job 932872: proxy median 97% of the lead's -log10 p; 46 gene-signal links recovered).
#
# 2026-12-01 ALLELE ORDER FIX (step 64 regional plot test, IL1R1 SPARC uc; check other/checks/check_rule_A_proxy_allele_flip.R,
# job 135454): "not in the LD data" was an EXACT ID match, so a lead genotyped with its two alleles in the other order
# (e.g. SPARC chr2:102163259:T:A = bim chr2:102163259:A:T) got a PROXY (here 117 kb away, r2 >= 0.6 with the index)
# although the lead itself has r2 0.011 with the index -> false IL1R1 link. Now variants are matched on
# chr:pos:sorted alleles: a lead found that way is used ITSELF under its .bim ID (proxy_type "lead_allele_order", no
# proxy); proxies are searched only for leads truly absent (proxy_type "proxy"), and a proxy candidate also matches
# on the allele pair (written with its .bim ID). The proxy table keeps one row per lead not matched by exact ID, with
# the new column proxy_type; coloc_subset_results_by_ld_leads_noFM.R sets qtl_lead_proxy_used only for "proxy".
# Old copy: scripts/deprecated/deprecated_coloc_qtl_lead_proxy_for_ld_before_allele_order_fix_2026_12_01.R
# Expected outputs below are from the run BEFORE this fix (to update after the re-run).
#
# Part 1 of 3 (see the plink commands at the end, and coloc_subset_results_by_ld_leads_noFM.R for part 3).
# Writes (coloc_results/):
#   coloc_qtl_lead_proxy_for_ld.tsv     one row per condition x phenotype_id x QTL lead not in the LD data
#   coloc_qtl_lead_proxy_for_ld_variants_chr<chr>.txt   proxies + IIBDGC index variants of each chromosome (plink --extract)
#
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=8000
# bsub -J"proxy" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
#  -o /path/to/ibdgwas/IIBDGC/post_imputation/2022/log/coloc_qtl_lead_proxy_for_ld.%J.out \
#  "source /etc/profile.d/modules.sh; # singularity exec iibdgc_postprocess_10_singularity.sif Rscript ~/git/IIBDGC_GWAS/scripts/other/coloc_qtl_lead_proxy_for_ld.R"

suppressPackageStartupMessages({library(data.table); library(GenomicRanges); library(Rsamtools)})
path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_eqtl <- "/path/to/project"
out_dir <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/")
eur <- paste0(path_gwas, "post_imputation/2022/analysis/conditional_analysis/eur/")
WINDOW <- 1000000L
EQTL_COLS <- c("variant", "r2", "pvalue", "molecular_trait_object_id", "molecular_trait_id", "maf", "gene_id", "median_tpm",
               "beta", "se", "an", "ac", "chromosome", "position", "ref", "alt", "type", "rsid")
get_file_name <- function(cohort, condition_name) {   # as in coloc_subset_add_eqtl_beta_noFM.R
  if (cohort == "IBDverse") paste0("/path/to/project", condition_name, "/", condition_name, ".tsv.gz")
  else if (cohort == "hu_2021") paste0(path_eqtl, "QTL_managed_access/", cohort, "/nominal/", condition_name, "/", condition_name, ".tsv.gz")
  else paste0(path_eqtl, cohort, "/nominal/", condition_name, "/", condition_name, ".tsv.gz")
}
norm_id <- function(v) { v <- gsub("_", ":", v); paste0("chr", sub("^chr", "", v)) }
strip <- function(x) sub("\\.[0-9]+$", "", x)
# 2026-12-01 allele order fix: chr:pos:sorted alleles (allele order / ref-alt labelling does not change r2)
allele_key <- function(id) { s <- tstrsplit(sub("^chr", "", id), ":", fixed = TRUE)
  paste(s[[1]], s[[2]], pmin(s[[3]], s[[4]]), pmax(s[[3]], s[[4]]), sep = ":") }

# ---- coloc results (PP.H4 >= 0.8), exactly as in coloc_subset_results_by_ld_leads_noFM.R
map <- as.data.frame(fread(paste0(path_eqtl, "map_files.txt.gz"), head = TRUE))
res <- list()
for (ph in c("ibd", "cd", "uc")) {
  r <- paste0(path_eqtl, "results/")
  t1 <- fread(paste0(r, "eQTL_catalogue_iibdgc/coloc_results/collapsed/", toupper(ph), ".gz"), head = FALSE)
  t2 <- fread(paste0(r, "hu_2021_iibdgc/coloc_results/collapsed/", toupper(ph), ".gz"), head = FALSE)
  t4 <- fread(paste0(r, "macromap_iibdgc/coloc_results/collapsed/", toupper(ph), ".gz"), head = FALSE)
  t5 <- fread(paste0("/path/to/project", ph, ".gz"), head = FALSE, skip = 1)
  t6 <- fread(paste0(r, "pQTL_decode_iibdgc/coloc_results/collapsed/", toupper(ph), ".gz"), head = FALSE)
  t7 <- fread(paste0(r, "pQTL_sparc_iibdgc/coloc_results/collapsed/", toupper(ph), ".gz"), head = FALSE)
  t7$V3 <- paste0("chr", t7$V3); t7$V13 <- paste0("chr", t7$V13); t7$V14 <- paste0("chr", t7$V14)
  t <- as.data.frame(rbind(t1, t2, t4, t5, t6, t7))
  colnames(t) <- c("condition_name","phenotype_id","snp_id",".row","nsnps","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf",
                   "qtl_pval","gwas_pval","qtl_lead","gwas_lead","chr","gwas_lead_pos","qtl_lead_pos","gwas_trait")
  t$condition_name <- gsub("-", "_", t$condition_name)
  t <- merge(t, map, by.x = "condition_name", by.y = "id_map")
  t$PP.H4.abf <- as.numeric(t$PP.H4.abf)
  res[[ph]] <- as.data.table(t[which(t$PP.H4.abf >= 0.8), c("condition_name", "phenotype_id", "qtl_lead", "cohort")])
}
coloc <- unique(rbindlist(res))
coloc[, MarkerName_eqtl_lead := norm_id(qtl_lead)]
coloc[, chr := as.integer(sub("^chr", "", sub(":.*", "", MarkerName_eqtl_lead)))]
coloc[, pos := as.integer(sub("^[^:]+:([0-9]+):.*$", "\\1", MarkerName_eqtl_lead))]
coloc[, gene := strip(phenotype_id)]

bim <- rbindlist(lapply(1:22, function(chr) { b <- fread(paste0(eur, "allarrays_chr", chr, "_subset_included_in_ibd_analysis.bim"), select = c(2, 4, 5, 6), head = FALSE)
  data.table(chr = chr, id = b$V2, k = paste(chr, b$V4, pmin(b$V5, b$V6), pmax(b$V5, b$V6), sep = ":")) }))   # 2026-12-01: + allele key
bim <- bim[!duplicated(k)]
miss <- coloc[!MarkerName_eqtl_lead %in% bim$id]
miss[, bim_id := bim$id[match(allele_key(MarkerName_eqtl_lead), bim$k)]]   # 2026-12-01: lead genotyped, alleles in the other order
cat("of these, lead genotyped with its alleles in the other order (used itself, no proxy):", sum(!is.na(miss$bim_id)),
    "| truly absent (proxy searched):", sum(is.na(miss$bim_id)), "\n")
cat("unique condition x trait x QTL lead (PP.H4 >= 0.8):", nrow(coloc), "| QTL lead not in the LD genotype data:", nrow(miss),
    "| unique QTL leads:", uniqueN(miss$MarkerName_eqtl_lead), "\n")
# check_coloc_qtl_lead_missing_ld.R (job 932403): 2682 colocs, 1135 unique QTL leads

miss[, `:=`(proxy_type = ifelse(is.na(bim_id), "proxy", "lead_allele_order"), MarkerName_eqtl_lead_proxy = NA_character_, pvalue_lead = NA_real_, pvalue_proxy = NA_real_, dist_proxy = NA_integer_, n_qtl = NA_integer_)]
miss[!is.na(bim_id), `:=`(MarkerName_eqtl_lead_proxy = bim_id, dist_proxy = 0L)]   # 2026-12-01: even if the QTL file can't be read
for (i in seq_len(nrow(miss))) {
  r <- miss[i]; f <- get_file_name(r$cohort, r$condition_name)
  if (!file.exists(f)) { warning("QTL file not found: ", f); next }
  x <- tryCatch(scanTabix(TabixFile(f), param = GRanges(as.character(r$chr), IRanges(max(1L, r$pos - WINDOW), r$pos + WINDOW)))[[1]],
                error = function(e) character(0))
  if (!length(x)) next
  q <- fread(text = paste(x, collapse = "\n"), header = FALSE, col.names = EQTL_COLS[seq_len(length(strsplit(x[1], "\t")[[1]]))])
  q <- q[strip(as.character(molecular_trait_object_id)) %in% c(r$gene, r$phenotype_id) |
         strip(as.character(gene_id)) %in% c(r$gene, r$phenotype_id) |
         as.character(molecular_trait_id) %in% c(r$phenotype_id, r$gene)]
  q[, id := norm_id(variant)]
  q <- q[order(pvalue)][!duplicated(id)]
  bc <- bim[chr == r$chr]
  qi <- q[allele_key(id) %in% bc$k]                                    # 2026-12-01: match on the allele pair
  qi[, id := bc$id[match(allele_key(id), bc$k)]]                         # written with its .bim ID
  set(miss, i, c("n_qtl", "pvalue_lead"), list(nrow(q), if (any(q$id == r$MarkerName_eqtl_lead)) q[id == r$MarkerName_eqtl_lead, pvalue][1] else NA_real_))
  if (!is.na(r$bim_id)) {                                                # 2026-12-01: the lead itself, under its .bim ID
    set(miss, i, "pvalue_proxy", miss$pvalue_lead[i])                   # (variant + dist set before the loop)
  } else if (nrow(qi)) set(miss, i, c("MarkerName_eqtl_lead_proxy", "pvalue_proxy", "dist_proxy"),
                    list(qi$id[1], qi$pvalue[1], as.integer(abs(as.integer(sub("^[^:]+:([0-9]+):.*$", "\\1", qi$id[1])) - r$pos))))
  if (i %% 100 == 0) message(sprintf("%d / %d", i, nrow(miss)))
}
miss[, ratio_log10p_proxy_lead := log10(pvalue_proxy) / log10(pvalue_lead)]
cat("proxy_type:\n"); print(table(miss$proxy_type, !is.na(miss$MarkerName_eqtl_lead_proxy), dnn = c("proxy_type", "variant for LD found")))
print(miss[proxy_type == "lead_allele_order", .N, by = cohort])
cat("proxy found:", sum(!is.na(miss$MarkerName_eqtl_lead_proxy)), "of", nrow(miss), "| QTL lead found in its QTL file:", sum(!is.na(miss$pvalue_lead)), "\n")
cat("ratio -log10 p proxy / lead (proxy_type proxy):\n"); print(summary(miss[proxy_type == "proxy", ratio_log10p_proxy_lead]))
cat("distance proxy - lead (bp, proxy_type proxy):\n"); print(summary(miss[proxy_type == "proxy", dist_proxy]))
fwrite(miss[, .(condition_name, phenotype_id, cohort, MarkerName_eqtl_lead, proxy_type, MarkerName_eqtl_lead_proxy, pvalue_lead, pvalue_proxy,
                ratio_log10p_proxy_lead, dist_proxy, n_qtl)], paste0(out_dir, "coloc_qtl_lead_proxy_for_ld.tsv"), sep = "\t")

# variants for plink (part 2): proxies + IIBDGC index variants, per chromosome
all <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_exonic_variants.tsv.gz"), select = "MarkerName")
v <- unique(c(miss$MarkerName_eqtl_lead_proxy[!is.na(miss$MarkerName_eqtl_lead_proxy)], all$MarkerName))
v <- data.table(id = v, chr = as.integer(sub("^chr", "", sub(":.*", "", v))))
for (k in 1:22) fwrite(v[chr == k, .(id)], paste0(out_dir, "coloc_qtl_lead_proxy_for_ld_variants_chr", k, ".txt"), col.names = FALSE)
cat("variants for LD (proxies + index):", nrow(v), "\nDONE\n")
q("no")

# Expected output, part 1 (run 2026-11-30, job 935238, module 8, 89 min, max 6.7 GB):
#   unique condition x trait x QTL lead (PP.H4 >= 0.8): 15935 | QTL lead not in the LD genotype data: 1744 | unique QTL leads: 1135
#   proxy found: 1744 of 1744 | QTL lead found in its QTL file: 1744
#   ratio -log10 p proxy / lead: min 0.1049, Q1 0.9337, median 0.9732, mean 0.9466, Q3 0.9911, max 1.0068
#   distance proxy - lead (bp): min 0 (same position, other alleles), Q1 3308, median 12742, mean 37394, Q3 39146, max 937269
#   variants for LD (proxies + index): 1918
# Part 2 (2026-11-30): extract lists = 7572 variants in total over chr 1-22; 22 plink jobs proxy_ld (943624-943647)

###############################################################
# PART 2 - LD of the proxies (same plink call as step 52: all pairs, no r2 / window limit). The extract list = the
# proxies + every variant of the step 52 LD set (index variants, GWAS local leads, QTL leads; the for_ld .bim), so the
# proxy gets r2 with the index variants (route 1) AND with the GWAS local leads (route 2) of
# coloc_subset_results_by_ld_leads_noFM.R. Writes coloc_results/coloc_qtl_lead_proxy_for_ld_chr<chr>.ld
#
# path_gwas="/path/to/ibdgwas/IIBDGC/"
# cr=${path_gwas}post_imputation/2022/analysis/metaanalysis/coloc_results/
# eur=${path_gwas}post_imputation/2022/analysis/conditional_analysis/eur/
# for chr in {1..22}; do
#   cat ${cr}coloc_qtl_lead_proxy_for_ld_variants_chr${chr}.txt \
#       <(cut -f2 ${eur}chr${chr}_list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_for_ld.bim) \
#     | sort -u > ${cr}coloc_qtl_lead_proxy_for_ld_extract_chr${chr}.txt
# done
# wc -l ${cr}coloc_qtl_lead_proxy_for_ld_extract_chr*.txt | tail -1
# MEM=4000
# for chr in {1..22}; do
# bsub -J"proxy_ld" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
#  -o ${path_gwas}post_imputation/2022/log/coloc_qtl_lead_proxy_ld_${chr}.out \
#  "/path/to/software/username/plink_linux_x86_64_20181202/./plink \
#  --bfile ${eur}allarrays_chr${chr}_subset_included_in_ibd_analysis \
#  --extract ${cr}coloc_qtl_lead_proxy_for_ld_extract_chr${chr}.txt \
#  --r2 --ld-window-kb '1000000000' --ld-window '1000000000' --ld-window-r2 '0' \
#  --out ${cr}coloc_qtl_lead_proxy_for_ld_chr${chr}"
# done
# for chr in {1..22}; do grep -q "Successfully completed" ${path_gwas}post_imputation/2022/log/coloc_qtl_lead_proxy_ld_${chr}.out || echo "FAILED/MISSING ${chr}"; done
