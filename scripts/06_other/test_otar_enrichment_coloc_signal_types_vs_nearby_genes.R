# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### OTAR ENRICHMENT OF COLOC GENES BY SIGNAL TYPE (SOLE / TIED / RANKED TOP / RANKED OTHER) vs RANDOM NEARBY GENES
###
### 2026-11-06. Same design as the burden gene-set tests (scripts/other/burden_heritability_enrichment_no_filter_with_
### exclussion_list.R, step 53): for each gene of a group, a random gene within +-1 Mb (TSS) is drawn, n_perm times;
### P = fraction of draws whose mean is >= the group's observed mean (one-sided). Here the outcome is OTAR evidence
### for IBD (same 28 IBD / CD / UC disease ids as step 53, OTAR 26.03, association_by_datasource_direct) and the
### random gene is also matched on gene type (protein coding vs other), since OTAR covers mostly protein-coding genes.
###
### Groups (gene level, from plots/paper_tables/Source_data_coloc_signal_gene_scores_pooled.tsv, same pooled ranks as
### S8 / step 53; a gene at several signals takes the first of sole > tied > ranked top > ranked other):
###   sole (only coloc gene of its signal), tied (all coloc genes of the signal share the top score), ranked_top,
###   ranked_other, all_ranked (top + other), all_coloc; ranked_top_gap_ge1 / _gap_lt1 (top at a ranked signal with
###   score gap >= 1 / < 1 z; gene-level max gap)
###
### Outcomes (datasources as in step 53: genetic = genomics_england, gwas_credible_sets, clingen, gene_burden):
###   nongenetic     any non-genetic datasource (= S8 otar_evidence for genes without genetic evidence)
###   nonliterature  non-genetic, excluding europepmc text mining
### Analyses:
###   main            target and background genes without OTAR genetic evidence (as the earlier OTAR tests: genetic
###                   evidence at our loci is partly our own GWAS signal)
###   all_genes       no genetic filter (sensitivity)
### Background genes are drawn from all genes of the window (target and other coloc genes included, as in the burden
### test), so the test is conservative.
###
### Writes plots/paper_tables/Source_data_otar_enrichment_coloc_signal_types_vs_nearby_genes.tsv
###
### Run (farm; ~10 min):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# path_gwas="/path/to/ibdgwas/IIBDGC/"
# MEM=15000
# bsub -J"otar_enrich_types" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
#   -o ${path_gwas}post_imputation/2022/log/otar_enrichment_coloc_signal_types_stdout \
#   -e ${path_gwas}post_imputation/2022/log/otar_enrichment_coloc_signal_types_stderr \
#   "Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/test_otar_enrichment_coloc_signal_types_vs_nearby_genes.R"
### Checks in the log: "S8 check" (nongenetic vs S8 otar_evidence, genes without genetic evidence: expect ~all
### agree; S8 used association_overall_direct), number of S8 genes not found in gencode (expect 0 or few), targets
### dropped for an empty background (expect 0).
###
### 2026-11-06 results (job otar_enrich_types, 1e5 permutations; main = no OTAR genetic evidence, non-genetic outcome;
### fold = observed / nearby-gene expectation; non-literature in brackets):
###   sole 87 genes 62% vs 42%, fold 1.48, P 4e-05 (1.60, P 2e-04); tied 7 genes fold 1.94, P 0.019 (too few)
###   ranked top 89, fold 1.25, P 0.03 (1.28, P 0.087): gap >= 1 (45) 1.53, P 0.0017 (1.64, P 0.011);
###     gap < 1 (44) 0.93, P 0.71 (0.85, P 0.77)
###   ranked other 179, fold 1.10, P 0.17 (1.01, P 0.50); all ranked 268, 1.15, P 0.025 (1.10, P 0.19)
###   all coloc 362, 1.26, P 4e-05 (1.26, P 0.0023)
###   sole + tied (rerun 2026-11-06 14:42; other rows unchanged) 94 genes 63% vs 42%, fold 1.51, P 2e-05 (1.62, P 6e-05);
###     all genes 149, 1.54, P 1e-05
###   rank 1 (= sole + tied + ranked top; rerun 14:53) 183 genes 55% vs 39%, fold 1.39, P 1e-05 (1.47, P 1.1e-04);
###     all genes 310, 1.44, P 1e-05
###   all genes (no genetic filter): every group enriched, fold 1.28-1.94, P <= 0.03 (genetic evidence partly circular)
###   0 targets dropped; 614 of 625 coloc genes tested in all_genes (~11 not matched in gencode chr1-22/X)
### -> sole strongest; at ranked signals only the top gene is enriched, and only where the score gap is >= 1 z;
###    adding the other ranked genes dilutes. Group vs group not tested here (same-signal OTAR test: P 0.26).
###############################################################################################################

library(data.table)
library(arrow)
library(rtracklayer)

args <- commandArgs(TRUE)
path_gwas <- "/path/to/ibdgwas/IIBDGC/"
dir_otar <- if (length(args) >= 1) args[1] else paste0(path_gwas, "resources/otar/26.03/")
gtf_file <- if (length(args) >= 2) args[2] else paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz")
n_perm <- if (length(args) >= 3) as.numeric(args[3]) else 1e5
dir_tables <- if (length(args) >= 4) args[4] else "~/git/IIBDGC_GWAS/plots/paper_tables/"
out_file <- if (length(args) >= 5) args[5] else paste0(dir_tables, "Source_data_otar_enrichment_coloc_signal_types_vs_nearby_genes.tsv")
window <- 1e6
set.seed(2026)

##############################################
# genes: gencode v44, TSS, type class

gtf <- as.data.table(import(gtf_file))
genes <- gtf[type == "gene" & seqnames %in% paste0("chr", c(1:22, "X")),
             .(gene_id = sub("\\.[0-9]+$", "", gene_id), gene_name, chr = as.character(seqnames),
               tss = ifelse(strand == "-", end, start), pc = gene_type == "protein_coding")]
rm(gtf)
genes <- genes[!duplicated(gene_name)]
cat("gencode genes:", nrow(genes), "; protein coding:", sum(genes$pc), "\n")

##############################################
# OTAR evidence per gene

disease <- as.data.table(read_parquet(paste0(dir_otar, "disease/disease.parquet")))
disease_ids <- disease[grep("bowel disease|Crohn|ulcerative colitis", name), id]
cat("IBD disease ids:", length(disease_ids), "(step 53: 28)\n")
d_dir <- paste0(dir_otar, "association_by_datasource_direct/")
files <- setdiff(list.files(d_dir), "_SUCCESS")
ev <- rbindlist(lapply(files, function(f) {
  x <- as.data.table(read_parquet(paste0(d_dir, f)))
  x[diseaseId %in% disease_ids, .(targetId, aggregationValue)]
}))
genetic_sources <- c("genomics_england", "gwas_credible_sets", "clingen", "gene_burden")
print(ev[, .N, keyby = aggregationValue])
ev_gene <- ev[, .(genetic = any(aggregationValue %in% genetic_sources),
                  nongenetic = any(!aggregationValue %in% genetic_sources),
                  nonliterature = any(!aggregationValue %in% c(genetic_sources, "europepmc"))), by = targetId]
genes <- merge(genes, ev_gene, by.x = "gene_id", by.y = "targetId", all.x = TRUE)
for (v in c("genetic", "nongenetic", "nonliterature")) set(genes, which(is.na(genes[[v]])), v, FALSE)
cat("genes with OTAR IBD evidence: genetic", sum(genes$genetic), "non-genetic", sum(genes$nongenetic),
    "non-literature", sum(genes$nonliterature), "\n")

##############################################
# groups

s8 <- fread(paste0(dir_tables, "Table_S8.tsv"))
p <- fread(paste0(dir_tables, "Source_data_coloc_signal_gene_scores_pooled.tsv"))
p[, cls := fcase(signal_type == "sole", "sole", signal_type == "tied", "tied", top, "ranked_top", default = "ranked_other")]
gc <- p[, .(cat = fcase(any(cls == "sole"), "sole", any(cls == "tied"), "tied", any(cls == "ranked_top"), "ranked_top",
                        default = "ranked_other"),
            gap_top = suppressWarnings(max(gap[cls == "ranked_top"]))), by = .(gene_name)]
cat("\ncoloc genes by category:\n"); print(gc[, .N, keyby = cat])
cat("S8 genes not found in gencode:", length(setdiff(s8$list_genes, genes$gene_name)),
    paste(head(setdiff(s8$list_genes, genes$gene_name), 10), collapse = " "), "\n")

# check: non-genetic here vs S8 otar_evidence (genes without genetic evidence in S8)
chk <- merge(s8[otar_evidence_genetic_association == 0, .(gene_name = list_genes, otar_evidence)],
             genes[, .(gene_name, nongenetic, genetic)], by = "gene_name")
cat("\nS8 check (S8 genes without genetic evidence): S8 otar_evidence x non-genetic here\n")
print(table(S8 = chk$otar_evidence, here = chk$nongenetic))
cat("of these, genetic here (S8 0):", sum(chk$genetic), "\n")

groups <- list(
  sole = gc[cat == "sole", gene_name], tied = gc[cat == "tied", gene_name],
  sole_tied = gc[cat %in% c("sole", "tied"), gene_name],  # 2026-11-06: no choice made by the score
  rank1 = gc[cat %in% c("sole", "tied", "ranked_top"), gene_name],  # 2026-11-06: = S8 coloc_rank1 (sole + tied + ranked top)
  ranked_top = gc[cat == "ranked_top", gene_name], ranked_other = gc[cat == "ranked_other", gene_name],
  all_ranked = gc[cat %in% c("ranked_top", "ranked_other"), gene_name], all_coloc = gc$gene_name,
  ranked_top_gap_ge1 = gc[cat == "ranked_top" & gap_top >= 1, gene_name],
  ranked_top_gap_lt1 = gc[cat == "ranked_top" & gap_top < 1, gene_name])

##############################################
# permutation

genes_by_chr <- split(genes, genes$chr)
run <- function(analysis, outcome) {
  u <- if (analysis == "main") genes[genetic == FALSE] else genes
  u_by_chr <- split(u, u$chr)
  targets <- intersect(gc$gene_name, u$gene_name)
  tg <- genes[match(targets, gene_name)]
  # background outcome vector per target
  pools <- lapply(seq_len(nrow(tg)), function(i) {
    cu <- u_by_chr[[tg$chr[i]]]
    cu[abs(tss - tg$tss[i]) < window & pc == tg$pc[i]][[outcome]]
  })
  names(pools) <- tg$gene_name
  empty <- names(pools)[lengths(pools) == 0]
  null_sums <- lapply(groups, function(x) numeric(n_perm))
  in_group <- lapply(groups, function(x) names(pools) %in% x)
  for (i in seq_along(pools)) {
    if (length(pools[[i]]) == 0) next
    draw <- as.numeric(pools[[i]][sample.int(length(pools[[i]]), n_perm, replace = TRUE)])
    for (g in names(groups)) if (in_group[[g]][i]) null_sums[[g]] <- null_sums[[g]] + draw
  }
  rbindlist(lapply(names(groups), function(g) {
    keep <- setdiff(intersect(groups[[g]], names(pools)), empty)
    obs <- mean(u[match(keep, gene_name)][[outcome]])
    nul <- null_sums[[g]] / length(keep)
    data.table(analysis = analysis, outcome = outcome, group = g, n_genes_group = length(groups[[g]]),
               n_genes_tested = length(keep), n_dropped_no_background = length(intersect(groups[[g]], empty)),
               observed = obs, expected = mean(nul), fold = obs / mean(nul),
               null_q025 = quantile(nul, 0.025), null_q975 = quantile(nul, 0.975),
               p_one_sided = (1 + sum(nul >= obs)) / (1 + n_perm))
  }))
}

res <- rbindlist(list(run("main", "nongenetic"), run("main", "nonliterature"), run("all_genes", "nongenetic")))
cat("\nresults:\n")
print(res[, .(analysis, outcome, group, n = n_genes_tested, drop = n_dropped_no_background, observed = round(observed, 3),
              expected = round(expected, 3), fold = round(fold, 2), p_one_sided = signif(p_one_sided, 2))])
fwrite(res, out_file, sep = "\t")
cat("written:", out_file, "\n")
