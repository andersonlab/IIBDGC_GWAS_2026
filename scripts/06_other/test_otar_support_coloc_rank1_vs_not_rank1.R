# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### OTAR SUPPORT OF THE HIGH-PRIORITY GENES, SPLIT BY EVIDENCE TYPE AND SIGNAL TYPE, AND A SAME-SIGNAL TEST
###
### 2026-11-05. Follow-up of the step 53 OTAR test (step_53_combine_all_effector_gene_evidence_noFM.R, "no otar
### evidence and high priority evidence"): among the genes without OTAR genetic association evidence, high-priority
### genes (coloc rank 1, exonic or MR; 206) have any other OTAR evidence more often than the other coloc genes (186):
### OR 2.38, Fisher P 3.06e-05. Here:
###   (1) split high priority: exonic/MR vs coloc rank 1 only; rank 1 at signals with one coloc gene (sole) vs
###       signals with >= 2 coloc genes (multi)
###   (2) literature: europepmc text mining tracks how well studied a gene is; "non-literature" = any of
###       expression_atlas, impc, clinical_precedence, eva, orphanet, gene2phenotype, uniprot, cancer_gene_census
###   (3) same signal: signals with >= 2 coloc-only genes without OTAR genetic evidence, incl. a rank-1 gene;
###       statistic = mean over signals of (OTAR support of rank 1 - mean of the others); rank-1 label permuted
###       within signals (10,000), one-sided P
### Input: plots/paper_tables/Table_S8.tsv (in the repo, runs locally). Signal membership from
### independent_index_variants; rank 1 from the per-gene coloc_rank1 (a gene rank 1 at one signal and not at another
### counts as rank 1 at both - rare).
###
### 2026-11-05 results (printed below):
###   groups (no OTAR genetic evidence, exonic/MR removed): not rank 1 186 genes 35% any OTAR; rank 1 multi 99, 47%;
###   rank 1 sole 82, 61%; exonic/MR 25, 80%
###   rank 1 only vs not rank 1 OR 2.10 (1.35-3.26) P 5.3e-04; exonic/MR vs not rank 1 OR 7.20 P 4.2e-05
###   rank 1 multi vs not rank 1 OR 1.64 (0.97-2.78) P 0.057; rank 1 sole vs not rank 1 OR 2.83 P 1.6e-04
###   non-literature evidence: same pattern (rank 1 vs not rank 1 OR 2.18, P 0.0011; multi OR 1.69, P 0.079)
###   same signal (73 signals, 215 genes): rank 1 48% vs others 41%, P 0.26; non-literature 29% vs 24%, P 0.38
### -> the enrichment is not literature bias; it is strongest for exonic/MR genes and for rank-1 genes that are the
###    only coloc gene of their signal; at signals with a choice, rank 1 is in the same direction but not significant
###    (unpaired P 0.06, same-signal P 0.26)
###
### 2026-11-06 results of (4), by score gap (ranked signals only; 73 signals, 208 genes):
###   gap >= 1 (33 signals, 87 genes): top 66% vs others 37%, same-signal P 0.072 (non-literature 43% vs 19%, P 0.15);
###     unpaired top vs not rank 1 OR 3.46 (1.54-8.16) P 0.0012
###   gap < 1 (40 signals, 121 genes): top 32% vs others 42%, P 0.79 (non-literature P 0.80); unpaired OR 0.88, P 0.86
### -> OTAR hints that rank 1 helps only where the score gap is large (not significant same-signal; strata chosen
###    before this run, but 4 tests). Burden by gap (plot_comparisons_..._noFM.R) does not agree: gap >= 1 rank-1
###    percentile 0.44 / 0.38 / 0.58 (P 0.83 / 0.96 / 0.12).
###############################################################################################################

library(data.table)
set.seed(1)
s <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Table_S8.tsv")

m <- s[coloc == 1, .(signal = unlist(strsplit(as.character(independent_index_variants), "[|;,]"))), by = list_genes]
m <- m[signal != ""]
m[, n_coloc_signal := uniqueN(list_genes), by = signal]
cat("coloc genes", uniqueN(m$list_genes), "signals", uniqueN(m$signal), "; signals with 1 coloc gene:",
    m[, n_coloc_signal[1], by = signal][V1 == 1, .N], "\n")

g <- merge(s, m[, .(multi = any(n_coloc_signal >= 2)), by = list_genes], by = "list_genes", all.x = TRUE)
g <- g[otar_evidence_genetic_association == 0]
g[, non_lit := otar_evidence == 1 & grepl("expression_atlas|impc|clinical_precedence|eva|orphanet|gene2phenotype|uniprot|cancer_gene_census", otar_evidence_source)]
g[, grp := fcase(exonic == 1 | mr == 1, "exonic_or_mr", coloc_rank1 == 1 & multi == FALSE, "rank1_sole",
                 coloc_rank1 == 1, "rank1_multi", default = "not_rank1")]
print(g[, .(n = .N, any_otar = mean(otar_evidence), europepmc_only = mean(otar_evidence_source == "europepmc"),
            non_literature = mean(non_lit)), keyby = grp])

ft <- function(a, b, lab) {
  t <- rbind(c(sum(a), sum(!a)), c(sum(b), sum(!b))); x <- fisher.test(t)
  cat(sprintf("%-48s OR %.2f (%.2f-%.2f) P %.2g\n", lab, x$estimate, x$conf.int[1], x$conf.int[2], x$p.value))
}
o <- g$otar_evidence == 1
hp <- g$grp != "not_rank1"
ft(o[hp], o[!hp], "high priority vs other (step 53)")
ft(o[g$grp %in% c("rank1_sole", "rank1_multi")], o[g$grp == "not_rank1"], "coloc rank 1 only vs not rank 1")
ft(o[g$grp == "exonic_or_mr"], o[g$grp == "not_rank1"], "exonic/MR vs not rank 1")
ft(o[g$grp == "rank1_multi"], o[g$grp == "not_rank1"], "rank 1 multi-gene vs not rank 1")
ft(o[g$grp == "rank1_sole"], o[g$grp == "not_rank1"], "rank 1 sole vs not rank 1")
ft(g$non_lit[g$grp %in% c("rank1_sole", "rank1_multi")], g$non_lit[g$grp == "not_rank1"], "non-literature: rank 1 vs not rank 1")
ft(g$non_lit[g$grp == "rank1_multi"], g$non_lit[g$grp == "not_rank1"], "non-literature: rank 1 multi vs not rank 1")

mm <- merge(m[, .(list_genes, signal)], g[grp != "exonic_or_mr", .(list_genes, coloc_rank1, otar = otar_evidence, non_lit)], by = "list_genes")
mm <- mm[, if (.N >= 2 && any(coloc_rank1 == 1) && any(coloc_rank1 == 0)) .SD, by = signal]
for (v in c("otar", "non_lit")) {
  x <- as.numeric(mm[[v]]); sig <- split(seq_len(nrow(mm)), mm$signal); r1 <- mm$coloc_rank1 == 1
  st <- function(lab) mean(vapply(sig, function(i) mean(x[i][lab[i]]) - mean(x[i][!lab[i]]), 1))
  obs <- st(r1)
  nul <- replicate(10000, { l <- r1; for (i in sig) l[i] <- l[i][sample.int(length(i))]; st(l) })
  cat(sprintf("same signal %-8s: %d signals, %d genes; rank 1 %.2f vs others %.2f; mean diff %.3f, P one-sided %.3g\n",
              v, length(sig), nrow(mm), mean(x[r1]), mean(x[!r1]), obs, (1 + sum(nul >= obs)) / 10001))
}

###############################################################################################################
### (4) SAME-SIGNAL TEST BY SCORE GAP (added 2026-11-06)
### Signal-specific top gene(s) from the pooled score export of the burden plotting script
### (plots/paper_tables/Source_data_coloc_signal_gene_scores_pooled.tsv; same ranks as S8 / step 53). Only "ranked"
### signals (the top score is not shared by all coloc genes; sole and tied signals involve no choice). gap = top score
### minus the best non-top score (z units); gap >= 1 = clearly different top QTL dataset, < 1 = near-arbitrary choice.
### Genes as in (3): no OTAR genetic evidence, exonic/MR removed; signals need >= 1 top and >= 1 other gene left.
### Statistic and permutation as in (3). Also the unpaired Fisher test, top genes per stratum vs not rank 1.
###############################################################################################################

p <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_coloc_signal_gene_scores_pooled.tsv")
p <- p[signal_type == "ranked"]
p[, stratum := fifelse(gap >= 1, "gap_ge1", "gap_lt1")]
pg <- merge(p[, .(signal, list_genes = gene_name, top, gap, stratum)],
            g[grp != "exonic_or_mr", .(list_genes, otar = otar_evidence, non_lit)], by = "list_genes")
pg <- pg[, if (any(top) && any(!top)) .SD, by = signal]
for (st_name in c("all_ranked", "gap_ge1", "gap_lt1")) {
  d <- if (st_name == "all_ranked") pg else pg[stratum == st_name]
  for (v in c("otar", "non_lit")) {
    x <- as.numeric(d[[v]]); sig <- split(seq_len(nrow(d)), d$signal); r1 <- d$top
    st <- function(lab) mean(vapply(sig, function(i) mean(x[i][lab[i]]) - mean(x[i][!lab[i]]), 1))
    obs <- st(r1)
    nul <- replicate(10000, { l <- r1; for (i in sig) l[i] <- l[i][sample.int(length(i))]; st(l) })
    cat(sprintf("by gap %-10s %-8s: %d signals, %d genes; top %.2f (n %d) vs others %.2f (n %d); mean diff %.3f, P one-sided %.3g\n",
                st_name, v, length(sig), nrow(d), mean(x[r1]), sum(r1), mean(x[!r1]), sum(!r1), obs,
                (1 + sum(nul >= obs)) / 10001))
  }
}
top_ge1 <- unique(pg[top & stratum == "gap_ge1", list_genes]); top_lt1 <- unique(pg[top & stratum == "gap_lt1", list_genes])
ft(o[g$list_genes %in% setdiff(top_ge1, top_lt1)], o[g$grp == "not_rank1"], "unpaired: top at gap >= 1 vs not rank 1")
ft(o[g$list_genes %in% setdiff(top_lt1, top_ge1)], o[g$grp == "not_rank1"], "unpaired: top at gap < 1 vs not rank 1")
