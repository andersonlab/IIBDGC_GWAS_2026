# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### DOES THE HIGH-PRIORITY GENE CARRY MORE EXOME BURDEN HERITABILITY THAN THE CLOSEST GENE AT THE SAME SIGNAL?
###
### The gene-set tests (plot_comparisons_mean_burden_heritability_and_coloc_ranks_noFM.R, Extended Data Fig. 5)
### compare each set with random nearby genes, not the sets with each other: genes_coloc_rank1_mr_exo and
### genes_closest have nearly the same mean burden r2, but they share many genes and cover different signals
### (the closest-gene set includes the signals without coloc / MR / exonic evidence). Here the comparison is
### paired, within signal:
###   - high-priority gene(s) of a signal = coloc rank 1 (top tissue z-score), exonic and MR genes, built as in
###     step 53 (genes_coloc_rank1_mr_exo); closest gene from step 44
###   - per phenotype, signals as in step 53 (ibd: all; cd: IBD + CD; uc: IBD + UC); burden r2 from the WES
###     burden reference of that phenotype (NSYN_AM mask); NOD2 excluded, as in the gene-set tests
###   - each signal is classed by the overlap of its high-priority and closest gene(s) (with burden data; a few
###     signals list > 1 closest gene):
###       same        every high-priority gene is a closest gene          (no information, counted only)
###       partial     some, but not all, high-priority genes are closest genes
###       discordant  no high-priority gene is a closest gene             (main test)
###   - per signal: d = mean r2 of its high-priority genes - mean r2 of its closest gene(s)
###   - tests on the discordant signals (main) and on discordant + partial:
###       sign test        number of signals with d > 0 vs d < 0 (ties dropped), binomial P, two-sided
###       Wilcoxon         signed-rank test on d, two-sided
###       sign-flip perm   mean d, with the sign of each signal's d flipped at random (n_perm), two-sided
###     burden r2 is very skewed, so the sign test is the robust one; the mean d can be driven by a few genes
###
### Writes plots/paper_tables/Source_data_burden_heritability_high_priority_vs_closest_tests.tsv
###        plots/paper_tables/Source_data_burden_heritability_high_priority_vs_closest_per_signal.tsv.gz
###
### Section 2 (added 2026-11-04): the same paired comparison against gold-standard IBD genes (monogenic IBD,
### IBD drug targets phase >= 3, IBD-PID panel) - see its header below
###############################################################################################################

# Setup (run in shell before starting R, or run with Rscript):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=8000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R

library(data.table)

rm(list = ls())
set.seed(1)

pheno <- c("ibd", "cd", "uc")
path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_burden <- "/path/to/project"
path_out <- "~/git/IIBDGC_GWAS/plots/paper_tables/"
path_final <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_")
n_perm <- 10000
exclude_genes <- "NOD2"

signals_by_pheno <- list(ibd = c("IBD_unsaturated", "IBD_saturated", "CD", "UC"),
                         cd  = c("IBD_unsaturated", "IBD_saturated", "CD"),
                         uc  = c("IBD_unsaturated", "IBD_saturated", "UC"))


##############################################
# GENES PER SIGNAL (as in step 53)

# final independent signals
all <- fread(paste0(path_final, "exonic_variants.tsv.gz"))
all <- as.data.frame(all)
dim(all)
# [1] 619 ...
signals <- as.data.table(all)[, .(MarkerName, phenotype)]

# closest gene (step 44)
ng <- fread(paste0(path_final, "closest_gene.tsv.gz"), select = c("MarkerName", "closest_gene"))
ng <- ng[MarkerName %in% signals$MarkerName & !is.na(closest_gene) & closest_gene != ""]
stopifnot(!anyDuplicated(ng$MarkerName))
# a few signals list more than one closest gene, "|"-separated (e.g. "IFNAR2-IL10RB|IL10RB", "ENSG00000289701|CARD9"):
# one row per (signal, closest gene)
ng_long <- unique(ng[, .(closest = unlist(strsplit(closest_gene, "|", fixed = TRUE))), by = MarkerName])
cat(sprintf("signals with > 1 closest gene: %d\n", ng[grepl("|", closest_gene, fixed = TRUE), .N]))

# signal class from its high-priority genes h and closest genes c ("|"-separated):
#   same        every high-priority gene is a closest gene
#   partial     some, but not all, high-priority genes are closest genes
#   discordant  no high-priority gene is a closest gene
classify <- function(h, c) mapply(function(h, c) {
  h <- strsplit(h, "|", fixed = TRUE)[[1]]; c <- strsplit(c, "|", fixed = TRUE)[[1]]
  if (all(h %in% c)) "same" else if (any(h %in% c)) "partial" else "discordant"
}, h, c, USE.NAMES = FALSE)

# coloc rank 1: gene(s) with the largest tissue z-score of the signal, over the three phenotype matrices (step 53,
# "Option 2"; ties keep all top genes)
zs <- rbindlist(lapply(pheno, function(ph)
  fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_", ph, "_zscore_genes_tissue_noFM.tsv.gz"),
        select = c("IIBDGC_GWAS_index_variant", "gene_name", "score"))))
zs <- zs[IIBDGC_GWAS_index_variant %in% signals$MarkerName]
rank1 <- unique(zs[, .SD[score == max(score)], by = IIBDGC_GWAS_index_variant][, .(MarkerName = IIBDGC_GWAS_index_variant, gene = gene_name)])

# exonic genes (step 53)
exo <- as.data.frame(all)[which(all$exonic_variant_in_ld_gene_aac != ""), c("MarkerName", "exonic_variant_in_ld_gene_aac")]
exo$exonic_variant_in_ld_gene_aac <- gsub("TSPO;TTLL12:TSPO:Thr147Ala", "TSPO:Thr147Ala", exo$exonic_variant_in_ld_gene_aac, fixed = TRUE)
exo_split <- strsplit(exo$exonic_variant_in_ld_gene_aac, ";", fixed = TRUE)
exo <- unique(data.table(MarkerName = rep(exo$MarkerName, lengths(exo_split)), gene = gsub(":.*", "", unlist(exo_split))))
exo <- exo[gene != ""]

# MR genes (step 53)
mr <- fread(paste0(path_final, "mr_results.tsv.gz"), select = c("MarkerName", "mr_gene_cd", "mr_gene_uc", "mr_gene_ibd"))
mr <- unique(rbindlist(lapply(c("mr_gene_cd", "mr_gene_uc", "mr_gene_ibd"), function(v) {
  x <- mr[!is.na(get(v)) & get(v) != "", c("MarkerName", v), with = FALSE]
  g <- strsplit(as.character(x[[v]]), "\\|")
  data.table(MarkerName = rep(x$MarkerName, lengths(g)), gene = as.character(unlist(g)))
})))

hp <- unique(rbind(rank1[, source := "coloc_rank1"], exo[, source := "exonic"], mr[, source := "mr"]))
hp <- merge(hp, signals, by = "MarkerName")
cat(sprintf("high-priority signal-gene pairs: %d (%d signals); by source:\n", uniqueN(hp[, .(MarkerName, gene)]), uniqueN(hp$MarkerName)))
print(hp[, .N, by = source])


##############################################
# PAIRED COMPARISON PER PHENOTYPE

paired_tests <- function(d, n_perm) {
  d <- d[!is.na(d)]
  n <- length(d)
  if (n == 0) return(data.table(n_signals = 0L))
  pos <- sum(d > 0); neg <- sum(d < 0)
  obs <- mean(d)
  null <- vapply(seq_len(n_perm), function(k) mean(d * sample(c(-1, 1), n, replace = TRUE)), numeric(1))
  data.table(n_signals = n, hp_higher = pos, closest_higher = neg, ties = n - pos - neg,
             p_sign = if (pos + neg > 0) binom.test(pos, pos + neg)$p.value else NA_real_,
             median_d = median(d), mean_d = obs,
             p_wilcoxon = if (pos + neg > 0) suppressWarnings(wilcox.test(d)$p.value) else NA_real_,
             p_signflip = (1 + sum(abs(null) >= abs(obs))) / (n_perm + 1))
}

per_signal <- list()
tests <- list()
for (ph in pheno) {

  ref <- as.data.table(readRDS(paste0(path_burden, "burden_heritability_enrichment_reference_", ph, "_nsyn_am.rds")))
  ref <- unique(ref[!geneid %in% exclude_genes, .(gene = geneid, r2)])
  stopifnot(!anyDuplicated(ref$gene))

  sig_ph <- signals[phenotype %in% signals_by_pheno[[ph]], MarkerName]

  h <- merge(unique(hp[MarkerName %in% sig_ph, .(MarkerName, gene)]), ref, by = "gene")     # high-priority genes with burden data
  cl <- merge(ng_long[MarkerName %in% sig_ph], ref[, .(closest = gene, r2_closest = r2)], by = "closest")    # closest gene(s) with burden data
  cl <- cl[, .(closest = paste(sort(closest), collapse = "|"), r2_closest = mean(r2_closest)), by = MarkerName]

  s <- merge(h[, .(hp_genes = paste(sort(gene), collapse = "|"), n_hp = .N, r2_hp = mean(r2)), by = MarkerName], cl, by = "MarkerName")
  s[, class := classify(hp_genes, closest)]
  s[, `:=`(d = r2_hp - r2_closest, pheno = ph)]

  cat(sprintf("\n%s: %d signals with high-priority and closest genes with burden data\n", ph, nrow(s)))
  print(s[, .N, by = class])

  tests[[ph]] <- rbind(
    cbind(pheno = ph, signals = "discordant",           paired_tests(s[class == "discordant", d], n_perm),
          mean_r2_hp = s[class == "discordant", mean(r2_hp)], mean_r2_closest = s[class == "discordant", mean(r2_closest)]),
    cbind(pheno = ph, signals = "discordant + partial", paired_tests(s[class != "same", d], n_perm),
          mean_r2_hp = s[class != "same", mean(r2_hp)], mean_r2_closest = s[class != "same", mean(r2_closest)]),
    fill = TRUE)
  tests[[ph]][, n_same := s[class == "same", .N]]
  per_signal[[ph]] <- s
}

tests <- rbindlist(tests, fill = TRUE)
print(tests)

# signals driving the difference (largest |d|) among the discordant ones
per_signal <- rbindlist(per_signal)
print(per_signal[class == "discordant"][order(-abs(d)), head(.SD, 10), by = pheno][, .(pheno, MarkerName, hp_genes, r2_hp, closest, r2_closest, d)])

fwrite(tests, paste0(path_out, "Source_data_burden_heritability_high_priority_vs_closest_tests.tsv"), sep = "\t")
fwrite(per_signal, paste0(path_out, "Source_data_burden_heritability_high_priority_vs_closest_per_signal.tsv.gz"), sep = "\t")


#################################################################################################################
### 2. GOLD-STANDARD GENES: IS THE HIGH-PRIORITY GENE MORE OFTEN A KNOWN IBD GENE THAN THE CLOSEST GENE?
###
### Pre-specified (2026-11-04), reported whatever the result. Gold standards, defined independently of the GWAS
### nominations:
###   monogenic     monogenic IBD genes, Bolton high and moderate penetrance (as in step 57)
###   drug_ph34     targets of drugs with an IBD indication that reached phase 3 or approval (OTAR 26.03, step 58)
###   pid           Genomics England IBD-PID panel v9.91 (broad, secondary; as in step 57)
### All signals (not split by phenotype: the gold standards are not phenotype specific). Signals are classed by gene
### identity only (no burden data needed): same / partial / discordant as in section 1. Per signal:
###   d = fraction of its high-priority genes in the gold standard - fraction of its closest gene(s) in it (0/1 for
### the usual single closest gene; the fraction, not "any", so that signals with several genes get no extra chances). Sign test on
### the discordant signals with d != 0 (main), two-sided. Sensitivity: (i) signals with one high-priority gene
### only, (ii) excluding signals with an exonic nomination - monogenic genes and coding variants overlap by
### construction. Counts are small: expect wide intervals.
###
### Writes plots/paper_tables/Source_data_gold_standard_high_priority_vs_closest_tests.tsv
###        plots/paper_tables/Source_data_gold_standard_high_priority_vs_closest_per_signal.tsv.gz

mono <- fread(paste0(path_gwas, "resources/monogenic_pid_genes/list_monogenic_ibd_list_20260201.csv"))
mono <- mono[mono$`list_2026 (based on Bolton high, moderate penetrance)` == "bolton_high_moderate_penetrance"]
pid <- fread(paste0(path_gwas, "resources/monogenic_pid_genes/IBD_PID_GenomicsEngland_v9.91_20261014.tsv"))
drug <- fread(paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_drugs_genes_pairs_ibd_clinical_trials.tsv.gz"))

gold <- list(monogenic = unique(mono$Gene[mono$Gene != ""]),
             drug_ph34 = unique(drug[maxClinicalStage_rec >= 3 & !is.na(gene_name) & gene_name != "", gene_name]),
             pid       = setdiff(unique(pid[[1]][pid[[1]] != ""]), c("ISCA-37446-Loss", "ISCA-37433-Loss")))
print(sapply(gold, length))
# expected: monogenic 64 genes (step 57), pid 612 (step 57)

hp_sig <- unique(hp[, .(MarkerName, gene, source)])
gs <- merge(hp_sig[, .(hp_genes = paste(sort(unique(gene)), collapse = "|"), n_hp = uniqueN(gene),
                       exonic = any(source == "exonic")), by = MarkerName],
            ng_long[, .(closest = paste(sort(closest), collapse = "|")), by = MarkerName], by = "MarkerName")
gs[, class := classify(hp_genes, closest)]
cat(sprintf("\n%d signals with high-priority and closest genes\n", nrow(gs)))
print(gs[, .N, by = class])

for (g in names(gold)) {
  gs[, paste0("hp_frac_", g) := vapply(strsplit(hp_genes, "|", fixed = TRUE), function(x) mean(x %in% gold[[g]]), numeric(1))]
  gs[, paste0("closest_", g) := vapply(strsplit(closest, "|", fixed = TRUE), function(x) mean(x %in% gold[[g]]), numeric(1))]
}

sign_test <- function(d) {
  pos <- sum(d > 0); neg <- sum(d < 0)
  data.table(signals = length(d), hp_more = pos, closest_more = neg,
             p_sign = if (pos + neg > 0) binom.test(pos, pos + neg)$p.value else NA_real_,
             share_hp = if (pos + neg > 0) pos / (pos + neg) else NA_real_,
             ci_low = if (pos + neg > 0) binom.test(pos, pos + neg)$conf.int[1] else NA_real_,
             ci_up = if (pos + neg > 0) binom.test(pos, pos + neg)$conf.int[2] else NA_real_)
}

subsets <- list(discordant                = gs[class == "discordant"],
                discordant_single_hp_gene = gs[class == "discordant" & n_hp == 1],
                discordant_no_exonic      = gs[class == "discordant" & !exonic],
                all_signals               = gs)
gold_tests <- rbindlist(lapply(names(gold), function(g) rbindlist(lapply(names(subsets), function(sn) {
  x <- subsets[[sn]]
  d <- x[[paste0("hp_frac_", g)]] - x[[paste0("closest_", g)]]
  cbind(gold_standard = g, subset = sn, sign_test(d),
        hp_genes_in_gold = sum(x[[paste0("hp_frac_", g)]] > 0), closest_in_gold = sum(x[[paste0("closest_", g)]]))
}))))
print(gold_tests)

# the signals behind the counts (discordant, either gene in a gold standard)
show_cols <- c("MarkerName", "hp_genes", "closest", grep("^(hp_frac|closest)_", names(gs), value = TRUE))
print(gs[class == "discordant" & rowSums(gs[class == "discordant", grep("^(hp_frac|closest)_(monogenic|drug_ph34)", names(gs)), with = FALSE]) > 0, ..show_cols])

fwrite(gold_tests, paste0(path_out, "Source_data_gold_standard_high_priority_vs_closest_tests.tsv"), sep = "\t")
fwrite(gs, paste0(path_out, "Source_data_gold_standard_high_priority_vs_closest_per_signal.tsv.gz"), sep = "\t")


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: section E burdenR_hp_vs_closest.Rout (lustre log dir)
# main burden figure P (cd / ibd / uc): c 2.6e-3 / 9.5e-5 / 0.015; d 8.5e-4 / 4.8e-5 / 6.5e-3
# (paper_tables/Source_data_burden_heritability_high_priority_vs_closest_tests.tsv, Source_data_gold_standard_*)
