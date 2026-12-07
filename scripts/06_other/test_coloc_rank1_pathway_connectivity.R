# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
###############################################################################################################
### IS THE COLOC RANK-1 GENE BETTER CONNECTED TO THE BIOLOGY OF THE OTHER IBD LOCI THAN THE OTHER COLOC GENES
### AT THE SAME SIGNAL? (pathway co-membership, leave-one-locus-out)
###
### Pre-specified 2026-11-04, reported whatever the result. Why: the burden tests cannot separate rank 1 from all
### coloc genes, and the pathway enrichment of core vs all genes (step 65, 2.3) is not paired by signal and uses
### pathways defined from the lists being compared. Here each candidate is scored by evidence from OTHER loci:
###
###   candidates   coloc genes of a signal (coloc matrices, all three phenotypes; score = max tissue z-score over
###                phenotypes, rank 1 = highest score, ties share the rank, as in step 53); signals with >= 2
###                candidates that have pathway annotation and whose rank-1 gene has annotation
###   pathways     MSigDB Hallmark + C2 canonical pathways (CP, BIOCARTA, KEGG, PID, REACTOME, WIKIPATHWAYS), as
###                in step 65; only pathways of 5-500 genes (very large sets connect almost every gene)
###   reference    genes nominated (any coloc gene, exonic or MR) at signals > 1 Mb away from the focal signal
###                (or on another chromosome); the focal signal's own candidates are never in its reference.
###                Main: all nominated genes (does not use the rank-1 label of the other loci);
###                sensitivity: core genes only (coloc rank 1, exonic, MR)
###   score(g)     |pathway neighbours of g in the reference| / |pathway neighbours of g|, where the pathway
###                neighbours of g are the genes sharing >= 1 pathway with it. Dividing by the number of
###                neighbours corrects for annotation depth: a well-studied gene with many pathways also has
###                many neighbours
###   statistic    burden-test style: percentile of the rank-1 gene's score among its signal's candidates
###                (fraction of the other candidates with a lower score, ties 1/2; 0.5 by chance), averaged over
###                signals; P from n_perm permutations of the scores within each signal (one-sided: is rank 1
###                better connected?)
###   reference    the same statistic for the closest gene, at signals where it is one of the candidates
###   secondary    mean within-signal Spearman of z-score vs connectivity score
###
### Writes plots/paper_tables/Source_data_coloc_rank1_pathway_connectivity_tests.tsv
###        plots/paper_tables/Source_data_coloc_rank1_pathway_connectivity_per_gene.tsv.gz
###############################################################################################################

# Setup (msigdbr is in this module, as for step 65):
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=8000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q cpu-interactive R

library(data.table)

rm(list = ls())
set.seed(1)

pheno <- c("ibd", "cd", "uc")
path_gwas <- "/path/to/ibdgwas/IIBDGC/"
path_out <- "~/git/IIBDGC_GWAS/plots/paper_tables/"
path_final <- paste0(path_gwas, "post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_")
n_perm <- 10000
min_pathway_size <- 5
max_pathway_size <- 500
locus_window <- 1e6


##############################################
# PATHWAYS (as in step 65, task 2)

load_pathways <- function() {
  library(msigdbr)
  sets <- rbindlist(lapply(c("C2", "H"), function(cat) {
    tmp <- as.data.table(msigdbr(species = "Homo sapiens", category = cat))
    subcat_col <- intersect(c("gs_subcat", "gs_subcollection"), colnames(tmp))[1]
    tmp[, .(gs_name, gene_symbol, subcategory = get(subcat_col))]
  }))
  sets <- sets[subcategory == "" | subcategory %in% c("CP", "CP:BIOCARTA", "CP:KEGG", "CP:PID", "CP:REACTOME", "CP:WIKIPATHWAYS")]
  lapply(split(sets$gene_symbol, sets$gs_name), unique)
}
pathways <- load_pathways()
sizes <- lengths(pathways)
pathways <- pathways[sizes >= min_pathway_size & sizes <= max_pathway_size]
cat(sprintf("%d pathways of %d-%d genes, %d genes\n", length(pathways), min_pathway_size, max_pathway_size, uniqueN(unlist(pathways))))

memb <- data.table(pathway = rep(names(pathways), lengths(pathways)), gene = unlist(pathways, use.names = FALSE))
gene_pathways <- split(memb$pathway, memb$gene)

# pathway neighbours of a gene: every gene sharing >= 1 pathway with it (itself excluded)
neighbours <- function(g) {
  p <- gene_pathways[[g]]
  if (is.null(p)) return(character(0))
  setdiff(unique(unlist(pathways[p], use.names = FALSE)), g)
}


##############################################
# SIGNALS, CANDIDATES AND NOMINATED GENES

signals <- fread(paste0(path_final, "exonic_variants.tsv.gz"), select = c("MarkerName", "exonic_variant_in_ld_gene_aac"))
signals[, `:=`(chr = sub(":.*", "", MarkerName), pos = as.numeric(sub("^[^:]+:([0-9]+):.*", "\\1", MarkerName)))]
stopifnot(!anyNA(signals$pos))

# coloc candidates: one score per (signal, gene), the max over the three phenotype matrices
zs <- rbindlist(lapply(pheno, function(ph)
  fread(paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/coloc_results/coloc_matrices/matrix_", ph, "_zscore_genes_tissue_noFM.tsv.gz"),
        select = c("IIBDGC_GWAS_index_variant", "gene_name", "score"))))
setnames(zs, "IIBDGC_GWAS_index_variant", "MarkerName")
zs <- zs[MarkerName %in% signals$MarkerName, .(score = max(score)), by = .(MarkerName, gene = gene_name)]
zs[, rank_zscore := frank(-score, ties.method = "min"), by = MarkerName]

# exonic and MR genes (as in step 53)
exo <- signals[exonic_variant_in_ld_gene_aac != "", .(MarkerName, aac = gsub("TSPO;TTLL12:TSPO:Thr147Ala", "TSPO:Thr147Ala", exonic_variant_in_ld_gene_aac, fixed = TRUE))]
exo <- unique(exo[, .(gene = gsub(":.*", "", unlist(strsplit(aac, ";", fixed = TRUE)))), by = MarkerName][gene != ""])
mr <- fread(paste0(path_final, "mr_results.tsv.gz"), select = c("MarkerName", "mr_gene_cd", "mr_gene_uc", "mr_gene_ibd"))
mr <- unique(rbindlist(lapply(c("mr_gene_cd", "mr_gene_uc", "mr_gene_ibd"), function(v) {
  x <- mr[!is.na(get(v)) & get(v) != "", c("MarkerName", v), with = FALSE]
  g <- strsplit(as.character(x[[v]]), "\\|")
  data.table(MarkerName = rep(x$MarkerName, lengths(g)), gene = as.character(unlist(g)))
})))
mr <- mr[MarkerName %in% signals$MarkerName]

nominated <- unique(rbind(zs[, .(MarkerName, gene, core = rank_zscore == 1)],
                          exo[, .(MarkerName, gene, core = TRUE)], mr[, .(MarkerName, gene, core = TRUE)]))
nominated <- nominated[, .(core = any(core)), by = .(MarkerName, gene)]
nominated <- merge(nominated, signals[, .(MarkerName, chr, pos)], by = "MarkerName")

# closest gene (step 44; a few signals list > 1, "|"-separated)
ng <- fread(paste0(path_final, "closest_gene.tsv.gz"), select = c("MarkerName", "closest_gene"))
ng <- unique(ng[!is.na(closest_gene) & closest_gene != "", .(closest = unlist(strsplit(closest_gene, "|", fixed = TRUE))), by = MarkerName])


##############################################
# CONNECTIVITY SCORES

cand <- copy(zs)
cand[, annotated := gene %in% names(gene_pathways)]
cand <- merge(cand, signals[, .(MarkerName, chr, pos)], by = "MarkerName")
cand[, closest := paste(MarkerName, gene) %in% ng[, paste(MarkerName, closest)]]

cat(sprintf("\ncoloc candidates: %d (signal, gene) pairs at %d signals; %.0f%% with pathway annotation\n",
            nrow(cand), uniqueN(cand$MarkerName), 100 * mean(cand$annotated)))

# informative signals: >= 2 annotated candidates, rank-1 gene annotated
sig_ok <- cand[, .(n_annot = sum(annotated), rank1_annot = any(rank_zscore == 1 & annotated)), by = MarkerName]
cat(sprintf("signals with >= 2 coloc genes: %d; >= 2 with pathway annotation: %d; of those, rank-1 gene annotated: %d\n",
            cand[, uniqueN(gene), by = MarkerName][V1 >= 2, .N], sig_ok[n_annot >= 2, .N], sig_ok[n_annot >= 2 & rank1_annot, .N]))
cand <- cand[MarkerName %in% sig_ok[n_annot >= 2 & rank1_annot, MarkerName] & annotated]

nb <- lapply(setNames(nm = unique(cand$gene)), neighbours)
cand[, n_neighbours := lengths(nb[gene])]

reference_for <- function(s_chr, s_pos, own, core_only) {
  r <- nominated[(chr != s_chr | abs(pos - s_pos) > locus_window) & (!core_only | core), unique(gene)]
  setdiff(r, own)
}
for (ref_set in c("all", "core")) {
  cand[, paste0("conn_", ref_set) := {
    ref <- reference_for(chr[1], pos[1], gene, ref_set == "core")
    vapply(gene, function(g) { n <- nb[[g]]; if (length(n)) sum(n %in% ref) / length(n) else NA_real_ }, numeric(1))
  }, by = MarkerName]
}


##############################################
# TESTS

# percentile of the flagged gene(s) among a signal's candidates (1 = highest score, 0.5 by chance)
flag_percentile <- function(x, flag) {
  if (length(x) < 2 || all(x == x[1])) return(NA_real_)
  mean(vapply(which(flag), function(g) (sum(x < x[g]) + 0.5 * (sum(x == x[g]) - 1)) / (length(x) - 1), numeric(1)))
}

within_signal_test <- function(d, score_col, flag_col, n_perm) {
  d <- d[!is.na(get(score_col))]
  d <- d[MarkerName %in% d[, .(n = .N, f = any(get(flag_col))), by = MarkerName][n >= 2 & f, MarkerName]]
  if (nrow(d) == 0) return(data.table(signals = 0L))
  sig <- split(seq_len(nrow(d)), d$MarkerName)
  x <- d[[score_col]]; fl <- d[[flag_col]]; z <- d$score
  stat <- function(x) c(pct = mean(vapply(sig, function(i) flag_percentile(x[i], fl[i]), numeric(1)), na.rm = TRUE),
                        rho = mean(vapply(sig, function(i) suppressWarnings(cor(z[i], x[i], method = "spearman")), numeric(1)), na.rm = TRUE))
  obs <- stat(x)
  to <- unlist(sig, use.names = FALSE)
  null <- t(vapply(seq_len(n_perm), function(k) {
    xp <- x; xp[to] <- x[unlist(lapply(sig, function(i) i[sample.int(length(i))]), use.names = FALSE)]; stat(xp)
  }, numeric(2)))
  n_inf <- sum(vapply(sig, function(i) !all(x[i] == x[i][1]), logical(1)))
  data.table(signals = length(sig), signals_informative = n_inf, genes = nrow(d),
             percentile = obs[["pct"]], percentile_null = mean(null[, "pct"], na.rm = TRUE),
             p_percentile = (1 + sum(null[, "pct"] >= obs[["pct"]], na.rm = TRUE)) / (n_perm + 1),
             spearman = obs[["rho"]], spearman_null = mean(null[, "rho"], na.rm = TRUE),
             p_spearman = (1 + sum(null[, "rho"] >= obs[["rho"]], na.rm = TRUE)) / (n_perm + 1))
}

cand[, rank1 := rank_zscore == 1]
tests <- rbindlist(lapply(c("all", "core"), function(ref_set) rbindlist(list(
  cbind(gene_tested = "coloc rank 1", reference = ref_set, within_signal_test(cand, paste0("conn_", ref_set), "rank1", n_perm)),
  cbind(gene_tested = "closest gene", reference = ref_set, within_signal_test(cand, paste0("conn_", ref_set), "closest", n_perm))), fill = TRUE)), fill = TRUE)
print(tests)

# descriptive: connectivity by rank
print(cand[, .(genes = .N, mean_conn_all = mean(conn_all, na.rm = TRUE), median_conn_all = median(conn_all, na.rm = TRUE),
               median_neighbours = median(n_neighbours)), keyby = .(rank = pmin(rank_zscore, 4L))])

fwrite(tests, paste0(path_out, "Source_data_coloc_rank1_pathway_connectivity_tests.tsv"), sep = "\t")
fwrite(cand, paste0(path_out, "Source_data_coloc_rank1_pathway_connectivity_per_gene.tsv.gz"), sep = "\t")
