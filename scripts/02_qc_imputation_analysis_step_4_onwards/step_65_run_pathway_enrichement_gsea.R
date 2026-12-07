# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# https://yanglab.westlake.edu.cn/software/gcta/#Tutorial

# assign zscores to each gene based on the index variant:

# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=6000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q cpu-interactive R

library(data.table)
library(clusterProfiler)
library(msigdbr)
library(magrittr)
library(rtracklayer)
library(fgsea)
library(ggplot2)
library(ggpubr)

rm(list=ls())

# 2026-12-01 (tracker H7): expected-output comments updated from the stage 3 re-run log (coloc score fix + rule A;
# plots/tmp_logs_scorefix/rerun_coloc_score_fix_step65.Rout; gene list 673 -> 715, core 369 -> 384). Chain B
# (2026-11-19) values kept in brackets or below the new ones. Narrative comments that interpret chain B numbers
# (task 1 selected background, 2.3, 4.1b) have a "stage 3 run 2026-12-01" line added; their conclusions were not
# re-written. Pre-edit copy: scripts/deprecated/deprecated_step_65_run_pathway_enrichement_gsea_before_H7_comments_2026_12_01.R

###########################
# OVERREPRESENTATION TEST #
###########################


############################################################################################################################################################
# 1. load the effector genes


path_gwas<-"/path/to/ibdgwas/IIBDGC/"
list_genes<-fread(paste0(path_gwas,"post_imputation/2022/analysis/final_tables/list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic.tsv.gz"))
dim(list_genes)
# [1] 714  28   (2026-12-02 run; 2026-12-01: 715 28; chain B 673)


############################################################################################################################################################
# 2. get the background distribution

# all genes

gtf<-rtracklayer::import(paste(path_gwas,'post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz',sep=""))
gene<-as.data.frame(gtf)
rm(gtf)

gene<-gene[which(gene$gene_type %in% c("protein_coding","lncRNA","IG_C_gene","IG_C_pseudogene","IG_D_gene","IG_J_gene","IG_J_pseudogene","IG_pseudogene","IG_V_gene","IG_V_pseudogene")),]

# protein-coding genes only (used in task 2 to check for annotation bias)
protein_coding_genes<-unique(gene$gene_name[which(gene$gene_type=="protein_coding")])
length(protein_coding_genes)

gene<-gene[,"gene_name",drop=F]
gene<-gene[!duplicated(gene),,drop=F]
dim(gene)
# [1] 39268     1

all_genes<-gene$gene_name
rm(gene)

# genes in IBD regions  (see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_43.1_add_gene_names_to_regions.R)
reg<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_regions_420_cojo_supervised_plus_unsupervised_with_gene_names.tsv.gz",sep=""))
ibd_regions_genes<-unlist(strsplit(reg$genes_coding,"\\|"))
length(ibd_regions_genes)
# [1] 7109



# genes in IBD regions expanded
reg_exp<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_regions_420_cojo_supervised_plus_unsupervised_with_gene_names_expanded.tsv.gz",sep=""))
ibd_regions_exp_genes<-unlist(strsplit(reg_exp$genes_coding,"\\|"))
length(ibd_regions_exp_genes)
# [1] 10796   (chain B run 2026-11-19, after the step 42 re-classification); was 10795

rm(reg,reg_exp)


############################################################################################################################################################
# 3. Select the pathways

tmp<-as.data.frame(msigdbr_collections())
tmp
#    gs_cat       gs_subcat num_genesets
# 1      C1                          299
# 2      C2             CGP         3384
# 3      C2              CP           29
# 4      C2     CP:BIOCARTA          292
# 5      C2         CP:KEGG          186
# 6      C2          CP:PID          196
# 7      C2     CP:REACTOME         1615
# 8      C2 CP:WIKIPATHWAYS          664
# 9      C3       MIR:MIRDB         2377
# 10     C3  MIR:MIR_Legacy          221
# 11     C3        TFT:GTRD          518
# 12     C3  TFT:TFT_Legacy          610
# 13     C4             CGN          427
# 14     C4              CM          431
# 15     C5           GO:BP         7658
# 16     C5           GO:CC         1006
# 17     C5           GO:MF         1738
# 18     C5             HPO         5071
# 19     C6                          189
# 20     C7     IMMUNESIGDB         4872
# 21     C7             VAX          347
# 22     C8                          700
# 23      H                           50

# msigdbr_df isn't defined here (not an exported object in current msigdbr versions) -
# this is a leftover from an earlier interactive session; see mm_hallmark_sets below for
# the actual output structure of msigdbr()
# head(msigdbr_df)
# # A tibble: 6 x 15
#   gs_cat gs_subcat gs_name gene_symbol entrez_gene ensembl_gene human_gene_symb…
#   <chr>  <chr>     <chr>   <chr>             <int> <chr>        <chr>           
# 1 H      ""        HALLMA… ABCA1                19 ENSG0000016… ABCA1           
# 2 H      ""        HALLMA… ABCB8             11194 ENSG0000019… ABCB8           



### TASK 1: evaluate enrichement with different backgrounds - use as reference Hallmark 

mm_hallmark_sets <- msigdbr(
  species = "Homo sapiens",
  category = "H"
)

length(table(mm_hallmark_sets$gs_name))
# [1] 50

# reformat to work with fgsea
pathwaysH = split(x = mm_hallmark_sets$gene_symbol, f = mm_hallmark_sets$gs_name)

# fixed list of IBD genes
fg <- list_genes$list_genes

# Rationale for the background: the universe should be the pool of genes that could have been nominated.
# The effector genes were only nominated from IBD regions, and genes in GWAS regions can already be enriched
# for immune pathways, so a genome-wide background could inflate the enrichment. The IBD regions +/-500Kb
# (ibd_regions_exp_genes, see step_43.1) cover genes nominated via eQTL coloc/MR outside the region bounds.
# Note the region gene lists are protein-coding only (step_43.1), whereas all_genes also has lncRNA/IG genes,
# so all_genes_pc is added to separate the effect of the genome-wide background from the gene types.
all_genes_pc<-intersect(all_genes,protein_coding_genes)

background_lists<-list(all_genes=all_genes,all_genes_pc=all_genes_pc,ibd_regions_genes=ibd_regions_genes,ibd_regions_exp_genes=ibd_regions_exp_genes)

# fora() silently drops foreground genes missing from the universe: check how many nominated genes are
# in each background (ideally all for ibd_regions_exp_genes; missing genes are non-coding or outside the regions)
sapply(background_lists, function(b) sum(unique(fg) %in% b))
#             all_genes          all_genes_pc     ibd_regions_genes ibd_regions_exp_genes 
#                   700                   584                   570                   584   (2026-12-02 run; 2026-12-01: 701 / 585 / 571 / 585; chain B 660 / 554 / 541 / 554)
length(unique(fg))
# [1] 714   (2026-12-02 run; 2026-12-01: 715; chain B 673)
# setdiff below: 130 genes in the stage 3 run 2026-12-01 (chain B 119), same kinds; earlier note: 119 genes, all non-coding / IG / ENSG-only (+ GBA, KIAA1109, SPATA31F1, CLECL1) (chain B run 2026-11-19, after the step 42 re-classification)
setdiff(unique(fg),ibd_regions_exp_genes)

fora_pvals<-lapply(names(background_lists), function(nm) {
  tmp <- fora(genes=fg, universe=background_lists[[nm]], pathways=pathwaysH)
  setNames(tmp[,c("pathway","padj")], c("pathway",paste0(nm,"_pval")))
})

dat<-Reduce(function(x,y) merge(x,y,by="pathway"), fora_pvals)

lim_max<-max(-log10(dat$ibd_regions_genes_pval),-log10(dat$all_genes_pval),-log10(dat$all_genes_pc_pval),-log10(dat$ibd_regions_exp_genes_pval))

# colour pathways by significance (padj<0.05): blue if significant on both axes,
# black if significant on the y axis (all_genes) only, grey otherwise
sig_colour<-function(x_pval,y_pval){
  ifelse(x_pval<0.05 & y_pval<0.05,"blue",
  ifelse(y_pval<0.05 & x_pval>=0.05,"black","grey"))
}

sig_colours<-c(blue="blue",black="black",grey="grey")

dat$colour_p1<-sig_colour(dat$ibd_regions_exp_genes_pval,dat$all_genes_pval)
dat$colour_p2<-sig_colour(dat$ibd_regions_genes_pval,dat$all_genes_pval)

dat$colour_p3<-sig_colour(dat$ibd_regions_genes_pval,dat$ibd_regions_exp_genes_pval)

p1<-ggplot(dat, aes(x = -log10(ibd_regions_exp_genes_pval), y=-log10(all_genes_pval), colour=colour_p1)) +
  geom_point() +
  scale_colour_manual(values=sig_colours) +
  theme_minimal() + xlim(0,lim_max) + ylim(0,lim_max)+ geom_abline(color="grey")

p2<-ggplot(dat, aes(x = -log10(ibd_regions_genes_pval), y=-log10(all_genes_pval), colour=colour_p2)) +
  geom_point() +
  scale_colour_manual(values=sig_colours) +
  theme_minimal() + xlim(0,lim_max) + ylim(0,lim_max)+ geom_abline(color="grey")


table(dat$colour_p1)
# black  blue  grey 
#     8    15    27   (stage 3 run 2026-12-01; chain B 11 / 13 / 26)

table(dat$colour_p2)
# black  blue  grey 
#    12    11    27   (stage 3 run 2026-12-01; chain B 14 / 10 / 26)

p3<-ggplot(dat, aes(x = -log10(ibd_regions_genes_pval), y=-log10(ibd_regions_exp_genes_pval), colour=colour_p3)) +
  geom_point() +
  scale_colour_manual(values=sig_colours) +
  theme_minimal() + xlim(0,lim_max) + ylim(0,lim_max) + geom_abline(color="grey")

table(dat$colour_p3)
# black  blue  grey 
#     4    11    35   (stage 3 run 2026-12-01; chain B 3 / 10 / 37)

# genome-wide protein-coding background vs the background used in task 2
dat$colour_p4<-sig_colour(dat$ibd_regions_exp_genes_pval,dat$all_genes_pc_pval)

p4<-ggplot(dat, aes(x = -log10(ibd_regions_exp_genes_pval), y=-log10(all_genes_pc_pval), colour=colour_p4)) +
  geom_point() +
  scale_colour_manual(values=sig_colours) +
  theme_minimal() + xlim(0,lim_max) + ylim(0,lim_max) + geom_abline(color="grey")

table(dat$colour_p4)
# black  blue  grey 
#     1    14    35   (stage 3 run 2026-12-01; chain B 2 / 12 / 36)

# number of Hallmark pathways with padj<0.05 per background
# (dat is a data.table from fora: as.data.frame so grep() selects columns; dat[,grep(...)] returns the indices and
#  stopped the Rscript run in chain B, 2026-11-19)
colSums(as.data.frame(dat)[,grep("_pval$",colnames(dat))]<0.05)
#             all_genes_pval          all_genes_pc_pval     ibd_regions_genes_pval ibd_regions_exp_genes_pval 
#                         23                         15                         11                         15   (stage 3 run 2026-12-01; chain B 24 / 14 / 10 / 13)


### SELECTED BACKGROUND: protein-coding genes in the IBD regions +/-500Kb (ibd_regions_exp_genes)
# From the tables above (50 Hallmark pathways, padj<0.05), the significant pathways are nested:
#   - IBD regions (strict):          10 significant
#   - IBD regions +/-500Kb:          13 significant - includes all 10 from the strict regions, +3 (p3)
#   - all genes (genome-wide):       24 significant - includes all 13 from the extended regions, +11 (p1)
#   - all protein-coding genes:      14 significant - 12 shared with the extended regions, +2 (p4; colSums and
#                                    table(dat$colour_p4) above, chain B run 2026-11-19)
#   stage 3 run 2026-12-01 (score fix + rule A): strict 11; +/-500Kb 15 (all 11 strict, +4); all genes 23 (all 15,
#   +8); all protein-coding 15 (14 shared with the extended regions, +1) - still nested, same conclusion
# The 11 extra pathways with all genes are mostly an artefact of the gene types: all_genes includes lncRNA/IG
# genes that are never in a pathway, which enlarges the universe and inflates every pathway's enrichment.
# Restricting the genome-wide background to protein-coding genes (p4) gives almost the same results as the
# extended regions, so the enrichment is robust to the background once gene types are matched.
# The extended regions are still preferred because they are the actual pool of candidate genes (the effector
# genes were only nominated from IBD regions), which is the conservative and conceptually correct universe.
# The strict regions miss genes nominated via eQTL coloc/MR outside the region bounds (dropped by fora),
# while the +/-500Kb regions give consistent results (all 10 strict pathways replicate) and keep these genes.
# -> ibd_regions_exp_genes is used as background in task 2; the other backgrounds are a sensitivity analysis
#    (Supplementary_figure_pathway_enrichemnt_backgroung_list_genes.png).
# Check the coverage output above (setdiff) before relying on this: if protein-coding nominated genes fall
# outside ibd_regions_exp_genes, widen the flank in step_43.1 to the window used to nominate the genes.


p<-ggarrange(p2,p1,p3,p4,ncol=2,nrow=2,legend="none")


ggsave(
  paste0("~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_figure_pathway_enrichemnt_backgroung_list_genes.png"),
  p,
  width     = 90,
  height    = 90,
  dpi       = 600,
  units     = "mm",
  limitsize = TRUE,
  scale     = 2
)

###########################################
### TASK 2: select the categories to include: Hallmark genes and curated gene sets

# https://www.gsea-msigdb.org/gsea/msigdb/collections.jsp

#    gs_cat       gs_subcat num_genesets
# 1      C1                          299 - C1 - Gene sets corresponding to human chromosome cytogenetic bands
# 2      C2             CGP         3384 - C2 Gene sets in this collection are curated from various sources, including online pathway databases and the biomedical literature. Many sets are also contributed by individual domain experts. The gene set page for each gene set lists its source. The C2 collection is divided into the following two subcollections: Chemical and genetic perturbations (CGP) and Canonical pathways (CP)
# 3      C2              CP           29
# 4      C2     CP:BIOCARTA          292
# 5      C2         CP:KEGG          186
# 6      C2          CP:PID          196 - Canonical Pathways gene sets derived from the PID pathway database.
# 7      C2     CP:REACTOME         1615 
# 8      C2 CP:WIKIPATHWAYS          664
# 9      C3       MIR:MIRDB         2377 - C3 Gene sets representing potential targets of regulation by transcription factors or microRNAs. The sets consist of genes grouped by elements they share in their non-protein coding regions. The elements represent known or likely cis-regulatory elements in promoters and 3'-UTRs. The C3 collection is divided into two subcollections: microRNA targets (MIR) and transcription factor targets (TFT)
# 10     C3  MIR:MIR_Legacy          221
# 11     C3        TFT:GTRD          518
# 12     C3  TFT:TFT_Legacy          610
# 13     C4             CGN          427 -Computational gene sets defined by mining large collections of cancer-oriented expression data. This collection is divided into three subcollections: Curated Cancer Cell Atlas (3CA), Cancer gene neighborhoods (CGN), and Cancer modules (CM).
# 14     C4              CM          431
# 18     C5             HPO         5071 - Gene sets in this collection are derived from ontology resources. divided into four sub collections derived from ontology annotations. Ontology annotations were curated from databases maintained by their respective authorities.
# 19     C6                          189
# 20     C7     IMMUNESIGDB         4872 - C7 Gene sets that represent cell states and perturbations within the immune system. 
# 21     C7             VAX          347
# 22     C8                          700 - Gene sets that contain cluster marker genes for cell types identified in single-cell sequencing studies of human tissue. These gene sets have been curated from the literature and represent signature genes and cell type identifications as represented in their respective originating publications. The gene sets present in this collection cover a number of cell types from Heart, GI Tract, Pancreas, Kidney, Liver, the Immune system, Retina, Olfactory tissue, and the Brain. 
# 23      H                           50 - We envision this collection as the starting point for your exploration of the MSigDB resource and GSEA. Hallmark gene sets summarize and represent specific well-defined biological states or processes and display coherent expression. These gene sets were generated by a computational methodology based on identifying gene set overlaps and retaining genes that display coordinate expression. The hallmarks reduce noise and redundancy and provide a better delineated biological space for GSEA.

gs_categories<-c("C2","H")
gs_subcategories<-c("CP","CP:BIOCARTA","CP:KEGG","CP:PID","CP:REACTOME","CP:WIKIPATHWAYS")

# get the pathways once: Hallmark sets (no subcategory) plus only the C2 subcategories in gs_subcategories
get_selected_pathways <- function(gs_categories, gs_subcategories) {
  mm_sets <- rbindlist(lapply(gs_categories, function(cat) {
    tmp <- as.data.table(msigdbr(species = "Homo sapiens", category = cat))
    # the subcategory column is gs_subcat in msigdbr < 10 and gs_subcollection from 10 onwards
    subcat_col <- intersect(c("gs_subcat","gs_subcollection"), colnames(tmp))[1]
    tmp$category <- cat
    tmp$subcategory <- tmp[[subcat_col]]
    tmp[, c("gs_name","gene_symbol","category","subcategory")]
  }))
  mm_sets<-mm_sets[which(mm_sets$subcategory=="" | mm_sets$subcategory %in% gs_subcategories),]
  # label categories without subcategory (Hallmark) by their category
  mm_sets$subcategory[which(mm_sets$subcategory=="")]<-mm_sets$category[which(mm_sets$subcategory=="")]
  mm_sets
}

mm_sets<-get_selected_pathways(gs_categories, gs_subcategories)
table(mm_sets$subcategory[!duplicated(mm_sets$gs_name)])

# reformat to work with fgsea
pathways_sel <- split(x = mm_sets$gene_symbol, f = mm_sets$gs_name)
pathway_annot <- unique(mm_sets[, c("gs_name","category","subcategory")])
colnames(pathway_annot)[1]<-"pathway"
rm(mm_sets)

# background: protein-coding genes in the IBD regions +/-500Kb (see task 1). ibd_regions_exp_genes is already
# protein-coding only (step_43.1); the intersect makes this explicit
bg <- intersect(unique(ibd_regions_exp_genes),protein_coding_genes)
length(bg)
# [1] 10138

# run fora() on the selected pathways for a given foreground gene list, using ibd_regions_exp_genes as the background
run_fora_selected <- function(fg, bg, min_size=2) {
  res <- fora(genes=fg, universe=bg, pathways=pathways_sel, minSize=min_size)
  # fold enrichment = observed / expected overlap (fora restricts genes and pathways to the universe);
  # unlike padj it doesn't depend on the number of input genes, so it can be compared between gene lists
  n_fg <- length(intersect(fg,bg))
  res$fold_enrichment <- (res$overlap/n_fg)/(res$size/length(bg))
  merge(res, pathway_annot, by="pathway")
}

# 2.1 - all IBD nominated genes

path_ern_all_genes<-run_fora_selected(fg=list_genes$list_genes, bg=bg)
colnames(path_ern_all_genes)[2:ncol(path_ern_all_genes)]<-paste0(colnames(path_ern_all_genes)[2:ncol(path_ern_all_genes)],"_allgenes")

# 2.2 - only rank 1 genesL
list_genes<-as.data.frame(list_genes)
dim(list_genes)
# [1] 714  28   (2026-12-02 run; 2026-12-01: 715 28; chain B 673)

list_genes_rank1<-list_genes[which(list_genes$exonic==1 | list_genes$mr==1 | list_genes$coloc_rank1==1),]
dim(list_genes_rank1)
# [1] 385  28   (2026-12-02 run; 2026-12-01: 384 28; chain B 369)

path_ern<-run_fora_selected(fg=list_genes_rank1$list_genes, bg=bg)
colnames(path_ern)[2:ncol(path_ern)]<-paste0(colnames(path_ern)[2:ncol(path_ern)],"_rank1genes")

# bring in the padj_allgenes/overlapGenes_allgenes columns referenced below - gs_name
# (pathway) is unique across msigdbr collections, so merging on it alone is sufficient
path_ern<-merge(path_ern,path_ern_all_genes,by="pathway")

### 2.3 - inspect whether to retain all IBD nominated genes or only the core genes (rank1, mr and exonic)
# padj depends on the number of input genes (369 core vs 673 all in chain B; 385 vs 714 in the 2026-12-02 run, 384 vs 715 on 2026-12-01), so a larger list can look "better" just
# from power. Three checks:
#   (a) agreement of significant pathways and fold enrichment between core and all genes
#   (b) the non-core genes alone (all minus core): if they're enriched in the same pathways as the core genes
#       they carry real signal -> retain all genes; if their fold enrichment is ~1 they mostly dilute the core signal
#   (c) random subsets of all genes with the same size as the core list: if the core list gives more significant
#       pathways than size-matched random subsets, the core criteria select genes with stronger pathway signal

# (a) core vs all
table(core=path_ern$padj_rank1genes<0.05, all=path_ern$padj_allgenes<0.05)
#        all
# core    FALSE TRUE
#   FALSE  2881    6
#   TRUE     63   44
# (2026-12-02 run; 2026-12-01: 2874 / 7 / 69 / 44; chain B 2876 / 10 / 61 / 47)

cor.test(log2(path_ern$fold_enrichment_rank1genes+0.1),log2(path_ern$fold_enrichment_allgenes+0.1),method="spearman")
#         Spearman's rank correlation rho
# data:  log2(path_ern$fold_enrichment_rank1genes + 0.1) and log2(path_ern$fold_enrichment_allgenes + 0.1)
# S = 719389924, p-value < 2.2e-16
# alternative hypothesis: true rho is not equal to 0
# sample estimates:
#       rho 
# 0.8391725   (2026-12-02 run; 2026-12-01: S = 724107799, rho 0.8381178; chain B S = 718812347, rho 0.8393016)

# (b) non-core genes alone
list_genes_noncore<-list_genes[which(!list_genes$list_genes %in% list_genes_rank1$list_genes),]
dim(list_genes_noncore)
# [1] 329  28   (2026-12-02 run; 2026-12-01: 331 28; chain B 304)

path_ern_noncore<-run_fora_selected(fg=list_genes_noncore$list_genes, bg=bg)
colnames(path_ern_noncore)[2:ncol(path_ern_noncore)]<-paste0(colnames(path_ern_noncore)[2:ncol(path_ern_noncore)],"_noncoregenes")
path_ern<-merge(path_ern,path_ern_noncore[,c("pathway","padj_noncoregenes","fold_enrichment_noncoregenes","overlap_noncoregenes")],by="pathway")
rm(path_ern_noncore)

table(core=path_ern$padj_rank1genes<0.05, noncore=path_ern$padj_noncoregenes<0.05)
#        noncore
# core    FALSE
#   FALSE  2887
#   TRUE    107
# (2026-12-02 run; 2026-12-01: 2881 / 113; chain B 2886 / 108)

# in the pathways significant with the core genes, are the non-core genes also enriched (fold > 1)?
sig_core<-which(path_ern$padj_rank1genes<0.05)
summary(path_ern$fold_enrichment_noncoregenes[sig_core])
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#  0.0000  0.0000  0.8711  0.9199  1.5603  5.0089   (2026-12-02 run; 2026-12-01: 0 / 0 / 0.8706 / 0.9421 / 1.6161 / 4.9696; chain B 0 / 0 / 0.5881 / 0.9316 / 1.5280 / 6.2158)
mean(path_ern$fold_enrichment_noncoregenes[sig_core]>1)
# [1] 0.411215   (2026-12-02 run; 2026-12-01: 0.4159292; chain B 0.4166667)
wilcox.test(path_ern$fold_enrichment_noncoregenes[sig_core],mu=1,alternative="greater")
# V = 2094, p-value = 0.9937   (2026-12-02 run; 2026-12-01: V = 2518, p 0.9789; chain B V = 2176, p 0.9914)

cor.test(path_ern$fold_enrichment_rank1genes[sig_core],path_ern$fold_enrichment_noncoregenes[sig_core],method="spearman")
#         Spearman's rank correlation rho
# data:  path_ern$fold_enrichment_rank1genes[sig_core] and path_ern$fold_enrichment_noncoregenes[sig_core]
# S = 287101, p-value = 1.412e-05
# alternative hypothesis: true rho is not equal to 0
# sample estimates:
#        rho 
# -0.4062819   (2026-12-02 run; 2026-12-01: S = 337092, p 1.026e-05, rho -0.4018407; chain B S = 294864, p 1.409e-05, rho -0.4045535)

# (c) size-matched random subsets of all IBD nominated genes
set.seed(1)
n_core<-nrow(list_genes_rank1)
n_sig_random<-sapply(1:100, function(i) {
  res<-fora(genes=sample(list_genes$list_genes,n_core), universe=bg, pathways=pathways_sel, minSize=2)
  sum(res$padj<0.05)
})
n_sig_core<-sum(path_ern$padj_rank1genes<0.05)
n_sig_all<-sum(path_ern$padj_allgenes<0.05)

n_sig_core
# [1] 107   (2026-12-02 run; 2026-12-01: 113; chain B 108)
n_sig_all
# [1] 50   (2026-12-02 run; 2026-12-01: 51; chain B 57)

summary(n_sig_random)
  #  Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
  #  0.00    8.00   14.50   16.24   21.25   45.00   (2026-12-02 run; 2026-12-01: 1 / 10 / 16 / 17.19 / 23 / 45)
  #  0.00    6.00   15.00   15.61   24.00   47.00   (chain B run 2026-11-19, after the step 42 re-classification)

# empirical p-value: fraction of random subsets with at least as many significant pathways as the core genes
mean(n_sig_random>=n_sig_core)
# [1] 0

# (d) annotation bias: exonic/mr genes are mostly protein-coding and well studied, so they belong to more
# pathways, which could inflate the enrichment of the core genes. The background is already protein-coding
# only, so restricting to protein-coding genes changes nothing (fora drops non-coding nominated genes), and
# annotation depth is checked directly instead: number of pathways per gene, and an annotation-matched null.

# fraction of protein-coding genes in each list (the non-coding ones aren't in bg and are dropped by fora)
mean(list_genes_rank1$list_genes %in% protein_coding_genes)
# [1] 0.8597403   (2026-12-02 run; 2026-12-01: 0.859375; chain B 0.8699187)
mean(list_genes_noncore$list_genes %in% protein_coding_genes)
# [1] 0.768997   (2026-12-02 run; 2026-12-01: 0.7703927; chain B 0.7664474)

# number of selected pathways each gene belongs to (0 if in none)
n_pathways_per_gene<-table(unlist(lapply(pathways_sel,unique)))
n_pathways_gene<-function(genes) {
  n<-as.numeric(n_pathways_per_gene[genes])
  n[is.na(n)]<-0
  n
}
summary(n_pathways_gene(list_genes_rank1$list_genes))
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#    0.00    0.00    4.00   12.12   14.00  251.00   (2026-12-02 run; 2026-12-01: 0 / 0 / 4 / 12.14 / 14.25 / 251; chain B 0 / 0 / 3 / 12.25 / 14 / 251)
summary(n_pathways_gene(list_genes_noncore$list_genes))
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#   0.000   0.000   1.000   6.924   7.000 109.000   (2026-12-02 run; 2026-12-01: 0 / 0 / 1 / 6.988 / 7 / 109; chain B 0 / 0 / 2 / 7.204 / 7 / 109)
wilcox.test(n_pathways_gene(list_genes_rank1$list_genes),n_pathways_gene(list_genes_noncore$list_genes))
# W = 74312, p-value = 3.763e-05   (2026-12-02 run; 2026-12-01: W = 74302, p 5.699e-05; chain B W = 64758, p 0.0003718)

# annotation-matched null: random sets of background genes with the same distribution of the number of
# pathways per gene as the gene list. If the core (and all) genes give many more significant pathways than
# the matched random sets, their enrichment isn't explained by being better annotated
pathway_bins<-c(-1,0,2,5,10,20,50,Inf)
bg_bin<-cut(n_pathways_gene(bg),pathway_bins)

sample_matched<-function(genes) {
  genes<-intersect(genes,bg)
  n_bin<-table(cut(n_pathways_gene(genes),pathway_bins))
  unlist(lapply(names(n_bin)[n_bin>0], function(b) {
    pool<-bg[which(bg_bin==b)]
    sample(pool,n_bin[[b]],replace=n_bin[[b]]>length(pool))
  }))
}

set.seed(1)
n_sig_matched_core<-sapply(1:100, function(i) sum(run_fora_selected(fg=sample_matched(list_genes_rank1$list_genes), bg=bg)$padj<0.05))
n_sig_matched_all<-sapply(1:100, function(i) sum(run_fora_selected(fg=sample_matched(list_genes$list_genes), bg=bg)$padj<0.05))

n_sig_core
# [1] 107   (2026-12-02 run; 2026-12-01: 113; chain B 108)
summary(n_sig_matched_core)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#    0.00    0.00    2.00    5.88    8.00   81.00   (2026-12-02 run; 2026-12-01: 0 / 1 / 4 / 9.53 / 13 / 137; chain B 0 / 1 / 5 / 11.98 / 14 / 110)
mean(n_sig_matched_core>=n_sig_core)
# [1] 0   (2026-12-02 run; 2026-12-01: 0.01)

n_sig_all
# [1] 50   (2026-12-02 run; 2026-12-01: 51; chain B 57)
summary(n_sig_matched_all)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#    0.00    0.00    1.00    5.16    5.00  141.00   (2026-12-02 run; 2026-12-01: 0 / 0 / 1 / 4.5 / 6 / 101; chain B 0 / 0 / 1 / 4.05 / 3 / 87)
mean(n_sig_matched_all>=n_sig_all)
# [1] 0.01   (stage 3 run 2026-12-01; chain B 0.02)

# (e) (2026-11-04) coloc genes only: rank 1 (300) vs not rank 1 (304), exonic/MR genes removed, so the core > all
# difference can't come from the exonic/MR genes; main = rank-1 label permutation within annotation-depth bins.
# Exploratory (after the null within-signal tests; 2.4 stays the main result). Runs as a batch job together with (d)
# and the (b) Wilcoxon, recorded in one table: see the header of
# ~/git/IIBDGC_GWAS/scripts/other/test_pathway_enrichment_coloc_rank1_vs_not_rank1.R for the bsub command,
# checks and the decision rule. Writes plots/paper_tables/Source_data_pathway_enrichment_coloc_rank1_vs_not_rank1.tsv


### plots: (a) padj core vs all, (b) fold enrichment core vs non-core, (c) core vs size-matched random subsets

path_ern$colour<-sig_colour(path_ern$padj_rank1genes,path_ern$padj_allgenes)
lim_max<-max(-log10(path_ern$padj_rank1genes),-log10(path_ern$padj_allgenes))

p_a<-ggplot(path_ern, aes(x = -log10(padj_rank1genes), y=-log10(padj_allgenes), colour=colour)) +
  geom_point(size=0.8) +
  scale_colour_manual(values=sig_colours) +
  facet_wrap(~ subcategory_rank1genes) +
  theme_minimal() + xlim(0,lim_max) + ylim(0,lim_max) + geom_abline(color="grey") +
  labs(x="-log10 padj (core genes)", y="-log10 padj (all genes)") + guides(colour="none")

p_b<-ggplot(path_ern[sig_core,], aes(x = fold_enrichment_rank1genes, y=fold_enrichment_noncoregenes)) +
  geom_point(size=0.8) +
  geom_hline(yintercept=1, linetype="dashed", colour="grey") +
  geom_abline(color="grey") +
  theme_minimal() +
  labs(x="fold enrichment (core genes)", y="fold enrichment (non-core genes)", subtitle="pathways with padj<0.05 using core genes")

p_c<-ggplot(data.frame(n_sig=n_sig_random), aes(x=n_sig)) +
  geom_histogram(bins=30, fill="grey") +
  geom_vline(xintercept=n_sig_core, colour="blue") +
  geom_vline(xintercept=n_sig_all, colour="black", linetype="dashed") +
  theme_minimal() +
  labs(x="number of pathways padj<0.05", y="random subsets", subtitle="blue: core genes; dashed: all genes")

p<-ggarrange(p_a,ggarrange(p_b,p_c,ncol=2),nrow=2,heights=c(1.3,1))

ggsave(
  paste0("~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_figure_pathway_enrichemnt_target_list_genes.png"),
  p,
  width     = 90,
  height    = 100,
  dpi       = 600,
  units     = "mm",
  limitsize = TRUE,
  scale     = 2
)


### 2.4 - (2026-11-04) is the coloc rank-1 gene better connected to the pathways of the OTHER IBD loci than the other
# coloc genes at the same signal? Paired within signal, leave-one-locus-out (> 1 Mb), pathway co-membership
# normalised by the gene's number of pathway neighbours; same pathways as here (H + C2 CP, 5-500 genes). Unlike 2.3,
# it compares genes at the same signal and scores them with evidence from other loci only. Pre-specified, reported
# whatever the result. Run in shell (msigdbr is in the ubeR module):
#
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=8000
# path_gwas=/path/to/ibdgwas/IIBDGC/
# bsub -J"rank1_pathways" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -q normal \
# -e ${path_gwas}post_imputation/2022/log/test_coloc_rank1_pathway_connectivity_stderr \
# -o ${path_gwas}post_imputation/2022/log/test_coloc_rank1_pathway_connectivity_stdout \
# "Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/test_coloc_rank1_pathway_connectivity.R > \
# ${path_gwas}post_imputation/2022/log/test_coloc_rank1_pathway_connectivity.Rout"
#
# check:
# grep "Successfully" ${path_gwas}post_imputation/2022/log/test_coloc_rank1_pathway_connectivity_stdout
# grep -B4 -A12 "gene_tested" ${path_gwas}post_imputation/2022/log/test_coloc_rank1_pathway_connectivity.Rout
# writes ~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_coloc_rank1_pathway_connectivity_tests.tsv and _per_gene.tsv.gz


# (outputs below: 2026-12-02 run (route 2 fix); 2026-12-01 (score fix + rule A) and chain B 2026-11-19 in brackets; selected pathways only)
cor.test(path_ern$padj_rank1genes,path_ern$padj_allgenes)
# t = 92.559, df = 2992, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#  0.8513373 0.8698997
# sample estimates:
#       cor 
# 0.8609048   (2026-12-02 run; 2026-12-01: t = 92.883, cor 0.8616823, CI 0.8521641-0.8706305; chain B t = 94.007, cor 0.8643321, CI 0.8549820-0.8731205)

cor.test(path_ern$padj_rank1genes[which(path_ern$category_rank1genes=="H")],path_ern$padj_allgenes[which(path_ern$category_rank1genes=="H")])
# t = 17.076, df = 48, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#  0.8736220 0.9579137
# sample estimates:
#       cor 
# 0.9266384   (2026-12-02 run; 2026-12-01: t = 17.18, cor 0.9274274, CI 0.8749441-0.9583735; chain B t = 14.788, cor 0.9055451, CI 0.8385624-0.9455587)


dim(path_ern[which(path_ern$padj_rank1genes<path_ern$padj_allgenes & path_ern$padj_rank1genes<0.05),])
# [1] 102  21   (2026-12-02 run; 2026-12-01: 105 21; chain B 98)
path_ern<-path_ern[order(path_ern$padj_rank1genes,decreasing=F),]


############################################################################################################################################################
# 4. Outputs: enrichment is tested with the core genes (rank1, mr and exonic) - main analysis, with the full list
# of IBD nominated genes as sensitivity analysis; all nominated genes are then annotated to the significant pathways

path_out<-"~/git/IIBDGC_GWAS/plots/pathways/"

collapse_genes<-function(x) sapply(x, function(g) paste(unlist(g),collapse="|"))

novel_genes<-list_genes$list_genes[which(list_genes$otar_evidence_genetic_association==0)]

# phenotype-specific gene lists from step_53 (genes_coloc_mr_exo_<ph>): CD genes are from IBD + CD signals and
# UC genes from IBD + UC signals. They are restricted to the final list of IBD nominated genes, and the core genes
# are the ones also in list_genes_rank1. The background is the same (IBD regions +/-500Kb) for all phenotypes.
path_pheno_genes<-paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/coloc_results/test/genes_coloc_mr_exo_")

pheno_genes_all<-list(ibd=unique(list_genes$list_genes))
for (ph in c("cd","uc")) {
  tmp<-unique(fread(paste0(path_pheno_genes,ph),header=F)$V1)
  pheno_genes_all[[ph]]<-intersect(tmp,list_genes$list_genes)
  print(c(ph,length(tmp),length(pheno_genes_all[[ph]])))
  rm(tmp)
}

# [1] "cd"  "603" "603"   (2026-12-02 run; 2026-12-01: "cd" "606" "606")
# [1] "uc"  "576" "576"   (2026-12-02 run; 2026-12-01: "uc" "577" "577")
# (stage 3 run 2026-12-01; chain B run 2026-11-19: cd 571, uc 546)

# genes specific to CD (not in the UC list) and to UC (not in the CD list), to test whether pathways significant
# in only one of CD or UC are driven by phenotype-specific genes (see 4.1 below)
pheno_genes_all$cd_only<-setdiff(pheno_genes_all$cd,pheno_genes_all$uc)
pheno_genes_all$uc_only<-setdiff(pheno_genes_all$uc,pheno_genes_all$cd)

pheno_genes_core<-lapply(pheno_genes_all, function(g) intersect(g,list_genes_rank1$list_genes))

sapply(pheno_genes_all,length)
    # ibd      cd      uc cd_only uc_only 
    # 714     603     576     138     111   (2026-12-02 run; 2026-12-01: 715 / 606 / 577 / 138 / 109; chain B 673 / 571 / 546 / 127 / 102)

sapply(pheno_genes_core,length)
    # ibd      cd      uc cd_only uc_only 
    # 385     325     307      78      60   (2026-12-02 run; 2026-12-01: 384 / 326 / 306 / 78 / 58; chain B 369 / 312 / 295 / 74 / 57)

# genes shared between CD and UC, and specific to each
length(intersect(pheno_genes_all$cd,pheno_genes_all$uc))
# [1] 465   (2026-12-02 run; 2026-12-01: 468; chain B 444)

length(setdiff(pheno_genes_all$cd,pheno_genes_all$uc))
# [1] 138   (stage 3 run 2026-12-01; chain B 127)

length(setdiff(pheno_genes_all$uc,pheno_genes_all$cd))
# [1] 111   (2026-12-02 run; 2026-12-01: 109; chain B 102)

# fora with the core genes (main analysis) and all nominated genes (sensitivity analysis) for one phenotype
run_core_and_all<-function(fg_core,fg_all) {
  core<-run_fora_selected(fg=fg_core, bg=bg)
  all<-run_fora_selected(fg=fg_all, bg=bg)
  res<-merge(core,all[,c("pathway","overlap","fold_enrichment","pval","padj","overlapGenes")],by="pathway",suffixes=c("_core","_all"))
  res[order(res$padj_core),]
}


# 4.1 - enrichment results: one row per pathway and phenotype

enrichment<-rbindlist(lapply(names(pheno_genes_all), function(ph) {
  res<-run_core_and_all(pheno_genes_core[[ph]],pheno_genes_all[[ph]])
  data.frame(
    phenotype=toupper(ph),
    pathway=res$pathway,
    category=res$category,
    subcategory=res$subcategory,
    size=res$size,
    # main analysis: core genes
    n_genes_core=length(pheno_genes_core[[ph]]),
    overlap_core=res$overlap_core,
    fold_enrichment_core=res$fold_enrichment_core,
    pval_core=res$pval_core,
    padj_core=res$padj_core,
    overlap_genes_core=collapse_genes(res$overlapGenes_core),
    overlap_genes_core_novel=sapply(res$overlapGenes_core, function(g) paste(intersect(unlist(g),novel_genes),collapse="|")),
    # sensitivity analysis: all IBD nominated genes
    n_genes_all=length(pheno_genes_all[[ph]]),
    overlap_all=res$overlap_all,
    fold_enrichment_all=res$fold_enrichment_all,
    pval_all=res$pval_all,
    padj_all=res$padj_all,
    overlap_genes_all=collapse_genes(res$overlapGenes_all),
    overlap_genes_all_novel=sapply(res$overlapGenes_all, function(g) paste(intersect(unlist(g),novel_genes),collapse="|"))
  )
}))

# number of significant pathways per phenotype (core genes, and all genes as sensitivity)
table(enrichment$phenotype,enrichment$padj_core<0.05)
  #         FALSE TRUE
  # CD       2915   79
  # CD_ONLY  2994    0
  # IBD      2887  107
  # UC       2895   99
  # UC_ONLY  2994    0
  # (2026-12-02 run; 2026-12-01: IBD 2881 / 113, CD and UC the same; chain B run 2026-11-19: CD 74, IBD 108, UC 95)

table(enrichment$phenotype,enrichment$padj_all<0.05)
  #         FALSE TRUE
  # CD       2956   38
  # CD_ONLY  2994    0
  # IBD      2944   50
  # UC       2941   53
  # UC_ONLY  2994    0
  # (2026-12-02 run; 2026-12-01: CD 41, IBD 51, UC 54; chain B: CD 52, IBD 57, UC 62)

# pathways significant with the core genes shared between or specific to CD and UC
sig_cd<-enrichment$pathway[which(enrichment$phenotype=="CD" & enrichment$padj_core<0.05)]
sig_uc<-enrichment$pathway[which(enrichment$phenotype=="UC" & enrichment$padj_core<0.05)]
length(intersect(sig_cd,sig_uc))
# [1] 64   (stage 3 run 2026-12-01; chain B 60)
setdiff(sig_cd,sig_uc)
#  [1] "REACTOME_SIGNALING_BY_RECEPTOR_TYROSINE_KINASES" 
#  [2] "REACTOME_TNFS_BIND_THEIR_PHYSIOLOGICAL_RECEPTORS"
#  [3] "KEGG_MAPK_SIGNALING_PATHWAY"                     
#  [4] "KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY"        
#  [5] "PID_IL2_1PATHWAY"                                
#  [6] "PID_MYC_REPRESS_PATHWAY"                         
#  [7] "KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION"       
#  [8] "BIOCARTA_LDL_PATHWAY"                            
#  [9] "WP_MAPK_SIGNALING_PATHWAY"                       
# [10] "REACTOME_RAF_INDEPENDENT_MAPK1_3_ACTIVATION"     
# [11] "WP_KIT_RECEPTOR_SIGNALING_PATHWAY"               
# [12] "WP_HEPATITIS_B_INFECTION"                        
# [13] "WP_LEUKOCYTEINTRINSIC_HIPPO_PATHWAY_FUNCTIONS"   
# [14] "PID_PDGFRB_PATHWAY"                              

setdiff(sig_uc,sig_cd)
#  [1] "REACTOME_LEISHMANIA_INFECTION"                                                        
#  [2] "WP_VEGFAVEGFR2_SIGNALING_PATHWAY"                                                     
#  [3] "WP_IL4_SIGNALING_PATHWAY"                                                             
#  [4] "HALLMARK_KRAS_SIGNALING_UP"                                                           
#  [5] "WP_MALIGNANT_PLEURAL_MESOTHELIOMA"                                                    
#  [6] "WP_PROSTAGLANDIN_SIGNALING"                                                           
#  [7] "WP_INTERACTIONS_BETWEEN_IMMUNE_CELLS_AND_MICRORNAS_IN_TUMOR_MICROENVIRONMENT"         
#  [8] "WP_NCRNAS_INVOLVED_IN_STAT3_SIGNALING_IN_HEPATOCELLULAR_CARCINOMA"                    
#  [9] "WP_HEPATITIS_C_AND_HEPATOCELLULAR_CARCINOMA"                                          
# [10] "REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS"                                          
# [11] "BIOCARTA_KERATINOCYTE_PATHWAY"                                                        
# [12] "PID_CMYB_PATHWAY"                                                                     
# [13] "BIOCARTA_TID_PATHWAY"                                                                 
# [14] "WP_STING_PATHWAY_IN_KAWASAKILIKE_DISEASE_AND_COVID19"                                 
# [15] "BIOCARTA_CXCR4_PATHWAY"                                                               
# [16] "HALLMARK_ANDROGEN_RESPONSE"                                                           
# [17] "REACTOME_BH3_ONLY_PROTEINS_ASSOCIATE_WITH_AND_INACTIVATE_ANTI_APOPTOTIC_BCL_2_MEMBERS"
# [18] "WP_GASTRIN_SIGNALING_PATHWAY"                                                         
# [19] "WP_NONALCOHOLIC_FATTY_LIVER_DISEASE"                                                  
# [20] "KEGG_ADIPOCYTOKINE_SIGNALING_PATHWAY"                                                 
# [21] "WP_AGERAGE_PATHWAY"                                                                   
# [22] "WP_ANTIVIRAL_AND_ANTIINFLAMMATORY_EFFECTS_OF_NRF2_ON_SARSCOV2_PATHWAY"                
# [23] "WP_IL17_SIGNALING_PATHWAY"                                                            
# [24] "WP_NETWORK_MAP_OF_SARSCOV2_SIGNALING_PATHWAY"                                         
# [25] "WP_ENDODERM_DIFFERENTIATION"                                                          
# [26] "PID_INTEGRIN2_PATHWAY"                                                                
# [27] "WP_INFLAMMATORY_RESPONSE_PATHWAY"                                                     
# [28] "WP_MIRNA_REGULATION_OF_PROSTATE_CANCER_SIGNALING_PATHWAYS"                            
# [29] "WP_TCELL_RECEPTOR_TCR_SIGNALING_PATHWAY"                                              
# [30] "BIOCARTA_BIOPEPTIDES_PATHWAY"                                                         
# [31] "PID_INTEGRIN1_PATHWAY"                                                                
# [32] "PID_INTEGRIN_A4B1_PATHWAY"                                                            
# [33] "REACTOME_NON_INTEGRIN_MEMBRANE_ECM_INTERACTIONS"                                      
# [34] "REACTOME_SIGNALING_BY_PDGF"                                                           
# [35] "PID_CXCR4_PATHWAY"                                                                    
# (chain B run 2026-11-19, after the step 42 re-classification): CD-only 14 (was 19), UC-only 35 (was 32)
# 2026-12-02 run (same sets as 2026-12-01, score fix + rule A): CD-only 15, UC-only 35 (the lists above are chain B). CD-only now:
#   REACTOME_SIGNALING_BY_RECEPTOR_TYROSINE_KINASES, REACTOME_TNFS_BIND_THEIR_PHYSIOLOGICAL_RECEPTORS,
#   HALLMARK_UV_RESPONSE_DN, KEGG_MAPK_SIGNALING_PATHWAY, KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY, PID_IL2_1PATHWAY,
#   PID_MYC_REPRESS_PATHWAY, WP_ERBB_SIGNALING_PATHWAY, KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION, BIOCARTA_LDL_PATHWAY,
#   REACTOME_RAF_INDEPENDENT_MAPK1_3_ACTIVATION, WP_ADIPOGENESIS, WP_MAPK_SIGNALING_PATHWAY,
#   WP_KIT_RECEPTOR_SIGNALING_PATHWAY, WP_CCL18_SIGNALING_PATHWAY
#   (out vs chain B: WP_HEPATITIS_B_INFECTION, WP_LEUKOCYTEINTRINSIC_HIPPO_PATHWAY_FUNCTIONS, PID_PDGFRB_PATHWAY)
# UC-only now: as chain B, except out WP_PROSTAGLANDIN_SIGNALING, HALLMARK_ANDROGEN_RESPONSE,
#   REACTOME_BH3_ONLY_PROTEINS_ASSOCIATE_WITH_AND_INACTIVATE_ANTI_APOPTOTIC_BCL_2_MEMBERS, WP_GASTRIN_SIGNALING_PATHWAY,
#   PID_CXCR4_PATHWAY; in BIOCARTA_EICOSANOID_PATHWAY, REACTOME_CLASS_A_1_RHODOPSIN_LIKE_RECEPTORS,
#   REACTOME_SIGNALING_BY_GPCR, REACTOME_INTERFERON_GAMMA_SIGNALING, WP_MYOMETRIAL_RELAXATION_AND_CONTRACTION_PATHWAYS (last one missing from the 2026-12-01 note)

# CD vs UC: significant in one phenotype but not the other isn't evidence of a difference - the pathway can be
# just above the threshold in the other phenotype. For each pathway significant (core genes) in only one of CD or
# UC, compare its padj/fold enrichment in the other phenotype, and its enrichment using the genes specific to that
# phenotype (CD_ONLY / UC_ONLY). Classification:
#   - specific:        also significant (padj<0.05) with the phenotype-specific genes
#   - shared_trend:    not significant with the phenotype-specific genes, but padj<0.25 in the other phenotype,
#                      so likely shared and only differing by power
#   - unclear:         neither - the phenotype-specific gene lists are small, so this is not evidence of sharing
get_pheno<-function(ph,cols) {
  tmp<-enrichment[which(enrichment$phenotype==ph),c("pathway",cols),with=F]
  setnames(tmp,cols,paste0(cols,"_",tolower(ph)))
  tmp
}
cols_cmp<-c("padj_core","fold_enrichment_core","overlap_genes_core")

cd_uc<-data.table(pathway=c(setdiff(sig_cd,sig_uc),setdiff(sig_uc,sig_cd)),
                  significant_in=c(rep("CD",length(setdiff(sig_cd,sig_uc))),rep("UC",length(setdiff(sig_uc,sig_cd)))))
for (ph in c("CD","UC","CD_ONLY","UC_ONLY")) cd_uc<-merge(cd_uc,get_pheno(ph,cols_cmp),by="pathway",all.x=T)
cd_uc<-merge(cd_uc,unique(enrichment[,c("pathway","subcategory","size")]),by="pathway",all.x=T)

cd_uc$padj_other<-ifelse(cd_uc$significant_in=="CD",cd_uc$padj_core_uc,cd_uc$padj_core_cd)
cd_uc$padj_specific_genes<-ifelse(cd_uc$significant_in=="CD",cd_uc$padj_core_cd_only,cd_uc$padj_core_uc_only)

# Direct CD vs UC contrast: genes shared by CD and UC count equally in both, so a difference in a pathway can only
# come from the CD-only and UC-only genes. Fisher's exact test per pathway on the 2x2 table
# (in pathway or not) x (CD-only or UC-only gene), restricted to the background; odds ratio > 1 means a larger
# share of CD-only than UC-only genes in the pathway. More powerful than testing each specific list against the
# background, but still limited by the size of the CD-only/UC-only lists. FDR across the candidate pathways.
fisher_cd_vs_uc<-function(pathways,cd_only,uc_only) {
  cd_only<-intersect(cd_only,bg)
  uc_only<-intersect(uc_only,bg)
  if (length(pathways)==0) {
    return(data.table(pathway=character(0),n_cd_only_in_pathway=integer(0),n_uc_only_in_pathway=integer(0),
                      cd_only_genes_in_pathway=character(0),uc_only_genes_in_pathway=character(0),
                      fisher_or=numeric(0),fisher_p=numeric(0)))
  }
  rbindlist(lapply(pathways, function(p) {
    members<-intersect(pathways_sel[[p]],bg)
    n_cd<-sum(cd_only %in% members)
    n_uc<-sum(uc_only %in% members)
    ft<-fisher.test(matrix(c(n_cd,length(cd_only)-n_cd,n_uc,length(uc_only)-n_uc),nrow=2))
    data.table(pathway=p,n_cd_only_in_pathway=n_cd,n_uc_only_in_pathway=n_uc,
               cd_only_genes_in_pathway=paste(intersect(cd_only,members),collapse="|"),
               uc_only_genes_in_pathway=paste(intersect(uc_only,members),collapse="|"),
               fisher_or=unname(ft$estimate),fisher_p=ft$p.value)
  }))
}

# core genes (main analysis)
fisher_core<-fisher_cd_vs_uc(cd_uc$pathway,pheno_genes_core$cd_only,pheno_genes_core$uc_only)
fisher_core$fisher_fdr<-p.adjust(fisher_core$fisher_p,method="BH")
setnames(fisher_core,setdiff(colnames(fisher_core),"pathway"),paste0(setdiff(colnames(fisher_core),"pathway"),"_core"))

# all IBD nominated genes (sensitivity analysis - larger CD-only/UC-only lists, more power)
fisher_all<-fisher_cd_vs_uc(cd_uc$pathway,pheno_genes_all$cd_only,pheno_genes_all$uc_only)
fisher_all$fisher_fdr<-p.adjust(fisher_all$fisher_p,method="BH")
setnames(fisher_all,setdiff(colnames(fisher_all),"pathway"),paste0(setdiff(colnames(fisher_all),"pathway"),"_all"))

cd_uc<-merge(cd_uc,fisher_core,by="pathway",all.x=T)
cd_uc<-merge(cd_uc,fisher_all,by="pathway",all.x=T)

# difference in the same direction as the phenotype where the pathway is significant
cd_uc$fisher_direction_matches<-(cd_uc$significant_in=="CD" & cd_uc$fisher_or_core>1) | (cd_uc$significant_in=="UC" & cd_uc$fisher_or_core<1)

# Classification (in this order):
#   - specific:      significant (padj<0.05) with the phenotype-specific genes against the background
#   - different:     CD-only vs UC-only Fisher FDR<0.05 (core genes), in the direction of significant_in
#   - shared_trend:  padj<0.25 in the other phenotype - likely shared, differing only by power
#   - unclear:       none of the above
cd_uc$classification<-ifelse(cd_uc$padj_specific_genes<0.05,"specific",
                       ifelse(cd_uc$fisher_fdr_core<0.05 & cd_uc$fisher_direction_matches,"different",
                       ifelse(cd_uc$padj_other<0.25,"shared_trend","unclear")))
cd_uc<-cd_uc[order(cd_uc$significant_in,factor(cd_uc$classification,levels=c("specific","different","shared_trend","unclear")),cd_uc$fisher_p_core),]

# Fisher results, including nominal p<0.05 and the all-genes sensitivity analysis
table(cd_uc$significant_in,fisher_fdr_core=cd_uc$fisher_fdr_core<0.05)
#     fisher_fdr_core
#      FALSE
#   CD    15
#   UC    35
table(cd_uc$significant_in,fisher_p_core=cd_uc$fisher_p_core<0.05)
#     fisher_p_core
#      FALSE TRUE
#   CD    15    0
#   UC    34    1
table(cd_uc$significant_in,fisher_fdr_all=cd_uc$fisher_fdr_all<0.05)
#     fisher_fdr_all
#      FALSE
#   CD    15
#   UC    35
# (the three tables: 2026-12-02 run, same as 2026-12-01; chain B had CD 14; the nominal P < 0.05 pathway is still
# REACTOME_LEISHMANIA_INFECTION, UC, 0 CD-only vs 4 UC-only genes, P 0.039, FDR core 0.87, FDR all 0.94; 2026-12-01: P 0.035, FDR 0.85 / 0.92)
cd_uc[which(cd_uc$fisher_p_core<0.05 | cd_uc$fisher_fdr_all<0.05),c("significant_in","pathway","n_cd_only_in_pathway_core","n_uc_only_in_pathway_core","fisher_or_core","fisher_p_core","fisher_fdr_core","fisher_fdr_all")]

table(cd_uc$significant_in,cd_uc$classification)
  #    shared_trend unclear
  # CD           14       1
  # UC           34       1
  # (stage 3 run 2026-12-01; chain B: CD 13 / 1, UC 32 / 3; the text below is chain B)
  # (chain B run 2026-11-19, after the step 42 re-classification); the only nominal Fisher P < 0.05 (above) is REACTOME_LEISHMANIA_INFECTION (UC, 0 CD-only vs
  # 4 UC-only genes, P = 0.037, FDR 0.75); no pathway is specific / different

cd_uc[which(cd_uc$classification %in% c("specific","different")),c("significant_in","pathway","padj_core_cd","padj_core_uc","padj_specific_genes","fisher_or_core","fisher_fdr_core")]

fwrite(cd_uc,paste0(path_out,"gsea_cd_vs_uc_specific_pathways.txt.gz"),col.names=T,row.names=F,sep="\t")


# CD vs UC across all pathways significant (core genes, padj<0.05) in CD or UC - not only those significant in one.
# The Fisher contrast (CD-only vs UC-only genes in the pathway) doesn't depend on where each phenotype falls
# relative to the padj threshold, so this tests for a difference in every pathway enriched in either phenotype,
# including the ones significant in both (which can still be more enriched in one). FDR across all these pathways.
cd_uc_all<-data.table(pathway=union(sig_cd,sig_uc))
cd_uc_all$significant_in<-ifelse(cd_uc_all$pathway %in% sig_cd & cd_uc_all$pathway %in% sig_uc,"both",
                          ifelse(cd_uc_all$pathway %in% sig_cd,"CD","UC"))
for (ph in c("CD","UC")) cd_uc_all<-merge(cd_uc_all,get_pheno(ph,cols_cmp),by="pathway",all.x=T)
cd_uc_all<-merge(cd_uc_all,unique(enrichment[,c("pathway","subcategory","size")]),by="pathway",all.x=T)

fisher_core<-fisher_cd_vs_uc(cd_uc_all$pathway,pheno_genes_core$cd_only,pheno_genes_core$uc_only)
fisher_core$fisher_fdr<-p.adjust(fisher_core$fisher_p,method="BH")
setnames(fisher_core,setdiff(colnames(fisher_core),"pathway"),paste0(setdiff(colnames(fisher_core),"pathway"),"_core"))

fisher_all<-fisher_cd_vs_uc(cd_uc_all$pathway,pheno_genes_all$cd_only,pheno_genes_all$uc_only)
fisher_all$fisher_fdr<-p.adjust(fisher_all$fisher_p,method="BH")
setnames(fisher_all,setdiff(colnames(fisher_all),"pathway"),paste0(setdiff(colnames(fisher_all),"pathway"),"_all"))

cd_uc_all<-merge(cd_uc_all,fisher_core,by="pathway",all.x=T)
cd_uc_all<-merge(cd_uc_all,fisher_all,by="pathway",all.x=T)
rm(fisher_core,fisher_all)

# phenotype with the larger share of its specific genes in the pathway (odds ratio > 1: CD)
cd_uc_all$fisher_more_in<-ifelse(cd_uc_all$n_cd_only_in_pathway_core+cd_uc_all$n_uc_only_in_pathway_core==0,"none",
                          ifelse(cd_uc_all$fisher_or_core>1,"CD",ifelse(cd_uc_all$fisher_or_core<1,"UC","equal")))
cd_uc_all<-cd_uc_all[order(cd_uc_all$fisher_p_core),]

nrow(cd_uc_all)
# [1] 114   (stage 3 run 2026-12-01; chain B 109)
table(cd_uc_all$significant_in)
# both   CD   UC 
#   64   15   35   (stage 3 run 2026-12-01; chain B 60 / 14 / 35)
# (chain B run 2026-11-19, after the step 42 re-classification); no pathway with Fisher FDR < 0.05 (core or all genes);
# same in the 2026-12-02 run (LEISHMANIA nominal P 0.039, FDR 1; 2026-12-01: P 0.035)
table(cd_uc_all$significant_in,fisher_fdr_core=cd_uc_all$fisher_fdr_core<0.05)
table(cd_uc_all$significant_in,fisher_fdr_all=cd_uc_all$fisher_fdr_all<0.05)
table(cd_uc_all$significant_in,fisher_p_core=cd_uc_all$fisher_p_core<0.05)
cd_uc_all[which(cd_uc_all$fisher_p_core<0.05 | cd_uc_all$fisher_fdr_all<0.05),c("significant_in","pathway","n_cd_only_in_pathway_core","n_uc_only_in_pathway_core","fisher_more_in","fisher_p_core","fisher_fdr_core","fisher_fdr_all")]

fwrite(cd_uc_all,paste0(path_out,"gsea_cd_vs_uc_all_significant_pathways.txt.gz"),col.names=T,row.names=F,sep="\t")

# pathways significant with the phenotype-specific genes, whether or not they were significant in CD or UC
enrichment$pathway[which(enrichment$phenotype=="CD_ONLY" & enrichment$padj_core<0.05)]
# character(0)
enrichment$pathway[which(enrichment$phenotype=="UC_ONLY" & enrichment$padj_core<0.05)]
# character(0)

fwrite(enrichment,paste0(path_out,"gsea_enrichment_core_genes.txt.gz"),col.names=T,row.names=F,sep="\t")


# 4.1b - pathways to highlight in the text (IBD, core genes)

n_genes<-function(x) ifelse(is.na(x) | x=="",0L,lengths(strsplit(x,"\\|")))

# (i) lipid-related pathways (IBD, core genes; CURRENT = 2026-12-02 run, after the route 2 fix; rewritten 2026-12-04):
#   5 of 188 are significant (padj_core < 0.05):
#     WP_PROSTAGLANDIN_SIGNALING                      padj 0.0029  CCL2|CCR2|CD28|NFKB1|PTGER2|PTGER4
#     WP_NONGENOMIC_ACTIONS_OF_125_DIHYDROXYVITAMIN_D3 padj 0.023  CCL2|ETS1|NFKB1|NOD2|PLCG2|PRKCB|TYK2
#     PID_IL2_PI3K_PATHWAY                            padj 0.037   IL2RA|IL2RB|MYC|NFKB1|SGMS1
#     WP_FOCAL_ADHESION_PI3KAKTMTORSIGNALING_PATHWAY  padj 0.040   14 genes (integrins, JAK2, PDGFA/B, IL2RA/B, ...)
#     BIOCARTA_EICOSANOID_PATHWAY                     padj 0.046   EPHX1|PTGER2|PTGER4|PTGS2
#   The first four are driven mainly by immune / signalling genes; the eicosanoid pathway is borderline and driven by
#   lipid-mediator genes (prostaglandin synthesis and EP2 / EP4 receptors), so do NOT write "eicosanoid not significant"
#   or "all lipid hits are immune-driven". Just above the cut-off: PI3K-AKT (15 genes) padj 0.0501, vitamin D receptor
#   0.069, prostaglandin / leukotriene metabolism in senescence 0.076. Sphingolipid / ceramide metabolism pathways (the
#   ones holding SGMS1, PLPP3, NEU4) are NOT significant (padj 0.14-0.75), so the paper's SGMS1 / PLPP3 / LIPG lipid
#   story is gene-level (epithelial eQTLs), not pathway-level. None of these pathways is named in the manuscript
#   (checked 2026-12-04). Earlier draft of this note (chain B, 2026-11-19: "only 3 of 188 ... eicosanoid not
#   significant") is superseded; pre-edit copy scripts/deprecated/deprecated_step_65_run_pathway_enrichement_gsea_
#   before_lipid_comment_2026_12_04.R.
lipid_pattern<-"LIPID|FATTY|CHOLESTEROL|SPHINGO|PHOSPHOLIPID|PHOSPHATIDYL|PROSTAGLANDIN|EICOSANOID|ARACHIDON|LEUKOTRIENE|PPAR|STEROL|LIPOPROTEIN|ADIPO|INOSITOL|PI3K|PIP|GLYCEROPHOSPHO|CERAMIDE|BILE|VITAMIN_D|OMEGA|PEROXISOM|STEROID|LIPOLYSIS|PLA2|PHOSPHOINOSITIDE"
lipid<-enrichment[which(enrichment$phenotype=="IBD" & grepl(lipid_pattern,enrichment$pathway)),]
lipid<-lipid[order(lipid$padj_core),]
nrow(lipid)
# [1] 188
table(padj_0.05=lipid$padj_core<0.05)
#  FALSE  TRUE
#    185     3
# 2026-12-02 run: FALSE 183, TRUE 5 (2026-12-01: 182 / 6) - prostaglandin signalling (now CCL2|CCR2|CD28|NFKB1|PTGER2|PTGER4,
# padj 0.0029), non-genomic actions of vitamin D3 (0.023), IL2-PI3K (0.037), focal adhesion PI3K-AKT-mTOR (14 genes,
# 0.040), BIOCARTA_EICOSANOID_PATHWAY (EPHX1|PTGER2|PTGER4|PTGS2, 0.046); PI3K-AKT (15 genes) now padj 0.0501 (2026-12-01: 0.049, TRUE).
# (The "(i)" note above was rewritten 2026-12-04 with these values.)
head(lipid[,c("pathway","size","overlap_core","fold_enrichment_core","padj_core","overlap_genes_core")],15)

# (ii) non-cytokine pathways (padj<0.05, at least 5 core genes), with their genes and novel genes (no genetic
# association evidence for IBD in OTAR - otar_evidence_genetic_association==0)
#   - av integrin-vitronectin-uPAR adhesion: PID_INTEGRIN5_PATHWAY (6 genes, FE 21.1, padj 2.8e-05:
#     ITGA4|ITGAV|ITGB8|PLAUR|VCAM1|VTN; novel PLAUR|VTN), also integrin cell surface interactions and ECM
#     organisation (novel VTN, MMP10, PDGFA)
#   - vascular/endothelial signalling: VEGFA-VEGFR2 (20 genes, padj 0.011), angiopoietin receptor (padj 0.012),
#     endothelin (padj 0.016 in chain B; NOT significant since 2026-12-01: padj 0.056 now); novel CRK|PTK2B|MMP10|IGFBP3|PLAUR
#   - NO-cGMP signalling: KEGG_GAP_JUNCTION (padj 0.018), driven by GUCY1A1|GUCY1B1 (novel) and ADCY3|ADCY7
#   - NK/innate lymphoid receptors: REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL
#     (12 genes, padj 3.0e-03); novel CD200R1|CLEC2D|CRTAM|NCR1|TYROBP
#   (values from the chain B run 2026-11-19)
#   2026-12-02 run: PID_INTEGRIN5 6 genes, FE 20.4, padj 2.7e-05 (same genes / novel PLAUR|VTN; 2026-12-01: FE 20.5, padj 2.6e-05);
#   immunoregulatory lymphoid / non-lymphoid 12 genes, padj 3.5e-03 (2026-12-01: 3.4e-03; same novel genes); VEGFA-VEGFR2 20 genes, padj
#   0.013 (2026-12-01: 0.012; novel CRK|IGFBP3|MEF2C|MMP10|PLAUR|PTGS2|PTK2B|TNFRSF25); angiopoietin receptor padj 0.013 (2026-12-01: 0.012); gap junction
#   padj 0.020 (novel GUCY1A1|GUCY1B1|PDGFA); endothelin padj 0.056 (2026-12-01: 0.055; not < 0.05); also KEGG CAMs (9 genes, padj
#   0.011), NOD-like receptor (7, 0.012), ECM organisation (14, 0.024), integrin cell surface (7, 0.026), apoptosis
#   (7, 0.048; 2026-12-01: 0.047)
highlight<-c("PID_INTEGRIN5_PATHWAY","REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS","REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
  "KEGG_CELL_ADHESION_MOLECULES_CAMS","WP_VEGFAVEGFR2_SIGNALING_PATHWAY","PID_ANGIOPOIETIN_RECEPTOR_PATHWAY","PID_ENDOTHELIN_PATHWAY",
  "KEGG_GAP_JUNCTION","REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL",
  "KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY","WP_APOPTOSIS")
enrichment[which(enrichment$phenotype=="IBD" & enrichment$pathway %in% highlight),
           c("pathway","overlap_core","fold_enrichment_core","padj_core","overlap_genes_core","overlap_genes_core_novel")]

# (iii) support from novel genes: for every pathway significant (padj<0.05, core genes) in IBD, CD or UC, the
# number and proportion of the overlapping core genes without genetic association evidence for IBD in OTAR
novel_support<-enrichment[which(enrichment$phenotype %in% c("IBD","CD","UC") & enrichment$padj_core<0.05),
  c("phenotype","pathway","category","subcategory","size","overlap_core","fold_enrichment_core","padj_core","overlap_genes_core","overlap_genes_core_novel")]
novel_support$n_novel_core<-n_genes(novel_support$overlap_genes_core_novel)
novel_support$prop_novel_core<-novel_support$n_novel_core/novel_support$overlap_core
novel_support<-novel_support[order(novel_support$phenotype,-novel_support$n_novel_core,novel_support$padj_core),]

table(novel_support$phenotype,n_novel_core=pmin(novel_support$n_novel_core,3))
#      n_novel_core
#        0  1  2  3
#   CD  25 16 16 22
#   IBD 20 26 15 46
#   UC  25 23 21 30
# (3 = 3 or more) - 87 of the 107 IBD pathways include at least one novel gene (2026-12-02 run; 2026-12-01: IBD 24 26 15 48, 89 of 113)
# chain B run 2026-11-19: CD 25 13 13 23, IBD 22 25 16 45, UC 23 21 24 27 - 86 of the 108 IBD pathways

# IBD pathways with at least 5 core genes and at least 2 novel genes
nrow(novel_support[which(novel_support$phenotype=="IBD" & novel_support$overlap_core>=5 & novel_support$n_novel_core>=2),])
# [1] 57   (2026-12-02 run; 2026-12-01: 58; chain B 55)

# novel genes recurring across the IBD pathways
head(sort(table(unlist(strsplit(novel_support$overlap_genes_core_novel[which(novel_support$phenotype=="IBD" & novel_support$n_novel_core>0)],"\\|"))),decreasing=TRUE),20)
# 2026-12-02 run (2026-12-01: MYC 32, IL2RB 18, PDGFA 15, FLT3LG 10, VTN 8, CCND3 6; the others the same):
#      MYC      CRK    IL2RB TNFRSF1B    PTGS2    PDGFA    PTK2B     CCR4    CXCL5   FLT3LG    CCL13    MEF2C
#       31       18       17       16       14       13       11        9        9        9        8        8
#   PTGER2     LEF1    PLAUR      TEC      VTN    CCND3    GSDMD     LDLR
#        7        6        6        6        6        5        5        5
# chain B run 2026-11-19:
#      MYC      CRK    IL2RB    PTGS2 TNFRSF1B    PDGFA    PTK2B    MEF2C   FLT3LG     LEF1    CCND3     BBC3
#       33       19       17       15       15       13       13        9        8        8        7        6
#    CXCL5     LDLR      TEC    CCL13    GSDMD     NRP1    PLAUR TNFRSF25
#        6        6        6        5        5        5        5        5

# (iv) support from genes with no OTAR evidence at all for IBD (otar_evidence==0: no association from any OTAR
# data source - genetics, literature, expression, animal models...; see step_53), a stricter definition than (iii)
stopifnot("otar_evidence" %in% colnames(list_genes))
no_otar_genes<-list_genes$list_genes[which(list_genes$otar_evidence==0)]
length(no_otar_genes)
# expected 209 (step_53)
# [1] 226   (stage 3 run 2026-12-01, gene list 715; chain B 209)
length(intersect(no_otar_genes,list_genes_rank1$list_genes))
# expected 89 (step_53: high priority genes without genetic association evidence and without any other OTAR evidence)
# [1] 92   (stage 3 run 2026-12-01; chain B 89)

novel_support$overlap_genes_core_no_otar<-sapply(strsplit(novel_support$overlap_genes_core,"\\|"), function(g) paste(intersect(g,no_otar_genes),collapse="|"))
novel_support$n_no_otar_core<-n_genes(novel_support$overlap_genes_core_no_otar)
novel_support$prop_no_otar_core<-novel_support$n_no_otar_core/novel_support$overlap_core

table(novel_support$phenotype,n_no_otar_core=pmin(novel_support$n_no_otar_core,3))
#      n_no_otar_core
#         0   1
#   CD   77   2
#   IBD 103   4
#   UC   97   2
# (2026-12-02 run; 2026-12-01: IBD 109 4, CD and UC the same; chain B: CD 72 1 1, IBD 104 3 1, UC 91 3 1, last column = 2 genes)

# IBD pathways with at least 5 core genes and at least 2 genes without any OTAR evidence
no_otar_ibd<-novel_support[which(novel_support$phenotype=="IBD" & novel_support$overlap_core>=5 & novel_support$n_no_otar_core>=2),]
no_otar_ibd<-no_otar_ibd[order(-no_otar_ibd$n_no_otar_core,no_otar_ibd$padj_core),]
nrow(no_otar_ibd)
# [1] 0   (chain B run 2026-11-19, after the step 42 re-classification): no IBD pathway with >= 5 core genes and >= 2 genes without any OTAR evidence
# (same in the stage 3 run 2026-12-01; recurring genes without any OTAR evidence: FLRT3, MARK3, SPEN, WWC1, 1 pathway each)
no_otar_ibd[,c("pathway","overlap_core","n_no_otar_core","fold_enrichment_core","padj_core","overlap_genes_core_no_otar")]

# genes without any OTAR evidence recurring across the IBD pathways
head(sort(table(unlist(strsplit(novel_support$overlap_genes_core_no_otar[which(novel_support$phenotype=="IBD" & novel_support$n_no_otar_core>0)],"\\|"))),decreasing=TRUE),20)

# genes without any OTAR evidence in the highlighted pathways (ii)
novel_support[which(novel_support$phenotype=="IBD" & novel_support$pathway %in% highlight),c("pathway","overlap_genes_core_novel","overlap_genes_core_no_otar")]

fwrite(novel_support,paste0(path_out,"gsea_enrichment_novel_gene_support.txt.gz"),col.names=T,row.names=F,sep="\t")


# 4.2 - annotation: one row per IBD nominated gene, with the pathways significant with the core genes it belongs
# to, per phenotype (pathway membership from MSigDB, so non-core genes are annotated too, ordered by padj_core)

annotation<-unique(list_genes[,c("list_genes","coloc_rank1","mr","exonic","otar_evidence_genetic_association","otar_evidence")])
annotation$core<-as.integer(annotation$list_genes %in% list_genes_rank1$list_genes)
annotation$novel<-as.integer(annotation$list_genes %in% novel_genes)
annotation$cd_gene<-as.integer(annotation$list_genes %in% pheno_genes_all$cd)
annotation$uc_gene<-as.integer(annotation$list_genes %in% pheno_genes_all$uc)
annotation$in_background<-as.integer(annotation$list_genes %in% bg)
annotation$n_selected_pathways<-n_pathways_gene(annotation$list_genes)

for (ph in names(pheno_genes_all)) {
  sig_pathways<-enrichment$pathway[which(enrichment$phenotype==toupper(ph) & enrichment$padj_core<0.05)]
  sig_by_gene<-list()
  if (length(sig_pathways)>0) {
    sig_membership<-stack(lapply(pathways_sel[sig_pathways],unique))
    # stack/split keep the order of sig_pathways (ordered by padj_core)
    sig_by_gene<-split(as.character(sig_membership$ind),sig_membership$values)
    rm(sig_membership)
  }
  annotation[[paste0("n_sig_pathways_",ph)]]<-sapply(annotation$list_genes, function(g) length(sig_by_gene[[g]]))
  annotation[[paste0("sig_pathways_",ph)]]<-sapply(annotation$list_genes, function(g) paste(sig_by_gene[[g]],collapse="|"))
  rm(sig_pathways,sig_by_gene)
}
annotation<-annotation[order(-annotation$core,-annotation$n_sig_pathways_ibd,annotation$list_genes),]

table(core=annotation$core, in_sig_pathway_ibd=annotation$n_sig_pathways_ibd>0)
# core FALSE TRUE
#    0   266   63
#    1   225  160
# (2026-12-02 run; 2026-12-01: 267 / 64 / 224 / 160; chain B run 2026-11-19: 248 / 56 / 220 / 149)

fwrite(annotation,paste0(path_out,"gsea_annotation_ibd_nominated_genes.txt.gz"),col.names=T,row.names=F,sep="\t")


q("no")


# ##############################################################################################################
# FIGURES FROM THE STEP 65 OUTPUTS (run in the shell, after step 65; added 2026-11-13)
# Both scripts start with shell lines (module / bsub -Is), so a copy without them is run with Rscript. Re-run whenever
# gsea_cd_vs_uc_all_significant_pathways.txt.gz changes. Pathways shown without a theme fall into "Other": add them to
# the themes list in both scripts (the figure script only themes the padj<0.01 set).

# path_gwas=/path/to/ibdgwas/IIBDGC/
# s=~/git/IIBDGC_GWAS/scripts/other
# run=${path_gwas}scripts/logs/pathway_figures
# mkdir -p ${run}

# # 1. Figure_cell_type_enrichment_pathway_enrichment.pdf (panel c: pathways significant in only one of CD / UC,
# #    padj<0.01; 2026-11-13: CD 5, UC 23)
# # singularity exec iibdgc_postprocess_10_singularity.sif
# sed '1,4d' ${s}/Figure_cell_type_enrichment_pathway_enrichment.R > ${run}/fig_celltype_pathways.R
# bsub -J"fig_pathways" -M2000 -R"select[mem>2000] rusage[mem=2000]" -G your_hpc_group -q normal \
# -o ${run}/fig_celltype_pathways.out -e ${run}/fig_celltype_pathways.err \
# "Rscript ${run}/fig_celltype_pathways.R"

# # 2. Supplementary_Figure_pathway_enrichment_cd_vs_uc*.png, one job per padj_thr / sort_by / min_overlap
# # singularity exec iibdgc_postprocess_10_singularity.sif
# for combo in "0.05 padj 0" "0.01 padj 0" "0.05 fold_enrichment 5" "0.05 fold_enrichment_difference 5" "0.05 fold_enrichment_log2_ratio 5"; do
#   set -- $combo; thr=$1; srt=$2; mo=$3; tag=cd_vs_uc_${thr}_${srt}_${mo}
#   sed -e '1,5d' -e "s/^padj_thr<-.*/padj_thr<-${thr}/" -e "s/^sort_by<-.*/sort_by<-\"${srt}\"/" -e "s/^min_overlap<-.*/min_overlap<-${mo}/" \
#     ${s}/plot_pathway_enrichment_cd_vs_uc.R > ${run}/${tag}.R
#   bsub -J"fig_${tag}" -M2000 -R"select[mem>2000] rusage[mem=2000]" -G your_hpc_group -q normal \
#   -o ${run}/${tag}.out -e ${run}/${tag}.err "Rscript ${run}/${tag}.R"
# done

# check
bjobs -w | grep fig_
ls -la --time-style=long-iso ~/git/IIBDGC_GWAS/plots/paper_figures/{Figure_cell_type_enrichment_pathway_enrichment.pdf,Supplementary_Figure_pathway_enrichment_cd_vs_uc*.png}
grep -l -E "^Error" ${run}/*.err


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_stage3_step65.Rout + _fig_*.Rout
# gene lists: all 714 (cd 603, uc 576, cd_only 138, uc_only 111); core 385 (cd 325, uc 307, cd_only 78, uc_only 60)
# significant pathways, core genes: IBD 107 (was 113) / CD 79 / UC 99; all genes: IBD 50 / CD 38 (was 39) / UC 53; overlap 44
# rank1 vs non-core fold enrichment rho -0.41 (P 1.4e-5); pathways per gene rank1 vs non-core Wilcoxon P 3.8e-5
# cell-type figure: UC pathways (padj 0.01) 21 (was 23); CD 6
