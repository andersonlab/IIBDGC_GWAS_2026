# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(ggplot2)

rm(list=ls())

# 2026-12-01 (tracker H7): expected-output comments updated from the stage 3 re-run log (score fix + rule A;
# plots/tmp_logs_scorefix/rerun_coloc_score_fix_fig_cd_vs_uc_<setting>.Rout, 5 settings); chain B values in brackets.
# Pre-edit copy: scripts/deprecated/deprecated_plot_pathway_enrichment_cd_vs_uc_before_H7_comments_2026_12_01.R

# pathways significant (core genes) in only one of CD or UC at padj_thr, showing the enrichment for both phenotypes
# side by side - see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_65_run_pathway_enrichement_gsea.R
# Significance is defined at FDR<0.05; a stricter padj_thr (e.g. 0.01) can be used to select the pathways to display.
padj_thr<-0.05
# order of the pathways within each theme: "padj" or "fold_enrichment" (in the phenotype where the pathway is
# significant), "fold_enrichment_difference" (CD minus UC fold enrichment) or "fold_enrichment_log2_ratio"
# (log2 of CD / UC fold enrichment - a relative difference, so not larger for pathways with high fold enrichment
# overall). For the last two, the most CD-leaning pathway is at the top and the most UC-leaning at the bottom. Fold enrichment is almost entirely driven by pathway size (Spearman rho=-0.98 with size), so small
# pathways with 3-4 genes rank first - min_overlap keeps only pathways with at least that many core genes in the
# significant phenotype (0 to keep all)
sort_by<-"fold_enrichment_log2_ratio"
min_overlap<-5

# all pathways significant (padj<0.05) in CD or UC, with the CD-only vs UC-only genes Fisher test
cd_uc_all<-fread("~/git/IIBDGC_GWAS/plots/pathways/gsea_cd_vs_uc_all_significant_pathways.txt.gz")
dim(cd_uc_all)
# [1] 114  25   (stage 3 run 2026-12-01, score fix + rule A; chain B 2026-11-19: 109 x 25)

# none of the 117 pathways differs between CD-only and UC-only genes (stage 3 run 2026-12-01: none of 114; FDR < 0.05
# FALSE 114 for core and all genes). Pathways significant in one phenotype only: padj 0.05 -> CD 15 / UC 35;
# padj 0.01 -> CD 6 / UC 23
table(cd_uc_all$fisher_fdr_core<0.05)
table(cd_uc_all$fisher_fdr_all<0.05)

sig_cd<-cd_uc_all$padj_core_cd<padj_thr
sig_uc<-cd_uc_all$padj_core_uc<padj_thr
cd_uc<-cd_uc_all[which(xor(sig_cd,sig_uc)),]
cd_uc$significant_in<-ifelse(cd_uc$padj_core_cd<padj_thr,"CD","UC")
table(cd_uc$significant_in)
# padj<0.05: CD 19, UC 32; padj<0.01: CD 5, UC 22

# number of overlapping core genes in the phenotype where the pathway is significant
n_genes<-function(x) ifelse(is.na(x) | x=="",0L,lengths(strsplit(x,"\\|")))
cd_uc$overlap_sig<-ifelse(cd_uc$significant_in=="CD",n_genes(cd_uc$overlap_genes_core_cd),n_genes(cd_uc$overlap_genes_core_uc))
cd_uc$fold_enrichment_sig<-ifelse(cd_uc$significant_in=="CD",cd_uc$fold_enrichment_core_cd,cd_uc$fold_enrichment_core_uc)
table(cd_uc$significant_in,overlap_ge_min=cd_uc$overlap_sig>=min_overlap)
cd_uc<-cd_uc[which(cd_uc$overlap_sig>=min_overlap),]

# the other phenotype is mostly significant at padj<0.05
table(cd_uc$significant_in,other_padj_0.05=ifelse(cd_uc$significant_in=="CD",cd_uc$padj_core_uc,cd_uc$padj_core_cd)<0.05)

# same CD/UC colours as in Figure 1 (plot_figure_1.R)
pheno_cols<-c(CD="#004488",UC="#BB5566")

# readable pathway labels: MSigDB name without the source prefix (kept in brackets) - upper case is kept so the
# gene and acronym names stay correct
clean_pathway<-function(x) {
  source<-sub("_.*","",x)
  name<-gsub("_"," ",sub("^[A-Z]+_","",x))
  source<-c(REACTOME="Reactome",KEGG="KEGG",WP="WikiPathways",PID="PID",BIOCARTA="BioCarta",HALLMARK="Hallmark")[source]
  label<-paste0(name," (",source,")")
  ifelse(nchar(label)>60,paste0(substr(label,1,57),"..."),label)
}
cd_uc$label<-clean_pathway(cd_uc$pathway)

# high-level biological themes (manual assignment of the pathways significant in only one of CD or UC at
# padj<0.05 or padj<0.01; pathways not listed here are shown as "Other")
themes<-list(
  "Cytokine signalling"=c("PID_IL2_1PATHWAY","WP_IL7_SIGNALING_PATHWAY","WP_IL4_SIGNALING_PATHWAY",
    "BIOCARTA_IL10_PATHWAY","WP_IL10_ANTIINFLAMMATORY_SIGNALING_PATHWAY","WP_IL17_SIGNALING_PATHWAY","PID_IL23_PATHWAY",
    "REACTOME_TNFS_BIND_THEIR_PHYSIOLOGICAL_RECEPTORS","WP_NCRNAS_INVOLVED_IN_STAT3_SIGNALING_IN_HEPATOCELLULAR_CARCINOMA",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE"),
  "Innate immunity, infection\nand inflammation"=c("KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY","REACTOME_LEISHMANIA_INFECTION","KEGG_LEISHMANIA_INFECTION",
    "WP_HEPATITIS_B_INFECTION","WP_HEPATITIS_C_AND_HEPATOCELLULAR_CARCINOMA","WP_STING_PATHWAY_IN_KAWASAKILIKE_DISEASE_AND_COVID19",
    "WP_NETWORK_MAP_OF_SARSCOV2_SIGNALING_PATHWAY","WP_ANTIVIRAL_AND_ANTIINFLAMMATORY_EFFECTS_OF_NRF2_ON_SARSCOV2_PATHWAY",
    "WP_INFLAMMATORY_RESPONSE_PATHWAY","WP_GENES_ASSOCIATED_WITH_THE_DEVELOPMENT_OF_RHEUMATOID_ARTHRITIS",
    "WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING"),
  "Leukocyte migration\nand function"=c("KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION","BIOCARTA_CXCR4_PATHWAY","PID_CXCR4_PATHWAY",
    "WP_CHEMOKINE_SIGNALING_PATHWAY","KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY","WP_LEUKOCYTEINTRINSIC_HIPPO_PATHWAY_FUNCTIONS",
    "WP_INTERACTIONS_BETWEEN_IMMUNE_CELLS_AND_MICRORNAS_IN_TUMOR_MICROENVIRONMENT","REACTOME_ADAPTIVE_IMMUNE_SYSTEM",
    "WP_FOXP3_IN_COVID19","WP_MODULATORS_OF_TCR_SIGNALING_AND_T_CELL_ACTIVATION"),
  "Growth factor and\nkinase signalling"=c("REACTOME_SIGNALING_BY_RECEPTOR_TYROSINE_KINASES","BIOCARTA_BIOPEPTIDES_PATHWAY","KEGG_MAPK_SIGNALING_PATHWAY",
    "WP_MAPK_SIGNALING_PATHWAY","REACTOME_MAPK_FAMILY_SIGNALING_CASCADES","REACTOME_RAF_INDEPENDENT_MAPK1_3_ACTIVATION",
    "WP_KIT_RECEPTOR_SIGNALING_PATHWAY","REACTOME_SIGNALING_BY_SCF_KIT","PID_PDGFRB_PATHWAY","REACTOME_SIGNALING_BY_PDGF",
    "HALLMARK_KRAS_SIGNALING_UP","REACTOME_DOWNSTREAM_SIGNAL_TRANSDUCTION","WP_GASTRIN_SIGNALING_PATHWAY",
    "WP_MIRNA_REGULATION_OF_PROSTATE_CANCER_SIGNALING_PATHWAYS","WP_OSTEOBLAST_SIGNALING","WP_MALIGNANT_PLEURAL_MESOTHELIOMA"),
  "Adhesion, ECM and\nvascular remodelling"=c("PID_INTEGRIN1_PATHWAY","PID_INTEGRIN2_PATHWAY",
    "REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS","PID_INTEGRIN_A4B1_PATHWAY","REACTOME_NON_INTEGRIN_MEMBRANE_ECM_INTERACTIONS",
    "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION","HALLMARK_ANGIOGENESIS","WP_VEGFAVEGFR2_SIGNALING_PATHWAY",
    "PID_ANGIOPOIETIN_RECEPTOR_PATHWAY","PID_ENDOTHELIN_PATHWAY","KEGG_GAP_JUNCTION","BIOCARTA_KERATINOCYTE_PATHWAY",
    "WP_ENDODERM_DIFFERENTIATION","WP_NOTCH_SIGNALING_PATHWAY",
    "WP_MAMMARY_GLAND_DEVELOPMENT_PATHWAY_INVOLUTION_STAGE_4_OF_4","HALLMARK_UV_RESPONSE_DN"),
  "Transcription, cell\ncycle and cell death"=c("PID_MYC_REPRESS_PATHWAY","PID_CMYB_PATHWAY","BIOCARTA_MCM_PATHWAY",
    "REACTOME_BH3_ONLY_PROTEINS_ASSOCIATE_WITH_AND_INACTIVATE_ANTI_APOPTOTIC_BCL_2_MEMBERS","BIOCARTA_TID_PATHWAY"),
  "Metabolism and\nhormone response"=c("BIOCARTA_PPARA_PATHWAY","WP_NONALCOHOLIC_FATTY_LIVER_DISEASE",
    "KEGG_ADIPOCYTOKINE_SIGNALING_PATHWAY","WP_AGERAGE_PATHWAY","HALLMARK_ANDROGEN_RESPONSE","WP_PROSTAGLANDIN_SIGNALING",
    "WP_NONGENOMIC_ACTIONS_OF_125_DIHYDROXYVITAMIN_D3")
)
theme_map<-setNames(rep(names(themes),lengths(themes)),unlist(themes))
stopifnot(!anyDuplicated(unlist(themes)))

cd_uc$group<-theme_map[cd_uc$pathway]
cd_uc$group[is.na(cd_uc$group)]<-"Other"
table(cd_uc$group,cd_uc$significant_in)
cd_uc$group<-factor(cd_uc$group,levels=intersect(c(names(themes),"Other"),unique(cd_uc$group)))

# order within each theme: significant in CD first, then UC, each by padj or fold enrichment (sort_by) in the
# phenotype where the pathway is significant (the filled point shows which phenotype that is)
cd_uc$padj_sig<-ifelse(cd_uc$significant_in=="CD",cd_uc$padj_core_cd,cd_uc$padj_core_uc)
cd_uc$fold_enrichment_difference<-cd_uc$fold_enrichment_core_cd-cd_uc$fold_enrichment_core_uc
cd_uc$fold_enrichment_log2_ratio<-log2(cd_uc$fold_enrichment_core_cd/cd_uc$fold_enrichment_core_uc)
stopifnot(sort_by %in% c("padj","fold_enrichment","fold_enrichment_difference","fold_enrichment_log2_ratio"))
if (sort_by=="padj") {
  cd_uc<-cd_uc[order(cd_uc$group,cd_uc$significant_in=="CD",-cd_uc$padj_sig),]
} else if (sort_by=="fold_enrichment") {
  cd_uc<-cd_uc[order(cd_uc$group,cd_uc$significant_in=="CD",cd_uc$fold_enrichment_sig),]
} else {
  # the factor levels are drawn bottom to top, so the most UC-leaning (smallest value) goes first
  cd_uc<-cd_uc[order(cd_uc$group,cd_uc[[sort_by]]),]
}
cd_uc$label<-factor(cd_uc$label,levels=unique(cd_uc$label))

# long format: one row per pathway, phenotype and metric
long<-rbind(
  data.table(label=cd_uc$label,group=cd_uc$group,phenotype="CD",metric="-log10 padj",value=-log10(cd_uc$padj_core_cd),padj=cd_uc$padj_core_cd),
  data.table(label=cd_uc$label,group=cd_uc$group,phenotype="UC",metric="-log10 padj",value=-log10(cd_uc$padj_core_uc),padj=cd_uc$padj_core_uc),
  # log2 scale, so the gap between CD and UC is the log2 ratio of fold enrichment (1 = 2-fold, 2 = 4-fold, 3 = 8-fold)
  data.table(label=cd_uc$label,group=cd_uc$group,phenotype="CD",metric="log2 fold enrichment",value=log2(cd_uc$fold_enrichment_core_cd),padj=cd_uc$padj_core_cd),
  data.table(label=cd_uc$label,group=cd_uc$group,phenotype="UC",metric="log2 fold enrichment",value=log2(cd_uc$fold_enrichment_core_uc),padj=cd_uc$padj_core_uc)
)
lab_sig<-paste0("padj < ",padj_thr)
lab_nonsig<-paste0("padj >= ",padj_thr)
long$significant<-ifelse(long$padj<padj_thr,lab_sig,lab_nonsig)

segments<-dcast(long,label+group+metric~phenotype,value.var="value")
# dashed: display threshold; dotted: padj=0.05 (significance), shown when the display threshold is stricter
thresholds<-data.frame(metric="-log10 padj",x=-log10(unique(c(padj_thr,0.05))),type=c("display","significance")[seq_along(unique(c(padj_thr,0.05)))])

p<-ggplot(long, aes(x = value, y = label)) +
    geom_segment(data=segments, aes(x=CD, xend=UC, y=label, yend=label), colour="grey70", linewidth=0.4) +
    geom_vline(data=thresholds, aes(xintercept=x, linetype=type), colour="grey40", show.legend=FALSE) +
    scale_linetype_manual(values=c(display="dashed",significance="dotted")) +
    geom_point(aes(colour=phenotype, shape=significant), size=2, stroke=0.8) +
    scale_colour_manual(values=pheno_cols, name=NULL) +
    scale_shape_manual(values=setNames(c(16,1),c(lab_sig,lab_nonsig)), name=NULL) +
    facet_grid(group ~ metric, scales="free", space="free_y") +
    theme_bw() +
    theme(axis.title=element_blank(),
          strip.background=element_rect(fill="grey85", colour="grey50"),
          strip.text.y=element_text(angle=0, hjust=0, face="bold"),
          strip.text.x=element_text(face="bold"),
          panel.spacing.y=unit(3,"mm"),
          legend.position="right")
# the figure legend (in the manuscript) describes the selection, ordering and the Fisher test - no caption here

ggsave(
  paste0("~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_pathway_enrichment_cd_vs_uc",ifelse(padj_thr==0.05,"",paste0("_padj",padj_thr)),
         ifelse(sort_by=="padj","",paste0("_sorted_",sort_by)),ifelse(min_overlap>0,paste0("_min",min_overlap,"genes"),""),".png"),
  p,
  width = 260,
  height = (nrow(cd_uc)*4.2)+25,
  dpi = 400,
  units = c("mm"),
  limitsize = T
)

# q("no")
