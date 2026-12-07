# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(ggplot2)
library(ggpubr)

rm(list=ls())

# 2026-12-01 (tracker H7): expected-output comments updated from the stage 3 re-run log (score fix + rule A;
# plots/tmp_logs_scorefix/rerun_coloc_score_fix_fig_celltype_pathways.Rout); chain B values in brackets.
# Pre-edit copy: scripts/deprecated/deprecated_Figure_cell_type_enrichment_pathway_enrichment_before_H7_comments_2026_12_01.R

# panels a and b: cell type enrichment CD vs UC, as in Figure_3_version_4.pdf (plot_figure_3_version_4.R)
# panel c: pathways significant in only one of CD or UC at padj<0.01, as in
# Supplementary_Figure_pathway_enrichment_cd_vs_uc_padj0.01.png (plot_pathway_enrichment_cd_vs_uc.R with padj_thr=0.01,
# sort_by="padj", min_overlap=0), with the legend on the right and no caption

#################################################################################################
# panels a and b - cell type enrichment

enrich<-fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_enrichment_analyses.tsv",head=T)
enrich<-as.data.frame(enrich)

threshold<-0.05/((1+54+45+55+180+251+103)*3)

enrich$signif<-"signif"
enrich$signif[which(enrich$Enrichment_p>threshold)]<-"ns"

cd<-enrich[which(enrich$pheno=="CD" & enrich$source!="baseline_model"),]
uc<-enrich[which(enrich$pheno=="UC" & enrich$source!="baseline_model"),]
stopifnot(all(cd$Category==uc$Category))

comp<-cbind(cd[,c("Category","source","cell","cell_type")],z_cd=cd$"Coefficient_z-score",z_uc=uc$"Coefficient_z-score")

# keep annotations significant in at least one of CD or UC
comp$signif<-"signif"
comp$signif[which(comp$Category %in% cd$Category[which(cd$signif=="ns")])]<-"ns"
comp$signif[which(comp$Category %in% uc$Category[which(uc$signif=="ns")])]<-"ns"
comp$signif[which((comp$Category %in% cd$Category[which(cd$signif=="ns")]) & (comp$Category %in% uc$Category[which(uc$signif!="ns")]))]<-"ns_cd"
comp$signif[which((comp$Category %in% uc$Category[which(uc$signif=="ns")]) & (comp$Category %in% cd$Category[which(cd$signif!="ns")]))]<-"ns_uc"
comp<-comp[which(comp$signif!="ns"),]
table(comp$signif)
#  ns_cd  ns_uc signif
#     74      1    355

comp$cell2<-NA
comp$cell2[grepl("D-cell|I_Cells|K_Cells|L_Cells|Mo_Cells|S-cell|Enteroendocrine",comp$cell)]<-"Enteroendocrine cells"
comp$cell2[grepl("NK",comp$cell)]<-"NK cells"
comp$cell2[grepl("Enterocyte",comp$cell)]<-"Enterocytes"
comp$cell2[grepl("Goblet cell",comp$cell)]<-"Goblet cells"
comp$cell2[grepl("T-cell",comp$cell)]<-"T cells"
comp$cell2[grepl("Monocyte|Monocyte/Macrophage|Macrophage",comp$cell)]<-"Myeloid cells"
comp$cell2[grepl("Tuft",comp$cell)]<-"Tuft cells"
comp$cell2[grepl("Paneth",comp$cell)]<-"Paneth cells"
comp$cell2[grepl("B-cell",comp$cell)]<-"B cells"
comp$cell2[grepl("Fibroblast|Myofibroblast",comp$cell)]<-"Fibroblasts"
comp$cell2[grepl("Stem",comp$cell)]<-"Stem cells"
comp$cell2[grepl("TA2|TA1|CyclingTA_1|CyclingTA_2",comp$cell)]<-"TA1 TA2 Enterocytes"

# small N<5 exclude
comp<-comp[which(comp$cell2 %in% c("Enterocytes","Goblet cells","Paneth cells","Tuft cells","Enteroendocrine cells","B cells","T cells","Myeloid cells","NK cells",
"Stem cells","TA1 TA2 Enterocytes","Fibroblasts")),]
comp$cell2<-factor(comp$cell2,levels=c("Stem cells","TA1 TA2 Enterocytes","Enterocytes","Goblet cells","Paneth cells","Tuft cells","Enteroendocrine cells",
"B cells","T cells","Myeloid cells","NK cells","Fibroblasts"))
table(comp$cell2,useNA="ifany")
#             Stem cells   TA1 TA2 Enterocytes           Enterocytes
#                     8                    21                    26
#          Goblet cells          Paneth cells            Tuft cells
#                    16                     6                     7
# Enteroendocrine cells               B cells               T cells
#                    24                    24                   201
#         Myeloid cells              NK cells           Fibroblasts
#                    33                    15                    15

comp$class<-NA
comp$class[which(comp$cell2 %in% c("B cells","T cells","Myeloid cells","NK cells"))]<-"Immune cells"
comp$class[which(comp$cell2 %in% c("Fibroblasts"))]<-"Fibroblasts"
comp$class[which(comp$cell2 %in% c("Stem cells","TA1 TA2 Enterocytes","Enterocytes","Goblet cells","Paneth cells","Tuft cells","Enteroendocrine cells"))]<-"Epithelial cells"

epi<-comp[which(comp$class %in% c("Epithelial cells")),]
non_ep<-comp[which(comp$class %in% c("Immune cells","Fibroblasts")),]

# #004488, #BB5566, #db7107 are reserved for CD, UC and IBD (Figure 1 colours) - fibroblasts in purple (Dark2, as the
# immune cells green), not #db7107 as in Figure_3_version_4.pdf, since #db7107 marks the IBD genes in panel c
class_cols<-c("Epithelial cells"="#DDAA33","Immune cells"="#1b9e77","Fibroblasts"="#7570b3")

p_a<-ggplot(non_ep, aes(y=z_uc, x=z_cd,color=class)) +
  geom_point() +
  geom_smooth(method='lm')   +
  theme_bw() + theme(axis.title.y=element_text(vjust=1.1,size=12.5),axis.title.x=element_blank(),text = element_text(size = 15),panel.background = element_blank(),
                 axis.text.x=element_text(angle=45,hjust=1),legend.position="none",plot.margin = unit(c(0.2,0.1,0.2,1), "cm")) +
    labs(y="UC Coefficient Z-score") +
    facet_grid(~cell2, scales = "free", space = "free") +
    scale_x_continuous(limits = c(0,10), breaks = seq(0,10,by=2)) +
    scale_y_continuous(limits = c(0,10), breaks = seq(0,10,by=2)) +
    geom_abline(color="grey",linetype = "dashed") +
    scale_colour_manual(values = class_cols,drop = FALSE)

p_b<-ggplot(epi, aes(y=z_uc, x=z_cd,color=class)) +
  geom_point() +
  geom_smooth(method='lm')  +
  scale_colour_manual(values = class_cols) +
  theme_bw() + theme(axis.title=element_text(size=12.5),axis.title.y=element_text(vjust=3),text = element_text(size = 15),panel.background = element_blank(),
                 axis.text.x=element_text(angle=45,hjust=1),legend.position="none",plot.margin = unit(c(0.2,0.1,0.2,1.2), "cm")) +
    labs(x="CD Coefficient Z-score",y="UC Coefficient Z-score") +
    facet_grid(~cell2, scales = "free", space = "free") +
    scale_x_continuous(limits = c(0,4), breaks = seq(0,4,by=1)) +
    scale_y_continuous(limits = c(0,4), breaks = seq(0,4,by=1)) +
    geom_abline(color="grey",linetype = "dashed")

#################################################################################################
# panel c - pathway enrichment, pathways significant (core genes) in only one of CD or UC at padj_thr
# see ~/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_65_run_pathway_enrichement_gsea.R
padj_thr<-0.01
# genes shown in the gene panel: only those in at least min_pathways_per_gene of the shown pathways (1 to show all
# 119 genes - too many to read at print size; 2 keeps 57, which fit at 45 degrees with the panel c legend at the bottom;
# 3 keeps 33) (stage 3 run 2026-12-01: 121 genes, 62 kept with 2)
min_pathways_per_gene<-2

cd_uc_all<-fread("~/git/IIBDGC_GWAS/plots/pathways/gsea_cd_vs_uc_all_significant_pathways.txt.gz")
dim(cd_uc_all)
# [1] 114  25   (stage 3 run 2026-12-01, score fix + rule A; chain B 2026-11-19: 109 x 25)
# panel c pathways (padj_thr 0.01, significant in one phenotype only): CD 6, UC 23

sig_cd<-cd_uc_all$padj_core_cd<padj_thr
sig_uc<-cd_uc_all$padj_core_uc<padj_thr
cd_uc<-cd_uc_all[which(xor(sig_cd,sig_uc)),]
cd_uc$significant_in<-ifelse(cd_uc$padj_core_cd<padj_thr,"CD","UC")
table(cd_uc$significant_in)
# CD 5, UC 22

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

# high-level biological themes (manual assignment, as in plot_pathway_enrichment_cd_vs_uc.R - only the pathways
# significant in only one of CD or UC at padj<0.01 are listed)
themes<-list(
  "Cytokine signalling"=c("WP_IL4_SIGNALING_PATHWAY","PID_IL23_PATHWAY",
    "WP_NCRNAS_INVOLVED_IN_STAT3_SIGNALING_IN_HEPATOCELLULAR_CARCINOMA","HALLMARK_INTERFERON_GAMMA_RESPONSE"),
  "Innate immunity,\ninfection and\ninflammation"=c("REACTOME_LEISHMANIA_INFECTION","KEGG_LEISHMANIA_INFECTION","WP_HEPATITIS_C_AND_HEPATOCELLULAR_CARCINOMA",
    "WP_GENES_ASSOCIATED_WITH_THE_DEVELOPMENT_OF_RHEUMATOID_ARTHRITIS","WP_NEUROINFLAMMATION_AND_GLUTAMATERGIC_SIGNALING"),
  "Leukocyte\nmigration and\nfunction"=c("WP_CHEMOKINE_SIGNALING_PATHWAY",
    "WP_INTERACTIONS_BETWEEN_IMMUNE_CELLS_AND_MICRORNAS_IN_TUMOR_MICROENVIRONMENT","REACTOME_ADAPTIVE_IMMUNE_SYSTEM",
    "WP_FOXP3_IN_COVID19","WP_MODULATORS_OF_TCR_SIGNALING_AND_T_CELL_ACTIVATION"),
  "Growth factor and\nkinase signalling"=c("REACTOME_SIGNALING_BY_RECEPTOR_TYROSINE_KINASES","BIOCARTA_BIOPEPTIDES_PATHWAY","REACTOME_MAPK_FAMILY_SIGNALING_CASCADES",
    "HALLMARK_KRAS_SIGNALING_UP","REACTOME_DOWNSTREAM_SIGNAL_TRANSDUCTION","WP_OSTEOBLAST_SIGNALING","WP_MALIGNANT_PLEURAL_MESOTHELIOMA"),
  "Adhesion, ECM\nand vascular\nremodelling"=c("REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS","PID_INTEGRIN_A4B1_PATHWAY","REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
    "WP_VEGFAVEGFR2_SIGNALING_PATHWAY","PID_ANGIOPOIETIN_RECEPTOR_PATHWAY","PID_ENDOTHELIN_PATHWAY","KEGG_GAP_JUNCTION",
    "BIOCARTA_KERATINOCYTE_PATHWAY"),
  "Metabolism and\nhormone response"=c("WP_PROSTAGLANDIN_SIGNALING","WP_NONGENOMIC_ACTIONS_OF_125_DIHYDROXYVITAMIN_D3")
)
theme_map<-setNames(rep(names(themes),lengths(themes)),unlist(themes))
stopifnot(!anyDuplicated(unlist(themes)))

cd_uc$group<-theme_map[cd_uc$pathway]
cd_uc$group[is.na(cd_uc$group)]<-"Other"
table(cd_uc$group,cd_uc$significant_in)
cd_uc$group<-factor(cd_uc$group,levels=intersect(c(names(themes),"Other"),unique(cd_uc$group)))

# order within each theme: significant in CD first, then UC, each by padj in the phenotype where the pathway is
# significant (the filled point shows which phenotype that is) - factor levels are drawn bottom to top
cd_uc$padj_sig<-ifelse(cd_uc$significant_in=="CD",cd_uc$padj_core_cd,cd_uc$padj_core_uc)
cd_uc<-cd_uc[order(cd_uc$group,cd_uc$significant_in=="CD",-cd_uc$padj_sig),]
cd_uc$label<-factor(cd_uc$label,levels=unique(cd_uc$label))

# long format: one row per pathway and phenotype
long<-rbind(
  data.table(label=cd_uc$label,group=cd_uc$group,phenotype="CD",value=-log10(cd_uc$padj_core_cd),padj=cd_uc$padj_core_cd,fold_enrichment=cd_uc$fold_enrichment_core_cd),
  data.table(label=cd_uc$label,group=cd_uc$group,phenotype="UC",value=-log10(cd_uc$padj_core_uc),padj=cd_uc$padj_core_uc,fold_enrichment=cd_uc$fold_enrichment_core_uc)
)
lab_sig<-paste0("padj < ",padj_thr)
lab_nonsig<-paste0("padj >= ",padj_thr)
long$significant<-ifelse(long$padj<padj_thr,lab_sig,lab_nonsig)

long$panel<-"-log10 padj"
segments<-dcast(long,label+group+panel~phenotype,value.var="value")
# dashed: display threshold (padj=0.01); dotted: padj=0.05 (significance)
thresholds<-data.frame(panel="-log10 padj",x=-log10(c(padj_thr,0.05)),type=c("display","significance"))

# IBD core genes in each pathway: union of the CD and UC core genes overlapping the shown pathways, with a dot
# when the gene is in the pathway, coloured by the phenotype(s) where the gene is a core gene overlapping it
split_genes<-function(x) if (is.na(x) || x=="") character(0) else strsplit(x,"\\|")[[1]]
genes<-rbindlist(lapply(seq_len(nrow(cd_uc)),function(i) {
  g_cd<-split_genes(cd_uc$overlap_genes_core_cd[i])
  g_uc<-split_genes(cd_uc$overlap_genes_core_uc[i])
  g<-union(g_cd,g_uc)
  data.table(label=cd_uc$label[i],group=cd_uc$group[i],gene=g,
             core_in=ifelse(g %in% g_cd & g %in% g_uc,"CD and UC",ifelse(g %in% g_cd,"CD only","UC only")))
}))
length(unique(genes$gene))
# [1] 121   (stage 3 run 2026-12-01; chain B 119)
genes<-genes[gene %in% genes[,.N,by=gene][N>=min_pathways_per_gene,gene]]
length(unique(genes$gene))
# [1] 62 (min_pathways_per_gene=2)   (stage 3 run 2026-12-01; chain B 2026-11-19: 63)
table(genes$core_in)
# stage 3 run 2026-12-01: CD and UC 47, CD only 6, UC only 9 (gene x pathway rows before the filter: 181 / 19 / 42)

# genes grouped by the phenotype(s) where they are core genes (the same in every pathway): CD and UC (IBD), then CD,
# then UC, each in alphabetical order
stopifnot(all(genes[,uniqueN(core_in),by=gene]$V1==1))
genes$core_in<-factor(genes$core_in,levels=c("CD and UC","CD only","UC only"))
gene_order<-unique(genes[,.(gene,core_in)])[order(core_in,gene)]
table(gene_order$core_in)
genes$gene<-factor(genes$gene,levels=gene_order$gene)
genes$panel<-"IBD core genes in the pathway"
# genes core in both CD and UC with the IBD (unsaturated) signal colour of Figure 1 (plot_figure_1.R) - the
# IBD saturated colour (#DDAA33) is used for the epithelial cells in panel b
core_cols<-c("CD only"="#004488","UC only"="#BB5566","CD and UC"="#db7107")

theme_c<-theme_bw() +
    theme(axis.title=element_blank(),
          text=element_text(size=11),
          strip.background=element_rect(fill="grey85", colour="grey50"),
          strip.text.y=element_text(angle=0, hjust=0, face="bold"),
          strip.text.x=element_text(face="bold"),
          panel.spacing.y=unit(3,"mm"),
          legend.title=element_text(size=9.5),
          legend.position="bottom")

# -log10 padj with the fold enrichment as the point size
p_c1<-ggplot(long, aes(x = value, y = label)) +
    geom_segment(data=segments, aes(x=CD, xend=UC, y=label, yend=label), colour="grey70", linewidth=0.4) +
    geom_vline(data=thresholds, aes(xintercept=x, linetype=type), colour="grey40", show.legend=FALSE) +
    scale_linetype_manual(values=c(display="dashed",significance="dotted")) +
    geom_point(aes(colour=phenotype, shape=significant, size=fold_enrichment), stroke=0.9) +
    scale_colour_manual(values=pheno_cols, name=NULL) +
    scale_shape_manual(values=setNames(c(16,1),c(lab_sig,lab_nonsig)), name=NULL) +
    scale_size_continuous(range=c(1.2,5), breaks=c(5,10,15), name="Fold\nenrichment") +
    scale_x_continuous(expand=expansion(mult=c(0.08,0.12))) +
    guides(colour=guide_legend(order=1,override.aes=list(size=2.5)),shape=guide_legend(order=2,override.aes=list(size=2.5)),
           size=guide_legend(order=3)) +
    facet_grid(group ~ panel, scales="free_y", space="free_y") +
    theme_c +
    theme(strip.text.y=element_blank(), strip.background.y=element_blank(), axis.text.y=element_text(size=7.5))

# blank layer with all the pathways, so the rows stay aligned with p_c1 when a pathway has no gene shown
all_rows<-data.table(label=cd_uc$label,group=cd_uc$group,panel=genes$panel[1],gene=factor(gene_order$gene[1],levels=levels(genes$gene)))
p_c2<-ggplot(genes, aes(x = gene, y = label)) +
    geom_blank(data=all_rows) +
    geom_point(aes(colour=core_in), size=2) +
    scale_colour_manual(values=core_cols, name="Core gene in") +
    facet_grid(group ~ panel, scales="free_y", space="free_y") +
    theme_c +
    theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
          axis.text.x=element_text(angle=45, hjust=1, vjust=1, size=7, face="italic"),
          panel.grid.major.x=element_line(colour="grey94", linewidth=0.3))

p_c<-patchwork::wrap_plots(p_c1,p_c2,nrow=1,widths=c(0.8,4.6),guides="collect") &
    theme(plot.margin = unit(c(0.4,0.1,0.2,0.1), "cm"),legend.position="bottom",legend.box="horizontal",
          legend.spacing.x=unit(6,"mm"),legend.title=element_text(size=9.5,vjust=0.5))

# cell type legend for panels a and b, in the empty space next to panel a (panel a has fewer cells than panel b)
cell_types<-data.frame(class=factor(names(class_cols),levels=c("Immune cells","Fibroblasts","Epithelial cells")),x=0,y=0)
legend_ab<-get_legend(ggplot(cell_types,aes(x=x,y=y,colour=class)) + geom_point(size=4) +
    scale_colour_manual(values=class_cols,name="Cell type") +
    theme_bw() + theme(text=element_text(size=15),legend.title=element_text(size=12.5),legend.key.height=unit(8,"mm")))

#################################################################################################
# combine: a and b as in Figure_3_version_4.pdf, c below

top_row<-ggarrange(p_a, legend_ab, ncol = 2, widths=c(7.3,2.7))
p_ab<-ggarrange(top_row,p_b,nrow=2,labels=c("a","b"),heights=c(0.92,1))
p<-ggarrange(p_ab,as_ggplot(patchwork::patchworkGrob(p_c)),nrow=2,labels=c("","c"),heights=c(62,95))

ggsave(
  "~/git/IIBDGC_GWAS/plots/paper_figures/Figure_cell_type_enrichment_pathway_enrichment.pdf",
  p,
  width = 170,
  height = 157,
  dpi = 400,
  units = c("mm"),
  limitsize = T,scale=2
)

# q("no")
