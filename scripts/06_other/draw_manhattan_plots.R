# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# # how to submit
# # singularity exec iibdgc_postprocess_10_singularity.sif   # 15 or later: ggbreak

# MEM=12000
# release="eur_tier_2"
# bsub -J"plot_imp1" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -m "modern_hardware" -G your_hpc_group \
# -e ${path_gwas}scripts/logs/draw_manhattan_plots_stderr_${release} \
# -o ${path_gwas}scripts/logs/draw_manhattan_plots_stdout_${release} \
# "Rscript ~/git/IIBDGC_GWAS/scripts/other/draw_manhattan_plots.R ${release} > \
# ${path_gwas}scripts/logs/draw_manhattan_plots_${release}.Rout"

# for testing purposes
# MEM=12000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

# Draws one file with three Manhattan panels (CD, UC, IBD), one per row with its own y axis, with the genes
# labelled in Figure 1 (plot_figure_1.R) written above their locus peak.

library(data.table)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(ggbreak)
library(grid)
library(colorspace)

path<-"/path/to/ibdgwas/IIBDGC/"
path_2<-"~/git/IIBDGC_GWAS/"

pheno<-c("cd","uc","ibd")
cols<-c("#004488","#BB5566","#db7107")
col_ligth<-lighten(cols, 0.70, space = "HCL")

args <- commandArgs()
release<-args[6]

# options for release are:
#   eur_tier_1
#   eur_tier_2
#   sas_tier_2
#   eur_eas_sas_tier_2

# the y axis of each panel is truncated at this -log10(P): above it, the axis is squeezed into a
# short upper segment, so the gene labels of the smaller peaks stay readable (IBD reaches P ~ 1E-300)
if (release=="sas_tier_2") {
  ylim_break<-30
} else {
  ylim_break<-50
}
upper_frac<-0.3   # height of the upper segment, relative to the lower one

# ── Genes labelled in Figure 1 ─────────────────────────────────────────────────
# known signals by their coding variant in LD, new signals by their lead variant
fig1_exonic<-c("IL10RA:P295L","NOD2:V793M","CARD9:.","ADCY7:D439E","IL23R:G149R",
               "PTCD1:R113W","PTGER2:C83G","JAK2:R1063H")
fig1_markers<-c("chr18:49639885:T:C"="LIPG",
                "chr19:43648948:A:G"="PLAUR",
                "chr7:592301:G:A"="PDGFA",
                "chr3:122386581:A:G"="KPNA1")

fig1<-fread(paste(path_2,"plots/paper_figures/Figure_1_independent_signals_effect_phenotype.tsv.gz",sep=""))

genes<-rbind(
  fig1[which(fig1$exonic_variant_in_ld_gene_aac %in% fig1_exonic),
       .(MarkerName, gene=gsub(":.*","",exonic_variant_in_ld_gene_aac))],
  fig1[which(fig1$MarkerName %in% names(fig1_markers)),
       .(MarkerName, gene=fig1_markers[MarkerName])]
)
genes<-genes[!duplicated(genes$gene),]
genes$chr<-gsub("chr","",gsub(":.*","",genes$MarkerName))
genes$chr[which(genes$chr=="X")]<-23
genes$chr<-as.numeric(genes$chr)
genes$pos<-as.numeric(gsub("^chr[0-9X]{1,2}:|:[A-Z]*:[A-Z]*$","",genes$MarkerName))

missing<-setdiff(c(gsub(":.*","",fig1_exonic),fig1_markers),genes$gene)
if (length(missing)>0) print(paste("Figure 1 genes not found in the Figure 1 table:",paste(missing,collapse=", ")))

# a gene is labelled in a panel if that phenotype has a P < 5E-8 within this distance of its signal
label_window<-100000

# ── Read the meta-analysis results ─────────────────────────────────────────────
res<-list()

for (i in 1:length(pheno)){

  print(pheno[i])

  tmp_list<-list()

  for (chr in c(1:22,"X")) {

    if (release=="eur_tier_1") {
        tmp<-fread(paste(path,"post_imputation/2022/analysis/metaanalysis/",pheno[i],"/",chr,"_",pheno[i],"_meta_noGC_PCs_firthse_formatted_A2_effect_and_alternative_with_per_sample_rate_and_avgA2freq.txt.gz",sep=""),)
        tmp<-tmp[which(tmp$N>=(0.8*max(tmp$N,na.rm=T))),]
    } else {
        tmp<-fread(paste(path,"post_imputation/2022/analysis/metaanalysis/",pheno[i],"/",chr,"_",pheno[i],"_meta_",release,"_noGC_PCs_firthse_formatted_A2_effect_and_alternative_with_per_sample_rate_and_avgA2freq.txt.gz",sep=""),)
        tmp<-tmp[which(tmp$N>=(0.4*max(tmp$N,na.rm=T))),]
    }

    tmp$'P-value'<-as.numeric(tmp$'P-value')
    tmp<-tmp[which(tmp$'P-value'<0.1),]

    tmp$HetPVal<-as.numeric(tmp$HetPVal)

    if(chr=="X") {
      tmp$pos<-gsub("chrX:","",tmp$MarkerName)
      tmp$pos<-as.numeric(gsub(":[A-Z]*:[A-Z]*","",tmp$pos))
      # keep only PAR:
      tmp<-tmp[which(tmp$pos<=2781479 | tmp$pos>=155701383),]
    }else{
       tmp$pos<-gsub("chr[0-9]{1,2}:","",tmp$MarkerName)
       tmp$pos<-as.numeric(gsub(":[A-Z]*:[A-Z]*","",tmp$pos))
    }

    tmp$chr<-chr

    if(chr=="X") {
        tmp$chr<-23
    }

    # plot only signals with no significant het in effect size:
    if (release=="sas_tier_2") {
        tmp<-tmp[which(tmp$HetPVal>=1E-3),]
    } else {
        tmp<-tmp[which(tmp$HetPVal>=1E-10),]
    }

    tmp_list[[chr]]<-tmp[,c("chr","MarkerName","pos","P-value")]
    rm(tmp)

  }

  tmp1<-rbindlist(tmp_list)
  rm(tmp_list)

  tmp1$chr<-as.numeric(tmp1$chr)
  tmp1$pheno<-toupper(pheno[i])
  res[[i]]<-tmp1
  rm(tmp1)

}

don<-rbindlist(res)
rm(res)

# ── Cumulative positions, shared by the three panels ──────────────────────────
chr_len<-don[,.(chr_len=max(pos)),by=chr][order(chr)]
chr_len$tot<-cumsum(as.numeric(chr_len$chr_len))-chr_len$chr_len
don<-merge(don,chr_len[,c("chr","tot")],by="chr")
don$poscum<-don$pos+don$tot

axisdf<-don[,.(center=(max(poscum)+min(poscum))/2),by=chr][order(chr)]
axisdf$label<-as.character(axisdf$chr)
axisdf$label[which(axisdf$label=="23")]<-"X"

don$P<-(-log10(don$'P-value'))
don$P[which(!is.finite(don$P))]<-330

# alternate the colours by chromosome within each panel
don$col_group<-paste(don$pheno,(don$chr-1)%%3)
col_values<-c()
for (i in 1:length(pheno)) {
  col_values[paste(toupper(pheno[i]),0:2)]<-c(cols[i],col_ligth[i],"gray60")
}

don$pheno<-factor(don$pheno,levels=toupper(pheno))

# ── Gene labels: one per gene and panel, at the top of its locus ──────────────
labels<-list()
for (jj in 1:nrow(genes)) {
  loc<-don[which(don$chr==genes$chr[jj] & abs(don$pos-genes$pos[jj])<=label_window & don$'P-value'<5E-8),]
  if (nrow(loc)==0) next
  loc<-loc[order(loc$pheno,-loc$P),]
  loc<-loc[!duplicated(loc$pheno),]
  loc$gene<-genes$gene[jj]
  labels[[jj]]<-loc
}
labels<-rbindlist(labels)

print(labels[,c("pheno","gene","MarkerName","P-value")])

# ── Plot ───────────────────────────────────────────────────────────────────────
# One panel per phenotype, each with its own y axis. When the top of a panel goes above
# ylim_break, the axis is truncated with ggbreak: the lower segment up to ylim_break, then a
# short upper segment from the first point above it to the top (no point falls in the break).
make_manhattan<-function(i) {

  # outside the [ ], data.table would read pheno as the column don$pheno
  ph<-toupper(pheno[i])
  dat<-don[which(don$pheno==ph),]
  lab<-labels[which(labels$pheno==ph),]
  top<-max(dat$P)

  p<-ggplot(dat, aes(x=poscum, y=P)) +

    geom_point(aes(color=col_group), alpha=0.8, size=1.3) +
    scale_color_manual(values = col_values) +

    geom_hline(yintercept=-log10(5E-8), linetype="dashed", color="grey40", linewidth=0.3) +

    geom_text_repel(data=lab, aes(label=gene),
      fontface="italic", size=3.5, min.segment.length=0, segment.color="grey50",
      nudge_y=ylim_break*0.08, direction="both", force=5, seed=42, max.overlaps=Inf) +

    # custom X axis:
    scale_x_continuous(label = axisdf$label, breaks= axisdf$center, expand = c(0.01, 0)) +
    scale_y_continuous(expand = c(0, 0), limits=c(1,top*1.08)) +

    # Custom the theme:
    theme_bw() +
    theme(
      legend.position="none",
      panel.border = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      plot.title = element_text(face="bold", size=12),
      # ggbreak draws a second y axis on the right; keep only the left one
      axis.text.y.right = element_blank(), axis.ticks.y.right = element_blank(), axis.line.y.right = element_blank()
    ) + labs(title=toupper(pheno[i]), x=if (i==length(pheno)) "Chromosome" else NULL, y=bquote(-log[10](Pval)))

  if (top>ylim_break) {
    p<-p + scale_y_break(c(ylim_break, min(dat$P[which(dat$P>ylim_break)])), scales=upper_frac, space=0.1)
  }

  # ggbreak assembles the split only when the plot is printed, so ggarrange gets the printed
  # result as a grob (as in plot_figure_1.R)
  as_ggplot(grid.grabExpr(print(p), width=14, height=4))
}

p<-ggarrange(plotlist=lapply(1:length(pheno), make_manhattan), ncol=1)

ggsave(
  paste(path_2,"plots/paper_figures/cd_uc_ibd_",release,"_meta_noGC_PCs_firthse_manhattan_labelled.png",sep=""),
  p,
  width = 14,
  height = 12,
  units = "in",
  dpi = 600
)

q("no")
