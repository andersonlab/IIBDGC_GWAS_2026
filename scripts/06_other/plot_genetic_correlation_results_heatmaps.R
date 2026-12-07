# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# singularity exec iibdgc_postprocess_10_singularity.sif
path_gwas="/path/to/ibdgwas/IIBDGC/"

MEM=2000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(ggplot2)
library(qvalue)

rm(list=ls())

path_gwas="/path/to/ibdgwas/IIBDGC/"
path_gc<-paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/genetic_correlation/",sep="")
path_out<-"~/git/IIBDGC_GWAS/plots/paper_figures/"

files<-list.files(path_gc)
files<-files[grep(".log",files)]
files<-files[which(files!="ldsc.log")]

# read the ldsc rg results (same as plot_genetic_correlation_results_forrest_plots.R):
all<-list()
for (i in 1:length(files)) {

    file_tmp<-paste(path_gc,files[i],sep="")

    if (file.info(file_tmp)$size>0) {
        tmp<-fread(file_tmp,fill=T,skip=60)
        colnames(tmp)<-c("p1","p2","rg","se","z","p","h2_obs","h2_obs_se","h2_int","h2_int_se" ,"gcov_int","gcov_int_se")
        tmp<-tmp[grep("/lustre/",tmp$p1),]

        tmp$file<-file_tmp

        all[[i]]<-tmp
        rm(tmp)
    }

    rm(file_tmp)
}

all<-as.data.frame(rbindlist(all))

all$p1<-gsub("/path/to/ibdgwas/IIBDGC/resources/gwas_summary_statistics/","",all$p1)
all$p1<-gsub("_eur_tier2_list_variants_rate_0.5_info_0.9_only_SNPs_nohla_sumstats_munged.sumstats","",all$p1)
all$p1<-gsub("_only_SNPs_sumstats_munged.sumstats","",all$p1)
all$p1<-gsub("_sumstats_munged.sumstats","",all$p1)

all$p2<-gsub("/path/to/ibdgwas/IIBDGC/resources/gwas_summary_statistics/","",all$p2)
all$p2<-gsub("_eur_tier2_list_variants_rate_0.5_info_0.9_only_SNPs_nohla_sumstats_munged.sumstats","",all$p2)
all$p2<-gsub("_only_SNPs_sumstats_munged.sumstats","",all$p2)
all$p2<-gsub("_sumstats_munged.sumstats","",all$p2)


# relabel to phenotypes the study accessions
dat<-fread(paste(path_gwas,"resources/gwas_summary_statistics/gwas-catalog-v1.0.3.1-studies-r2025-05-13.tsv.gz",sep=""),quote="")
dat$study_accession<-dat$'STUDY ACCESSION'
dat$disease_trait<-dat$'DISEASE/TRAIT'

dat$group<-""
dat$group[which(dat$'PUBMED ID'==38448586)]<-"Metabolic biomarkers"
dat$group[which(dat$'PUBMED ID'==32888493)]<-"Blood cell counts"
dat$group[which(dat$'STUDY ACCESSION' %in% c("GCST90476007","GCST90475936","GCST90475967","GCST90475929","GCST90435254","GCST90475214","GCST90476007"))]<-"Cardiovascular"
dat$group[which(dat$'STUDY ACCESSION' %in% c("GCST004988","GCST90274714","GCST006464","GCST004748","GCST90018921","GCST90129505"))]<-"Cancer"
dat$group[which(dat$'STUDY ACCESSION' %in% c("GCST90027161","GCST005523",
"GCST90044763","GCST90018847","GCST005531","GCST90061440","GCST004030","GCST002318","GCST003156","GCST003566",
"GCST90014023","GCST90018926","GCST005529","GCST005527",
"GCST90132223","GCST011096","GCST90044158","GCST90472771","GCST90480502","GCST003566","GCST90013445","GCST90029017"))]<-"Immune Mediated"
dat$group[which(dat$'STUDY ACCESSION' %in% c("GCST90027158","GCST90018959","GCST90018947","GCST90018926","GCST90165267","GCST90029070"))]<-"Other"

dat1<-dat[,c("study_accession","disease_trait","group","MAPPED_TRAIT")]


# create a similar map for the interval data:
dat2<-fread("/path/to/ibdgwas/IIBDGC/resources/gwas_summary_statistics/Akbari_2023_supplementary_data_2.txt")

dat2$study_accession<-dat2$user_friendly
# replace some special characters in the name:
dat2$study_accession<-gsub("\\(","_",dat2$study_accession)
dat2$study_accession<-gsub("\\)","_",dat2$study_accession)
dat2$study_accession<-gsub("\\(=","_",dat2$study_accession)
dat2$study_accession<-gsub("-","_",dat2$study_accession)
dat2$study_accession[which(dat2$study_accession=="DELTA_HGB")]<-"Delta_HGB"

dat2$disease_trait<-dat2$user_friendly
dat2$MAPPED_TRAIT<-dat2$'Long name'
dat2$group<-"Blood cell morphology"

dat<-rbind(dat1,dat2[,c("study_accession","disease_trait","group","MAPPED_TRAIT")])
rm(dat1,dat2)

# combine all
all<-merge(all,dat,by.x="p2",by.y="study_accession",all.x=T)
rm(dat)


# subgroups (same as forrest plots):
all$group[grep("levels",all$disease_trait)]<-"Metabolic biomarkers - Fluid balance"
all$group[grep("Glycoprotein acetylation|C-reactive",all$disease_trait)]<-"Metabolic biomarkers - Inflammation"
all$group[grep("cholesterol|VLDL particles|IDL particles|LDL particles|HDL particles",all$disease_trait)]<-"Metabolic biomarkers - Cholesterol"
all$group[grep("Cholesterol",all$disease_trait)]<-"Metabolic biomarkers - Cholesterol"
all$group[grep("Cholesteryl",all$disease_trait)]<-"Metabolic biomarkers - Cholesterol"
all$group[grep("Triglyceride",all$disease_trait)]<-"Metabolic biomarkers - Lipids"
all$group[grep("Total lipid|diacylglycerol",all$disease_trait)]<-"Metabolic biomarkers - Lipids"
all$group[grep("Phospholipid",all$disease_trait)]<-"Metabolic biomarkers - Lipids"
all$group[grep("phosphoglycerides",all$disease_trait)]<-"Metabolic biomarkers - Lipids"
all$group[grep("fatty|unsaturation|docosahexaenoic|linoleic",all$disease_trait)]<-"Metabolic biomarkers - Fatty acids"
all$group[grep("Citrate|Glucose|Glycerol|Lactate|Pyruvate",all$disease_trait)]<-"Metabolic biomarkers - Glycolysis related metabolites"
all$group[grep("Alanine|Glutamine|Glycine|Histidine|Isoleucine|Leucine|Phenylalanine|Tyrosine|Valine",all$disease_trait)]<-"Metabolic biomarkers - Amino acids"
all$group[grep("apolipoprotein|Apolipo",all$disease_trait)]<-"Metabolic biomarkers - Apolipoproteins"
all$group[grep("INTERVAL",all$p2)]<-"Blood cell morphology"
all$group[which(is.na(all$group) | all$group=="")]<-"Unassigned"

all$rg<-as.numeric(all$rg)
all$se<-as.numeric(all$se)
all$p<-as.numeric(all$p)


#################################

all<-all[!grepl("hm3",all$p1),]
all<-all[!grepl("_metabolic_biomarkers_test_gc",all$file),]
all<-all[which(!all$p2 %in% c("cd","uc","ibd")),]

# significance (same definitions as forrest plots):
all$qval<-qvalue(all$p)$qvalues

all$pheno<-factor(toupper(all$p1),levels=c("CD","IBD","UC"))
table(all$pheno)

# label: * qval<0.01 (same threshold used to colour the forrest plots)
all$signif_label<-""
all$signif_label[which(all$qval<0.01)]<-"*"

# trait labels: use the long name for INTERVAL traits and shorten CHIP
all$disease_trait<-as.character(all$disease_trait)
all$disease_trait[which(all$disease_trait=="Clonal haematopoiesis of indeterminate potential (with or without mosaic chromosomal alteration)")]<-"Clonal haematopoiesis"
all$disease_trait[grep("INTERVAL",all$p2)]<-all$MAPPED_TRAIT[grep("INTERVAL",all$p2)]

# make labels unique when different studies share the same trait name
trait_ids<-unique(all[,c("p2","disease_trait")])
dups<-trait_ids$disease_trait[duplicated(trait_ids$disease_trait)]
all$trait_label<-all$disease_trait
all$trait_label[which(all$disease_trait %in% dups)]<-paste0(all$disease_trait[which(all$disease_trait %in% dups)]," (",all$p2[which(all$disease_trait %in% dups)],")")
all$trait_label<-factor(all$trait_label,levels=rev(sort(unique(all$trait_label))))
rm(trait_ids,dups)

# symmetric colour scale across all heatmaps
rg_lim<-ceiling(max(abs(all$rg),na.rm=T)*10)/10
rg_lim


plot_rg_heatmap<-function(df) {
    ggplot(df, aes(x = pheno, y = trait_label, fill = rg)) +
        geom_tile(color = "white", lwd = 0.5, linetype = 1) +
        geom_text(aes(label = signif_label), color = "black", size = 3, vjust = 0.75) +
        facet_grid(group ~ ., scales = "free_y", space = "free_y") +
        scale_fill_gradient2(low = "#075AFF", mid = "white", high = "#FF0000",
                             midpoint = 0, limits = c(-rg_lim,rg_lim), name = "rg") +
        scale_x_discrete(position = "top", expand = c(0,0)) +
        scale_y_discrete(expand = c(0,0)) +
        theme_minimal() +
        theme(axis.title.x = element_blank(), axis.title.y = element_blank(),
              panel.grid = element_blank(),
              # grey boxes around each group label and a border around each group (as in the forrest plots)
              strip.background = element_rect(fill = "grey85", colour = "grey50", linewidth = 0.3),
              strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", margin = margin(2,4,2,4)),
              panel.border = element_rect(fill = NA, colour = "grey50", linewidth = 0.3),
              panel.background = element_rect(fill = "grey92", colour = NA),
              panel.spacing.y = unit(3,"mm")) +
        labs(caption = "* q-value < 0.01")
}

save_heatmap<-function(p, df, file_name) {
    ggsave(
      paste0(path_out,file_name),
      p,
      width = 220,
      height = (length(unique(df$trait_label))*3.5)+(length(unique(df$group))*4)+25,
      dpi = 400,
      units = c("mm"),
      limitsize = F
    )
}


#######################################
# all traits:

# p<-plot_rg_heatmap(all)
# save_heatmap(p, all, "Supplementary_Figure_genetic_correlation_heatmap_all_traits.pdf")


#######################################
# only traits significant (qval<0.01) with at least one of CD, IBD or UC:

signif<-unique(as.character(all$trait_label[which(all$qval<0.01)]))
tmp<-all[which(all$trait_label %in% signif),]
tmp$trait_label<-droplevels(tmp$trait_label)

dim(tmp[!duplicated(tmp$trait_label),])

p<-plot_rg_heatmap(tmp)
save_heatmap(p, tmp, "Supplementary_Figure_genetic_correlation_heatmap_qval_significant_traits.pdf")
rm(tmp)


# #######################################
# # one heatmap per group:

# for (g in sort(unique(all$group))) {

#     tmp<-all[which(all$group==g),]
#     tmp$trait_label<-droplevels(tmp$trait_label)

#     p<-plot_rg_heatmap(tmp)
#     save_heatmap(p, tmp, paste0("Supplementary_Figure_genetic_correlation_heatmap_",gsub("[^A-Za-z0-9]+","_",g),".pdf"))
#     rm(tmp,p)
# }

q("no")
