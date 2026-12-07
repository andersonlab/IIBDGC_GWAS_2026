# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# add the closest protein-coding gene to each independent signal

# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=10000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(rtracklayer)
library(GenomicRanges)

rm(list=ls())
path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# when no protein-coding gene overlaps the region window, fall back to the nearest TSS
# anywhere on the chromosome instead of leaving closest_gene as NA. Set to FALSE to
# reproduce the previous behaviour exactly.
fill_closest_gene_outside_region<-TRUE

# LOAD THE INDEPENDENT SIGNALS - see /path/to/user/git/IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_41_consolidate_independent_signals_noFM.R
all<-fread(paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_pheno.tsv.gz",sep=""))
all<-as.data.frame(all)
dim(all)
# [1] 619 173

stopifnot(all(c("MarkerName","chr","pos","updated_region") %in% colnames(all)))

# updated_region is "<chr>_<start>_<end>". Split on "_" rather than stripping with a
# [0-9]{1,2} regex, which silently fails on chrX / chrY regions.
reg_parts<-tstrsplit(all$updated_region,"_",fixed=TRUE)
stopifnot(length(reg_parts)==3)
all$min<-as.numeric(reg_parts[[2]])
all$max<-as.numeric(reg_parts[[3]])
stopifnot(!any(is.na(all$min)), !any(is.na(all$max)), all(all$max>=all$min))

# the chromosome in updated_region must agree with the chr column
all$chr<-gsub("^chr","",as.character(all$chr))
stopifnot(identical(gsub("^chr","",reg_parts[[1]]),all$chr))

# the index variant should sit inside its own region window - report rather than stop,
# the assignment below does not depend on it
sum(all$pos<all$min | all$pos>all$max)

all$genes_coding<-NA
all$closest_gene<-NA
all$closest_gene_source<-NA

# import only gene/exon records and the three columns used below - the full GTF with all
# attributes is several GB
gtf<-rtracklayer::import(paste(path_gwas,'post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz',sep=""),
                         format="gtf",feature.type=c("gene","exon"),colnames=c("type","gene_type","gene_name"))

# Keep gene-level and exon-level protein-coding records separately. Filtering on
# type/gene_type up front matters: the previous version de-duplicated on gene_name
# across *all* feature types before selecting protein_coding, so the start/end used
# for the TSS came from whichever GTF record happened to come first for that gene.
genes<-gtf[gtf$type=="gene" & gtf$gene_type=="protein_coding"]
exons<-gtf[gtf$type=="exon" & gtf$gene_type=="protein_coding"]
rm(gtf)
invisible(gc())

length(genes)
length(exons)

# strand-aware TSS: start for "+", end for "-"
gene_tss<-start(resize(genes,width=1,fix="start"))

# Interval joins are done with data.table::foverlaps rather than GenomicRanges::findOverlaps:
# in the iibdgc_postprocess env IRanges and S4Vectors are mismatched (the anyMissing()
# deprecation warnings), and findOverlaps dies with "build_NCList: memory allocation failed".
# g keeps the original GTF order, so ties and "first record per gene_name" behave as before.
genes_dt<-data.table(chr=as.character(seqnames(genes)),start=start(genes),end=end(genes),
                     gene_name=genes$gene_name,tss=gene_tss,g=seq_along(genes))
exons_dt<-data.table(chr=as.character(seqnames(exons)),start=start(exons),end=end(exons),
                     gene_name=exons$gene_name,g=seq_along(exons))
setkey(genes_dt,chr,start,end)
setkey(exons_dt,chr,start,end)

reg_dt<-data.table(chr=paste("chr",all$chr,sep=""),start=as.integer(all$min),end=as.integer(all$max),row_i=seq_len(nrow(all)))
var_dt<-data.table(chr=paste("chr",all$chr,sep=""),start=as.integer(all$pos),end=as.integer(all$pos),row_i=seq_len(nrow(all)))

# every signal must be on a contig present in the GTF
stopifnot(all(reg_dt$chr %in% genes_dt$chr))


### 1. protein-coding genes overlapping the region window, and the nearest TSS among them
### (replaces the per-row scan of the whole GTF data.frame)

ov<-foverlaps(reg_dt,genes_dt,type="any",nomatch=NULL)[,.(row_i,g,gene_name,tss)]
setorder(ov,row_i,g)
# keep the first record per gene_name within a region, as before
ov<-unique(ov,by=c("row_i","gene_name"))
ov[,dist:=abs(tss-all$pos[row_i])]

coding<-ov[,.(genes_coding=paste(gene_name,collapse="|")),by=row_i]
all$genes_coding[coding$row_i]<-coding$genes_coding
all$genes_coding[is.na(all$genes_coding)]<-""

nearest_in_region<-ov[ov[,.I[dist==min(dist)],by=row_i]$V1][,.(gene=paste(gene_name,collapse="|")),by=row_i]


### 2. protein-coding exons containing the index variant - these take priority

ex<-foverlaps(var_dt,exons_dt,type="any",nomatch=NULL)[,.(row_i,g,gene_name)]
setorder(ex,row_i,g)
ex<-unique(ex,by=c("row_i","gene_name"))
in_exon<-ex[,.(gene=paste(gene_name,collapse="|")),by=row_i]


### 3. assign, keeping the original priority: exon hit > nearest TSS in region

all$closest_gene[nearest_in_region$row_i]<-nearest_in_region$gene
all$closest_gene_source[nearest_in_region$row_i]<-"nearest_tss_in_region"

all$closest_gene[in_exon$row_i]<-in_exon$gene
all$closest_gene_source[in_exon$row_i]<-"in_exon"


### 4. signals with no protein-coding gene in the window: nearest TSS on the chromosome

idx<-which(is.na(all$closest_gene))
length(idx)

if(fill_closest_gene_outside_region & length(idx)>0) {
  nn<-merge(var_dt[idx,.(row_i,chr,pos=start)],genes_dt[,.(chr,g,gene_name,tss)],by="chr",allow.cartesian=TRUE)
  nn[,dist:=abs(tss-pos)]
  nn<-nn[nn[,.I[dist==min(dist)],by=row_i]$V1]
  setorder(nn,row_i,g)
  nn<-unique(nn,by=c("row_i","gene_name"))
  nn<-nn[,.(gene=paste(gene_name,collapse="|")),by=row_i]
  all$closest_gene[nn$row_i]<-nn$gene
  all$closest_gene_source[nn$row_i]<-"nearest_tss_outside_region"
}

table(all$closest_gene_source,useNA="ifany")
sum(is.na(all$closest_gene))
#                    in_exon      nearest_tss_in_region 
#                         91                        527 
# nearest_tss_outside_region 
#                          1 

fwrite(all[,c("MarkerName","closest_gene")],paste(path_gwas,"post_imputation/2022/analysis/final_tables/list_tier_2_unsupervised_conditional_frequency_with_old_data_with_new_class_signal_no_fm_signals_with_multiancestry_signals_final_join_model_with_closest_gene.tsv.gz",sep=""),col.names=T,row.names=F,quote=F,sep="\t")

q("no")
