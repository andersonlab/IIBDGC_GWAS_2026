# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# add genes in region to the region file:

# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=8000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

library(data.table)
library(rtracklayer)

rm(list=ls())
path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# import only gene records and the columns used below - the full GTF with all attributes
# is several GB
gtf<-rtracklayer::import(paste(path_gwas,'post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz',sep=""),
                         format="gtf",feature.type="gene",colnames=c("type","gene_type","gene_name"))

# Filter to protein-coding gene records up front. The previous version de-duplicated on
# gene_name across all feature types before selecting protein_coding, so a protein-coding
# gene was dropped whenever a non-coding record with the same name came first.
# g keeps the GTF order, so genes are listed in the same order as before.
genes_dt<-data.table(chr=as.character(seqnames(gtf)),start=start(gtf),end=end(gtf),
                     gene_name=gtf$gene_name,gene_type=gtf$gene_type,g=seq_along(gtf))
rm(gtf)
invisible(gc())
genes_dt<-genes_dt[gene_type=="protein_coding"]
setkey(genes_dt,chr,start,end)
nrow(genes_dt)

reg_raw<-fread(paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_regions_420_cojo_supervised_plus_unsupervised.tsv.gz",sep=""))
reg_raw<-as.data.frame(reg_raw)
dim(reg_raw)

# Add the protein-coding genes overlapping each region (optionally widened by flank bp
# on each side). Interval overlap uses data.table::foverlaps rather than
# GenomicRanges::findOverlaps, which fails in the iibdgc_postprocess env with
# "build_NCList: memory allocation failed" (IRanges / S4Vectors version mismatch).
add_genes_in_region<-function(reg,flank=0) {

  # updated_region is "<chr>_<start>_<end>". Split on "_" rather than stripping with a
  # [0-9]{1,2} regex, which silently fails on chrX regions (e.g. X_616740_2923444).
  reg_parts<-tstrsplit(reg$updated_region,"_",fixed=TRUE)
  stopifnot(length(reg_parts)==3)
  reg$chr<-reg_parts[[1]]
  reg$min<-as.numeric(reg_parts[[2]])
  reg$max<-as.numeric(reg_parts[[3]])
  stopifnot(!any(is.na(reg$min)), !any(is.na(reg$max)), all(reg$max>=reg$min))

  reg$min<-pmax(reg$min-flank,0)
  reg$max<-reg$max+flank

  reg_dt<-data.table(chr=paste("chr",reg$chr,sep=""),start=as.integer(reg$min),end=as.integer(reg$max),row_i=seq_len(nrow(reg)))
  stopifnot(all(reg_dt$chr %in% genes_dt$chr))

  ov<-foverlaps(reg_dt,genes_dt,type="any",nomatch=NULL)[,.(row_i,g,gene_name)]
  setorder(ov,row_i,g)
  ov<-unique(ov,by=c("row_i","gene_name"))
  coding<-ov[,.(genes_coding=paste(gene_name,collapse="|")),by=row_i]

  reg$genes_coding<-""
  reg$genes_coding[coding$row_i]<-coding$genes_coding
  # not filled in this step - kept so the output has the same columns as before
  reg$closest_gene<-NA

  reg
}

reg<-add_genes_in_region(reg_raw)
sum(reg$genes_coding=="")
length(unlist(strsplit(reg$genes_coding,"\\|")))

fwrite(reg,paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_regions_420_cojo_supervised_plus_unsupervised_with_gene_names.tsv.gz",sep=""),col.names=T,row.names=F,quote=F,sep="\t")


#### expanded + 500Kb to account for eQTL range:

reg<-add_genes_in_region(reg_raw,flank=500000)
sum(reg$genes_coding=="")
length(unlist(strsplit(reg$genes_coding,"\\|")))

fwrite(reg,paste(path_gwas,"post_imputation/2022/analysis/metaanalysis/forward_regression/list_regions_420_cojo_supervised_plus_unsupervised_with_gene_names_expanded.tsv.gz",sep=""),col.names=T,row.names=F,quote=F,sep="\t")

q("no")
