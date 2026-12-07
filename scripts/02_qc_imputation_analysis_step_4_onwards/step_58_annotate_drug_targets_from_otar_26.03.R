# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
##########################################################################
### ANNOTATE DRUG TARGETS (OPEN TARGETS 26.03)
###
### 1. Add OTAR therapy-group evidence, protein-complex drugs and Gene GPS
###    (Ron) to the effector gene list.
### 2. Explore drugs targeting effector genes in OTAR clinical data:
###    - drug-target pairs with an IBD indication, and enrichment of
###      effector genes among phase 3/4 pairs
###    - drugs without an IBD indication, and whether their mechanism of
###      action is concordant with the direction of effect from our
###      analyses (coloc/GSMR)
###
### Files uploaded by Kyle:
###
### Retrieve OTAR data (run in shell) - v25.12 (previous release):
###   cd /path/to/ibdgwas/IIBDGC/resources/otar/v25.12/
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/25.12/output/known_drug . # deprecated in favour of clinical_report
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/25.12/output/drug_mechanism_of_action .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/25.12/output/drug_molecule .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/25.12/output/openfda_significant_adverse_drug_reactions .
###
### Retrieve OTAR data (run in shell) - v26.03 (used here):
###   cd /path/to/ibdgwas/IIBDGC/resources/otar/26.03/
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/disease .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/clinical_report .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/drug_mechanism_of_action .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/drug_molecule .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/openfda_significant_adverse_drug_reactions .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/drug_warning .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/clinical_target .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/clinical_indication .
###   rsync -rpltvz --delete rsync.ebi.ac.uk::pub/databases/opentargets/platform/26.03/output/association_by_datasource_direct . # also used in step_53
###
### Shell setup (run before launching R):
###
###   # singularity exec iibdgc_postprocess_10_singularity.sif
###   MEM=8000
###   bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -q cpu-interactive -G your_hpc_group R
###
##########################################################################

library(data.table)
library(arrow)
library(rtracklayer)
library(tidyr)

rm(list = ls())

path        <- "/path/to/ibdgwas/IIBDGC/"
path_tables <- paste0(path, "post_imputation/2022/analysis/final_tables/")
path_otar   <- paste0(path, "resources/otar/26.03/")

# Read all parquet files in a directory
read_parquet_dir <- function(dir_path) {
    files <- list.files(dir_path)
    files <- files[files != "_SUCCESS"]
    rbindlist(lapply(files, function(f) read_parquet(file.path(dir_path, f))))
}

# -------------------------------------------------------------------------
# 1.- Effector genes + OTAR therapy groups, protein-complex drugs and GPS
# -------------------------------------------------------------------------
# Effector genes, written in step_57
list_genes <- fread(paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic.tsv.gz"))
dim(list_genes)
# [1] 714  28   (2026-12-02 run; 2026-12-01 rule A: 715; was 673 x 28)

otar <- fread(paste0(path_tables, "TherapyGroupGeneList_OTAR.csv"))
otar <- otar[otar$gene %in% list_genes$list_genes]
dim(otar)
# [1] 67 16; no duplicated genes   (2026-12-02 run; 2026-12-01 rule A: 68; was 61)

list_genes <- merge(list_genes, otar, by.x = "list_genes", by.y = "gene", all.x = TRUE)
dim(list_genes)
# [1] 714  43   (2026-12-02 run; 2026-12-01 rule A: 715; was 671 x 43)

# Link additional drugs via protein complexes (step_56)
prc <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_human_protein_complexes_corum.txt.gz")
table(prc$n_ibd_genes_complex)
#    0    1    2    3    4 
# 4651  673  102    5    1   (2026-12-02 run; 2026-12-01 rule A: 4647 677 102 5 1; was 4666 665 96 4 1)

lgprc <- fread(paste0(path_tables, "protein_complexes_ibd_genes_corum.txt.gz"))

# All complexes each IBD gene belongs to (with or without a drug)
lgprc_all <- unique(lgprc[lgprc$protein_complex %in% prc$protein_complex & lgprc$ibd_gene == 1,
                          c("list_genes", "protein_complex")])
lgprc_all <- lgprc_all[, .(protein_complex_all = paste(protein_complex, collapse = "|")), by = list_genes]

list_genes <- merge(list_genes, lgprc_all, by = "list_genes", all.x = TRUE)
list_genes[is.na(protein_complex_all), protein_complex_all := ""]

# Only complexes with a listed drug (protein_complex_with_drug and
# protein_complex_drug are aligned: the i-th complex goes with the i-th drug entry)
lgprc <- lgprc[lgprc$protein_complex %in% prc$protein_complex & lgprc$ibd_gene == 1 &
               !is.na(lgprc$protein_complex_drug) & lgprc$protein_complex_drug != ""]
lgprc <- unique(lgprc)
dim(lgprc)
# [1] 331   7   (2026-12-02 run; 2026-12-01 rule A: 335; was 325)
# lgprc <- lgprc[lgprc$n_genes_complex < 5]
# dim(lgprc)
# # [1] 260   7

lgprc_agg <- lgprc[, .(
    protein_complex_with_drug = paste(protein_complex,      collapse = "|"),
    protein_complex_drug      = paste(protein_complex_drug, collapse = "|")
), by = list_genes]

list_genes <- merge(list_genes, lgprc_agg, by = "list_genes", all.x = TRUE)
list_genes[is.na(protein_complex_with_drug), protein_complex_with_drug := ""]
list_genes[is.na(protein_complex_drug),      protein_complex_drug      := ""]

# e.g. SMAD3: 37 complexes in total, 4 with a listed drug
list_genes[list_genes == "SMAD3", .(protein_complex_all, protein_complex_with_drug, protein_complex_drug)]

# Gene GPS by Ron: one column per phecode for GPS and GPS_DOE
gps <- fread(paste0(path_tables, "IBD_Gene_GPS_machine_readable.csv"))
gps <- gps[gps$Phecode != "-99" & gps$Phecode != ""]

gps_wide <- merge(
    dcast(gps, genes ~ paste0("gps_",     Phecode), value.var = "GPS"),
    dcast(gps, genes ~ paste0("gps_doe_", Phecode), value.var = "GPS_DOE"),
    by = "genes")

list_genes <- merge(list_genes, gps_wide, by.x = "list_genes", by.y = "genes", all.x = TRUE)

fwrite(list_genes, paste0(path_tables, "list_effector_genes_coloc_mr_exonic_with_coloc_rank1_noFM_with_otar_evidence_with_coloc_mr_direction_with_ligand_receptor_with_protein_complexes_with_monogenic_with_gps.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

list_genes <- as.data.frame(list_genes)

# Effector genes with direct evidence (coloc rank 1, exonic or MR)
core_genes <- list_genes$list_genes[which(list_genes$coloc_rank1 == 1 | list_genes$exonic == 1 | list_genes$mr == 1)]

# Direction of effect per gene, combining coloc and GSMR (step_54).
# Genes where the sources disagree get "opposite;same".
gene_dirs <- strsplit(paste(list_genes$direction_effect_colocalization, list_genes$direction_effect_gsmr, sep = ";"), ";")
list_genes$direction_ibd <- vapply(gene_dirs, function(d) {
    d <- sort(unique(d[d %in% c("opposite", "same")]))
    if (length(d) == 0) NA_character_ else paste(d, collapse = ";")
}, character(1))
table(list_genes$direction_ibd, useNA = "ifany")
    #  opposite opposite;same          same          <NA> 
    #       321            74           286            33   (2026-12-02 run; 2026-12-01 rule A: 314 / 88 / 280 / 33; was 300 / 78 / 262 / 31)


##########################################################################
### 2.- EXPLORE DIRECTION SUPPORT FROM OTAR
##########################################################################

# -------------------------------------------------------------------------
# IBD disease IDs
# -------------------------------------------------------------------------
disease <- read_parquet(file.path(path_otar, "disease/disease.parquet"))

map_disease_ids <- disease[grep("bowel disease|Crohn|ulcerative colitis|crohn", disease$name), c("name", "id")]
dim(map_disease_ids)
# [1] 28  2

sort(unique(map_disease_ids$name))
#  [1] "Autosomal recessive early-onset inflammatory bowel disease"
#  [2] "Crohn disease of the esophagus"
#  [3] "Crohn ileitis"
#  [4] "Crohn jejunitis"
#  [5] "Crohn jejunoileitis"
#  [6] "Crohn's colitis"
#  [7] "Crohn's disease"
#  [8] "gastroduodenal Crohn disease"
#  [9] "IL10-related early-onset inflammatory bowel disease"
# [10] "inflammatory bowel disease"
# [11] "inflammatory bowel disease (infantile ulcerative colitis) 31, autosomal recessive"
# [12] "inflammatory bowel disease 1"
# [13] "inflammatory bowel disease 10"
# [14] "inflammatory bowel disease 13"
# [15] "inflammatory bowel disease 14"
# [16] "inflammatory bowel disease 17"
# [17] "inflammatory bowel disease 19"
# [18] "inflammatory bowel disease 25"
# [19] "inflammatory bowel disease 29"
# [20] "inflammatory bowel disease 30"
# [21] "inflammatory bowel disease 5"
# [22] "inflammatory bowel disease, immunodeficiency, and encephalopathy"
# [23] "inflammatory skin and bowel disease, neonatal, 2"
# [24] "neonatal inflammatory skin and bowel disease"
# [25] "oral Crohn's disease"
# [26] "perianal Crohn's disease"
# [27] "small bowel Crohn's disease"
# [28] "ulcerative colitis"

# -------------------------------------------------------------------------
# Parent compounds: salt forms (e.g. TOFACITINIB CITRATE, BALSALAZIDE
# DISODIUM) have their own ChEMBL IDs. Map every drug ID to its parent so a
# compound is counted once, and so salts of IBD drugs are not taken as
# drugs never tested in IBD. Counts below predate this mapping.
# -------------------------------------------------------------------------
dm <- read_parquet_dir(file.path(path_otar, "drug_molecule"))
if ("parentId" %in% colnames(dm)) {
    parent_map <- unique(as.data.frame(dm)[!is.na(dm$parentId), c("id", "parentId")])
} else {
    stopifnot("childChemblIds" %in% colnames(dm))
    parent_map <- as.data.frame(tidyr::unnest(as.data.frame(dm)[, c("id", "childChemblIds")], childChemblIds))
    parent_map <- unique(data.frame(id = parent_map$childChemblIds, parentId = parent_map$id))
}
stopifnot(!anyDuplicated(parent_map$id))
dim(parent_map)

to_parent <- function(ids) {
    p <- parent_map$parentId[match(ids, parent_map$id)]
    ifelse(is.na(p), ids, p)
}

drug_name <- function(ids) dm$name[match(ids, dm$id)]

# -------------------------------------------------------------------------
# Clinical target: drug -> target pairs
# -------------------------------------------------------------------------
ct <- read_parquet_dir(file.path(path_otar, "clinical_target"))
ct$drugId <- to_parent(ct$drugId)
colnames(ct)
# [1] "id"                "drugId"            "targetId"
# [4] "diseases"          "clinicalReportIds" "maxClinicalStage"

drugs <- unique(as.data.frame(ct)[, c("drugId", "targetId")])
rm(ct)

# -------------------------------------------------------------------------
# OpenFDA significant adverse drug reactions
# -------------------------------------------------------------------------
ae <- read_parquet_dir(file.path(path_otar, "openfda_significant_adverse_drug_reactions"))
ae$chembl_id <- to_parent(ae$chembl_id)

table(ae$event[grep("colitis", ae$event)])

# Immune-mediated colitis events
colitis_events <- "autoimmune colitis|immune-mediated enterocolitis|eosinophilic colitis|neutropenic colitis"
unique(ae$event[grepl(colitis_events, ae$event)])
# [1] "neutropenic colitis" "immune-mediated enterocolitis" "autoimmune colitis" "eosinophilic colitis"   (2026-12-01 log)

drugs$adverse_event         <- as.integer(drugs$drugId %in% ae$chembl_id)
drugs$adverse_event_colitis <- as.integer(drugs$drugId %in% ae$chembl_id[grepl(colitis_events, ae$event)])

table(drugs$adverse_event, drugs$adverse_event_colitis)
#        0    1
#   0 6137    0
#   1 5060  101

dim(drugs)
# [1] 11298     4

# -------------------------------------------------------------------------
# Map Ensembl IDs to gene symbols (autosomal protein-coding, GENCODE v44)
# -------------------------------------------------------------------------
gtf  <- import(paste0(path, "post_imputation/2022/analysis/metaanalysis/annotation/gencode.v44.annotation.gtf.gz"))
gene <- as.data.frame(gtf)
gene <- gene[!gene$seqnames %in% c("chrX", "chrY", "chrM") &
             gene$type == "exon" & gene$gene_type == "protein_coding", ]
gene <- unique(gene[, c("gene_name", "gene_id")])
gene$targetId <- gsub("\\.[0-9]*$", "", gene$gene_id)

# -------------------------------------------------------------------------
# Clinical report (exploratory; not used below)
# -------------------------------------------------------------------------
cr <- read_parquet_dir(file.path(path_otar, "clinical_report"))
colnames(cr)
#  [1] "id"                        "clinicalStage"
#  [3] "type"                      "source"
#  [5] "drugs"                     "trialDescription"
#  [7] "countries"                 "phaseFromSource"
#  [9] "trialOfficialTitle"        "diseases"
# [11] "trialNumberOfArms"         "hasExpertReview"
# [13] "trialOverallStatus"        "year"
# [15] "trialStopReasonCategories" "trialLiterature"
# [17] "sideEffects"               "trialPhase"
# [19] "trialWhyStopped"           "url"
# [21] "trialStudyType"            "qualityControls"
# [23] "trialPrimaryPurpose"       "trialStartDate"
# [25] "title"

table(cr$trialOverallStatus)
#     ACTIVE_NOT_RECRUITING    APPROVED_FOR_MARKETING                 AVAILABLE
#                      9139                       203                       218
#                 COMPLETED   ENROLLING_BY_INVITATION       NO_LONGER_AVAILABLE
#                    128409                       892                       457
#        NOT_YET_RECRUITING                RECRUITING                 SUSPENDED
#                      7995                     22384                       682
# TEMPORARILY_NOT_AVAILABLE                TERMINATED                   UNKNOWN
#                        23                     19674                     28175
#                 WITHDRAWN
#                      8034

# Side effects reported per trial, with the trial drugs
cr_tox <- cr[!is.na(cr$sideEffects), c("id", "sideEffects")]
cr_tox <- as.data.frame(tidyr::unnest(cr_tox, sideEffects))
dim(cr_tox)
# [1] 4904    3   (2026-12-01 log)
cr_drug <- as.data.frame(tidyr::unnest(as.data.frame(cr[, c("id", "drugs")]), drugs))
cr_tox  <- merge(cr_tox, cr_drug, by = "id", all.x = TRUE)
dim(cr_tox)
# [1] 4904    5
rm(cr_drug)

# -------------------------------------------------------------------------
# Clinical indication: drug -> disease, linked to targets and gene symbols
# -------------------------------------------------------------------------
ci <- read_parquet_dir(file.path(path_otar, "clinical_indication"))
ci <- tidyr::unnest_longer(as.data.frame(ci), clinicalReportIds)
ci$drugId <- to_parent(ci$drugId)
ci <- unique(ci)
dim(ci)
# [1] 228632      5

ci <- merge(ci, drugs, by = "drugId", all.x = TRUE)
dim(ci)
# [1] 665021      8   (2026-12-01 log; was 662829)

ci <- merge(ci, gene[, c("gene_name", "targetId")], by = "targetId", all.x = TRUE)
dim(ci)
# [1] 665021      9   (was 662829)

# -------------------------------------------------------------------------
# Drug-target pairs with an IBD indication
# -------------------------------------------------------------------------
ibd <- ci[which(ci$diseaseId %in% map_disease_ids$id), ]
dim(ibd)
# [1] 3342    9

length(unique(na.omit(ibd$targetId)))
# [1] 229 - uniq genes

length(unique(ibd$drugId))
# [1] 273 - uniq drugs

ibd$pair <- paste(ibd$drugId, ibd$targetId, sep = "_")
length(unique(ibd$pair[!is.na(ibd$targetId)]))
# [1] 346 - uniq pairs drug-target

table(ibd$maxClinicalStage)
    #  APPROVAL EARLY_PHASE_1       PHASE_1     PHASE_1_2       PHASE_2 
    #      1908            27            77            43           546 
    # PHASE_2_3       PHASE_3   PREAPPROVAL   PRECLINICAL       UNKNOWN 
    #        98           595             1            11            36 

ibd$maxClinicalStage_rec <- fcase(
    ibd$maxClinicalStage == "APPROVAL",                        4L,
    ibd$maxClinicalStage %in% c("PHASE_3", "PHASE_2_3"),       3L,
    ibd$maxClinicalStage %in% c("PHASE_2", "PHASE_1_2"),       2L,
    ibd$maxClinicalStage %in% c("PHASE_1", "EARLY_PHASE_1"),   1L,
    default = NA_integer_)

table(ibd$maxClinicalStage_rec, useNA = "ifany")
#    1    2    3    4 <NA> 
#  104  589  693 1908   48 

# One row per drug-target pair, keeping the highest phase. Pairs whose target
# is not an autosomal protein-coding gene (no gene_name, incl. drugs without
# an annotated target) are dropped: they can never be effector genes, so they
# would always count as unsupported. Outputs below were run with the earlier
# !is.na(targetId) filter (365 pairs, 21 of them with no gene_name)
ibd_pairs <- ibd[!is.na(ibd$maxClinicalStage_rec) & !is.na(ibd$gene_name), c("drugId", "gene_name", "targetId", "pair", "maxClinicalStage_rec")]
ibd_pairs <- ibd_pairs[order(ibd_pairs$maxClinicalStage_rec, decreasing = TRUE), ]
ibd_pairs <- ibd_pairs[!duplicated(ibd_pairs$pair), ]
ibd_pairs$drug_name <- drug_name(ibd_pairs$drugId)

table(ibd_pairs$maxClinicalStage_rec)
#   1   2   3   4
#  14 196  56  55 

dim(ibd_pairs)
# [1] 321   6   (2026-12-01 log)

ibd_pairs$phase_3_4 <- as.integer(ibd_pairs$maxClinicalStage_rec >= 3)

# Any effector gene
table(ibd_pairs$gene_name %in% list_genes$list_genes)
# FALSE  TRUE 
#   283    38 

# Effector genes with direct evidence (coloc rank 1, exonic or MR)
ibd_pairs$study_support <- as.integer(ibd_pairs$gene_name %in% core_genes)
table(ibd_pairs$study_support)
#   0   1
# 284  37   (rule A; was 287 / 34)

table(ibd_pairs$phase_3_4, ibd_pairs$study_support)
#       0   1
#   0 188  22   (rule A; was 191 / 19)
#   1  96  15

# NOTE: pairs, not genes, are the unit here, so genes targeted by many
# drugs (e.g. JAK2, TYK2, PTGS2) contribute several observations
fisher.test(table(ibd_pairs$phase_3_4, ibd_pairs$study_support), alternative = "greater")

# Extend support to pairs whose target shares a CORUM complex (step_56) with
# an effector gene with direct evidence, e.g. drugs against ITGB7 via ITGA4
complex_members <- lapply(strsplit(prc$protein_complex, ";"), function(g) unique(g[g != ""]))
complex_partners_of <- function(genes, max_size = Inf) {
    keep <- vapply(complex_members, function(g) any(g %in% genes), logical(1)) & lengths(complex_members) <= max_size
    setdiff(unique(unlist(complex_members[keep])), genes)
}
core_complex_partners <- complex_partners_of(core_genes)

ibd_pairs$complex_support <- as.integer(ibd_pairs$study_support == 0 & ibd_pairs$gene_name %in% core_complex_partners)
ibd_pairs$study_complex_support <- as.integer(ibd_pairs$study_support == 1 | ibd_pairs$complex_support == 1)
# Same, counting only complexes of <= 5 subunits (2026-11-18, user: the definition used in the text; mostly direct
# physical partners). Written to the S13 source as complex_support_max5 / complex_core_genes_max5.
core_complex_partners_max5 <- complex_partners_of(core_genes, 5)
ibd_pairs$complex_support_max5 <- as.integer(ibd_pairs$study_support == 0 & ibd_pairs$gene_name %in% core_complex_partners_max5)
table(ibd_pairs$study_support, ibd_pairs$complex_support_max5)
# expected (rule A, 2026-12-01): complex_support_max5 81 (84 any size; was 84 / 87, HDAC2 and RIPK1 drop out at <= 5); study or complex <= 5: 118 pairs, 55 phase 3/4 (unchanged)
table(ibd_pairs$study_support, ibd_pairs$complex_support)
#       0   1
#   0 200  84   (rule A; was 200 / 87)
#   1  37   0   (was 34)

# Targets supported only through a complex, and their highest phase
table(ibd_pairs$gene_name[ibd_pairs$complex_support == 1], ibd_pairs$maxClinicalStage_rec[ibd_pairs$complex_support == 1])
         
#           1 2 3 4   (rule A re-run, 2026-12-01); CXCR2 and PTGER4 left (now core genes)
#   CCR5    1 0 0 0
#   ESR2    0 1 0 0
#   FKBP1A  0 0 1 0
#   GHR     0 0 1 0
#   HDAC1   0 2 0 0
#   HDAC11  0 1 0 0
#   HDAC2   0 2 0 0
#   HDAC3   0 2 0 0
#   HDAC4   0 1 0 0
#   HDAC5   0 1 0 0
#   HDAC9   0 1 0 0
#   ICAM1   0 0 1 0
#   IFNAR1  0 1 0 0
#   IFNAR2  0 1 0 0
#   IFNG    0 1 0 0
#   IGF1R   0 0 1 0
#   IL12B   1 1 1 4
#   IL23A   1 1 1 4
#   IL6     0 3 0 0
#   ITGB1   0 0 0 1
#   ITGB7   0 1 1 2
#   ITK     0 1 0 0
#   JAK1    1 3 3 1
#   JAK3    0 2 3 1
#   MADCAM1 0 0 1 0
#   MAPK14  0 3 0 0
#   MMP9    0 0 1 0
#   MTNR1B  0 1 0 0
#   PPARG   0 1 0 3
#   PRKCA   0 1 0 0
#   PRKCD   0 1 0 0
#   PRKCQ   0 1 0 0
#   PRKCZ   0 1 0 0
#   RARA    0 1 0 0
#   RBX1    0 1 1 0
#   RIPK1   0 1 0 0
#   SIRT1   1 0 0 0
#   SMAD7   0 0 1 0
#   TNF     0 0 1 4
#   VDR     0 1 2 0


# Core gene(s) each complex-supported target is linked through, and the
# number of complexes linking them
complex_links <- rbindlist(lapply(complex_members, function(g) {
    cg <- intersect(g, core_genes)
    if (length(cg) == 0) return(NULL)
    CJ(partner = setdiff(g, core_genes), core_gene = cg)
}))
complex_links <- complex_links[partner %in% ibd_pairs$gene_name[ibd_pairs$complex_support == 1],
                               .(n_complexes = .N), by = .(partner, core_gene)]
complex_links[, .(core_genes = paste(sort(core_gene), collapse = "|"), n_complexes = sum(n_complexes)), by = partner][order(partner)]

# Write the drug-target pairs (2026-11-10): source of Supplementary Table S13 (step 68, step_68_table_S13.R).
# One row per drug-target pair with an IBD indication, highest clinical stage, drug name (OTAR drug_molecule),
# direct support (core gene) and complex support with the core gene(s) the target is linked through.
pairs_out <- as.data.table(ibd_pairs)[, .(drugId, drug_name, targetId, gene_name, maxClinicalStage_rec, phase_3_4,
                                          study_support, complex_support, complex_support_max5)]
cl <- complex_links[, .(complex_core_genes = paste(sort(unique(core_gene)), collapse = "|")), by = .(gene_name = partner)]
pairs_out <- merge(pairs_out, cl, by = "gene_name", all.x = TRUE, sort = FALSE)
pairs_out[complex_support == 0, complex_core_genes := NA_character_]
# core genes linked through complexes of <= 5 subunits only (2026-11-18)
cl5 <- rbindlist(lapply(complex_members[lengths(complex_members) <= 5], function(g) {
    cg <- intersect(g, core_genes)
    if (length(cg) == 0) return(NULL)
    CJ(partner = setdiff(g, core_genes), core_gene = cg)
}))
cl5 <- cl5[, .(complex_core_genes_max5 = paste(sort(unique(core_gene)), collapse = "|")), by = .(gene_name = partner)]
pairs_out <- merge(pairs_out, cl5, by = "gene_name", all.x = TRUE, sort = FALSE)
pairs_out[complex_support_max5 == 0, complex_core_genes_max5 := NA_character_]
stopifnot(!anyDuplicated(pairs_out[, .(drugId, targetId)]), nrow(pairs_out) == nrow(ibd_pairs),
          pairs_out[complex_support == 1, all(!is.na(complex_core_genes))],
          pairs_out[complex_support_max5 == 1, all(!is.na(complex_core_genes_max5))],
          pairs_out[complex_support_max5 == 1, all(complex_support == 1)])
cat("supported (study or complex <= 5):", pairs_out[study_support == 1 | complex_support_max5 == 1, .N],
    "; phase 3/4:", pairs_out[(study_support == 1 | complex_support_max5 == 1) & phase_3_4 == 1, .N], "(expected 118; 55)\n")
setcolorder(pairs_out, c("drugId", "drug_name", "targetId", "gene_name"))
fwrite(pairs_out, paste0(path_tables, "ibd_drug_target_pairs_clinical_stage_otar_26.03.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
dim(pairs_out)
# expected [1] 321 11 (9 before complex_support_max5 / complex_core_genes_max5, 2026-11-18)
rm(pairs_out, cl, cl5)

# Direct or complex support vs unsupported
table(ibd_pairs$phase_3_4, ibd_pairs$study_complex_support)
#       0   1
#   0 144  66
#   1  56  55

fisher.test(table(ibd_pairs$phase_3_4, ibd_pairs$study_complex_support), alternative = "greater")

# Complex support only vs unsupported (direct-support pairs removed), i.e.
# does the complex link add anything on its own?
no_direct <- ibd_pairs[ibd_pairs$study_support == 0, ]
table(no_direct$phase_3_4, no_direct$complex_support)
#       0   1
#   0 144  44   (rule A; was 144 / 47)
#   1  56  40


fisher.test(table(no_direct$phase_3_4, no_direct$complex_support), alternative = "greater")

# Same tests counting each target gene once (highest phase across its drugs),
# so genes hit by many drugs do not dominate
ibd_genes <- as.data.table(ibd_pairs)[!is.na(gene_name), .(
    phase_3_4             = max(phase_3_4),
    study_support         = max(study_support),
    complex_support       = max(complex_support),
    study_complex_support = max(study_complex_support)), by = gene_name]
table(ibd_genes$phase_3_4, ibd_genes$study_complex_support)
#       0   1
#   0 116  35
#   1  38  21

fisher.test(table(ibd_genes$phase_3_4, ibd_genes$study_complex_support), alternative = "greater")

table(ibd_genes[study_support == 0]$phase_3_4, ibd_genes[study_support == 0]$complex_support)
#       0   1
#   0 116  23   (rule A; was 116 / 25)
#   1  38  17

fisher.test(table(ibd_genes[study_support == 0]$phase_3_4, ibd_genes[study_support == 0]$complex_support), alternative = "greater")


# Sensitivity: genes sharing a drug are not independent (e.g. IL12B/IL23A via
# ustekinumab, JAK1/JAK3 via tofacitinib, the HDACs via HDAC inhibitors), so
# group genes connected through shared IBD drugs and count each group once.
# A group is supported if any of its genes is, and reaches phase >= 3 if any
# of its genes does
gene_drug <- unique(as.data.table(ibd_pairs)[!is.na(gene_name), .(drugId, gene_name)])
gene_drug[, drug_group := match(gene_name, unique(gene_name))]
repeat {
    prev <- gene_drug$drug_group
    gene_drug[, drug_group := min(drug_group), by = drugId]
    gene_drug[, drug_group := min(drug_group), by = gene_name]
    if (identical(prev, gene_drug$drug_group)) break
}
ibd_genes$drug_group <- gene_drug$drug_group[match(ibd_genes$gene_name, gene_drug$gene_name)]

ibd_groups <- ibd_genes[, .(
    n_genes               = .N,
    genes                 = paste(sort(gene_name), collapse = "|"),
    phase_3_4             = max(phase_3_4),
    study_support         = max(study_support),
    complex_support       = as.integer(max(study_support) == 0 & max(complex_support) == 1),
    study_complex_support = max(study_complex_support)), by = drug_group]
nrow(ibd_groups)
table(ibd_groups$n_genes)
#  1  2  3  4  5  9 11 25 42 
# 55 13  7  4  1  1  1  1  1

# Multi-gene groups; check that no single group swallows most targets
ibd_groups[n_genes > 1][order(-n_genes), .(n_genes, phase_3_4, study_support, complex_support, genes)]

table(ibd_groups$phase_3_4, ibd_groups$study_complex_support)
#      0  1
#   0 28 20
#   1 22 14
fisher.test(table(ibd_groups$phase_3_4, ibd_groups$study_complex_support), alternative = "greater")


table(ibd_groups[study_support == 0]$phase_3_4, ibd_groups[study_support == 0]$complex_support)
#      0  1
#   0 28 11   (rule A; was 28 / 12)
#   1 22 11

fisher.test(table(ibd_groups[study_support == 0]$phase_3_4, ibd_groups[study_support == 0]$complex_support), alternative = "greater")


# Sensitivity: support anchored on all effector genes instead of the core ones
# (e.g. picks up S1PR1 via CD69, CORUM complex CD69;GNAI1;GNB1;GNG2;S1PR1).
# Same tests as above, at pair and gene level:
# - direct:         direct support vs the rest (complex-supported included)
# - direct_complex: direct or complex support vs neither
# - complex_only:   complex support vs neither, direct-support rows removed
# partners: genes linked to the anchors (default: CORUM complex partners);
# "complex" in the test names stands for this partner link
support_tests <- function(pairs, anchors, max_size = Inf, partners = complex_partners_of(anchors, max_size)) {
    pairs <- as.data.table(pairs)[, .(drugId, gene_name, phase_3_4)]
    pairs[, direct  := as.integer(gene_name %in% anchors)]
    pairs[, complex := as.integer(direct == 0 & gene_name %in% partners)]
    genes <- pairs[, .(phase_3_4 = max(phase_3_4), direct = max(direct), complex = max(complex)), by = gene_name]
    run <- function(d, unit) {
        tests <- list(direct         = d[, .(phase_3_4, supported = direct)],
                      direct_complex = d[, .(phase_3_4, supported = pmax(direct, complex))],
                      complex_only   = d[direct == 0, .(phase_3_4, supported = complex)])
        rbindlist(lapply(names(tests), function(t) {
            x  <- tests[[t]]
            # One-sided P (enrichment), plus two-sided 95% CI and P
            tab <- table(factor(x$phase_3_4, levels = 0:1), factor(x$supported, levels = 0:1))
            ft  <- fisher.test(tab, alternative = "greater")
            ft2 <- fisher.test(tab)
            data.table(unit = unit, test = t, n = nrow(x),
                       n_supported        = sum(x$supported),
                       ph34_supported     = sum(x$phase_3_4[x$supported == 1]),
                       ph34_unsupported   = sum(x$phase_3_4[x$supported == 0]),
                       odds_ratio         = unname(ft$estimate),
                       ci_low             = ft2$conf.int[1],
                       ci_high            = ft2$conf.int[2],
                       p_value            = ft$p.value,
                       p_value_two_sided  = ft2$p.value)
        }))
    }
    rbind(run(pairs, "pair"), run(genes, "gene"))
}

anchor_sets <- list(core = core_genes, all = list_genes$list_genes)
support_sens <- rbindlist(lapply(anchor_sets, function(a) support_tests(ibd_pairs, a)), idcol = "anchor_genes")
support_sens
#     anchor_genes   unit           test     n n_supported ph34_supported   (2026-12-02 run; brackets = 2026-12-01 rule A values where changed)
#           <char> <char>         <char> <int>       <int>          <int>
#  1:         core   pair         direct   321          37             15
#  2:         core   pair direct_complex   321         121             55
#  3:         core   pair   complex_only   284          84             40
#  4:         core   gene         direct   210          16              4
#  5:         core   gene direct_complex   210          56             21
#  6:         core   gene   complex_only   194          40             17
#  7:          all   pair         direct   321          38             15
#  8:          all   pair direct_complex   321         153             75   (2026-12-02 run; 2026-12-01: 155 / 76)
#  9:          all   pair   complex_only   283         115             60   (2026-12-02 run; 2026-12-01: 117 / 61)
# 10:          all   gene         direct   210          17              4
# 11:          all   gene direct_complex   210          70             29   (2026-12-02 run; 2026-12-01: 72 / 30)
# 12:          all   gene   complex_only   193          53             25   (2026-12-02 run; 2026-12-01: 55 / 26)
#     ph34_unsupported odds_ratio    ci_low  ci_high      p_value
#                <int>      <num>     <num>    <num>        <num>
#  1:               96  1.3339409 0.6135599 2.832519 2.627045e-01
#  2:               56  2.1375509 1.2983925 3.530858 1.142093e-03
#  3:               56  2.3301897 1.3297057 4.094117 1.267944e-03
#  4:               55  0.8430999 0.1899572 2.939023 7.081521e-01
#  5:               38  1.8260014 0.8965079 3.681981 5.064896e-02
#  6:               38  2.2458449 1.0125524 4.932503 2.314169e-02
#  7:               96  1.2693784 0.5869591 2.675409 3.070717e-01
#  8:               36  3.5110391 2.1113892 5.919055 1.635784e-07   (2026-12-02 run; 2026-12-01: 35 / 3.5855798 / 2.1520187 / 6.061345 / 1.093205e-07)
#  9:               36  3.9788300 2.3050295 6.956694 8.353348e-08   (2026-12-02 run; 2026-12-01: 35 / 4.0552203 / 2.3474251 / 7.101896 / 5.589177e-08)
# 10:               55  0.7729611 0.1759065 2.646948 7.575414e-01
# 11:               30  2.5806027 1.3218608 5.063574 2.258180e-03   (2026-12-02 run; 2026-12-01: 29 / 2.6710396 / 1.3717110 / 5.237014 / 1.528015e-03)
# 12:               30  3.2509968 1.5738200 6.763740 5.139794e-04   (2026-12-02 run; 2026-12-01: 29 / 3.3457125 / 1.6291105 / 6.928008 / 3.399650e-04)
#     p_value_two_sided
#                 <num>
#  1:      4.636331e-01
#  2:      1.669705e-03
#  3:      2.356614e-03
#  4:      1.000000e+00
#  5:      8.263865e-02
#  6:      3.121383e-02
#  7:      5.861453e-01
#  8:      2.108132e-07   (2026-12-02 run; 2026-12-01: 1.836272e-07)
#  9:      1.174334e-07   (2026-12-02 run; 2026-12-01: 6.929021e-08)
# 10:      7.840549e-01
# 11:      3.282316e-03   (2026-12-02 run; 2026-12-01: 2.099377e-03)
# 12:      6.462950e-04   (2026-12-02 run; 2026-12-01: 4.052090e-04)

# Targets supported (directly or via a complex) only when anchoring on all
# effector genes, with their highest phase
supported_by <- function(anchors) union(intersect(ibd_pairs$gene_name, anchors),
                                        intersect(ibd_pairs$gene_name, complex_partners_of(anchors)))
extra_genes <- setdiff(supported_by(anchor_sets$all), supported_by(anchor_sets$core))
table(ibd_pairs$gene_name[ibd_pairs$gene_name %in% extra_genes], ibd_pairs$maxClinicalStage_rec[ibd_pairs$gene_name %in% extra_genes])
#          2 3 4   (2026-12-02 run); + PDE7A, RARB vs before rule A; IL1B and IL1RAP (rule A re-run 2026-12-01 only) dropped out
#   ALOX5  0 0 4
#   CUL4A  1 1 0
#   DDB1   1 1 0
#   (IL1B   1 0 0: 2026-12-01 rule A only, not in the 2026-12-02 run)
#   (IL1RAP 0 1 0: 2026-12-01 rule A only, not in the 2026-12-02 run)
#   MTNR1A 1 0 0
#   NCBP1  0 1 0
#   NCBP2  0 1 0
#   NR3C1  2 0 9
#   NTSR1  0 1 0
#   OPRD1  1 0 0
#   OPRK1  1 0 0
#   OPRM1  1 0 0
#   PDE7A  1 0 0
#   RARB   1 0 0
#   S1PR1  2 0 2

fwrite(support_sens, paste0(path_tables, "support_phase34_ibd_drug_targets_core_vs_all_effector_genes.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# Sensitivity: only count complex links through small complexes, which are
# mostly direct physical partners (receptor-ligand, integrin heterodimers,
# receptor-kinase), not large transcriptional/signalling assemblies
max_sizes <- c(Inf, 10, 5, 3)
support_size <- rbindlist(lapply(names(anchor_sets), function(a) {
    rbindlist(lapply(max_sizes, function(m) {
        cbind(data.table(anchor_genes = a, max_complex_size = m), support_tests(ibd_pairs, anchor_sets[[a]], m))
    }))
}))
support_size[test != "direct", .(anchor_genes, max_complex_size, unit, test, n_supported, ph34_supported, odds_ratio, ci_low, ci_high, p_value, p_value_two_sided)]
#     anchor_genes max_complex_size   unit           test n_supported   (2026-12-02 run; brackets = 2026-12-01 rule A values where changed)
#           <char>            <num> <char>         <char>       <int>
#  1:         core              Inf   pair direct_complex         121
#  2:         core              Inf   pair   complex_only          84
#  3:         core              Inf   gene direct_complex          56
#  4:         core              Inf   gene   complex_only          40
#  5:         core               10   pair direct_complex         118
#  6:         core               10   pair   complex_only          81
#  7:         core               10   gene direct_complex          54
#  8:         core               10   gene   complex_only          38
#  9:         core                5   pair direct_complex         118
# 10:         core                5   pair   complex_only          81
# 11:         core                5   gene direct_complex          54
# 12:         core                5   gene   complex_only          38
# 13:         core                3   pair direct_complex          95
# 14:         core                3   pair   complex_only          58
# 15:         core                3   gene direct_complex          46
# 16:         core                3   gene   complex_only          30
# 17:          all              Inf   pair direct_complex         153   (2026-12-02 run; 2026-12-01: 155)
# 18:          all              Inf   pair   complex_only         115   (2026-12-02 run; 2026-12-01: 117)
# 19:          all              Inf   gene direct_complex          70   (2026-12-02 run; 2026-12-01: 72)
# 20:          all              Inf   gene   complex_only          53   (2026-12-02 run; 2026-12-01: 55)
# 21:          all               10   pair direct_complex         150   (2026-12-02 run; 2026-12-01: 152)
# 22:          all               10   pair   complex_only         112   (2026-12-02 run; 2026-12-01: 114)
# 23:          all               10   gene direct_complex          67   (2026-12-02 run; 2026-12-01: 69)
# 24:          all               10   gene   complex_only          50   (2026-12-02 run; 2026-12-01: 52)
# 25:          all                5   pair direct_complex         148   (2026-12-02 run; 2026-12-01: 150)
# 26:          all                5   pair   complex_only         110   (2026-12-02 run; 2026-12-01: 112)
# 27:          all                5   gene direct_complex          66   (2026-12-02 run; 2026-12-01: 68)
# 28:          all                5   gene   complex_only          49   (2026-12-02 run; 2026-12-01: 51)
# 29:          all                3   pair direct_complex         121   (2026-12-02 run; 2026-12-01: 123)
# 30:          all                3   pair   complex_only          83   (2026-12-02 run; 2026-12-01: 85)
# 31:          all                3   gene direct_complex          56   (2026-12-02 run; 2026-12-01: 58)
# 32:          all                3   gene   complex_only          39   (2026-12-02 run; 2026-12-01: 41)
#     anchor_genes max_complex_size   unit           test n_supported
#     ph34_supported odds_ratio    ci_low  ci_high      p_value p_value_two_sided
#              <int>      <num>     <num>    <num>        <num>             <num>
#  1:             55   2.137551 1.2983925 3.530858 1.142093e-03      1.669705e-03
#  2:             40   2.330190 1.3297057 4.094117 1.267944e-03      2.356614e-03
#  3:             21   1.826001 0.8965079 3.681981 5.064896e-02      8.263865e-02
#  4:             17   2.245845 1.0125524 4.932503 2.314169e-02      3.121383e-02
#  5:             55   2.285441 1.3848922 3.786037 4.587467e-04      6.591299e-04
#  6:             40   2.551900 1.4480044 4.514140 4.425471e-04      7.823056e-04
#  7:             21   1.969202 0.9623003 3.994732 3.232671e-02      5.291316e-02
#  8:             17   2.500385 1.1155029 5.571544 1.239954e-02      1.624248e-02
#  9:             55   2.285441 1.3848922 3.786037 4.587467e-04      6.591299e-04
# 10:             40   2.551900 1.4480044 4.514140 4.425471e-04      7.823056e-04
# 11:             21   1.969202 0.9623003 3.994732 3.232671e-02      5.291316e-02
# 12:             17   2.500385 1.1155029 5.571544 1.239954e-02      1.624248e-02
# 13:             42   1.799704 1.0647566 3.038960 1.363539e-02      2.101528e-02
# 14:             27   1.976716 1.0493769 3.714388 1.706259e-02      2.885873e-02
# 15:             16   1.497742 0.6912747 3.167165 1.690727e-01      2.689213e-01
# 16:             12   1.869402 0.7551575 4.500765 9.559293e-02      1.292050e-01
# 17:             75   3.511039 2.1113892 5.919055 1.635784e-07      2.108132e-07   (2026-12-02 run; 2026-12-01: 76 / 3.585580 / 2.1520187 / 6.061345 / 1.093205e-07 / 1.836272e-07)
# 18:             60   3.978830 2.3050295 6.956694 8.353348e-08      1.174334e-07   (2026-12-02 run; 2026-12-01: 61 / 4.055220 / 2.3474251 / 7.101896 / 5.589177e-08 / 6.929021e-08)
# 19:             29   2.580603 1.3218608 5.063574 2.258180e-03      3.282316e-03   (2026-12-02 run; 2026-12-01: 30 / 2.671040 / 1.3717110 / 5.237014 / 1.528015e-03 / 2.099377e-03)
# 20:             25   3.250997 1.5738200 6.763740 5.139794e-04      6.462950e-04   (2026-12-02 run; 2026-12-01: 26 / 3.345712 / 1.6291105 / 6.928008 / 3.399650e-04 / 4.052090e-04)
# 21:             73   3.305114 1.9947508 5.542950 5.420710e-07      7.157061e-07   (2026-12-02 run; 2026-12-01: 74 / 3.371080 / 2.0314705 / 5.666046 / 3.718736e-07 / 6.407997e-07)
# 22:             58   3.740413 2.1707598 6.520742 2.941558e-07      4.240332e-07   (2026-12-02 run; 2026-12-01: 59 / 3.806731 / 2.2089224 / 6.642794 / 2.018474e-07 / 2.552384e-07)
# 23:             27   2.331183 1.1876141 4.582566 6.283623e-03      8.637317e-03   (2026-12-02 run; 2026-12-01: 28 / 2.412275 / 1.2336432 / 4.731827 / 4.409039e-03 / 8.493954e-03)
# 24:             23   2.936101 1.4061844 6.153101 1.660377e-03      2.026821e-03   (2026-12-02 run; 2026-12-01: 24 / 3.021550 / 1.4581490 / 6.292472 / 1.133750e-03 / 1.975347e-03)
# 25:             73   3.443715 2.0765004 5.781480 2.298105e-07      3.403004e-07   (2026-12-02 run; 2026-12-01: 74 / 3.511642 / 2.1141733 / 5.908273 / 1.563195e-07 / 2.025308e-07)
# 26:             58   3.941291 2.2824709 6.888714 1.095246e-07      1.794435e-07   (2026-12-02 run; 2026-12-01: 59 / 4.009782 / 2.3213513 / 7.013664 / 7.467830e-08 / 1.029742e-07)
# 27:             27   2.412014 1.2266331 4.751981 4.729582e-03      7.800243e-03   (2026-12-02 run; 2026-12-01: 28 / 2.494565 / 1.2736089 / 4.903188 / 3.290252e-03 / 5.084077e-03)
# 28:             23   3.075396 1.4673630 6.475649 1.131003e-03      1.639897e-03   (2026-12-02 run; 2026-12-01: 24 / 3.161383 / 1.5199367 / 6.613541 / 7.670887e-04 / 1.029489e-03)
# 29:             57   2.401036 1.4568116 3.976168 2.066360e-04      2.851969e-04   (2026-12-02 run; 2026-12-01: 58 / 2.434065 / 1.4780150 / 4.027920 / 1.616104e-04 / 2.751439e-04)
# 30:             42   2.758968 1.5697137 4.873442 1.394991e-04      1.882729e-04   (2026-12-02 run; 2026-12-01: 43 / 2.789897 / 1.5924312 / 4.914236 / 1.086959e-04 / 1.911615e-04)
# 31:             20   1.634205 0.7981025 3.301054 9.664512e-02      1.651891e-01   (2026-12-02 run; 2026-12-01: 21 / 1.698216 / 0.8372228 / 3.406264 / 7.578526e-02 / 1.231546e-01)
# 32:             16   2.042966 0.9100738 4.521555 4.314346e-02      7.273779e-02   (2026-12-02 run; 2026-12-01: 17 / 2.115931 / 0.9581835 / 4.620368 / 3.239103e-02 / 5.068754e-02)
#     ph34_supported odds_ratio    ci_low  ci_high      p_value p_value_two_sided



# Smallest complex linking each complex-supported target to an anchor gene,
# i.e. the largest size cut-off at which it drops out
min_link_size <- function(anchors) {
    sizes <- lengths(complex_members)
    rbindlist(lapply(setdiff(unique(ibd_pairs$gene_name), anchors), function(t) {
        hit <- vapply(complex_members, function(g) t %in% g && any(setdiff(g, t) %in% anchors), logical(1))
        if (!any(hit)) return(NULL)
        i <- which(hit)[which.min(sizes[hit])]
        data.table(target = t, min_complex_size = sizes[i], complex = prc$protein_complex[i],
                   max_phase = max(ibd_pairs$maxClinicalStage_rec[ibd_pairs$gene_name == t]))
    }))
}
link_sizes <- rbindlist(lapply(anchor_sets, min_link_size), idcol = "anchor_genes")
link_sizes[order(anchor_genes, -max_phase, min_complex_size)]

fwrite(support_size, paste0(path_tables, "support_phase34_ibd_drug_targets_by_complex_size.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# Sensitivity: partners defined by ligand-receptor pairs (CellTalkDB, step_55)
# instead of CORUM, an independent annotation of direct physical links.
# CellTalkDB has no kinase or integrin-heterodimer links, so e.g. JAK1/JAK3
# (via IL2RB) and ITGB7 (via ITGA4) are only captured by CORUM
lr <- fread("~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_human_lr_pair_edited.txt")
lr_partners_of <- function(genes) {
    setdiff(unique(c(lr$receptor_gene_symbol[lr$ligand_gene_symbol %in% genes],
                     lr$ligand_gene_symbol[lr$receptor_gene_symbol %in% genes])), genes)
}

partner_sets <- function(anchors) list(
    corum                 = complex_partners_of(anchors),
    corum_max5            = complex_partners_of(anchors, 5),
    ligand_receptor       = lr_partners_of(anchors),
    corum_ligand_receptor = union(complex_partners_of(anchors), lr_partners_of(anchors)))

support_lr <- rbindlist(lapply(names(anchor_sets), function(a) {
    ps <- partner_sets(anchor_sets[[a]])
    rbindlist(lapply(names(ps), function(l) {
        cbind(data.table(anchor_genes = a, link = l), support_tests(ibd_pairs, anchor_sets[[a]], partners = ps[[l]]))
    }))
}))
support_lr[test != "direct", .(anchor_genes, link, unit, test, n_supported, ph34_supported, odds_ratio, ci_low, ci_high, p_value, p_value_two_sided)]
#     anchor_genes                  link   unit           test n_supported   (2026-12-02 run; brackets = 2026-12-01 rule A values where changed)
#           <char>                <char> <char>         <char>       <int>
#  1:         core                 corum   pair direct_complex         121
#  2:         core                 corum   pair   complex_only          84
#  3:         core                 corum   gene direct_complex          56
#  4:         core                 corum   gene   complex_only          40
#  5:         core            corum_max5   pair direct_complex         118
#  6:         core            corum_max5   pair   complex_only          81
#  7:         core            corum_max5   gene direct_complex          54
#  8:         core            corum_max5   gene   complex_only          38
#  9:         core       ligand_receptor   pair direct_complex          88
# 10:         core       ligand_receptor   pair   complex_only          51
# 11:         core       ligand_receptor   gene direct_complex          38
# 12:         core       ligand_receptor   gene   complex_only          22
# 13:         core corum_ligand_receptor   pair direct_complex         141
# 14:         core corum_ligand_receptor   pair   complex_only         104
# 15:         core corum_ligand_receptor   gene direct_complex          68
# 16:         core corum_ligand_receptor   gene   complex_only          52
# 17:          all                 corum   pair direct_complex         153   (2026-12-02 run; 2026-12-01: 155)
# 18:          all                 corum   pair   complex_only         115   (2026-12-02 run; 2026-12-01: 117)
# 19:          all                 corum   gene direct_complex          70   (2026-12-02 run; 2026-12-01: 72)
# 20:          all                 corum   gene   complex_only          53   (2026-12-02 run; 2026-12-01: 55)
# 21:          all            corum_max5   pair direct_complex         148   (2026-12-02 run; 2026-12-01: 150)
# 22:          all            corum_max5   pair   complex_only         110   (2026-12-02 run; 2026-12-01: 112)
# 23:          all            corum_max5   gene direct_complex          66   (2026-12-02 run; 2026-12-01: 68)
# 24:          all            corum_max5   gene   complex_only          49   (2026-12-02 run; 2026-12-01: 51)
# 25:          all       ligand_receptor   pair direct_complex          88
# 26:          all       ligand_receptor   pair   complex_only          50
# 27:          all       ligand_receptor   gene direct_complex          38
# 28:          all       ligand_receptor   gene   complex_only          21
# 29:          all corum_ligand_receptor   pair direct_complex         164   (2026-12-02 run; 2026-12-01: 165)
# 30:          all corum_ligand_receptor   pair   complex_only         126   (2026-12-02 run; 2026-12-01: 127)
# 31:          all corum_ligand_receptor   gene direct_complex          79   (2026-12-02 run; 2026-12-01: 80)
# 32:          all corum_ligand_receptor   gene   complex_only          62   (2026-12-02 run; 2026-12-01: 63)
#     anchor_genes                  link   unit           test n_supported
#     ph34_supported odds_ratio    ci_low   ci_high      p_value
#              <int>      <num>     <num>     <num>        <num>
#  1:             55   2.137551 1.2983925  3.530858 1.142093e-03
#  2:             40   2.330190 1.3297057  4.094117 1.267944e-03
#  3:             21   1.826001 0.8965079  3.681981 5.064896e-02
#  4:             17   2.245845 1.0125524  4.932503 2.314169e-02
#  5:             55   2.285441 1.3848922  3.786037 4.587467e-04
#  6:             40   2.551900 1.4480044  4.514140 4.425471e-04
#  7:             21   1.969202 0.9623003  3.994732 3.232671e-02
#  8:             17   2.500385 1.1155029  5.571544 1.239954e-02
#  9:             45   2.639179 1.5448909  4.527785 1.293982e-04
# 10:             30   3.596239 1.8451458  7.126736 4.567767e-05
# 11:             16   2.172855 0.9719671  4.791747 2.964938e-02
# 12:             12   3.571788 1.3108733  9.958195 5.555048e-03
# 13:             64   2.345535 1.4317218  3.867924 2.468362e-04
# 14:             49   2.512366 1.4670995  4.325885 2.776208e-04
# 15:             26   2.037352 1.0383526  3.992462 1.889333e-02
# 16:             22   2.410103 1.1605095  4.996086 8.467883e-03
# 17:             75   3.511039 2.1113892  5.919055 1.635784e-07   (2026-12-02 run; 2026-12-01: 76 / 3.585580 / 2.1520187 / 6.061345 / 1.093205e-07)
# 18:             60   3.978830 2.3050295  6.956694 8.353348e-08   (2026-12-02 run; 2026-12-01: 61 / 4.055220 / 2.3474251 / 7.101896 / 5.589177e-08)
# 19:             29   2.580603 1.3218608  5.063574 2.258180e-03   (2026-12-02 run; 2026-12-01: 30 / 2.671040 / 1.3717110 / 5.237014 / 1.528015e-03)
# 20:             25   3.250997 1.5738200  6.763740 5.139794e-04   (2026-12-02 run; 2026-12-01: 26 / 3.345712 / 1.6291105 / 6.928008 / 3.399650e-04)
# 21:             73   3.443715 2.0765004  5.781480 2.298105e-07   (2026-12-02 run; 2026-12-01: 74 / 3.511642 / 2.1141733 / 5.908273 / 1.563195e-07)
# 22:             58   3.941291 2.2824709  6.888714 1.095246e-07   (2026-12-02 run; 2026-12-01: 59 / 4.009782 / 2.3213513 / 7.013664 / 7.467830e-08)
# 23:             27   2.412014 1.2266331  4.751981 4.729582e-03   (2026-12-02 run; 2026-12-01: 28 / 2.494565 / 1.2736089 / 4.903188 / 3.290252e-03)
# 24:             23   3.075396 1.4673630  6.475649 1.131003e-03   (2026-12-02 run; 2026-12-01: 24 / 3.161383 / 1.5199367 / 6.613541 / 7.670887e-04)
# 25:             45   2.639179 1.5448909  4.527785 1.293982e-04
# 26:             30   3.775155 1.9230677  7.554765 2.796145e-05
# 27:             16   2.172855 0.9719671  4.791747 2.964938e-02
# 28:             12   3.965457 1.4233240 11.465052 3.419598e-03
# 29:             78   3.394372 2.0313736  5.762155 4.104015e-07   (2026-12-02 run; 2026-12-01: 79 / 3.545275 / 2.1150322 / 6.042022 / 1.772971e-07)
# 30:             63   3.738620 2.1681618  6.542736 2.743434e-07   (2026-12-02 run; 2026-12-01: 64 / 3.915856 / 2.2655922 / 6.875668 / 1.127296e-07)
# 31:             32   2.609677 1.3496333  5.092941 1.726047e-03   (2026-12-02 run; 2026-12-01: 33 / 2.793682 / 1.4438645 / 5.468359 / 8.346777e-04)
# 32:             28   3.150874 1.5602698  6.424070 4.765766e-04   (2026-12-02 run; 2026-12-01: 29 / 3.387821 / 1.6782409 / 6.916733 / 2.077916e-04)
#     ph34_supported odds_ratio    ci_low   ci_high      p_value
#     p_value_two_sided
#                 <num>
#  1:      1.669705e-03
#  2:      2.356614e-03
#  3:      8.263865e-02
#  4:      3.121383e-02
#  5:      6.591299e-04
#  6:      7.823056e-04
#  7:      5.291316e-02
#  8:      1.624248e-02
#  9:      2.067797e-04
# 10:      6.422851e-05
# 11:      4.538856e-02
# 12:      9.932662e-03
# 13:      3.812025e-04
# 14:      4.210848e-04
# 15:      3.245459e-02
# 16:      1.184496e-02
# 17:      2.108132e-07   (2026-12-02 run; 2026-12-01: 1.836272e-07)
# 18:      1.174334e-07   (2026-12-02 run; 2026-12-01: 6.929021e-08)
# 19:      3.282316e-03   (2026-12-02 run; 2026-12-01: 2.099377e-03)
# 20:      6.462950e-04   (2026-12-02 run; 2026-12-01: 4.052090e-04)
# 21:      3.403004e-07   (2026-12-02 run; 2026-12-01: 2.025308e-07)
# 22:      1.794435e-07   (2026-12-02 run; 2026-12-01: 1.029742e-07)
# 23:      7.800243e-03   (2026-12-02 run; 2026-12-01: 5.084077e-03)
# 24:      1.639897e-03   (2026-12-02 run; 2026-12-01: 1.029489e-03)
# 25:      2.067797e-04
# 26:      3.204065e-05
# 27:      4.538856e-02
# 28:      3.962484e-03
# 29:      6.710913e-07   (2026-12-02 run; 2026-12-01: 3.467469e-07)
# 30:      3.643879e-07   (2026-12-02 run; 2026-12-01: 1.699573e-07)
# 31:      2.536604e-03   (2026-12-02 run; 2026-12-01: 1.439928e-03)
# 32:      6.133020e-04   (2026-12-02 run; 2026-12-01: 3.045619e-04)
#     p_value_two_sided

# IBD drug targets linked to an anchor gene through a ligand-receptor pair,
# whether they are also CORUM partners, and their highest phase
lr_targets <- rbindlist(lapply(names(anchor_sets), function(a) {
    anchors <- anchor_sets[[a]]
    t <- setdiff(intersect(unique(ibd_pairs$gene_name), lr_partners_of(anchors)), anchors)
    if (length(t) == 0) return(NULL)
    data.table(anchor_genes = a, target = t,
               anchor_partner = vapply(t, function(g) paste(sort(intersect(anchors, lr_partners_of(g))), collapse = "|"), character(1)),
               corum_partner  = t %in% complex_partners_of(anchors),
               max_phase      = vapply(t, function(g) max(ibd_pairs$maxClinicalStage_rec[ibd_pairs$gene_name == g]), integer(1)))
}))
if (nrow(lr_targets) > 0) lr_targets[order(anchor_genes, -max_phase, target)]
#     anchor_genes  target                     anchor_partner corum_partner  max_phase   (2026-12-02 run; brackets = 2026-12-01 rule A values where changed) (log columns unwrapped)
#           <char>  <char>                             <char>        <lgcl>      <int>
#  1:          all   ALOX5                              PTGS2          TRUE          4
#  2:          all   IL12A                               CD28         FALSE          4
#  3:          all   IL12B                              IL23R          TRUE          4
#  4:          all   IL23A                              IL23R          TRUE          4
#  5:          all   ITGB1 ADAM15|ADAM17|ICAM4|PLAU|VCAM1|VTN          TRUE          4
#  6:          all   ITGB7                              VCAM1          TRUE          4
#  7:          all   S1PR1                              PDGFB          TRUE          4
#  8:          all     TNF                           TNFRSF1B          TRUE          4
#  9:          all    CCR9                              CCL13         FALSE          3
# 10:          all    CD86                               CD28         FALSE          3
# 11:          all   ICAM1                   IL2RA|ITGAL|MUC1          TRUE          3
# 12:          all MADCAM1                              ITGA4          TRUE          3
# 13:          all   CCL11                          CCR2|CCR5         FALSE          2
# 14:          all    CD14                              ITGA4         FALSE          2
# 15:          all    IFNG                             IFNGR2          TRUE          2
# 16:          all    IL18                               CD48         FALSE          2
# 17:          all    IL1A                              IL1R2         FALSE          2   (2026-12-02 run; 2026-12-01: IL1R1|IL1R2)
# 18:          all    IL1B                              IL1R2         FALSE          2   (2026-12-02 run; 2026-12-01: IL1R1|IL1R2 / TRUE)
# 19:          all     IL6                              IL6ST          TRUE          2
# 20:          all  MTNR1A            CCL20|CCL21|CXCL5|INSL5          TRUE          2
# 21:          all TNFSF14                      LTBR|TNFRSF14         FALSE          1
# 22:         core   ALOX5                              PTGS2         FALSE          4
# 23:         core   IL12A                               CD28         FALSE          4
# 24:         core   IL12B                              IL23R          TRUE          4
# 25:         core   IL23A                              IL23R          TRUE          4
# 26:         core   ITGB1                   ADAM17|VCAM1|VTN          TRUE          4
# 27:         core   ITGB7                              VCAM1          TRUE          4
# 28:         core   S1PR1                              PDGFB         FALSE          4
# 29:         core     TNF                           TNFRSF1B          TRUE          4
# 30:         core    CCR9                              CCL13         FALSE          3
# 31:         core    CD86                               CD28         FALSE          3
# 32:         core   ICAM1                        IL2RA|ITGAL          TRUE          3
# 33:         core MADCAM1                              ITGA4          TRUE          3
# 34:         core   CCL11                               CCR2         FALSE          2
# 35:         core    CD14                              ITGA4         FALSE          2
# 36:         core    IFNG                             IFNGR2          TRUE          2
# 37:         core    IL18                               CD48         FALSE          2
# 38:         core    IL1A                              IL1R2         FALSE          2
# 39:         core    IL1B                              IL1R2         FALSE          2
# 40:         core     IL6                              IL6ST          TRUE          2
# 41:         core  MTNR1A            CCL20|CCL21|CXCL5|INSL5         FALSE          2
# 42:         core    CCR5                         CCL13|CCL2          TRUE          1
# 43:         core TNFSF14                               LTBR         FALSE          1
#     anchor_genes  target                     anchor_partner corum_partner  max_phase

fwrite(support_lr, paste0(path_tables, "support_phase34_ibd_drug_targets_by_link_type.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# -------------------------------------------------------------------------
# IBD drug targets with and without OTAR genetic support for IBD
# -------------------------------------------------------------------------
# OTAR genetic support defined as in step_53: a direct IBD association from
# GWAS credible sets, gene burden, Genomics England or ClinGen. Other genetic
# sources (mostly monogenic: EVA/ClinVar, Gene2Phenotype, Orphanet, UniProt)
# are listed but not counted
otar_genetic_sources <- c("gwas_credible_sets", "gene_burden", "genomics_england", "clingen")
other_genetic_sources <- c("eva", "gene2phenotype", "orphanet", "uniprot_variants", "uniprot_literature")

assoc_dir <- file.path(path_otar, "association_by_datasource_direct")
assoc <- rbindlist(lapply(setdiff(list.files(assoc_dir), "_SUCCESS"), function(f) {
    a <- as.data.table(read_parquet(file.path(assoc_dir, f)))
    a[diseaseId %in% map_disease_ids$id & aggregationValue %in% c(otar_genetic_sources, other_genetic_sources)]
}))
assoc <- merge(assoc, unique(as.data.table(gene)[, .(targetId, gene_name)]), by = "targetId")
table(assoc$aggregationValue)

# One row per IBD drug target gene: highest phase, drugs, support from our
# study (core genes; complexes of up to five subunits; ligand-receptor pairs)
# and OTAR genetic support
target_support <- as.data.table(ibd_pairs)[, .(
    max_phase = max(maxClinicalStage_rec),
    drugs     = paste(sort(unique(drug_name)), collapse = "|")), by = gene_name]
target_support[, study_support := fcase(
    gene_name %in% core_genes,                            "direct",
    gene_name %in% complex_partners_of(core_genes, 5),    "complex_max5",
    gene_name %in% lr_partners_of(core_genes),            "ligand_receptor",
    gene_name %in% list_genes$list_genes,                 "effector_gene_not_core",
    default = "none")]
target_support[, otar_genetic := as.integer(gene_name %in% assoc[aggregationValue %in% otar_genetic_sources, gene_name])]
target_support <- merge(target_support,
                        assoc[, .(otar_genetic_sources = paste(sort(unique(aggregationValue)), collapse = "|")), by = gene_name],
                        by = "gene_name", all.x = TRUE)

table(target_support$study_support, target_support$otar_genetic)

# Targets without OTAR genetic support, by our support and highest phase
target_support[otar_genetic == 0][order(study_support, -max_phase, gene_name),
               .(gene_name, study_support, max_phase, otar_genetic_sources, drugs)]

fwrite(target_support, paste0(path_tables, "ibd_drug_targets_study_vs_otar_genetic_support.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

table(ibd_pairs$gene_name[ibd_pairs$study_support == 1], ibd_pairs$maxClinicalStage_rec[ibd_pairs$study_support == 1])
#            1 2 3 4   (rule A re-run, 2026-12-01); + CXCR2, PTGER4, TNFSF11, TXK, TYK2 rows
#   CXCR1    0 1 0 0
#   CXCR2    0 2 0 0
#   IL2RA    0 2 0 0
#   IL2RB    0 2 0 0
#   ITGA4    0 1 0 2
#   JAK2     0 1 3 1
#   MAP3K8   0 1 0 0
#   NDUFA4L2 0 1 0 0
#   PDCD1    0 1 0 0
#   PRKCB    0 1 0 0
#   PTGER4   0 1 0 0
#   PTGS2    1 0 1 4
#   TEC      0 1 0 0
#   TNFSF11  0 1 0 0
#   TXK      0 1 0 0
#   TYK2     0 4 3 1

list_genes$list_genes[list_genes$list_genes %in% ibd$gene_name]
#  [1] "CCR5"     "CXCR1"    "CXCR2"    "IL2RA"    "IL2RB"    "ITGA4"   (rule A re-run, 2026-12-01)
#  [7] "JAK2"     "MAP3K8"   "NDUFA4L2" "PDCD1"    "PRKCB"    "PTGER4"
# [13] "PTGS2"    "TEC"      "TNFSF11"  "TXK"      "TYK2"

# missing TNFSF11 TXK from Kyle's merge, why???
ibd[which(ibd$gene_name %in% c("TEC", "TXK")), ]

sort(unique(ibd$gene_name))
#   [1] "ADORA2A"  "ADORA2B"  "ALOX5"    "CACNA1C"  "CACNA1D"  "CACNA1S"   (2026-12-01 log)
#   [7] "CCL11"    "CCR5"     "CCR9"     "CD14"     "CD3D"     "CD3E"
#  [13] "CD3G"     "CD80"     "CD86"     "CNR1"     "CNR2"     "CRBN"
#  [19] "CSF2RB"   "CSF3R"    "CUL4A"    "CX3CL1"   "CXCL10"   "CXCR1"
#  [25] "CXCR2"    "DDB1"     "DHFR"     "DHODH"    "ELANE"    "ESR2"
#  [31] "FFAR2"    "FKBP1A"   "GHR"      "GLP2R"    "GPD2"     "GPR84"
#  [37] "GUCY2C"   "HDAC1"    "HDAC10"   "HDAC11"   "HDAC2"    "HDAC3"
#  [43] "HDAC4"    "HDAC5"    "HDAC7"    "HDAC9"    "HMGCR"    "ICAM1"
#  [49] "IFNAR1"   "IFNAR2"   "IFNG"     "IGF1R"    "IL12A"    "IL12B"
#  [55] "IL13"     "IL17A"    "IL17RA"   "IL18"     "IL1A"     "IL1B"
#  [61] "IL1RAP"   "IL1RL2"   "IL23A"    "IL2RA"    "IL2RB"    "IL4R"
#  [67] "IL6"      "IMPDH1"   "IMPDH2"   "ITGA2"    "ITGA4"    "ITGB1"
#  [73] "ITGB7"    "ITK"      "JAK1"     "JAK2"     "JAK3"     "MADCAM1"
#  [79] "MAP3K8"   "MAPK14"   "MC2R"     "MMP1"     "MMP13"    "MMP7"
#  [85] "MMP8"     "MMP9"     "MS4A1"    "MTNR1A"   "MTNR1B"   "NCBP1"
#  [91] "NCBP2"    "NDUFA10"  "NDUFA11"  "NDUFA12"  "NDUFA13"  "NDUFA2"
#  [97] "NDUFA3"   "NDUFA4"   "NDUFA4L2" "NDUFA5"   "NDUFA6"   "NDUFA7"
# [103] "NDUFA8"   "NDUFA9"   "NDUFAB1"  "NDUFAF1"  "NDUFAF2"  "NDUFAF3"
# [109] "NDUFAF4"  "NDUFB1"   "NDUFB10"  "NDUFB2"   "NDUFB3"   "NDUFB4"
# [115] "NDUFB5"   "NDUFB6"   "NDUFB7"   "NDUFB8"   "NDUFB9"   "NDUFC1"
# [121] "NDUFC2"   "NDUFS1"   "NDUFS2"   "NDUFS3"   "NDUFS4"   "NDUFS5"
# [127] "NDUFS6"   "NDUFS7"   "NDUFS8"   "NDUFV1"   "NDUFV2"   "NDUFV3"
# [133] "NR3C1"    "NR3C2"    "NTSR1"    "OPRD1"    "OPRK1"    "OPRM1"
# [139] "OSMR"     "PDCD1"    "PDE10A"   "PDE1A"    "PDE1B"    "PDE1C"
# [145] "PDE2A"    "PDE3A"    "PDE3B"    "PDE4A"    "PDE4B"    "PDE4C"
# [151] "PDE4D"    "PDE5A"    "PDE6A"    "PDE6B"    "PDE6C"    "PDE6D"
# [157] "PDE6G"    "PDE6H"    "PDE7A"    "PDE7B"    "PDE8A"    "PDE8B"
# [163] "PDE9A"    "PIKFYVE"  "PPARA"    "PPARG"    "PPAT"     "PRKCA"
# [169] "PRKCB"    "PRKCD"    "PRKCE"    "PRKCG"    "PRKCH"    "PRKCI"
# [175] "PRKCQ"    "PRKCZ"    "PRKD1"    "PRKD3"    "PTGER4"   "PTGS1"
# [181] "PTGS2"    "RARA"     "RARB"     "RBX1"     "REN"      "RIPK1"
# [187] "S1PR1"    "S1PR2"    "S1PR3"    "S1PR4"    "S1PR5"    "SIRT1"
# [193] "SLC5A2"   "SLC6A2"   "SLC6A3"   "SLC6A4"   "SMAD7"    "TEC"
# [199] "TLR2"     "TLR9"     "TNF"      "TNFRSF4"  "TNFSF11"  "TNFSF14"
# [205] "TPH1"     "TPH2"     "TXK"      "TYK2"     "VDR"      "XDH"

sum(list_genes$list_genes %in% ci$gene_name)
# [1] 69   (2026-12-02 run; 2026-12-01 rule A: 70; was 63)
list_genes$list_genes[list_genes$list_genes %in% ci$gene_name]

fwrite(ibd_pairs, paste0(path_tables, "list_drugs_genes_pairs_ibd_clinical_trials.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# -------------------------------------------------------------------------
# Gene-level enrichment: effector genes among IBD drug targets that reached
# phase >= 3 or approval, directly targeted or in a protein complex with a
# directly targeted gene
# -------------------------------------------------------------------------
# The unit is the gene, not the drug-target pair, so genes hit by many drugs
# (JAK2, TYK2, PTGS2) count once; a gene counts as reaching a stage if any of
# its drugs did. Since all pairs are for IBD, a gene here is a target-indication
# pair (as in King et al. 2019, Minikel et al. 2024).
#
# Primary analysis: outcome = phase_3_4, test = direct, universe = ibd_targets,
# effector_genes = core, i.e. do genes with direct genetic support progress
# further than other IBD drug targets? The rest are secondary/sensitivity.

universe <- unique(gene$gene_name)
length(universe)

# Genes directly targeted by an IBD drug, at any phase, at phase >= 3, and approved
ibd_pairs$approved <- as.integer(ibd_pairs$maxClinicalStage_rec == 4)
ibd_targets_any  <- intersect(unique(ibd_pairs$gene_name), universe)
ibd_targets_ph34 <- intersect(unique(ibd_pairs$gene_name[ibd_pairs$phase_3_4 == 1]), universe)
ibd_targets_appr <- intersect(unique(ibd_pairs$gene_name[ibd_pairs$approved == 1]),  universe)
length(ibd_targets_any)
length(ibd_targets_ph34)
length(ibd_targets_appr)

# Genes targeted by any drug in clinical development, for any indication.
# Fairer than the genome for "are IBD drugs aimed at effector genes", as both
# effector genes and drug targets are enriched for druggable/immune genes
drug_targets <- intersect(unique(na.omit(ci$gene_name)), universe)
length(drug_targets)

# Genes sharing a CORUM complex (step_56) with any of the targets
corum_genes     <- intersect(unique(unlist(complex_members)), universe)

complex_partners <- function(targets) {
    keep <- vapply(complex_members, function(g) any(g %in% targets), logical(1))
    intersect(setdiff(unique(unlist(complex_members[keep])), targets), universe)
}

# One-sided Fisher test: are effector genes over-represented in target_set?
# The CI is from the two-sided test, so it has an upper bound
gene_enrichment <- function(target_set, effector_set, universe) {
    is_target   <- factor(universe %in% target_set,   levels = c(FALSE, TRUE))
    is_effector <- factor(universe %in% effector_set, levels = c(FALSE, TRUE))
    tab <- table(is_target, is_effector)
    ft  <- fisher.test(tab, alternative = "greater")
    ci2 <- fisher.test(tab)$conf.int
    data.frame(n_universe = length(universe),
               n_target   = tab["TRUE", "TRUE"] + tab["TRUE", "FALSE"],
               n_effector = tab["TRUE", "TRUE"] + tab["FALSE", "TRUE"],
               n_overlap  = tab["TRUE", "TRUE"],
               odds_ratio = unname(ft$estimate),
               ci_low     = ci2[1],
               ci_high    = ci2[2],
               p_value    = ft$p.value,
               overlap    = paste(sort(universe[is_target == "TRUE" & is_effector == "TRUE"]), collapse = "|"))
}

# Complex partners of the reached-stage targets, excluding genes that are
# themselves IBD targets that did not reach the stage: otherwise a phase 1-2
# target would count as a phase >= 3 target just by sharing a complex with one
any_complex <- union(ibd_targets_any, complex_partners(ibd_targets_any))
stage_complex <- function(targets) {
    union(targets, setdiff(complex_partners(targets), setdiff(ibd_targets_any, targets)))
}

# Comparisons:
# - genome:       universe = all protein-coding genes
# - drug_targets: universe = genes targeted by any drug, any indication
# - corum:        universe = protein-coding genes in any CORUM complex, so the
#                 complex-extended sets are not inflated just because effector
#                 genes are more often in complexes (step_56)
# - ibd_targets:  universe = genes targeted by an IBD drug at any phase (plus
#                 their complex partners for the extended sets), i.e. reached
#                 the stage vs not, conditional on being an IBD drug target
stage_tests <- function(targets) {
    complex <- stage_complex(targets)
    list(
        list(test = "direct",         universe_name = "genome",       target = targets, universe = universe),
        list(test = "direct",         universe_name = "drug_targets", target = targets, universe = drug_targets),
        list(test = "direct",         universe_name = "ibd_targets",  target = targets, universe = ibd_targets_any),
        list(test = "direct_complex", universe_name = "genome",       target = complex, universe = universe),
        list(test = "direct_complex", universe_name = "corum",        target = complex, universe = union(corum_genes, targets)),
        list(test = "direct_complex", universe_name = "ibd_targets",  target = complex, universe = any_complex)
    )
}
outcomes      <- list(phase_3_4 = ibd_targets_ph34, approved = ibd_targets_appr)
effector_sets <- list(all = list_genes$list_genes, core = core_genes)

enrich_ibd <- rbindlist(lapply(names(outcomes), function(o) {
    rbindlist(lapply(stage_tests(outcomes[[o]]), function(t) {
        rbindlist(lapply(names(effector_sets), function(e) {
            cbind(data.frame(outcome = o, test = t$test, universe = t$universe_name, effector_genes = e),
                  gene_enrichment(t$target, effector_sets[[e]], t$universe))
        }))
    }))
}))
enrich_ibd[, -"overlap"]

# Primary analysis
enrich_ibd[outcome == "phase_3_4" & test == "direct" & universe == "ibd_targets" & effector_genes == "core"]

# Effector genes in each target set
enrich_ibd[effector_genes == "all" & universe == "genome", .(outcome, test, overlap)]

fwrite(enrich_ibd, paste0(path_tables, "enrichment_effector_genes_ibd_drug_targets_phase34_approved.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")




# -------------------------------------------------------------------------
# Drug mechanism of action, one row per (drug, target)
# -------------------------------------------------------------------------
ma <- read_parquet_dir(file.path(path_otar, "drug_mechanism_of_action"))
stopifnot("targets" %in% colnames(ma))
ma <- ma[, c("actionType", "mechanismOfAction", "chemblIds", "targets", "targetType")]
ma <- as.data.frame(tidyr::unnest(tidyr::unnest(ma, chemblIds), targets))
ma$chemblIds <- to_parent(ma$chemblIds)
ma <- unique(ma)
dim(ma)

# A drug can have different mechanisms on different targets, so the
# mechanism is matched on (drug, target), not on the drug alone
ma[ma$chemblIds == "CHEMBL206815", ]
#   actionType mechanismOfAction                     chemblIds    targetType
# 1 INHIBITOR  ADAM17 inhibitor                      CHEMBL206815 single protein
# 2 INHIBITOR  Matrix metalloproteinase 13 inhibitor CHEMBL206815 single protein

# -------------------------------------------------------------------------
# Drugs targeting effector genes with direct evidence, outside IBD
# -------------------------------------------------------------------------
otar <- ci[which(ci$gene_name %in% core_genes), ]
dim(otar)
# [1] 18873     9   (rule A; was 18525)

otar <- merge(otar, ma, by.x = c("drugId", "targetId"), by.y = c("chemblIds", "targets"), all.x = TRUE)
table(otar$actionType, useNA = "ifany")

# unique(otar$mechanismOfAction[which(otar$actionType == "EXOGENOUS PROTEIN")])
# # [1] "Urokinase-type plasminogen activator exogenous protein"
# unique(otar$mechanismOfAction[which(otar$actionType == "OPENER")])
# # [1] "Vanilloid receptor opener"

otar$mechanism_action_hm <- fcase(
    otar$actionType %in% c("ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "EXOGENOUS PROTEIN", "POSITIVE ALLOSTERIC MODULATOR"), "activator",
    otar$actionType %in% c("ANTAGONIST", "ANTISENSE INHIBITOR", "BLOCKER", "INHIBITOR", "NEGATIVE ALLOSTERIC MODULATOR"),   "inhibitor",
    default = "other")

table(otar$mechanism_action_hm)
# activator inhibitor     other 
#      2000     16805       217   (rule A; was 1980 / 16570 / 124)

# Exclude IBD indications, and any drug ever tested in IBD (at any stage)
cols <- c("drugId", "targetId", "adverse_event", "adverse_event_colitis", "gene_name", "actionType", "targetType", "mechanism_action_hm")
noibd <- unique(otar[which(!otar$diseaseId %in% map_disease_ids$id), cols])
noibd <- noibd[!noibd$drugId %in% ibd$drugId, ]
noibd$drug_name <- drug_name(noibd$drugId)
dim(noibd)
# [1] 249  9   (rule A, 2026-12-01; was 273 x 8)

length(unique(noibd$gene_name))
# [1] 50   (rule A; was 44)

unique(noibd$gene_name)
#  [1] "PTGS2"    "JAK2"     "KCNH2"    "GUCY1B1"  "GUCY1A1"  "IL2RB"   (rule A re-run, 2026-12-01); was 44 genes
#  [7] "IL2RA"    "IFNGR2"   "ITGAL"    "ITGAV"    "CPS1"     "SELL"
# [13] "BRD3"     "PRKAB1"   "CCL2"     "CCR4"     "RHD"      "NRP1"
# [19] "TYK2"     "NQO1"     "KIF11"    "CXCR1"    "CXCR2"    "PIM3"
# [25] "CCR2"     "ADAM17"   "ERAP2"    "ITGA4"    "PTGER2"   "TRAF3IP2"
# [31] "PDCD1"    "IL10RB"   "ACVR2A"   "CD28"     "TFR2"     "LTBR"
# [37] "ITGB8"    "NOD2"     "PRKCB"    "PTGER4"   "PTK2B"    "EZH2"
# [43] "PDGFB"    "NFKB1"    "IL6ST"    "IL10RA"   "PPP5C"    "TSPO"
# [49] "STAT3"    "NDUFA4L2"

length(unique(noibd$drugId))
# [1] 222   (rule A; was 214)

noibd$pair <- paste(noibd$drugId, noibd$targetId, sep = "_")
length(unique(noibd$pair))
# [1] 249   (rule A; was 237)

# Direction of effect from our analyses
noibd$direction_ibd <- list_genes$direction_ibd[match(noibd$gene_name, list_genes$list_genes)]
table(noibd$direction_ibd, useNA = "ifany")
    #  opposite opposite;same          same          <NA> 
    #        125            41            67            16   (2026-12-02 run; 2026-12-01 rule A: 125 / 43 / 65 / 16; was 122 / 37 / 62 / 16)

# Concordant: activating a protective gene ("opposite"), or inhibiting a
# risk gene ("same"); genes with conflicting direction are left as NA
noibd$drug_ibd_direction_concordance <- fcase(
    noibd$mechanism_action_hm == "activator" & noibd$direction_ibd == "opposite", 1L,
    noibd$mechanism_action_hm == "inhibitor" & noibd$direction_ibd == "same",     1L,
    noibd$mechanism_action_hm == "activator" & noibd$direction_ibd == "same",     0L,
    noibd$mechanism_action_hm == "inhibitor" & noibd$direction_ibd == "opposite", 0L,
    default = NA_integer_)
table(noibd$drug_ibd_direction_concordance, useNA = "ifany")
#    0    1 <NA> 
#  93   87   69   (2026-12-02 run; 2026-12-01 rule A: 93 / 85 / 71; was 92 / 83 / 62)

# Drugs targeting the gene/protein in the right direction
drugs_right_direction <- unique(noibd[which(noibd$drug_ibd_direction_concordance == 1),
                                      c("drugId", "drug_name", "gene_name", "mechanism_action_hm")])
drugs_right_direction

# NUMBER DRUGS:
length(unique(drugs_right_direction$drugId))
# [1] 73   (2026-12-02 run; 2026-12-01 rule A: 71; was 69)

# NUMBER GENES:
unique(drugs_right_direction$gene_name)
#  [1] "JAK2"    "GUCY1B1" "GUCY1A1" "IL2RB"   "IL2RA"   "SELL"    "RHD"   (2026-12-02 run, 22 genes: + RHD; 2026-12-01 rule A: 21 genes; was 19 genes)
#  [8] "NRP1"    "KIF11"   "CCR2"    "ERAP2"   "ITGA4"   "IL10RB"  "ACVR2A"
# [15] "CD28"    "TFR2"    "LTBR"    "ITGB8"   "PRKCB"   "EZH2"    "PPP5C"   [22] "PTGER4"   (log wraps [22] to a 4th line)

fwrite(noibd, paste0(path_tables, "list_drugs_genes_pairs_noibd_clinical_trials.tsv.gz"),
       col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# Per-gene summary of concordant drugs
drug_summary <- as.data.table(drugs_right_direction)[, .(
    drugIds          = paste(unique(drugId),              collapse = "|"),
    drug_names       = paste(unique(drug_name),           collapse = "|"),
    mechanism_action = paste(unique(mechanism_action_hm), collapse = "|")
), by = gene_name]
drug_summary

# -------------------------------------------------------------------------
# Adverse events
# -------------------------------------------------------------------------
ae_drugs <- unique(noibd[, c("drugId", "mechanism_action_hm", "drug_ibd_direction_concordance", "adverse_event", "adverse_event_colitis")])
sum(duplicated(ae_drugs$drugId))

table(ae_drugs$adverse_event_colitis, ae_drugs$drug_ibd_direction_concordance)
#      0  1
#   0 91 72   (2026-12-02 run; 2026-12-01 rule A: 91 / 70; was 90 / 68)
#   1  1  1

ae_drugs[which(ae_drugs$adverse_event_colitis == 1), ]

# Genes targeted by drugs with colitis adverse events (rows in otar)
table(otar$gene_name[otar$drugId %in% ae_drugs$drugId[ae_drugs$adverse_event_colitis == 1]])
# IFNGR2  PDCD1  PRKCB 
#     69   3998     55 


dim(noibd)
length(unique(noibd$drugId))
length(unique(noibd$gene_name))
length(unique(drugs_right_direction$drugId))
length(unique(drugs_right_direction$gene_name))


# Highest phase each concordant drug reached, for any indication
conc_stage <- as.data.table(ci)[drugId %in% drugs_right_direction$drugId, .(
    max_stage = max(fcase(maxClinicalStage == "APPROVAL", 4L,
                          maxClinicalStage %in% c("PHASE_3", "PHASE_2_3", "PREAPPROVAL"), 3L,
                          maxClinicalStage %in% c("PHASE_2", "PHASE_1_2"), 2L,
                          maxClinicalStage %in% c("PHASE_1", "EARLY_PHASE_1"), 1L,
                          default = 0L))), by = drugId]

# One row per drug: how many reached each phase
table(conc_stage$max_stage)

# Add drug names and target genes, then list those beyond phase 2
conc_stage <- merge(conc_stage, as.data.table(drugs_right_direction), by = "drugId")
conc_stage[max_stage >= 3][order(gene_name, -max_stage), .(drug_name, gene_name, mechanism_action_hm, max_stage)]
table(conc_stage$max_stage)
# 1  2  3  4 
# 10 40  9 28   (2026-12-02 run; 2026-12-01 rule A: 10 39 8 28; was 9 40 7 27)

#                        drug_name gene_name mechanism_action_hm max_stage   (2026-12-02 run: 37 rows, + ROLEDUMAB RHD; 2026-12-01 rule A: 36 rows); output of the conc_stage[max_stage >= 3] line above
#                           <char>    <char>              <char>     <int>
#  1:              DIBOTERMIN ALFA    ACVR2A           activator         4
#  2:                 CENICRIVIROC      CCR2           inhibitor         3
#  3:                 TAZEMETOSTAT      EZH2           inhibitor         4
#  4:                 NITRIC OXIDE   GUCY1A1           activator         4
#  5:       ISOSORBIDE MONONITRATE   GUCY1A1           activator         4
#  6:                NITROPRUSSIDE   GUCY1A1           activator         4
#  7:                    RIOCIGUAT   GUCY1A1           activator         4
#  8:                   VERICIGUAT   GUCY1A1           activator         4
#  9: PENTAERYTHRITOL TETRANITRATE   GUCY1A1           activator         4
# 10:         ISOSORBIDE DINITRATE   GUCY1A1           activator         4
# 11:                NITROGLYCERIN   GUCY1A1           activator         4
# 12:                 NITRIC OXIDE   GUCY1B1           activator         4
# 13:       ISOSORBIDE MONONITRATE   GUCY1B1           activator         4
# 14:                NITROPRUSSIDE   GUCY1B1           activator         4
# 15:                    RIOCIGUAT   GUCY1B1           activator         4
# 16:                   VERICIGUAT   GUCY1B1           activator         4
# 17: PENTAERYTHRITOL TETRANITRATE   GUCY1B1           activator         4
# 18:         ISOSORBIDE DINITRATE   GUCY1B1           activator         4
# 19:                NITROGLYCERIN   GUCY1B1           activator         4
# 20:      PEGINTERFERON LAMBDA-1A    IL10RB           activator         3
# 21:                PEGILODECAKIN    IL10RB           activator         3
# 22:                   DACLIZUMAB     IL2RA           inhibitor         4
# 23:                   INOLIMOMAB     IL2RA           inhibitor         3
# 24:                   DACLIZUMAB     IL2RB           inhibitor         4
# 25:                  MOMELOTINIB      JAK2           inhibitor         4
# 26:                   FEDRATINIB      JAK2           inhibitor         4
# 27:                  RUXOLITINIB      JAK2           inhibitor         4
# 28:                   PACRITINIB      JAK2           inhibitor         4
# 29:                  BARICITINIB      JAK2           inhibitor         4
# 30:                 DELGOCITINIB      JAK2           inhibitor         4
# 31:                 LESTAURTINIB      JAK2           inhibitor         4
# 32:                  MIDOSTAURIN     PRKCB           inhibitor         4
# 33:                  ENZASTAURIN     PRKCB           inhibitor         3
# 34:                RUBOXISTAURIN     PRKCB           inhibitor         3
# 35:                 DINOPROSTONE    PTGER4           activator         3
# 36:                    ROLEDUMAB       RHD           inhibitor         3   (new in the 2026-12-02 run)
# 37:                   RIVIPANSEL      SELL           inhibitor         3   (2026-12-01: row 36)
#                          drug_name gene_name mechanism_action_hm max_stage

### 2026-12-01 (tracker H7): expected-output comments updated from the rule A re-run log
### plots/tmp_logs_scorefix/rerun_coloc_rule_A_s58.Rout (2026-12-01 13:00); previous values in brackets ("2026-12-01 log"
### = an input-data dim that differed from an older comment, not a rule A change). Code unchanged. The chain runs lines
### 1-1415: the last code line is now 1378 (was 1376), so this note and the end of the last comment block lie beyond it.
### Notable: complex-only targets 42 -> 40 (CXCR2, PTGER4 now core); core direct pairs 34 -> 37; complex_only pair test
### n 287 -> 284 (84 supported); max5 complex support 84 -> 81; non-IBD drugs: 249 pairs / 50 genes / 222 drugs,
### concordant 71 drugs / 21 genes (+ ERAP2, ACVR2A, TFR2, PTGER4; LNPEP and STAT3 out).
### Pre-edit copy: scripts/deprecated/deprecated_step_58_annotate_drug_targets_from_otar_26.03_before_H7_comments_2026_12_01.R


###################################################################################################################
# EXPECTED OUTPUTS AFTER THE ROUTE 2 FIX (H7, 2026-12-02). Appended at the END so the line ranges the chains extract do
# not move. Earlier expected-output comments in this script are from runs BEFORE the fix (rule A / allele fix).
# Log: plots/tmp_logs_scorefix/rerun_coloc_r2fix_s58.Rout + rerun_coloc_r2fix_compare.Rout
# core n 331 in the genome universe (was 330); overlaps identical. approved direct core OR 12.07 (2.97-36.6), P 6.0e-4;
# approved direct_complex core OR 5.10, P 4.7e-7; phase 3/4 direct OR 4.16, P 0.019; phase 3/4 direct_complex OR 2.02, P 3.4e-3.
# noibd drug-gene pairs 249 (2 rows changed); IBD drug-target tables identical.
