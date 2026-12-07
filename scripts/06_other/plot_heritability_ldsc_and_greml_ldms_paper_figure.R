# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
########################################################################################
## PAPER FIGURE: SNP heritability on the liability scale, LDSC and GREML-LDMS side by side.
##
## Six panels in TWO COLUMNS - LDSC on the left, GREML-LDMS on the right - so the two
## methods are read across, each faceted by phenotype (IBD / CD / UC):
##
##          LDSC (left)                          GREML-LDMS (right)
##   row 1  a  h2, variants with MAF >= thr      b  h2, variants with MAF >= thr
##   row 2  c  number of variants                d  number of variants
##   row 3  e  proportion of h2 in IBD regions   f  h2 by LD group, and the total
##
## Rows 1 and 2 pair the same quantity and are forced onto a common y axis. Row 3 does not
## pair - those are each method's own extra. The GREML panels carry both the with-HLA and
## the no-HLA arm; the LDSC ones have no such split because every LDSC run here excludes the
## MHC (hm3_noMHC weights). So that the reader is not left to assume the LDSC bars are the
## with-HLA case, they are drawn in the SAME SOLID shade as the GREML no-HLA bars and
## share the one legend: shade = HLA, fill = phenotype, throughout the figure.
##
## ERROR BARS ARE 95% CONFIDENCE INTERVALS (estimate +/- 1.96 SE), not +/- 1 SE.
##
## Panels a, c and e reproduce plot_heritability_liability_scale_different_thresholds.R
## (step 47.1) except for the CI change and two fixes noted at the panel. Panels b, d and f
## are new; they are the paper-facing subset of
## collate_greml_ldms_heritability_tables.R (step 66 step 6).
##
## Inputs
##   LDSC   <ldsc>/heritability/*_eur_tier2_..._allarrays_..._liability_scale.log   (step 47.1)
##          <ldsc>/output/*.no_baseline_both_annotations.*.results                  (step 47.x)
##   GREML  <greml>/{greml_ldms,greml_ldms_nohla}/<ph>/<ph>_no_related_pcs_sex_array_greml*_8bin.hsq
##          <greml>/log/greml_no_related_pheno_<ph>_sex_array*_8bin_stdout
##          <greml>/{greml_ldms,greml_ldms_nohla}/grm/no_related_8bin/multi_GRMs.txt + *.grm.N.bin
##          (all written by step_66_run_heritability_with_GREML_LDMS_vs2.md)
##
## Outputs
##   plots/paper_figures/Supplementary_Figure_heritability_ldsc_and_greml_ldms_eur_tier2.png
##   plots/paper_tables/Source_data_heritability_ldsc_and_greml_ldms_eur_tier2.tsv
##       THE one table. LDSC, S-LDSC and GREML-LDMS-I, every stratum and every statistic,
##       plotted or not. It replaces the GREML-only supplementary tsv this script used to
##       write and Source_data_heritability_greml_ldms_eur_tier2.tsv from
##       collate_greml_ldms_heritability_tables.R. See PART 5 for the column blocks.
##   plots/paper_tables/Supplementary_table_heritability_greml_ldms_eur_tier2_paper.md
##       a rendering of that table for the step 66 write-up, nothing it does not contain
##
## Run (the whole file is valid R, so Rscript and an interactive paste both work):
##   # singularity exec iibdgc_postprocess_10_singularity.sif
##   MEM=1000
##   bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group \
##     Rscript ~/git/IIBDGC_GWAS/scripts/other/plot_heritability_ldsc_and_greml_ldms_paper_figure.R
##
########################################################################################
## WHAT IS AND IS NOT IN HERE, relative to collate_greml_ldms_heritability_tables.R.
##
## 1. COVARIATE SET. That script enumerates all 12 GREML runs (3 phenotypes x 2 variants x 2
##    covariate sets) because it is the diagnostic collation. THIS script keeps only the six
##    --qcovar PCs + --covar sex + array runs (COVSET=pcs_sex_array), with and without HLA.
##    The PCs-only runs stay in the diagnostic tables and are deliberately not shown here:
##    array is correlated with ancestry, imputation quality and, via the recruitment centres,
##    with case status, so the array+sex model is the one we are prepared to quote.
##
## 2. FREQUENCY AXIS. That script's panel a is the DISJOINT MAF bins ([0.001,0.005),
##    [0.005,0.01), ...), whose bars are not comparable to each other - each covers a
##    different slice of the frequency spectrum and a different number of variants. Here the
##    x axis is CUMULATIVE, h2 from every variant with MAF >= threshold, so the four bars
##    share an upper bound (MAF 0.5) and differ only in where they start. That is the same
##    axis as the LDSC panel immediately to its left, which is the whole point of putting the two
##    methods in one figure. The disjoint bins are still written to the table.
##
## 3. WHAT THE TWO METHODS ARE NOT. Panels a and b are not two estimates of the same number
##    and are not expected to agree:
##      - LDSC is run on the meta-analysis summary statistics over ~12.8M variants and is
##        anchored to an external LD reference; GREML-LDMS is run on 79,059 unrelated
##        individually-genotyped samples and estimates the GRM from the data itself.
##      - The LDSC "MAF >= x" set is the set of variants passed to munge; the GREML one is
##        the union of the LD x MAF bins at or above that threshold. Variants below MAF 0.001
##        are in neither.
##      - The LDSC runs here exclude the MHC via the hm3_noMHC weights regardless of panel;
##        the GREML "with HLA" arm includes it. That is why the HLA arm is drawn explicitly,
##        and why the LDSC bars take the no-HLA shade - the like-for-like GREML comparison
##        for any LDSC bar is the solid bar beside it, not the washed-out one.
##    Read them as two methods bracketing the same quantity, not as a replication.
##
## 4. SCALE. Everything in every panel is already on the liability scale when it is read,
##    and NO ESTIMATE IN THIS SCRIPT IS RESCALED. LDSC is asked for it directly
##    (--samp-prev / --pop-prev, and the line scraped is "Total Liability scale h2"); gcta is
##    given --prevalence and prints V(Gi)/Vp_L per component, which is what the GREML bars
##    sum. Both therefore carry the Lee et al. (2011) ascertainment-corrected transform
##    already, and applying it again would double-count.
##
##    The one derived quantity is the SE of a GREML bar. Panels b and f are sums over
##    components (MAF >= x, or an LD group), and gcta publishes an SE only for a single
##    component and for the grand total - nothing for an arbitrary subset. Those SEs come
##    from the delta method on the sampling variance/covariance matrix gcta prints to stdout
##    (so the step 5 logs must be kept, not just the .hsq), and that matrix is of the RAW
##    variance components, i.e. observed scale. Carrying the SE across costs one
##    multiplication by the per-run constant factor; the estimate needs no such thing. See
##    agg_row. The per-bin table needs neither, since gcta prints V(Gi)/Vp_L with its SE.
########################################################################################

library(data.table)
library(ggplot2)
library(ggpubr)

path_gwas <- "/path/to/ibdgwas/IIBDGC/"

ldsc  <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/annotation/ldscore/analysis_april2025/")
greml <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/greml/")

H2_DIR     <- paste0(ldsc, "heritability/")
ENRICH_DIR <- paste0(ldsc, "output/")

PAPER_TAB <- path.expand("~/git/IIBDGC_GWAS/plots/paper_tables/")
PAPER_FIG <- path.expand("~/git/IIBDGC_GWAS/plots/paper_figures/")

FIG <- paste0(PAPER_FIG, "Supplementary_Figure_heritability_ldsc_and_greml_ldms_eur_tier2.png")

## consistent across every IIBDGC paper figure
phenotype_colors <- c(CD = "#004488", UC = "#BB5566", IBD = "#DDAA33")

## NO HLA IS SOLID, with HLA is washed out - the no-HLA arm is the primary result, so it
## takes the primary shade. The GREML panels (b, d, f) carry both arms; the LDSC panels
## (a, c, e) are all no-HLA - the hm3_noMHC weights exclude the MHC from every LDSC run - so
## they too are drawn solid rather than left looking like the with-HLA case. One encoding,
## one legend, across the whole figure.
##
## THE ORDER OF hla_levels IS WHAT THE FIGURE AND THE TABLES ARE ORDERED BY. no_HLA first, so
## in the GREML panels (b, d, f) the no-HLA bar is the left of each dodged pair and the
## legend reads no-HLA then with-HLA. It is also the primary result and the solid shade, so
## first in every sense. Changing this one vector moves the bars, the legend and the row
## order of every output table together - nothing downstream hardcodes the order.
hla_levels <- c("no_HLA", "with_HLA")

hla_alpha  <- c(no_HLA = 1, with_HLA = 0.5)[hla_levels]
hla_labels <- c(no_HLA = "no HLA / MHC", with_HLA = "with HLA / MHC")[hla_levels]

## the LDSC bars' fixed arm. A factor over both levels so the alpha scale resolves it the
## same way it does in the GREML panels, i.e. to exactly the same transparency.
LDSC_HLA <- factor("no_HLA", levels = hla_levels)

## how the GREML-LDMS method is named everywhere the reader sees it (axis titles, legends,
## the figure caption). The runs are the LDMS-I ("individual", one GRM per LD x MAF bin)
## parameterisation, so the figure says so; the file and object names are left alone.
GREML_LAB <- "GREML-LDMS-I"

## every axis and legend label in the figure reads as words, not as identifiers
unscore <- function(x) gsub("_", " ", x)

## the four cumulative thresholds, shared by the LDSC and the GREML panels
maf_thresholds <- c("0.001", "0.005", "0.01", "0.05")

########################################################################################
## PART 1 - LDSC (panels a and c)
##
## Same file selection and same log scraping as
## plot_heritability_liability_scale_different_thresholds.R. One pass over the logs instead
## of six, but the field-by-field parsing is unchanged, including the "Ratio < 0" special
## case that ldsc prints instead of a number when the intercept is below 1.
########################################################################################

all_h2_logs <- list.files(H2_DIR)

files <- all_h2_logs
files <- files[grepl("_info_0.9", files)]
files <- files[grepl("rate_0.5", files)]
files <- files[grepl("eur_tier2", files)]
files <- files[grepl("allarrays", files)]
files <- files[!grepl("no_liability_scale", files)]

if (!length(files)) stop("no LDSC heritability logs matched in ", H2_DIR)

## one log -> one row
parse_ldsc_log <- function(f) {

    ln <- fread(paste0(H2_DIR, f), head = FALSE, fill = TRUE)$V1

    ## --- h2 and its SE, from "Total Liability scale h2: 0.2362 (0.015)" ---
    i <- grep("Total Liability scale h2", ln)
    if (!length(i)) return(NULL)
    tok <- strsplit(sub("Total Liability scale h2: ", "", ln[i[1]]), " ")[[1]]
    h2    <- as.numeric(tok[1])
    h2_se <- as.numeric(gsub("[()]", "", tok[2]))

    ## --- the same h2 BEFORE the Lee transform, "Total Observed scale h2: 0.1234 (0.008)".
    ## --- Carried so the liability figure in the table can be checked against the observed
    ## --- one and the transform re-derived; nothing in this script uses it to compute.
    ## ---
    ## --- IT IS USUALLY NOT IN THIS LOG. ldsc prints ONE h2 line and labels it by the scale it
    ## --- was ASKED for, so a --samp-prev/--pop-prev run writes the liability line and no
    ## --- observed one. The same run without those flags is a separate log in the same
    ## --- directory - exactly the ones the "no_liability_scale" filter above drops - so look
    ## --- there when this log has nothing, and leave the column blank if that log is absent.
    i <- grep("Total Observed scale h2", ln)
    obs_line <- if (length(i)) ln[i[1]] else NULL

    if (is.null(obs_line)) {
        sib <- sub("liability_scale", "no_liability_scale", f, fixed = TRUE)
        if (!identical(sib, f) && sib %in% all_h2_logs) {
            sl <- fread(paste0(H2_DIR, sib), head = FALSE, fill = TRUE)$V1
            k  <- grep("Total Observed scale h2", sl)
            if (length(k)) obs_line <- sl[k[1]]
        }
    }

    h2_obs <- NA_real_; h2_obs_se <- NA_real_
    if (!is.null(obs_line)) {
        tok <- strsplit(sub("Total Observed scale h2: ", "", obs_line), " ")[[1]]
        h2_obs    <- as.numeric(tok[1])
        h2_obs_se <- as.numeric(gsub("[()]", "", tok[2]))
    }

    ## --- variants actually used by the regression ---
    i <- grep("After merging with regression SNP LD", ln)
    nsnps <- if (length(i)) as.numeric(gsub("SNPs remain.", "",
                    sub("After merging with regression SNP LD, ", "", ln[i[1]]), fixed = TRUE)) else NA_real_

    ## --- intercept ---
    i <- grep("Intercept:", ln)
    intercept <- NA_real_; intercept_se <- NA_real_
    if (length(i)) {
        tok <- strsplit(sub("Intercept: ", "", ln[i[1]]), " ")[[1]]
        intercept    <- as.numeric(tok[1])
        intercept_se <- as.numeric(gsub("[()]", "", tok[2]))
    }

    ## --- ratio. ldsc prints "Ratio < 0 (usually indicates GC correction)." rather than a
    ## --- number when the intercept is below 1, so there is nothing to parse in that case.
    i <- grep("Ratio", ln)
    ratio <- NA_character_; ratio_se <- NA_character_
    if (length(i)) {
        tok <- strsplit(sub("Ratio: ", "", ln[i[1]]), " ")[[1]]
        if (identical(tok[1], "Ratio")) {
            ratio <- "<0"; ratio_se <- NA_character_
        } else {
            ratio    <- tok[1]
            ratio_se <- gsub("[()]", "", tok[2])
        }
    }

    i <- grep("Lambda GC", ln)
    lambda_gc <- if (length(i)) as.numeric(sub("Lambda GC: ", "", ln[i[1]])) else NA_real_

    i <- grep("Mean Chi", ln)
    chi_sqr <- if (length(i)) as.numeric(sub("Mean Chi\\^2: ", "", ln[i[1]])) else NA_real_

    ## --- which run this is. maf_threshold is the suffix after "_allarrays"; the baseline run
    ## --- carries no suffix and is the MAF >= 0.001 run (bin 1 starts at 0.001).
    maf_threshold <- sub(".*_eur_tier2_list_variants_rate_0.5_info_0.9.*_allarrays", "", f)
    maf_threshold <- sub("_maf_", "", maf_threshold)
    maf_threshold <- sub("_heritability_estimation_liability_scale.log", "", maf_threshold, fixed = TRUE)
    if (!nzchar(maf_threshold)) maf_threshold <- "0.001"

    weights_reference <- sub("_.*", "", sub(".*_eur_tier2_list_variants_rate_0.5_info_0.9_", "", f))

    data.table(file = f,
               pheno = toupper(sub("_eur_tier2.*", "", f)),
               weights_reference = weights_reference,
               maf_threshold = maf_threshold,
               h2 = h2, h2_se = h2_se, h2_obs = h2_obs, h2_obs_se = h2_obs_se, nsnps = nsnps,
               intercept = intercept, intercept_se = intercept_se,
               lambda_gc = lambda_gc, chi_sqr = chi_sqr,
               ratio = ratio, ratio_se = ratio_se)
}

ldsc_h2 <- rbindlist(lapply(files, parse_ldsc_log), fill = TRUE)

## Say so once, rather than shipping a silently empty column. The h2_observed columns of the
## LDSC rows are the only thing affected - the figure and every liability-scale number are not.
if (all(is.na(ldsc_h2$h2_obs))) {
    warning("no observed-scale LDSC h2 found: neither the liability logs nor a sibling named ",
            "by substituting \"no_liability_scale\" for \"liability_scale\" carries a ",
            "\"Total Observed scale h2\" line, so h2_observed/se_observed will be blank on ",
            "the LDSC rows. Adjust the sibling name in parse_ldsc_log if those runs are ",
            "named differently in ", H2_DIR)
}

ldsc_h2[, intercept_pvalue := pnorm((intercept - 1) / intercept_se, lower.tail = FALSE)]
ldsc_h2[, pheno         := factor(pheno, levels = c("IBD", "CD", "UC"))]
ldsc_h2[, maf_threshold := factor(maf_threshold, levels = maf_thresholds)]
ldsc_h2 <- ldsc_h2[order(pheno, weights_reference, maf_threshold)]

## the figure uses the full variant set; the hm3 subset stays in the table for reference
## (it is the comparison in investigate_effect_of_using_different_ld_hm3_in_genetic_correlation.R)
ldsc_fig <- ldsc_h2[weights_reference == "allarrays"]

if (!nrow(ldsc_fig)) stop("no allarrays LDSC runs found - panels a and c would be empty")

########################################################################################
## PART 2 - LDSC partitioned h2 inside the IBD regions (panel e)
########################################################################################

efiles <- list.files(ENRICH_DIR)
efiles <- efiles[grepl(".results", efiles, fixed = TRUE)]
efiles <- efiles[grepl("no_baseline_both_annotations", efiles)]
efiles <- efiles[!grepl("annotations.files", efiles, fixed = TRUE)]

enrich <- rbindlist(lapply(efiles, function(f) {
    tmp <- fread(paste0(ENRICH_DIR, f), head = TRUE)
    tmp[, pheno := toupper(sub(".no_baseline_both_annotations.*", "", f))]
    cls <- sub(".files_version_april2025.results", "", sub(".*baseline_both_annotations.", "", f), fixed = TRUE)
    ## the two rows of a .results file are, in order, inside then outside the annotation
    tmp[, class := paste0(c("inside_", "outside_"), cls)]
    tmp
}), fill = TRUE)

enrich[, pheno := factor(pheno, levels = c("IBD", "CD", "UC"))]

## The .results header is fixed except for the three coefficient (tau) columns, which ldsc
## writes only when it was run with --print-coefficients. Read whatever is there and leave the
## rest blank, rather than failing on a set of files that predates that flag.
col_or_na <- function(d, nm) if (nm %in% names(d)) d[[nm]] else rep(NA_real_, nrow(d))

enrich[, `:=`(prop_snps      = col_or_na(enrich, "Prop._SNPs"),
              enrichment     = col_or_na(enrich, "Enrichment"),
              enrichment_se  = col_or_na(enrich, "Enrichment_std_error"),
              enrichment_p   = col_or_na(enrich, "Enrichment_p"),
              coefficient    = col_or_na(enrich, "Coefficient"),
              coefficient_se = col_or_na(enrich, "Coefficient_std_error"),
              coefficient_z  = col_or_na(enrich, "Coefficient_z-score"))]

enrich[, regions := sub("outside_ibd_", "", sub("inside_ibd_", "", class))]
enrich[regions == "regions", regions := "all_regions"]

## The winners'-curse annotation is the all-regions set with the regions most likely affected
## by winner's curse dropped. Whatever the file calls it, it does not parse to one of the two
## names below, so before this it fell outside the factor levels and its bars drew with an NA
## x label. Name it explicitly instead.
##
## NO LITERAL NEWLINE IN THE LEVEL. This label used to be "all_regions_\n(no_winners_curse)",
## the line break put there so the axis tick would wrap. But the level is also what panel e
## writes into the "stratum" column of the source-data tsv, and that file is written with
## quote = FALSE, so the newline went into the file raw and split those six rows across two
## physical lines. Every strict tsv reader then stopped or mis-parsed AT THAT POINT, which is
## before the GREML rows (panels b, d and f) - fread returned 26 of the 108 rows and no GREML
## at all. The wrap belongs to the axis, not to the data, so it now lives in the labeller
## (wrap_regions, at panel e) and the level stays a single line.
enrich[grepl("winner", regions), regions := "all_regions_(no_winners_curse)"]

region_levels <- c("old_regions", "all_regions", "all_regions_(no_winners_curse)")

## anything still unaccounted for would again silently draw as NA, so say so rather than plot it
if (length(setdiff(unique(enrich$regions), region_levels))) {
    warning("panel e: region sets not in region_levels, their bars will have an NA x label: ",
            paste(setdiff(unique(enrich$regions), region_levels), collapse = "; "))
}

enrich[, regions := factor(regions, levels = region_levels)]

## Panel e's x tick labels. unscore turns the on-disk underscores into words; the sub puts the
## winners'-curse qualifier on its own line so the tick fits, the one place that line break is
## wanted. Applied by scale_x_discrete, so it never touches the data or the output tables.
wrap_regions <- function(x) unscore(sub("_(", "_\n(", x, fixed = TRUE))

enrich[, localization := sub("_ibd.*", "", class)]
enrich[localization == "inside", localization := paste(localization, pheno, sep = "_")]

loc_colors <- c(inside_CD = "#004488", inside_UC = "#BB5566", inside_IBD = "#DDAA33", outside = "grey")

########################################################################################
## PART 3 - GREML-LDMS, the six pcs_sex_array runs (panels b, d and f)
##
## Parsers and the liability / delta-method maths are the same as
## collate_greml_ldms_heritability_tables.R - see its header for why each is as it is. Kept
## inline rather than sourced so this script regenerates the figure on its own.
########################################################################################

## hla_levels, so the runs are read and reported in the same order the figure plots them.
## root and sfx below are keyed off the VALUE, not the position, so the order is free to change.
runs <- CJ(pheno = c("ibd", "cd", "uc"), hla = hla_levels, sorted = FALSE)

runs[, prevalence := c(ibd = 0.007, cd = 0.003, uc = 0.004)[pheno]]

## step 5's naming for COVSET=pcs_sex_array:
##   --out  <root>/<ph>/<ph>_no_related_pcs_sex_array_greml<sfx>_8bin
##   -o     <log>/greml_no_related_pheno_<ph>_sex_array<sfx>_8bin_stdout
runs[, `:=`(root = ifelse(hla == "with_HLA", "greml_ldms", "greml_ldms_nohla"),
            sfx  = ifelse(hla == "with_HLA", "", "_nohla"))]

runs[, `:=`(
    hsq     = paste0(greml, root, "/", pheno, "/", pheno, "_no_related_pcs_sex_array_greml", sfx, "_8bin.hsq"),
    log     = paste0(greml, "log/greml_no_related_pheno_", pheno, "_sex_array", sfx, "_8bin_stdout"),
    grm_dir = paste0(greml, root, "/grm/no_related_8bin/")
)]

runs[, run := paste0(toupper(pheno), " (", hla_labels[hla], ", PCs+sex+array)")]

## intercept + 10 PCs + 1 sex df + (n_array - 1) array df. cd has 8 arrays (humanomniexpress
## is dropped in create_pheno_cov_files_for_greml.R), uc and ibd have 9. A mismatch means
## gcta did not read --covar, i.e. the run is not the model we think it is.
runs[, n_fixed_expected := ifelse(pheno == "cd", 19L, 20L)]

maf_levels <- data.table(
    maf       = 1:4,
    maf_bin   = c("[0.001,0.005)", "[0.005,0.01)", "[0.01,0.05)", "[0.05,0.5]"),
    maf_class = c("very rare", "rare", "low-frequency", "common"),
    maf_min   = c(0.001, 0.005, 0.01, 0.05)
)

ld_levels <- data.table(ld = 1:2, ld_group = c("LD1 (low)", "LD2 (high)"))

TOTAL_LAB <- "Total (MAF >= 0.001)"

## multi_GRMs.txt is the only authoritative component -> (LD group, MAF bin) map. Labels are
## parsed from the basename so both group${g}_maf${m} and ldpool${p}_maf${m} work.
parse_multi_grm <- function(dir) {

    f <- file.path(dir, "multi_GRMs.txt")
    if (!file.exists(f)) return(NULL)

    prefixes <- trimws(readLines(f, warn = FALSE))
    prefixes <- prefixes[nzchar(prefixes)]
    if (!length(prefixes)) return(NULL)

    base <- basename(prefixes)
    ld   <- as.integer(sub(".*(?:score_snp_)?(?:group|ldpool|ld)([0-9]+)_maf[0-9]+$", "\\1", base))
    maf  <- as.integer(sub(".*_maf([0-9]+)$", "\\1", base))

    if (anyNA(ld) || anyNA(maf)) {
        stop("could not parse ld/maf labels from multi_GRMs.txt basenames in ", dir,
             " - first entry: ", base[1])
    }

    data.table(comp = seq_along(prefixes), prefix = prefixes, ld = ld, maf = maf)
}

## SNPs in a GRM = first value of .grm.N.bin, float32 (gcta's ReadGRMBin reads size 4 numeric,
## NOT int32 - as int it comes back as nonsense).
read_grm_nsnp <- function(prefix) {
    f <- paste0(prefix, ".grm.N.bin")
    if (!file.exists(f)) return(NA_real_)
    con <- file(f, "rb"); on.exit(close(con))
    readBin(con, what = numeric(), n = 1, size = 4)
}

## .hsq is tab separated but ragged (2 and 3 column rows), so readLines rather than fread
parse_hsq <- function(f) {

    if (!file.exists(f)) return(NULL)

    ln <- readLines(f, warn = FALSE)
    ln <- ln[nzchar(trimws(ln))]
    sp <- strsplit(ln, "\t")

    key <- vapply(sp, function(x) trimws(x[1]), character(1))
    val <- suppressWarnings(as.numeric(vapply(sp, function(x) if (length(x) > 1) trimws(x[2]) else NA_character_, character(1))))
    se  <- suppressWarnings(as.numeric(vapply(sp, function(x) if (length(x) > 2) trimws(x[3]) else NA_character_, character(1))))

    get <- function(k, what = "val") {
        i <- match(k, key)
        if (is.na(i)) return(NA_real_)
        if (what == "val") val[i] else se[i]
    }

    ncomp_g <- sum(grepl("^V\\(G[0-9]+\\)$", key))

    list(ncomp_g      = ncomp_g,
         v            = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)", i)), numeric(1)),
         v_se         = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)", i), "se"), numeric(1)),
         ve           = get("V(e)"),
         ratio        = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp", i)), numeric(1)),
         ratio_se     = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp", i), "se"), numeric(1)),
         ratio_L      = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp_L", i)), numeric(1)),
         ratio_L_se   = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp_L", i), "se"), numeric(1)),
         sum_ratio    = get("Sum of V(G)/Vp"),
         sum_L        = get("Sum of V(G)_L/Vp"),
         logL         = get("logL"),
         n            = get("n"))
}

## stdout log -> sampling var/cov matrix (needed for every aggregate SE), K, P, fixed-effect
## count and the convergence line
parse_log <- function(f, ncomp) {

    out <- list(vcov = NULL, K = NA_real_, P = NA_real_, n_fixed = NA_real_,
                error = NA_character_, converged = NA)

    if (!file.exists(f)) return(out)

    ln <- readLines(f, warn = FALSE)

    i <- grep("observations,.*fixed effect", ln)
    if (length(i)) out$n_fixed <- as.numeric(sub(".*, ([0-9]+) fixed effect.*", "\\1", ln[i[1]]))

    i <- grep("Proportion of cases in the sample", ln)
    if (length(i)) {
        out$P <- as.numeric(sub(".*Proportion of cases in the sample = ([0-9.eE+-]+).*", "\\1", ln[i[1]]))
        out$K <- as.numeric(sub(".*disease prevalence = ([0-9.eE+-]+).*", "\\1", ln[i[1]]))
    }

    i <- grep("^Error:", ln)
    if (length(i)) out$error <- trimws(ln[i[1]])
    out$converged <- any(grepl("Log-likelihood ratio converged", ln))

    i <- grep("Sampling variance/covariance of the estimates of variance components", ln)
    if (length(i)) {
        rows <- list(); j <- i[1] + 1
        while (j <= length(ln) && length(rows) < ncomp) {
            tok <- suppressWarnings(as.numeric(strsplit(trimws(ln[j]), "[[:space:]]+")[[1]]))
            if (length(tok) != ncomp || anyNA(tok)) break
            rows[[length(rows) + 1]] <- tok
            j <- j + 1
        }
        if (length(rows) == ncomp) out$vcov <- do.call(rbind, rows)
    }

    out
}

## Lee et al. 2011, ascertainment-corrected. K = population prevalence, P = case proportion.
liab_factor <- function(K, P) {
    z <- dnorm(qnorm(1 - K))
    (K * (1 - K))^2 / (z^2 * P * (1 - P))
}

## h2 = sum(v[S]) / Vp with the delta-method SE from the sampling covariance matrix C.
##   d h2 / d v_j = (1{j in S} - h2) / Vp,  var(h2) = g' C g
## S indexes the genetic components; the residual is the last entry of v_all and of C.
delta_h2 <- function(v_all, C, S) {

    Vp  <- sum(v_all)
    ind <- rep(0, length(v_all)); ind[S] <- 1
    h2  <- sum(v_all[S]) / Vp

    se <- NA_real_
    if (!is.null(C)) {
        g  <- (ind - h2) / Vp
        vr <- as.numeric(t(g) %*% C %*% g)
        se <- if (is.finite(vr) && vr >= 0) sqrt(vr) else NA_real_
    }

    c(h2 = h2, se = se)
}

## One tidy row for a subset S of genetic components.
##
## THE ESTIMATE IS NOT RESCALED. gcta already applies the Lee transform and prints
## V(Gi)/Vp_L per component, so h2 for a subset is just the sum of those - nothing to add.
##
## THE SE IS the one thing that has to be rescaled, and only because gcta gives no SE for a
## subset sum: the sampling variance/covariance matrix it prints is of the raw variance
## components, i.e. observed scale, so the delta method lands on the observed scale and has
## to be carried across by the same constant factor. fac is that factor, read off the .hsq
## (Sum of V(G)_L/Vp over Sum of V(G)/Vp) rather than recomputed, and cross-checked against
## the closed form per run. The transform is a multiplication by a per-run constant, so it
## commutes with summing: fac * sum(v[S])/Vp equals sum(ratio_L[S]) to printing precision,
## and z = estimate/SE is the same on either scale.
agg_row <- function(r, S, fac, ...) {

    o  <- delta_h2(r$v_all, r$vcov, S)
    se <- unname(o["se"]) * fac
    h2 <- sum(r$ratio_L[S])
    z  <- h2 / se

    data.table(...,
               n_bins     = length(S),
               nsnp       = sum(r$map$nsnp[S]),
               h2_liab    = h2,
               h2_liab_se = se,
               ## the same sum before the Lee transform - delta_h2 works on the raw variance
               ## components, so this is what fac was applied to, and the pair documents it
               h2_obs     = unname(o["h2"]),
               h2_obs_se  = unname(o["se"]),
               z          = z,
               p_one_sided = pnorm(z, lower.tail = FALSE),
               p_two_sided = 2 * pnorm(abs(z), lower.tail = FALSE),
               ## p underflows to 0 above z ~ 38, which the common bins exceed
               minus_log10_p_one_sided = -pnorm(z, lower.tail = FALSE, log.p = TRUE) / log(10))
}

greml_cum <- list(); greml_bin <- list(); greml_ld <- list(); greml_perbin <- list(); greml_qc <- list()

for (k in seq_len(nrow(runs))) {

    rr <- runs[k]
    message("=== ", rr$run, " ===")

    hsq <- parse_hsq(rr$hsq)
    if (is.null(hsq)) {
        message("  no .hsq - run missing or still running: ", rr$hsq)
        next
    }

    map <- parse_multi_grm(rr$grm_dir)
    if (is.null(map)) stop("no multi_GRMs.txt in ", rr$grm_dir,
                           " - the component -> (LD, MAF) map is not recoverable")
    if (nrow(map) != hsq$ncomp_g) {
        stop("multi_GRMs.txt lists ", nrow(map), " GRMs but the .hsq has ", hsq$ncomp_g,
             " V(G) components for ", rr$run, " - the component map would be wrong")
    }

    map[, nsnp := vapply(prefix, read_grm_nsnp, numeric(1))]
    map <- merge(map, maf_levels, by = "maf", all.x = TRUE, sort = FALSE)
    map <- merge(map, ld_levels,  by = "ld",  all.x = TRUE, sort = FALSE)
    map <- map[order(comp)]

    lg <- parse_log(rr$log, ncomp = hsq$ncomp_g + 1L)

    if (is.null(lg$vcov)) {
        message("  WARNING no sampling variance/covariance matrix in ", rr$log,
                " - the error bars in panels b and f are sums of components, so they will be NA")
    }

    ## The observed -> liability factor, needed ONLY to carry the delta-method SEs across
    ## (see agg_row); no estimate is rescaled by it. Read off the .hsq rather than
    ## recomputed, then cross-checked against the Lee et al. closed form.
    fac <- hsq$sum_L / hsq$sum_ratio
    P   <- lg$P
    K   <- if (!is.na(lg$K)) lg$K else rr$prevalence

    if (!is.na(P)) {
        fac_closed <- liab_factor(K, P)
        if (abs(fac - fac_closed) / fac > 0.01) {
            stop("liability factor from .hsq (", signif(fac, 6), ") disagrees with the Lee et al. ",
                 "closed form at K=", K, ", P=", signif(P, 6), " (", signif(fac_closed, 6), ") ",
                 "for ", rr$run, " - do not plot these numbers until this is understood.")
        }
    }

    ## ratio_L is gcta's own V(Gi)/Vp_L, i.e. already on the liability scale - that is what
    ## agg_row sums for the estimate. v_all/vcov are the raw components, used for the SE only.
    r <- list(v_all = c(hsq$v, hsq$ve), vcov = lg$vcov, map = map, ratio_L = hsq$ratio_L)

    keys <- list(run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, prevalence = K)

    ## ---- panels b and d: cumulative, h2 from every variant with MAF >= threshold ----
    for (m in maf_levels$maf) {
        S <- map[maf >= m, comp]
        if (!length(S)) next
        greml_cum[[length(greml_cum) + 1]] <- do.call(agg_row, c(
            list(r, S, fac), keys, list(maf_threshold = as.character(maf_levels[maf == m, maf_min]))))
    }

    ## ---- panel f: the two LD groups and the grand total ----
    for (g in ld_levels$ld) {
        S <- map[ld == g, comp]
        if (!length(S)) next
        greml_ld[[length(greml_ld) + 1]] <- do.call(agg_row, c(
            list(r, S, fac), keys, list(stratum = ld_levels[ld == g, ld_group])))
    }
    greml_ld[[length(greml_ld) + 1]] <- do.call(agg_row, c(
        list(r, map$comp, fac), keys, list(stratum = TOTAL_LAB)))

    ## ---- table only: the disjoint MAF bins, not plotted (see note 2 in the header) ----
    for (m in maf_levels$maf) {
        S <- map[maf == m, comp]
        if (!length(S)) next
        greml_bin[[length(greml_bin) + 1]] <- do.call(agg_row, c(
            list(r, S, fac), keys,
            list(maf_bin = maf_levels[maf == m, maf_bin], maf_class = maf_levels[maf == m, maf_class])))
    }

    ## ---- table only: the individual LD x MAF bins ----
    ## A single component is the one case where gcta prints BOTH the liability estimate and
    ## its SE (V(Gi)/Vp_L), so nothing here is derived - fac is not involved at all.
    pb <- copy(map)
    pb[, `:=`(run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, prevalence = K,
              h2_liab = hsq$ratio_L, h2_liab_se = hsq$ratio_L_se,
              ## V(Gi)/Vp, the same component before the Lee transform, also printed with its SE
              h2_obs  = hsq$ratio,   h2_obs_se  = hsq$ratio_se)]
    pb[, z := h2_liab / h2_liab_se]
    pb[, `:=`(p_one_sided = pnorm(z, lower.tail = FALSE),
              p_two_sided = 2 * pnorm(abs(z), lower.tail = FALSE),
              minus_log10_p_one_sided = -pnorm(z, lower.tail = FALSE, log.p = TRUE) / log(10),
              pct_of_total_h2 = 100 * h2_liab / hsq$sum_L)]
    greml_perbin[[length(greml_perbin) + 1]] <- pb[, .(run, pheno, hla, prevalence, comp,
        ld_group, maf_bin, maf_class, nsnp, h2_liab, h2_liab_se, h2_obs, h2_obs_se,
        z, p_one_sided, p_two_sided, minus_log10_p_one_sided, pct_of_total_h2)]

    ## ---- QC, so a bad run cannot reach the figure unnoticed ----
    greml_qc[[length(greml_qc) + 1]] <- data.table(
        run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, prevalence = K,
        status = if (!is.na(lg$error)) paste("ERROR:", lg$error)
                 else if (isTRUE(lg$converged)) "converged" else "no convergence line in log",
        n = hsq$n, n_bins = hsq$ncomp_g,
        n_fixed = lg$n_fixed, n_fixed_expected = rr$n_fixed_expected,
        n_fixed_ok = isTRUE(lg$n_fixed == rr$n_fixed_expected),
        vcov_available = !is.null(lg$vcov),
        final_any_negative = any(hsq$v < 0),
        case_proportion = P)
}

greml_cum    <- if (length(greml_cum))    rbindlist(greml_cum,    fill = TRUE) else data.table()
greml_bin    <- if (length(greml_bin))    rbindlist(greml_bin,    fill = TRUE) else data.table()
greml_ld     <- if (length(greml_ld))     rbindlist(greml_ld,     fill = TRUE) else data.table()
greml_perbin <- if (length(greml_perbin)) rbindlist(greml_perbin, fill = TRUE) else data.table()
greml_qc     <- if (length(greml_qc))     rbindlist(greml_qc,     fill = TRUE) else data.table()

if (!nrow(greml_cum)) stop("none of the six pcs_sex_array GREML runs produced a readable .hsq")

if (nrow(greml_qc) < nrow(runs)) {
    warning("only ", nrow(greml_qc), " of ", nrow(runs), " pcs_sex_array runs were read - ",
            "the figure will be missing bars: ",
            paste(setdiff(runs$run, greml_qc$run), collapse = "; "))
}
if (any(!greml_qc$n_fixed_ok)) {
    warning("these runs do not have the expected number of fixed effects, i.e. gcta may not ",
            "have read --covar - they are NOT the PCs+sex+array model: ",
            paste(greml_qc[n_fixed_ok == FALSE, run], collapse = "; "))
}
if (any(greml_qc$status != "converged")) {
    warning("these runs did not report convergence: ",
            paste(greml_qc[status != "converged", run], collapse = "; "))
}

set_levels <- function(d) {
    if ("pheno"         %in% names(d)) d[, pheno := factor(pheno, levels = c("IBD", "CD", "UC"))]
    if ("hla"           %in% names(d)) d[, hla   := factor(hla, levels = hla_levels)]
    if ("maf_threshold" %in% names(d)) d[, maf_threshold := factor(maf_threshold, levels = maf_thresholds)]
    if ("maf_bin"       %in% names(d)) d[, maf_bin := factor(maf_bin, levels = maf_levels$maf_bin)]
    if ("maf_class"     %in% names(d)) d[, maf_class := factor(maf_class, levels = maf_levels$maf_class)]
    if ("ld_group"      %in% names(d)) d[, ld_group := factor(ld_group, levels = ld_levels$ld_group)]
    if ("stratum"       %in% names(d)) d[, stratum := factor(stratum, levels = c(ld_levels$ld_group, TOTAL_LAB))]
    d
}

greml_cum    <- set_levels(greml_cum)[order(hla, pheno, maf_threshold)]
greml_bin    <- set_levels(greml_bin)[order(hla, pheno, maf_bin)]
greml_ld     <- set_levels(greml_ld)[order(hla, pheno, stratum)]
greml_perbin <- set_levels(greml_perbin)[order(hla, pheno, ld_group, maf_bin)]
greml_qc     <- set_levels(greml_qc)[order(hla, pheno)]

########################################################################################
## PART 4 - the figure
##
## LAYOUT: two columns, LDSC on the left and GREML-LDMS on the right, three rows, so the
## comparable panels sit side by side and are read across:
##      a  LDSC h2                | b  GREML h2
##      c  LDSC variant count     | d  GREML variant count
##      e  LDSC h2 in IBD regions | f  GREML h2 by LD group
## Row 3 is the one that does not pair - those are each method's own extra.
##
## Because a reader WILL compare bar heights across a row, the two h2 panels and the two
## count panels are forced onto a COMMON Y RANGE (h2_lim / n_lim below). Letting ggplot pick
## each panel's range independently would make a 0.18 bar look the same height as a 0.31 one.
##
## The LDSC panels keep the step 47.1 look: bars filled by phenotype, faceted by phenotype,
## no legend. The GREML panels add the HLA arm as a second dodged bar per x position,
## distinguished by transparency, with one shared legend under the whole figure.
##
## SHADE MEANS HLA EVERYWHERE, including the left column. The LDSC runs all use the
## hm3_noMHC weights, so all three LDSC panels are drawn at the no-HLA opacity, i.e. solid;
## the legend below the figure therefore applies to both columns, and a washed-out bar
## anywhere in the figure is a with-HLA bar.
##
## ERROR BARS ARE 95% CONFIDENCE INTERVALS, estimate +/- 1.96 SE, NOT +/- 1 SE. They are
## conditional on the assumed prevalence K; the uncertainty in K is not in them and is larger
## (step 6's greml_ldms_h2_prevalence_sensitivity.tsv).
########################################################################################

dodge <- position_dodge(0.9)

Z95 <- 1.96

## ROW SPACING. The margins are deliberately ASYMMETRIC top to bottom. With equal 0.5 cm
## margins the x axis title of a panel ended up nearer the panel in the row below than its
## own tick labels - the 45-degree labels leave a wedge of whitespace between the axis and
## the title, so the title reads as if it belonged to the wrong row. So: the title is pulled
## up towards its own axis (a small axis.title.x top margin), and the space it used to have
## above it is moved below it, into a bigger bottom plot margin. The figure height grows to
## match (see ggsave) so the extra separation comes out of empty space, not out of the panels.
base_theme <- theme(axis.text.x  = element_text(angle = 45, hjust = 1),
                    axis.title.x = element_text(margin = margin(t = 1, b = 0, unit = "pt")),
                    plot.margin  = unit(c(0.25, 0.5, 1.1, 0.5), "cm"),
                    legend.position = "none")

## Panels a, b, c and d on top of that. Their tick labels are four short numbers, so the
## 45-degree rotation leaves a triangular wedge of whitespace between the axis and the axis
## title and the title floats away from the panel it belongs to. A negative top margin pulls
## it back up into that wedge, where there is nothing to collide with. Panels e and f are
## left on base_theme: their labels are long ("all regions no winners curse", "LD2 (high)"),
## they fill the wedge, and a negative margin there would run the title into them.
tight_x_title <- theme(axis.title.x = element_text(margin = margin(t = -8, b = 0, unit = "pt")))

## Common y ranges for the two paired rows, taken over BOTH methods so the left and right
## panels of a row are directly comparable. Computed off the CI tops, not the estimates.
h2_lim <- c(0, max(ldsc_fig[, h2 + Z95 * h2_se],
                   greml_cum[, h2_liab + Z95 * h2_liab_se],
                   greml_ld[,  h2_liab + Z95 * h2_liab_se], na.rm = TRUE) * 1.04)

n_lim  <- c(0, max(ldsc_fig$nsnps, greml_cum$nsnp, na.rm = TRUE) * 1.04)

## ------------------------------------------------- a (row 1, left): LDSC h2
## alpha is fixed at the no-HLA level, not mapped to anything in the data: these runs use the
## hm3_noMHC weights, so the bar means the same thing as a solid GREML bar and is drawn
## the same way. drop = FALSE keeps the unused with_HLA level so the shade is identical to
## the one panel b gives it. The error bars are put back to full opacity, as in panel b.
p1 <- ggplot(ldsc_fig, aes(x = maf_threshold, y = h2, fill = pheno, alpha = LDSC_HLA)) +
    geom_bar(stat = "identity", color = "black", position = dodge) +
    geom_errorbar(aes(ymin = h2 - Z95 * h2_se, ymax = h2 + Z95 * h2_se),
                  width = .2, position = dodge, alpha = 1) +
    facet_grid(, vars(pheno)) +
    base_theme + tight_x_title +
    coord_cartesian(ylim = h2_lim) +
    labs(y = "LDSC\nvariant heritability\n(liability scale)", x = "MAF threshold") +
    scale_fill_manual(values = phenotype_colors) +
    scale_alpha_manual(values = hla_alpha, labels = hla_labels, name = NULL, drop = FALSE)

## ------------------------------------------------- c (row 2, left): LDSC variant count
## Two departures from step 47.1, both fixes rather than changes of content: that version
## drew h2 +/- h2_se error bars on a variant-count axis (a copy-paste from the h2 panel, the
## bars were microscopic next to 1e7) and labelled the axis log10 while plotting the raw count.
p2 <- ggplot(ldsc_fig, aes(x = maf_threshold, y = nsnps, fill = pheno, alpha = LDSC_HLA)) +
    geom_bar(stat = "identity", color = "black", position = dodge) +
    facet_grid(, vars(pheno)) +
    base_theme + tight_x_title +
    coord_cartesian(ylim = n_lim) +
    labs(y = "LDSC\nnumber of variants", x = "MAF threshold") +
    scale_y_continuous(labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)) +
    scale_fill_manual(values = phenotype_colors) +
    scale_alpha_manual(values = hla_alpha, labels = hla_labels, name = NULL, drop = FALSE)

## ------------------------------------- e (row 3, left): LDSC h2 inside the IBD regions
## Same no-HLA shading as the other two LDSC panels - this is partitioned h2 from the same
## MHC-excluding runs, so the IBD regions here are the IBD regions minus the MHC.
p3 <- ggplot(enrich, aes(x = regions, y = Prop._h2, fill = localization, alpha = LDSC_HLA)) +
    geom_bar(stat = "identity", color = "black", position = position_fill(reverse = TRUE)) +
    facet_grid(, vars(pheno)) +
    base_theme +
    labs(y = "LDSC\nproportion of variant\nheritability in IBD regions", x = "Region set") +
    ## underscores are how the annotations are named on disk, not how an axis should read.
    ## wrap_regions additionally breaks the winners'-curse tick onto two lines - that break is
    ## a property of the tick label only and is deliberately NOT in the factor level, so it
    ## cannot leak into the source-data tsv (see the note where region_levels is defined).
    scale_x_discrete(labels = wrap_regions) +
    scale_fill_manual(values = loc_colors, labels = unscore) +
    scale_alpha_manual(values = hla_alpha, labels = hla_labels, name = NULL, drop = FALSE)

## --------------------------- b (row 1, right): GREML h2, cumulative MAF threshold
p4 <- ggplot(greml_cum, aes(x = maf_threshold, y = h2_liab, fill = pheno, alpha = hla, group = hla)) +
    geom_bar(stat = "identity", color = "black", position = dodge) +
    geom_errorbar(aes(ymin = h2_liab - Z95 * h2_liab_se, ymax = h2_liab + Z95 * h2_liab_se),
                  width = .2, position = dodge, alpha = 1) +
    facet_grid(, vars(pheno)) +
    base_theme + tight_x_title +
    coord_cartesian(ylim = h2_lim) +
    labs(y = paste0(GREML_LAB, "\nvariant heritability\n(liability scale)"), x = "MAF threshold") +
    scale_fill_manual(values = phenotype_colors) +
    scale_alpha_manual(values = hla_alpha, labels = hla_labels, name = NULL) +
    guides(fill = "none", alpha = guide_legend(override.aes = list(fill = "grey40", color = "black")))

## ------------------------------------------- d (row 2, right): GREML variant count
p5 <- ggplot(greml_cum, aes(x = maf_threshold, y = nsnp, fill = pheno, alpha = hla, group = hla)) +
    geom_bar(stat = "identity", color = "black", position = dodge) +
    facet_grid(, vars(pheno)) +
    base_theme + tight_x_title +
    coord_cartesian(ylim = n_lim) +
    labs(y = paste0(GREML_LAB, "\nnumber of variants"), x = "MAF threshold") +
    scale_y_continuous(labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)) +
    scale_fill_manual(values = phenotype_colors) +
    scale_alpha_manual(values = hla_alpha, labels = hla_labels, name = NULL)

## -------------------------------------------- f (row 3, right): GREML by LD group
## Same y range as panel b, so the LD groups can be read against the totals above them.
p6 <- ggplot(greml_ld, aes(x = stratum, y = h2_liab, fill = pheno, alpha = hla, group = hla)) +
    geom_bar(stat = "identity", color = "black", position = dodge) +
    geom_errorbar(aes(ymin = h2_liab - Z95 * h2_liab_se, ymax = h2_liab + Z95 * h2_liab_se),
                  width = .2, position = dodge, alpha = 1) +
    facet_grid(, vars(pheno)) +
    base_theme +
    coord_cartesian(ylim = h2_lim) +
    labs(y = paste0(GREML_LAB, "\nvariant heritability\n(liability scale)"), x = "LD group") +
    ## the full stratum name is kept in the tables; on the axis it only has to fit
    scale_x_discrete(labels = c(ld_levels$ld_group, "Total")) +
    scale_fill_manual(values = phenotype_colors) +
    scale_alpha_manual(values = hla_alpha, labels = hla_labels, name = NULL)

## One legend for the whole figure, taken from the first GREML panel. Passing it as
## legend.grob keeps every panel legend-free and therefore the same plotting size, which is
## what align="hv" needs to line the grid up.
hla_legend <- get_legend(p4 + theme(legend.position = "bottom"))

## Row-major: the pair that belongs together is passed together, so a|b are the two h2
## panels, c|d the two counts, e|f the method-specific extras. Labels follow that order.
p <- ggarrange(p1, p4,
               p2, p5,
               p3, p6,
               ncol = 2, nrow = 3, align = "hv",
               labels = c("a", "b", "c", "d", "e", "f"),
               common.legend = TRUE, legend = "bottom", legend.grob = hla_legend)

## The caption below is KEPT BUT NOT DRAWN - it goes in the manuscript's figure legend
## instead, so the panel grid is not paying for two lines of type it does not need. Uncomment
## the block to put it back on the device (two lines, not one: at 190 mm the single-line
## version overruns it).
## p <- annotate_figure(p, bottom = text_grob(
##     paste(paste("Bar shade marks the HLA/MHC region in every panel. The LDSC panels (a, c, e)",
##                 "are solid because all LDSC runs exclude the MHC (hm3_noMHC weights),",
##                 paste0("so the matching ", GREML_LAB, " bar is the no-HLA one.")),
##           paste("Error bars are 95% confidence intervals (estimate +/- 1.96 SE).",
##                 "Paired panels share a y axis. h2 is on the liability scale at the prevalence",
##                 "quoted in the table; uncertainty in the prevalence is not included."),
##           sep = "\n"),
##     size = 9, hjust = 0.5))

## 155 rather than 140 mm: base_theme's bigger bottom margin buys the row separation, and the
## extra height keeps it from being taken out of the plotting area of each panel.
ggsave(FIG, p, width = 190, height = 155, dpi = 400, units = "mm", limitsize = TRUE, scale = 2)
message("wrote ", FIG)

########################################################################################
## PART 5 - THE ONE TABLE
##
## ONE combined file, not two. Every number behind the figure and behind the supplement -
## LDSC, S-LDSC and GREML-LDMS-I, every stratum, every statistic - is in a single tsv. It
## replaces the two this script used to write (the per-bar figure source data and a
## GREML-only supplementary tsv) and supersedes
## plots/paper_tables/Source_data_heritability_greml_ldms_eur_tier2.tsv from
## collate_greml_ldms_heritability_tables.R, whose rows are a subset of these.
##
## ONE ROW PER (method, run, stratum). The figure's count panels, c and d, get no rows of
## their own: they plot nsnp, which is a column on the h2 row of the very same run, so a
## separate row would have been the same run written twice. figure_panel names every panel a
## row feeds ("a, c" is one bar in a and one in c), and is blank for the strata that are
## tabulated but not plotted - the disjoint MAF bins and the 8 LD x MAF bins.
##
## THREE ESTIMATE BLOCKS, because three different quantities are stacked here and must not be
## averaged or plotted against each other by accident:
##   h2_liability / se_liability   LDSC (panel a) and every GREML row. SNP heritability on the
##                                 liability scale, already Lee-transformed when it is read.
##   h2_observed  / se_observed    the same estimate BEFORE that transform, so the transform is
##                                 checkable from the table. For GREML this is the raw variance
##                                 component sum the delta method actually ran on.
##   h2 / se                       S-LDSC only: a PROPORTION of that phenotype's own h2,
##                                 unitless, not on the liability scale, and not comparable to
##                                 either column above.
## Each block carries its own 95% Wald CI. A row fills exactly one of the liability/proportion
## blocks and `quantity` says which.
##
## METHOD-SPECIFIC COLUMNS ride along on the rows they belong to and are blank elsewhere.
##   LDSC    weights_reference, intercept (+ SE, + p), lambda_gc, mean_chi2, ratio (+ SE).
##           These say whether the h2 beside them is trustworthy - an intercept well above 1
##           is uncorrected stratification rather than polygenicity - so a reader should not
##           have to go back to the .log. ratio/ratio_se are CHARACTER: ldsc prints
##           "Ratio < 0 (usually indicates GC correction)." instead of a number when the
##           intercept is below 1, which parse_ldsc_log stores as "<0".
##   S-LDSC  prop_snps, enrichment (+ SE, + p) and the regression slope itself, coefficient
##           (tau) (+ SE, + z). The coefficient trio is blank unless ldsc was run with
##           --print-coefficients.
##   GREML   prevalence, case_proportion, n_samples, n_bins and run_status, so a run that did
##           not converge cannot be quoted from this file without the fact being visible.
##
## z AND p ARE ON ONE CONVENTION THROUGHOUT: z = estimate / SE, one-sided Wald, H1: h2 > 0.
## For the LDSC rows ldsc prints no p for h2, so these are DERIVED, not scraped, and inherit
## ldsc's own SE - a block jackknife over the genome, taken as normal. That normal
## approximation is the same one behind the 95% CIs, so a bar whose interval clears zero has
## p < 0.025 here by construction. Two things this p is NOT: it is not a test of whether LDSC
## and GREML agree (see note 3 in the header - they are not estimating the same variant set),
## and it is not corrected for the four MAF thresholds being nested (MAF >= 0.001 contains
## MAF >= 0.05), so the four p values on a phenotype are heavily dependent and must not be
## combined or counted as four tests.
##
## The S-LDSC rows leave z and p_one_sided blank on purpose. Their test is of enrichment
## against 1, not of an estimate against 0, so it would mean something different from every
## other p in the column; it is reported as enrichment_p in its own column instead.
##
## hla is "no_HLA" on every LDSC and S-LDSC row, not blank: the hm3_noMHC weights exclude the
## MHC from all of them, which is exactly what the solid shade in panels a, c and e says.
########################################################################################

ldsc_rows <- ldsc_fig[, .(
    method = "LDSC", section = "cumulative MAF", figure_panel = "a, c",
    pheno = as.character(pheno), hla = "no_HLA", covariates = NA_character_,
    run = paste0(as.character(pheno), " (LDSC, ", weights_reference, ")"),
    stratum = paste0("MAF >= ", as.character(maf_threshold)),
    quantity = "h2 (liability scale)",
    nsnp = as.numeric(nsnps),
    h2_liability = h2, se_liability = h2_se,
    h2_observed  = h2_obs, se_observed = h2_obs_se,
    z = h2 / h2_se,
    p_one_sided = pnorm(h2 / h2_se, lower.tail = FALSE),
    p_two_sided = 2 * pnorm(abs(h2 / h2_se), lower.tail = FALSE),
    minus_log10_p_one_sided = -pnorm(h2 / h2_se, lower.tail = FALSE, log.p = TRUE) / log(10),
    weights_reference,
    intercept, intercept_se, intercept_p = intercept_pvalue,
    lambda_gc, mean_chi2 = chi_sqr, ratio, ratio_se)]

sldsc_rows <- enrich[, .(
    method = "S-LDSC", section = "partitioned h2", figure_panel = "e",
    pheno = as.character(pheno), hla = "no_HLA", covariates = NA_character_,
    run = paste0(as.character(pheno), " (S-LDSC)"),
    stratum = paste(localization, regions),
    quantity = "proportion of h2",
    h2 = Prop._h2, se = Prop._h2_std_error,
    prop_snps, enrichment, enrichment_se, enrichment_p,
    coefficient, coefficient_se, coefficient_z)]

## The four GREML blocks. Same columns throughout, so they differ only in which stratum each
## row is and whether that stratum is plotted.
greml_block <- function(d, section, figure_panel, strat) {
    data.table(
        method = GREML_LAB, section = section, figure_panel = figure_panel,
        pheno = as.character(d$pheno), hla = as.character(d$hla),
        covariates = "PCs+sex+array", run = d$run,
        stratum = strat, quantity = "h2 (liability scale)",
        nsnp = as.numeric(d$nsnp),
        h2_liability = d$h2_liab, se_liability = d$h2_liab_se,
        h2_observed  = d$h2_obs,  se_observed  = d$h2_obs_se,
        z = d$z, p_one_sided = d$p_one_sided, p_two_sided = d$p_two_sided,
        minus_log10_p_one_sided = d$minus_log10_p_one_sided,
        prevalence = d$prevalence)
}

combined <- rbindlist(list(
    ldsc_rows,
    sldsc_rows,
    greml_block(greml_ld[stratum == TOTAL_LAB], "total", "f",
                as.character(greml_ld[stratum == TOTAL_LAB, stratum])),
    greml_block(greml_cum, "cumulative MAF", "b, d",
                paste0("MAF >= ", as.character(greml_cum$maf_threshold))),
    greml_block(greml_ld[stratum != TOTAL_LAB], "LD group", "f",
                as.character(greml_ld[stratum != TOTAL_LAB, stratum])),
    greml_block(greml_bin, "disjoint MAF bin", "",
                as.character(greml_bin$maf_bin)),
    greml_block(greml_perbin, "LD x MAF bin", "",
                paste(greml_perbin$ld_group, greml_perbin$maf_bin))
), fill = TRUE)

## The per-run GREML facts, attached to every row of that run so the file can be read one row
## at a time. n_bins is the number of GRMs in the model, not the number of bins in the row's
## stratum, which is why it comes from the QC table and not from agg_row.
if (nrow(greml_qc)) {
    combined <- merge(combined,
                      greml_qc[, .(run, n_samples = n, n_bins,
                                   case_proportion, run_status = status)],
                      by = "run", all.x = TRUE, sort = FALSE)
}

## 95% Wald CI, one pair per estimate block so an interval is never read against the wrong
## estimate. NOTE the liability ones are CONDITIONAL ON THE ASSUMED PREVALENCE K - the
## transform is applied at a single K per phenotype and the uncertainty in K is not in
## se_liability, nor therefore in these limits. Step 6's
## greml_ldms_h2_prevalence_sensitivity.tsv shows the spread over a range of K is wider than
## any interval here, so quote K alongside. For a variance component close to zero the Wald
## interval is unreliable and can cross zero (the rare, high-LD bins); that is a property of
## the test, not a sign of an error.
combined[, `:=`(ci95_lo_liability = h2_liability - 1.96 * se_liability,
                ci95_hi_liability = h2_liability + 1.96 * se_liability,
                ci95_lo = h2 - 1.96 * se,
                ci95_hi = h2 + 1.96 * se)]

## rbindlist and merge order columns by first appearance, which would scatter the blocks and
## park the CIs at the far right. Name the order instead, so each estimate sits next to its SE
## and its interval, and the method-specific columns come last in method order.
setcolorder(combined, c(
    "method", "section", "figure_panel", "pheno", "hla", "covariates", "run", "stratum",
    "quantity", "nsnp", "n_samples",
    "h2_liability", "se_liability", "ci95_lo_liability", "ci95_hi_liability",
    "h2_observed", "se_observed",
    "h2", "se", "ci95_lo", "ci95_hi",
    "z", "p_one_sided", "p_two_sided", "minus_log10_p_one_sided",
    "prevalence", "case_proportion", "n_bins", "run_status",
    "weights_reference", "intercept", "intercept_se", "intercept_p", "lambda_gc",
    "mean_chi2", "ratio", "ratio_se",
    "prop_snps", "enrichment", "enrichment_se", "enrichment_p",
    "coefficient", "coefficient_se", "coefficient_z"))

## Method first, then the sections in the order the paper reads them, then the run and the
## stratum within each. section_order is the one place that order is set.
section_order <- c("cumulative MAF", "partitioned h2", "total", "LD group",
                   "disjoint MAF bin", "LD x MAF bin")
combined[, method  := factor(method, levels = c("LDSC", "S-LDSC", GREML_LAB))]
combined[, section := factor(section, levels = section_order)]
combined <- combined[order(method, section, run, stratum)]

## Both remaining tsvs are written with quote = FALSE, so a tab or a newline inside any field
## would silently corrupt the file from that row on - which is exactly how a line break added
## for an axis tick once truncated this file before the GREML rows. Fail loudly instead.
assert_tsv_safe <- function(d, what) {
    chr <- names(d)[vapply(d, function(x) is.character(x) || is.factor(x), logical(1))]
    bad <- chr[vapply(chr, function(j) any(grepl("[\t\r\n]", as.character(d[[j]]))), logical(1))]
    if (length(bad)) {
        stop(what, ": these columns contain a tab or a newline and the file is written ",
             "unquoted, so those rows would be split and every reader would mis-parse the ",
             "file from there on: ", paste(bad, collapse = ", "))
    }
    invisible(d)
}

src_file <- paste0(PAPER_TAB, "Source_data_heritability_ldsc_and_greml_ldms_eur_tier2.tsv")
assert_tsv_safe(combined, basename(src_file))
write.table(combined, src_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
message("wrote ", src_file, "  (", nrow(combined), " rows)")
print(combined[, .N, by = .(method, section)])

########################################################################################
## PART 6 - the paper-facing rendering of the same table
##
## Markdown only: the numbers are already in the tsv above, and this is the copy that gets
## pasted into step_66_run_heritability_with_GREML_LDMS_vs2.md. Every section below is a
## filter on `combined`, so the two can never drift apart.
########################################################################################

## The interval separator is a hyphen, which reads as a minus sign the moment a bound is
## negative - "-0.0759--0.0126". So an interval with a negative bound, i.e. the LDSC - GREML
## differences and the few near-zero variance components, is written "lo to hi" instead.
## Every all-positive interval is formatted exactly as before.
fmt_ci  <- function(e, s) {
    lo  <- e - 1.96 * s
    hi  <- e + 1.96 * s
    sep <- ifelse(!is.na(lo) & !is.na(hi) & (lo < 0 | hi < 0), " to ", "-")
    ifelse(is.na(e), "NA",
    ifelse(is.na(s), sprintf("%.4f (NA)", e),
           sprintf("%.4f (%.4f%s%.4f)", e, lo, sep, hi)))
}
fmt_est <- function(e, s) ifelse(is.na(e), "NA",
                         ifelse(is.na(s), sprintf("%.4f (NA)", e), sprintf("%.4f (%.4f)", e, s)))
## The SE in its own column. fmt_ci renders the interval, which is what a reader compares
## bars with, but the SE is the number that is actually estimated (and the one z is formed
## from), so every h2 table prints BOTH - the interval to read and the SE to quote or to
## re-derive a different interval from.
fmt_se  <- function(s) ifelse(is.na(s), "NA", sprintf("%.4f", s))
fmt_p   <- function(p) ifelse(is.na(p), "NA",
                       ifelse(p < 1e-300, "<1e-300",
                       ifelse(p >= 0.001, sprintf("%.3f", p), sprintf("%.2e", p))))
fmt_n   <- function(n) ifelse(is.na(n), "NA", formatC(n, format = "d", big.mark = ","))

md_table <- function(d) {
    d <- as.data.table(lapply(d, as.character))
    w <- vapply(seq_along(d), function(j) max(nchar(c(names(d)[j], d[[j]])), na.rm = TRUE), integer(1))
    pad <- function(x, n) formatC(x, width = -n, flag = " ")
    c(paste0("| ", paste(mapply(pad, names(d), w), collapse = " | "), " |"),
      paste0("|", paste(vapply(w, function(n) strrep("-", n + 2), character(1)), collapse = "|"), "|"),
      apply(d, 1, function(r) paste0("| ", paste(mapply(pad, r, w), collapse = " | "), " |")))
}

sec <- function(title, lines) c(paste0("## ", title), "", lines, "")

md <- c("# GREML-LDMS SNP heritability, PCs + sex + array, with and without HLA",
        "",
        sprintf("Generated %s from %d of %d runs. Figure: `%s`. Numbers: `%s`.",
                format(Sys.time(), "%Y-%m-%d %H:%M"),
                uniqueN(combined[method == GREML_LAB, run]), nrow(runs),
                basename(FIG), basename(src_file)),
        "",
        "All h2 on the LIABILITY scale (Lee et al. 2011, ascertainment-corrected), for imputed",
        "variants with MAF >= 0.001, from 2 LD groups x 4 MAF bins = 8 GRMs. h2 is given as",
        "`estimate (95% CI)` with the standard error in its own SE column beside it. Except in",
        "the LD x MAF bin table, where gcta prints V(Gi)/Vp_L and its SE directly, every SE here",
        "is for a SUM of variance components and comes from the delta method on gcta's sampling",
        "covariance matrix. p is a one-sided Wald test,",
        "z = estimate/SE, H1: h2 > 0; z is identical on the observed and liability scales, and",
        "is unreliable for a component close to zero (the rare, high-LD bins).",
        "",
        "Every section below is a filter on the single source-data table named above, which",
        "also carries the observed-scale estimates, the S-LDSC enrichment and coefficient",
        "(tau) columns and the per-run convergence facts that are too wide to print here.",
        "",
        "The PCs-only covariate set is deliberately excluded - see",
        "`collate_greml_ldms_heritability_tables.R` for all 12 runs and for the HLA and",
        "covariate-set contrasts.",
        "")

md <- c(md, sec("Total SNP heritability (MAF >= 0.001)",
    md_table(combined[method == GREML_LAB & section == "total",
        .(Run = run, K = sprintf("%.3f", prevalence), SNPs = fmt_n(nsnp),
          `h2 liability (95% CI)` = fmt_ci(h2_liability, se_liability),
          SE = fmt_se(se_liability),
          z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))

md <- c(md, sec("Panels b / d: h2 from variants with MAF >= threshold",
    md_table(combined[method == GREML_LAB & section == "cumulative MAF",
        .(Run = run, Stratum = stratum, SNPs = fmt_n(nsnp),
          `h2 liability (95% CI)` = fmt_ci(h2_liability, se_liability),
          SE = fmt_se(se_liability),
          z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))

md <- c(md, sec("Panel f: h2 by LD group",
    md_table(combined[method == GREML_LAB & section == "LD group",
        .(Run = run, Stratum = stratum, SNPs = fmt_n(nsnp),
          `h2 liability (95% CI)` = fmt_ci(h2_liability, se_liability),
          SE = fmt_se(se_liability),
          z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))

md <- c(md, sec("Not plotted: the disjoint MAF bins (each bar covers a different slice)",
    md_table(combined[method == GREML_LAB & section == "disjoint MAF bin",
        .(Run = run, Stratum = stratum, SNPs = fmt_n(nsnp),
          `h2 liability (95% CI)` = fmt_ci(h2_liability, se_liability),
          SE = fmt_se(se_liability),
          z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))

## % of total is per run, so join the run's total rather than dividing by a scalar
run_total <- combined[method == GREML_LAB & section == "total", .(run, h2_total = h2_liability)]
ldxmaf    <- merge(combined[method == GREML_LAB & section == "LD x MAF bin"],
                   run_total, by = "run", sort = FALSE)

md <- c(md, sec("Not plotted: the 8 LD x MAF bins",
    md_table(ldxmaf[, .(Run = run, Stratum = stratum, SNPs = fmt_n(nsnp),
                        `h2 liability (95% CI)` = fmt_ci(h2_liability, se_liability),
                        SE = fmt_se(se_liability),
                        `% of total h2` = sprintf("%.1f", 100 * h2_liability / h2_total),
                        z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))

md <- c(md, sec("Panels a / c: LDSC, for comparison (MHC excluded - compare with the no-HLA GREML runs)",
    md_table(combined[method == "LDSC",
                      .(Phenotype = pheno, `MAF >=` = sub("MAF >= ", "", stratum),
                        SNPs = fmt_n(nsnp),
                        `h2 liability (95% CI)` = fmt_ci(h2_liability, se_liability),
                        SE = fmt_se(se_liability),
                        `h2 observed` = fmt_est(h2_observed, se_observed),
                        Intercept = fmt_est(intercept, intercept_se),
                        `Lambda GC` = sprintf("%.4f", lambda_gc),
                        `Mean chi2` = sprintf("%.4f", mean_chi2))])))

## Panel e's own statistics. Prop. h2 is the bar; enrichment and the coefficient (tau) are
## what say whether that share is more than the annotation's share of the genome would give.
md <- c(md, sec("Panel e: S-LDSC partitioned h2 (MHC excluded)",
    md_table(combined[method == "S-LDSC",
                      .(Phenotype = pheno, Stratum = stratum,
                        `Prop. SNPs` = ifelse(is.na(prop_snps), "NA", sprintf("%.4f", prop_snps)),
                        `Prop. h2 (95% CI)` = fmt_ci(h2, se), SE = fmt_se(se),
                        Enrichment = fmt_est(enrichment, enrichment_se),
                        `Enrichment p` = fmt_p(enrichment_p),
                        `Coefficient (tau)` = fmt_est(coefficient, coefficient_se))])))

md <- c(md, sec("Convergence QC - read this before quoting anything above",
    md_table(greml_qc[, .(Run = run, Status = status, n = fmt_n(n), Bins = n_bins,
                          `fixed eff` = paste0(n_fixed, "/", n_fixed_expected),
                          `fixed eff ok` = n_fixed_ok,
                          `vcov available` = vcov_available,
                          `any -ve component` = final_any_negative,
                          `case proportion` = sprintf("%.4f", case_proportion))])))

md_file <- paste0(PAPER_TAB, "Supplementary_table_heritability_greml_ldms_eur_tier2_paper.md")
writeLines(md, md_file)
message("wrote ", md_file)
cat(md, sep = "\n")

message("done")
