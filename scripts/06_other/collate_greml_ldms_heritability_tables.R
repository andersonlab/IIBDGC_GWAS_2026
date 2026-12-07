# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
########################################################################################
## Collate GREML-LDMS results across all 12 runs into tables reporting h2 (effect), SE and
## p-value, split by allele frequency.
##
## The 12 runs are 3 phenotypes (ibd/cd/uc) x 2 variants (with-HLA / noHLA) x 2 covariate sets
## (pcs = --qcovar only; pcs_sex_array = --qcovar + --covar).
##
## Input   - step_66_run_heritability_with_GREML_LDMS_vs2.md, which submits all 12 (step 5)
##           and calls this script (step 6)
## Outputs - see OUT_DIR below, plus paper_tables/ source data and a figure whose frequency
##           split matches step_47.1 / plot_heritability_liability_scale_different_thresholds.R
##
## Run:
##   # singularity exec iibdgc_postprocess_10_singularity.sif
##   MEM=4000
##   bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group \
##     Rscript ~/git/IIBDGC_GWAS/scripts/other/collate_greml_ldms_heritability_tables.R
## (interactive R works too - the script only needs the .hsq/stdout files, not the GRMs)
##
########################################################################################
## BIN SCHEME ASSUMED HERE: 2 LD groups x 4 MAF bins = 8 GRMs -> 9 variance components.
##
## The LD groups are the two halves of the segment-based LD score (step 1 / step 3.1 with
## N_GROUP=2), built directly by gcta rather than pooled from four quartiles. The MAF bins are
## the imputed-data bins of step 3.2, NOT the WGS ranges quoted there:
##     maf1  0.001 <= MAF < 0.005      maf3  0.01  <= MAF < 0.05
##     maf2  0.005 <= MAF < 0.01       maf4  0.05  <= MAF
## SNPs with MAF < 0.001 are absent from every GRM by design, so every h2 below is
## "h2 explained by imputed variants with MAF >= 0.001".
##
## Component order is taken from multi_GRMs.txt, which is the only authoritative mapping from
## variance component index to (LD group, MAF bin). Do NOT hardcode it: the file is written
## pool-major in step 5.1, but the ld/maf labels are parsed from the GRM basenames here so
## either the group${g}_maf${m} or the ldpool${p}_maf${m} naming works, with any bin count.
########################################################################################
## METHOD NOTES - read before quoting anything out of these tables.
##
## 1. SCALE. gcta's V(Gi)/Vp is on the OBSERVED (0/1) scale in a ~50%-case sample and is NOT
##    heritability. Everything reported here is on the LIABILITY scale, using the Lee et al.
##    (2011) ascertainment-corrected transform that gcta itself applies:
##        h2_L = h2_O * [K(1-K)]^2 / [z^2 * P(1-P)],   z = dnorm(qnorm(1-K))
##    with K = --prevalence and P = proportion of cases in the sample. The factor is taken
##    from the .hsq itself (Sum V(G)_L/Vp divided by Sum V(G)/Vp) and cross-checked against
##    the closed form using the K and P echoed in the stdout log; a mismatch aborts.
##
## 2. SEs FOR AGGREGATES. gcta reports SEs only for single components. SEs for any SUM of
##    components (a MAF class summed over LD groups, a cumulative MAF >= threshold, an LD
##    group total, the grand total) are computed by the delta method from the 9x9 sampling
##    variance/covariance matrix that gcta prints to stdout:
##        h2 = s / Vp,  s = sum_{i in S} v_i,  Vp = sum_i v_i + v_e
##        d h2 / d v_j = (1{j in S} - h2) / Vp
##        var(h2)      = g' C g
##    VALIDATED against the cd with-HLA run: this reproduces every SE gcta prints - the eight
##    per-bin V(Gi)/Vp SEs, Vp, and Sum of V(G)/Vp - to all printed digits. Ignoring the
##    off-diagonal covariances would badly understate these SEs; e.g. for cd the correlation
##    between V(G1) and V(e) is -0.69.
##    If the stdout log is missing, aggregate SEs come back NA rather than wrong.
##
## 3. P-VALUES are one-sided Wald tests, z = est/SE, H1: component > 0. Two-sided values are
##    given alongside because --reml-no-constrain leaves the components unbounded, so a
##    negative estimate is possible and the boundary argument for halving does not apply
##    cleanly. z is invariant to the liability transform (the factor cancels), so the same p
##    applies on either scale. CAVEAT: the Wald test is unreliable for a component close to
##    zero, which is exactly the situation in the rare/high-LD bins. The LRT is the better
##    test but gcta computes it only for the first GRM in multi_GRMs.txt unless asked; the
##    .hsq LRT/Pval are reported per run in the convergence table and labelled accordingly,
##    and the commands for a full set of per-bin LRTs are emitted at the end.
##
## 4. TWO CONTRASTS are formed, both on the liability scale:
##      HLA       = with-HLA - noHLA,            within a covariate set
##      covariate = pcs      - pcs_sex_array,    within a variant
##    In both, the two runs being differenced share the same individuals (and, for the
##    covariate contrast, the same SNPs as well), so the estimates are positively correlated
##    and Var(A-B) = Var(A) + Var(B) - 2Cov(A,B) < Var(A) + Var(B). The SE reported ignores
##    the covariance, which makes it an UPPER bound and the p-value CONSERVATIVE - markedly
##    so for the covariate contrast, where the runs differ only in 8-9 fixed effects. Flagged
##    in both tables as se_is_conservative; read those p-values as a screen, not a test.
##
## 4b. COMPARING ACROSS COVARIATE SETS. gcta's Vp is the SUM OF THE VARIANCE COMPONENTS, i.e.
##    phenotypic variance after the fixed effects are projected out, so V(G)/Vp always means
##    "the share of the variance the covariates did not explain". Adding sex and array shrinks
##    numerator and denominator both, and the ratio can move either way. The two covsets are
##    two models, not "before and after correction". The liability transform is unaffected:
##    the case proportion P and the prevalence K are identical, so the observed -> liability
##    factor is the same in both (the script checks this per run anyway).
##
## 5. PREVALENCE dominates the uncertainty in the total. The reported SEs are conditional on
##    K; the prevalence-sensitivity table shows what the totals become over a range of K, and
##    that spread is larger than any SE here. Always quote K alongside h2.
########################################################################################

library(data.table)
library(ggplot2)
library(ggpubr)

path_gwas <- "/path/to/ibdgwas/IIBDGC/"
greml     <- paste0(path_gwas, "post_imputation/2022/analysis/metaanalysis/greml/")

OUT_DIR    <- paste0(greml, "results_tables/")
PAPER_DIR  <- "~/git/IIBDGC_GWAS/plots/paper_tables/"
FIG_DIR    <- "~/git/IIBDGC_GWAS/plots/paper_figures/"

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

########################################################################################
## The 6 runs. One row per run; edit here if a path or a bin scheme changes.
## grm_dir is only used to read per-bin SNP counts and to locate multi_GRMs.txt.
########################################################################################

runs <- CJ(pheno  = c("ibd", "cd", "uc"),
           hla    = c("with_HLA", "no_HLA"),
           covset = c("pcs", "pcs_sex_array"),
           sorted = FALSE)

runs[, prevalence := c(ibd = 0.007, cd = 0.003, uc = 0.004)[pheno]]

## step 5's naming, reproduced exactly:
##   --out  <root>/<ph>/<ph>_no_related_<cov_tag>_greml<sfx>_8bin
##   -o     <log>/greml_no_related_pheno_<ph><cov_log><sfx>_8bin_stdout
## where sfx = "" | "_nohla" and cov_log = "" | "_sex_array". cov_tag IS the covset name.
runs[, `:=`(
    root    = ifelse(hla == "with_HLA", "greml_ldms", "greml_ldms_nohla"),
    sfx     = ifelse(hla == "with_HLA", "", "_nohla"),
    cov_log = ifelse(covset == "pcs", "", "_sex_array")
)]

runs[, `:=`(
    hsq     = paste0(greml, root, "/", pheno, "/", pheno, "_no_related_", covset, "_greml", sfx, "_8bin.hsq"),
    log     = paste0(greml, "log/greml_no_related_pheno_", pheno, cov_log, sfx, "_8bin_stdout"),
    grm_dir = paste0(greml, root, "/grm/no_related_8bin/")
)]

runs[, run := paste0(toupper(pheno), " (",
                     ifelse(hla == "with_HLA", "with HLA", "no HLA"), ", ",
                     ifelse(covset == "pcs", "PCs", "PCs+sex+array"), ")")]

## expected fixed-effect count, as a read-back check on whether --covar was picked up:
## intercept + 10 PCs, plus 1 sex df and (n_array - 1) array df for the pcs_sex_array runs.
## cd has 8 arrays (humanomniexpress is dropped in create_pheno_cov_files_for_greml.R),
## uc and ibd have 9.
runs[, n_fixed_expected := ifelse(covset == "pcs", 11L,
                           ifelse(pheno == "cd", 19L, 20L))]

## MAF bin index -> label and range. Must match the --maf/--max-maf bounds used to build the
## GRMs (step 3.2). Order is the reporting order.
maf_levels <- data.table(
    maf      = 1:4,
    maf_bin  = c("[0.001,0.005)", "[0.005,0.01)", "[0.01,0.05)", "[0.05,0.5]"),
    maf_class= c("very rare", "rare", "low-frequency", "common"),
    maf_min  = c(0.001, 0.005, 0.01, 0.05)
)

## LD group index -> label. 2 groups = two halves of the segment-based LD score.
ld_levels <- data.table(
    ld       = 1:2,
    ld_group = c("LD1 (low)", "LD2 (high)")
)

########################################################################################
## Parsers
########################################################################################

## multi_GRMs.txt -> ordered component map. Labels are parsed from the basename so both the
## group${g}_maf${m} (built directly) and ldpool${p}_maf${m} (pooled) conventions work.
parse_multi_grm <- function(dir) {

    f <- file.path(dir, "multi_GRMs.txt")
    if (!file.exists(f)) return(NULL)

    prefixes <- trimws(readLines(f, warn = FALSE))
    prefixes <- prefixes[nzchar(prefixes)]
    if (!length(prefixes)) return(NULL)

    base <- basename(prefixes)

    ld  <- as.integer(sub(".*(?:score_snp_)?(?:group|ldpool|ld)([0-9]+)_maf[0-9]+$", "\\1", base))
    maf <- as.integer(sub(".*_maf([0-9]+)$", "\\1", base))

    if (anyNA(ld) || anyNA(maf)) {
        stop("could not parse ld/maf labels from multi_GRMs.txt basenames in ", dir,
             " - first entry: ", base[1])
    }

    data.table(comp = seq_along(prefixes), prefix = prefixes, ld = ld, maf = maf)
}

## number of SNPs in a GRM = first value of .grm.N.bin. float32, NOT int32 (gcta's own
## ReadGRMBin reads it as numeric/size 4); as int it comes back as nonsense.
read_grm_nsnp <- function(prefix) {

    f <- paste0(prefix, ".grm.N.bin")
    if (!file.exists(f)) return(NA_real_)

    con <- file(f, "rb")
    on.exit(close(con))
    readBin(con, what = numeric(), n = 1, size = 4)
}

## .hsq is tab separated but ragged (2 and 3 column rows), so readLines rather than fread.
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

    list(
        ncomp_g      = ncomp_g,
        v            = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)", i)), numeric(1)),
        v_se         = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)", i), "se"), numeric(1)),
        ve           = get("V(e)"),
        ve_se        = get("V(e)", "se"),
        Vp           = get("Vp"),
        Vp_se        = get("Vp", "se"),
        ratio        = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp", i)), numeric(1)),
        ratio_se     = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp", i), "se"), numeric(1)),
        ratio_L      = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp_L", i)), numeric(1)),
        ratio_L_se   = vapply(seq_len(ncomp_g), function(i) get(sprintf("V(G%d)/Vp_L", i), "se"), numeric(1)),
        sum_ratio    = get("Sum of V(G)/Vp"),
        sum_ratio_se = get("Sum of V(G)/Vp", "se"),
        sum_L        = get("Sum of V(G)_L/Vp"),
        sum_L_se     = get("Sum of V(G)_L/Vp", "se"),
        logL         = get("logL"),
        logL0        = get("logL0"),
        LRT          = get("LRT"),
        df           = get("df"),
        Pval         = get("Pval"),
        n            = get("n")
    )
}

## stdout log -> sampling var/cov matrix, K, P, the AI-REML iteration table of the FULL model
## (the first such block; a second one follows for the reduced model), LSF peak memory, errors.
parse_log <- function(f, ncomp) {

    out <- list(vcov = NULL, iters = NULL, iters_V = NULL, K = NA_real_, P = NA_real_,
                n_obs = NA_real_, n_fixed = NA_real_, max_mem = NA_character_,
                error = NA_character_, converged = NA)

    if (!file.exists(f)) return(out)

    ln <- readLines(f, warn = FALSE)

    ## --- n, fixed effects ---
    i <- grep("observations,.*fixed effect", ln)
    if (length(i)) {
        out$n_obs   <- as.numeric(sub("^\\s*([0-9]+) observations.*", "\\1", ln[i[1]]))
        out$n_fixed <- as.numeric(sub(".*, ([0-9]+) fixed effect.*", "\\1", ln[i[1]]))
    }

    ## --- prevalence and case proportion, as gcta echoes them ---
    i <- grep("Proportion of cases in the sample", ln)
    if (length(i)) {
        out$P <- as.numeric(sub(".*Proportion of cases in the sample = ([0-9.eE+-]+).*", "\\1", ln[i[1]]))
        out$K <- as.numeric(sub(".*disease prevalence = ([0-9.eE+-]+).*", "\\1", ln[i[1]]))
    }

    ## --- errors / convergence ---
    i <- grep("^Error:", ln)
    if (length(i)) out$error <- trimws(ln[i[1]])
    out$converged <- any(grepl("Log-likelihood ratio converged", ln))

    ## --- LSF resource summary (present when the file is an LSF -o capture) ---
    i <- grep("Max Memory", ln)
    if (length(i)) out$max_mem <- trimws(sub(".*Max Memory\\s*:\\s*", "", ln[i[1]]))

    ## --- AI-REML iteration table, full model only (first block) ---
    i <- grep("^Iter\\.", ln)
    if (length(i)) {
        rows <- list()
        j <- i[1] + 1
        while (j <= length(ln)) {
            tok <- suppressWarnings(as.numeric(strsplit(trimws(ln[j]), "[[:space:]]+")[[1]]))
            ## iteration index + logL + ncomp variance components
            if (length(tok) != ncomp + 2 || anyNA(tok)) break
            rows[[length(rows) + 1]] <- tok
            j <- j + 1
        }
        if (length(rows)) {
            m <- do.call(rbind, rows)
            ## keep the per-iteration variance components OUTSIDE the data.table: data.table()
            ## expands a matrix argument into separate columns, so a V= matrix column silently
            ## disappears and the iteration-1 sign check below would pass vacuously.
            out$iters   <- data.table(iter = m[, 1], logL = m[, 2])
            out$iters_V <- m[, -(1:2), drop = FALSE]
        }
    }

    ## --- sampling variance/covariance matrix ---
    i <- grep("Sampling variance/covariance of the estimates of variance components", ln)
    if (length(i)) {
        rows <- list()
        j <- i[1] + 1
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

########################################################################################
## Liability transform and the delta method
########################################################################################

## Lee et al. 2011, ascertainment-corrected. K = population prevalence, P = case proportion.
liab_factor <- function(K, P) {
    z <- dnorm(qnorm(1 - K))
    (K * (1 - K))^2 / (z^2 * P * (1 - P))
}

## h2 = sum(v[S]) / Vp on the observed scale, with the delta-method SE from C.
## S indexes the GENETIC components (1..ncomp_g); the residual is component ncomp_g+1 in C.
delta_h2 <- function(v_all, C, S) {

    Vp  <- sum(v_all)
    ind <- rep(0, length(v_all))
    ind[S] <- 1
    h2  <- sum(v_all[S]) / Vp

    se <- NA_real_
    if (!is.null(C)) {
        g  <- (ind - h2) / Vp
        vr <- as.numeric(t(g) %*% C %*% g)
        se <- if (is.finite(vr) && vr >= 0) sqrt(vr) else NA_real_
    }

    c(h2 = h2, se = se)
}

## helper: build one tidy row for a subset S of genetic components
agg_row <- function(r, S, fac, ...) {

    o <- delta_h2(r$v_all, r$vcov, S)
    z <- unname(o["h2"] / o["se"])

    data.table(
        ...,
        n_bins      = length(S),
        nsnp        = sum(r$map$nsnp[S]),
        h2_obs      = unname(o["h2"]),
        h2_obs_se   = unname(o["se"]),
        h2_liab     = unname(o["h2"]) * fac,
        h2_liab_se  = unname(o["se"]) * fac,
        z           = z,
        p_one_sided = pnorm(z, lower.tail = FALSE),
        p_two_sided = 2 * pnorm(abs(z), lower.tail = FALSE),
        ## p underflows to 0 above z ~ 38, which several common-variant bins exceed; keep the
        ## log scale so the tsv does not silently lose the value
        minus_log10_p_one_sided = -pnorm(z, lower.tail = FALSE, log.p = TRUE) / log(10)
    )
}

########################################################################################
## Read every run
########################################################################################

per_bin <- list(); by_maf <- list(); by_maf_cum <- list(); by_ld <- list()
qc      <- list(); prev_sens <- list()
store   <- list()

for (k in seq_len(nrow(runs))) {

    rr <- runs[k]
    message("=== ", rr$run, " ===")

    hsq <- parse_hsq(rr$hsq)

    if (is.null(hsq)) {
        message("  no .hsq - run missing or still running: ", rr$hsq)
        qc[[length(qc) + 1]] <- data.table(
            run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset,
            prevalence = rr$prevalence, status = "MISSING (.hsq absent)", n = NA_real_, n_bins = NA_integer_,
            n_fixed = NA_real_, n_fixed_expected = rr$n_fixed_expected, n_fixed_ok = NA,
            n_iter = NA_integer_, logL = NA_real_, logL_monotone = NA, max_abs_logL_step = NA_real_,
            iter1_all_positive = NA, iter1_min_component = NA_real_,
            final_any_negative = NA, final_min_component = NA_real_,
            vcov_available = NA, liab_factor = NA_real_, case_proportion = NA_real_,
            lrt_drop_component1 = NA_real_, lrt_pval_drop_component1 = NA_real_,
            max_memory = NA_character_, gcta_error = NA_character_)
        next
    }

    map <- parse_multi_grm(rr$grm_dir)

    if (is.null(map)) {
        message("  WARNING no multi_GRMs.txt in ", rr$grm_dir,
                " - falling back to component index order with unlabelled bins")
        map <- data.table(comp = seq_len(hsq$ncomp_g), prefix = NA_character_,
                          ld = NA_integer_, maf = NA_integer_)
    }

    if (nrow(map) != hsq$ncomp_g) {
        stop("multi_GRMs.txt lists ", nrow(map), " GRMs but the .hsq has ", hsq$ncomp_g,
             " V(G) components for ", rr$run, " - the component map would be wrong. ",
             "Check that the .hsq and the GRM directory belong to the same run.")
    }

    map[, nsnp := vapply(prefix, function(p) if (is.na(p)) NA_real_ else read_grm_nsnp(p), numeric(1))]
    map <- merge(map, maf_levels, by = "maf", all.x = TRUE, sort = FALSE)
    map <- merge(map, ld_levels,  by = "ld",  all.x = TRUE, sort = FALSE)
    map <- map[order(comp)]

    lg <- parse_log(rr$log, ncomp = hsq$ncomp_g + 1L)

    if (is.null(lg$vcov)) {
        message("  WARNING no sampling variance/covariance matrix in ", rr$log,
                " - aggregate SEs will be NA (per-bin SEs still come from the .hsq)")
    }

    ## --- liability factor: from the .hsq, cross-checked against the closed form ---
    fac <- hsq$sum_L / hsq$sum_ratio
    P   <- lg$P
    K   <- if (!is.na(lg$K)) lg$K else rr$prevalence

    if (!is.na(P)) {
        fac_closed <- liab_factor(K, P)
        if (abs(fac - fac_closed) / fac > 0.01) {
            stop("liability factor from .hsq (", signif(fac, 6), ") disagrees with the Lee et al. ",
                 "closed form at K=", K, ", P=", signif(P, 6), " (", signif(fac_closed, 6), ") ",
                 "for ", rr$run, " - do not report these numbers until this is understood.")
        }
    }
    if (!is.na(lg$K) && abs(lg$K - rr$prevalence) > 1e-9) {
        warning("prevalence in the log (", lg$K, ") differs from the runs table (",
                rr$prevalence, ") for ", rr$run, " - using the log value")
    }

    r <- list(v_all = c(hsq$v, hsq$ve), vcov = lg$vcov, map = map)
    store[[rr$run]] <- list(hsq = hsq, log = lg, map = map, fac = fac, K = K, P = P, run = rr)

    ## ---------------------------------------------------------------- per bin
    pb <- copy(map)
    pb[, `:=`(
        run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset, prevalence = K,
        V = hsq$v, V_se = hsq$v_se,
        h2_obs = hsq$ratio, h2_obs_se = hsq$ratio_se,
        h2_liab = hsq$ratio_L, h2_liab_se = hsq$ratio_L_se
    )]
    pb[, z := h2_obs / h2_obs_se]
    pb[, `:=`(p_one_sided = pnorm(z, lower.tail = FALSE),
              p_two_sided = 2 * pnorm(abs(z), lower.tail = FALSE),
              minus_log10_p_one_sided = -pnorm(z, lower.tail = FALSE, log.p = TRUE) / log(10))]
    pb[, pct_of_total_h2 := 100 * h2_liab / hsq$sum_L]
    pb[, h2_liab_per_Msnp := 1e6 * h2_liab / nsnp]

    per_bin[[length(per_bin) + 1]] <- pb[, .(run, pheno, hla, covset, prevalence, comp,
        ld_group, maf_bin, maf_class, nsnp, V, V_se,
        h2_obs, h2_obs_se, h2_liab, h2_liab_se, z, p_one_sided, p_two_sided,
        minus_log10_p_one_sided, pct_of_total_h2, h2_liab_per_Msnp)]

    ## ------------------------------------------------- by MAF bin (over LD groups)
    for (m in maf_levels$maf) {
        S <- map[maf == m, comp]
        if (!length(S)) next
        by_maf[[length(by_maf) + 1]] <- agg_row(r, S, fac,
            run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset, prevalence = K,
            maf_bin = maf_levels[maf == m, maf_bin], maf_class = maf_levels[maf == m, maf_class])
    }

    ## ------------------------------------- cumulative MAF >= threshold (47.1 x-axis)
    for (m in maf_levels$maf) {
        S <- map[maf >= m, comp]
        if (!length(S)) next
        by_maf_cum[[length(by_maf_cum) + 1]] <- agg_row(r, S, fac,
            run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset, prevalence = K,
            maf_threshold = as.character(maf_levels[maf == m, maf_min]))
    }

    ## ------------------------------------------------- by LD group, and the total
    for (g in ld_levels$ld) {
        S <- map[ld == g, comp]
        if (!length(S)) next
        by_ld[[length(by_ld) + 1]] <- agg_row(r, S, fac,
            run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset, prevalence = K,
            stratum = ld_levels[ld == g, ld_group])
    }
    by_ld[[length(by_ld) + 1]] <- agg_row(r, map$comp, fac,
        run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset, prevalence = K,
        stratum = "TOTAL (MAF >= 0.001)")

    ## ---------------------------------------------------- prevalence sensitivity
    if (!is.na(P)) {
        for (Kx in c(0.001, 0.002, 0.003, 0.004, 0.005, 0.007, 0.010)) {
            fx <- liab_factor(Kx, P)
            prev_sens[[length(prev_sens) + 1]] <- data.table(
                run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset,
                K = Kx, is_reported_K = isTRUE(abs(Kx - K) < 1e-9),
                liab_factor = fx,
                h2_liab = hsq$sum_ratio * fx, h2_liab_se = hsq$sum_ratio_se * fx)
        }
    }

    ## ------------------------------------------------------------- convergence QC
    it <- lg$iters
    mono <- NA; nit <- NA_integer_; swing <- NA_real_
    i1pos <- NA; i1min <- NA_real_
    if (!is.null(it) && nrow(it)) {
        nit   <- nrow(it)
        d     <- diff(it$logL)
        mono  <- if (length(d)) all(d > -1e-6) else NA
        swing <- if (length(d)) max(abs(d)) else NA_real_
        ## iteration-1 signs: check 1 of step 5's revised checks, and the one that separates a
        ## fittable bin scheme from the 16-GRM failure. NA rather than a vacuous TRUE if the
        ## iteration table could not be read.
        v1 <- lg$iters_V[1, seq_len(hsq$ncomp_g)]
        if (length(v1) == hsq$ncomp_g && !anyNA(v1)) {
            i1pos <- all(v1 > 0)
            i1min <- min(v1)
        } else {
            message("  WARNING could not read the iteration-1 variance components - ",
                    "the iter1 sign check is NA, not a pass")
        }
    }

    qc[[length(qc) + 1]] <- data.table(
        run = rr$run, pheno = toupper(rr$pheno), hla = rr$hla, covset = rr$covset, prevalence = K,
        status = if (!is.na(lg$error)) paste("ERROR:", lg$error)
                 else if (isTRUE(lg$converged)) "converged" else "no convergence line in log",
        n = hsq$n, n_bins = hsq$ncomp_g,
        ## did gcta actually read --covar? see check 1 in step 5.3
        n_fixed = lg$n_fixed, n_fixed_expected = rr$n_fixed_expected,
        n_fixed_ok = isTRUE(lg$n_fixed == rr$n_fixed_expected),
        n_iter = nit, logL = hsq$logL, logL_monotone = mono, max_abs_logL_step = swing,
        iter1_all_positive = i1pos, iter1_min_component = i1min,
        final_any_negative = any(hsq$v < 0), final_min_component = min(hsq$v),
        vcov_available = !is.null(lg$vcov),
        liab_factor = fac, case_proportion = P,
        lrt_drop_component1 = hsq$LRT, lrt_pval_drop_component1 = hsq$Pval,
        max_memory = lg$max_mem, gcta_error = lg$error)
}

per_bin    <- if (length(per_bin))    rbindlist(per_bin, fill = TRUE)    else data.table()
by_maf     <- if (length(by_maf))     rbindlist(by_maf, fill = TRUE)     else data.table()
by_maf_cum <- if (length(by_maf_cum)) rbindlist(by_maf_cum, fill = TRUE) else data.table()
by_ld      <- if (length(by_ld))      rbindlist(by_ld, fill = TRUE)      else data.table()
qc         <- if (length(qc))         rbindlist(qc, fill = TRUE)         else data.table()
prev_sens  <- if (length(prev_sens))  rbindlist(prev_sens, fill = TRUE)  else data.table()

if (!nrow(per_bin)) stop("none of the 6 runs produced a readable .hsq - nothing to report")

########################################################################################
## Consistent ordering and colours (same conventions as step_47.1 /
## plot_heritability_liability_scale_different_thresholds.R)
########################################################################################

set_levels <- function(d) {
    if ("pheno"         %in% names(d)) d[, pheno := factor(pheno, levels = c("IBD", "CD", "UC"))]
    if ("hla"           %in% names(d)) d[, hla   := factor(hla, levels = c("with_HLA", "no_HLA"))]
    if ("covset"        %in% names(d)) d[, covset := factor(covset, levels = c("pcs", "pcs_sex_array"))]
    if ("maf_bin"       %in% names(d)) d[, maf_bin := factor(maf_bin, levels = maf_levels$maf_bin)]
    if ("maf_class"     %in% names(d)) d[, maf_class := factor(maf_class, levels = maf_levels$maf_class)]
    if ("maf_threshold" %in% names(d)) d[, maf_threshold := factor(maf_threshold, levels = c("0.001", "0.005", "0.01", "0.05"))]
    if ("ld_group"      %in% names(d)) d[, ld_group := factor(ld_group, levels = ld_levels$ld_group)]
    d
}

per_bin    <- set_levels(per_bin)[order(covset, hla, pheno, ld_group, maf_bin)]
by_maf     <- set_levels(by_maf)[order(covset, hla, pheno, maf_bin)]
by_maf_cum <- set_levels(by_maf_cum)[order(covset, hla, pheno, maf_threshold)]
by_ld      <- set_levels(by_ld)[order(covset, hla, pheno, stratum)]
qc         <- set_levels(qc)[order(covset, hla, pheno)]
prev_sens  <- set_levels(prev_sens)[order(covset, hla, pheno, K)]

phenotype_colors <- c(CD = "#004488", UC = "#BB5566", IBD = "#DDAA33")

########################################################################################
## Two contrasts, both differencing runs that share the same individuals:
##   HLA       = with_HLA - no_HLA,          computed within a covariate set
##   covariate = pcs      - pcs_sex_array,   computed within a variant
## See note 4 / 4b in the header for why the SEs are upper bounds and the p-values a screen.
########################################################################################

## generic paired difference. `by` is the column holding the two arms, `arms` names them
## (arm1 - arm2), and keycols are everything that must match between them.
mk_diff <- function(d, by, arms, keycols, suffixes) {

    if (!nrow(d) || !all(arms %in% as.character(d[[by]]))) return(data.table())

    a <- d[as.character(get(by)) == arms[1]]
    b <- d[as.character(get(by)) == arms[2]]
    cols <- c(keycols, "h2_liab", "h2_liab_se", "nsnp")

    m <- merge(a[, ..cols], b[, ..cols], by = keycols, suffixes = suffixes)
    if (!nrow(m)) return(data.table())

    e1 <- paste0("h2_liab", suffixes[1]); e2 <- paste0("h2_liab", suffixes[2])
    s1 <- paste0("h2_liab_se", suffixes[1]); s2 <- paste0("h2_liab_se", suffixes[2])
    n1 <- paste0("nsnp", suffixes[1]); n2 <- paste0("nsnp", suffixes[2])

    m[, `:=`(
        h2_liab_diff    = get(e1) - get(e2),
        h2_liab_diff_se = sqrt(get(s1)^2 + get(s2)^2),
        nsnp_diff       = get(n1) - get(n2)
    )]
    m[, `:=`(
        pct_of_h2_from_diff = 100 * h2_liab_diff / get(e1),
        z                   = h2_liab_diff / h2_liab_diff_se
    )]
    m[, `:=`(p_one_sided = pnorm(z, lower.tail = FALSE),
             p_two_sided = 2 * pnorm(abs(z), lower.tail = FALSE),
             minus_log10_p_one_sided = -pnorm(z, lower.tail = FALSE, log.p = TRUE) / log(10),
             se_is_conservative = TRUE)]
    m
}

## MAF bins in frequency order with the total last, within the given grouping columns.
## Sorted in one setorderv call rather than two passes, so the stratum order cannot be
## disturbed by a later re-sort on the group keys.
order_strata <- function(d, groupcols) {
    if (!nrow(d)) return(d)
    d <- set_levels(d)
    d[, stratum_order := match(stratum, c(maf_levels$maf_bin, "TOTAL (MAF >= 0.001)"))]
    setorderv(d, c(groupcols, "stratum_order"))
    d[, stratum_order := NULL]
    d[]
}

tot_only <- by_ld[stratum == "TOTAL (MAF >= 0.001)"]

## --- HLA contribution, within covariate set ---
hla_diff <- data.table()
if (nrow(by_maf) && uniqueN(by_maf$hla) == 2) {
    hla_diff <- rbind(
        mk_diff(by_maf,   "hla", c("with_HLA", "no_HLA"),
                c("pheno", "covset", "maf_bin", "maf_class"),
                c("_with", "_without"))[, stratum := as.character(maf_bin)],
        mk_diff(tot_only, "hla", c("with_HLA", "no_HLA"),
                c("pheno", "covset", "stratum"),
                c("_with", "_without")),
        fill = TRUE)
    hla_diff <- order_strata(hla_diff, c("covset", "pheno"))
}

## --- covariate contribution, within variant ---
cov_diff <- data.table()
if (nrow(by_maf) && uniqueN(by_maf$covset) == 2) {
    cov_diff <- rbind(
        mk_diff(by_maf,   "covset", c("pcs", "pcs_sex_array"),
                c("pheno", "hla", "maf_bin", "maf_class"),
                c("_pcs", "_pcs_sex_array"))[, stratum := as.character(maf_bin)],
        mk_diff(tot_only, "covset", c("pcs", "pcs_sex_array"),
                c("pheno", "hla", "stratum"),
                c("_pcs", "_pcs_sex_array")),
        fill = TRUE)
    cov_diff <- order_strata(cov_diff, c("hla", "pheno"))
}

########################################################################################
## Write the tables
########################################################################################

fw <- function(d, name) {
    if (!nrow(d)) { message("skip empty table: ", name); return(invisible(NULL)) }
    f <- paste0(OUT_DIR, name)
    write.table(d, f, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
    message("wrote ", f, "  (", nrow(d), " rows)")
}

fw(per_bin,    "greml_ldms_h2_per_bin.tsv")
fw(by_maf,     "greml_ldms_h2_by_maf_bin.tsv")
fw(by_maf_cum, "greml_ldms_h2_by_maf_cumulative.tsv")
fw(by_ld,      "greml_ldms_h2_by_ld_group_and_total.tsv")
fw(hla_diff,   "greml_ldms_h2_hla_contribution.tsv")
fw(cov_diff,   "greml_ldms_h2_covar_contribution.tsv")
fw(prev_sens,  "greml_ldms_h2_prevalence_sensitivity.tsv")
fw(qc,         "greml_ldms_convergence_qc.tsv")

## NO SOURCE-DATA FILE IS WRITTEN HERE ANY MORE.
##
## This script used to stack per_bin, by_maf_bin, by_maf_cumulative and by_ld_group into
## plots/paper_tables/Source_data_heritability_greml_ldms_eur_tier2.tsv. There is now ONE
## source-data table for the paper, written by
## plot_heritability_ldsc_and_greml_ldms_paper_figure.R, and it carries these same GREML rows
## alongside the LDSC and S-LDSC ones, with the observed-scale estimates and the per-run
## convergence facts on every row:
##
##   plots/paper_tables/Source_data_heritability_ldsc_and_greml_ldms_eur_tier2.tsv
##
## Two files meant two things to keep in step and two files a reader had to join by hand, so
## the paper-facing copy lives in one place. What stays here is the DIAGNOSTIC collation: the
## fw() tables above are all 12 runs (both covariate sets), the HLA and covariate-set
## contrasts and the prevalence sensitivity, none of which the paper table carries. Those are
## the reason to run this script; they are not source data.

########################################################################################
## Formatted tables - console and a markdown file to paste into the step 66 write-up
########################################################################################

fmt_est <- function(e, s) ifelse(is.na(e), "NA",
                         ifelse(is.na(s), sprintf("%.4f (NA)", e), sprintf("%.4f (%.4f)", e, s)))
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

md <- c("# GREML-LDMS SNP heritability, 2 LD groups x 4 MAF bins",
        "",
        sprintf("Generated %s from %d of %d runs.", format(Sys.time(), "%Y-%m-%d %H:%M"),
                uniqueN(per_bin$run), nrow(runs)),
        "",
        "All h2 on the LIABILITY scale (Lee et al. 2011, ascertainment-corrected), for imputed",
        "variants with MAF >= 0.001. Values are `estimate (SE)`. p is a one-sided Wald test,",
        "z = estimate/SE, H1: h2 > 0; z is identical on the observed and liability scales.",
        "SEs for sums of components use the delta method on gcta's sampling covariance matrix.",
        "")

sec <- function(title, lines) c(paste0("## ", title), "", lines, "")

## --- headline totals ---
tot <- by_ld[stratum == "TOTAL (MAF >= 0.001)"]
if (nrow(tot)) {
    md <- c(md, sec("Total SNP heritability",
        md_table(tot[, .(Run = run, K = sprintf("%.3f", prevalence), `SNPs` = fmt_n(nsnp),
                         `h2 liability (SE)` = fmt_est(h2_liab, h2_liab_se),
                         `h2 observed (SE)`  = fmt_est(h2_obs, h2_obs_se),
                         z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))
}

## --- frequency split, the headline table ---
if (nrow(by_maf)) {
    md <- c(md, sec("By MAF bin (summed over the 2 LD groups)",
        md_table(by_maf[, .(Run = run, `MAF bin` = as.character(maf_bin), Class = as.character(maf_class),
                            SNPs = fmt_n(nsnp),
                            `h2 liability (SE)` = fmt_est(h2_liab, h2_liab_se),
                            z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))
}

if (nrow(by_maf_cum)) {
    md <- c(md, sec("Cumulative: h2 from variants with MAF >= threshold (comparable to the LDSC figure in step 47.1)",
        md_table(by_maf_cum[, .(Run = run, `MAF >=` = as.character(maf_threshold), SNPs = fmt_n(nsnp),
                                `h2 liability (SE)` = fmt_est(h2_liab, h2_liab_se),
                                z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))
}

if (nrow(per_bin)) {
    md <- c(md, sec("Per bin (LD group x MAF bin)",
        md_table(per_bin[, .(Run = run, `LD group` = as.character(ld_group),
                             `MAF bin` = as.character(maf_bin), SNPs = fmt_n(nsnp),
                             `V(G) (SE)` = fmt_est(V, V_se),
                             `h2 liability (SE)` = fmt_est(h2_liab, h2_liab_se),
                             `% of total h2` = sprintf("%.1f", pct_of_total_h2),
                             z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))
}

if (nrow(by_ld)) {
    md <- c(md, sec("By LD group",
        md_table(by_ld[, .(Run = run, Stratum = stratum, SNPs = fmt_n(nsnp),
                           `h2 liability (SE)` = fmt_est(h2_liab, h2_liab_se),
                           z = sprintf("%.1f", z), p = fmt_p(p_one_sided))])))
}

if (nrow(hla_diff)) {
    md <- c(md, sec("HLA contribution (with HLA - no HLA), within covariate set",
        c(md_table(hla_diff[, .(Pheno = as.character(pheno), Covset = as.character(covset),
                                Stratum = stratum,
                                `h2 with HLA (SE)` = fmt_est(h2_liab_with, h2_liab_se_with),
                                `h2 no HLA (SE)`   = fmt_est(h2_liab_without, h2_liab_se_without),
                                `h2 from HLA (SE)` = fmt_est(h2_liab_diff, h2_liab_diff_se),
                                `% of h2` = sprintf("%.1f", pct_of_h2_from_diff),
                                p = fmt_p(p_one_sided))]),
          "",
          "SE ignores the positive covariance between the two runs (same individuals,",
          "overlapping SNPs), so it is an upper bound and p is conservative.")))
}

if (nrow(cov_diff)) {
    md <- c(md, sec("Covariate contribution (PCs only - PCs+sex+array), within variant",
        c(md_table(cov_diff[, .(Pheno = as.character(pheno), HLA = as.character(hla),
                                Stratum = stratum,
                                `h2 PCs (SE)` = fmt_est(h2_liab_pcs, h2_liab_se_pcs),
                                `h2 PCs+sex+array (SE)` = fmt_est(h2_liab_pcs_sex_array, h2_liab_se_pcs_sex_array),
                                `difference (SE)` = fmt_est(h2_liab_diff, h2_liab_diff_se),
                                `% of h2` = sprintf("%.1f", pct_of_h2_from_diff),
                                p = fmt_p(p_one_sided))]),
          "",
          "A POSITIVE difference means adding sex and array LOWERED h2. Expect that if array",
          "is absorbing the between-study structure 3.5 found in the off-diagonals - it is the",
          "covariate working, not a fault. The two runs differ only in 8-9 fixed effects and",
          "are therefore strongly correlated, so this SE is a loose upper bound and p a screen",
          "rather than a test. And note V(G)/Vp means a different thing in each arm: Vp is",
          "variance AFTER the fixed effects, so both numerator and denominator move.")))
}

if (nrow(prev_sens)) {
    md <- c(md, sec("Prevalence sensitivity of the total (this spread exceeds every SE above)",
        md_table(dcast(prev_sens, run ~ K, value.var = "h2_liab")[
            , lapply(.SD, function(x) if (is.numeric(x)) sprintf("%.3f", x) else x)])))
}

if (nrow(qc)) {
    md <- c(md, sec("Convergence QC (the three checks from step 5)",
        md_table(qc[, .(Run = run, Status = status, n = fmt_n(n), Bins = n_bins,
                        `fixed eff` = paste0(n_fixed, "/", n_fixed_expected),
                        `fixed eff ok` = n_fixed_ok,
                        Iters = n_iter, logL = sprintf("%.1f", logL),
                        `logL monotone` = logL_monotone,
                        `iter1 all +ve` = iter1_all_positive,
                        `final any -ve` = final_any_negative,
                        `LRT p (drop bin 1)` = fmt_p(lrt_pval_drop_component1),
                        `max mem` = max_memory)])))
}

missing <- setdiff(runs$run, unique(as.character(per_bin$run)))
if (length(missing)) {
    md <- c(md, sec("Runs not included", paste0("- ", missing, " (no readable .hsq)")))
}

md_file <- paste0(OUT_DIR, "greml_ldms_h2_tables.md")
writeLines(md, md_file)
message("wrote ", md_file)
cat(md, sep = "\n")

########################################################################################
## Figure - frequency split, same conventions as the step 47.1 supplementary figure
########################################################################################

if (nrow(by_maf)) {

    hla_labs <- c(with_HLA = "with HLA", no_HLA = "no HLA")
    cov_labs <- c(pcs = "PCs", pcs_sex_array = "PCs+sex+array")

    p1 <- ggplot(by_maf, aes(x = maf_bin, y = h2_liab, fill = pheno)) +
        geom_bar(stat = "identity", color = "black", position = position_dodge()) +
        geom_errorbar(aes(ymin = h2_liab - h2_liab_se, ymax = h2_liab + h2_liab_se),
                      width = .2, position = position_dodge(.9)) +
        facet_grid(covset + hla ~ pheno,
                   labeller = labeller(hla = hla_labs, covset = cov_labs)) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              plot.margin = unit(c(1, 1, 1, 1), "cm"), legend.position = "none") +
        labs(y = "Variant heritability\n(liability scale)", x = "MAF bin") +
        scale_fill_manual(values = phenotype_colors)

    p2 <- ggplot(by_maf_cum, aes(x = maf_threshold, y = h2_liab, fill = pheno)) +
        geom_bar(stat = "identity", color = "black", position = position_dodge()) +
        geom_errorbar(aes(ymin = h2_liab - h2_liab_se, ymax = h2_liab + h2_liab_se),
                      width = .2, position = position_dodge(.9)) +
        facet_grid(covset + hla ~ pheno,
                   labeller = labeller(hla = hla_labs, covset = cov_labs)) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              plot.margin = unit(c(1, 1, 1, 1), "cm"), legend.position = "none") +
        labs(y = "Variant heritability\n(liability scale)", x = "MAF threshold") +
        scale_fill_manual(values = phenotype_colors)

    p3 <- ggplot(by_maf, aes(x = maf_bin, y = nsnp, fill = pheno)) +
        geom_bar(stat = "identity", color = "black", position = position_dodge()) +
        facet_grid(covset + hla ~ pheno,
                   labeller = labeller(hla = hla_labs, covset = cov_labs)) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              plot.margin = unit(c(1, 1, 1, 1), "cm"), legend.position = "none") +
        labs(y = "Number of variants", x = "MAF bin") +
        scale_fill_manual(values = phenotype_colors)

    p <- ggarrange(p1, p2, p3, nrow = 3, align = "v", labels = c("a", "b", "c"))

    fig <- paste0(path.expand(FIG_DIR), "Supplementary_Figure_heritability_greml_ldms_eur_tier2.png")
    ## 4 facet rows per panel now (2 covsets x 2 variants), so give it more height
    ggsave(fig, p, width = 120, height = 230, dpi = 400, units = "mm", limitsize = TRUE, scale = 2)
    message("wrote ", fig)
}

########################################################################################
## Optional: proper per-bin LRTs.
##
## The Wald p-values above are the weak point of these tables - a Wald test on a variance
## component near zero is not reliable, and the rare/high-LD bins are exactly that case. gcta
## will test any subset of components with --reml-lrt, but each one refits a reduced model, so
## testing all 8 costs ~8x the REML time and the same memory. The commands below reproduce the
## submissions in step 5 with --reml-lrt added; run them only for the bins whose significance
## actually matters (the rare bins), not all 8.
########################################################################################

cmds <- c("## per-bin LRT re-runs - see the note at the end of collate_greml_ldms_heritability_tables.R",
          "# singularity exec iibdgc_postprocess_10_singularity.sif
          "path_gwas=\"/path/to/ibdgwas/IIBDGC/\"",
          "")
for (k in seq_len(nrow(runs))) {
    rr  <- runs[k]
    dir <- rr$grm_dir
    out <- sub("\\.hsq$", "_lrt", rr$hsq)
    ## match the run's covariate set, otherwise the LRT would be testing a different model
    covar_line <- if (rr$covset == "pcs") NULL else
        sprintf("  --covar %sgreml_ldms/phenotype_files/%s.covar \\", greml, rr$pheno)
    cmds <- c(cmds,
        sprintf("# %s - MEM as in step 5 for %s", rr$run, rr$pheno),
        sprintf("gcta --reml --reml-no-constrain --reml-lrt 1 2 3 4 5 6 7 8 \\"),
        sprintf("  --mgrm %smulti_GRMs.txt \\", dir),
        sprintf("  --pheno %sgreml_ldms/phenotype_files/%s.phen \\", greml, rr$pheno),
        sprintf("  --qcovar %sgreml_ldms/phenotype_files/%s.qcovar \\", greml, rr$pheno),
        covar_line,
        sprintf("  --prevalence %s --thread-num 16 --out %s", rr$prevalence, out),
        "")
}
writeLines(cmds, paste0(OUT_DIR, "greml_ldms_per_bin_lrt_commands.sh"))
message("wrote ", OUT_DIR, "greml_ldms_per_bin_lrt_commands.sh")

message("done")
