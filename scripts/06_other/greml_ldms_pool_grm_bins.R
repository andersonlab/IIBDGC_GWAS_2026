#!/usr/bin/env Rscript
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#

# Pool two GCTA GRMs built on DISJOINT SNP sets into a single GRM - exactly.
#
# Usage: Rscript greml_ldms_pool_grm_bins.R <prefix_in_1> <prefix_in_2> <prefix_out>
#
# Shared by step_66_run_heritability_with_GREML_LDMS_vs2.md and its _noHLA variant - only
# the prefixes differ between them.
#
# WHY THIS IS EXACT, AND WHY IT BEATS REBUILDING WITH GCTA
# A GCTA GRM is a SNP-count-weighted mean of per-SNP outer products,
#     A_g = (1/M_g) * sum_{i in g} z_i z_i'
# so for two disjoint SNP sets with per-pair counts N1 and N2,
#     A_pooled = (N1*A1 + N2*A2) / (N1 + N2)        N_pooled = N1 + N2
# The LD groups partition the SNPs and the MAF ranges are disjoint, and both inputs were
# built on the same --keep set, so z is standardised by the same in-sample allele
# frequencies in both. The pooled matrix is therefore what gcta would produce from the
# union of the two SNP sets - no approximation. That turns a 440-element --make-grm-part
# job array into one streaming I/O pass.
#
# Weighting uses the PER-PAIR N from .grm.N.bin, not a scalar taken from its first value,
# so this stays correct whether or not genotype missingness makes N vary across pairs.
#
# LAYOUT NOTES (easy to get wrong)
#  - .grm.bin and .grm.N.bin are both the lower triangle INCLUDING the diagonal, row-major,
#    float32 -> readBin(what = numeric(), size = 4). Reading .grm.N.bin as integer returns
#    nonsense (a true N of 171377 comes back as 1210539072).
#  - n(n+1)/2 exceeds 2^31 for n ~ 79k, and R's readBin caps n below 2^31, so the pass MUST
#    be chunked and the element counts MUST stay doubles.
#
# Verify the output with step 3.4 of the step_66 markdown (diagonals ~1, off-diagonals ~0,
# N_pooled = N1 + N2). That check is what makes a hand-rolled binary merge safe.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
    stop("usage: greml_ldms_pool_grm_bins.R <prefix_in_1> <prefix_in_2> <prefix_out>")
}
p1 <- args[1]
p2 <- args[2]
po <- args[3]

## 1. the two inputs must describe the SAME individuals in the SAME order, or the pooled
##    matrix is meaningless. Compare the id files rather than just their line counts.
id1 <- readLines(paste0(p1, ".grm.id"))
id2 <- readLines(paste0(p2, ".grm.id"))
if (!identical(id1, id2)) {
    stop("FATAL: .grm.id differ between the two inputs - refusing to pool")
}

n <- length(id1)
total <- n * (n + 1) / 2          # double on purpose: > 2^31 for n ~ 79k
cat(sprintf("pooling n=%d, %.0f elements per binary\n", n, total))

expected_bytes <- total * 4
for (p in c(p1, p2)) {
    for (ext in c("grm.bin", "grm.N.bin")) {
        actual <- file.info(paste0(p, ".", ext))$size
        if (is.na(actual)) stop(sprintf("FATAL: missing %s.%s", p, ext))
        if (actual != expected_bytes) {
            stop(sprintf("FATAL: %s.%s is %.0f bytes, expected %.0f (n=%d)",
                         p, ext, actual, expected_bytes, n))
        }
    }
}

## 2. stream both inputs and write the pooled result. ~200 MB per open stream.
CHUNK <- 5e7

fa1 <- file(paste0(p1, ".grm.bin"),   "rb"); fn1 <- file(paste0(p1, ".grm.N.bin"), "rb")
fa2 <- file(paste0(p2, ".grm.bin"),   "rb"); fn2 <- file(paste0(p2, ".grm.N.bin"), "rb")
foa <- file(paste0(po, ".grm.bin"),   "wb"); fon <- file(paste0(po, ".grm.N.bin"), "wb")
on.exit(lapply(list(fa1, fn1, fa2, fn2, foa, fon), close), add = TRUE)

remaining <- total
first_n_pooled <- NA
while (remaining > 0) {

    k <- min(CHUNK, remaining)

    a1 <- readBin(fa1, what = numeric(), n = k, size = 4)
    m1 <- readBin(fn1, what = numeric(), n = k, size = 4)
    a2 <- readBin(fa2, what = numeric(), n = k, size = 4)
    m2 <- readBin(fn2, what = numeric(), n = k, size = 4)

    if (length(a1) != k || length(m1) != k || length(a2) != k || length(m2) != k) {
        stop("FATAL: input stream ended early - truncated GRM?")
    }

    ms <- m1 + m2
    # a pair with no SNPs in either bin has no defined relatedness; emit 0 rather than NaN
    pooled <- ifelse(ms > 0, (m1 * a1 + m2 * a2) / ms, 0)

    writeBin(pooled, foa, size = 4)
    writeBin(ms,     fon, size = 4)

    if (is.na(first_n_pooled)) first_n_pooled <- ms[1]
    remaining <- remaining - k
}

## 3. both inputs must now be exhausted - a leftover element means the sizes lied.
if (length(readBin(fa1, what = numeric(), n = 1, size = 4)) > 0 ||
    length(readBin(fa2, what = numeric(), n = 1, size = 4)) > 0) {
    stop("FATAL: input longer than n(n+1)/2 - layout assumption wrong")
}

writeLines(id1, paste0(po, ".grm.id"))

cat(sprintf("wrote %s: n=%d, first-pair N=%.0f - OK\n", po, n, first_n_pooled))
cat("now verify with step 3.4 (diagonals ~1, off-diagonals ~0, N_pooled = N1 + N2)\n")
