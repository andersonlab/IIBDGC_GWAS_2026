#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
set -euo pipefail

# Concatenate the --make-grm-part parts of ONE (group, maf_bin) into a single whole-genome GRM.
#
# Usage: bash greml_ldms_concat_grm_parts.sh <grm_dir> <group> <maf_bin> [n_part]
#   <grm_dir>  the grm/no_related directory that holds tmp_partitioned_by_maf_ld/
#   [n_part]   number of parts, must match --make-grm-part in
#              greml_ldms_make_grm_part_array*.sh (default 55)
#
# Shared by step_66_run_heritability_with_GREML_LDMS_vs2.md and its _noHLA /
# _eur_nojewish variants - only <grm_dir> differs between them.
#
# WHY THIS EXISTS:
# A GRM .bin is the lower triangle incl. diagonal, row-major, float32. gcta64
# --make-grm-part n i emits the COMPLETE rows for its block of individuals, and row k
# holds k entries indexed GLOBALLY. So parts are very unequal (with n=79059 and 55
# parts, part 1 is 4 MB and part 55 is 450 MB) and reassemble ONLY in numeric order.
# Any order sums to the same n(n+1)/2 floats, so a mis-ordered merge produces a file of
# exactly the right size and line count whose rows are misaligned after part 1 - gcta
# loads it without complaint and fits on a scrambled relatedness matrix. No size or
# line-count check can catch that; only the diagonal check in step 3.4 can.
#
# `cat ...part_55_*.grm.bin` gets the order right ONLY because gcta zero-pads the part
# index to the width of n_part (part_55_01 ... part_55_55), which makes the shell's
# lexicographic glob agree with numeric order. Verified on the completed run: the
# diagonals are ~1 at every row including the last. Were the index unpadded, the glob
# would expand as 1, 10, 11, ..., 19, 2, 20, ... and silently corrupt the GRM.
# This script does not depend on that: it walks the parts in explicit numeric order and
# accepts either the padded or the unpadded spelling. It also refuses to merge an
# incomplete part set, which a bare `cat` glob would silently truncate.

grm_dir=${1:?usage: $0 <grm_dir> <group> <maf_bin> [n_part]}
group=${2:?usage: $0 <grm_dir> <group> <maf_bin> [n_part]}
maf_bin=${3:?usage: $0 <grm_dir> <group> <maf_bin> [n_part]}
n_part=${4:-55}

base="allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group${group}_maf${maf_bin}"
stem="${grm_dir}/tmp_partitioned_by_maf_ld/${base}"
out="${grm_dir}/${base}"

echo "merging ${n_part} parts -> ${out}"

## gcta zero-pads the part index (part_55_01), but the width has varied between versions
## and there is no padding at all when n_part is single-digit. Resolve each index to
## whichever spelling actually exists rather than assuming one, so the numeric walk below
## works either way. Echoes the path, or returns 1 if no spelling exists.
part_file() {
    local part=$1 ext=$2 width candidate
    for width in 1 2 3 4
    do
        candidate=$(printf "%s.part_%s_%0${width}d.%s" "${stem}" "${n_part}" "${part}" "${ext}")
        if [[ -s "${candidate}" ]]
        then
            echo "${candidate}"
            return 0
        fi
    done
    return 1
}

## 1. all parts must be present and non-empty first: a missing part would otherwise
##    truncate the merge silently.
missing=0
for ext in grm.bin grm.id grm.N.bin
do
    for part in $(seq 1 "${n_part}")
    do
        if ! part_file "${part}" "${ext}" >/dev/null
        then
            echo "MISSING/EMPTY: ${stem}.part_${n_part}_${part}.${ext} (neither padded nor unpadded)" >&2
            missing=$(( missing + 1 ))
        fi
    done
done

if (( missing > 0 ))
then
    echo "refusing to merge group${group} maf${maf_bin}: ${missing} missing/empty part file(s)" >&2
    exit 1
fi

## 2. merge in NUMERIC part order (this is the whole point - see header)
for ext in grm.bin grm.id grm.N.bin
do
    : > "${out}.${ext}"
    for part in $(seq 1 "${n_part}")
    do
        cat "$(part_file "${part}" "${ext}")" >> "${out}.${ext}"
    done
done

## 3. completeness check: n ids, and n(n+1)/2 float32 values in each binary.
##    NB this catches truncation / missing parts only - it can NOT detect a
##    wrong part order, because any order sums to the same byte count. Ordering
##    is guaranteed by the seq loop above; to verify it on the data, check that
##    the GRM diagonal is ~1 (see step 3.4 in the step_66 markdown).
n=$(wc -l < "${out}.grm.id")
expected_bytes=$(( n * (n + 1) / 2 * 4 ))
status=0

for ext in grm.bin grm.N.bin
do
    actual=$(stat -c %s "${out}.${ext}")
    if [[ "${actual}" != "${expected_bytes}" ]]
    then
        echo "SIZE MISMATCH ${out}.${ext}: got ${actual}, expected ${expected_bytes} (n=${n})" >&2
        status=1
    fi
done

if (( status == 0 ))
then
    echo "merged group${group} maf${maf_bin}: n=${n}, ${expected_bytes} bytes per binary - OK"
fi

exit "${status}"
