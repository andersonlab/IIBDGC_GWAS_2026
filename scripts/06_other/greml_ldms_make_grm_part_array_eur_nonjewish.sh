#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
set -euo pipefail

# Run as one element of an LSF job array: bsub -J"greml_grm_part[1-TOTAL]%THROTTLE" bash greml_ldms_make_grm_part_array_eur_nonjewish.sh
# Decodes LSB_JOBINDEX into (chr, group, maf_bin, part) and runs the corresponding
# gcta64 --make-grm-part call. Keep N_CHR/N_GROUP/N_MAF/N_PART in sync with the
# submission command and with step_66_run_heritability_with_GREML_LDMS_vs2_eur_nojewish.md.

path_gwas="/path/to/ibdgwas/IIBDGC/"

N_GROUP=4
N_MAF=4
N_PART=55

idx=$((LSB_JOBINDEX - 1))
part=$(( idx % N_PART + 1 )); idx=$(( idx / N_PART ))
maf_bin=$(( idx % N_MAF + 1 )); idx=$(( idx / N_MAF ))
group=$(( idx % N_GROUP + 1 )); idx=$(( idx / N_GROUP ))

maf_lower=(0.001 0.005 0.01 0.05)
maf_upper=(0.005 0.01 0.05 "")

maf=${maf_lower[$((maf_bin-1))]}
max_maf=${maf_upper[$((maf_bin-1))]}
maf_flags="--maf ${maf}"
if [[ -n "${max_maf}" ]]; then
    maf_flags="${maf_flags} --max-maf ${max_maf}"
fi

echo "LSB_JOBINDEX=${LSB_JOBINDEX} -> group=${group} maf_bin=${maf_bin} part=${part} (${maf_flags})"

/path/to/software/username/gcta-1.94.1-linux-kernel-3-x86_64/./gcta64 \
    --mbfile ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/grm/no_related/allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9_plink_files \
    --extract ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/snp_groups/allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group${group}.txt \
    --keep ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/unrelated_eur_nonjewish_allchr_0.1_pruned.grm.id \
    ${maf_flags} \
    --thread-num 8 \
    --make-grm-part ${N_PART} ${part} \
    --out ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_eur_nonjewish/grm/no_related/tmp_partitioned_by_maf_ld/allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group${group}_maf${maf_bin}
