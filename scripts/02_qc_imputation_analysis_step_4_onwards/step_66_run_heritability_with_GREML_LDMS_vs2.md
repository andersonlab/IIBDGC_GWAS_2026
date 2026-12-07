<!--
Author: Laura Fachal
Institution: Wellcome Sanger Institute
ORCID: https://orcid.org/0000-0002-7256-9752
-->

## References

- https://yanglab.westlake.edu.cn/software/gcta/#GREMLinWGSorimputeddata
- https://pmc.ncbi.nlm.nih.gov/articles/PMC5934350/
- https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fng.3390/MediaObjects/41588_2015_BFng3390_MOESM33_ESM.pdf
- https://www.nature.com/articles/s41588-018-0108-x#Sec8

## How this document is organised

This file drives **two parallel GREML-LDMS analyses** that differ only in whether the chr6 HLA
region is included:

| variant | GRM / output root | what it is |
|---------|-------------------|------------|
| `full`  | `greml/greml_ldms/`       | all variants, MAF >= 0.001 |
| `nohla` | `greml/greml_ldms_nohla/` | the same, minus the expanded chr6 HLA region (0.3) |

and, in step 5 only, **two covariate sets** on top of each:

| covset | gcta flags | fixed effects |
|--------|-----------|---------------|
| `pcs`           | `--qcovar ${ph}.qcovar`                         | intercept + 10 EUR PCs = 11 |
| `pcs_sex_array` | `--qcovar ${ph}.qcovar --covar ${ph}.covar`     | the above + sex + array = 19 (cd) / 20 (uc, ibd) |

3 phenotypes x 2 variants x 2 covariate sets = **12 REML runs**, collated into one set of
tables by step 6. Step 7 then draws the paper figure from the six `pcs_sex_array` runs only,
alongside the LDSC estimates.

**The covariate set only changes step 5.** The GRMs (steps 0-3) and the phenotype/covariate
files (step 4) are identical for both covsets, so the second covset costs 6 extra REML fits
and nothing else - do NOT rebuild any GRM for it.

Every code block below is written once and run twice - set `VARIANT=full` or `VARIANT=nohla`
in step 0 and re-run the block (and, for step 5, `COVSET` too). Three things are deliberately
**shared and must be created only once**, because the whole point is that the variants stay
comparable:

1. **The keep list** (0.1 / 0.2) - `${keep}` below. Both variants use the full model's
   `unrelated_grm_allchr_0.1_pruned.grm.id`, 79,059 individuals. The `_nohla` helper scripts
   hardcode this too, so it is not variant-switched anywhere.
2. **The phenotype and covariate files** (step 4) - `${pheno_dir}` below, under
   `greml_ldms/phenotype_files/` regardless of variant.
3. **The chr1-5,7-22 LD-score groups** (step 2). Only chr6 changes when the HLA is dropped, so
   the `nohla` variant re-runs steps 1 and 2 on chr6 alone and reuses the full run's other 21
   chromosomes. NB this means chr6 LD-group membership is *not* comparable between the two
   variants - the chr6 quartiles are recomputed on the smaller bfile. See the note at the end
   of 3.4.

Section numbering skips 3.2 - kept as-is so cross-references from older notes still resolve.

## Step 0: set up the path

Run this block in every new shell. Everything below depends on it.

```bash

# singularity exec iibdgc_postprocess_10_singularity.sif

path_gwas="/path/to/ibdgwas/IIBDGC/"
pheno=(cd uc ibd)

base=allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9
plink_dir=${path_gwas}post_imputation/2022/analysis/metaanalysis/annotation/matrix/individual_files/plink_files_version_april2025
greml_root=${path_gwas}post_imputation/2022/analysis/metaanalysis/greml
log=${greml_root}/log

## SHARED ACROSS BOTH VARIANTS - NOT switched below. See "How this document is organised".
keep=${greml_root}/greml_ldms/unrelated_grm_allchr_0.1_pruned.grm.id
pheno_dir=${greml_root}/greml_ldms/phenotype_files

## ------------------------------------------------------------------------------------------
## Pick the variant for this shell session.
## ------------------------------------------------------------------------------------------
VARIANT=nohla        # full | nohla

case ${VARIANT} in
    "full")
        greml=${greml_root}/greml_ldms
        sfx=""                      # suffix on helper-script names and log-file names
        CHRS=$(seq 1 22)            # steps 1 and 2 run on all chromosomes
        ;;
    "nohla")
        greml=${greml_root}/greml_ldms_nohla
        sfx="_nohla"
        CHRS=6                      # only chr6 changes; steps 1/2 reuse the full run's rest
        ;;
    *)
        echo "VARIANT must be full or nohla - aborting" >&2
        ;;
esac

## ------------------------------------------------------------------------------------------
## Pick the covariate set. USED BY STEP 5 ONLY - steps 0-4 do not depend on it, so there is
## no need to re-run them when switching. cov_tag goes into the --out prefix and cov_log into
## the LSF log names; both are empty-equivalent for COVSET=pcs so the existing 6 runs keep
## exactly the file names they already have on disk.
## ------------------------------------------------------------------------------------------
COVSET=pcs_sex_array          # pcs | pcs_sex_array

case ${COVSET} in
    "pcs")
        cov_tag="pcs"                 # --qcovar only: intercept + 10 EUR PCs
        cov_log=""
        ;;
    "pcs_sex_array")
        cov_tag="pcs_sex_array"       # --qcovar + --covar (sex, array)
        cov_log="_sex_array"
        ;;
    *)
        echo "COVSET must be pcs or pcs_sex_array - aborting" >&2
        ;;
esac

echo "VARIANT=${VARIANT}  greml=${greml}  sfx='${sfx}'  CHRS=$(echo ${CHRS} | tr '\n' ' ')"
echo "COVSET=${COVSET}  cov_tag='${cov_tag}'  cov_log='${cov_log}'"

mkdir -p ${greml} ${log} ${greml}/ld_scores ${greml}/snp_groups ${greml}/grm/no_related
for ph in ${pheno[@]}
do
    mkdir -p ${greml}/${ph}/
done

```

### 0.1 make smaller combined bfile to identify unrelated samples

**SHARED - run once, for the `full` variant only.** The no-HLA variant reuses the keep list
this produces; dropping ~105 k HLA variants from a 4.8 M common-SNP relatedness GRM would not
change who is related, and re-deriving it would break comparability between the two variants
for no gain.

```bash

MEM=800

for chr in {1..22}
do
bsub -J"bgen_bed" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -n 4 \
-o ${log}/greml_ldms_eur_chr${chr}_related_1_stdout  \
-e ${log}/greml_ldms_eur_chr${chr}_related_1_stderr  \
"/path/to/software/username/plink_linux_x86_64_20181202/./plink \
--bfile ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9 \
--maf 0.1 \
--make-bed --out ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr${chr}_0.1"
done

wc -l ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr*_0.1.bim
# 4832172 total

for chr in {1..22}
do
ls -la ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr${chr}_0.1.*
done

rm ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/bed_list_ids.txt
for chr in {2..22}
do
echo "${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr${chr}_0.1.bed ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr${chr}_0.1.bim ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr${chr}_0.1.fam" \
>> ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/bed_list_ids.txt
done



MEM=180000
bsub -J"bgen_bed" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group -n 4 \
-o ${log}/greml_ldms_eur_allchr_related_2_stdout  \
-e ${log}/greml_ldms_eur_allchr_related_2_stderr  \
"/path/to/software/username/plink_linux_x86_64_20181202/./plink \
--bfile ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr1_0.1 \
--merge-list ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/bed_list_ids.txt \
--make-bed --out ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1"


wc -l ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1.bim
# 4832172

MEM=10000
bsub -J"bgen_bed" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group \
-o ${log}/greml_ldms_eur_allchr_related_3_stdout  \
-e ${log}/greml_ldms_eur_allchr_related_3_stderr  \
"/path/to/software/username/plink_linux_x86_64_20181202/./plink \
--bfile ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1 \
--indep-pairwise 50 5 0.2"

MEM=5000
bsub -J"bgen_bed" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -G your_hpc_group \
-o ${log}/greml_ldms_eur_allchr_related_4_stdout  \
-e ${log}/greml_ldms_eur_allchr_related_4_stderr  \
"/path/to/software/username/plink_linux_x86_64_20181202/./plink \
--bfile ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1 \
--extract ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/plink.prune.in \
--make-bed --out ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1_pruned"

wc -l ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1_pruned.bim
# 171377 

wc -l ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1.bim
# 4832172

MEM=62000

bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 4 -q long \
-o ${log}/greml_ldms_eur_total_0.1_pruned_grm_step0_stdout \
-e ${log}/greml_ldms_eur_total_0.1_pruned_grm_step0_stderr \
"gcta64 \
--bfile ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/allchr_0.1_pruned \
--make-grm \
--out ${greml_root}/greml_ldms/unrelated/total_grm_allchr_0.1_pruned \
--thread-num 4"
# COMPLETED

# clean up per-chr temp files now that they're merged into allchr_0.1(_pruned)
rm ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/chr*_0.1.*

```

### 0.2 define unrelated (more stringent as in tutorial, original paper using 0.5)

**SHARED - run once.** Output is `${keep}`, consumed by both variants and by both `_nohla` and
plain helper scripts.

```bash

MEM=3000

bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 4 -q long \
-o ${log}/greml_ldms_eur_related_pruned_step0_stdout \
-e ${log}/greml_ldms_eur_related_pruned_step0_stderr \
"gcta64 \
--grm  ${greml_root}/greml_ldms/unrelated/total_grm_allchr_0.1_pruned \
--grm-cutoff 0.025 \
--make-grm \
--out ${greml_root}/greml_ldms/unrelated_grm_allchr_0.1_pruned \
--thread-num 4"
# cutoff 0.025 -> COMPLETED: After pruning the GRM, there are 79059 individuals (23502 individuals removed).

wc -l ${keep}
# 79059

# remove no needed files:
rm -r ${path_gwas}post_imputation/2022/analysis/mendelian_randomization/tmp/
rm ${greml_root}/greml_ldms/unrelated_0.0125_grm_allchr_0.1_pruned.grm.id
rm ${greml_root}/greml_ldms/unrelated_0.0125_grm_allchr_0.1_pruned.log
rm ${greml_root}/greml_ldms/unrelated_grm_allchr_0.1_pruned.grm.bin
rm ${greml_root}/greml_ldms/unrelated_grm_allchr_0.1_pruned.grm.N.bin
rm ${greml_root}/greml_ldms/unrelated_grm.log
rm -r ${greml_root}/greml_ldms/unrelated/

```

### 0.3 define variants to exclude - `nohla` variant only

Nothing to do for `VARIANT=full`. This is the only step that is genuinely exclusive to one
variant; everything from step 1 on is the same code with different paths.

```
# HLA chr6:28,510,120 - 33,480,577
# HLA extended: 23510120 - 38480577
/path/to/user/git/IIBDGC_GWAS/scripts/other/list_HLA_variants_to_exclude.R
```

```bash
## VARIANT=nohla only

MEM=7000
chr=6

    bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
        -o ${log}/greml_ldms_eur_6_nohla_step0_nohla_stdout \
        -e ${log}/greml_ldms_eur_6_nohla_step0_nohla_stderr \
		"plink2 -bfile ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9 \
        --exclude ${greml_root}/greml_ldms_nohla/list_variants_hla_expanded_region.txt \
        --make-bed --out ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9_nohla"

wc -l ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.bim
# 859593

wc -l ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9_nohla.bim
# 751894

## 859593 - 751894 = 107,699 variants removed. 3.4 confirms 105,612 of them were above the
## MAF 0.001 floor and therefore actually present in the full run's GRMs.

```


## Step 1: segment based LD score

`CHRS` from step 0 does the variant switch: `full` runs all 22, `nohla` runs chr6 only and
reuses the full run's chr1-5,7-22 LD scores in step 2.

**Trap between steps 1 and 2:** gcta writes `--out ${greml}/allarrays_chr${chr}_....score.ld`,
but `greml_stratify_snps_by_ld_scores${sfx}.R` reads from `${greml}/ld_scores/`. Move the
`.score.ld` files into `ld_scores/` before running step 2, or step 2 fails on a missing file.

```bash

MEM=55000      # nohla/chr6 alone ran fine at 50000

for chr in ${CHRS}
	do
		bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 8 -q long \
        -o ${log}/greml_ldms_eur_${chr}_step1${sfx}_stdout \
        -e ${log}/greml_ldms_eur_${chr}_step1${sfx}_stderr \
		"gcta64 \
        --bfile $( [[ "${VARIANT}" == "nohla" ]] && echo ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9_nohla || echo ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9 ) \
        --keep ${keep} \
        --ld-score-region 200 \
        --thread-num 8 \
        --out ${greml}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9"
		
done

wc -l ${plink_dir}/allarrays_chr*_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.bim

```

## Step 2: stratify the SNPs by LD scores of individual SNPs in R

In each LD group, you can use the --maf and --max-maf options GCTA to further stratify the SNPs into MAF groups.
This is preferred because it is shown in Evans et al. (2018 Nature Genetics) stratifying SNPs by LD scores of individual SNPs as opposed to regional LD scores significantly improves the performance of GREML-LDMS.


```bash

MEM=800

for chr in ${CHRS}
	do
		bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
        -o ${log}/greml_ldms_eur_${chr}_step2${sfx}_stdout \
        -e ${log}/greml_ldms_eur_${chr}_step2${sfx}_stderr \
		"Rscript ~/git/IIBDGC_GWAS/scripts/other/greml_stratify_snps_by_ld_scores${sfx}.R ${chr}"
		
done

for chr in ${CHRS}
	do
        echo $chr && ls -la ${greml}/snp_groups/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group*.txt | wc -l
done

# concatenate into 4 groups.
# For VARIANT=nohla only chr6 comes from greml_ldms_nohla/; the other 21 chromosomes are the
# FULL run's group files, because their bfiles are byte-identical and re-running them would
# just reproduce the same quartiles. chr6 is the exception and its group membership is NOT
# comparable across variants - see the note at the end of 3.4.

for group in {1..4}
    do
        rm -f ${greml}/snp_groups/${base}.score_snp_group${group}.txt
        for chr in {1..22}
        do
            if [[ "${VARIANT}" == "nohla" && ${chr} -ne 6 ]]; then
                src=${greml_root}/greml_ldms/snp_groups
            else
                src=${greml}/snp_groups
            fi
            cat ${src}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group${group}.txt \
                >> ${greml}/snp_groups/${base}.score_snp_group${group}.txt
        done
    done

wc -l ${greml}/snp_groups/${base}.score_snp_group*.txt

```


## Step 3: making GRMs using SNPs stratified into different groups

### 3.1 Partition the GRM into parts

```bash

# create an mbfile (one bfile prefix per chromosome; --mbfile lets gcta64 process all of them
# in a single call). For VARIANT=nohla chr6 points at the HLA-stripped bfile from 0.3.
rm -f ${greml}/grm/no_related/${base}_plink_files
for chr in {1..22}
    do
        if [[ "${VARIANT}" == "nohla" && ${chr} -eq 6 ]]; then
            echo ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9_nohla
        else
            echo ${plink_dir}/allarrays_chr${chr}_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9
        fi
    done >> ${greml}/grm/no_related/${base}_plink_files

wc -l ${greml}/grm/no_related/${base}_plink_files   # 22
grep -c nohla ${greml}/grm/no_related/${base}_plink_files   # 1 for nohla, 0 for full


## create four maf bins - following the bins used with LDSC, closer to Evans 2018 approach:
# five MAF ranges from the WGS data: common (MAF ≥ 0.05), uncommon (0.01 ≤ MAF < 0.05), rare (0.0025 ≤ MAF < 0.01), very rare (0.0003 ≤ MAF < 0.0025)

# --maf 0.001 --max-maf 0.005
# --maf 0.005 --max-maf 0.01
# --maf 0.01 --max-maf 0.05
# --maf 0.05

## NB these are imputed-data bins, deliberately not the WGS ranges quoted above.
## Bin 1 starts at --maf 0.001, so SNPs with MAF < 0.001 are dropped from all 16 GRMs.
## That floor is INTENDED - h2 is only estimated for MAF >= 0.001 here.
## MAF is computed by gcta on the sample left after --keep. Both variants use the SAME keep
## list (79,059 individuals), so bin membership is identical between them except that the
## chr6 HLA variants excluded in 0.3 are absent from the nohla run - its per-bin counts in 3.4
## should therefore come out just below the full-run counts, and their total ~107,699 lower
## (859593 - 751894 on chr6), less whatever share of those sat below the MAF 0.001 floor.
## Confirmed in 3.4: 12,273,683 vs 12,379,295 SNPs, so 105,612 fewer, i.e. 2,087 of the
## excluded HLA variants were under the floor anyway.

## Submit as a single LSF job array instead of a per-chr bsub loop.
## --mbfile means gcta64 processes all 22 chromosomes in one call, so the job
## array only spans (group, maf_bin, part) - no chr dimension.
## greml_ldms_make_grm_part_array${sfx}.sh decodes $LSB_JOBINDEX into (group, maf_bin, part);
## keep N_GROUP/N_MAF/N_PART here in sync with that script. The two copies of that helper are
## identical except for the greml_ldms / greml_ldms_nohla paths - both --keep ${keep}.
## %400 throttles to at most 400 concurrently running array elements; tune to farm limits.

MEM=3000

mkdir -p ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/

N_GROUP=4
N_MAF=4
N_PART=55
TOTAL=$((N_GROUP * N_MAF * N_PART))
echo $TOTAL # 880

bsub -J"greml_grm_part[1-${TOTAL}]%400" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 8 -q normal \
    -o ${log}/greml_ldms_eur_step3_array_%I${sfx}_stdout \
    -e ${log}/greml_ldms_eur_step3_array_%I${sfx}_stderr \
    bash ~/git/IIBDGC_GWAS/scripts/other/greml_ldms_make_grm_part_array${sfx}.sh

## check for failures / still-pending elements (missing "Successfully" in the log):
grep -L "Successfully" ${log}/greml_ldms_eur_step3_array_*${sfx}_stdout | wc -l
# full: 0 after the resubmit loop below;  nohla: 0
grep -l "Successfully" ${log}/greml_ldms_eur_step3_array_*${sfx}_stdout | wc -l
# 880

## nohla had exactly one element land as a 0-byte file without reporting failure - a
## "Successfully" log is necessary but not sufficient, so check sizes too (3.3's helper also
## refuses to merge an empty part, which is the real backstop):
find ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/ -name "*.grm.bin" -size 0
# nohla had: ...score_snp_group1_maf2.part_55_32.grm.bin  (resubmitted individually, 231008668 bytes)


## resubmit only the failed / still-pending array indices in bulk:
## pull idx out of the "..._array_<idx><sfx>_stdout" filename.
## LSF caps job name length (-J string), so with a lot of failures the full
## comma list can be too long ("Bad job name. Job not submitted.") - chunk it.
mapfile -t FAILED_ARR < <(grep -L "Successfully" ${log}/greml_ldms_eur_step3_array_*${sfx}_stdout \
    | sed -E "s/.*_array_([0-9]+)${sfx}_stdout/\1/")
echo "failed/pending: ${#FAILED_ARR[@]}"

MEM=4500
CHUNK_SIZE=100
for ((i=0; i<${#FAILED_ARR[@]}; i+=CHUNK_SIZE))
    do
        chunk=$(IFS=,; echo "${FAILED_ARR[*]:i:CHUNK_SIZE}")
        bsub -J"greml_grm_part[${chunk}]%400" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 8 -q normal \
            -o ${log}/greml_ldms_eur_step3_array_%I${sfx}_stdout \
            -e ${log}/greml_ldms_eur_step3_array_%I${sfx}_stderr \
            bash ~/git/IIBDGC_GWAS/scripts/other/greml_ldms_make_grm_part_array${sfx}.sh
done


## output is flat (no per-chr subdirectory) since 3.1 ran --mbfile across all chromosomes in
## one call; expect 880 of each (N_GROUP * N_MAF * N_PART)
ls -la ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/* | wc -l

ls -la ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/*.grm.bin | wc -l
ls -la ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/*.grm.id | wc -l
ls -la ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/*.grm.N.bin | wc -l

grep -L "GRM has been saved" ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/${base}.score_snp_group*.log
# 0

```

### 3.3 Concatenate the results

```bash

## partitions are whole-genome (chr-agnostic, since 3.1 ran --mbfile across all chromosomes in
## one call) - concatenate the 55 --make-grm-part parts per (group, maf_bin) into one final GRM,
## giving N_GROUP * N_MAF = 16 GRMs in total. Only <grm_dir> differs between the variants.

## The parts MUST be concatenated in numeric part order. A GRM .bin is the lower triangle
## incl. diagonal, row-major, float32, and --make-grm-part i emits the complete rows for its
## block of individuals, where row k holds k GLOBALLY indexed entries - so parts are very
## unequal (part 1 ~4 MB, part 55 ~450 MB) and only reassemble in order 1..55. Any order sums
## to the same n(n+1)/2 floats, so a mis-ordered merge gives a file of exactly the right size
## and line count whose rows are misaligned after part 1; gcta loads it silently and fits on
## a scrambled GRM. No size or line-count check can catch that - only 3.4 below can.
##
## `cat ...part_55_*.grm.bin` (what the first pass of this analysis did, kept commented out
## below) is in fact SAFE here, because gcta zero-pads the part index (part_55_01 ...
## part_55_55) so the lexicographic glob agrees with numeric order; 3.4 confirms this on both
## completed runs. It is safe only by that coincidence though - with an unpadded index the glob
## would expand 1, 10, 11, ..., 19, 2, 20, ... and silently corrupt every GRM.
## greml_ldms_concat_grm_parts.sh removes the dependency on padding by walking the parts in
## explicit numeric order (accepting either spelling), and additionally refuses to merge if any
## of the 55 parts is missing or empty, which a bare glob would silently truncate - which is
## exactly the failure mode nohla hit in 3.1.

MEM=150
for group in {1..4}
	do
        for maf_bin in {1..4}
            do 
                bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
                -o ${log}/greml_ldms_eur_group${group}_maf${maf_bin}_concatenate_no_related_step3${sfx}_stdout \
                -e ${log}/greml_ldms_eur_group${group}_maf${maf_bin}_concatenate_no_related_step3${sfx}_stderr \
                "bash ~/git/IIBDGC_GWAS/scripts/other/greml_ldms_concat_grm_parts.sh \
                ${greml}/grm/no_related \
                ${group} ${maf_bin} 55"
        done
done

## the helper exits non-zero on a missing part or a size mismatch - check all 16 succeeded:
for group in {1..4}
	do
        for maf_bin in {1..4}
            do
                grep -h "OK\|MISMATCH\|MISSING\|refusing" ${log}/greml_ldms_eur_group${group}_maf${maf_bin}_concatenate_no_related_step3${sfx}_std*
        done
done

for group in {1..4}
	do
        for maf_bin in {1..4}
            do 
                ls -la ${greml}/grm/no_related/${base}.score_snp_group${group}_maf${maf_bin}.grm.bin
                ls -la ${greml}/grm/no_related/${base}.score_snp_group${group}_maf${maf_bin}.grm.id
                ls -la ${greml}/grm/no_related/${base}.score_snp_group${group}_maf${maf_bin}.grm.N.bin
    done
done


## SUPERSEDED - first pass, before the helper existed: plain glob `cat`, safe only via gcta's
## zero-padding. Kept as the record of how the nohla GRMs were originally built.
# for group in {1..4}
# 	do
#         for maf_bin in {1..4}
#             do 
#                 bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
#                 -o ${log}/greml_ldms_eur_group${group}_maf${maf_bin}_concatenate_no_related_step3${sfx}_stdout \
#                 -e ${log}/greml_ldms_eur_group${group}_maf${maf_bin}_concatenate_no_related_step3${sfx}_stderr \
#                 "cat ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/${base}.score_snp_group${group}_maf${maf_bin}.part_55_*.grm.bin > \
#                 ${greml}/grm/no_related/${base}.score_snp_group${group}_maf${maf_bin}.grm.bin
#                 cat ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/${base}.score_snp_group${group}_maf${maf_bin}.part_55_*.grm.id > \
#                 ${greml}/grm/no_related/${base}.score_snp_group${group}_maf${maf_bin}.grm.id
#                 cat ${greml}/grm/no_related/tmp_partitioned_by_maf_ld/${base}.score_snp_group${group}_maf${maf_bin}.part_55_*.grm.N.bin > \
#                 ${greml}/grm/no_related/${base}.score_snp_group${group}_maf${maf_bin}.grm.N.bin"
#         done
# done

```

### 3.4 Verify the merged GRMs

Two things to check, because the size/line-count checks in 3.3 cannot detect a bad part order
(any part order sums to the same byte count):

1. **Part order** - compare the GRM diagonal against off-diagonal entries. Row j's diagonal
   sits at float offset `j(j+1)/2 - 1` and entry (j,1) at `j(j-1)/2`, so a handful of `seek`s
   is enough; no need to read the 12 GB. In a correctly ordered GRM the sampled diagonals
   centre on 1 and the off-diagonals on 0. If the parts were mis-ordered, the diagonal
   offsets would land on off-diagonal entries, so BOTH sets would centre on 0 - that
   separation is the test, not the spread.

   Note this samples only entry (j,**1**), i.e. every sampled pair involves individual 1.
   That is sufficient for an ordering check but is 10 pairs out of ~3.1 billion, so do not
   read anything about relatedness into individual values here - individual 1 may simply be
   atypical. Use 3.5 for that.

   Do **not** test the diagonal against a tight tolerance. Observed scatter grows sharply as
   MAF falls - the individual sampled diagonals span ~0.01-2.82 in maf1 but only ~0.99-1.03 in
   the two large maf4 bins - so a fixed tolerance flags the rare bins as broken when the part
   order is fine. Both variants show the same pattern, as expected: dropping the chr6 HLA
   region removes ~105.6 k of ~12.4 M variants.

   That scatter is NOT just sampling noise, and it should not be waved away as such. For a
   truly unrelated pair with the ~82 k SNPs in the group 4 / maf1 bin, simulation puts the
   diagonal sd at ~0.048 and the off-diagonal sd at ~0.0033; the sd of the 10 sampled
   diagonals there is ~0.91, roughly 19x too large (a 10-point sd is itself imprecise, so read
   the order of magnitude, not the figure). The cause is standardisation: gcta divides each
   SNP's contribution by an in-sample 2p(1-p), which at MAF 0.001 is ~0.002, so any mismatch
   between the pooled allele frequency and the frequency in an individual's own cohort is
   amplified enormously. Across a multi-study sample this inflates both diagonals and
   within-cohort off-diagonals. NB the relevant structure is between-study and within-Europe,
   NOT between ancestries: this is a European-only (tier 2 EUR) sample and the PCs were
   estimated within it. It is a real property of the data that affects the rare-MAF variance
   components - quantify it with 3.5 before interpreting them, rather than treating it as
   noise.

   **The two variants together control for SNP count**, which neither does alone: group 1 /
   maf4 (70,762 SNPs, common) stays within ~0.86-1.09, while group 4 / maf1 (81,706 SNPs,
   rare) swings ~0.01-2.82. Similar SNP counts, wildly different scatter - so the driver is
   the MAF of the bin, not how few SNPs are in it, which is what the standardisation argument
   above predicts.

   3.5 splits the claim in two. The dispersion is real and scales with MAF as described. The
   "within-cohort" half is not: the near/far shift turns out to be flat in MAF, and the
   rare-bin spread and right skew are just as large for far pairs as for near ones. So the
   amplification is not mediated by cohort membership. See the ANSWER block at the end of 3.5.
2. **SNPs per bin** - from `.grm.N.bin`, which is float32, NOT int32 (gcta's own `ReadGRMBin`
   uses `what = numeric(0), size = 4`). Reading it as an integer reinterprets the bits and
   prints nonsense: a true N of 171377 comes back as 1210539072.

```R
# # singularity exec iibdgc_postprocess_10_singularity.sif

MEM=4000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# set to "greml_ldms" for the full run, "greml_ldms_nohla" for the no-HLA run
VARIANT_DIR <- "greml_ldms"

prefix_of <- function(group, maf) paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/",VARIANT_DIR,"/grm/no_related/allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group",group,"_maf",maf)

for (maf in 1:4) {

    for (group in 1:4) {

        prefix <- prefix_of(group, maf)

        n <- as.integer(system(paste0("wc -l < ", prefix, ".grm.id"), intern = TRUE))

        # 1. diagonal vs off-diagonal spot-check. float32 -> what = numeric(), size = 4.
        #    offsets are computed as doubles: j*(j+1)/2*4 overflows 32-bit ints for large j.
        BinFile <- file(paste0(prefix, ".grm.bin"), "rb")
        js <- unique(pmin(c(2, 500, 1000, 1437, 1438, 1500, 3000, 20000, 50000, n), n))

        read_at <- function(offset_in_floats) {
            seek(BinFile, offset_in_floats * 4)
            readBin(BinFile, what = numeric(), n = 1, size = 4)
        }

        diags   <- sapply(js, function(j) read_at(j * (j + 1) / 2 - 1))  # (j,j)
        offdiag <- sapply(js, function(j) read_at(j * (j - 1) / 2))      # (j,1)
        close(BinFile)

        # ordered GRM: diagonals centre on 1, off-diagonals on 0.
        # mis-ordered GRM: the diagonal offsets land on off-diagonal entries, so both
        # centre on 0. Test the SEPARATION, not the spread (see notes above).
        order_ok <- mean(diags) > 0.8 && mean(diags) < 1.2 && abs(mean(offdiag)) < 0.05

        # 2. number of SNPs used for this (group, maf) bin - first value of .grm.N.bin
        NFile <- file(paste0(prefix, ".grm.N.bin"), "rb")
        snp_count <- readBin(NFile, what = numeric(), n = 1, size = 4)
        close(NFile)

        print(paste("group", group, "maf", maf, "n", n, "nsnp", snp_count,
                    "order_ok", order_ok,
                    "mean_diag", round(mean(diags), 4),
                    "mean_offdiag", round(mean(offdiag), 5)))
        print(data.frame(j = js, diag = diags, offdiag = offdiag))

    }

}

# expect: n = 79059 in all 16 (the shared keep list from 0.2), order_ok TRUE everywhere, and
# the 4 maf bins of a group summing to that group's snp_groups/...score_snp_group<g>.txt line
# count, minus the SNPs below the MAF 0.001 floor (bin 1 starts at --maf 0.001: dropping
# MAF < 0.001 is intended).
#
# VERIFIED on both completed runs - all 16 GRMs pass in each:
#                         full                    nohla
#   n              79059 in all 16          79059 in all 16
#   order_ok       TRUE in all 16           TRUE in all 16
#   mean_diag      0.933 .. 1.108           0.933 .. 1.086
#   mean_offdiag  -0.0024 .. +0.0272       -0.0025 .. +0.0288   (~34x separation at worst,
#                                                                group 4 / maf1)
# Diagonals are ~1 at every sampled row including the last (j = n), so the parts are in the
# correct order and the sample ordering matches the .grm.id list.
#
# SNPs per bin (first value of .grm.N.bin) - FULL:
#            maf1        maf2        maf3        maf4   |  group total
#  group 1  2,034,978     432,952     322,889      72,924 |   2,863,743
#  group 2    656,167     463,966     999,138   1,032,565 |   3,151,836
#  group 3    162,380     132,925     676,513   2,204,429 |   3,176,247
#  group 4     84,205      74,463     442,425   2,586,376 |   3,187,469
#                                                          -----------
#                                                total     12,379,295
#
# SNPs per bin - NOHLA:
#            maf1        maf2        maf3        maf4   |  group total
#  group 1  2,021,352     428,502     317,913      70,762 |   2,838,529
#  group 2    654,264     463,662     992,493   1,014,697 |   3,125,116
#  group 3    158,047     131,363     673,774   2,186,430 |   3,149,614
#  group 4     81,706      70,695     436,746   2,571,277 |   3,160,424
#                                                          -----------
#                                                total     12,273,683
#
# Same shape in both: group totals agree to within 11%, group 1 (lowest LD scores) is the
# smallest because it is enriched for rare variants, more of which fall below the MAF 0.001
# floor, and the MAF gradient runs the right way (group 1 dominated by maf1, group 4 by maf4).
#
# Cross-check between the variants. Every one of the 16 nohla bins is below its full-run
# counterpart, as it must be, and the totals differ by 12,379,295 - 12,273,683 = 105,612.
# Predicted was ~107,699 (859593 - 751894 chr6 variants excluded in 0.3), so 2,087 of the
# excluded HLA variants sat below the MAF 0.001 floor and were never counted in the full run
# either. A nohla count ABOVE the full run in any bin would mean the wrong snp_groups list or
# the wrong mbfile was picked up in 3.1.
#
# The loss is spread almost evenly across the four LD groups (g1 25,214; g2 26,720; g3 26,633;
# g4 27,045), each ~1/4 of 107,699. That is NOT the HLA sitting in one LD quartile - steps 1
# and 2 recomputed the chr6 LD scores and quartiles on the no-HLA bfile, so this is a fresh
# quartile split of a smaller chr6 rather than the old split with variants deleted from it.
# Do not read the per-group deltas as "which LD group the HLA was in"; chr6 group membership
# is not comparable between the two variants.

```

### 3.5 Quantify cohort structure in the off-diagonals

3.4 only samples column 1, so it says nothing about how off-diagonals behave in general. This
samples off-diagonal pairs across the whole matrix and splits them by whether the two
individuals are **near each other in the GRM ordering**.

Why that split: the GRM ordering follows the .fam order of the merged `allarrays` bfiles, which
were built per study/array, so a small index distance is a proxy for "same cohort". If the
rare-MAF inflation is driven by cohort-specific allele frequencies and correlated imputation
error, near pairs will sit systematically above far pairs in maf1/maf2 and the gap will shrink
or vanish in maf4. If instead near and far look alike everywhere, the inflation is not cohort
structure and the rare bins can be read at face value.

The full run came back in between: near pairs do sit above far pairs, in all 16 bins, but the
gap is flat in MAF (largest in maf4, in fact), so it is not the rare-bin inflation. Full
numbers and what they mean for step 5 are in the ANSWER block at the end of this section.

Two caveats. The proxy assumes the ordering really is blocked by study - confirm by eyeballing
whether `.grm.id` runs in contiguous ID ranges. And this measures the *standardised* GRM, so a
positive near-pair shift is frequency misspecification, not pedigree relatedness: these
individuals already passed `--grm-cutoff 0.025` on the common pruned GRM (see 0.2), and that
guarantee is scoped to that SNP set only - it does not constrain an estimate computed from a
different MAF bin. If you have a study/array label keyed by IID, swapping it in for the index
proxy (set `study` from the label instead of from `id_index`) makes this exact.

Removing the HLA should barely move these numbers: 105,612 of ~12.4 M variants (3.4),
concentrated in one high-LD region. The informative comparison is nohla against the full run's
`greml_ldms/grm/no_related/offdiag_near_far_by_bin.csv` - a near/far shift materially smaller
in nohla would mean the HLA was contributing to the rare-bin inflation.

```R
# # singularity exec iibdgc_postprocess_10_singularity.sif

MEM=4000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# set to "greml_ldms" for the full run, "greml_ldms_nohla" for the no-HLA run
VARIANT_DIR <- "greml_ldms"

set.seed(1)
K <- 2000          # pairs sampled per class per bin
NEAR_MAX <- 200    # |j - c| <= this counts as "near" (same block/cohort proxy)
FAR_MIN  <- 5000   # |j - c| >= this counts as "far"

prefix_of <- function(group, maf) paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/",VARIANT_DIR,"/grm/no_related/allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9.score_snp_group",group,"_maf",maf)

summary_row <- function(v) {
    c(mean = mean(v), sd = sd(v),
      q01 = unname(quantile(v, 0.01)), q99 = unname(quantile(v, 0.99)),
      frac_gt_0.025 = mean(v > 0.025))
}

out <- NULL

for (maf in 1:4) {

    for (group in 1:4) {

        prefix <- prefix_of(group, maf)
        n <- as.integer(system(paste0("wc -l < ", prefix, ".grm.id"), intern = TRUE))

        BinFile <- file(paste0(prefix, ".grm.bin"), "rb")

        # entry (j,c) for c < j lives at float offset j(j-1)/2 + (c-1).
        # keep the arithmetic in doubles: the offset in BYTES exceeds 2^31 for large j.
        read_pair <- function(j, c) {
            seek(BinFile, (j * (j - 1) / 2 + (c - 1)) * 4)
            readBin(BinFile, what = numeric(), n = 1, size = 4)
        }

        # near pairs: j random, c a short distance below it
        jn <- sample((NEAR_MAX + 2):n, K, replace = TRUE)
        cn <- jn - sample(1:NEAR_MAX, K, replace = TRUE)
        near <- mapply(read_pair, jn, cn)

        # far pairs: j random in the upper part of the matrix, c far below it
        jf <- sample((FAR_MIN + 2):n, K, replace = TRUE)
        cf <- mapply(function(j) sample(1:(j - FAR_MIN), 1), jf)
        far <- mapply(read_pair, jf, cf)

        close(BinFile)

        out <- rbind(out,
            data.frame(group = group, maf = maf, class = "near", t(summary_row(near))),
            data.frame(group = group, maf = maf, class = "far",  t(summary_row(far))))

        print(paste("group", group, "maf", maf,
                    "near_mean", signif(mean(near), 3),
                    "far_mean",  signif(mean(far), 3),
                    "shift",     signif(mean(near) - mean(far), 3)))
    }

}

print(out, digits = 3)

# the headline number - does the near/far gap shrink as MAF rises?
print(aggregate(mean ~ maf + class, data = out, FUN = mean))

write.csv(out, paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/",VARIANT_DIR,"/grm/no_related/offdiag_near_far_by_bin.csv"), row.names = FALSE)

# Reading it (the branches this was written to distinguish):
# - near-far shift large in maf1/maf2 and ~0 in maf4  -> cohort structure drives the rare-bin
#   inflation. Expect the rare-MAF variance components to absorb it, so treat h2 attributed to
#   maf1/maf2 with caution.
# - near-far shift ~0 everywhere                      -> not cohort structure; look instead at
#   imputation quality per LD group (group 1 diagonals ran low, ~0.96 vs ~1.03 for group 3).
#
# ANSWER, on the completed full run: NEITHER branch as written. There IS a near-pair shift, it
# is positive in all 16 bins, and it does NOT scale with MAF - so cohort structure is real but
# is not what inflates the rare bins.
#
# near/far mean by maf (the aggregate() call above):
#   maf      far        near      shift
#    1   -2.90e-05   1.286e-03   1.32e-03
#    2   -2.43e-05   1.242e-03   1.27e-03
#    3    2.05e-04   1.033e-03   8.3e-04
#    4    1.88e-04   1.804e-03   1.62e-03
# Far pairs sit at ~0 everywhere, as step 0.2's pruning requires. Near pairs sit ~+0.001 to
# +0.002 ABOVE them in every MAF bin, and the gap is LARGEST in maf4, not maf1. Flat in MAF,
# so it cannot be the rare-MAF standardisation amplification described in 3.4 - that would
# have to fall away as MAF rises.
#
# per-bin shift (near_mean - far_mean):
#             maf1       maf2       maf3       maf4
#   group 1  4.78e-04   7.06e-04   1.43e-03   2.60e-03
#   group 2  7.22e-04   7.96e-04   9.52e-04   1.99e-03
#   group 3  1.86e-03   1.76e-03   7.41e-04   1.06e-03
#   group 4  2.21e-03   1.80e-03   1.93e-04   8.10e-04
# Do NOT read the apparent cross-over (shift rising with LD group in maf1/maf2, falling in
# maf3/maf4) as real. These are means of K=2000 draws, so the standard error of each shift is
# sqrt(sd_near^2 + sd_far^2)/sqrt(2000) from the sd columns above. That makes the shift
# significant in 13 of 16 bins (g1/maf3 ~14 sigma, g2/maf4 ~13 sigma, g1/maf1 ~9 sigma), but
# NOT significant in exactly the three noisiest bins - group 4 maf1 (~1.4 sigma), maf2
# (~1.0 sigma) and maf3 (~0.3 sigma). The defensible statement is "a small positive near-pair
# shift is present nearly everywhere and is flat in MAF", nothing finer.
#
# What DOES track the rare bins is the spread, not the mean, and it is the same for near and
# far pairs: in maf1 the near sd runs 0.0018 (group 1, 2.03 M SNPs) to 0.0616 (group 4,
# 84 k SNPs), a 35x range within one MAF bin, while the far sd tracks it almost exactly
# (0.0015 to 0.0389; in group 4 maf2 the far sd 0.0578 actually EXCEEDS the near sd 0.0536).
# The q01/q99 columns add that the rare high-LD bins are strongly right-skewed - group 4 maf1
# near spans q01 -0.023 to q99 +0.232 - and that skew is just as present in far pairs (q01
# -0.023, q99 +0.208). A dispersion-and-skew effect that hits far pairs as hard as near pairs
# is not cohort membership; it is what sharing a rare allele does to a 2p(1-p)-standardised
# GRM entry. So 3.4's mechanism stands, but it is NOT mediated by cohort.
#
# Consequence for step 5: the maf1/maf2 variance components still deserve caution, because
# their GRM entries are noisy and skewed - but for that reason, not because of cohort
# confounding.
#
# WHAT THE NOHLA RUN ADDS. Compare its numbers against the full-run baseline above:
# - shift materially smaller than the baseline -> part of the near-pair structure was coming
#   from the HLA region. Given the HLA is 105,612 of ~12.4 M variants (3.4), expect it NOT to
#   move: a large drop would be the surprise worth chasing.
# - shift still flat in MAF -> confirms the full-run finding on an independent SNP set.
# - a gap that now shrinks with rising MAF -> would mean the HLA was the reason the full run's
#   gap looked MAF-independent. Nothing predicts this, so check the paths first.
#
# CORRECTION to the third branch this script originally listed:
# - "frac_gt_0.025 well above 0 for FAR pairs -> contradicts step 0.2's pruning and the keep
#   list needs revisiting" is WRONG as a rule, and the data show why. Far pairs exceed 0.025
#   at 10.9% in group 4 maf3, 9.6% in group 4 maf2 and 8.9% in group 3 maf2. That is not
#   residual relatedness: those bins have sd ~0.02-0.06 and q01 ~-0.037, i.e. they throw
#   negative excursions of the same magnitude just as often, and a truly related pair cannot
#   be at -0.037. The threshold is ~1 sd out in a dispersed, roughly centred distribution, so
#   frac_gt_0.025 is measuring the spread, not relatedness. Only judge it against the matching
#   q01/sd - a high frac_gt_0.025 WITHOUT a comparable negative tail would be the warning
#   sign. Nothing here contradicts 0.2's pruning: every far_mean is within 5.5e-4 of zero.

```

### 3.6 Pool the 16 GRMs down to 8 (2 LD groups x 4 MAF bins)

**Why this step exists.** The 16-GRM (4 LD x 4 MAF) model does not fit these data. UC died with
"the information matrix is not invertible" at iteration 23, and the IBD and CD logs show the
same pathology short of crashing. Three independent diagnostics agree on the cause:

- **3.4** - group4/maf1 and group4/maf2 are among the thinnest bins (84,205 and 74,463 SNPs in
  the full run; 81,706 and 70,695 in nohla). Thinness alone is NOT the criterion, though:
  group1/maf4 is comparably thin (72,924 / 70,762) and its component stayed healthy at
  V ~ 0.012. What kills a bin is being thin *and* high-LD - which is precisely why the LD
  dimension is the one to pool.
- **3.5** - those same bins have by far the most dispersed off-diagonals (near sd 0.0616 and
  0.0536, against 0.0018 in group1/maf1), the strongest right skew, and the only
  non-significant near/far shifts.
- **REML** - their variance components (G13, G14 in `multi_GRMs.txt` order) go negative on
  iteration 1 and never recover, and the EM-REML priors come back within 0.01403-0.01473 of
  each other, i.e. essentially Vp/17 each. EM-REML could barely tell the 16 GRMs apart.

High-LD rare variants, too few of them, GRM entries too noisy to support a variance component.
`--reml-no-constrain` then lets those components wander negative and drag the information
matrix toward singular.

Dropping the HLA does not change any of this - it removes 105,612 of ~12.4 M variants (3.4)
and the thin bins stay thin - so the same pooling is applied to both variants, which also
keeps them directly comparable.

**Why collapse LD rather than MAF.** MAF stratification is the core of what GREML-LDMS
corrects for, so that dimension is kept at four levels and the LD quartiles are pooled
pairwise (1+2, 3+4). It also gives better-populated cells.

Pooled SNP counts - FULL (minimum cell 207,388 against 72,924 before pooling):

|          | maf1      | maf2    | maf3      | maf4      |
|----------|-----------|---------|-----------|-----------|
| LD 1+2   | 2,691,145 | 896,918 | 1,322,027 | 1,105,489 |
| LD 3+4   | 246,585   | 207,388 | 1,118,938 | 4,790,805 |

Pooled SNP counts - NOHLA (minimum cell 202,058 against 70,695; sums to 12,273,683 as it must):

|          | maf1      | maf2    | maf3      | maf4      |
|----------|-----------|---------|-----------|-----------|
| LD 1+2   | 2,675,616 | 892,164 | 1,310,406 | 1,085,459 |
| LD 3+4   | 239,753   | 202,058 | 1,110,520 | 4,757,707 |

The alternative, 4 LD x 2 MAF, was rejected: minimum cell 158,668 *and* it sacrifices MAF
resolution. Either way this is 9 variance components instead of 17, so a 9x9 information
matrix. Group 4's dead rare bins get absorbed into group 3's, which were themselves the next
weakest (162,380 and 132,925 SNPs, V ~ 0.005-0.006) - and 3.7 shows that absorption is the
weak point of this scheme, since group3/maf1 was already dispersed.

**Why not rebuild the bins from scratch instead.** Tempting, because the cells are badly
unbalanced, but it does not address the failure. Note first that the LD dimension is *already*
balanced by construction - the quartiles hold 2,863,743 / 3,151,836 / 3,176,247 / 3,187,469
SNPs (full) or 2,838,529 / 3,125,116 / 3,149,614 / 3,160,424 (nohla), an 11% spread. It is the
MAF margins that are skewed (2,937,730 / 1,104,306 / 2,440,965 / 5,896,294 in the full run, a
5.3x range). But the thin *corners* come from the joint distribution, not the margins: group 1
is 71% maf1 and group 4 is 81% maf4, because r^2 between two variants is bounded above by their
MAF ratio, so a MAF-0.001 SNP cannot have high r^2 with MAF-0.05 neighbours and therefore
cannot score a high LD score. The rare + high-LD cell is intrinsically thin - no choice of
fixed MAF thresholds populates it, because those SNPs do not exist.

Exact balance is achievable by stratifying MAF on *within-LD-group* quantiles (16 cells of
~773,700 full / ~767,100 nohla), but then group 1's "maf1" and group 4's "maf1" cover different
MAF ranges, so the components stop being comparable across LD groups and no longer mean "rare"
in the Yang 2015 / Evans 2018 sense. Total SNP-h2 stays valid - any partition of the SNPs gives
an unbiased total - so this is only acceptable if the total is the headline and per-bin
attribution is not.

Either way it leaves 17 components and the collinearity that actually killed the fit (EM-REML
priors at Vp/17 +/- 5%), and the rare cells stay rare, so the 2p(1-p) amplification persists.
Cost is the full 880-element array again, since MAF bounds are applied at GRM-build time via
`--maf/--max-maf` and pooling can only take unions of existing cells, never split them.
If a rebuild does happen, the right target is NOT a balanced 4x4 but **2 LD groups x 4
within-group MAF quartiles = 8 cells of ~1,547,400 SNPs** (~1,534,200 for nohla) - balanced,
9 components, and 440 array elements instead of 880. Building the 2 LD groups directly that way
is equivalent to the pooling below for step 5's purposes; step 6's collation script reads
`multi_GRMs.txt` and so handles either the `ldpool*` or the `group1..2` naming.

**Keep `--reml-no-constrain`.** Constraining would simply pin G13/G14 at zero - it fits, but it
discards those SNPs and biases their neighbours. Pooling makes them estimable instead, and
leaving the constraint off preserves a negative component as a diagnostic signal.

No gcta needed: a GRM is a SNP-count-weighted mean of per-SNP outer products, so for disjoint
SNP sets `A_pooled = (N1*A1 + N2*A2)/(N1+N2)`, which is exact rather than approximate. Before
relying on scalar weights, check that `.grm.N.bin` is constant: it is a full lower triangle of
PER-PAIR SNP counts, not one number (3.4 only reads its first value). With hard-called imputed
data there should be no missingness, but sample a few offsets; if it does vary, weight
elementwise - still exact, just double the I/O. See the header of
`greml_ldms_pool_grm_bins.R` for the derivation and the layout traps.

Memory: expect little change from 16 -> 8 GRMs. The peak is dominated by the n x n V and P
matrices (~20 GB each at n=50,024, several copies), not the GRMs; 16 -> 8 saves maybe 40-80 GB.
The win is conditioning, not footprint.

```bash

grm16=${greml}/grm/no_related
grm8=${greml}/grm/no_related_8bin

## a NEW directory on purpose - multi_GRMs.txt and greml_ldms_concat_grm_parts.sh both key off
## the score_snp_group${group}_maf${maf} base name, so pooled output written next to the 16
## would clobber them.
mkdir -p ${grm8}

## ldpool1 = LD groups 1+2, ldpool2 = LD groups 3+4. Pooling is within a MAF bin, so the MAF
## stratification is untouched. 8 jobs, each streaming 2 x 12.5 GB in and 12.5 GB out.
MEM=6000
for maf_bin in {1..4}
    do
        bsub -J"greml_pool" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
        -o ${log}/greml_ldms_eur_pool1_maf${maf_bin}_step3.6${sfx}_stdout \
        -e ${log}/greml_ldms_eur_pool1_maf${maf_bin}_step3.6${sfx}_stderr \
        "Rscript ~/git/IIBDGC_GWAS/scripts/other/greml_ldms_pool_grm_bins.R \
        ${grm16}/${base}.score_snp_group1_maf${maf_bin} \
        ${grm16}/${base}.score_snp_group2_maf${maf_bin} \
        ${grm8}/${base}.score_snp_ldpool1_maf${maf_bin}"

        bsub -J"greml_pool" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
        -o ${log}/greml_ldms_eur_pool2_maf${maf_bin}_step3.6${sfx}_stdout \
        -e ${log}/greml_ldms_eur_pool2_maf${maf_bin}_step3.6${sfx}_stderr \
        "Rscript ~/git/IIBDGC_GWAS/scripts/other/greml_ldms_pool_grm_bins.R \
        ${grm16}/${base}.score_snp_group3_maf${maf_bin} \
        ${grm16}/${base}.score_snp_group4_maf${maf_bin} \
        ${grm8}/${base}.score_snp_ldpool2_maf${maf_bin}"
    done

## the helper stops on a size mismatch, a truncated stream or mismatched .grm.id - check all 8:
grep -h "OK\|FATAL" ${log}/greml_ldms_eur_pool*_step3.6${sfx}_std*

ls -la ${grm8}/*.grm.bin | wc -l   # expect 8

## Verify all 8 with 3.7 BEFORE putting them in step 5.

```

### 3.7 Verify the pooled GRMs

Same idea as 3.4, plus the one check specific to pooling: the pooled SNP count must be
*exactly* N1 + N2. That equality is a hard test rather than an approximate one, because
`.grm.N.bin` is float32 and float32 represents integers exactly below 2^24 = 16,777,216 -
every bin here is well under that.

The SNP counts are read back from the two source GRMs rather than typed in, so this catches a
bad merge even if the tables in 3.6 were transcribed wrong; `matches_3.6_table` separately
confirms the tables themselves.

```R
# # singularity exec iibdgc_postprocess_10_singularity.sif

MEM=4000
bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group R

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# set to "greml_ldms" for the full run, "greml_ldms_nohla" for the no-HLA run
VARIANT_DIR <- "greml_ldms"

grm16 <- paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/",VARIANT_DIR,"/grm/no_related/")
grm8  <- paste0(path_gwas,"post_imputation/2022/analysis/metaanalysis/greml/",VARIANT_DIR,"/grm/no_related_8bin/")
base  <- "allarrays_allchr_union_variants_cd_uc_ibd_eur_tier_2_metaanalysis_rate_0.5_info_0.9"

# which source LD groups went into each pool (see 3.6): ldpool1 = 1+2, ldpool2 = 3+4
src <- list("1" = c(1, 2), "2" = c(3, 4))

# expected pooled counts from the 3.6 tables, as a transcription check
expected_full <- matrix(c(2691145, 896918, 1322027, 1105489,
                           246585, 207388, 1118938, 4790805),
                        nrow = 2, byrow = TRUE,
                        dimnames = list(c("ldpool1","ldpool2"), paste0("maf", 1:4)))

expected_nohla <- matrix(c(2675616, 892164, 1310406, 1085459,
                            239753, 202058, 1110520, 4757707),
                         nrow = 2, byrow = TRUE,
                         dimnames = list(c("ldpool1","ldpool2"), paste0("maf", 1:4)))

expected <- if (VARIANT_DIR == "greml_ldms") expected_full else expected_nohla

# first value of .grm.N.bin - float32, NOT int32 (as int it reads back as nonsense)
first_n <- function(prefix) {
    f <- file(paste0(prefix, ".grm.N.bin"), "rb")
    on.exit(close(f))
    readBin(f, what = numeric(), n = 1, size = 4)
}

for (pool in 1:2) {

    for (maf in 1:4) {

        prefix <- paste0(grm8, base, ".score_snp_ldpool", pool, "_maf", maf)

        n <- as.integer(system(paste0("wc -l < ", prefix, ".grm.id"), intern = TRUE))

        # --- 1. ordering: diagonal vs off-diagonal, identical logic to 3.4 ---
        #     offsets as doubles: j*(j+1)/2*4 overflows 32-bit ints for large j
        BinFile <- file(paste0(prefix, ".grm.bin"), "rb")
        js <- unique(pmin(c(2, 500, 1000, 1437, 1438, 1500, 3000, 20000, 50000, n), n))

        read_at <- function(offset_in_floats) {
            seek(BinFile, offset_in_floats * 4)
            readBin(BinFile, what = numeric(), n = 1, size = 4)
        }

        diags   <- sapply(js, function(j) read_at(j * (j + 1) / 2 - 1))  # (j,j)
        offdiag <- sapply(js, function(j) read_at(j * (j - 1) / 2))      # (j,1)
        close(BinFile)

        # test the SEPARATION of the two sets, not their spread (see the notes in 3.4)
        order_ok <- mean(diags) > 0.8 && mean(diags) < 1.2 && abs(mean(offdiag)) < 0.05

        # --- 2. pooled SNP count must be exactly the sum of the two sources ---
        got  <- first_n(prefix)
        srcn <- sapply(src[[as.character(pool)]],
                       function(g) first_n(paste0(grm16, base, ".score_snp_group", g, "_maf", maf)))
        nsnp_ok <- isTRUE(got == sum(srcn))
        tab_ok  <- isTRUE(got == expected[pool, maf])

        print(paste0("ldpool", pool, " maf", maf,
                     " | n ", n,
                     " | nsnp ", format(got, scientific = FALSE),
                     " = ", paste(format(srcn, scientific = FALSE), collapse = " + "),
                     " | nsnp_ok ", nsnp_ok,
                     " | matches_3.6_table ", tab_ok,
                     " | order_ok ", order_ok,
                     " | mean_diag ", round(mean(diags), 4),
                     " | mean_offdiag ", round(mean(offdiag), 5),
                     " | diag_range ", paste(round(range(diags), 3), collapse = " to ")))
    }
}

# expect, in all 8:
#   n                 = 79059
#   nsnp_ok           = TRUE
#   matches_3.6_table = TRUE
#   order_ok          = TRUE, mean_diag ~1, mean_offdiag ~0
#   and the 8 bins summing to the same total as the 16 in 3.4 (12,379,295 full /
#   12,273,683 nohla)
# A pooled nsnp that is not exactly N1 + N2 means the per-pair weighting or the chunked
# streaming in greml_ldms_pool_grm_bins.R is wrong - do NOT proceed to step 5.
#
# VERIFIED on both completed poolings - all 8 merges are arithmetically sound in each:
#   n = 79059, nsnp_ok TRUE, matches_3.6_table TRUE, order_ok TRUE in all 8
#                    full                     nohla
#   mean_diag      0.9578 .. 1.1033         0.9578 .. 1.0451
#   mean_offdiag  -0.00079 .. +0.00862     -0.00017 .. +0.01348
#
# Sorted by diagonal spread, which is the result that matters:
#                   FULL                              NOHLA
#   bin            SNPs       diag_range   width  |  SNPs       diag_range   width
#   ldpool2_maf4  4,790,805  0.982-1.025   0.043  |  4,757,707  0.983-1.025   0.042
#   ldpool1_maf4  1,105,489  0.933-1.046   0.113  |  1,085,459  0.933-1.045   0.112
#   ldpool2_maf3  1,118,938  0.935-1.126   0.191  |  1,110,520  0.931-1.114   0.183
#   ldpool1_maf3  1,322,027  0.849-1.101   0.252  |  1,310,406  0.849-1.100   0.251
#   ldpool1_maf2    896,918  0.853-1.143   0.290  |    892,164  0.849-1.145   0.296
#   ldpool1_maf1  2,691,145  0.819-1.291   0.472  |  2,675,616  0.821-1.285   0.464
#   ldpool2_maf2    207,388  0.723-1.558   0.835  |    202,058  0.735-1.509   0.774  <- borderline
#   ldpool2_maf1    246,585  0.323-2.510   2.187  |    239,753  0.332-2.381   2.049  <- STILL BAD
#
# CORRECTED PASS/FAIL. An earlier draft of this comment said "if ldpool2_maf1 still swings
# ~0.01 to ~2.8, pooling has not bought enough". That line was too lenient: it anchored on the
# worst SOURCE bin instead of on what a healthy POOLED bin looks like. 0.323-2.510 clears that
# threshold while still being plainly broken - it is 2.6x the width of the next worst bin and
# ~18x the median. Judge each pooled bin against the other seven, not against 3.4.
# Verdict: 6 clean, 1 borderline, 1 still bad - and the two variants are essentially identical,
# every bin within ~3% on both SNP count and width.
#
# WHY ldpool2_maf1 DID NOT TIGHTEN. 3.6 pinned the problem on group 4 (highest LD) rare bins,
# which was incomplete. group3_maf1 contributes 162,380 of this bin's 246,585 SNPs (66%; nohla
# 158,047 of 239,753, the same 66%), and it was ALREADY as dispersed as group4_maf1 - in the
# nohla run, where 3.4 recorded per-row detail, group3_maf1 spanned 0.359-2.560 against
# group4_maf1's 0.012-2.815. So pooling merged two compromised bins rather than diluting one.
# Tripling the SNP count should give ~1.7x tightening if this were sampling noise; it gave
# ~1.3-1.4x (2.803 -> 2.049 in nohla), because the dominant input was itself dispersed - the
# pooled width barely improves on group3_maf1's own 2.201. That is consistent with 3.5: this is
# 2p(1-p) amplification at MAF 0.001-0.005, and it does not average away when every SNP in the
# bin sits in the same amplified regime.
#
# Do NOT read the full / nohla difference in this bin as an HLA effect. mean_diag is 1.1033
# with the HLA against 1.0451 without, but with ~10 sampled diagonals at this spread the
# standard error on that mean is ~0.19 - the 0.058 gap is well inside noise. Use 3.5 with a
# real ancestry/study label to settle that question, not this.
#
# NEXT STEPS, in order:
#  1. Run the 8-bin fit anyway. A noisy GRM gives a poorly-determined component with a wide
#     SE, which is NOT the same failure as a singular information matrix - and that singularity
#     came from 17 near-collinear components, now 9. One bad bin in nine may fit.
#     DONE on the full run, and it behaved as hoped: at iteration 1 ldpool2_maf1 and
#     ldpool2_maf2 are the two smallest components (0.00714, 0.00920) but both POSITIVE, where
#     the 16-GRM run had two components negative from iteration 1 onward. See the result block
#     at the end of step 5. Expect the same for nohla - its bins are within 3% of the full ones
#     in both size and dispersion.
#     NB the EM-REML priors are NOT a usable signal for this - see the correction there.
#  2. If logL oscillates, go to 4 bins (MAF only). Free - another pooling pass - and
#     structurally safe, because each bin then becomes dominated by its well-behaved low-LD
#     component. The four bins would be 2,937,730 / 1,104,306 / 2,440,965 / 5,896,294 (full) or
#     2,915,369 / 1,094,222 / 2,420,926 / 5,843,166 (nohla, summing to 12,273,683); maf1 is
#     69% group1_maf1, which spans only 0.797-1.216.
#  3. Do NOT expect a from-scratch rebuild to rescue a 16-bin design - see the note in 3.6.

```

## Step 4: Create pheno and covariate files

**SHARED - run ONCE, and do not re-run for the other variant or for a new bin scheme.** These
files live in `greml_ldms/phenotype_files/` (`${pheno_dir}`) deliberately, NOT in a per-variant
directory: the phenotypes and the covariates are meant to be identical across runs so the
with-HLA and no-HLA h2 estimates stay comparable. Step 5 points `--pheno` and `--qcovar`
straight at them for both variants, and there is deliberately no
`greml_ldms_nohla/phenotype_files/` copy - regenerating in place would silently change the
inputs of every run already done.

`create_pheno_cov_files_for_greml.R` writes THREE files per phenotype, and step 5 uses a
different subset of them depending on `COVSET`:

| file | contents | used by |
|------|----------|---------|
| `${ph}.phen`   | pheno, 0/1, `-9` for the other disease's cases | both covsets |
| `${ph}.qcovar` | 10 within-Europe PCs (`--qcovar`)              | both covsets |
| `${ph}.covar`  | sex (M/F) and array (`--covar`)                | `pcs_sex_array` only |

So `COVSET=pcs` gives the "11 fixed effect(s)" the existing gcta logs report (intercept + 10
PCs), and `COVSET=pcs_sex_array` should report 19 for cd and 20 for uc/ibd - intercept + 10 PCs
+ 1 sex df + (n_arrays - 1) array df, where cd has 8 arrays and uc/ibd have 9
(humanomniexpress is dropped for cd in the helper script). **Check that number in the log**: it
is the cheapest confirmation that `--covar` was actually read rather than silently ignored.

NB the PCs are estimated on the EUR subset and NOT informed by 1000GP, so PC1 captures
Ashkenazi ancestry - see the comment in the helper script. That is deliberate and applies to
both covsets.

Both covsets consume these same three files - nothing here is covset-specific, so step 4 runs
once in total, not once per covset.

They are also independent of the GRM binning: pooling preserves `.grm.id` exactly (3.6), so the
16-bin and 8-bin rounds consume them unchanged, and gcta re-derives the phen/qcovar/GRM
intersection itself at runtime.

Re-run only if the keep set, the covariate specification or the phenotype definitions change.

NB UC's n of 50,024 (against 79,059 in the GRMs) comes from CD cases being set missing here,
not from anything in the GRMs. That is the n the step 5 memory calibration is based on.

```bash

MEM=1000
for ph in ${pheno[@]}
    do
        bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
            -o ${log}/greml_pheno_${ph}_stdout \
            -e ${log}/greml_pheno_${ph}_stderr \
            "Rscript ~/git/IIBDGC_GWAS/scripts/other/create_pheno_cov_files_for_greml.R ${ph}"
done

ls -la ${pheno_dir}/

```

## Step 5: Run greml

### 5.1 create the multi_GRMs.txt file

```bash

## 8 GRMs (2 pooled LD groups x 4 MAF bins) from step 3.6 -> 9 variance components.
## The 16-GRM version is kept below as the record; it does not fit (see the diagnosis in 3.6),
## so multi_GRMs.txt now points at the 8-bin directory.
## Order is POOL-MAJOR, which is what fixes G1..G8:
##   G1 ldpool1_maf1  G2 ldpool1_maf2  G3 ldpool1_maf3  G4 ldpool1_maf4
##   G5 ldpool2_maf1  G6 ldpool2_maf2  G7 ldpool2_maf3  G8 ldpool2_maf4
## G5/G6 are the two bins 3.7 flagged as bad and borderline. Step 6's collation script reads
## this file rather than assuming the order, so do not hand-edit it.

rm -f ${greml}/grm/no_related_8bin/multi_GRMs.txt
for pool in {1..2}
	do
        for maf_bin in {1..4}
            do 
                echo ${greml}/grm/no_related_8bin/${base}.score_snp_ldpool${pool}_maf${maf_bin} >> ${greml}/grm/no_related_8bin/multi_GRMs.txt
        done
    done

wc -l ${greml}/grm/no_related_8bin/multi_GRMs.txt
# 8

## SUPERSEDED - the 16-GRM (4 LD x 4 MAF) list. Component order here is group-major, which is
## how G13 = group4_maf1 and G14 = group4_maf2 were identified as the dead components.
# rm -f ${greml}/grm/no_related/multi_GRMs.txt
# for group in {1..4}
# 	do
#         for maf_bin in {1..4}
#             do 
#                 echo ${greml}/grm/no_related/${base}.score_snp_group${group}_maf${maf_bin} >> ${greml}/grm/no_related/multi_GRMs.txt
#         done
#     done
    

```

### 5.2 submit the REML fits

```bash

## ---------------------------------------------------------------------------------------
## MEMORY: all three phenotypes, both variants, sized from uc's MEASURED 8-bin peak.
## ---------------------------------------------------------------------------------------
## gcta REML holds the GRMs plus a handful of n x n working matrices, so
##     peak ~ (num_grm + 5) * n^2 * 8 bytes
## Peak depends on n and the NUMBER of GRMs only - NOT on how many SNPs went into them. So the
## nohla and full runs need IDENTICAL MEM (same keep set, same phenotype files, same n, and
## dropping 105,612 variants changes no GRM dimension), which is why the one measurement below
## sizes all six jobs. The 1,500,000 requested for cd/uc in the first round was
## over-provisioned ~2x.
##
## MEASURED: the full-model uc 8-bin run reported MAX MEM 224 Gbytes = ~229,400 MB (LSF Gbyte
## = 1024 MB) at n = 50,024, against the model's 260,000 MB prediction - so k=5 was ~13%
## conservative. It had been submitted at 400,000 as a deliberately padded probe, i.e. 56%
## efficiency; that job was killed and resubmitted at the calibrated size below.
##
## With num_grm identical across phenotypes the peak scales as exactly n^2, so one measurement
## sizes all three. NB scaling from uc's MEASURED peak is more reliable than the absolute
## (num_grm+5)*n^2*8 model: in a ratio the constant k cancels, so the 13% error above does not
## propagate. Only the n^2 ratio matters, and that is exact when memory is dominated by n x n
## objects. Any n-independent overhead makes the ratio slightly over-predict for larger n,
## which errs safe.
##
## Taking UC_PEAK = 230,000 MB, and dividing by a target efficiency to leave headroom:
##             n    n^2 factor      peak        divisor   request    over peak
##     uc   50,024     1.000    ~230,000 MB      0.88      261,363     +14%
##     cd   56,260     1.265    ~291,000 MB      0.84      346,369     +19%
##     ibd  79,059     2.497    ~574,000 MB      0.84      683,702     +19%
##
## uc gets a tighter divisor than the other two because its peak is measured rather than
## predicted, but 0.88 not 0.92 - the extra buffer covers the possibility of RSS creeping
## across iterations, which the one-iteration measurement cannot rule out. See the reasoning
## at the case statement below. cd and ibd keep 0.84 until they report their own MAX MEM.
## Absolute slack: uc ~31 GB, cd ~54 GB, ibd ~107 GB.
##
## Note cd and uc are separated now: at 16 GRMs they shared one 750,000 request, but n differs
## enough (56,260 vs 50,024, so 27% in n^2) to be worth splitting.
##
## COVSET does not change MEM either. Adding --covar takes the fixed-effect design matrix X
## from n x 11 to n x 20, i.e. ~8 MB more at n = 50,024 against a ~230 GB peak dominated by
## the n x n V and P matrices. Same request for all four (VARIANT, COVSET) combinations.
##
## Re-derive from UC_PEAK rather than editing the numbers by hand if the measurement is ever
## refined. Only ibd should still need hugemem at these sizes; cd and uc may now fit a smaller
## queue, which will also cut the wait.
##
## SUPERSEDED benchmarks, from single-chromosome single-group partial GRMs (pre --mbfile) -
## do NOT size anything from these:
##   MEM=250000  n 8  chr1 only          CPU PEAK EFFICIENCY 27.58%   12 min
##   MEM=500000  n 4  chr3, group 2
##   MEM=900000  n 4  chr5, group 2      CPU PEAK EFFICIENCY 39.29%

## measured MAX MEM of the uc 8-bin run, in MB - everything else is derived from it

echo "VARIANT=${VARIANT}  greml=${greml}  sfx='${sfx}'  CHRS=$(echo ${CHRS} | tr '\n' ' ')"
echo "COVSET=${COVSET}  cov_tag='${cov_tag}'  cov_log='${cov_log}'"

UC_PEAK=230000

pheno=(uc cd ibd)
ppreval=(0.004 0.003 0.007)

for i in ${!pheno[@]}
    do

        ph=${pheno[${i}]}
        prev=${ppreval[${i}]}

        ## Scale by n^2 off uc, then divide by a target efficiency to leave headroom, because
        ## -M is the KILL LIMIT, not a reservation.
        ##
        ## uc uses 0.88, cd and ibd use 0.84, and the difference is deliberate: uc's peak is
        ## MEASURED (on the full run - same 8 GRMs, same n, same threads, same binary, and
        ## memory is invariant to SNP count so it transfers to nohla), whereas cd and ibd are
        ## predictions from a single measurement and deserve the wider margin. Move a phenotype
        ## to 0.88 once it has reported its own MAX MEM.
        ##
        ## Do NOT tighten uc much further. Three reasons it still needs ~14% over a measured
        ## peak:
        ##  - LSF samples memory periodically (PIM, every 15-60 s) rather than tracking it
        ##    continuously, so a short transient peak between samples is missed outright, and
        ##    the reported figure is rounded to whole Gbytes.
        ##  - The 224 Gbytes was read at ~iteration 1. Structurally the requirement IS flat
        ##    across iterations - every AI-REML iteration builds the same V, its Cholesky
        ##    inverse, the projection P and one PAi at a time, and the post-convergence work
        ##    (inverting the 9x9 AI matrix for SEs, the liability transform, writing the .hsq)
        ##    is negligible. But that is an argument from the algorithm, not a measurement.
        ##  - The real risk is the allocator, not the algorithm: repeatedly allocating and
        ##    freeing ~20 GB matrices across 16 threads fragments the heap, and glibc's
        ##    per-thread arenas often do not return freed pages, so RSS can creep upward even
        ##    with flat logical demand.
        ##
        ## Reassurance, and the reason 0.88 is enough rather than 0.84: the 16-GRM runs went 12
        ## iterations (cd) and 23 (uc) at ~84% efficiency and were NOT OOM-killed - uc died of a
        ## singular information matrix instead. If RSS crept materially across iterations those
        ## jobs would have hit their limit before the numerical failure. That is real
        ## multi-iteration evidence at a comparable margin.
        ##
        ## Still worth checking MAX MEM again around iteration 10 and 25, not just at startup.
        ## If it is flat at ~224 Gbytes by iteration 10, creep is not happening.
        ## The asymmetry favours slack - an OOM kill at iteration 25 costs those hours of a
        ## 250 GB x 16-core reservation plus the resubmit, over-requesting costs queue priority.
        ##
        ## UNITS TRAP: -M is in MB and LSF reports MAX MEM in Gbytes. 224 Gbytes = 224*1024 =
        ## 229,376 MB, which is why UC_PEAK is 230,000 and NOT 224,000. Requesting 224,000
        ## would be 218.75 GB, below the measured peak, and killed almost immediately.
        ##
        ## The *) guard matters: MEM is not reset between iterations, so without it a typo or a
        ## newly added phenotype would silently inherit the previous loop's value - e.g. a
        ## mistyped "ucc" would submit at ibd's limit, and a smaller new phenotype could get a
        ## limit far too low and be OOM-killed hours in. Add an n^2 factor, do not guess.
        case ${ph} in
        "uc")  MEM=$(awk -v p=$UC_PEAK 'BEGIN{printf "%d", p*1.000/0.88}') ;;   # measured
        "cd")  MEM=$(awk -v p=$UC_PEAK 'BEGIN{printf "%d", p*1.265/0.84}') ;;   # extrapolated
        "ibd") MEM=$(awk -v p=$UC_PEAK 'BEGIN{printf "%d", p*2.497/0.84}') ;;   # extrapolated
        *)     echo "no MEM rule for ${ph} - aborting" >&2; exit 1 ;;
        esac

        ## COVSET switch. --qcovar (10 PCs) is in both sets; only --covar (sex, array) is
        ## added by pcs_sex_array. Built inside the loop because it needs ${ph}.
        case ${COVSET} in
        "pcs")           covar_flag="" ;;
        "pcs_sex_array") covar_flag="--covar ${pheno_dir}/${ph}.covar" ;;
        *)               echo "no COVSET rule for ${COVSET} - aborting" >&2; exit 1 ;;
        esac

        echo ${ph} ${prev} ${MEM} ${COVSET}

        ## NB --pheno/--qcovar/--covar are all ${pheno_dir}, i.e. greml_ldms/phenotype_files/,
        ## for BOTH variants. Only --mgrm, --out and the log names are variant-specific, and
        ## only --covar, --out and the log names are covset-specific.
        bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 16 -q hugemem \
        -o ${log}/greml_no_related_pheno_${ph}${cov_log}${sfx}_8bin_stdout \
        -e ${log}/greml_no_related_pheno_${ph}${cov_log}${sfx}_8bin_stderr \
        "/path/to/software/username/gcta-1.95.3-linux-x86_64/./gcta \
        --reml \
        --reml-no-constrain \
        --mgrm ${greml}/grm/no_related_8bin/multi_GRMs.txt \
        --pheno ${pheno_dir}/${ph}.phen \
        --qcovar ${pheno_dir}/${ph}.qcovar \
        ${covar_flag} \
        --prevalence ${prev} \
        --thread-num 16 \
        --out ${greml}/${ph}/${ph}_no_related_${cov_tag}_greml${sfx}_8bin"
    done


## VARIANT=full, COVSET=pcs:
# uc 0.004 261363   Job <578217> is submitted to queue <hugemem>.
# cd 0.003 346369   Job <578218> is submitted to queue <hugemem>.
# ibd 0.007 683702  Job <578219> is submitted to queue <hugemem>.
#
## VARIANT=nohla, COVSET=pcs:
# uc 0.004 261363   Job <578274> is submitted to queue <hugemem>.
# cd 0.003 346369   Job <578277> is submitted to queue <hugemem>.
# ibd 0.007 683702  Job <578279> is submitted to queue <hugemem>.
#
## VARIANT=full, COVSET=pcs_sex_array:
# uc 0.004 261363 pcs_sex_array
# Job <831593> is submitted to queue <hugemem>.
# cd 0.003 346369 pcs_sex_array
# Job <831594> is submitted to queue <hugemem>.
# ibd 0.007 683702 pcs_sex_array
# Job <831596> is submitted to queue <hugemem>.
#
## VARIANT=nohla, COVSET=pcs_sex_array:
# uc 0.004 261363 pcs_sex_array
# Job <831911> is submitted to queue <hugemem>.
# cd 0.003 346369 pcs_sex_array
# Job <831912> is submitted to queue <hugemem>.
# ibd 0.007 683702 pcs_sex_array
# Job <831913> is submitted to queue <hugemem>.


## read the peak of each live (MAX MEM, not MEM) and trim UC_PEAK next round if it drifts:
# bjobs -l <jobid> | tr -d '\n' | grep -o "MAX MEM:[^;]*"
## after a job ends, the same number is in the exit report:
# bacct -l <jobid> | grep -i "MAX MEM"
## a job still PENDING can be retuned in place rather than resubmitted:
# bmod -M <new_limit> <jobid>
## Running jobs generally cannot have their memory limit changed - site-dependent, do not
## rely on it.


## SUPERSEDED - the 16-GRM round. Killed before completion once the 17-component model was
## diagnosed as unfittable (see 3.6); these are the jobs the 84% MEM efficiency figure and the
## calibration above come from.
# for i in ${!pheno[@]}
#     do
#         ph=${pheno[${i}]}
#         prev=${ppreval[${i}]}
#         case ${ph} in
#         "ibd") MEM=1250000 ;;
#         "cd"|"uc") MEM=750000 
#         esac
#         echo ${ph} ${prev} ${MEM}
#         bsub -J"greml" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 16 -q hugemem \
#         -o ${log}/greml_no_related_pheno_${ph}${sfx}_stdout \
#         -e ${log}/greml_no_related_pheno_${ph}${sfx}_stderr \
#         "/path/to/software/username/gcta-1.95.3-linux-x86_64/./gcta \
#         --reml \
#         --reml-no-constrain \
#         --mgrm ${greml}/grm/no_related/multi_GRMs.txt \
#         --pheno ${pheno_dir}/${ph}.phen \
#         --qcovar ${pheno_dir}/${ph}.qcovar \
#         --prevalence ${prev} \
#         --thread-num 16 \
#         --out ${greml}/${ph}/${ph}_no_related_pcs_greml${sfx}"
#     done
#
# nohla: ibd 0.007 1250000  Job <127182>;  cd 0.003 750000  Job <127186>;  uc 0.004 750000  Job <127189>
# -> ran at 84% MEM efficiency; killed, 17 components unfittable.
# full:  uc died at iteration 23 with "Error: the information matrix is not invertible."
#        (iteration 23 had components ranging over +/-5.9e7 - see 3.6)

```

### 5.3 What to check while they run

```
## RESULT of the full-model uc 8-bin probe, plus a correction to the checks this block first
## listed.
##
## 50024 observations, 11 fixed effects, 9 variance components.
## EM-REML priors: 0.0267779 0.0266614 0.0267123 0.0267871 0.0255845 0.025646 0.0259883
##                 0.0269449 0.0268931    (logL 12788.3)
## Iter 1: logL 12911.58
##   V(G1) 0.02636  V(G2) 0.02271  V(G3) 0.02611  V(G4) 0.02895
##   V(G5) 0.00714  V(G6) 0.00920  V(G7) 0.01855  V(G8) 0.03345    V(e) 0.03950
## MAX MEM 224 Gbytes.
##
## GOOD. In multi_GRMs.txt order (pool-major) G5 = ldpool2_maf1 and G6 = ldpool2_maf2 - the
## two bins 3.7 flagged as bad and borderline. They come out as the two SMALLEST components
## (0.00714, 0.00920) but both POSITIVE. That is exactly how a thin, noisy bin should behave:
## a poorly determined component with a wide SE, not a runaway. Compare the 16-GRM runs, where
## V(G13)/V(G14) were negative on iteration 1 and never recovered. Expect the same pattern in
## the nohla run - its bins are within 3% of the full ones in size and dispersion (3.7).
##
## CORRECTION - the original check 1 here was WRONG, do not reinstate it. It claimed the
## EM-REML priors spreading beyond a few percent would show the components are identifiable.
## They did not spread: the 9 priors span 0.02558-0.02694, a 5.3% relative spread, essentially
## Vp/9 each and no better than the 16-GRM run's 5.0%. Yet iteration 1 puts the true
## components across a 4.7x range (0.00714 to 0.03345). So gcta's EM prior step barely moves
## off its equal-split initialisation even when the components ARE strongly heterogeneous and
## identifiable. It carries no information about conditioning, and that check would have
## wrongly condemned this run.
##
## REVISED CHECKS, in the order the evidence actually arrives:
## 1. SIGN of every component at AI iteration 1. At 16 GRMs V(G13)/V(G14) were already
##    negative by then; at 8 all are positive. This is the real early signal, and it lands as
##    fast as the priors do.
## 2. logL climbing MONOTONICALLY. The 16-GRM runs swung +/-3,000 units with no settling.
##    One iteration proves nothing: the 16-GRM cd run looked fine for 4 iterations before it
##    began oscillating, and uc died at iteration 23. Re-check around iteration 25-30.
## 3. no component turning negative and STAYING negative as iterations proceed.
## If 2 or 3 fail, step down to 4 bins rather than adding iterations (counts in 3.7).
##
## Step 6's collation script computes all three of these for all six runs and puts them in
## greml_ldms_convergence_qc.tsv, so there is no need to read the logs by hand once the jobs
## are done - but check 1 lands within minutes of submission and is worth eyeballing live:
##   grep -A3 "^Iter" ${log}/greml_no_related_pheno_${ph}${sfx}_8bin_stdout
##
## WATCH ITEM for when they converge. Iteration 1 gives sum V(G) = 0.17247 against V(e)
## 0.03950, i.e. h2 ~0.81 on the OBSERVED scale. Unconverged, so not a result - and the
## observed scale is not heritability anyway in a ~50%-case sample. But if the converged
## LIABILITY-scale total (gcta applies --prevalence) lands well above the ~0.19-0.27 usually
## reported for UC, suspect the rare bins, which is what 3.5 warned about. Read the per-bin
## breakdown in the .hsq, not just the total.
##
## The full/nohla difference in that total is the quantity this pair of analyses exists to
## measure, so read the per-bin .hsq breakdown for both, not just the totals. Step 6 does that.
##
##
## ==========================================================================================
## EXTRA CHECKS FOR COVSET=pcs_sex_array
## ==========================================================================================
## WHY --covar IS NOT ALREADY IN THE COMMAND. It was, in the first round. It was removed while
## debugging the 16-GRM "Error: the information matrix is not invertible" - the log of attempts
## read: (1) the error; (2) remove IDs absent from the GRM files from the pheno/covariate
## files; (3) remove the covar file - works, but then failed on memory. So --covar was dropped
## on suspicion and never reinstated.
##
## That suspicion was WRONG, or at least unproven. 3.6 later pinned the invertibility failure
## on 17 near-collinear variance components (two of them negative from iteration 1), which has
## nothing to do with the fixed effects, and the 8-bin/9-component model fits with --qcovar
## alone. So --covar deserves a proper test rather than continued avoidance.
##
## 1. FIXED-EFFECT COUNT. The log line "N observations, M fixed effect(s)" must show
##    M = 19 for cd and M = 20 for uc/ibd: intercept + 10 PCs + 1 sex df + (n_arrays - 1)
##    array df, with 8 arrays for cd and 9 for uc/ibd. If it still says 11, --covar was not
##    read - check the path and that the file has 4 columns (FID IID sex array).
##      grep "fixed effect" ${log}/greml_no_related_pheno_${ph}${cov_log}${sfx}_8bin_stdout
##
## 2. n MUST NOT DROP. gcta removes any individual with a missing value in a covariate file,
##    so a covariate that is missing where the phenotype is NOT missing would silently shrink
##    the sample and make the two covsets incomparable. The helper script sets sex to "NA"
##    exactly where pheno is NA, and array to "NA" where the array label is absent (cd's
##    humanomniexpress individuals, who are already pheno = -9), so n SHOULD be unchanged:
##    cd 56,260 / uc 50,024 / ibd 79,059. Compare against the COVSET=pcs run and do not
##    proceed with a comparison if they differ.
##      grep "observations" ${log}/greml_no_related_pheno_${ph}*_8bin_stdout
##
## 3. NO EMPTY OR COLLINEAR ARRAY LEVEL. A factor level with no cases (or no controls) among
##    the analysed individuals gives gcta a column it cannot estimate. Count case/control by
##    array within the keep set before trusting the fit - the phen and covar files are all
##    that is needed:
##      join <(sort ${pheno_dir}/${ph}.phen) <(sort ${pheno_dir}/${ph}.covar) \
##        | awk '{print $4, $2}' | sort | uniq -c
##
## WHAT TO EXPECT, and why a LOWER h2 here is a result rather than a bug. 3.5 found a small
## positive off-diagonal shift for same-block (i.e. same study/array) pairs, present in all 16
## bins and flat in MAF. Fitting array as a fixed effect absorbs the between-array component of
## the phenotypic mean, which is part of what that shift reflects, so sum V(G)/Vp may well come
## down in this covset. That is the covariate doing its job.
##
## CAVEAT when comparing h2 ACROSS covsets. gcta's Vp is the sum of the variance components,
## i.e. phenotypic variance AFTER the fixed effects are projected out, so V(G)/Vp is always
## "proportion of the variance the covariates did not explain". Adding sex and array shrinks
## both the numerator and the denominator, and the ratio can move either way: up if the
## covariates mostly removed noise, down if they absorbed genetic signal (array is correlated
## with ancestry and with imputation quality, so some absorption is expected). Quote the two
## covsets as two models, not as "before and after correction", and note that the liability
## transform is unaffected - the case proportion P and prevalence K are identical, so the
## observed -> liability factor is the same in both.
```

## Step 6: Collate the results of both analyses

All twelve `.hsq` files are now in place (3 phenotypes x 2 variants x 2 covariate sets). This
step turns them into one set of tables reporting h2, SE and p-value, split by allele frequency
the same way as `step_47.1_compute_heritability_eur_tier2_rate_Neff_0.5_INFO_0.9_all_ld.R` /
`plot_heritability_liability_scale_different_thresholds.R`.

**Run this once, with no `VARIANT` or `COVSET` set** - the script enumerates all 12 runs
itself. It needs only the `.hsq` files, the step-5 stdout logs and the pooled GRMs'
`.grm.N.bin`, so it is cheap and can be re-run as runs finish; missing runs are reported
rather than fatal.

What it produces, all on the LIABILITY scale (Lee et al. 2011, ascertainment-corrected):

| file | content |
|------|---------|
| `greml_ldms_h2_by_maf_bin.tsv` | the frequency split - each MAF bin summed over both LD groups |
| `greml_ldms_h2_by_maf_cumulative.tsv` | h2 from MAF >= 0.001 / 0.005 / 0.01 / 0.05, i.e. the step 47.1 x-axis |
| `greml_ldms_h2_per_bin.tsv` | all 8 LD x MAF bins, + % of total h2 and h2 per SNP |
| `greml_ldms_h2_by_ld_group_and_total.tsv` | LD pool totals and the grand total |
| `greml_ldms_h2_hla_contribution.tsv` | full minus nohla, per MAF bin and total, within covset |
| `greml_ldms_h2_covar_contribution.tsv` | pcs minus pcs_sex_array, per MAF bin and total, within variant |
| `greml_ldms_h2_prevalence_sensitivity.tsv` | the totals over a range of K |
| `greml_ldms_convergence_qc.tsv` | the three 5.3 checks, the LRT, peak memory, per run |
| `greml_ldms_h2_tables.md` | the same tables formatted for pasting into a write-up |
| `greml_ldms_per_bin_lrt_commands.sh` | ready-made `--reml-lrt` re-runs, if Wald is not enough |

Three things worth knowing before quoting anything out of them:

- **SEs for aggregates** (a MAF bin summed over LD groups, a cumulative MAF >= threshold, the
  total) come from the delta method applied to the 9x9 sampling variance/covariance matrix gcta
  prints to stdout - which is why step 5's `-o` logs must be kept, not just the `.hsq`. This
  reproduces every SE gcta itself prints, to all printed digits. Summing bins without the
  off-diagonal covariances would understate them badly; in the full cd run the correlation
  between V(G1) and V(e) is -0.69.
- **p-values are one-sided Wald**, z = estimate/SE, and z is invariant to the liability
  transform. The Wald test is unreliable for a component near zero, which is exactly
  ldpool2_maf1 and ldpool2_maf2 - use `greml_ldms_per_bin_lrt_commands.sh` if those two need a
  defensible p, at the cost of one extra REML refit per bin tested.
- **The HLA and covariate contrasts' SEs ignore the covariance between the two runs being
  differenced** (same individuals, and for the covariate contrast the same SNPs too, so
  strongly positively correlated). Var(A-B) = VarA + VarB - 2Cov < VarA + VarB, so the
  reported SE is an upper bound and its p is conservative - markedly so for the covariate
  contrast, where the two runs share everything except 8-9 fixed effects. Flagged in both
  tables as `se_is_conservative`; treat those p-values as a rough screen, not a test.

The script keys the component -> (LD group, MAF bin) mapping off `multi_GRMs.txt` rather than
assuming the order, and accepts both the `ldpool${p}_maf${m}` naming used here and a
`group1..2_maf${m}` naming, so it also works if the 2 LD groups are ever rebuilt directly
(3.6) instead of pooled. It aborts if `multi_GRMs.txt` and the `.hsq` disagree on the number
of components.

```bash

# singularity exec iibdgc_postprocess_10_singularity.sif
path_gwas="/path/to/ibdgwas/IIBDGC/"
log=${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/log

## confirm all twelve runs finished before collating - a missing .hsq is skipped, not fatal,
## but you want to know which
for ph in cd uc ibd
    do
        for cov_tag in pcs pcs_sex_array
            do
                ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms/${ph}/${ph}_no_related_${cov_tag}_greml_8bin.hsq
                ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_nohla/${ph}/${ph}_no_related_${cov_tag}_greml_nohla_8bin.hsq
            done
    done

## and that each converged rather than erroring out
grep -H "converged\|^Error" ${log}/greml_no_related_pheno_*_8bin_stdout

## the fixed-effect count separates the two covsets at a glance - expect 11 for the pcs runs
## and 19 (cd) / 20 (uc, ibd) for the pcs_sex_array runs. See check 1 in 5.3.
grep -H "fixed effect" ${log}/greml_no_related_pheno_*_8bin_stdout

MEM=800
bsub -J"greml_collate" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal -G your_hpc_group \
    -o ${log}/greml_ldms_collate_results_step6_stdout \
    -e ${log}/greml_ldms_collate_results_step6_stderr \
    "Rscript ~/git/IIBDGC_GWAS/scripts/other/collate_greml_ldms_heritability_tables.R"

## it also prints every table to stdout, so the log is the quickest way to read the results:
cat ${log}/greml_ldms_collate_results_step6_stdout

## outputs
ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/results_tables/
ls -la ~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_heritability_greml_ldms_eur_tier2.png

## this step writes NO source-data table any more - it is the diagnostic collation (all 12
## runs, the HLA and covariate-set contrasts, the prevalence sensitivity). The paper's single
## source-data table is written by step 7 below and carries the GREML rows that used to be in
## Source_data_heritability_greml_ldms_eur_tier2.tsv, next to the LDSC and S-LDSC ones.

## READ THE QC TABLE FIRST - do not quote an h2 from a run that did not pass 5.3's checks:
column -t -s$'\t' ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/results_tables/greml_ldms_convergence_qc.tsv

## interactively instead, if you want to poke at the tables:
# MEM=4000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group \
#     Rscript ~/git/IIBDGC_GWAS/scripts/other/collate_greml_ldms_heritability_tables.R

```

## Step 7: the paper figure - GREML-LDMS next to LDSC

Step 6 is the diagnostic collation: all 12 runs, every stratification, both covariate sets,
both contrasts. The paper shows a strict subset of it, next to the LDSC estimates, in one
six-panel supplementary figure:

`plot_heritability_ldsc_and_greml_ldms_paper_figure.R`

Two columns, LDSC on the left and GREML-LDMS on the right, so the two methods are read
across rather than down:

| row | LDSC (left) | GREML-LDMS (right) |
|-----|-------------|--------------------|
| 1 | **a** h2 (liability) from variants with MAF >= threshold | **b** the same, with HLA and no HLA |
| 2 | **c** number of variants at each threshold | **d** the same, with HLA and no HLA |
| 3 | **e** proportion of h2 inside the IBD regions | **f** h2 by LD group and the total, with HLA and no HLA |

**Paired panels share a y axis.** Rows 1 and 2 are forced onto a common range computed over
both methods, so bar heights can be compared straight across; panel f is put on the same h2
scale as a and b as well. Row 3 is the one pair that cannot match - a proportion against a
heritability - and is the only place the axes differ.

**Error bars are 95% confidence intervals** (estimate +/- 1.96 SE), not +/- 1 SE. They are
conditional on the assumed prevalence and do not include uncertainty in it; that spread is
larger, and `greml_ldms_h2_prevalence_sensitivity.tsv` from step 6 quantifies it. The CI
limits are columns in both output tables (`ci95_lo`/`ci95_hi`, `h2_liab_ci95_lo`/`_hi`).

Three deliberate differences from step 6, all of them narrowings rather than new analysis:

1. **Only the `pcs_sex_array` runs.** Six of the twelve: 3 phenotypes x with/no HLA, all with
   `--qcovar` PCs and `--covar` sex + array. The PCs-only covset stays in step 6's tables.
   Array is correlated with ancestry, with imputation quality and, through the recruitment
   centres, with case status, so the array+sex model is the one we quote. The script re-checks
   the fixed-effect count per run (19 for cd, 20 for uc/ibd) and warns rather than plotting
   silently if gcta did not pick `--covar` up.
2. **The frequency axis is cumulative, not the disjoint bins.** Step 6's panel a is
   `[0.001,0.005)`, `[0.005,0.01)`, ... - four bars that each cover a different slice of the
   spectrum and a different number of variants, so their heights are not comparable to one
   another. Panel d here is "h2 from every variant with MAF >= x": the four bars share an
   upper bound and differ only in where they start, which is the same axis as panel a
   directly above it. The disjoint bins are still written to the table, just not drawn.
3. **The HLA arm is drawn, not contrasted.** With and without HLA are two dodged bars per x
   position (solid / washed out) rather than a difference with a conservative SE. Step 6's
   `greml_ldms_h2_hla_contribution.tsv` remains the place for the contrast.

Panels a, c and e are `plot_heritability_liability_scale_different_thresholds.R` (step 47.1)
with two fixes: that version drew `h2 +/- h2_se` error bars on the variant-count panel (a
copy-paste from the h2 panel; they were invisible next to 1e7 anyway) and labelled its y axis
`log10(Number variants)` while plotting the raw count.

**Nothing in the figure is rescaled.** Both methods are asked for the liability scale up
front - LDSC via `--samp-prev` / `--pop-prev`, gcta via `--prevalence`, which makes it print
`V(Gi)/Vp_L` per component - so the Lee et al. transform is already in every number that is
read, and the GREML bars are just sums of gcta's own liability values.

The one derived quantity is the **error bar** in panels d and f. Those bars are sums over
components (MAF >= x, or an LD group), and gcta gives an SE only for a single component and
for the grand total, never for an arbitrary subset. Those SEs come from the delta method on
the sampling variance/covariance matrix gcta prints to stdout - which means **the step 5
stdout logs must still be on disk**, not just the `.hsq` - and that matrix is of the raw
variance components, so carrying the SE onto the liability scale costs one multiplication by
the per-run constant. The estimate needs no such thing. If a log is missing the script warns
and that run's bars lose their error bars rather than getting wrong ones.

```bash

# singularity exec iibdgc_postprocess_10_singularity.sif
path_gwas="/path/to/ibdgwas/IIBDGC/"
log=${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/log

## the six runs the figure needs, plus their logs
for ph in cd uc ibd
    do
        ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms/${ph}/${ph}_no_related_pcs_sex_array_greml_8bin.hsq
        ls -la ${path_gwas}post_imputation/2022/analysis/metaanalysis/greml/greml_ldms_nohla/${ph}/${ph}_no_related_pcs_sex_array_greml_nohla_8bin.hsq
        ls -la ${log}/greml_no_related_pheno_${ph}_sex_array_8bin_stdout
        ls -la ${log}/greml_no_related_pheno_${ph}_sex_array_nohla_8bin_stdout
    done

MEM=4000
bsub -J"greml_paper_fig" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal -G your_hpc_group \
    -o ${log}/greml_ldms_paper_figure_step7_stdout \
    -e ${log}/greml_ldms_paper_figure_step7_stderr \
    "Rscript ~/git/IIBDGC_GWAS/scripts/other/plot_heritability_ldsc_and_greml_ldms_paper_figure.R"

## it prints the tables and the QC block to stdout as well
cat ${log}/greml_ldms_paper_figure_step7_stdout

## READ THE QC BLOCK AT THE END FIRST, then the outputs:
ls -la ~/git/IIBDGC_GWAS/plots/paper_figures/Supplementary_Figure_heritability_ldsc_and_greml_ldms_eur_tier2.png
## THE one source-data table: LDSC, S-LDSC and GREML-LDMS-I, every stratum (plotted or not)
## and every statistic, including the observed-scale estimates, the S-LDSC enrichment and
## coefficient (tau) columns and the per-run convergence facts. It replaced both the
## GREML-only supplementary tsv and step 6's Source_data_heritability_greml_ldms_eur_tier2.tsv.
ls -la ~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_heritability_ldsc_and_greml_ldms_eur_tier2.tsv
column -t -s$'\t' ~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_heritability_ldsc_and_greml_ldms_eur_tier2.tsv | less -S

## which rows are in it:
awk -F'\t' 'NR>1 {print $1"\t"$2}' ~/git/IIBDGC_GWAS/plots/paper_tables/Source_data_heritability_ldsc_and_greml_ldms_eur_tier2.tsv | sort | uniq -c

## the .md alongside it is that same table formatted to paste back into this file
cat ~/git/IIBDGC_GWAS/plots/paper_tables/Supplementary_table_heritability_greml_ldms_eur_tier2_paper.md

## interactively instead:
# MEM=4000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group \
#     Rscript ~/git/IIBDGC_GWAS/scripts/other/plot_heritability_ldsc_and_greml_ldms_paper_figure.R

```

Step 6's own three-panel `Supplementary_Figure_heritability_greml_ldms_eur_tier2.png` (all 12
runs, disjoint MAF bins) is untouched and stays as the diagnostic view.
