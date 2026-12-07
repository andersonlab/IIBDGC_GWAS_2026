# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# create locus zoom outputs for the key genes listed in the text:

# # singularity exec iibdgc_postprocess_10_singularity.sif

# Usage:
# Rscript draw_locus_zoom_plot.R \
#   <pheno> \
#   <release> \
#   <region> \
#   [index_snp] \
#   [output_pdf] \
#   [study] \
#   [condition] \
#   [gene_id] \
#   [qtl_path]
#
# Arguments:
#   pheno      : phenotype, one of: ibd, cd, uc
#   release    : release label e.g. eur_eas_sas_tier_2
#   region     : region string CHR_START_END e.g. 1_52976954_54020750
#   index_snp  : (optional) index variant MarkerName e.g. chr1:12345:A:G
#                defaults to top SNP (lowest p-value)
#   output_pdf : (optional) output PDF path
#                defaults to locus_zoom_<pheno>_<region>.pdf in working dir
#   study      : (optional) study label, one of:
#                Yazar_2022, Hu_2021, Panousis_2024, eQTLGen_2021, blueprint, or eQTL_catalog_V6
#   condition  : (optional) condition_name to plot e.g. IFNB_6
#                required if study is provided
#   gene_id    : (optional) gene ID to subset nominal eQTL files (matched against gene_id column)
#                e.g. PDCD1; required if study is provided
#   qtl_path   : (optional) base path for nominal QTL files
#                required if study is provided


# zcat /path/to/project/map_files.txt.gz | grep 'blood_naive'



set -euo pipefail

# singularity exec iibdgc_postprocess_10_singularity.sif

path_gwas=/path/to/ibdgwas/IIBDGC/
log_dir=${path_gwas}post_imputation/2022/log
rscript=/path/to/user/git/IIBDGC_GWAS/scripts/other/draw_locus_zoom_plot.R
phenotype=(ibd cd uc)
release=eur_tier_2
MEM=4000


# list variants to investigate:
# variants=(chr11:85454082:A:G chr2:10840215:C:T chr4:42459885:G:A chr17:66833937:C:T chr9:29702044:G:A chr10:49517763:C:T chr7:5433979:G:C chr8:15592628:A:C chr2:18822378:C:A chr1:53476954:G:A chr10:125794381:G:A chr5:77636984:G:A chr9:136365140:C:G chr4:42689519:A:G chr1:25386842:AACACAC:A chr1:67240275:G:A chr12:14388669:C:T chr2:233274822:G:A chr16:50712015:C:T chr5:159402286:C:T)
# regions=(11_84823557_86153989 2_10340215_11340216 4_41896369_42896369 17_66321594_68925063 9_29200044_30202045 10_49017763_51165952 7_3901126_7438156 8_15047772_16175554 2_18292705_19322379 1_52976954_54020750 10_125294381_126321743 5_77136984_78136985 9_135865140_137434173 4_41896369_42896369 1_24446797_26025487 1_65786524_68054183 12_13837842_14888670 2_232731216_233847394 16_49599118_51605296 5_158756192_160000746)
# phenotype=(ibd cd uc)

# list variants to highlight:
variants=(chr18:49639885:T:C chr10:50592671:C:T)
regions=(18_48261080_50156028 10_49017763_51165952)


n_variants=${#variants[@]}
n_regions=${#regions[@]}

if [[ ${n_variants} -ne ${n_regions} ]]; then
    echo "ERROR: variants (${n_variants}) and regions (${n_regions}) arrays have different lengths" >&2
    exit 1
fi

echo "Submitting $((n_variants * ${#phenotype[@]})) jobs..."

for i in $(seq 0 $((n_variants - 1))); do
    for p in "${phenotype[@]}"; do
        bsub \
            -J "locus_zoom_${p}_${regions[i]}" \
            -M "${MEM}" \
            -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" \
            -G your_hpc_group \
            -q normal \
            -e "${log_dir}/regional_manhattan_plot_${p}_${regions[i]}_${variants[i]}_stderr" \
            -o "${log_dir}/regional_manhattan_plot_${p}_${regions[i]}_${variants[i]}_stdout" \
            "Rscript ${rscript} ${p} ${release} ${regions[i]} ${variants[i]} \
                > ${log_dir}/draw_locus_zoom_plot_${p}_${regions[i]}_${variants[i]}.Rout"
    done
done



###############################
########## coloc resutls

#   study      : (optional) study label, one of:
#                Yazar_2022, Hu_2021, Panousis_2024, eQTLGen_2021, blueprint, or eQTL_catalog_V6
#   condition  : (optional) condition_name to plot e.g. IFNB_6
#                required if study is provided
#   gene_id    : (optional) gene ID to subset nominal eQTL files (matched against gene_id column)
#                e.g. PDCD1; required if study is provided
#   qtl_path   : (optional) base path for nominal QTL files
#                required if study is provided

set -euo pipefail

# singularity exec iibdgc_postprocess_10_singularity.sif

path_gwas=/path/to/ibdgwas/IIBDGC/
log_dir=${path_gwas}post_imputation/2022/log
rscript=/path/to/user/git/IIBDGC_GWAS/scripts/other/draw_locus_zoom_plot.R
phenotype=(ibd cd uc)
release=eur_tier_2
MEM=6000


# #### LIPG

# gene_id="LIPG"
# study=Allegbe_Harris_2025
# condition='Terminal_Ileum_Enterocyte progenitor/precursor crypt OLFM4+'
# qtl_path=/path/to/project
# variants=(chr18:49639885:T:C)
# regions=(18_48261080_50156028)


# #### SGMS1

# gene_id="SGMS1"
# study=Allegbe_Harris_2025
# condition='Rectum_Rectal Goblet (1)'
# qtl_path=/path/to/project
# variants=(chr10:50592671:C:T)
# regions=(10_49017763_51165952)

# #### ITGA4

# gene_id="ITGA4"
# study=Schmiedel_2018
# condition='CD16+ monocyte_naive'
# qtl_path=/path/to/project
# variants=(chr2:181459315:G:GT)
# regions=(2_180943625_181943626)


# ### ATG4C - chr1:62795685:C:T

# gene_id="ATG4C"
# study=Panousis_2025
# condition='macrophage_R848_24'
# qtl_path=/path/to/project
# variants=(chr1:62795685:C:T)
# regions=(1_62083922_63393890)


# Sara Ometto work:

# SLC9A3 - chr5:568742:C:A in UC GWAS - best coloc candidate 
# CLDN4 - chr7:73802403:T:C in UC GWAS - best coloc candidate 
# IL10RA - chr11:117998788:C:T in IBD GWAS -- coding variant
# SP140 - chr2:230291769:G:T in CD GWAS - best coloc candidate 
# CD40 - chr20:46120612:T:C in CD GWAS, best coloc is SLC12A5

# gene_id="SLC9A3"
# study=Allegbe_Harris_2025
# condition='Rectum_Colonocyte (2)'
# qtl_path=/path/to/project
# variants=(chr5:568742:C:A)
# regions=(5_54096_1054097)

# gene_id="CLDN4"
# study=Allegbe_Harris_2025
# condition='Pseudo-bulk_Goblet cells bottom villus'
# qtl_path=/path/to/project
# variants=(chr7:73802403:T:C)
# regions=(7_73302403_76032854)

# gene_id="IL10RA"
# study=OneK1K
# condition='CD4+ TCM cell_naive'
# qtl_path=/path/to/project
# variants=(chr11:117998788:C:T)
# regions=(11_117488494_119415274)

# gene_id="SP140"
# study=CAP
# condition='LCL_statin'
# qtl_path=/path/to/project
# variants=(chr2:230291769:G:T)
# regions=(2_229716690_231482974)

# gene_id="CD40"
# study=Allegbe_Harris_2025
# condition='Pseudo-bulk_Plasma'
# qtl_path=/path/to/project
# variants=(chr20:46120612:T:C)
# regions=(20_45605657_46620613)

gene_id="TYROBP"
study=Allegbe_Harris_2025
condition='Pseudo-bulk_T_12'
qtl_path=/path/to/project
variants=(chr19:35879666:AATTT:A)
regions=(19_35365667_36379666)

n_variants=${#variants[@]}
n_regions=${#regions[@]}

if [[ ${n_variants} -ne ${n_regions} ]]; then
    echo "ERROR: variants (${n_variants}) and regions (${n_regions}) arrays have different lengths" >&2
    exit 1
fi


echo "Submitting $((n_variants * ${#phenotype[@]})) jobs..."

for i in $(seq 0 $((n_variants - 1))); do
    for p in "${phenotype[@]}"; do
        bsub \
            -J "locus_zoom_${p}_${regions[i]}" \
            -M "${MEM}" \
            -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" \
            -G your_hpc_group \
            -q normal \
            -e "${log_dir}/regional_manhattan_plot_${p}_${regions[i]}_${variants[i]}_stderr" \
            -o "${log_dir}/regional_manhattan_plot_${p}_${regions[i]}_${variants[i]}_stdout" \
            "Rscript ${rscript} ${p} ${release} ${regions[i]} ${variants[i]} ${study} \"${condition}\" ${gene_id} ${qtl_path} \
                > ${log_dir}/draw_locus_zoom_plot_${p}_${regions[i]}_${variants[i]}.Rout"
    done
done









###############################################################################################################
########## ALL SIGNALS (2026-11-10): one regional Manhattan plot per final independent signal; for signals with a
########## colocalisation, the coloc regional plots below it (one QTL panel per coloc gene, the gene's dataset with
########## the highest PP.H4 at that signal). Run this block on its own (copy-paste), not the whole file.
###
### HOW TO SUBMIT (in a farm shell): paste "set up" and step 1, submit the single test job of step 2 and open its PDF, then
### submit the array (step 3) and check with step 4. In a new shell, paste "set up" again first (the job list is kept).
###
### 1. job list: scripts/other/make_regional_plot_job_list.R reads the step 60 signal table (619 signals; phenotype from
###    the signal class: CD -> cd, UC -> uc, IBD_* -> ibd) and the coloc table (Source_data_coloc_results_beta_wald.tsv.gz,
###    written by scripts/other/plot_direction_effect_QTL_risk_variant.R - rerun that first if the colocs changed).
###    Expected (2026-11-10, from the repo tables): 619 jobs, 305 with coloc panels, 651 panels (max 17 for one signal);
###    8 pQTL panels (aptamer) have no nominal file handled and are skipped by the plot script, with a warning.
### 2. one LSF array element per signal: scripts/other/run_regional_plot_job.sh reads line <job> of the list and calls
###    draw_locus_zoom_plot.R (GWAS only, or study = "from_map" with the coloc datasets and genes).
###    Output: ${out_dir}locus_zoom_<pheno>_<region>_<index_snp>[_coloc].pdf. The index variant is in the file name and
###    in the LD cache name (post_imputation/2022/analysis/ld_data/eur_tier2/locus_zoom/<pheno>_<region>_<snp>.ld), so
###    signals sharing a region no longer reuse each other's LD or overwrite each other's plot.
###############################################################################################################

# set up
# singularity exec iibdgc_postprocess_10_singularity.sif

path_gwas=/path/to/ibdgwas/IIBDGC/
plot_scripts=/path/to/user/git/IIBDGC_GWAS/scripts/other   # not 'scripts': step 68 uses that name
plot_dir=${path_gwas}post_imputation/2022/analysis/regional_plots/all_signals/
log_dir=${path_gwas}post_imputation/2022/log/regional_plots_all_signals
job_list=${plot_dir}job_list_all_signals.tsv
mkdir -p ${plot_dir} ${log_dir}

# 1. job list (a few seconds; prints signals per class, panels per cohort, jobs with / without coloc)
Rscript ${plot_scripts}/make_regional_plot_job_list.R ${job_list}
n_jobs=$(( $(wc -l < ${job_list}) - 1 ))
echo "${n_jobs} jobs"                                                    # expected 619

# 2. test one job first, as a bsub job (job 3: a CD signal with one coloc panel; a few minutes), then open the PDF
MEM=8000
bsub -J "regional_all_signals_test" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir}/regional_plot_test.%J.out" -e "${log_dir}/regional_plot_test.%J.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir} 3"

# when it has finished
bjobs -J "regional_all_signals_test"
grep -h -e "Successfully completed" -e "Exited with" -e "QTL panels drawn" -e "Saving plot to" ${log_dir}/regional_plot_test.*.out
grep -h -e "Error" -e "panel skipped" ${log_dir}/regional_plot_test.*.err
ls -l ${plot_dir}*.pdf

# 3. array job, one element per signal, at most 50 running at once. MEM: up to 17 QTL panels per plot
MEM=8000
bsub -J "regional_all_signals[1-${n_jobs}]%50" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir}/regional_plot.%J.%I.out" -e "${log_dir}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir}"

# 4. monitor and check: one PDF per job, failed or partial jobs
bjobs -A -J "regional_all_signals"                                       # running / done / exited counts
ls ${plot_dir}locus_zoom_*.pdf | wc -l                                   # expected = n_jobs (619)
grep -L "Successfully completed" ${log_dir}/regional_plot.*.out          # failed elements
# rerun one failed element, <job> = the %I in its log name (regional_plot.<jobid>.<job>.out):
# bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir} <job>
grep -h "QTL panels drawn" ${log_dir}/regional_plot.*.out | sort | uniq -c | sort -nr | head
grep -h "panel skipped" ${log_dir}/regional_plot.*.err | sed 's/.*Warning[^:]*: //' | sort | uniq -c | sort -nr | head -20

# 5. copy to the repo when checked (NFS: one tar rather than 619 files)
# tar -czf ~/git/IIBDGC_GWAS/plots/regional_manhattan_plots/regional_plots_all_signals_$(date +%Y%m%d).tar.gz -C ${plot_dir} .


###############################################################################################################
########## RE-RUN OF THE COLOC PLOTS (2026-11-23): coloc QTL lead highlighted + coloc genes always in the window.
########## Run on its own (copy-paste), after the "set up" lines of the ALL SIGNALS block above.
###
### draw_locus_zoom_plot.R (2026-11-23): each QTL panel highlights the coloc QTL lead (MarkerName_eqtl_lead of the coloc
### source data; new job-list column coloc_qtl_leads, passed as the 10th argument) instead of the lowest QTL P in the
### window; the plot window (index +-200 kb) is widened to every coloc gene body and coloc QTL lead (+-20 kb), reading
### GWAS / QTL / LD data beyond the region if needed; coloc genes named differently in EnsDb v86 are renamed in the
### gene track so they are highlighted; gene track = protein-coding + coloc genes, height by rows; QTL panel titles show "PP.H4 = x".
### ONE PLOT PER SIGNAL AND COLOC GWAS (user 2026-11-23): a signal colocalising (PP.H4 > 0.8) with the cd and uc GWAS gets a
### cd plot (cd colocs only) and a uc plot (uc colocs only); a coloc signal with no coloc in its class GWAS also gets a
### GWAS-only plot for its class (34). Signals without coloc (314 GWAS-only plots from 2026-11-20) are unchanged, NOT re-run.
### Expected job list (local check against the repo tables, 2026-11-23): 956 jobs for 619 signals = 608 coloc jobs
### (305 signals; ibd 222 / cd 191 / uc 195; 1231 panels; max 17) + 348 GWAS-only (314 + 34); re-run = 642 jobs
### (signal_has_coloc = TRUE); 230 panels whose coloc lead is the GWAS index variant.
### Earlier check on the 651 best-overall panels (the widening counts scale up with the 1231 panels): 99 panels (71 signals) with the gene outside index +-200 kb and 36 panels
### with the coloc lead outside it -> widened windows (~23 signals read data beyond the region; widest ~1.6 Mb);
### ~1 panel whose coloc lead falls back to the lowest P; coloc genes not in the v86 gene track (warning, not drawn):
### ~16 genes with Ensembl IDs newer than v86 (unnamed lncRNAs, ENSG0000028xxxx), shown as "not in the gene track".
###############################################################################################################

# 1. regenerate the job list (keeps Friday's list), check the new column
cp -p ${job_list} ${plot_dir}job_list_all_signals_before_coloc_lead_2026_11_23.tsv
Rscript ${plot_scripts}/make_regional_plot_job_list.R ${job_list}   # 956 jobs; 608 coloc (1231 panels); 348 GWAS-only; 642 re-run
head -1 ${job_list} | tr '\t' '\n' | tail -2                         # coloc_qtl_leads, signal_has_coloc

# 2. list of the jobs of coloc signals, renumbered 1..642 (the wrapper finds a job by column 1)
job_list_coloc=${plot_dir}job_list_coloc_signals_2026_11_23.tsv
awk -F'\t' -v OFS='\t' 'NR == 1 {print; next} $11 == "TRUE" {$1 = ++n; print}' ${job_list} > ${job_list_coloc}
n_coloc_jobs=$(( $(wc -l < ${job_list_coloc}) - 1 )); echo "${n_coloc_jobs} jobs"   # 642
awk -F'\t' 'NR > 1 {print ($5 > 0 ? "coloc" : "gwas_only")}' ${job_list_coloc} | sort | uniq -c   # 608 coloc / 34 gwas_only

# 3. move Friday's coloc PDFs aside (not deleted): the new ones get the same names
old_dir=${plot_dir}before_coloc_lead_2026_11_23/
mkdir -p ${old_dir}
mv ${plot_dir}locus_zoom_*_coloc.pdf ${old_dir}
ls ${old_dir}*.pdf | wc -l                                           # 305
ls ${plot_dir}locus_zoom_*.pdf | wc -l                               # 314 (GWAS only)

# 4. test one job: PHF20 signal (gene 1.1 Mb from the index, window widened beyond the region)
log_dir2=${log_dir}/coloc_lead_2026_11_23; mkdir -p ${log_dir2}
awk -F'\t' '$4 == "chr20:34647580:T:A" {print $1, $2, $6}' ${job_list_coloc}    # one job per coloc GWAS
test_job=$(awk -F'\t' '$4 == "chr20:34647580:T:A" && $6 ~ /PHF20/ {print $1; exit}' ${job_list_coloc}); echo ${test_job}
MEM=8000
bsub -J "regional_coloc_test" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir2}/regional_plot_test.%J.out" -e "${log_dir2}/regional_plot_test.%J.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list_coloc} ${plot_dir} ${test_job}"
# when finished: expect "Window widened for coloc gene PHF20", "Plot window goes beyond the region", "QTL lead SNP (coloc)"
grep -h -e "Successfully completed" -e "Window widened" -e "Plot window" -e "QTL lead SNP" -e "renamed" -e "QTL panels drawn" ${log_dir2}/regional_plot_test.*.out
grep -h -e "Error" -e "Warning" -A1 ${log_dir2}/regional_plot_test.*.err | head -20
ls -l ${plot_dir}locus_zoom_*chr20_34647580*_coloc.pdf               # then open it (title: PP.H4 = x per panel)

# 5. array over the 642 jobs of coloc signals (608 coloc + 34 GWAS-only)
bsub -J "regional_coloc[1-${n_coloc_jobs}]%50" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir2}/regional_plot.%J.%I.out" -e "${log_dir2}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list_coloc} ${plot_dir}"

# 6. checks
bjobs -A -J "regional_coloc"
ls ${plot_dir}locus_zoom_*_coloc.pdf | wc -l                         # 608
ls ${plot_dir}locus_zoom_*.pdf | wc -l                               # 956
ls -l --time-style=long-iso ${plot_dir}locus_zoom_*.pdf | awk '{print $6}' | sort | uniq -c   # 314 x 2026-11-20 + 642 new
grep -L "Successfully completed" ${log_dir2}/regional_plot.*.out     # nothing
grep -h "QTL lead SNP" ${log_dir2}/regional_plot.*.out | sed 's/:.*//' | sort | uniq -c        # (coloc) vs (lowest P in window), ~1 fallback
grep -l "Plot window goes beyond the region" ${log_dir2}/regional_plot.*.out | wc -l           # some tens
grep -h "not in the gene track" ${log_dir2}/regional_plot.*.err | sed 's/.*coloc gene //; s/ not in.*//' | sort -u   # genes not drawn
grep -h "panel skipped" ${log_dir2}/regional_plot.*.err | sed 's/.*Warning[^:]*: //' | sort | uniq -c | sort -nr | head   # aptamer / pQTL only

# 7. copy to the repo when checked (without the moved-aside folder)
# tar -czf ~/git/IIBDGC_GWAS/plots/regional_manhattan_plots/regional_plots_all_signals_$(date +%Y%m%d).tar.gz \
#     --exclude='./before_*' --exclude='./job_list*' -C ${plot_dir} .


###############################################################################################################
########## RE-RUN OF ALL 956 PLOTS (2026-11-24): lead variant label no longer on top of the dots.
########## Run on its own (copy-paste), after the "set up" lines of the ALL SIGNALS block above.
###
### draw_locus_zoom_plot.R (2026-11-24): the lead variant label (ggrepel, via locuszoomr) only avoided its own point and
### often sat on the dots. Now every scatter panel (GWAS and QTL, also the GWAS-only plots) gets 25% extra y headroom,
### the label is nudged up into it, with a white halo and a line to the point (lead_label_args()). Nothing else changes.
### Old script: scripts/deprecated/deprecated_draw_locus_zoom_plot_before_label_fix_2026_11_24.R
### All 956 jobs of job_list_all_signals.tsv are re-run (314 GWAS-only from 2026-11-20 + 642 from 2026-11-23);
### the LD files are cached, so the jobs are faster than the first run.
###############################################################################################################

# 1. move the current PDFs aside (not deleted): the new ones get the same names
old_dir=${plot_dir}before_label_fix_2026_11_24/
mkdir -p ${old_dir}
mv ${plot_dir}locus_zoom_*.pdf ${old_dir}
ls ${old_dir}*.pdf | wc -l                                           # 956
n_jobs=$(( $(wc -l < ${job_list}) - 1 )); echo "${n_jobs} jobs"      # 956

# 2. test one job (PHF20, uc coloc plot) and one GWAS-only job, then open both PDFs
log_dir3=${log_dir}/label_fix_2026_11_24; mkdir -p ${log_dir3}
MEM=8000
test_coloc=$(awk -F'\t' '$4 == "chr20:34647580:T:A" && $6 ~ /PHF20/ {print $1; exit}' ${job_list})
test_gwas=$(awk -F'\t' 'NR > 1 && $5 == 0 {print $1; exit}' ${job_list}); echo ${test_coloc} ${test_gwas}
for j in ${test_coloc} ${test_gwas}; do
  bsub -J "regional_label_test_${j}" \
      -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
      -o "${log_dir3}/regional_plot_test.${j}.%J.out" -e "${log_dir3}/regional_plot_test.${j}.%J.err" \
      "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir} ${j}"
done
grep -h -e "Successfully completed" -e "QTL panels drawn" -e "Saving plot to" ${log_dir3}/regional_plot_test.*.out
ls -l ${plot_dir}locus_zoom_*.pdf

# 3. array over all 956 jobs
bsub -J "regional_label[1-${n_jobs}]%50" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir3}/regional_plot.%J.%I.out" -e "${log_dir3}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir}"

# 4. checks
bjobs -A -J "regional_label"
ls ${plot_dir}locus_zoom_*.pdf | wc -l                               # 956
ls ${plot_dir}locus_zoom_*_coloc.pdf | wc -l                         # 608
grep -L "Successfully completed" ${log_dir3}/regional_plot.*.out     # nothing
grep -h "QTL lead SNP" ${log_dir3}/regional_plot.*.out | sed 's/:.*//' | sort | uniq -c   # 1220 (coloc), as on 2026-11-24
grep -h "QTL panels drawn" ${log_dir3}/regional_plot.*.out | awk '{print ($4 == $6 ? "all" : "partial")}' | sort | uniq -c   # 597 / 11

# 5. copy to the repo when checked
# tar -czf ~/git/IIBDGC_GWAS/plots/regional_manhattan_plots/regional_plots_all_signals_$(date +%Y%m%d).tar.gz \
#     --exclude='./before_*' --exclude='./job_list*' -C ${plot_dir} .


###############################################################################################################
########## RE-RUN OF ALL PLOTS AFTER THE COLOC SCORE FIX + RULE A (2026-12-01, tracker H8).
########## Run on its own (copy-paste), after the "set up" lines of the ALL SIGNALS block above.
###
### Rule A (proxy QTL lead for the LD rule) keeps 1,153 more coloc rows, so the coloc source data
### (plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz, re-written by plot_direction_effect_QTL_risk_variant.R
### in the rule A chain, 2026-12-01 07:05) has more signals, genes and panels. The scripts are unchanged; only the job list
### is re-made. Some GWAS-only plots become coloc plots, so ALL plots are re-run (the LD files are cached).
### Expected job list (local check against the repo tables, 2026-12-01): coloc rows 20,608; 311 coloc signals; 667 genes;
### 964 jobs for 619 signals = 621 coloc jobs (1,307 panels; max 19 per plot; cd 195 / ibd 227 / uc 199) + 343 GWAS-only
### (35 of them for coloc signals with no coloc in their class GWAS); 220 panels whose coloc lead is the GWAS index variant.
### Before (2026-11-24): 956 = 608 (1,231 panels, max 17) + 348.
### QTL panels colour LD with the GWAS index variant (by position), not with the QTL lead, so a rule A lead that is not in
### the EUR LD data is drawn grey but still highlighted (it is taken from the QTL data). pQTL / aptamer panels: skipped
### in the 2026-11-24 run (11) and in the first rule A test (IL1R2 / IL1R1 SPARC); since 2026-12-01 draw_locus_zoom_plot.R
### reads the pQTL_sparc / pQTL_decode nominal files (<coloc_pipeline>/<cohort>/nominal/<id_map>/<id_map>.tsv.gz), so
### they are drawn. The test jobs below were re-run after that change.
###############################################################################################################

# 1. keep the old job list and PDFs (not deleted), regenerate the job list
cp -p ${job_list} ${plot_dir}job_list_all_signals_before_rule_A_2026_12_01.tsv
Rscript ${plot_scripts}/make_regional_plot_job_list.R ${job_list}   # 964 jobs; 621 coloc (1307 panels); 343 GWAS-only
n_jobs=$(( $(wc -l < ${job_list}) - 1 )); echo "${n_jobs} jobs"      # 964
old_dir=${plot_dir}before_rule_A_2026_12_01/
mkdir -p ${old_dir}
mv ${plot_dir}locus_zoom_*.pdf ${old_dir}
ls ${old_dir}*.pdf | wc -l                                           # 956

# 2. two test jobs with genes added by rule A (CCL21, cd; IL1R2 + IL1R1, uc), then open both PDFs
log_dir4=${log_dir}/rule_A_2026_12_01; mkdir -p ${log_dir4}
MEM=8000
t1=$(awk -F'\t' '$2 == "cd" && $4 == "chr9:34710087:A:C" {print $1; exit}' ${job_list})
t2=$(awk -F'\t' '$2 == "uc" && $4 == "chr2:101997084:G:C" {print $1; exit}' ${job_list}); echo ${t1} ${t2}
for j in ${t1} ${t2}; do
  bsub -J "regional_ruleA_test_${j}" \
      -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
      -o "${log_dir4}/regional_plot_test.${j}.%J.out" -e "${log_dir4}/regional_plot_test.${j}.%J.err" \
      "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir} ${j}"
done
grep -h -e "Successfully completed" -e "QTL lead SNP" -e "QTL panels drawn" -e "Saving plot to" ${log_dir4}/regional_plot_test.*.out
ls -l ${plot_dir}locus_zoom_*.pdf

# 3. array over all jobs (the 2 test PDFs are simply re-made)
bsub -J "regional_ruleA[1-${n_jobs}]%50" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir4}/regional_plot.%J.%I.out" -e "${log_dir4}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir}"

# 4. checks
bjobs -A -J "regional_ruleA"
ls ${plot_dir}locus_zoom_*.pdf | wc -l                               # 964
ls ${plot_dir}locus_zoom_*_coloc.pdf | wc -l                         # 621
grep -L "Successfully completed" ${log_dir4}/regional_plot.*.out     # nothing
grep -h "QTL lead SNP" ${log_dir4}/regional_plot.*.out | sed 's/:.*//' | sort | uniq -c   # mostly (coloc); few (lowest P)
grep -h "QTL panels drawn" ${log_dir4}/regional_plot.*.out | awk '{print ($4 == $6 ? "all" : "partial")}' | sort | uniq -c
grep -h "panel skipped" ${log_dir4}/regional_plot.*.err | sed 's/.*Warning[^:]*: //' | sort | uniq -c | sort -nr | head   # ~none since the pQTL fix (only < 2 variants / multi-gene assay names)

# 5. copy to the repo when checked
# tar -czf ~/git/IIBDGC_GWAS/plots/regional_manhattan_plots/regional_plots_all_signals_$(date +%Y%m%d).tar.gz \
#     --exclude='./before_*' --exclude='./job_list*' -C ${plot_dir} .

###############################################################################################################
########## RE-RUN 2026-12-01 (evening): QTL panel titles now end "| lead r2 = x" (r2 of the coloc QTL lead with the GWAS
########## index variant, from the same plink LD as the dot colours; NA = lead not in the EUR LD data). Same job list
########## (964). The regional_ruleA array above was killed part-way; its PDFs are simply overwritten (the pre-rule A
########## PDFs are in before_rule_A_2026_12_01/). New log dir so the checks only read this run.
###############################################################################################################

########## ON HOLD (2026-12-01, late): test job 859 showed the rule A ALLELE ORDER BUG (IL1R1 SPARC lead
########## chr2:102163259:T:A = bim A:T was proxied; lead r2 with index 0.011 -> false link). Do NOT run 2-3 below until
########## the fixed rule A chain has re-run (tracker STATUS item 0). Then: regenerate the job list (proxy leads now
########## written "<ID>~proxy" and highlighted, user rule) and re-test 859:
##########   cp -p ${job_list} ${plot_dir}job_list_all_signals_before_allele_fix_2026_12_01.tsv
##########   Rscript ${plot_scripts}/make_regional_plot_job_list.R ${job_list}   # prints "panels highlighting a rule A proxy lead: n"
########## draw_locus_zoom_plot.R now matches LD on chr:pos + allele pair (same position, other alleles = NA, counted
########## in the log); titles say "proxy r2 = x" for proxy panels. Old copy of this script in scripts/deprecated/.

# 0. kill the previous array (pending + running elements)
bkill -J "regional_ruleA" 0                        # all elements of the array
bjobs -w | grep regional_                          # nothing left

# set up (as above)
path_gwas=/path/to/ibdgwas/IIBDGC/
plot_scripts=/path/to/user/git/IIBDGC_GWAS/scripts/other
plot_dir=${path_gwas}post_imputation/2022/analysis/regional_plots/all_signals/
log_dir=${path_gwas}post_imputation/2022/log/regional_plots_all_signals
log_dir5=${log_dir}/lead_r2_2026_12_01; mkdir -p ${log_dir5}
job_list=${plot_dir}job_list_all_signals.tsv
MEM=8000
n_jobs=$(( $(wc -l < ${job_list}) - 1 )); echo "${n_jobs} jobs"      # 964

# 1. test job (IL1R2 + IL1R1 SPARC, uc), then open the PDF
t2=$(awk -F'\t' '$2 == "uc" && $4 == "chr2:101997084:G:C" {print $1; exit}' ${job_list}); echo ${t2}   # 859
bsub -J "regional_r2_test_${t2}" -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir5}/regional_plot_test.${t2}.%J.out" -e "${log_dir5}/regional_plot_test.${t2}.%J.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir} ${t2}"
grep -h -e "Successfully completed" -e "QTL lead SNP" -e "QTL proxy" -e "r2 with GWAS index" -e "other alleles" -e "QTL panels drawn" ${log_dir5}/regional_plot_test.*.out
# expected: lead r2 ~0.96 for IL1R2 (chr2:102007764:A:G); titles end "| PP.H4 = x | lead r2 = x"
cp -p ${plot_dir}locus_zoom_uc_2_101446309_103063484_chr2_101997084_G_C_coloc.pdf \
    ~/git/IIBDGC_GWAS/plots/regional_manhattan_plots/test_IL1R2_IL1R1_lead_r2_2026_12_01.pdf

# 2. array over all jobs
bsub -J "regional_r2[1-${n_jobs}]%50" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir5}/regional_plot.%J.%I.out" -e "${log_dir5}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir}"

# 3. checks: as step 4 of the rule A block, with log_dir5; plus the lead r2 distribution:
grep -h "r2 with GWAS index" ${log_dir5}/regional_plot.*.out | awk '{v=$NF; if (v=="data)") print "NA"; else if (v>=0.8) print ">=0.8"; else if (v>=0.6) print "0.6-0.8"; else print "<0.6"}' | sort | uniq -c

###############################################################################################################
########## RE-RUN AFTER THE ALLELE ORDER FIX (2026-12-01, night). Replaces the ON HOLD block above (its steps 1-3 were
########## never run). The fixed rule A chain (rerun_chain_coloc_allele_fix_2026_12_01.sh, parts A + B) is DONE: coloc
########## file final (IL1R1 uc link removed; 20 allele-swapped leads used themselves; 1,724 true proxies). This block
########## reads only the coloc file + proxy table, not stage 3 / step 68 outputs, so it can run in parallel with them.
########## New log dir afix_2026_12_01. Old copy of this script: scripts/deprecated/deprecated_step_64_plot_regiona_manhattan_plots_before_afix_block_2026_12_01.sh
###############################################################################################################
path_gwas=/path/to/ibdgwas/IIBDGC/
plot_scripts=/path/to/user/git/IIBDGC_GWAS/scripts/other
plot_dir=${path_gwas}post_imputation/2022/analysis/regional_plots/all_signals/
log_dir=${path_gwas}post_imputation/2022/log/regional_plots_all_signals
log_dir6=${log_dir}/afix_2026_12_01; mkdir -p ${log_dir6}
job_list=${plot_dir}job_list_all_signals.tsv
MEM=8000
# singularity exec iibdgc_postprocess_10_singularity.sif

# A. regenerate the job list (old one kept); prints "panels highlighting a rule A proxy lead: n"
cp -p ${job_list} ${plot_dir}job_list_all_signals_before_allele_fix_2026_12_01.tsv
Rscript ${plot_scripts}/make_regional_plot_job_list.R ${job_list} 2>&1 | tee ${log_dir6}/make_job_list.log
n_jobs=$(( $(wc -l < ${job_list}) - 1 )); echo "${n_jobs} jobs"      # was 964; expect ~964 (IL1R1 panel gone)
grep -c "~proxy" ${job_list}                                         # job rows with >= 1 proxy-lead panel

# B. test job: uc at chr2:101997084 - the IL1R1 panel must be GONE; IL1R2 panel present (best dataset per gene, so not
#    necessarily SPARC; if SPARC, its lead is used itself: "lead r2 = 0.65", no "proxy r2"). Job list input
#    plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz = afix_3 version (22:20, no IL1R1 rows; checked).
t2=$(awk -F'\t' '$2 == "uc" && $4 == "chr2:101997084:G:C" {print $1; exit}' ${job_list}); echo ${t2}
bsub -J "regional_afix_test_${t2}" -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir6}/regional_plot_test.${t2}.%J.out" -e "${log_dir6}/regional_plot_test.${t2}.%J.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir} ${t2}"
grep -h -e "Successfully completed" -e "QTL lead SNP" -e "QTL proxy" -e "r2 with GWAS index" -e "other alleles" -e "QTL panels drawn" ${log_dir6}/regional_plot_test.*.out
cp -p ${plot_dir}locus_zoom_uc_2_*_chr2_101997084_G_C_coloc.pdf ~/git/IIBDGC_GWAS/plots/regional_manhattan_plots/test_IL1R2_afix_2026_12_01.pdf

# C. array over all jobs (start time recorded for step D)
date '+%Y-%m-%d %H:%M:%S' > ${log_dir6}/array_start
bsub -J "regional_afix[1-${n_jobs}]%50" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir6}/regional_plot.%J.%I.out" -e "${log_dir6}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir}"

# D. checks after the array: all OK, then stale PDFs (not re-written by this run) -> moved aside, never deleted
ls ${log_dir6}/regional_plot.*.out | wc -l                                       # = n_jobs
grep -L "Successfully completed" ${log_dir6}/regional_plot.*.*.out | grep -v test  # expect nothing
grep -h "QTL panels drawn" ${log_dir6}/regional_plot.*.out | awk '{s+=$NF} END {print s, "QTL panels"}'
grep -h "r2 with GWAS index" ${log_dir6}/regional_plot.*.out | awk '{v=$NF; if (v=="data)") print "NA"; else if (v>=0.8) print ">=0.8"; else if (v>=0.6) print "0.6-0.8"; else print "<0.6"}' | sort | uniq -c
find ${plot_dir} -maxdepth 1 -name "locus_zoom_*.pdf" ! -newermt "$(cat ${log_dir6}/array_start)" | wc -l    # stale PDFs
# if > 0: mkdir -p ${plot_dir}stale_after_allele_fix_2026_12_01 && find ${plot_dir} -maxdepth 1 -name "locus_zoom_*.pdf" \
#   ! -newermt "$(cat ${log_dir6}/array_start)" -exec mv {} ${plot_dir}stale_after_allele_fix_2026_12_01/ \;
# D RESULT (2026-12-02, checked): 964 logs, 0 failed, 1306 QTL panels (= job list), lead r2 with GWAS index
#   >= 0.8 1000 / 0.6-0.8 268 / < 0.6 38, 0 stale PDFs (nothing moved).

# E. NO repo copy (user 2026-12-02): the PDFs stay on lustre in ${plot_dir} (no tar in the repo).
# 38 panels with lead r2 < 0.6 under investigation: other/checks/check_regional_lead_r2_below_0.6.R (read-only).

###############################################################################################################
########## RE-RUN AFTER THE ROUTE 2 FIX (2026-12-02). Chain other/rerun_chain_coloc_route2_fix_2026_12_02.sh (r2fix_3
########## done 07:41) removed 23 false gene-signal-pheno links (297 coloc rows; e.g. ASCL2 / TSPAN32 / CD81 / C11orf21
########## at cd chr11:1852991); 8 signals lose all colocs (-> GWAS-only plot in their class trait, coloc PDFs in other
########## traits dropped). plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz was re-written by r2fix_3 (dir).
########## All plots re-made (so stale PDFs = older than the array start). Reads only the coloc source data: can run in
########## parallel with stage 3 / section E. Old copy: scripts/deprecated/deprecated_step_64_plot_regiona_manhattan_plots_before_r2fix_block_2026_12_02.sh
###############################################################################################################
path_gwas=/path/to/ibdgwas/IIBDGC/
plot_scripts=/path/to/user/git/IIBDGC_GWAS/scripts/other
plot_dir=${path_gwas}post_imputation/2022/analysis/regional_plots/all_signals/
log_dir=${path_gwas}post_imputation/2022/log/regional_plots_all_signals
log_dir7=${log_dir}/r2fix_2026_12_02; mkdir -p ${log_dir7}
job_list=${plot_dir}job_list_all_signals.tsv
MEM=8000
# singularity exec iibdgc_postprocess_10_singularity.sif

# A. regenerate the job list (old one kept)
cp -p ${job_list} ${plot_dir}job_list_all_signals_before_route2_fix_2026_12_02.tsv
Rscript ${plot_scripts}/make_regional_plot_job_list.R ${job_list} 2>&1 | tee ${log_dir7}/make_job_list.log
n_jobs=$(( $(wc -l < ${job_list}) - 1 )); echo "${n_jobs} jobs"      # was 964; expect fewer coloc jobs (8 signals lose colocs)
grep -c "~proxy" ${job_list}

# B. test job: cd chr11:1852991 - ASCL2 / TSPAN32 / CD81 / C11orf21 panels must be GONE (GWAS-only if no other coloc)
t3=$(awk -F'\t' '$2 == "cd" && $4 == "chr11:1852991:C:T" {print $1; exit}' ${job_list}); echo ${t3}
bsub -J "regional_r2fix_test_${t3}" -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir7}/regional_plot_test.${t3}.%J.out" -e "${log_dir7}/regional_plot_test.${t3}.%J.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir} ${t3}"
grep -h -e "Successfully completed" -e "coloc genes" -e "r2 with GWAS index" -e "QTL panels drawn" ${log_dir7}/regional_plot_test.*.out

# C. array over all jobs (start time recorded for step D)
date '+%Y-%m-%d %H:%M:%S' > ${log_dir7}/array_start
bsub -J "regional_r2fix[1-${n_jobs}]%50" -w "done(regional_r2fix_test_*)" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir7}/regional_plot.%J.%I.out" -e "${log_dir7}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${job_list} ${plot_dir}"

# D. checks after the array (expect: n_jobs logs, none failed, no lead r2 ~ 0: the < 0.6 bin = the 15 route 2 panels)
ls ${log_dir7}/regional_plot.*.out | wc -l                                         # = n_jobs
grep -L "Successfully completed" ${log_dir7}/regional_plot.*.*.out                 # expect nothing
grep -h "QTL panels drawn" ${log_dir7}/regional_plot.*.out | awk '{s+=$NF} END {print s, "QTL panels"}'   # ~1283
grep -h "r2 with GWAS index" ${log_dir7}/regional_plot.*.out | awk '{v=$NF; if (v=="data)") print "NA"; else if (v>=0.8) print ">=0.8"; else if (v>=0.6) print "0.6-0.8"; else if (v>=0.4) print "0.4-0.6"; else print "<0.4"}' | sort | uniq -c   # expect <0.4 = 0
find ${plot_dir} -maxdepth 1 -name "locus_zoom_*.pdf" ! -newermt "$(cat ${log_dir7}/array_start)" | wc -l    # stale PDFs (dropped coloc plots)
# move stale PDFs aside (never delete):
# mkdir -p ${plot_dir}stale_after_route2_fix_2026_12_02 && find ${plot_dir} -maxdepth 1 -name "locus_zoom_*.pdf" \
#   ! -newermt "$(cat ${log_dir7}/array_start)" -exec mv {} ${plot_dir}stale_after_route2_fix_2026_12_02/ \;
# PDFs stay on lustre (user 2026-12-02: no repo tar).


###############################################################################################################
########## THREE PLOTS PER SIGNAL (2026-12-03, user). Every signal gets one plot per GWAS (ibd, cd, uc): coloc plot
########## (GWAS + QTL panels) where it has a coloc (PP.H4 > 0.8, linked to the signal by LD r2 = coloc source data rows),
########## GWAS-only plot otherwise. Before, GWAS-only plots were made for the class trait only. make_regional_plot_job_list.R
########## now writes 3 x signals jobs (+ column class_trait). The coloc plots and class-trait GWAS-only plots of the r2fix
########## array (2026-12-02) are current, so ONLY the new jobs (GWAS-only, not the class trait) are run, from a renumbered
########## subset list. Coloc source data unchanged since r2fix (checked in A). Old copies:
########## scripts/deprecated/deprecated_step_64_plot_regiona_manhattan_plots_before_all_phenos_block_2026_12_03.sh,
########## scripts/deprecated/deprecated_make_regional_plot_job_list_before_all_phenos_2026_12_03.R
###############################################################################################################
path_gwas=/path/to/ibdgwas/IIBDGC/
plot_scripts=/path/to/user/git/IIBDGC_GWAS/scripts/other
plot_dir=${path_gwas}post_imputation/2022/analysis/regional_plots/all_signals/
log_dir=${path_gwas}post_imputation/2022/log/regional_plots_all_signals
log_dir8=${log_dir}/all_phenos_2026_12_03; mkdir -p ${log_dir8}
job_list=${plot_dir}job_list_all_signals.tsv
new_list=${plot_dir}job_list_all_signals_new_gwas_only_2026_12_03.tsv
MEM=8000
# singularity exec iibdgc_postprocess_10_singularity.sif

# A. regenerate the job list (old one kept); expect 3 x 619 = 1857 jobs. Check: the coloc jobs and class-trait jobs are
#    identical to the r2fix list (else the coloc source data changed and the old PDFs are stale: stop and re-run all)
cp -p ${job_list} ${plot_dir}job_list_all_signals_before_all_phenos_2026_12_03.tsv
Rscript ${plot_scripts}/make_regional_plot_job_list.R ${job_list} 2>&1 | tee ${log_dir8}/make_job_list.log
Rscript -e 'library(data.table); a <- commandArgs(TRUE)
  cc <- c("character")
  old <- fread(a[1], colClasses = "character"); new <- fread(a[2], colClasses = "character")
  k <- c("pheno", "region", "index_snp", "n_coloc_genes", "coloc_genes", "coloc_datasets", "coloc_pp_h4", "coloc_qtl_leads")
  cat("jobs:", nrow(new), "; signals:", uniqueN(new$index_snp), "; per signal:", paste(unique(new[, .N, by = index_snp]$N), collapse = ","), "\n")
  keep <- new[n_coloc_genes != "0" | class_trait == "TRUE", ..k]
  d1 <- fsetdiff(keep, old[, ..k]); d2 <- fsetdiff(old[, ..k], keep)
  cat("rows changed vs r2fix list:", nrow(d1), "new /", nrow(d2), "old\n"); if (nrow(d1) + nrow(d2)) { print(d1); print(d2); stop("coloc jobs changed") }
  sub <- new[n_coloc_genes == "0" & class_trait == "FALSE"][, job := seq_len(.N)]
  fwrite(sub, a[3], sep = "\t", quote = FALSE, na = "")
  cat("new GWAS-only jobs:", nrow(sub), "\n"); print(sub[, .N, keyby = .(pheno, signal_class)])' \
  ${plot_dir}job_list_all_signals_before_all_phenos_2026_12_03.tsv ${job_list} ${new_list} 2>&1 | tee ${log_dir8}/check_job_list.log
n_new=$(( $(wc -l < ${new_list}) - 1 )); echo "${n_new} new jobs"     # expect 1857 - 959 = ~898

# B. test job: first new job
bsub -J "regional_allph_test" -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir8}/regional_plot_test.%J.out" -e "${log_dir8}/regional_plot_test.%J.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${new_list} ${plot_dir} 1"
grep -h -e "Successfully completed" -e "job 1:" ${log_dir8}/regional_plot_test.*.out

# C. array over the new jobs (PDF names differ from the existing ones: locus_zoom_<pheno>_<region>_<snp>.pdf for a
#    pheno that had no plot of this signal, so nothing is overwritten)
date '+%Y-%m-%d %H:%M:%S' > ${log_dir8}/array_start
ls ${plot_dir}locus_zoom_*.pdf | wc -l > ${log_dir8}/n_pdf_before      # expect 959 (current r2fix PDFs)
bsub -J "regional_allph[1-${n_new}]%50" -w "done(regional_allph_test)" \
    -M "${MEM}" -R "select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -G your_hpc_group -q normal \
    -o "${log_dir8}/regional_plot.%J.%I.out" -e "${log_dir8}/regional_plot.%J.%I.err" \
    "bash ${plot_scripts}/run_regional_plot_job.sh ${new_list} ${plot_dir}"

# D. checks after the array: n_new logs, none failed, PDFs = before + n_new (= 1857), 3 PDFs per signal
ls ${log_dir8}/regional_plot.*.*.out | wc -l                                       # = n_new
grep -L "Successfully completed" ${log_dir8}/regional_plot.*.*.out                 # expect nothing
cat ${log_dir8}/n_pdf_before; ls ${plot_dir}locus_zoom_*.pdf | wc -l               # before + n_new
ls ${plot_dir}locus_zoom_*.pdf | sed -E 's/.*locus_zoom_(ibd|cd|uc)_[0-9]+_[0-9]+_[0-9]+_//; s/(_coloc)?\.pdf$//' | sort | uniq -c | awk '{print $1}' | sort | uniq -c   # expect "<619> 3"
# PDFs stay on lustre (user 2026-12-02: no repo tar).
