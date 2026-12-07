#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# Run one line of the regional-plot job list (step 64, section "ALL SIGNALS"; 2026-11-10).
# Usage: run_regional_plot_job.sh <job_list.tsv> <out_dir> [job]   (job defaults to $LSB_JOBINDEX)
# Signals with coloc panels are drawn with study = "from_map" (one QTL panel per coloc gene); the others GWAS only.
# 2026-11-23: passes the coloc QTL leads (job list column 10) and PP.H4 (column 8) as the 10th / 11th arguments of
#             draw_locus_zoom_plot.R. Column 11 (signal_has_coloc) is not used here.
set -euo pipefail

job_list=${1:?usage: run_regional_plot_job.sh <job_list.tsv> <out_dir> [job]}
out_dir=${2:?usage: run_regional_plot_job.sh <job_list.tsv> <out_dir> [job]}
job=${3:-${LSB_JOBINDEX:?no job index}}

rscript=/path/to/user/git/IIBDGC_GWAS/scripts/other/draw_locus_zoom_plot.R
qtl_path=/path/to/project
release=eur_tier_2

line=$(awk -F'\t' -v j="${job}" 'NR > 1 && $1 == j' "${job_list}")
[ -n "${line}" ] || { echo "job ${job} not in ${job_list}" >&2; exit 1; }
# tab is whitespace for read, so empty fields would merge: split on the unit separator instead
IFS=$'\x1f' read -r _job pheno region index_snp n_coloc genes datasets pp class leads _has_coloc <<< "$(printf '%s' "${line}" | tr '\t' '\037')"
echo "job ${job}: ${pheno} ${region} ${index_snp} (${class}); coloc genes: ${n_coloc} ${genes:-}"

mkdir -p "${out_dir}"
if [ "${n_coloc}" -gt 0 ]; then
    Rscript "${rscript}" "${pheno}" "${release}" "${region}" "${index_snp}" from_map "${datasets}" "${genes}" "${qtl_path}" "${out_dir}" "${leads:-}" "${pp:-}"
else
    Rscript "${rscript}" "${pheno}" "${release}" "${region}" "${index_snp}" "" "" "" "" "${out_dir}"
fi
