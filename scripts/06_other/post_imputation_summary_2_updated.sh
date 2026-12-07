#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# Author: https://orcid.org/0000-0002-7256-9752
#

# create summary plots and tables from imputation outputs

study=$1

MEM=2000

path_gwas=/path/to/ibdgwas/IIBDGC/
pathway_script=${path_gwas}scripts/

wrapper_script=${path_gwas}scripts/post_imputation_summary_2_updated_wrapper.sh
r_script=${path_gwas}scripts/post_imputation_summary_updated_2.R

bsub -J"postImp_${study}_${chr}" -q normal -G your_hpc_group -m "modern_hardware" -M${MEM} -R"select[mem>${MEM}] rusage[mem=${MEM}] span[hosts=1]" -o ${pathway_script}logs/post_imputation_summary_stdout_${study}_allchr -e ${pathway_script}logs/post_imputation_summary_stderr_${study}_allchr bash ${wrapper_script} ${study} ${r_script}  

exit $?