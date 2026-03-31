#!/bin/bash
#$ -cwd -V

#$ -o ~/G3C/corrected_rG/temp/rG_sametrait/
#$ -e ~/G3C/corrected_rG/temp/rG_sametrait/

#$ -l h_rt=02:00:00
#$ -l h_vmem=8G

#$ -t 1-211
#$ -tc 100

module use /usr/local/package/modulefiles
module switch R/4.3.2
infile=$(sed -n -e "$SGE_TASK_ID p" ~/G3C/corrected_rG/data/ukb_trait_code_211.txt)
set -- $infile
export trait1=$1
Rscript ~/G3C/corrected_rG/scripts/calc_rG_sametrait.R
