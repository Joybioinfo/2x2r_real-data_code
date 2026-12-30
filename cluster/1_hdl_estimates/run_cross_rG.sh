#!/bin/bash
#$ -cwd -V

#$ -o ~/G3C/corrected_rG/temp/cross_rG/
#$ -e ~/G3C/corrected_rG/temp/cross_rG/

#$ -l h_rt=04:00:00
#$ -l h_vmem=8G

#$ -t 1-22155
#$ -tc 300

module use /usr/local/package/modulefiles
module switch R/4.3.2
infile=$(sed -n -e "$SGE_TASK_ID p" ~/G3C/corrected_rG/data/ukb_trait_pairs_211.txt)
set -- $infile
export trait1=$1
export trait2=$2
Rscript ~/G3C/corrected_rG/scripts/calc_cross_rG.R
