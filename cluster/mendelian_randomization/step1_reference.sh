#!/bin/bash
#$ -N xrg_ref
#$ -cwd
#$ -l h_vmem=8G
#$ -l h_rt=01:00:00
#$ -t 1-22
#$ -o /path/to/work/logs/
#$ -e /path/to/work/logs/
c=$SGE_TASK_ID
R=/path/to/ukb_10k_reference/ukbb_chr${c}_10000_random_unrelated_white_british
O=/path/to/work/mr/ref
plink --bfile $R --extract $O/hdl_snps.txt --make-bed --freq --memory 6000 --out $O/ref10k_chr${c}
