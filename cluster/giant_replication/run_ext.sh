#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -o /path/to/work/logs/
#$ -e /path/to/work/logs/
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 MALLOC_ARENA_MAX=2
. /etc/profile.d/modules.sh 2>/dev/null; module load R/4.5 2>/dev/null
command -v Rscript >/dev/null || { echo "no Rscript on $(hostname), rescheduling"; exit 99; }
E=/path/to/work/ext
echo "[$(date '+%F %T')] STEP=$STEP task=${SGE_TASK_ID:-} host=$(hostname)"
Rscript --vanilla $E/$STEP.R
