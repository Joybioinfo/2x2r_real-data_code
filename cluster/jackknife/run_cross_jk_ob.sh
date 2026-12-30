#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -o /path/to/work/temp/log_full/
#$ -e /path/to/work/temp/log_full/
# Full 22,155-pair extension (2026-10-17): same as run_cross_jk.sh (HDL.rg N0 = 0, jackknife.df) but with
# system OpenBLAS via LD_PRELOAD (R's reference BLAS ~1 GFLOP/s; OpenBLAS ~47 GFLOP/s on one thread).
# Each task runs CHUNK consecutive pairs from PAIRS; finished pairs are skipped (calc_cross_jk.R caches).
#   qsub -t 1-<ceil(n/CHUNK)> -tc 250 -v PAIRS=...,CHUNK=4 run_cross_jk_ob.sh
#$ -l h_rt=04:00:00
#$ -l s_vmem=8G,h_vmem=8G
export LD_PRELOAD=/usr/lib64/libopenblas.so.0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PAIRS=${PAIRS:?PAIRS required}
CHUNK=${CHUNK:-1}
first=$(( (SGE_TASK_ID - 1) * CHUNK + 1 )); last=$(( SGE_TASK_ID * CHUNK ))
sed -n "${first},${last}p" $PAIRS | while read t1 t2; do
  [ -z "$t1" ] && continue
  if [ -f /path/to/work/results/xrg_cov/$t1.$t2.rds ]; then echo "skip $t1 $t2"; continue; fi
  echo "[$(date '+%F %T')] pair $t1 $t2"
  trait1=$t1 trait2=$t2 Rscript /path/to/scripts/jackknife/calc_cross_jk.R < /dev/null || echo "FAILED $t1 $t2"
done
echo "[$(date '+%F %T')] task done"
