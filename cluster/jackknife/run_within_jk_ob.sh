#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -o /path/to/work/temp/log_within/
#$ -e /path/to/work/temp/log_within/
#$ -l h_rt=04:00:00
#$ -l s_vmem=8G,h_vmem=8G
# Within-sex rG with jackknife (calc_within_jk.R) for CHUNK consecutive pairs of PAIRS; OpenBLAS via LD_PRELOAD.
export LD_PRELOAD=/usr/lib64/libopenblas.so.0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PAIRS=${PAIRS:?PAIRS required}; CHUNK=${CHUNK:-1}
first=$(( (SGE_TASK_ID - 1) * CHUNK + 1 )); last=$(( SGE_TASK_ID * CHUNK ))
R=/path/to/work/results/raw_jk_within
sed -n "${first},${last}p" $PAIRS | while read t1 t2; do
  [ -z "$t1" ] && continue
  if [ -f $R/$t1.male.$t2.male.rds ] && [ -f $R/$t1.female.$t2.female.rds ]; then echo "skip $t1 $t2"; continue; fi
  echo "[$(date '+%F %T')] pair $t1 $t2"
  trait1=$t1 trait2=$t2 Rscript /path/to/scripts/jackknife/calc_within_jk.R < /dev/null || echo "FAILED $t1 $t2"
done
echo "[$(date '+%F %T')] task done"
