#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -o /path/to/work/null_simulation/temp/log/
#$ -e /path/to/work/null_simulation/temp/log/
# One wrapper for all steps; pass STEP and resources at submission (see submit_test_s0g.sh, submit_chain.sh).
# R's own reference BLAS runs at ~1 GFLOP/s; system OpenBLAS 0.3.15 via LD_PRELOAD gives ~47 GFLOP/s
# on one thread (tested 2026-10-17, max relative difference 7e-15). One thread per slot.
export LD_PRELOAD=/usr/lib64/libopenblas.so.0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
S=/path/to/scripts/null_simulation
echo "[$(date '+%F %T')] STEP=$STEP task=${SGE_TASK_ID:-} host=$(hostname) BLAS=$(Rscript -e 'cat(sessionInfo()$BLAS)')"
case "$STEP" in
  g) Rscript $S/step0g_breal.R ;;
  a) Rscript $S/step0a_prep.R ;;
  1) Rscript $S/step1_xty.R ;;
  2) Rscript $S/step2_hdl.R ;;
  c) Rscript $S/step2c_hdl.R ;;
  *) echo "STEP must be g, a, 1, 2 or c"; exit 1 ;;
esac
rc=$?
echo "[$(date '+%F %T')] exit $rc"
exit $rc
