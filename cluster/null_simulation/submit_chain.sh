#!/bin/bash
# Full chain (run on the login node):
#   step0g (68 tasks x 8 subpieces) -> step0a -> step1 (136 tasks x 4 subpieces) -> pilot (S1, rep 1-2) -> step2 (100 tasks)
# Measured 2026-10-17: step0g ~22 min per subpiece (single-threaded X %*% B, 800 columns), maxvmem ~7.5G.
# All steps are resumable: existing outputs are skipped.
set -e
cd /path/to/scripts/null_simulation
mkdir -p /path/to/work/null_simulation/temp/log
qsub -N v01b_g  -v STEP=g -t 1-68  -tc 68  -l s_vmem=16G,h_vmem=16G -l h_rt=06:00:00 run_v01b.sh
qsub -N v01b_a  -hold_jid v01b_g  -v STEP=a -l s_vmem=32G,h_vmem=32G -l h_rt=03:00:00 run_v01b.sh
qsub -N v01b_s1 -hold_jid v01b_a  -v STEP=1 -t 1-136 -tc 136 -l s_vmem=24G,h_vmem=24G -l h_rt=06:00:00 run_v01b.sh
qsub -N v01b_pilot -hold_jid v01b_s1 -v STEP=2,SETTING=1,REPS=1,2 -l s_vmem=20G,h_vmem=20G -l h_rt=02:00:00 run_v01b.sh
qsub -N v01b_s2 -hold_jid v01b_pilot -v STEP=2 -t 1-100 -tc 100 -l s_vmem=20G,h_vmem=20G -l h_rt=08:00:00 run_v01b.sh
qstat
