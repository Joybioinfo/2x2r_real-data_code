# ============================================================
# Setup and submission notes for corrected rG calculation
# ============================================================

# 1. Create directory structure on the cluster
mkdir -p ~/G3C/corrected_rG/scripts/
mkdir -p ~/G3C/corrected_rG/data/
mkdir -p ~/G3C/corrected_rG/results/rG_sametrait/
mkdir -p ~/G3C/corrected_rG/results/cross_rG/
mkdir -p ~/G3C/corrected_rG/temp/rG_sametrait/
mkdir -p ~/G3C/corrected_rG/temp/cross_rG/

# 2. Copy scripts to cluster (run locally)
# scp calc_rG_sametrait.R  user@cluster:~/G3C/corrected_rG/scripts/
# scp calc_cross_rG.R      user@cluster:~/G3C/corrected_rG/scripts/
# scp run_rG_sametrait*.sh user@cluster:~/G3C/corrected_rG/scripts/
# scp run_cross_rG*.sh     user@cluster:~/G3C/corrected_rG/scripts/

# 3. Copy input trait list files (reuse from original analysis)
cp ~/G3C/101423_real_rho/data/ukb_trait_code_211.txt  ~/G3C/corrected_rG/data/
cp ~/G3C/060523/data/ukb_trait_pairs_211.txt           ~/G3C/corrected_rG/data/

# 4. Set script directory and run test jobs first
cd ~/G3C/corrected_rG/scripts/

# Test (1 job each)
qsub -l mem_req=8G -l s_vmem=8G run_rG_sametrait_test.sh
qsub -l mem_req=8G -l s_vmem=8G run_cross_rG_test.sh

# 5. After confirming test output is correct, submit full jobs
qsub -l mem_req=8G -l s_vmem=8G run_rG_sametrait.sh   # 211 jobs
qsub -l mem_req=8G -l s_vmem=8G run_cross_rG.sh        # 22155 jobs (x2 HDL.rg each)

# ============================================================
# Notes:
# - rG_sametrait: 211 jobs x ~5 min each  = ~18 CPU hours
# - cross_rG    : 22155 jobs x ~10 min each = ~3692 CPU hours
#   (with -tc 300, wall-clock ~12 hours)
# - h_rt set to 04:00:00 for cross_rG (2 HDL.rg calls per job)
# ============================================================
