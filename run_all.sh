#!/bin/bash
# Runs every analysis and figure from the tables in data/ (less than a minute). Call from the repository root.
set -e
export LC_ALL=${LC_ALL:-en_US.UTF-8}   # figures contain non-ASCII characters
for s in 01_broader_scan 02_primary_analysis 03_onset_permutation 04_mr_comparison 05_giant_replication \
         fig2_effect_simulation fig3_genotype_simulation fig4_primary_onset_mr fig5_pairs_and_domains ed_fig1_broader_scan; do
  echo "== $s"; Rscript "R/$s.R"
done
