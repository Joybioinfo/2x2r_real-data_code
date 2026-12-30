# 2x2r: reciprocal cross-sex genetic correlations in UK Biobank

Code and summary-level data for the main figures, Extended Data figure and Supplementary Data 1 of the 2x2r manuscript.
For two traits X and Y and two cohorts (1, males; 2, females) the method compares the reciprocal correlations
r12 (X in males, Y in females) and r21 (X in females, Y in males): Δ = r12 − r21.
Estimates come from the [HDL](https://github.com/zhenin/HDL) software.

## Run

```bash
./run_all.sh
```

Run from the repository root; it takes less than a minute. Tables are written to `results/` and figures to `figures/`.
R packages: dplyr, tidyr, ggplot2, patchwork, scales, data.table, ggrepel, and ggsankey (`remotes::install_github("davidsjoberg/ggsankey")`).

## Where each result comes from

Run the numbered scripts in order; the figure scripts read their output.

| Result | Script | Expected |
|---|---|---|
| Broader scan | `R/01_broader_scan.R` | 21,911 pairs, 1,567 with q < 0.05; 1,029 fit one one-sided template, 517 neither, 21 both |
| Primary analysis, Supplementary Data 1 | `R/02_primary_analysis.R` | 7,209 pairs, 587 with q < 0.05 (584 without the repeated entry) |
| Onset groups | `R/03_onset_permutation.R` | 166 of 1,590 and 421 of 5,619 pairs; permutation P = 0.093, 0.007 and 0.0015 |
| Comparison with two-sample MR | `R/04_mr_comparison.R` | 7,098 directed tests, OR 2.3 (95% CI 1.5–3.5) |
| GIANT replication | `R/05_giant_replication.R` | 6 of 6 significant pairs in the same direction, 5 with P < 0.05 |
| Fig. 2c | `R/fig2_effect_simulation.R` | |
| Fig. 3b–e | `R/fig3_genotype_simulation.R` | |
| Fig. 4 | `R/fig4_primary_onset_mr.R` | |
| Fig. 5 | `R/fig5_pairs_and_domains.R` | |
| Extended Data Fig. 1 | `R/ed_fig1_broader_scan.R` | |

Fig. 1, Fig. 2a,b and Fig. 3a are schematics and have no code.

## Method in brief

1. HDL estimates the four cross-trait correlations and the two same-trait cross-sex correlations for 22,155 pairs of 211 trait entries. Male and female samples do not overlap (`N0 = 0`).
2. The errors of r12 and r21 are correlated because the pairs share linkage disequilibrium blocks. The correlation ρ is estimated by a paired block jackknife (61 blocks) and shrunk towards its mean in the broader scan. Var(Δ) = SE12² + SE21² − 2ρ·SE12·SE21.
3. P values are two-sided Wald tests, adjusted by Benjamini–Hochberg within each scan.
4. Pairs are ordered so that Δ and r22 − r11 have the same sign. The first trait has the smaller absolute mixed-component contribution. The order is not evidence of a causal direction.

`COPD_EXCL` and `ILD_DIFF_DG` have identical summary statistics. `ILD_DIFF_DG` is therefore absent from the broader scan, and its 101 pairs in the primary analysis use ρ = 0.

## Data

All files hold estimates per trait, per trait pair or per simulation replicate. There are no individual-level data.

| File in `data/` | Content |
|---|---|
| `hdl_estimates_22155_pairs.csv.gz` | HDL estimates and standard errors; `rGX`, `rGY` are the same-trait cross-sex correlations |
| `paired_jackknife_21945_pairs.csv.gz` | r12, r21, jackknife standard errors, their covariance and error correlation |
| `joint_template_tests.csv` | Wald tests of the two one-sided templates, pairs with q < 0.2 |
| `traits.csv` | Trait codes, names, onset group and domain (domain only for traits that needed one) |
| `fig5a_pairs.csv` | The 24 illustrative pairs, in plotting order |
| `mr_ivw_cross_sex.csv.gz` | Inverse-variance weighted MR, both directions and both cross-sex designs |
| `giant_ldsc_10_pairs.csv`, `giant_hdl_10_pairs.csv` | Estimates in GIANT with LD score regression and with HDL |
| `null_simulation_replicates.csv` | Genotype-level simulations with true Δ = 0 (S4: non-zero, not used) |
| `genotype_simulation_pairs.csv` | Fig. 3b,c: pairs of simulated cohorts; `direct_rg`, direct-effect correlation; `gamma`, effect of X on Y |
| `genotype_simulation_sweeps.csv` | Fig. 3d,e |

## Cluster scripts

`cluster/` documents how the tables in `data/` were computed: HDL estimates, jackknife, null simulation, Mendelian randomization and GIANT.
They need GWAS summary statistics, LD references or UK Biobank genotypes, which are not included; replace the `/path/to/...` placeholders.
Sex-stratified GWAS summary statistics are available from the [Neale Lab](https://www.nealelab.is/uk-biobank).
