# Project: HDL.2x2r

## Status
`HDL.2x2r()` implemented and installed into local HDL **v1.4.1** (latest as of 2026-03).
Local HDL updated from v1.4.0 → v1.4.1 (added HDL.L, HDL.C, `verbose` param in HDL.rg).

## Key files
- **Function**: `~/HDL/HDL/R/HDL.2x2r.R`
- **NAMESPACE**: `~/HDL/HDL/NAMESPACE` (added `export(HDL.2x2r)`)
- **Reference code**: `~/Project_research/methods_2x2r_code/scripts/` and `scripts_rho/`

## Design decisions
- Input: 4 HDL-format GWAS data frames (same format as `HDL.rg()`)
- 6 rG estimates via 6 `HDL.rg()` calls; cross-sample pairs use N0=0
- N0.11/N0.22 default NULL (resolves to min(N) at runtime, matching HDL.rg default)
- output.file passed as "" to each HDL.rg call (avoids file deletion conflict); 2x2r summary written separately
- Asymmetry test: z = Delta / sqrt(se12^2 + se21^2), assumes independence
- Causal direction: sign(Delta) vs sign(rG22 - rG11) — same sign → X->Y
- Notation: rG^X / rG^Y for same-trait cross-sample (NOT rho or omega)

## Terminology clarification
- rG^X = corr(b_X1, b_X2): same trait, different samples
- rG^Y = corr(b_Y1, b_Y2): same trait, different samples
- omega = simulation parameter (proportion), NOT used in the function
- rho = old name for rG^X or rG^Y in earlier code versions
