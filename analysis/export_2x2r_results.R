library(tidyverse)
library(readxl)

results_dir  <-
"/Users/zhengyi/Projects_research/2x2r_real-data_code/results_corrected/"
resource_dir <-
"/Users/zhengyi/Projects_research/1.1_G3C/G3C_realdata/10_xrG_realdata_analysis/resource/"

df_all     <- readRDS(file.path(results_dir, "full_2x2r.rds"))
trait_desc <- read_excel(file.path(resource_dir,
"ukbb_trait_description.xlsx"))[, c(1, 3, 4)] |>
    rename(trait_code = Phenotype_Code, name = Display_Name, stage =
Onset_stage)
code_to_name <- function(code) {
    nm <- trait_desc$name[trait_desc$trait_code == code]
    if (length(nm) == 0) as.character(code) else nm[1]
}

# QC Steps 1-3
qc1 <- abs(df_all$rG_11/df_all$rG_11_se) > 1.96 &
abs(df_all$rG_22/df_all$rG_22_se) > 1.96 &
        abs(df_all$rG_12/df_all$rG_12_se) > 1.96 &
abs(df_all$rG_21/df_all$rG_21_se) > 1.96
qc2 <- sign(df_all$rG_11) == sign(df_all$rG_22)
rg_lo <- pmin(df_all$rG_11, df_all$rG_22); rg_hi <- pmax(df_all$rG_11,
df_all$rG_22)
se_lo <- ifelse(df_all$rG_11 < df_all$rG_22, df_all$rG_11_se,
df_all$rG_22_se)
se_hi <- ifelse(df_all$rG_11 < df_all$rG_22, df_all$rG_22_se,
df_all$rG_11_se)
qc3   <- (df_all$rG_12 >= rg_lo - 1.96*(se_lo+df_all$rG_12_se)) &
        (df_all$rG_12 <= rg_hi + 1.96*(se_hi+df_all$rG_12_se)) &
        (df_all$rG_21 >= rg_lo - 1.96*(se_lo+df_all$rG_21_se)) &
        (df_all$rG_21 <= rg_hi + 1.96*(se_hi+df_all$rG_21_se))

df_base <- df_all[qc1 & qc2 & qc3 &
complete.cases(df_all[,c("rG_11","rG_22","rG_12","rG_21","rGX","rGY")]), ] |>
    mutate(
        exposure = if_else(direction == "X->Y", trait1, trait2),
        outcome  = if_else(direction == "X->Y", trait2, trait1),
        FDR_base = p.adjust(P_asym, method = "BH"),
        XrG_sig  = case_when(
            rGX > 0.8 & rGY > 0.8 & p.adjust(P_asym,"BH") < 0.05 ~ "rho",
            p.adjust(P_asym,"BH") < 0.05 ~ "Significant",
            TRUE ~ "Non-significant"
        )
    )

df_rho <- df_base |>
    filter(XrG_sig == "rho") |>
    mutate(exposure_name = map_chr(exposure, code_to_name),
            outcome_name  = map_chr(outcome,  code_to_name)) |>
    select(exposure_name, outcome_name, delta, P_asym, FDR_base) |>
    arrange(FDR_base)

write_csv(df_rho, file.path(results_dir, "rho_pairs_FDR05_rGXY08.csv"))
cat("Exported", nrow(df_rho), "pairs\n")