pacman::p_load(
  readxl, tidyverse, broom, lm.beta, openxlsx
)

# -----------------------------
# 1. Load data
# -----------------------------
m1 <- read_excel("database_dFC_def_20250410.xlsx")

# -----------------------------
# 2. Define predictor families
# -----------------------------
pred_local <- c(
  "nfl_lc_neg_insula",
  "nfl_lc_neg_cing_midd",
  "bburden_lc_neg_inf_front",
  "apoe_lc_nocarriers_inf_front"
)

pred_distant <- c(
  "nfl_dc_pos_thalamus",
  "nfl_dc_pos_supramar",
  "nfl_dc_pos_sup_mot_area",
  "nfl_dc_pos_putamen",
  "nfl_dc_pos_precuneus",
  "apoe_dc_carriers_sup_motor",
  "apoe_dc_carriers_insula_ant",
  "apoe_dc_carriers_front_inf_oper"
)

pred_all <- c(pred_local, pred_distant)

# -----------------------------
# 3. Define cognitive outcomes
# Replace these with the exact names if needed
# -----------------------------
cog_outcomes <- c(
  "comp_ex_func_mean_z",
  "episodic_mem_mean_z",
  "processing_speed_mean_z",
  "working_mem_mean_z",
  "attentional_control_mean_z",
  "visuospatial_mean_z"
)
    

# If your actual 6 variables are different, replace them above.
# If you prefer to keep the original positions temporarily:
# cog_outcomes <- names(m1)[48:53]

# -----------------------------
# 4. Run models
# -----------------------------
Resultado.m1 <- data.frame()

for (y in cog_outcomes) {
  for (x in pred_all) {
    
    df <- m1 %>%
      dplyr::select(all_of(c(y, x))) %>%
      drop_na()
    
    if (nrow(df) < 10) next
    
    fit <- lm(as.formula(paste(y, "~", x)), data = df)
    
    beta_value <- tryCatch(
      lm.beta(fit)$standardized.coefficients[2],
      error = function(e) NA
    )
    
    fit_sum <- summary(fit)
    ci <- confint(fit)
    
    tmp <- data.frame(
      outcome   = y,
      predictor = x,
      family    = ifelse(grepl("_lc_", x), "local", "distant"),
      beta_std  = beta_value,
      estimate  = fit_sum$coefficients[2, "Estimate"],
      std_error = fit_sum$coefficients[2, "Std. Error"],
      statistic = fit_sum$coefficients[2, "t value"],
      p.value   = fit_sum$coefficients[2, "Pr(>|t|)"],
      ci_low    = ci[2, 1],
      ci_high   = ci[2, 2],
      n         = nrow(df)
    )
    
    Resultado.m1 <- bind_rows(Resultado.m1, tmp)
  }
}

# -----------------------------
# 5. FDR correction within family
# -----------------------------
Resultado.m1 <- Resultado.m1 %>%
  group_by(family) %>%
  mutate(
    p.fdr = p.adjust(p.value, method = "fdr"),
    sig_fdr = ifelse(p.fdr < 0.05, "yes", "no")
  ) %>%
  ungroup()

# -----------------------------
# 6. Round numeric columns
# -----------------------------
Resultado.m1 <- Resultado.m1 %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

# -----------------------------
# 7. Export results
# -----------------------------
write.xlsx(Resultado.m1, "table3_cognition_FDR_local_vs_distant_20260305.xlsx")
