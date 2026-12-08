library(dplyr)
library(gt)

# 1. Run anova and extract values dynamically from your actual model objects
lrt <- anova(m1, bcr.model)

tbl_df <- tibble(
  Model = c("Full model (bcr.model)", "Reduced model (m1)"),
  k = c(lrt$npar[2], lrt$npar[1]),
  `Log-Likelihood` = c(lrt$logLik[2], lrt$logLik[1]),
  AIC = c(lrt$AIC[2], lrt$AIC[1]),
  dAIC = c(lrt$AIC[2] - min(lrt$AIC), lrt$AIC[1] - min(lrt$AIC)),
  Chisq = c(lrt$Chisq[2], NA),
  df = c(lrt$Df[2], NA),
  p = c(lrt$`Pr(>Chisq)`[2], NA)
)

# 2. Format as a publication-ready table
pub_table <- tbl_df |>
  gt() |>
  tab_header(
    title = md("Likelihood ratio test comparing GLMMs evaluating the effect of Bird Conservation Region (`bcr`) on `SoE`.")
  ) |>
  cols_label(
    k = md("*k*"),
    dAIC = md("&Delta;AIC"),
    Chisq = md("&chi;<sup>2</sup>"),
    p = md("*p*-value")
  ) |>
  fmt_number(columns = c(`Log-Likelihood`, AIC, dAIC), decimals = 0) |>
  fmt_number(columns = Chisq, decimals = 2) |>
  fmt(
    columns = p,
    fns = function(x) ifelse(is.na(x), "—", ifelse(x < 0.001, "< 0.001", sprintf("%.3f", x)))
  ) |>
  sub_missing(columns = c(Chisq, df), missing_text = "—") |>
  tab_source_note(
    source_note = md("*Notes:* *k* = number of estimated parameters; &Delta;AIC = difference in AIC relative to the best-supported model. Both models included random intercepts for `(1 | family)` and `(1 | family:species)`.")
  ) |>
  tab_options(
    table.border.top.width = px(2),
    table.border.bottom.width = px(2),
    column_labels.border.bottom.width = px(1.5),
    table_body.hlines.width = px(0) # Removes internal horizontal gridlines per journal style
  )

# Display table in RStudio Viewer
pub_table

# Optional: Export directly to Word (.docx) or HTML
 gtsave(pub_table, "Table1_Model_Comparison.docx")
 
 
 library(lme4)
 library(broom.mixed)
 library(dplyr)
 library(gt)
 
 # 1. Extract the last 3 fixed effects and exponentiate (log link -> ratio of means)
 gamma_table_data <- tidy(
   GHM.model,
   effects = "fixed",
   conf.int = TRUE
 ) %>%
   tail(3) %>%
   mutate(
     # Replace with your actual publication-ready predictor names
     term = c("GHM", "synanthrope", "GHM * Synanthrope"),
     # Combine lower and upper 95% CI into a single clean column
     ci = sprintf("[%.2f, %.2f]", conf.low, conf.high)
   ) %>%
   select(term, estimate, ci, p.value)
 
 # 2. Build the publication-quality table
 pub_table <- gamma_table_data %>%
   gt() %>%
   cols_label(
     term = "Fixed Effect",
     estimate = "β",
     ci = "95% CI",
     p.value = "p-value"
   ) %>%
   fmt_number(
     columns = estimate,
     decimals = 2
   ) %>%
   fmt(
     columns = p.value,
     fns = function(x) ifelse(x < 0.001, "< 0.001", sprintf("%.3f", x))
   ) %>%
   cols_align(
     align = "left",
     columns = term
   ) %>%
   cols_align(
     align = "center",
     columns = c(estimate, ci, p.value)
   ) %>%
   tab_header(
     title = "Fixed Effects for GHM Model"
   ) %>%
   tab_source_note(
     source_note = "Note: CI = confidence interval."
   ) %>%
   opt_table_font(font = "Arial") # Clean sans-serif font for Word/PowerPoint
 
 # Display the table
 pub_table
 
 # 3. Export for Word or PowerPoint (uncomment the one you need)
 # gtsave(pub_table, "gamma_fixed_effects.docx")
 # gtsave(pub_table, "gamma_fixed_effects.png", zoom = 3) # High-res for slides
 
