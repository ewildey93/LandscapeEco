library(dplyr)
library(gt)
library(ggplot2)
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
    title = md("**Table 1** Likelihood ratio test comparing GLMMs evaluating the effect of Bird Conservation Region (`bcr`) on `SoE`.")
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
     term = c("GHM", "Synanthrope", "GHM * Synanthrope"),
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
     title = md("**Table 2** Fixed Effects for GHM Model")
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
 
 
 
 # 1. Your named vector of RMSE values
 rmse_vec <- c(
   "Bird\nConservation\nRegion" = 6969.148,
   "Global\nHuman\nModification" = 7144.796,
   "Minimum\nTemperature" = 7104.076,
   "Aggregation\nIndex" = 7114.520,
   "Global" = 7084.962
 )
 
 # 2. Clean names, sort lowest-to-highest RMSE, and compute differences
 rmse_df <- tibble(
   Model = str_replace_all(names(rmse_vec), "\n", " "),
   RMSE = as.numeric(rmse_vec)
 ) |>
   arrange(RMSE) |>
   mutate(
     dRMSE = RMSE - min(RMSE)
   )
 
 # 3. Build the publication-ready table
 rmse_table <- rmse_df |>
   gt() |>
   tab_header(
     title = md("RMSE across candidate models evaluating drivers of `SoE`.")
   ) |>
   cols_label(
     dRMSE = md("&Delta;RMSE")
   ) |>
   fmt_number(columns = RMSE, decimals = 2) |>
   fmt(
     columns = dRMSE,
     fns = function(x) ifelse(x == 0, "0.00", sprintf("+%.2f", x))
   ) |>
   tab_style(
     style = cell_text(weight = "bold"),
     locations = cells_body(rows = 1)
   )|>
   tab_options(
     table.border.top.width = px(2),
     table.border.bottom.width = px(2),
     column_labels.border.bottom.width = px(1.5),
     table_body.hlines.width = px(0)
   )

 rmse_table 
 
 library(ebirdst)
 library(geodata)
 library(sf)
 library(dplyr)
 
 library(rnaturalearth)
 
 # 1. Load 1:50m Natural Earth countries and filter for US & Canada
 na_countries <- ne_countries(scale = 50, country = c("United States of America", "Canada", "Mexico"), returnclass = "sf")
 
 na_mainland <- na_countries %>%
   st_cast("POLYGON") %>%
   mutate(area = st_area(.)) %>%
   group_by(admin) %>%
   slice_max(area, n = 1) %>% # Keeps only the largest polygon per country
   ungroup() %>%
   st_transform(st_crs(treswarange))
 # Quick plot check
 plot(st_geometry(na_mainland))
 set_ebirdst_access_key("9630c184-74db-4be6-ba63-fcdbf71600da")
 ebirdst_download_status(species = "carwre", download_ranges = TRUE, download_abundance = FALSE)
 carwrerange <- load_ranges(species = "carwre", resolution = "9km", smoothed = TRUE)
 plot(carwrerange)
 ebirdst_download_status(species = "treswa", download_ranges = TRUE, download_abundance = FALSE)
 treswarange <- load_ranges(species = "treswa", resolution = "9km", smoothed = TRUE)
 treswarange <- treswarange%>%filter(season=="breeding")
 treswarange
 birdranges <- rbind(carwrerange, treswarange)
 
 ggplot() +
   geom_sf(data=birdranges, aes(fill=common_name)) +
   geom_sf(data=na_mainland, fill=NA) +
   labs(fill = "Bird Species") +
   scale_color_brewer(palette="Set2") +
   theme_void() +
   theme(
     panel.background = element_blank(),
     legend.title = element_text(size = 28, face = "bold"),
     legend.text = element_text(size = 22),
     # Size of the colored boxes/symbols in the legend
     legend.key.size = unit(2, "cm") 
   ) 
   
 ggsave(filename = "./Final_Project/BirdRanges.tiff",
        device = "tiff", # tiff or pdf for saving publication-quality figures
        width = 14, # define the width of the plot in your units of choice
        height = 12, # define the height of the plot in your units of choice
        units = "in", # define your units of choice ("in" stands for inches)
        bg="white",
        dpi = 400)
