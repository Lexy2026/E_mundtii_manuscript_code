# Standalone extraction of six growth-curve plot types.
# Strain names are used consistently in the input data, analysis and plots.
# Analysis factor order and plot order are specified separately.

# ---- Load R packages ----
required_packages <- c("dplyr", "tidyr", "ggplot2", "broom",
                       "patchwork", "growthcurver", "randomForest", "caret",
                       "pdp", "ggnewscale", "scales")
missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, logical(1), quietly = TRUE
)]
if (length(missing_packages)) {
  stop("Missing R packages (no installation attempted): ",
       paste(missing_packages, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# ---- Input path and data reading ----
# Replace this placeholder with the path to your CSV file.
input_file <- "path/to/all_bacteria_pH.csv"
if (!file.exists(input_file)) stop("CSV not found: ", input_file)
data_original <- read.csv(input_file)
if (!all(c("species", "time") %in% names(data_original))) {
  stop("CSV must contain species and time columns.")
}

# ---- Data preprocessing ----
# Original read.csv() gives trailing unnamed CSV columns names starting with X.
data_cleaned <- data_original %>% select(-starts_with("X"))
measurement_columns <- setdiff(names(data_cleaned), c("species", "time"))
if (!length(measurement_columns) ||
    any(!grepl("^pH(5|6|7|8|9|10|11)_rep[0-9]+$", measurement_columns))) {
  stop("Measurement columns must follow pH5_rep1 ... pH11_repN.")
}
if (!all(vapply(data_cleaned[c("time", measurement_columns)], is.numeric, logical(1)))) {
  stop("Time and OD measurement columns must be numeric.")
}
ph_levels_ordered <- paste0("pH", 5:11)
# Keep original analysis order: changing it would also change RF sampling.
species_levels_ordered <- c("wp1", "lp1", "ms1", "em1", "efm1", "efa1", "ec1")
species_present <- unique(as.character(data_cleaned$species))
species_present <- species_present[!is.na(species_present) & species_present != ""]
if (!setequal(species_present, species_levels_ordered)) {
  stop("Expected exactly seven strains: wp1, lp1, ms1, em1, efm1, efa1, ec1.")
}
data_long_processed <- data_cleaned %>%
  pivot_longer(cols = -c(species, time), names_to = c("pH", "rep"),
               names_pattern = "(pH\\d+)_(rep\\d+)", values_to = "OD") %>%
  filter(!is.na(species) & species != "") %>%
  mutate(pH = factor(pH, levels = ph_levels_ordered),
         species = factor(species, levels = species_levels_ordered))
if (!setequal(as.character(unique(data_long_processed$pH)), ph_levels_ordered)) {
  stop("Expected pH5 through pH11.")
}

# ---- Strain order and palettes ----
species_plot_order <- c("em1", "ec1", "efa1", "efm1", "wp1", "lp1", "ms1")
final_species_colors <- c(
  "em1" = "#E78AC3", "wp1" = "#00BFC4", "lp1" = "#F8766D", "ms1" = "#669999",
  "efa1" = "#8DA0CB", "efm1" = "#FEE090", "ec1" = "#A6D854"
)
pH_colors <- c("pH5" = "#D73027", "pH6" = "#F46D43", "pH7" = "#FEE090",
               "pH8" = "#ABD9E9", "pH9" = "#74ADD1", "pH10" = "#4575B4",
               "pH11" = "#313695")

# ---- Growth parameter calculation ----
# One logistic fit per species x pH x replicate; downstream rules remain distinct.
# Source: lines 139-149, 1078-1092, 1646-1659 and 1802-1817.
growth_params_raw <- data_long_processed %>%
  group_by(species, pH, rep) %>%
  group_modify(~ {
    fit <- try(growthcurver::SummarizeGrowth(.x$time, .x$OD), silent = TRUE)
    if (inherits(fit, "try-error")) {
      return(tibble(k = NA_real_, r = NA_real_, auc_e = NA_real_,
                    t_mid = NA_real_, t_lag = NA_real_, sigma = NA_real_,
                    fit_failed = TRUE))
    }
    vals <- fit$vals
    # Same lag calculation as the raw RF data source; not used as an RF predictor.
    lag_value <- if (!is.na(vals$r) && vals$r > 0) vals$t_mid - 2 / vals$r else NA_real_
    tibble(k = vals$k, r = vals$r, auc_e = vals$auc_e,
           t_mid = vals$t_mid, t_lag = max(0, lag_value), sigma = vals$sigma,
           fit_failed = FALSE)
  }) %>% ungroup()
if (any(growth_params_raw$fit_failed)) {
  warning(sum(growth_params_raw$fit_failed),
          " logistic fits failed; their parameters are NA. Inspect growth_params_raw.")
}
growth_params <- growth_params_raw %>% select(species, pH, rep, k, r, auc_e)
growth_params_recalculated <- growth_params_raw %>% select(species, pH, rep, k, r, sigma)
MINIMUM_K_THRESHOLD <- 0.1
# Original clean subset is documented here but is NOT the source of these six plots.
growth_params_final_and_clean <- growth_params_raw %>% filter(k > MINIMUM_K_THRESHOLD)
# r panels and combined response: only r is corrected; k and all rows are retained.
growth_params_for_scatter <- growth_params_recalculated %>%
  mutate(r = if_else(is.na(k) | k < MINIMUM_K_THRESHOLD, 0, r))
# RF-specific subset: both r and k are corrected; remaining NA removed later.
growth_params_for_regression <- growth_params_raw %>%
  mutate(r = if_else(is.na(k) | k < MINIMUM_K_THRESHOLD, 0, r),
         k = if_else(is.na(k) | k < MINIMUM_K_THRESHOLD, 0, k))

# ---- Growth curves ----
# Source: data_summary_processed / final_plot, lines 97-135.
data_summary_processed <- data_long_processed %>%
  group_by(species, pH, time) %>%
  summarise(mean_OD = mean(OD, na.rm = TRUE),
            se_OD = sd(OD, na.rm = TRUE) / sqrt(n()), .groups = "drop")
# A plot-only facet variable uses the requested panel order.
growth_curves_data <- data_summary_processed %>%
  mutate(species_panel = factor(species, levels = species_plot_order))
growth_curves_plot <- ggplot(growth_curves_data, aes(time, mean_OD, color = pH)) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 1.2) +
  geom_point(size = 2, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_OD - se_OD, ymax = mean_OD + se_OD),
                width = 0.4, alpha = 0.6, linewidth = 0.8) +
  scale_color_manual(values = pH_colors, name = "pH Level") +
  scale_x_continuous(breaks = seq(0, max(data_summary_processed$time, na.rm = TRUE), 2)) +
  labs(title = "Smoothed Growth Curves of Different Bacteria",
       subtitle = "Displaying mean OD ± standard error", x = "Time (h)",
       y = expression(paste("Optical Density (OD"[600], ")"))) +
  theme_classic(base_size = 14) +
  facet_wrap(~ species_panel, scales = "free_y", ncol = 4) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 12),
        legend.position = "right", legend.title = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black", size = 10),
        strip.background = element_rect(fill = "grey90", color = "black"),
        strip.text = element_text(face = "bold", size = 12),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))
if (interactive()) print(growth_curves_plot)

# ---- Growth rate vs. pH ----
# Source: plot_single_species_r_perfect / final_combined_plot_r_perfect,
# lines 1670-1734. Statistical model and displayed smoother are separate.
global_y_range_r <- range(growth_params_for_scatter$r, na.rm = TRUE)
global_y_range_r_expanded <- c(min(0, global_y_range_r[1]), global_y_range_r[2] * 1.1)
growth_rate_panel_data <- growth_params_for_scatter %>%
  filter(!is.na(r)) %>% mutate(pH_numeric = as.numeric(sub("pH", "", pH)))
growth_rate_models <- setNames(lapply(species_plot_order, function(id) {
  lm(r ~ poly(pH_numeric, 2, raw = TRUE),
     data = filter(growth_rate_panel_data, species == id))
}), species_plot_order)
growth_rate_statistics <- bind_rows(lapply(names(growth_rate_models), function(id) {
  broom::glance(growth_rate_models[[id]]) %>% mutate(species = id, .before = 1)
}))
format_model_annotation <- function(model) {
  info <- broom::glance(model)
  paste(paste0("R[adj]^2 == ", round(info$adj.r.squared, 3)),
        ifelse(info$p.value < 0.001, "italic(p) < 0.001",
               paste0("italic(p) == ", round(info$p.value, 3))), sep = "~~~~")
}
growth_rate_panels <- lapply(species_plot_order, function(id) {
  ggplot(filter(growth_rate_panel_data, species == id), aes(pH_numeric, r)) +
    geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
                color = "#0072B2", fill = "#0072B2", alpha = 0.2) +
    geom_point(aes(color = pH), size = 3, alpha = 0.8) +
    annotate("text", x = 5, y = global_y_range_r_expanded[2] * 0.95,
             label = format_model_annotation(growth_rate_models[[id]]), parse = TRUE,
             hjust = 0, vjust = 1, size = 3.5) +
    scale_y_continuous(name = "Growth Rate (r)", limits = global_y_range_r_expanded,
                       oob = scales::squish) +
    scale_x_continuous(name = "pH Value", breaks = 5:11) +
    labs(title = id, color = "pH") +
    scale_color_manual(values = pH_colors) + theme_classic(base_size = 10) +
    theme(aspect.ratio = 1, plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none",
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))
})
growth_rate_vs_ph_plot <- wrap_plots(growth_rate_panels, ncol = 4) +
  plot_annotation(title = "pH-r Relationship across Different Bacterial Species (Corrected Data)",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold")))
if (interactive()) print(growth_rate_vs_ph_plot)

# ---- Carrying capacity vs. pH ----
# Source: plot_single_species_k_perfect / final_combined_plot_k_perfect,
# lines 801-897. No low-K correction or threshold filter is used here.
global_y_range_k <- range(growth_params$k, na.rm = TRUE)
# The original two-branch upper-limit calculation always gives 1.2.
global_y_range_k_expanded <- c(global_y_range_k[1] * 0.9, 1.2)
capacity_panel_data <- growth_params %>% filter(!is.na(k)) %>%
  mutate(pH_numeric = as.numeric(sub("pH", "", pH)))
capacity_models <- setNames(lapply(species_plot_order, function(id) {
  lm(k ~ poly(pH_numeric, 2, raw = TRUE),
     data = filter(capacity_panel_data, species == id))
}), species_plot_order)
capacity_statistics <- bind_rows(lapply(names(capacity_models), function(id) {
  broom::glance(capacity_models[[id]]) %>% mutate(species = id, .before = 1)
}))
capacity_panels <- lapply(species_plot_order, function(id) {
  ggplot(filter(capacity_panel_data, species == id), aes(pH_numeric, k)) +
    geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
                color = "#0072B2", fill = "#0072B2", alpha = 0.2) +
    geom_point(aes(color = pH), size = 3, alpha = 0.8) +
    annotate("text", x = 5, y = global_y_range_k_expanded[2] * 0.95,
             label = format_model_annotation(capacity_models[[id]]), parse = TRUE,
             hjust = 0, vjust = 1, size = 3.5) +
    scale_y_continuous(name = "Carrying Capacity (K)", limits = global_y_range_k_expanded,
                       oob = scales::squish) +
    scale_x_continuous(name = "pH Value", breaks = 5:11) +
    labs(title = id, color = "pH") +
    scale_color_manual(values = pH_colors) + theme_classic(base_size = 10) +
    theme(aspect.ratio = 1, plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none",
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))
})
# Original K layout uses three columns; retain the original proportions.
carrying_capacity_vs_ph_plot <- wrap_plots(capacity_panels, ncol = 3) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "pH-K Relationship across Different Bacterial Species (Unified Y-axis)",
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold")))
if (interactive()) print(carrying_capacity_vs_ph_plot)

# ---- Growth rate response to pH ----
# Source: final combined_regression_plot_polished, lines 1826-1918.
growth_response_data <- growth_params_for_scatter %>%
  mutate(pH_numeric = as.numeric(sub("pH", "", pH)))
growth_rate_response_plot <- ggplot(growth_response_data, aes(pH_numeric, r)) +
  geom_smooth(aes(color = species, fill = species), method = "loess", formula = y ~ x,
              se = TRUE, alpha = 0.1, linewidth = 1.1) +
  scale_color_manual(values = final_species_colors, name = "Species") +
  scale_fill_manual(values = final_species_colors, name = "Species") +
  ggnewscale::new_scale_fill() + ggnewscale::new_scale_color() +
  geom_point(aes(fill = pH, color = species), shape = 21, size = 3.5, stroke = 1.5) +
  scale_fill_manual(values = pH_colors, name = "pH Condition") +
  scale_color_manual(values = final_species_colors, name = "Species") +
  scale_x_continuous(name = "pH Value", breaks = 5:11) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(title = "Growth Rate Response to pH Across All Species",
       subtitle = "Lines and point outlines indicate species; point fills indicate pH condition",
       x = "pH Value", y = expression(paste("Growth Rate, ", italic("r"), " (h"^-1, ")"))) +
  theme_bw(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
        plot.subtitle = element_text(hjust = 0.5, size = 12),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black", size = 11),
        legend.position = "right", legend.title = element_text(face = "bold"),
        legend.box = "vertical", panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1))
if (interactive()) print(growth_rate_response_plot)

# ---- r-K strategy ----
# Source: species_strategy_summary, lines 905-946.
species_strategy_summary <- growth_params %>%
  filter(!is.na(r) & !is.na(k) & r > 0 & k > 0.05) %>%
  group_by(species) %>% summarise(avg_r = mean(r), avg_k = mean(k), .groups = "drop")
strategy_median_r <- median(species_strategy_summary$avg_r)
strategy_median_k <- median(species_strategy_summary$avg_k)
rk_strategy_plot <- ggplot(species_strategy_summary, aes(avg_r, avg_k)) +
  geom_vline(xintercept = strategy_median_r, linetype = "dashed", color = "grey70", linewidth = 0.8) +
  geom_hline(yintercept = strategy_median_k, linetype = "dashed", color = "grey70", linewidth = 0.8) +
  geom_point(aes(fill = species), shape = 21, size = 20, stroke = 1.2, color = "black") +
  geom_text(aes(label = species), size = 3.5,
            fontface = "bold", color = "white") +
  annotate("text", x = -Inf, y = Inf, label = "High K / Low r", hjust = -0.1,
           vjust = 1.5, size = 5, color = "#377EB8", fontface = "italic") +
  annotate("text", x = Inf, y = Inf, label = "High K / High r", hjust = 1.1,
           vjust = 1.5, size = 5, color = "#E41A1C", fontface = "italic") +
  annotate("text", x = -Inf, y = -Inf, label = "Low K / Low r", hjust = -0.1,
           vjust = -0.5, size = 5, color = "black", fontface = "italic") +
  annotate("text", x = Inf, y = -Inf, label = "Low K / High r", hjust = 1.1,
           vjust = -0.5, size = 5, color = "#FF7F00", fontface = "italic") +
  scale_fill_manual(values = final_species_colors) +
  scale_x_continuous(expand = expansion(mult = 0.1)) +
  scale_y_continuous(expand = expansion(mult = 0.1)) +
  labs(title = "Intrinsic Ecological Strategy of Each Bacterial Species",
       subtitle = "Based on average r and K values across viable pH conditions",
       x = "Average growth rate (r)", y = "Average carrying capacity (K)") +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, size = 20, face = "bold",
                                 margin = ggplot2::margin(b = 10)),
        plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray30",
                                    margin = ggplot2::margin(b = 15)),
        axis.title = element_text(face = "bold", size = 14),
        axis.text = element_text(color = "black", size = 12), legend.position = "none",
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))
if (interactive()) print(rk_strategy_plot)

# ---- Predicted growth rate by species ----
# Source: RF regression / pdp_species_plot, lines 1393-1427, 1465-1495.
regression_data <- growth_params_for_regression %>% select(species, pH, r) %>% na.omit()
set.seed(123)
train_indices <- caret::createDataPartition(regression_data$species, p = 0.75, list = FALSE)
train_data <- regression_data[train_indices, ]
test_data <- regression_data[-train_indices, ]
set.seed(123)
rf_regression_model <- randomForest::randomForest(r ~ ., data = train_data,
                                                  importance = TRUE, ntree = 500)
predictions <- predict(rf_regression_model, newdata = test_data)
# Original metric: squared Pearson correlation on the held-out test set.
r_squared <- cor(test_data$r, predictions)^2
message("Test-set Model R² = ", round(r_squared, 3))
# Explicit training data makes partial() independent of workspace lookup.
pdp_species_data <- pdp::partial(rf_regression_model, pred.var = "species", train = train_data)
predicted_growth_rate_species_plot <- ggplot(
  pdp_species_data, aes(x = reorder(species, yhat), y = yhat, fill = species)
) +
  geom_col(color = "black", width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = round(yhat, 2)), vjust = -0.5, size = 4, fontface = "bold") +
  scale_x_discrete() +
  scale_fill_manual(values = final_species_colors) +
  labs(title = "Partial Dependence of r on Species",
       subtitle = paste0("Model-inferred intrinsic growth potential (Model R² = ",
                         round(r_squared, 2), ")"),
       x = "Bacterial Species", y = "Predicted Growth Rate (r)") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + theme_bw(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30", face = "italic"),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
        axis.text.y = element_text(color = "black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1))
if (interactive()) print(predicted_growth_rate_species_plot)

# Six final objects remain available; no output files or graphics devices are created.
growth_plots <- list(
  "Growth curves" = growth_curves_plot,
  "Growth rate vs. pH" = growth_rate_vs_ph_plot,
  "Carrying capacity vs. pH" = carrying_capacity_vs_ph_plot,
  "Growth rate response to pH" = growth_rate_response_plot,
  "r-K strategy" = rk_strategy_plot,
  "Predicted growth rate by species" = predicted_growth_rate_species_plot
)
