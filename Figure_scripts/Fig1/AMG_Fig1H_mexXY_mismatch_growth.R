# Figure 1H and Supplementary Figure S3B: growth of the mexXY guide series.
# Run from the repository root (the folder containing AMG_cleaned_Git.Rproj).
# Inputs in Figure_scripts/Fig1/input_AMG_Fig1H/:
#   data_2025_03_17_mexXYsil_TOB.xlsx    Plate-reader readings
#   2025_03_17_mexXYsil_TOB_samplesheet.xlsx    Well assignments
#   PAO1_mexXY_efficiency.xlsx    Predicted efficacy for each guide
# Outputs in Figure_scripts/Fig1/: Fig1H.pdf and FigS3_growth_curves.pdf.
# No other analysis script is needed to prepare the inputs.

library("xlsx")
library("readxl")
library('dplyr')
library(openxlsx)
library('readr')
library(tidyr)
library('ggplot2')
library('reshape2')
library(splitstackshape)
library(data.table)
library(tidyverse)
library("RColorBrewer")
library(colortools)
library(drc)
library(dr4pl)
library(splines)

library(conflicted)


conflicted::conflicts_prefer(purrr::discard)
conflicted::conflicts_prefer(dplyr::filter)


# Predict the fitted curve and its confidence interval.
predict_and_interval <- function(model, newdata) {
  # Predict response and confidence intervals
  pm <- predict(model, newdata = newdata, interval = "confidence")
  # Combine predictions and confidence intervals into a dataframe
  predictions <- data.frame(
    dose = newdata$dose,
    p = pm[, 1],
    pmin = pm[, 2],
    pmax = pm[, 3]
  )
  return(predictions)
}


# Match plate readings to the well assignments.
process_plate_data <- function(df, samples) {
  library(dplyr)
  library(data.table)

  ### Cleaning
  df <- df[, -1]  # Remove the first column
  df <- df[rowSums(is.na(df)) != ncol(df), ]  # Remove empty rows
  df <- df %>% discard(~all(is.na(.) | . == ""))  # Remove empty columns

  # Transpose the dataframe and clean well names
  df_t <- data.table::transpose(df, make.names = 1, keep.names = "well")
  df_t$well <- gsub(pattern = "Un[0-9]{4} [(]", replacement = "", x = df_t$well)
  df_t$well <- gsub(pattern = "Blank[0-9]{1} [(]", replacement = "", x = df_t$well)
  df_t$well <- gsub(pattern = "[)]", replacement = "", x = df_t$well)

  # Add sample data by joining with the 'samples' dataframe
  df_t <- dplyr::left_join(df_t, samples, by = "well")

  # Return the cleaned transposed dataframe
  return(df_t)
}


plot_plate_data <- function(df_t) {
  library(reshape2)
  library(ggplot2)

  # Convert to long form for plotting
  df_long <- reshape2::melt(data = df_t, id.vars = c("well", "strain", "conditions"), value.name = "OD")
  df_long <- dplyr::rename(df_long, time = variable)
  df_long$time <- as.numeric(as.character(df_long$time))
  df_long$time <- round(df_long$time, digits = 0) / 3600  # Convert time to hours

  # Extract row and column information from well names for facetting
  df_long$row <- substr(df_long$well, 1, 1)
  df_long$column <- substr(df_long$well, 2, 3)

  # Create the ggplot object
  plot_object <- ggplot(df_long, aes(x = time, y = OD)) +
    geom_rect(data = df_long, aes(fill = conditions), xmin = -Inf, xmax = Inf,
              ymin = -Inf, ymax = Inf, alpha = 1) +
    geom_line() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "top", legend.background = FALSE) +
    coord_cartesian(xlim = c(0, 22), ylim = c(0, 1.8)) +  # Showing time point range
    xlab("Time [h]") + ylab("OD 600nm") +
    facet_grid(row ~ column) +
    theme_linedraw()

  # Return the plot object
  return(plot_object)
}

process_and_subtract_blank <- function(df_t, to_discard) {
  library(dplyr)
  library(reshape2)

  # Blank subtraction
  df_t <- df_t[!(df_t$well %in% to_discard), ]  # Remove wells to discard
  df_t <- cbind(
    df_t[, c("well", "strain", "conditions")],
    df_t[, -which(names(df_t) %in% c("well", "strain", "conditions"))] -
      colMeans(df_t[df_t$conditions == "blank", ][, -which(names(df_t) %in% c("well", "strain", "conditions"))], na.rm = TRUE)
  )
  df_t <- df_t[df_t$conditions != "blank", ]  # Remove rows corresponding to blanks

  # Conversion to long form and time processing
  df_long <- reshape2::melt(data = df_t, id.vars = c("well", "strain", "conditions"), value.name = "OD")
  df_long <- dplyr::rename(df_long, time = variable)
  df_long$time <- as.numeric(as.character(df_long$time))
  df_long$time <- round(df_long$time, digits = 0) / 3600  # Convert time to hours

  # Return the processed long dataframe
  return(df_long)
}


# Estimate each well’s growth rate as the median slope of its smoothed OD curve.
calculate_max_growth_rate <- function(data) {
  spline_fit <- smooth.spline(data$time, data$OD, spar = 0.7)
  predicted <- predict(spline_fit, deriv = 1)

  max_growth_rate <- median(predicted$y)
  return(max_growth_rate)
}



# Read the plate measurements, well assignments and guide efficacy table.
figure_dir <- file.path("Figure_scripts", "Fig1")
input_dir <- file.path(figure_dir, "input_AMG_Fig1H")

df <- read_xlsx(path = file.path(input_dir, "data_2025_03_17_mexXYsil_TOB.xlsx"),
                skip = 9, col_names = TRUE)
samples <- read_xlsx(path = file.path(input_dir, "2025_03_17_mexXYsil_TOB_samplesheet.xlsx"),
                     col_names = TRUE)

# Use the same full-match guide ID in the analysis and the efficacy table.
samples$strain[samples$strain %in% "PAO1_mexXY-full"] <- "PAO1_mexXY_g4"

pred_eff <- read_xlsx(path = file.path(input_dir, "PAO1_mexXY_efficiency.xlsx"),
                      col_names = TRUE)
pred_eff <- pred_eff %>% dplyr::select(c("mis_name", "pred_efficacy")) %>% rename(strain=mis_name)

plot_name<-"PAO1 mexXY silencing, effect of TOB"

strain_title<-"PAO1"
order_on_plot<-c("mexXY_g4m1", "mexXY_g4m2", "mexXY_g4m3", "mexXY_g4m4", "mexXY_g4m5", "mexXY_g4")
order_conditions<-c("MH_0", "MH_TOB0.4", "MH_Rha0.1", "MH_Rha0.1_TOB0.4")

# Inspect the individual well curves before blank subtraction.
df_t <- process_plate_data(df, samples)
plot_plate_data(df_t)
# List any wells to exclude before summarizing the curves.
to_discard<-c("")
# Subtract the blanks and retain one row per well and time point.
df_long <- process_and_subtract_blank(df_t, to_discard)

df_merge<-df_long
df_merge$strain<-gsub("PAO1_", "", df_merge$strain)
df_merge$strain<-gsub("PA14_", "", df_merge$strain)

# Summarize replicate OD readings as mean ± SD at each time point.
df_sum<-df_merge %>% group_by(strain, conditions, time) %>%
  summarise(mean = mean(OD, na.rm = T),
            high = mean(OD, na.rm = T) + 1 * sd(OD, na.rm= T),
            low  = mean(OD, na.rm = T) - 1 * sd(OD, na.rm= T))
df_sum$guide<-gsub(".*_", "", df_sum$strain)
df_sum$strainname<-gsub("_.*", "", df_sum$strain)
df_sum$antibiotic<-gsub(".*_", "", df_sum$conditions)
df_sum$media<-gsub("_.*", "", df_sum$conditions)

cbbPalette <- c(brewer.pal(length(unique(df_sum$strain)), "Set1"))

# Calculate the expected combined-treatment curve for each guide.
expected_df_all <- data.frame()

# Define a small threshold for early-time baseline values
threshold <- 0.05


for (s in unique(df_sum$strain)) {
  # Subset data for the current strain
  strain_data <- df_sum %>% filter(strain == s)

  # Group data by time and calculate expected cumulative effect for each time point
  expected_df <- strain_data %>%
    group_by(time) %>%
    summarise(
      baseline_mean = mean(mean[conditions == order_conditions[1]]),
      antibiotic_mean = mean(mean[conditions == order_conditions[2]]),
      crispri_mean = mean(mean[conditions == order_conditions[3]]),
      combined_mean = mean(mean[conditions == order_conditions[4]]),
      .groups = "drop"
    ) %>%
    # Skip calculations if baseline_mean is below threshold
    mutate(
      r_antibiotic = ifelse(baseline_mean > threshold, pmin(1, 1 - (antibiotic_mean / baseline_mean)), 0),
      r_crispri = ifelse(baseline_mean > threshold, pmin(1, 1 - (crispri_mean / baseline_mean)), 0),

      # Calculate expected cumulative effect and ensure it remains within realistic bounds
      expected_mean = ifelse(baseline_mean > threshold,
                             baseline_mean * (1 - r_antibiotic) *(1 - r_crispri),
                             0),  # Set expected_mean to 0 if baseline_mean < threshold

      expected_mean = ifelse(expected_mean < 0, 0, expected_mean),  # Cap at 0 if negative
      expected_mean = ifelse(expected_mean > baseline_mean, baseline_mean, expected_mean),  # Cap at baseline if it exceeds baseline

      strain = s,
      conditions = "Expected Cumulative Effect"
    )

  # Append to the overall expected data frame
  expected_df_all <- rbind(expected_df_all, expected_df)
}


# Order the growth-curve panels by guide.
df_sum$strain <- factor(df_sum$strain, levels = order_on_plot)
expected_df_all$strain <- factor(expected_df_all$strain, levels = order_on_plot)

T_left <- 3
T_right <- 11

OD_lower <- 0.3
OD_higher <- 0.75

plot_object <- ggplot(df_sum, aes(x = time, y = mean, color = conditions, fill = conditions)) +
  # Add rectangle first so it's in the background
  geom_rect(aes(xmin = T_left, xmax = T_right, ymin = OD_lower, ymax = OD_higher),
            fill = NA, color = "grey50", linetype = "dashed", size = 0.6, inherit.aes = FALSE) +

  stat_summary(aes(group = conditions), fun = mean, geom = "line") +
  scale_colour_manual(values = cbbPalette) +
  scale_fill_manual(values = cbbPalette) +
  geom_ribbon(aes(x = time, ymax = high, ymin = low), alpha = 0.2) +
  geom_line(data = expected_df_all, aes(x = time, y = expected_mean, linetype = "Expected Cumulative Effect", group = strain),
            color = "black", size = 1, inherit.aes = FALSE) +
  scale_linetype_manual(values = c("Expected Cumulative Effect" = "dashed"),
                        name = "Legend") +
  guides(color = guide_legend(override.aes = list(linetype = "solid")),
         linetype = guide_legend(override.aes = list(color = "black"))) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        legend.position = "top",
        legend.background = element_blank()) +
  coord_cartesian(xlim = c(0, 18), ylim = c(0, 1.8)) +
  xlab("Time [h]") +
  ylab("OD 600nm") +
  facet_wrap(. ~ strain, ncol = 6) +
  theme_linedraw() +
  ggtitle(label = strain_title)

print(plot_object)


# Save the six growth-curve panels for Supplementary Figure S3B.
ggsave(filename = file.path(figure_dir, "FigS3_growth_curves.pdf"),
       plot = plot_object, device = grDevices::cairo_pdf,
       width = 1100/96, height = 240/96, units = "in")


# Estimate per-well growth rates inside the window shown on the curves.

df_merge<-df_merge %>% filter(time<T_right & time>T_left ) %>% filter(OD<OD_higher & OD>OD_lower)


# Calculate the median slope separately for each well.
growth_rates <- df_merge %>%
  group_by(well, strain, conditions) %>%
  summarise(max_growth_rate = calculate_max_growth_rate(cur_data()), .groups = "drop")

# Summarize replicate growth rates for each guide and condition.
growth_rates_summary <- growth_rates %>%
  group_by(strain, conditions) %>%
  summarise(
    mean_growth_rate = mean(max_growth_rate),
    sd_growth_rate = sd(max_growth_rate),
    .groups = "drop"
  )

# Calculate the expected combined-treatment rates from the single treatments.

predicted_effects <- growth_rates_summary %>%
  dplyr::select(strain, conditions, mean_growth_rate) %>%  # Keep only relevant columns
  pivot_wider(
    names_from = conditions,
    values_from = mean_growth_rate,
    names_prefix = "mu_"
  ) %>%
  filter(!is.na(mu_MH_0) & !is.na(mu_MH_Rha0.1) & !is.na(mu_MH_TOB0.4)) %>%  # Ensure no missing values
  mutate(
    r_antibiotic = 1 - (mu_MH_TOB0.4 / mu_MH_0),
    r_CRISPRi = 1 - (mu_MH_Rha0.1 / mu_MH_0),
    multiplicative_effect = mu_MH_0 * (1 - r_antibiotic) * (1 - r_CRISPRi),
    additive_effect = mu_MH_0 - (mu_MH_0 * r_antibiotic + mu_MH_0 * r_CRISPRi)
  )

# Use the same guide and condition order in the plots.
growth_rates_summary <- growth_rates_summary %>%
  mutate(strain = factor(strain, levels = order_on_plot)) %>%
  mutate(conditions = factor(conditions, levels = order_conditions))

predicted_effects <- predicted_effects %>%
  mutate(strain = factor(strain, levels = order_on_plot))

growth_rates <- growth_rates %>%
  mutate(conditions = factor(conditions, levels = order_conditions))

# Define the labels for the expected effects.
legend_df <- data.frame(
  effect = c("Multiplicative Effect", "Additive Effect"),
  y = c(mean(predicted_effects$multiplicative_effect), mean(predicted_effects$additive_effect)),
  x = 0.5,
  xend = 4.5
)


# Compare individual combined-treatment rates with the expected rate for each guide.
t_test_results <- growth_rates %>%
  filter(conditions == order_conditions[4]) %>%  # Filter for combined treatment condition
  group_by(strain) %>%
  summarise(
    p_value = if (n() > 1) {  # Ensure there are enough replicates
      t.test(max_growth_rate,
             mu = predicted_effects$multiplicative_effect[predicted_effects$strain == unique(strain)])$p.value
    } else {
      NA  # Not enough data for t-test
    },
    mean_observed = mean(max_growth_rate),
    mean_predicted = predicted_effects$multiplicative_effect[predicted_effects$strain == unique(strain)]
  )
# Keep two-sided p-values. Mark significance only when mean growth is below (for this plot only)
# the multiplicative expectation; 'ns' indicates no significant reduction.
t_test_results <- t_test_results %>%
  mutate(
    significance_label = case_when(
      mean_observed >= mean_predicted ~ "ns",
      p_value < 0.001 ~ paste0("***\n(p = ", signif(p_value, 3), ")"),
      p_value < 0.01  ~ paste0("**\n(p = ", signif(p_value, 3), ")"),
      p_value < 0.05  ~ paste0("*\n(p = ", signif(p_value, 3), ")"),
      TRUE            ~ paste0("ns\n(p = ", signif(p_value, 3), ")")
    )
  )

# Plot with significance labels including p-values
ggplot(growth_rates_summary, aes(x = conditions, y = mean_growth_rate)) +
  geom_bar(aes(fill = conditions), stat = "identity", position = "dodge", color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean_growth_rate - sd_growth_rate, ymax = mean_growth_rate + sd_growth_rate),
                width = 0.2, position = position_dodge(0.7)) +
  geom_jitter(data = growth_rates, aes(x = conditions, y = max_growth_rate),
              width = 0.2, size = 2, alpha = 0.8, color = "black") +
  geom_segment(data = predicted_effects, aes(
    x = 0.5, xend = 4.5, y = multiplicative_effect, yend = multiplicative_effect, linetype = "Multiplicative Effect"
  ), color = "blue", size = 1) +
  geom_segment(data = predicted_effects, aes(
    x = 0.5, xend = 4.5, y = additive_effect, yend = additive_effect, linetype = "Additive Effect"
  ), color = "red", size = 1) +
  geom_text(data = t_test_results, aes(
    x = 4, y = mean_observed + 0.05, label = significance_label
  ), size = 3, color = "black", hjust = 0.5) +
  facet_wrap(~ factor(strain), ncol = 6) +
  labs(x = "Conditions", y = "Maximum Growth Rate (μ)",
       title = plot_name,
       linetype = "Predicted Effect Type") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "right"
  ) +
  scale_fill_manual(values = c(MH_0 = "#264653", MH_TOB0.4 = "#f4a261", MH_Rha0.1 = "#2a9d8f", MH_Rha0.1_TOB0.4 = "#e76f51"))


# Plot growth rates against predicted guide efficacy.
# Summarize the replicate rates for the efficacy plot.
growth_rates_summary <- growth_rates %>%
  group_by(strain, conditions) %>%
  summarise(
    sd = sd(max_growth_rate, na.rm = TRUE),
    max_growth_rate = mean(max_growth_rate, na.rm = TRUE),
    .groups = "drop"
  )

# Join with predicted efficacy data
growth_pred_mean <- left_join(growth_rates_summary, pred_eff, "strain")

growth_pred_mean <- na.omit(growth_pred_mean)

growth_pred_raw <- left_join(growth_rates, pred_eff, "strain")

growth_pred_raw <- na.omit(growth_pred_raw)
growth_pred_raw$curveid <- as.integer(factor(growth_pred_raw$conditions))

# Fit a log-logistic curve to the growth rates in each condition.
library(drc)
model_list <- by(growth_pred_raw, growth_pred_raw$conditions, function(sub_df) {
  drm(max_growth_rate ~ pred_efficacy, data = sub_df, fct = LL.4())
})

# Evaluate the fitted curves across the efficacy range.
model_data <- data.frame(dose = seq(from = 0.2, to = 1, by = 0.01))

# Apply the prediction function to each model
predicted_data <- lapply(model_list, function(model) {
  predict_and_interval(model, model_data)
})

# Combine predictions for all curves into a single dataframe
predicted_df <- do.call(rbind, predicted_data)
predicted_df$conditions <- gsub("\\.\\d+$", "", rownames(predicted_df))

# Extract baseline, antibiotic-only, and CRISPRi-only fits
baseline_fit <- predicted_df %>% filter(conditions == order_conditions[1]) %>% dplyr::select(dose, p) %>% rename(OD_MH_0 = p)
antibiotic_fit <- predicted_df %>% filter(conditions == order_conditions[2]) %>% dplyr::select(dose, p) %>% rename(OD_antibiotic = p)
crispri_fit <- predicted_df %>% filter(conditions == order_conditions[3]) %>% dplyr::select(dose, p) %>% rename(OD_CRISPRi = p)

# Join fits to calculate multiplicative and additive effects
fitted_effects <- baseline_fit %>%
  inner_join(antibiotic_fit, by = "dose") %>%
  inner_join(crispri_fit, by = "dose") %>%
  mutate(
    r_antibiotic = 1 - (OD_antibiotic / OD_MH_0),
    r_CRISPRi = 1 - (OD_CRISPRi / OD_MH_0),
    OD_multiplicative = OD_MH_0 * (1 - r_antibiotic) * (1 - r_CRISPRi),
    OD_additive = OD_MH_0 - (OD_MH_0 * r_antibiotic + OD_MH_0 * r_CRISPRi)
  )

# Reshape data for plotting
fitted_effects_long <- fitted_effects %>%
  pivot_longer(cols = c("OD_multiplicative", "OD_additive"), names_to = "effect", values_to = "OD")


# Compare individual combined-treatment rates with the expected rate for each guide.
t_test_results <- growth_rates %>%
  filter(conditions == order_conditions[4]) %>%  # Filter for combined treatment condition
  group_by(strain) %>%
  summarise(
    p_value = if (n() > 1) {  # Ensure there are enough replicates
      t.test(max_growth_rate,
             mu = predicted_effects$multiplicative_effect[predicted_effects$strain == unique(strain)])$p.value
    } else {
      NA  # Not enough data for t-test
    },
    mean_observed = mean(max_growth_rate),
    mean_predicted = predicted_effects$multiplicative_effect[predicted_effects$strain == unique(strain)],
    .groups = "drop"
  )

# Apply the same rule to the Fig. 1H labels.
t_test_results <- t_test_results %>%
  mutate(
    significance_label = case_when(
      mean_observed >= mean_predicted ~ "ns",
      p_value < 0.0001 ~ paste0("***\n(p = ", signif(p_value, 3), ")"),
      p_value < 0.001  ~ paste0("**\n(p = ", signif(p_value, 3), ")"),
      p_value < 0.05  ~ paste0("*\n(p = ", signif(p_value, 3), ")"),
      TRUE            ~ paste0("ns\n(p = ", signif(p_value, 3), ")")
    )
  )


# Extract predicted efficiency and y position for combined treatment
t_test_results <- t_test_results %>%
  left_join(growth_pred_mean %>% filter(conditions == order_conditions[4]) %>%
              dplyr::select(strain, pred_efficacy, max_growth_rate), by = "strain") %>%
  mutate(
    x_position = pred_efficacy,            # Use predicted efficacy as x position
    y_position = max_growth_rate - 0.01     # Place the label below the observed combined-treatment mean.
  )

# Draw the final efficacy panel with significance labels.
plot_object <- ggplot(growth_pred_mean, aes(x = pred_efficacy, y = max_growth_rate, color = conditions)) +
  geom_point() +
  geom_errorbar(aes(ymin = max_growth_rate - sd, ymax = max_growth_rate + sd), width = 0.02) +
  geom_line(data = predicted_df, aes(x = dose, y = p, group = conditions, color = conditions)) +
  geom_line(data = fitted_effects_long, aes(x = dose, y = OD, linetype = effect), color = "black") +  # Add fitted trend lines
  geom_text(data = t_test_results, aes(x = x_position, y = y_position, label = significance_label),
            size = 2.8, hjust = 0.5, angle = 0, inherit.aes = FALSE) +
  labs(x = "Predicted efficacy", y = "Median Growth Rate", title = plot_name, linetype = "Effect Type") +
  scale_y_continuous(limits = c(-0.05, 0.3), breaks = seq(0, 0.30, by = 0.1)) +
  theme_bw() +
  scale_colour_manual(values = c(MH_0 = "#264653", MH_TOB0.4 = "#f4a261", MH_Rha0.1 = "#2a9d8f", MH_Rha0.1_TOB0.4 = "#e76f51")) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "right"
  )+
  coord_cartesian(clip = "off")  # Prevent clipping of text


print(plot_object)

# Save the growth rate versus guide efficacy panel for Figure 1H.
ggsave(filename = file.path(figure_dir, "Fig1H.pdf"),
       plot = plot_object, device = grDevices::cairo_pdf,
       width = 7.5, height = 5, units = "in")
