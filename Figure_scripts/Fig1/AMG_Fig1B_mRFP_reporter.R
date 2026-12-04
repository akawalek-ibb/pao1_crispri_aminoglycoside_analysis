# Figure 1B: quantify mRFP reporter repression using the Plate 9 data.
# Run from the repository root (the folder containing AMG_cleaned_Git.Rproj).
# Inputs: paired absorbance/fluorescence workbooks and the sample sheet in
# Figure_scripts/Fig1/input_AMG_Fig1B/.
# Outputs are the used reporter summaries and a three-page QC PDF.
# The manuscript panel includes additional controls that are not on this plate.

library(readxl)
library(dplyr)
library(ggplot2)

figure_dir <- file.path("Figure_scripts", "Fig1")
input_dir <- file.path(figure_dir, "input_AMG_Fig1B")

# Sample-sheet strain IDs to analyse, in plotting order.
# All other strains (e.g., dont_analyse, RFP_g3_Spy_org, empty) are dropped after blank subtraction.
order_on_plot <- c(
  "no_dCas9", "no_RFP",
  "control_1", "control_2", "control_3",
  "RFP_g1", "RFP_g2", "RFP_g3"
)

# Import and process absorbance.
df <- read_xlsx(path = file.path(input_dir, "Fig1B_plate9_absorbance.xlsx"), skip = 9, col_names = TRUE)
# Read the well assignments shared by both measurements.
samples <- read_xlsx(path = file.path(input_dir, "Fig1B_plate9_samplesheet.xlsx"), col_names = TRUE)

# Remove the reading index and empty rows and columns.
df <- df[, -1]
df <- df[rowSums(is.na(df)) != ncol(df), ]
df <- df %>% purrr::discard(~all(is.na(.) | . == ""))

# Put wells in rows and standardize well names before adding metadata.
df_t <- data.table::transpose(df, make.names = 1, keep.names = "well")
df_t$well <- gsub(pattern = "Un[0-9]{4} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "Blank[0-9]{1} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "[)]", replacement = "", x = df_t$well)

df_t <- dplyr::left_join(df_t, samples, by = "well")

# Convert to one row per well and time point, with time in hours.
df_long <- reshape2::melt(data = df_t, id.vars = c("well", "strain", "conditions"), value.name = "OD")
df_long <- dplyr::rename(df_long, time = variable)
df_long$time <- round(as.numeric(as.character(df_long$time)), digits = 0) / 3600
df_long$row <- substr(df_long$well, 1, 1)
df_long$column <- substr(df_long$well, 2, 3)

# Raw absorbance measurements for all wells.
absorbance_qc <- ggplot(df_long, aes(x = time, y = OD)) +
  geom_rect(data = df_long, aes(fill = conditions), xmin = -Inf, xmax = Inf,
            ymin = -Inf, ymax = Inf, alpha = 1) +
  geom_line() +
  coord_cartesian(xlim = c(0, 22), ylim = c(0, 1.8)) +
  xlab("Time [h]") + ylab("OD 600nm") +
  facet_grid(row ~ column) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "top")

# List wells to exclude before blank subtraction (none for Plate 9).
to_discard <- c("")

# Subtract the time-matched mean of wells marked as blank, then keep only strains in order_on_plot.
df_t <- df_t[!(df_t$well %in% to_discard), ]
meta_cols <- c("well", "strain", "conditions")
data_cols <- setdiff(names(df_t), meta_cols)
blank_means <- colMeans(df_t[df_t$conditions == "blank", data_cols, drop = FALSE], na.rm = TRUE)
df_t[, data_cols] <- sweep(df_t[, data_cols, drop = FALSE], 2, blank_means, "-")
df_t <- df_t[df_t$conditions != "blank" & df_t$strain %in% order_on_plot, ]

# Convert to one row per well and time point, with time in hours.
df_long <- reshape2::melt(data = df_t, id.vars = meta_cols, value.name = "OD")
df_long <- dplyr::rename(df_long, time = variable)
df_long$time <- round(as.numeric(as.character(df_long$time)), digits = 0) / 3600

df_merge <- df_long

# Import fluorescence from the same plate and use the same well assignments.
df <- read_xlsx(path = file.path(input_dir, "Fig1B_plate9_fluorescence.xlsx"), skip = 9, col_names = TRUE)

# Remove the reading index and empty rows and columns.
df <- df[, -1]
df <- df[rowSums(is.na(df)) != ncol(df), ]
df <- df %>% purrr::discard(~all(is.na(.) | . == ""))

# Put wells in rows and standardize well names before adding metadata.
df_t <- data.table::transpose(df, make.names = 1, keep.names = "well")
df_t$well <- gsub(pattern = "Un[0-9]{4} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "Blank[0-9]{1} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "[)]", replacement = "", x = df_t$well)

df_t <- dplyr::left_join(df_t, samples, by = "well")

# Convert to one row per well and time point, with time in hours.
df_long <- reshape2::melt(data = df_t, id.vars = meta_cols, value.name = "FL")
df_long <- dplyr::rename(df_long, time = variable)
df_long$time <- round(as.numeric(as.character(df_long$time)), digits = 0) / 3600
df_long$row <- substr(df_long$well, 1, 1)
df_long$column <- substr(df_long$well, 2, 3)

# Raw fluorescence measurements for all wells.
fluorescence_qc <- ggplot(df_long, aes(x = time, y = FL)) +
  geom_rect(data = df_long, aes(fill = conditions), xmin = -Inf, xmax = Inf,
            ymin = -Inf, ymax = Inf, alpha = 1) +
  geom_line() +
  coord_cartesian(xlim = c(0, 24)) +
  xlab("Time [h]") + ylab("Fluorescence (Ex 580 nm / Em 610 nm)") +
  facet_grid(row ~ column) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "top")

# Subtract the time-matched mean of wells marked as blank, then keep only strains in order_on_plot.
df_t <- df_t[!(df_t$well %in% to_discard), ]
data_cols <- setdiff(names(df_t), meta_cols)
blank_means <- colMeans(df_t[df_t$conditions == "blank", data_cols, drop = FALSE], na.rm = TRUE)
df_t[, data_cols] <- sweep(df_t[, data_cols, drop = FALSE], 2, blank_means, "-")
df_t <- df_t[df_t$conditions != "blank" & df_t$strain %in% order_on_plot, ]

# Convert to one row per well and time point, with time in hours.
df_long <- reshape2::melt(data = df_t, id.vars = meta_cols, value.name = "FL")
df_long <- dplyr::rename(df_long, time = variable)
df_long$time <- round(as.numeric(as.character(df_long$time)), digits = 0) / 3600

# Pair absorbance and fluorescence by reading order within each well; their timestamps differ slightly.
df_merge <- df_merge %>% dplyr::arrange(well, time)
df_long <- df_long %>% dplyr::arrange(well, time)

df_merge$FL <- df_long$FL
df_merge <- df_merge %>%
  dplyr::mutate(
    FLnorm = FL / OD,
    FLnorm = ifelse(FLnorm < 0, 0, FLnorm)
  )

# Plot the blank-corrected fluorescence/OD for each analysed well.
df_merge$row <- substr(df_merge$well, 1, 1)
df_merge$column <- substr(df_merge$well, 2, 3)

normalized_qc <- ggplot(df_merge, aes(x = time, y = FLnorm)) +
  geom_rect(data = df_merge, aes(fill = conditions), xmin = -Inf, xmax = Inf,
            ymin = -Inf, ymax = Inf, alpha = 1) +
  geom_line() +
  coord_cartesian(xlim = c(0, 24)) +
  xlab("Time [h]") + ylab("Fluorescence / OD 600nm") +
  facet_grid(row ~ column) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "top")

# Use readings strictly between 5 and 10 hours for the reporter summary.
df_merge <- df_merge %>% dplyr::filter(time < 10 & time > 5)

# Sum the fluorescence/OD readings per well, then calculate group means and SDs.
df_auc <- df_merge %>%
  group_by(well, strain, conditions) %>%
  summarise(FLnorm = sum(FLnorm, na.rm = TRUE), .groups = "drop")

df_auc2 <- df_auc %>%
  group_by(strain, conditions) %>%
  summarise(
    sd = sd(FLnorm, na.rm = TRUE),
    FLnorm = mean(FLnorm, na.rm = TRUE),
    .groups = "drop"
  )

# Express all scores relative to the uninduced control_1 mean (100%).
control_strain <- "control_1"
control_conditions <- "NoRha"

control_auc <- df_auc2$FLnorm[df_auc2$strain == control_strain & df_auc2$conditions == control_conditions]
df_auc$FLnorm <- df_auc$FLnorm * 100 / control_auc
df_auc2$FLnorm <- df_auc2$FLnorm * 100 / control_auc
df_auc2$sd <- df_auc2$sd * 100 / control_auc

# Keep plotting order from order_on_plot for strains present in the data.
plot_order <- intersect(order_on_plot, df_auc2$strain)
if (!length(plot_order)) {
  stop("No strain IDs in order_on_plot match the reporter data.", call. = FALSE)
}
plotted_wells <- dplyr::filter(df_auc, strain %in% plot_order)
plotted_summary <- dplyr::filter(df_auc2, strain %in% plot_order)

# Plot the selected group means, SDs, and individual wells.
reporter_plot <- ggplot(plotted_wells, aes(strain, FLnorm)) +
  geom_bar(stat = "identity", data = plotted_summary,
           fill = "lightgrey", color = "black") +
  geom_jitter(color = "#1f8d98ff", height = 0, width = 0.15) +
  geom_errorbar(
    aes(ymin = FLnorm - sd, ymax = FLnorm + sd),
    data = plotted_summary, width = 0.3
  ) +
  facet_wrap(
    . ~ conditions, ncol = 2,
    labeller = labeller(conditions = function(x) {
      dplyr::recode(x, "NoRha" = "Rha -", "Rha0.1%" = "Rha 0.1%")
    })
  ) +
  scale_x_discrete(limits = plot_order) +
  scale_y_continuous(
    labels = scales::percent_format(scale = 1),
    breaks = seq(0, 160, by = 20)
  ) +
  labs(
    x = "CRISPRi guide",
    y = "RFP fluorescence [%]"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    legend.position = "none"
  )
print(reporter_plot)

# Save the analysis plot and the plate checks.
ggsave(file.path(figure_dir, "Fig1B_plate9_reporter.pdf"), plot = reporter_plot,
       device = grDevices::cairo_pdf, width = 4, height = 2.8, units = "in")

# grDevices::cairo_pdf(file.path(figure_dir, "Fig1B_plate9_QC.pdf"), width = 17, height = 11)
# print(absorbance_qc)
# print(fluorescence_qc)
# print(normalized_qc)
# invisible(grDevices::dev.off())