# Figure 1E | PAO1 growth curves for the mexXY guide series
# Run from the repository root (the folder containing AMG_cleaned_Git.Rproj).
# Inputs: plate-reader workbook and well layout in Figure_scripts/Fig1/input_AMG_Fig1E/.
# Output: plot_object, the four-panel growth plot displayed in RStudio.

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




################################# HELPERS#######################################


# Helper for curve predictions and their confidence intervals.
predict_and_interval <- function(model, newdata) {
  pm <- predict(model, newdata = newdata, interval = "confidence")
  predictions <- data.frame(
    dose = newdata$dose,
    p = pm[, 1],
    pmin = pm[, 2],
    pmax = pm[, 3]
  )
  return(predictions)
}


# Match each plate-reader column to its well in the sample sheet.
process_plate_data <- function(df, samples) {
  library(dplyr)
  library(data.table)
  
  df <- df[, -1]  # Drop the reading index; keep the time column.
  df <- df[rowSums(is.na(df)) != ncol(df), ]  # Remove empty rows
  df <- df %>% discard(~all(is.na(.) | . == ""))  # Remove empty columns
  
  # Put wells in rows and standardize well names for the join.
  df_t <- data.table::transpose(df, make.names = 1, keep.names = "well")
  df_t$well <- gsub(pattern = "Un[0-9]{4} [(]", replacement = "", x = df_t$well)
  df_t$well <- gsub(pattern = "Blank[0-9]{1} [(]", replacement = "", x = df_t$well)
  df_t$well <- gsub(pattern = "[)]", replacement = "", x = df_t$well)
  
  # Attach the strain and condition for each well.
  df_t <- dplyr::left_join(df_t, samples, by = "well")
  
  return(df_t)
}


# Draw individual well traces as a plate-layout check.
plot_plate_data <- function(df_t) {
  library(reshape2)
  library(ggplot2)
  
  # Put each time point and OD reading in its own row.
  df_long <- reshape2::melt(data = df_t, id.vars = c("well", "strain", "conditions"), value.name = "OD")
  df_long <- dplyr::rename(df_long, time = variable)
  df_long$time <- as.numeric(as.character(df_long$time))
  df_long$time <- round(df_long$time, digits = 0) / 3600  # Convert time to hours
  
  # Use the well positions to lay out the panels.
  df_long$row <- substr(df_long$well, 1, 1)
  df_long$column <- substr(df_long$well, 2, 3)
  
  plot_object <- ggplot(df_long, aes(x = time, y = OD)) + 
    geom_rect(data = df_long, aes(fill = conditions), xmin = -Inf, xmax = Inf,
              ymin = -Inf, ymax = Inf, alpha = 1) +
    geom_line() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "top", legend.background = FALSE) +
    coord_cartesian(xlim = c(0, 22), ylim = c(0, 1.8)) +
    xlab("Time [h]") + ylab("OD 600nm") +
    facet_grid(row ~ column) +
    theme_linedraw()
  
  return(plot_object)
}

# Subtract the mean blank OD at each time and convert to one row per reading.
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
  
  return(df_long)
}


# Helper for the median rate from a smoothed growth curve.
calculate_max_growth_rate <- function(data) {
  spline_fit <- smooth.spline(data$time, data$OD, spar = 0.7)
  predicted <- predict(spline_fit, deriv = 1)
  max_growth_rate <- median(predicted$y)
  return(max_growth_rate)
}


# Subtract the mean blank OD at each time and convert to one row per reading.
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
  
  return(df_long)
}


########################################################  ANALYSIS ######################




#INPUT
# 1. Read the plate-reader export and the well layout.
df <- read_xlsx(path = "Figure_scripts/Fig1/input_AMG_Fig1E/2025_05_08_PAO1_mexXYFM_contr_TOB.xlsx", skip = 9, col_names = TRUE)
samples <- read_xlsx(path = "Figure_scripts/Fig1/input_AMG_Fig1E/2025_05_08_mexXY_4FM_TOB_layout_samplesheet.xlsx", col_names = TRUE)


plot_name<-"mexXy silencing, effect of TOB"
strain_title<-"PAO1"
# Match the sample sheet after removing the PAO1_ prefix.
order_on_plot<-c("control_1", "control_2", "control_3", "mexXY_g1", "mexXY_g2", "mexXY_g3", "mexXY_g4", "dmexXY_control_3")
legend_labels <- order_on_plot

order_conditions<-c("MH_0", "MH_TOB0.4", "MH_Rha0.1", "MH_Rha0.1_TOB0.4")

# 2. Check the well traces and subtract the plate blanks.
df_t <- process_plate_data(df, samples)
plot_plate_data(df_t)
to_discard<-c("")
df_long <- process_and_subtract_blank(df_t, to_discard)

df_merge<-df_long
df_merge$strain<-gsub(paste0(strain_title,"_"), "", df_merge$strain)

# 3. Calculate the mean and standard deviation by strain, condition and time.
df_sum<-df_merge %>% group_by(strain, conditions, time) %>%
  summarise(mean = mean(OD, na.rm = T), 
            high = mean(OD, na.rm = T) + 1 * sd(OD, na.rm= T),
            low  = mean(OD, na.rm = T) - 1 * sd(OD, na.rm= T))
df_sum$guide<-gsub(".*_", "", df_sum$strain)  
df_sum$strainname<-gsub("_.*", "", df_sum$strain)  
df_sum$antibiotic<-gsub(".*_", "", df_sum$conditions)  
df_sum$media<-gsub("_.*", "", df_sum$conditions)  

# Colors follow the strain order above.
cbbPalette <- c(
  # Bluish tones
  "#1F77B4",  # medium blue
  "#17BECF",  # cyan/blue-green
  "#AEC7E8",  # light desaturated blue
  
  # Reddish tones
  "#D62728",  # strong red
  "#FF7F0E",  # orange-red
  "#FF9896",  # soft red
  "#8C564B",  # muted reddish-brown
  
  # Near-black
  "#111111"   # very dark gray
)

# 4. Plot mean OD with standard-deviation ribbons in manuscript guide order.
df_sum$strain <- factor(df_sum$strain, levels = order_on_plot)

T_left <- 5
T_right <- 12

OD_lower <- 0.1
OD_higher <- 1.2

plot_object <- ggplot(df_sum, aes(x = time, y = mean, color = strain, fill = strain)) + 
  # Mark the same time and OD window in all four panels.
  geom_rect(aes(xmin = T_left, xmax = T_right, ymin = OD_lower, ymax = OD_higher),
            fill = NA, color = "grey50", linetype = "dashed", size = 0.6, inherit.aes = FALSE) +
  
  stat_summary(aes(group = strain), fun = mean, geom = "line") +
  scale_colour_manual(values = cbbPalette, breaks = order_on_plot, labels = legend_labels) +
  scale_fill_manual(values = cbbPalette, breaks = order_on_plot, labels = legend_labels) +
  geom_ribbon(aes(x = time, ymax = high, ymin = low), alpha = 0.2) +
  guides(color = guide_legend(override.aes = list(linetype = "solid")), 
         linetype = guide_legend(override.aes = list(color = "black"))) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), 
        legend.position = "top", 
        legend.background = element_blank()) +
  coord_cartesian(xlim = c(0, 22), ylim = c(0, 1.6)) +
  xlab("Time [h]") + 
  ylab("OD 600nm") +
  facet_wrap(. ~ factor(conditions, order_conditions), ncol = 2) +
  theme_linedraw() +
  ggtitle(label = strain_title)

print(plot_object)


