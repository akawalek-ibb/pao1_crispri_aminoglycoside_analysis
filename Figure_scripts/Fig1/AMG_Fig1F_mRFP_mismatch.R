# Fig. 1F. Plate 6 mRFP reporter mismatch series.
# Run from the repository root containing AMG_cleaned_Git.Rproj.
# Read the Plate 6 workbooks from Figure_scripts/Fig1/input_AMG_Fig1F/.
# Write Fig1F.pdf in Figure_scripts/Fig1/.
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

figure_dir <- file.path("Figure_scripts", "Fig1")
input_dir <- file.path(figure_dir, "input_AMG_Fig1F")


# Define a function to extract the second part after the underscore
extract_second_part <- function(s) {
  parts <- strsplit(s, "_")[[1]]
  if (length(parts) >= 2) {
    return(parts[2])
  } else {
    return(NA)  # Handle cases where there is no second part
  }
}

# Define a function to extract the first part before the underscore
extract_first_part <- function(s) {
  parts <- strsplit(s, "_")[[1]]
  if (length(parts) >= 1) {
    return(parts[1])
  } else {
    return(NA)  # Handle cases where there is no first part
  }
}
#---------------------------------------------------------- end loading here



##### 5.06.2024 ########## dane FPO - mRFP
## plate 1 - absorbance

#import raw data
df <- read_xlsx(path = file.path(input_dir, "Plytka6_Absorbance.xlsx"), skip = 9, col_names = TRUE)
#import sample sheet
samples <- read_xlsx(path = file.path(input_dir, "Plytka6_samplesheet.xlsx"), col_names = TRUE)


###cleaning
df <- df[,-1]
#removal of empty col and rows 
df<- df[rowSums(is.na(df)) != ncol(df), ] 
df<- df %>% purrr::discard(~all(is.na(.) | . ==""))
#transposition and cleaning well names
df_t <- data.table::transpose(df, make.names = 1, keep.names = "well")
df_t$well <- gsub(pattern = "Un[0-9]{4} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "Blank[0-9]{1} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "[)]", replacement = "", x = df_t$well)
#adding sample data
df_t<-dplyr::left_join(df_t, samples, by="well")


###### control - all graphs on a plate - to eliminate growing blanks and  outliers
#conversion to a long form and converting time to hours
df_long<-reshape2::melt(data = df_t, id.vars = c("well","strain","conditions"), value.name = "OD")
df_long<-dplyr::rename(df_long, time=variable)
df_long$time<-as.numeric(as.character(df_long$time))
df_long$time<-round(df_long$time, digits = 0)
df_long$time<-df_long$time/3600
df_long$row<-substr(df_long$well, 1, 1)
df_long$column<-substr(df_long$well, 2, 3)

#control plot (96 wells)
ggplot(df_long, aes(x = time, y = OD)) + 
  geom_rect(data = df_long,aes(fill = conditions),xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 1) +
  geom_line()+
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position="top", legend.background = FALSE)+
  coord_cartesian(xlim = c(0,22), ylim=c(0,1.8))+    #showing time point range
  xlab("Time [h]")+ ylab("OD 600nm")+
  facet_grid(row ~column)+
  theme_linedraw()
### check the graph here and make notes on outliers to be discarded

#WELLS to BE DISCARDED
to_discard<-c("","")

#blank subtraction
df_t<-df_t[!(df_t$well %in% to_discard),]
df_t<-cbind(df_t[,c("well", "strain","conditions")],df_t[,-which(names(df_t) %in% c("well", "strain","conditions"))]-colMeans(df_t[df_t$conditions=="blank", ][,-which(names(df_t) %in% c("well", "strain","conditions"))]))
df_t<-df_t[df_t$conditions!="blank", ]

#conversion to a long form and converting time to hours
df_long<-reshape2::melt(data = df_t, id.vars = c("well","strain","conditions"), value.name = "OD")
df_long<-dplyr::rename(df_long, time=variable)
df_long$time<-as.numeric(as.character(df_long$time))
df_long$time<-round(df_long$time, digits = 0)
df_long$time<-df_long$time/3600

df_merge<-df_long

## plate 2 - fluorescence

#import raw data
df <- read_xlsx(path = file.path(input_dir, "Plytka6_Fluorescence.xlsx"), skip = 9, col_names = TRUE)
#import sample sheet
samples <- read_xlsx(path =file.path(input_dir, "Plytka6_samplesheet.xlsx"), col_names = TRUE)


###cleaning
df <- df[,-1]
#removal of empty col and rows 
df<- df[rowSums(is.na(df)) != ncol(df), ] 
df<- df %>% purrr::discard(~all(is.na(.) | . ==""))
#transposition and cleaning well names
df_t <- data.table::transpose(df, make.names = 1, keep.names = "well")
df_t$well <- gsub(pattern = "Un[0-9]{4} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "Blank[0-9]{1} [(]", replacement = "", x = df_t$well)
df_t$well <- gsub(pattern = "[)]", replacement = "", x = df_t$well)
#adding sample data
df_t<-dplyr::left_join(df_t, samples, by="well")


###### control - all graphs on a plate - to eliminate growing blanks and  outliers
#conversion to a long form and converting time to hours
df_long<-reshape2::melt(data = df_t, id.vars = c("well","strain","conditions"), value.name = "OD")
df_long<-dplyr::rename(df_long, time=variable)
df_long$time<-as.numeric(as.character(df_long$time))
df_long$time<-round(df_long$time, digits = 0)
df_long$time<-df_long$time/3600
df_long$row<-substr(df_long$well, 1, 1)
df_long$column<-substr(df_long$well, 2, 3)

#control plot (96 wells)
ggplot(df_long, aes(x = time, y = OD)) + 
  geom_rect(data = df_long,aes(fill = conditions),xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 1) +
  geom_line()+
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position="top", legend.background = FALSE)+
  coord_cartesian(xlim = c(0,24))+    #showing time point range
  xlab("Time [h]")+ ylab("Fluorescence 600nm")+
  facet_grid(row ~column)+
  theme_linedraw()
### check the graph here and make notes on outliers to be discarded

#WELLS to BE DISCARDED
to_discard<-c("","")

#blank subtraction
df_t<-df_t[!(df_t$well %in% to_discard),]
df_t<-cbind(df_t[,c("well", "strain","conditions")],df_t[,-which(names(df_t) %in% c("well", "strain","conditions"))]-colMeans(df_t[df_t$conditions=="blank", ][,-which(names(df_t) %in% c("well", "strain","conditions"))]))
df_t<-df_t[df_t$conditions!="blank", ]

#conversion to a long form and converting time to hours
df_long<-reshape2::melt(data = df_t, id.vars = c("well","strain","conditions"), value.name = "FL")
df_long<-dplyr::rename(df_long, time=variable)
df_long$time<-as.numeric(as.character(df_long$time))
df_long$time<-round(df_long$time, digits = 0)
df_long$time<-df_long$time/3600

### time values for absorbency and fluorescence data are not the same, so cannot left_join; using sorting and bind instead
df_merge <- df_merge %>% dplyr::arrange(well, time)
df_long <- df_long %>% dplyr::arrange(well, time)

df_merge<-cbind(df_merge,df_long[,c("time","FL")])
df_merge<-df_merge[,-6]
df_merge<- df_merge %>% dplyr::mutate(FLnorm=FL/OD) %>%
  dplyr::mutate(FLnorm = ifelse(FLnorm < 0, 0, FLnorm))

##plot
df_merge$row<-substr(df_long$well, 1, 1)
df_merge$column<-substr(df_long$well, 2, 3)

ggplot(df_merge, aes(x = time, y = FLnorm)) + 
  geom_rect(data = df_merge,aes(fill = conditions),xmin = -Inf,xmax = Inf,
            ymin = -Inf,ymax = Inf,alpha = 1) +
  geom_line()+
  theme(axis.text.x = element_text(angle = 90, hjust = 1), legend.position="top", legend.background = FALSE)+
  coord_cartesian(xlim = c(0,24))+    #showing time point range
  xlab("Time [h]")+ ylab("Fluorescence 600nm")+
  facet_grid(row ~column)+
  theme_linedraw() +
  coord_cartesian(xlim = c(0, 24), ylim = c(0, 100))


##barplot AUC
df_merge<-df_merge %>% dplyr::filter(time <15 & time >10 )

#summaries 
df_auc<-df_merge %>% group_by(well,strain, conditions) %>%
  summarise(FLnorm = sum(FLnorm, na.rm = T))
df_auc2<-df_auc %>% group_by(strain, conditions) %>%
  summarise(sd = sd(FLnorm, na.rm = TRUE),
            FLnorm = mean(FLnorm, na.rm = T))
#normalizing to strain in conditions (set as 100%)
# CTXcA is control_1 in Table S1.
control_strain <- "control_1"
control_conditions <- 'NoRha'

control_auc <- df_auc2$FLnorm[df_auc2$strain == control_strain & df_auc2$conditions == control_conditions]
df_auc$FLnorm<- df_auc$FLnorm*100/control_auc
df_auc2$FLnorm<- df_auc2$FLnorm*100/control_auc
df_auc2$sd<- df_auc2$sd*100/control_auc
#df_auc2 contains mean values for strain / conditions. can be saved to be used in other plots. data for individual samples are in df_auc
# write_tsv(x = df_auc2, file = file.path(figure_dir, "Fig1F_summary.tsv"))

#######barplot with dots
ggplot(df_auc, aes(strain, FLnorm)) +
  geom_bar(stat = "identity", data = df_auc2,
           fill = "lightgrey", color = "black") +
  geom_jitter(color = "#1f8d98ff", height = 0) +
  geom_errorbar(
    aes(ymin = FLnorm-sd, ymax = FLnorm+sd),
    data = df_auc2, width=0.3) +
  facet_wrap(. ~conditions, ncol=3)+
  scale_y_continuous(
    labels = scales::percent_format(scale = 1),  # Set the y-axis to percentages
    breaks = seq(0, 120, by = 20)  # Set the desired tick positions
  ) +
  labs(
    x = "Guide",
    y = "AUC [%]"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    axis.title = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    legend.position = "none"
  )







# #import predicted efficiency data
# The efficiency keys and sample sheet use the same Table S1 guide names.
pred_eff <- read_xlsx(path = file.path(input_dir, "mRFP1_mismatches_efficiency.xlsx"), col_names = TRUE)
pred_eff <- pred_eff %>% dplyr::select(c("mis_name", "pred_efficacy")) %>% rename(strain=mis_name) 


library(dplyr)
library(ggplot2)
library(ggpmisc)

# Prepare data
df_plot <- df_auc2 %>%
  filter(!grepl("No RFP|No dCas9", strain)) %>%
  left_join(pred_eff, by = "strain")

# Plot
fig1f_plot <- ggplot(df_plot, aes(x = pred_efficacy, y = FLnorm, color = conditions)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = FLnorm - sd, ymax = FLnorm + sd),
                width = 0.02, color = "black") +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed") +
  stat_poly_eq(
    aes(label = paste(..eq.label.., ..rr.label.., sep = "~~~")),
    formula = y ~ x,
    parse = TRUE,
    label.x.npc = "left",
    label.y.npc = 0.95,
    size = 3,
    show.legend = FALSE
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title = "Fluorescence vs Predicted Efficacy",
    x = "Predicted efficacy\n(mismatched variants of RFP_g1)",
    y = "Mean Fluorescence (FLnorm)"
  ) +
  # Fig. 1F colors for uninduced and rhamnose-induced samples.
  scale_color_manual(values = c("NoRha" = "#000066", "Rha0.1%" = "#BA0000"))

ggsave(filename = file.path(figure_dir, "Fig1F.pdf"), plot = fig1f_plot,
       device = grDevices::cairo_pdf, width = 6, height = 4.8, units = "in")

fig1f_plot













