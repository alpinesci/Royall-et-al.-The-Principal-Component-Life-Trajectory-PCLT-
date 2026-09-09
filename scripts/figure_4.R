rm(list = ls())
while (!is.null(dev.list()))  dev.off()

# Set directories
dir_scripts = dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(dir_scripts)

# Load source and functions
source(file.path(dir_scripts, "config.R"))
source(file.path(dir_scripts, "functions.R"))

setwd(dir_data)

# Load variables from previous figure scripts
load(paste0(dir_data,"/distance_breakpoints.RData"))
load(paste0(dir_data,"/fig1_selected_model_dict.RData"))

# Load lab data
laboratory_bloods = read.csv('data_laboratory_bloods.csv', check.names = FALSE)
laboratory_bloods_vlist = read.csv(paste0(dir_dependencies, 'dependency_curated_vars_laboratory_blood.csv')
                                   )$description
vlist = laboratory_bloods_vlist
# Load data for obesity
body_measures = read.csv('data_body_measures.csv', check.names = FALSE)
body_measures = body_measures[!is.na(body_measures$bmi),]
body_measures$status = 'Normal'
body_measures[body_measures$bmi >30, 'status'] = 'Obese'
# Load data for smoking
smoking = read.csv('data_smoking_status.csv', check.names = FALSE)
# Load data for depression
depression = read.csv('data_depression_status.csv', check.names = FALSE)
# Load disease data
disease = read.csv('data_chronic_disease_status.csv', check.names = FALSE)

# Obesity analysis ----
obesity_readable_list = list(c('Female=total','Male=total','Female=Normal','Male=Normal'),
                                  c('Female (Full Cohort)','Male (Full Cohort)','Female (Non-Obese Subset)','Male (Non-Obese Subset)'))

df1 = merge(laboratory_bloods[, c("SEQN",'age','gender','exam_2y_wgts', vlist)],
            body_measures[, c("SEQN", 'status')],
            by = "SEQN", all.x = FALSE, all.y = FALSE)

obesity_results = run_pca_comparison_pipeline(
  df = df1,
  vlist = vlist,
  readable_value_change_list = obesity_readable_list,
  distance_breakpoints,
  params_npsi_values,
  params_degrees,
  colours_list,
  shapes_list,
  color_grad1,
  color_grad2,
  status_subset = "Normal",
  weight_col = "exam_2y_wgts",
  status_col = "status",
  selected_model = "segmented",
  n_dimensions = 2,
  plot_title = "Obesity",
  seed = 42
)
obesity_pca = obesity_results[['plots']][['pca']]
obesity_gender_distance_boxplot = obesity_results[["plots"]][["gender_distance_boxplot"]]
obesity_relative_change_boxplot = obesity_results[["relative_change_results"]][["boxplot"]]
obesity_relative_change_poly = obesity_results[["relative_change_results"]][["relative_change_poly"]]
obesity_cumulative_distance = obesity_results[["relative_change_results"]][["cumulative_distance_plot"]]
obesity_age_gap_plot = obesity_results[["relative_change_results"]][["age_gap_plot"]]

obese_percent_df <- df1 %>%
  group_by(age, gender) %>%
  summarise(
    percent_obese = mean(status == "Obese", na.rm = TRUE) * 100,
    .groups = "drop"
  )

obesity_rate_plot = ggplot(obese_percent_df, aes(x=age, y=percent_obese, colour=gender)) +
  geom_point() +
  geom_smooth(method='loess', se=F) +
  royall_theme() +
  labs(x = 'Age (years)',
       y = 'Percentage obese (%)') +
  theme(legend.position = 'right')


# Smoking analysis ----
smoking_readable_list = list(c('Female=total','Male=total','Female=non-smoker','Male=non-smoker'),
                             c('Female (Full Cohort)','Male (Full Cohort)','Female (Non-Smoker Subset)','Male (Non-Smoker Subset)'))


df1 = merge(laboratory_bloods[, c("SEQN",'age','gender','exam_2y_wgts', vlist)],
            smoking,
            by = "SEQN", all.x = FALSE, all.y = FALSE)

smoking_results = run_pca_comparison_pipeline(
  df = df1,
  vlist = vlist,
  readable_value_change_list = smoking_readable_list,
  distance_breakpoints,
  params_npsi_values,
  params_degrees,
  colours_list,
  shapes_list,
  color_grad1,
  color_grad2,
  status_subset = "non-smoker",
  weight_col = "exam_2y_wgts",
  status_col = "status",
  selected_model = "segmented",
  n_dimensions = 2,
  plot_title = "Smoking",
  seed = 42
)
smoking_pca = smoking_results[['plots']][['pca']]
smoking_gender_distance_boxplot = smoking_results[["plots"]][["gender_distance_boxplot"]]
smoking_relative_change_boxplot = smoking_results[["relative_change_results"]][["boxplot"]]
smoking_relative_change_poly = smoking_results[["relative_change_results"]][["relative_change_poly"]]
smoking_cumulative_distance = smoking_results[["relative_change_results"]][["cumulative_distance_plot"]]
smoking_age_gap_plot = smoking_results[["relative_change_results"]][["age_gap_plot"]]

# Depression -----
depression_readable_list = list(c('Female=total','Male=total','Female=not_depressed','Male=not_depressed'),
                             c('Female (Full Cohort)','Male (Full Cohort)','Female (Not Depressed Subset)','Male (Not Depressed Subset)'))

df1 = merge(laboratory_bloods[, c("SEQN",'age','gender','exam_2y_wgts', vlist)],
            depression,
            by = "SEQN", all.x = FALSE, all.y = FALSE)

depression_results = run_pca_comparison_pipeline(
  df = df1,
  vlist = vlist,
  readable_value_change_list = depression_readable_list,
  distance_breakpoints,
  params_npsi_values,
  params_degrees,
  colours_list,
  shapes_list,
  color_grad1,
  color_grad2,
  status_subset = "not_depressed",
  weight_col = "exam_2y_wgts",
  status_col = "status",
  selected_model = "segmented",
  n_dimensions = 2,
  plot_title = "Depression",
  seed = 42
)
depression_pca = depression_results[['plots']][['pca']]
depression_gender_distance_boxplot = depression_results[["plots"]][["gender_distance_boxplot"]]
depression_relative_change_boxplot = depression_results[["relative_change_results"]][["boxplot"]]
depression_relative_change_poly = depression_results[["relative_change_results"]][["relative_change_poly"]]
depression_cumulative_distance = depression_results[["relative_change_results"]][["cumulative_distance_plot"]]
depression_age_gap_plot = depression_results[["relative_change_results"]][["age_gap_plot"]]

df2 = merge(df1, disease[, c("SEQN", "has_disease")], by = "SEQN", all.x = FALSE, all.y = FALSE)
disease_percent_df <- df2 %>%
  group_by(age, gender) %>%
  summarise(
    percent_disease = mean(has_disease == "chronic", na.rm = TRUE) * 100,
    .groups = "drop"
  )

disease_rate_plot = ggplot(disease_percent_df, aes(x=age, y=percent_disease, colour=gender)) +
  geom_point() +
  geom_smooth(method='loess', se=F) +
  royall_theme() +
  labs(x = 'Age (years)',
       y = 'Percentage with chronic disease (%)') +
  theme(legend.position = 'right')

depression_percent_df  <- df1 %>%
  group_by(age, gender) %>%
  summarise(
    percent_depressed = mean(status == "depressed", na.rm = TRUE) * 100,
    .groups = "drop"
  )

depression_rate_plot = ggplot(depression_percent_df, aes(x=age, y=percent_depressed, colour=gender)) +
  geom_point() +
  geom_smooth(method='loess', se=F) +
  royall_theme() +
  labs(x = 'Age (years)',
       y = 'Percentage with mild depression (%)') +
  theme(legend.position = 'right')

fix_title <- theme(
  plot.title.position = "plot",
  plot.title = element_text(hjust = 0.5, size = 14, margin = margin(b = 10))
)

main_figure <- arrangeGrob(
  obesity_pca + ggtitle("A") + fix_title,
  smoking_pca + ggtitle("E") + fix_title,
  depression_pca + ggtitle("I") + fix_title,
  
  obesity_gender_distance_boxplot + ggtitle("B") + fix_title,
  smoking_gender_distance_boxplot + ggtitle("F") + fix_title,
  depression_gender_distance_boxplot + ggtitle("J") + fix_title,

  obesity_cumulative_distance + ggtitle("C") + fix_title,
  smoking_cumulative_distance + ggtitle("G") + fix_title,
  depression_cumulative_distance + ggtitle("K") + fix_title,
  
  obesity_age_gap_plot + ggtitle("D") + fix_title,
  smoking_age_gap_plot + ggtitle("H") + fix_title,
  depression_age_gap_plot + ggtitle("L") + fix_title,
  
  ncol = 3,
  top = textGrob(
    "",
    gp = gpar(fontsize = 16, fontface = "bold"),
    just = "center"
  )
)
ggsave(filename = paste0(dir_figures,'Full Figure 4.pdf'), plot = main_figure, width = 15, height = 20, dpi = 300)


supplementary_figure <- arrangeGrob(
  obesity_relative_change_boxplot + ggtitle("A") + fix_title,
  smoking_relative_change_boxplot + ggtitle("D") + fix_title,
  depression_relative_change_boxplot + ggtitle("G") + fix_title,
  
  obesity_relative_change_poly + ggtitle("B") + fix_title,
  smoking_relative_change_poly + ggtitle("E") + fix_title,
  depression_relative_change_poly + ggtitle("H") + fix_title,
  
  obesity_rate_plot + ggtitle("C") + fix_title,
  disease_rate_plot + ggtitle("F") + fix_title,
  depression_rate_plot + ggtitle("I") + fix_title,
  
  ncol = 3,
  top = textGrob(
    "",
    gp = gpar(fontsize = 16, fontface = "bold"),
    just = "center"
  )
)
ggsave(filename = paste0(dir_figures,'Full Supplementary Figure 3.pdf'), plot = supplementary_figure, width = 15, height = 20, dpi = 300)


