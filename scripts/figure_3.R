##### ===== Libraries and Directories ===== #####
rm(list = ls())
while (!is.null(dev.list()))  dev.off()

# Set directories
dir_scripts = dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(dir_scripts)

# Load source and functions
source(file.path(dir_scripts, "config.R"))
source(file.path(dir_scripts, "functions.R"))


##### ===== Figure 2  Generation ===== #####
setwd(dir_data)

# Load variables from previous figure scripts
load(paste0(dir_data,"/distance_breakpoints.RData"))
load(paste0(dir_data,"/fig1_selected_model_dict.RData"))

# Load the prepossessed data
disease = read.csv('data_chronic_disease_status.csv', check.names = FALSE)
laboratory_bloods = read.csv('data_laboratory_bloods.csv', check.names = FALSE)
body_measures = read.csv('data_body_measures.csv', check.names = FALSE)
df_drugs = read.csv('data_drug_counts.csv', check.names = FALSE)
# Load the variable list
laboratory_bloods_vlist = read.csv(paste0(dir_dependencies, 'dependency_curated_vars_laboratory_blood.csv')
                                   )$description
vlist = laboratory_bloods_vlist
df1 = merge(laboratory_bloods,
            disease[,c('SEQN','has_disease')],
            by='SEQN', all.x = T, all.y = F)

#####   Figure 2A  Generation #####
readable_value_change_list = list(c('Female=total','Male=total','Female=nonchronic','Male=nonchronic'),
                                  c('Female (Full Cohort)','Male (Full Cohort)','Female (Healthy Subset)','Male (Healthy Subset)'))

agg_pca_results <- agg_and_pca_total_and_subset(
  laboratory_bloods = laboratory_bloods,
  df_status = disease,
  vlist = laboratory_bloods_vlist,
  readable_value_change_list = readable_value_change_list,
  weight_col = "exam_2y_wgts",
  status_col = 'has_disease',
  status_subset = "nonchronic",
  n_dimensions = 2
)
vlist = agg_pca_results[["vlist"]]
coords = agg_pca_results[["coords"]]
data.pca = agg_pca_results[["data.pca"]]
eigenvalues = agg_pca_results[["eigenvalues"]]

# Calculate relative change

relative_change_results = compute_relative_year_distance(coords)
relative_change_boxplot = relative_change_results$boxplot
results_phase_vectors = compute_phase_vectors(
  coords,
  distance_breakpoints
)
age_gap_plot = relative_change_results[['age_gap_plot']]


# Plot with controlled arrows:
F2A<-ggplot() +
  geom_segment(data = results_phase_vectors[["segments"]],
               aes(x = Dim.1, y = Dim.2,
                   xend = x_end, yend = y_end,
                   colour = age),
               arrow = arrow(type = "closed", length = unit(0.15, "cm")),
               size = 0.4) +
  geom_point(data = coords,
             aes(x = Dim.1, y = Dim.2,
                 colour = age, shape = gender_pop_readable)) +
  geom_label_repel(data= coords, aes(label = age_label, x = Dim.1, y = Dim.2), max.overlaps = 10,
                   size = 2, fill = fill_alpha('white', 0.5), colour = "grey35", 
                   box.padding = 0.5, label.padding = 0.15, point.padding = 0,
                   force = 2, max.time = 1, na.rm = TRUE, min.segment.length = 0) +
  scale_colour_gradient(low = color_grad1, high = color_grad2) +
  scale_shape_manual(values = shapes_list) +
  labs(x = paste0('PC1 (', round(eigenvalues[1, "variance.percent"], 2), '%)'),
       y = paste0('PC2 (', round(eigenvalues[2, "variance.percent"], 2), '%)'),
       shape = 'Group:',
       colour= 'Age (years):') +
  royall_theme() +
  theme(legend.position = 'right')
ggsave(filename = paste0(dir_figures,'figure3a_pca_disease.pdf'), plot = F2A)


# Midpoint between genders for each phase
phase_labels <- results_phase_vectors[["phase_vectors"]] %>%
  group_by(phase) %>%
  summarise(
    label_x = mean(mean_dim1_end, na.rm = TRUE),
    label_y = mean(mean_dim2_end, na.rm = TRUE),
    .groups = "drop"
  )

# Plot
F2B<-ggplot() +
  geom_segment(data = results_phase_vectors[["phase_vectors"]],
               aes(x = mean_dim1_start, y = mean_dim2_start,
                   xend = mean_dim1_end, yend = mean_dim2_end,
                   colour = gender),
               arrow = arrow(type = "closed", length = unit(0.15, "cm")),
               size = 0.4) +
  geom_text(data = phase_labels,
            aes(x = label_x, y = label_y, label = phase),
            vjust = -0.5) +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(x='PC1',
       y='PC2')
ggsave(filename = paste0(dir_figures,'figure3b_phase_arrows.pdf'))

F2B2 <- plot_phase_vectors(
  phase_vectors_df = results_phase_vectors$phase_vectors,
  baseline_directions_df = results_phase_vectors$baseline_directions
)

ggsave(filename = paste0(dir_figures,'figure3b_phase_arrows_alternative.pdf'))

#####     Supp Figure 2A  Generation #####
## 3b sup, validation - var

var_df <- df1 %>%
  filter(age > 50) %>%
  group_by(has_disease) %>%
  summarise(across(all_of(vlist), var, na.rm = TRUE)) %>%
  ungroup()
for(v in vlist){
  var_df[,v] = var_df[,v] / unlist(var_df[var_df$has_disease=='nonchronic',v])
}
var_df <- var_df %>%
  pivot_longer(cols = all_of(vlist), names_to = "biomarker", values_to = "relative_variance")

SF2A<-ggplot(var_df, aes(x = reorder(biomarker, relative_variance), y = relative_variance)) + 
  geom_col(position = "dodge", fill='#069494') +
  coord_flip() +
  scale_y_log10() +  # log scale if large spread
  labs(x = "",
       y = "Variance normalised to healthy") +
  royall_theme()
ggsave(filename = paste0(dir_figures,'supp_figure2a_variance.pdf'))

#####     Supp Figure 2B  Generation #####
##sup, validation - drugs
df_drugs = merge(df1[,c('SEQN','age','has_disease')],
                 df_drugs[,c('SEQN','drug_count')],
                 by='SEQN', all.x = F, all.y = F)
df_drugs = df_drugs[df_drugs$age > 50,]

SF2B<-ggplot(df_drugs, aes(x = has_disease, y = drug_count, fill = has_disease)) +
  geom_boxplot() +
  stat_compare_means(method = "t.test", label = "p.signif") +  # adds the t-test and significance label
  labs(
    x = "Disease Status",
    y = "Number of Perscription medications"
  ) +
  scale_fill_manual(values =colours_list) +
  royall_theme() +
  theme(legend.position = "none")
ggsave(filename = paste0(dir_figures,'supp_figure2b_drug_count.pdf'))
#####     Supp Figure 2C  Generation #####
##sup, validation - bmi
body_measures = merge(laboratory_bloods[,c('SEQN','gender','age')],
                      body_measures[,c('SEQN','bmi')],
                         by='SEQN', all.x = T, all.y = F)
body_measures = merge(body_measures,
                         disease[,c('SEQN','has_disease')],
                         by='SEQN', all.x = T, all.y = F)
# Keep 50+ individuals only
body_measures = body_measures[body_measures$age > 50,]


SF2C<-ggplot(body_measures, aes(x = has_disease, y = bmi, fill = has_disease)) +
  geom_boxplot() +
  stat_compare_means(method = "t.test", label = "p.signif") +  # adds the t-test and significance label
  labs(
    x = "Disease Status",
    y = "Body Mass Index (kg/m^2)"
  ) +
  scale_fill_manual(values =colours_list) +
  royall_theme() +
  theme(legend.position = "none")
ggsave(filename = paste0(dir_figures,'supp_figure2c_bmi.pdf'))

#####   Figure 2C  Generation #####
## 3c, gender distance

results_gender_distance = compute_gender_distance_change( coords,
                                                          female_all='Female=total',
                                                          male_all='Male=total',
                                                          female_subset='Female=nonchronic',
                                                          male_subset='Male=nonchronic',
                                                          distance_breakpoints,
                                                          distance_ratio = TRUE,
                                                          x_col = "Dim.1",
                                                          y_col = "Dim.2")

melted_gender_distance = melt(results_gender_distance, id.vars = c('age','phase'),
                                     measure.vars = c('distance_total','distance_subset'),
                                     variable.name = 'population',
                                     value.name = 'distance')
melted_gender_distance$population <- as.character(melted_gender_distance$population)
melted_gender_distance[which(melted_gender_distance$population == "distance_total"), "population"] <- "Full Cohort"
melted_gender_distance[which(melted_gender_distance$population == "distance_subset"), "population"] <- "Healthy Subset"
melted_gender_distance$population <- factor(melted_gender_distance$population)

F2C<-ggplot(melted_gender_distance, aes(x=age, y=distance)) +
  annotate('text', x = 13, y = 10, color='grey50', size = 3, label = 'Phase 1') +
  annotate('text', x = 30, y = 5, color='grey50', size = 3,label = 'Phase 2') +
  annotate('text', x = 50, y = 10, color='grey50', size = 3,label = 'Phase 3') +
  annotate('text', x = 65, y = 10, color='grey50', size = 3,label = 'Phase 4') +
  annotate('text', x = 75, y = 10, color='grey50', size = 3,label = 'Phase 5') +
  #  geom_line(data=distance_predictions, aes(x=age, y=predicted, colour='SLR'), size = 1) +
  geom_vline(data=data.frame(age = distance_breakpoints), aes(xintercept=age, linetype='breakpoints'), size = 1) +
  geom_point(aes(colour=population)) +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(x= 'Age (years)',
       y= str_wrap(width = 25, string = 'Distance between Males and Females (AU)',),
       colour='Population:', 
       linetype='Breakpoints:') +
  scale_linetype_manual(values = c('breakpoints' = 'dashed', 'fit' = 'solid')) +
  scale_colour_manual(values = colours_list)


ggsave(filename = paste0(dir_figures, 'figure_2c_gender_distance.pdf'))

#####     Supp Figure 2D  Generation #####
##sup, gender distance boxplot

# Pairwise t-test comparisons within each phase
comparisons <- list(c("Full Cohort", "Healthy Subset"))

SF2D<-ggplot(melted_gender_distance, aes(x = population, y = distance, fill = population)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6, color = "black") +
  stat_compare_means(
    method = "t.test",
    comparisons = comparisons,
    label = "p.signif",
    hide.ns = FALSE
  ) +
  facet_wrap(~ phase, scales = "free_x") +
  labs(
    x = 'Cohort Type',
    y = 'Distance between males and females (AU)',
    fill = 'Cohort'
  ) +
  royall_theme() +
  scale_fill_manual(values = colours_list)
ggsave(filename = paste0(dir_figures, 'supp_figure2d_gender_distance_boxplot.pdf'))

## 3d, training and plotting models on dims

set.seed(42)
model_results <- run_model_comparisons(coords,
                                       npsi_values = params_npsi_values,
                                       degrees = params_degrees,
                                       dimensions = 1:2,
                                       group_var = "gender_pop")
model_results$response <- as.factor(model_results$response)

model_results_filted <- model_results %>%
  group_by(model, group, response, param) %>%
  filter(sum(!is.na(rmse)) >= 2) %>%
  ungroup()

model_results_mean = summarise_mean_rmse(model_results_filted)
temp = coords[!duplicated(coords[['gender_pop']]), 
              c('gender_pop', 'gender', 'gender_pop_readable', 'population')]
temp$group = temp$gender_pop
model_results_mean = merge(model_results_mean, temp,
                           on='gender_pop')

SF2F<-ggplot(model_results_mean, aes(x= param, y = mean_rmse, linetype = model, colour=population)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  labs(x = "Model Complexity (Degree or npsi)",
       y = "Mean RMSE (across 3 folds)",
       linetype= 'Model:',
       colour='Population:') +
  scale_x_continuous(breaks = unique(model_results$param)) +
  royall_theme() +
  theme(legend.position = "right") +
  scale_color_manual(values = colours_list) +
  facet_grid(gender ~ response) 

best_by_population_dim_model <- model_results_mean %>%
  group_by(group, response, model) %>%
  filter(mean_rmse == min(mean_rmse, na.rm = TRUE)) %>%
  ungroup()

model_means <- best_by_population_dim_model %>%
  group_by(model) %>%
  summarise(mean_rmse = mean(mean_rmse, na.rm = TRUE))
ggsave(filename = paste0(dir_figures, 'supp_figure2f_model_comparison.pdf'))


#####     Supp Figure 2E  Generation #####
SF2E<-ggplot(best_by_population_dim_model, aes(x = response, y = mean_rmse, color = model, shape=population)) +
  geom_point(size = 3) +
  geom_hline(data = model_means, aes(yintercept = mean_rmse, color = model), size = 0.7) +
  labs(
    x = "",
    y = "RMSE",
    color = "Model:",
    shape = 'Population:',
    linetype = "Model Mean RMSE"
  ) +
  royall_theme() +
  theme(legend.position = "right") +
  scale_color_manual(values = colours_list) +
  facet_wrap(~ gender)
ggsave(filename = paste0(dir_figures, 'supp_figure2e_best_model_by_group.pdf'))



#####   Figure 2D  Generation #####
selected_model = 'segmented'
selected_model_dict <- best_by_population_dim_model %>%
  filter(model == selected_model) %>%
  group_split(group) %>%
  setNames(unique(best_by_population_dim_model$group)) %>%
  lapply(function(df) {
    split(df, df$response)
  })

res_gender_pop <- test_store_segmented_models(coords, selected_model_dict, fit_segmented_model, "gender_pop")
models_3d <- res_gender_pop$models
selected_dis_models <- res_gender_pop$updated_dict
coords_predicted <- predict_segmented_models(coords, models_3d, selected_dis_models, 'gender_pop')
coords_predicted = merge(coords_predicted, temp, on='gender_pop')
F2D<-ggplot(coords, aes(x = age, y = Dim.1,  color=gender_pop_readable, shape= gender_pop_readable)) +
  geom_point(alpha = 0.5) +
  # Add predicted model lines
  geom_line(
    data = coords_predicted,
    aes(x = age, y = Dim.1, color = gender_pop_readable),
    linewidth = 1
  ) +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(color='Gender:',
       x = 'Age (years)',
       y = 'Dimension 1')  +
  scale_color_manual(values = colours_list) +
  scale_shape_manual(values = shapes_list)
ggsave(filename = paste0(dir_figures, 'figure3d_segmented_model_fits_dim1.pdf'))
#####   Figure 2E  Generation #####

F2E<-ggplot(coords, aes(x = age, y = Dim.2,  color=gender_pop_readable, shape= gender_pop_readable)) +
  geom_point(alpha = 0.5) +
  # Add predicted model lines
  geom_line(
    data = coords_predicted,
    aes(x = age, y = Dim.2, color = gender_pop_readable),
    linewidth = 1
  ) +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(color='Gender:',
       x = 'Age (years)',
       y = 'Dimension 2') +
  scale_color_manual(values = colours_list) +
  scale_shape_manual(values = shapes_list)
ggsave(filename = paste0(dir_figures, 'figure3e_segmented_model_fits.pdf'))

#####   Figure 2F  Generation #####
##Pace
# Adding the phases
coords_predicted = add_phase_from_age(df = coords_predicted,
                                      breakpoints = distance_breakpoints)
coords_predicted = calculate_weighted_speed_by_group(coords_predicted,
                                                     group_col = 'gender_pop',
                                                     w_x = eigenvalues[1, 'eigenvalue'],
                                                     w_y = eigenvalues[2, 'eigenvalue'])

F2F<-ggplot(coords_predicted, aes(x=age,y=speed, color=gender_pop_readable, shape= gender_pop_readable)) +
  annotate('text', x = 13, y = 1, color='grey50', size = 3, label = 'Phase 1') +
  annotate('text', x = 30, y = 1, color='grey50', size = 3,label = 'Phase 2') +
  annotate('text', x = 50, y = 1, color='grey50', size = 3,label = 'Phase 3') +
  annotate('text', x = 65, y = 1, color='grey50', size = 3,label = 'Phase 4') +
  annotate('text', x = 75, y = 1, color='grey50', size = 3,label = 'Phase 5') +
  geom_vline(data=data.frame(age = distance_breakpoints), aes(xintercept=age, linetype='breakpoints'), size = 1, alpha=0.2) +
  geom_point()+
  geom_line() +
  labs(x= 'Age (years)',
       y= str_wrap(width = 25, string = 'Weighted Euclidean Pace (AU)')) +
  royall_theme() +
  royall_legend_inside() +
  guides(colour = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1)) +
  scale_linetype_manual(values = c('breakpoints' = 'dashed', 'fit' = 'solid')) +
  scale_color_manual(values = colours_list) +
  scale_shape_manual(values = shapes_list)
ggsave(filename = paste0(dir_figures, 'figure3F_speed.pdf'))

#####     Supp Figure 2G  Generation #####
##sup,speed boxplot

# Create a simpler column for cohort type
coords_predicted <- coords_predicted %>%
  mutate(
    population_readable = case_when(
      grepl("total", gender_pop) ~ "Full Cohort",
      grepl("nonchronic", gender_pop) ~ "Healthy Subset"
    )
  )

# List of comparisons (same for each gender-phase subset)
comparisons <- list(c("Full Cohort", "Healthy Subset"))

# Plot
SF2G<-ggplot(coords_predicted, aes(x = population_readable, y = speed, fill = population_readable)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6, color = "black") +
  stat_compare_means(
    method = "t.test",
    comparisons = comparisons,
    label = "p.signif",
    hide.ns = FALSE
  ) +
  facet_grid(gender ~ phase, scales = "free") +
  labs(
    x = 'Cohort Type',
    y = 'Speed (AU)',
    fill = 'Population:'
  ) +
  ylim(0,1.7) +
  scale_fill_manual(values = colours_list) +
  royall_theme()
ggsave(filename = paste0(dir_figures, 'supp_figure_2g_speed_boxplot.pdf'))

#####     Supp Figure 2H  Generation #####
mean_speeds <- coords_predicted %>%
  group_by(gender_pop_readable, phase) %>%
  summarise(mean_speed = mean(speed, na.rm = TRUE), .groups = "drop")

SF2H<-ggplot(mean_speeds, aes(x = phase, y = mean_speed, fill = gender_pop_readable)) +
  geom_col(position = position_dodge()) +
  labs(
    x = "Phase",
    y = "Mean Speed (log scale)",
    fill = "Population"
  ) +
  scale_fill_manual(values = colours_list) +
  theme_minimal()
ggsave(filename = paste0(dir_figures, 'supp_figure2h_speed_barplot.pdf'))

speed_df = coords_predicted[!is.na(coords_predicted$speed),]

#####   Figure 2G  Generation #####
## 3f, accumulated distance moved

# Calculate accumulated speed per gender_pop
speed_accumulated <- coords_predicted %>%
  arrange(gender_pop, age) %>%
  group_by(gender_pop) %>%
  mutate(
    speed_clean = ifelse(is.na(speed), 0, speed),
    speed_accumulated = cumsum(speed_clean)
  ) %>%
  ungroup()

F2G<-ggplot(speed_accumulated, aes(x = age, y = speed_accumulated,
                                   color = gender_pop_readable,
                                   shape = gender_pop_readable)) +
  geom_line(linewidth = 1) +
  labs(x = 'Age (years)',
       y = 'Accumulated distance moved (AU)',
       shape = 'Population:') + 
  royall_theme() +
  royall_legend_inside() +
  scale_color_manual(values= colours_list)
ggsave(filename = paste0(dir_figures, 'figure3g_accumulated_distance.pdf'))

#####   Figure 2H  Generation #####
## 3g, age gap based on distance moved

# Split datasets
nonchronic_df <- speed_accumulated %>% filter(population == "nonchronic")
total_df <- speed_accumulated %>% filter(population == "total")

# Function to find age in total_df (same gender) with closest accumulated speed
find_closest_match <- function(nonchronic_row, total_df) {
  gender <- nonchronic_row$gender
  speed_val <- nonchronic_row$speed_accumulated
  
  # Subset total population for same gender
  total_subset <- total_df %>% filter(gender == !!gender)
  
  # Find the row with the minimum absolute difference in accumulated speed
  closest_row <- total_subset %>%
    mutate(speed_diff = abs(speed_accumulated - speed_val)) %>%
    arrange(speed_diff) %>%
    slice(1)
  
  return(tibble(matched_age = closest_row$age))
}

# Apply function rowwise to nonchronic_df
nonchronic_matches <- nonchronic_df %>%
  rowwise() %>%
  mutate(match = list(find_closest_match(cur_data(), total_df))) %>%
  unnest(cols = c(match))
nonchronic_matches$age_gap = nonchronic_matches$matched_age - nonchronic_matches$age

F2H<-ggplot(nonchronic_matches, aes(x=age, y=age_gap, colour=gender)) +
  geom_line(linewidth = 1) +
  labs(x = 'Age (years)',
       y = 'Matched Age - Chronological Age (years)',
       shape = 'Population:') + 
  scale_colour_manual(values = colours_list) +
  royall_theme() +
  royall_legend_inside() 
ggsave(filename = paste0(dir_figures, 'figure3h_age_gap.pdf'))


##### Figure Compiler #####

fix_title <- theme(
  plot.title.position = "plot",
  plot.title = element_text(hjust = 0.5, size = 14, margin = margin(b = 10))
)


F2 <- arrangeGrob(
  F2A + ggtitle("A") + fix_title,
  F2B + ggtitle("B") + fix_title,
  F2C + ggtitle("C") + fix_title,
  F2D + ggtitle("D") + fix_title,
  F2E + ggtitle("E") + fix_title,
  F2F + ggtitle("F") + fix_title,
  relative_change_results[["cumulative_distance_plot"]] + ggtitle("G") + fix_title,
  age_gap_plot + ggtitle("H") + fix_title,
  ncol = 2
)

Supp_F2 <- arrangeGrob(
  SF2A + ggtitle("A") + fix_title,
  SF2B + ggtitle("B") + fix_title,
  SF2C + ggtitle("C") + fix_title,
  SF2D + ggtitle("D") + fix_title,
  SF2E + ggtitle("E") + fix_title,
  SF2F + ggtitle("F") + fix_title,
  SF2H + ggtitle("G") + fix_title,
  relative_change_boxplot + ggtitle("H") + fix_title,
  ncol = 2
)


ggsave(filename = paste0(dir_figures,'Full Figure 3.pdf'), plot = F2,width = 15, height = 20, dpi = 300)
#ggsave(filename = paste0(dir_figures,'Full Figure 2.tiff'), plot = F2,width = 15, height = 20)

ggsave(filename = paste0(dir_figures,'Full Supplementary Figure 2.pdf'), plot = Supp_F2,width = 15, height = 20, dpi = 300)
#ggsave(filename = paste0(dir_figures,'Full Supplementary Figure 2.tiff'), plot = Supp_F2,width = 15, height = 20)
