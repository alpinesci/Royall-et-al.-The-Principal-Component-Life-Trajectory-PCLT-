##### ===== Libraries and Directories ===== #####
rm(list = ls())
while (!is.null(dev.list()))  dev.off()


# Set directories
dir_scripts = dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(dir_scripts)
# Source configuration and functions
source(file.path(dir_scripts, "config.R"))
source(file.path(dir_scripts, "functions.R"))

##### ===== Figure 1  Generation ===== #####

# Load data
setwd(dir_data)
laboratory_bloods = read.csv('data_laboratory_bloods.csv', check.names = FALSE)
laboratory_bloods_vlist = read.csv(paste0(dir_dependencies, 
                                          'dependency_curated_vars_laboratory_blood.csv')
                                   )$description
vlist = laboratory_bloods_vlist
print(sort(vlist))

# Initialize data frame
df1 = laboratory_bloods
# Create grouping variable
df1$combine <- paste0(df1$age, "£", df1$gender)
# Run PCA
result_list <- aggregate_and_pca(df1, vlist, fun = mean, weights = 'exam_2y_wgts')

df1m <- result_list[[1]]
data.pca <- result_list[[2]]

#####   Figure 1A Generation #####
# Create PCA plot
g_pca_blood <- autoplot(data.pca, data = df1m, shape = 'gender', 
                        color = 'grey85', fill = "age", alpha = 1, size = 2) +
  geom_label_repel(aes(label = age_label), max.overlaps = 10,
                   size = 2, fill = fill_alpha('white', 0.5), colour = "grey35", 
                   box.padding = 0.5, label.padding = 0.15, point.padding = 0,
                   force = 2, max.time = 1, na.rm = TRUE, min.segment.length = 0) +
  royall_theme() +
  theme(legend.position = "right") +
  labs(fill = 'Age (years):', shape = 'Gender:') +
  scale_fill_gradient(low = color_grad1, high = color_grad2) +
  scale_shape_manual(values = c(21, 24))

F1A<-g_pca_blood

ggsave(filename = paste0(dir_figures,'figure1a_bloods_pca.pdf'), plot = g_pca_blood)
#####     Supplementary Figure 1A Generation #####
SF1A <- fviz_eig(data.pca, 
         addlabels = TRUE, 
         ylim = c(0, 40))

ggsave(filename = paste0(dir_figures,'supp_figure1a_scree_plot.pdf'), plot = SF1A)
#ggsave(filename = paste0(dir_figures,'figure1a_scree_plot.tiff'))

## 1a,sup, cos2
#####     Supplementary Figure 1B Generation #####
cos2m = get_cos2_melted(data.pca, dims = c(1, 2))
g_cos2 = ggplot(cos2m, aes(x=variable,y=forcats::fct_rev(name),fill=value)) +
  geom_tile(width=1,height=1) +
  scale_fill_gradient(low = "white",high="#5072ff") +
  labs(fill='cos2') +
  royall_theme() +
  theme(legend.position = 'right',
        axis.title = element_blank(),
        axis.text.x = element_text(angle = 0),
        legend.box.spacing = unit(0, "pt"),
        #legend.box.margin = unit(0, "pt")
  ) +
  guides(colour = guide_colourbar(position = "right"))

SF1B<-g_cos2
ggsave(filename = paste0(dir_figures,'supp_figure1b_cos2_plot.pdf'), plot = g_cos2)

## 1b, modelling dim1,2

coords <- get_coords(data.pca, n_dimensions = 2, df1m)

model_results <- run_model_comparisons(coords,
                                       npsi_values = params_npsi_values,
                                       degrees = params_degrees,
                                       dimensions = 1:2,
                                       group_var = "gender")
model_results$response <- as.factor(model_results$response)



#####     Supplementary Figure 1C Generation #####

model_results_filted <- model_results %>%
  group_by(model, group, response, param) %>%
  filter(sum(!is.na(rmse)) >= 2) %>%
  ungroup()
model_results_mean = summarise_mean_rmse(model_results_filted)

SF1Ca<-ggplot(model_results_mean, aes(x = param, y = mean_rmse, color = group, linetype = model)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  labs(x = "Model Complexity (Degree or npsi)",
       y = "Mean RMSE (across 3 folds)") +
  scale_x_continuous(breaks = unique(model_results$param)) +
  royall_theme() +
  theme(legend.position = "right") +
  facet_wrap(~ response)

ggsave(filename = paste0(dir_figures,'supp_figure1c_model_comparison.pdf'))
#ggsave(filename = paste0(dir_figures,'figure1b_model_comparison.tiff'))

best_by_gender_dim_model <- model_results_mean %>%
  group_by(group, response, model) %>%
  filter(mean_rmse == min(mean_rmse, na.rm = TRUE)) %>%
  ungroup()

model_means <- best_by_gender_dim_model %>%
  group_by(model) %>%
  summarise(mean_rmse = mean(mean_rmse, na.rm = TRUE))

SF1Cb<-ggplot(best_by_gender_dim_model, aes(x = interaction(group, response), y = mean_rmse, color = model)) +
  geom_point(size = 3) +
  geom_hline(data = model_means, aes(yintercept = mean_rmse, color = model), linetype = 'dashed', size = 0.7) +
  labs(
    x = "",
    y = "RMSE",
    color = "Model",
    linetype = "Model Mean RMSE"
  ) +
  royall_theme() +
  theme(legend.position = "right")

ggsave(filename = paste0(dir_figures,'supp_figure1c_model_comparison_second_half.pdf'))

#####  Figure 1B Generation #####
selected_model = 'segmented'
selected_model_dict <- best_by_gender_dim_model %>%
  filter(model == selected_model) %>%
  group_split(group) %>%
  setNames(unique(best_by_gender_dim_model$group)) %>%
  lapply(function(df) {
    split(df, df$response)
  })
save(selected_model_dict, file = paste0(dir_data, "/fig1_selected_model_dict.RData"))

result <- test_store_segmented_models(coords, selected_model_dict, fit_segmented_model, 'gender')
models_1b <- result$models
selected_model_dict <- result$updated_dict
coords_predicted <- predict_segmented_models(coords, models_1b, selected_model_dict, 'gender')


# Extract breakpoints with standard errors
bp_table <- extract_breakpoints(models_1b)
# Calculate 95% confidence intervals
bp_table$CI_lower <- bp_table$breakpoint_value - 1.96 * bp_table$breakpoint_se
bp_table$CI_upper <- bp_table$breakpoint_value + 1.96 * bp_table$breakpoint_se
# Round to 1 decimal place
bp_table[, c("breakpoint_value", "CI_lower", "CI_upper", "breakpoint_se")] <-
  round(bp_table[, c("breakpoint_value", "CI_lower", "CI_upper", "breakpoint_se")], 1)
# Rename columns for clarity
colnames(bp_table) <- c("Sex", "PC_dimension", "Breakpoint", 
                        "Age_estimate", "SE", "CI_lower", "CI_upper")
# Save to CSV
write.csv(bp_table, paste0(dir_results, "breakpoint_CIs.csv"), row.names = FALSE)

eig_all <- get_eig(data.pca)
w_all   <- eig_all[, 2] / 100   # proportion of variance explained per dimension
coords_2pc  <- get_coords(data.pca, n_dimensions = 2, df1m)
coords_5pc  <- get_coords(data.pca, n_dimensions = 5, df1m)
# Variant 1: Weighted, PC1+PC2 (current method)
v1 <- calculate_etd(coords_2pc,
                    dims    = c("Dim.1", "Dim.2"),
                    weights = w_all[1:2]) %>%
  mutate(variant = "Weighted PC1+PC2 (current)")
# Variant 2: Unweighted, PC1+PC2
v2 <- calculate_etd(coords_2pc,
                    dims    = c("Dim.1", "Dim.2"),
                    weights = NULL) %>%
  mutate(variant = "Unweighted PC1+PC2")
# Variant 3: Weighted, first 5 PCs
v3 <- calculate_etd(coords_5pc,
                    dims    = paste0("Dim.", 1:5),
                    weights = w_all[1:5]) %>%
  mutate(variant = "Weighted PC1–PC5")
# Variant 4: Unweighted, first 5 PCs
v4 <- calculate_etd(coords_5pc,
                    dims    = paste0("Dim.", 1:5),
                    weights = NULL) %>%
  mutate(variant = "Unweighted PC1–PC5")
# Normalise each variant to its own mean so trajectories are visually comparable
all_variants <- bind_rows(v1, v2, v3, v4) %>%
  filter(!is.na(etd)) %>%
  group_by(variant, gender) %>%
  mutate(etd_norm = etd / mean(etd, na.rm = TRUE)) %>%
  ungroup()
g_etd_robustness<- ggplot(all_variants, aes(x = age, y = etd_norm,
                              color = variant, linetype = variant)) +
  geom_point() + 
  geom_smooth(se = FALSE, method = "loess", span = 0.3, linewidth = 0.8) +
  facet_wrap(~ gender, ncol = 2) +
  scale_color_manual(values = c(
    "Weighted PC1+PC2 (current)" = "#2c7bb6",
    "Unweighted PC1+PC2"         = "#abd9e9",
    "Weighted PC1–PC5"           = "#d7191c",
    "Unweighted PC1–PC5"         = "#fdae61"
  )) +
  labs(
    x        = "Age (years)",
    y        = "Normalised ETD (AU)",
    color    = "Variant",
    linetype = "Variant"
  ) +
  royall_theme() +
  royall_legend_inside()
g_etd_robustness
ggsave(paste0(dir_figures, "etd_robustness.pdf"), plot = g_etd_robustness, width = 10, height = 5)
# For each sex, correlate ETD values across variants
summary_list <- list()
for (sex in c("Female", "Male")) {
  wide <- all_variants %>%
    filter(gender == sex, !is.na(etd)) %>%
    mutate(
      variant = gsub("–", "-", variant, fixed = TRUE)
    ) %>%
    dplyr::select(age, variant, etd) %>%
    pivot_wider(names_from = variant, values_from = etd, values_fn = mean)
  
  variants_cols <- names(wide)[-1]
  cor_mat <- cor(wide[, variants_cols], method = "spearman", use = "complete.obs")
  # Extract correlation of each variant with current method
  ref <- "Weighted PC1+PC2 (current)"
  for (v in variants_cols[variants_cols != ref]) {
    summary_list[[paste(sex, v)]] <- data.frame(
      Sex           = sex,
      Variant       = v,
      Spearman_vs_current = round(cor_mat[ref, v], 3)
    )
  }
}
summary_df <- bind_rows(summary_list)
write.csv(summary_df, paste0(dir_results, "etd_robustness_summary.csv"), row.names = FALSE)


g_dim1 = ggplot(coords, aes(x = age, y = Dim.1, color = gender)) +
  geom_point(alpha = 0.5) +
  # Add predicted model lines
  geom_line(
    data = coords_predicted,
    aes(x = age, y = Dim.1, color = gender),
    linewidth = 1
  ) +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(color='Gender:',
       x = 'Age (years)',
       y = 'Dimension 1')
F1B<-g_dim1
F1B
ggsave(filename = paste0(dir_figures,'figure1b_dim1_model.pdf'), plot = g_dim1)

#####  Figure 1C Generation #####

g_dim2 = ggplot(coords, aes(x = age, y = Dim.2, color = gender)) +
  geom_point(alpha = 0.5) +
  # Add predicted model lines
  geom_line(
    data = coords_predicted,
    aes(x = age, y = Dim.2, color = gender),
    linewidth = 1
  ) +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(color='Gender:',
       x = 'Age (years)',
       y = 'Dimension 2')
g_dim2
ggsave(filename = paste0(dir_figures,'figure1c_dim2_model.pdf'), plot = g_dim2)

F1C<-g_dim2

## 1b, plotting predicted PCA

coords_predicted$PC1 = coords_predicted$Dim.1
coords_predicted$PC2 = coords_predicted$Dim.2


#####  Figure 1D Generation #####

# Calculate % variance explained for each factor (excluding Residuals)
anova_percent = compute_anova_percent_contributions(coords, selected_model_dict)

# Plot
g_contributions = ggplot(anova_percent, aes(x = dim, y = percent, fill = factor)) +
  geom_col() +
  labs(
    x = "Dimension",
    y = "% Variance Explained",
    fill = "Contributor:"
  ) +
  royall_theme() +
  theme(legend.position = "right")
g_contributions

ggsave(filename = paste0(dir_figures,'figure1d_anova_contributions.pdf'), plot = g_contributions)

F1D<-g_contributions
#####  Figure 1E Generation #####
## gender distance

gender_distance = euclidean_distance_between_ages(coords, 'gender', 'Female', 'Male', x_col='Dim.1', y_col='Dim.2')

## distance phases
distance_results = evaluate_model_rmse(gender_distance, fit_segmented_model,
                                       param_values = params_npsi_values, response_col='distance',
                                       model_type = 'segmented')
distance_results <- distance_results %>%
  group_by(model, response, param) %>%
  filter(sum(!is.na(rmse)) >= 2) %>%
  ungroup()
distance_results_mean = summarise_mean_rmse(distance_results)

param = distance_results_mean[which(min(distance_results_mean$mean_rmse, na.rm = TRUE) == distance_results_mean$mean_rmse),]$param
distance_model <- fit_segmented_model(gender_distance, npsi = param, response_col = 'distance')
distance_model <- distance_model[[1]]
while ((is.null(distance_model) || (length(distance_model) == 1 && is.na(distance_model))) && param > 0) {
  message(sprintf("npsi: %d failed, trying with npsi = %d",
                  param, param - 1))
  param <- param - 1
  distance_model <- fit_segmented_model(gender_distance, npsi = param, response_col = 'distance')
  distance_model <- distance_model[[1]]
}
distance_predictions = predict_model_over_grid(gender_distance, distance_model, x_col='age', y_cols = 'distance')
distance_breakpoints = distance_model$psi[, "Est."]
save(distance_breakpoints, file = paste0(dir_data,"/distance_breakpoints.RData"))



F1E<-ggplot(gender_distance, aes(x=age, y=distance)) +
  annotate('text', x = 13, y = 10, color='grey50', size = 3, label = 'Phase 1') +
  annotate('text', x = 30, y = 5, color='grey50', size = 3,label = 'Phase 2') +
  annotate('text', x = 50, y = 10, color='grey50', size = 3,label = 'Phase 3') +
  annotate('text', x = 65, y = 10, color='grey50', size = 3,label = 'Phase 4') +
  annotate('text', x = 75, y = 10, color='grey50', size = 3,label = 'Phase 5') +
  geom_line(data=distance_predictions, aes(x=age, y=predicted, colour='SLR'), size = 1) +
  geom_vline(data=data.frame(age = distance_model$psi[, "Est."]), aes(xintercept=age, linetype='breakpoints'), size = 1) +
  geom_point() +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(x= 'Age (years)',
       y= str_wrap(width = 25, string = 'Distance between Males and Females (AU)',),
       colour='Fit:',
       linetype='Breakpoints:') +
  scale_linetype_manual(values = c('breakpoints' = 'dashed', 'fit' = 'solid'))
ggsave(filename = paste0(dir_figures,'figure1e_distance_phases.pdf'))

#####  Figure 1F Generation #####
## phases distance analysis

# Ensure breakpoints are sorted and include min/max age
breaks <- c(-Inf, sort(distance_breakpoints), Inf)
# Generate labels: phase_1, phase_2, ...
labels <- paste0("phase_", seq_len(length(breaks) - 1))
# Add phase column based on which age interval it falls into
gender_distance$phase <- cut(
  gender_distance$age,
  breaks = breaks,
  labels = labels,
  right = FALSE  # age == breakpoint will belong to the later phase
)

# Convert phase to character to avoid Summary.factor error
gender_distance$phase <- as.character(gender_distance$phase)

# All possible pairwise comparisons
comparisons <- combn(unique(gender_distance$phase), 2, simplify = FALSE)

F1F<-ggplot(gender_distance, aes(x = phase, y = distance, fill = phase)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6, color = "black") +
  stat_compare_means(
    method = "t.test",
    comparisons = comparisons,
    label = "p.signif",
    hide.ns = TRUE  # hide non-significant results
  ) +
  labs(
    x = 'Phase',
    y = 'Distance between males and females (AU)',
    fill = 'Phase'
  ) +
  royall_theme() +
  theme(legend.position = "none")
ggsave(filename = paste0(dir_figures,'figure1d_distance_phases_boxplot.pdf'))

#####  Figure 1G Generation #####
# volcano plot 
cos2 <- reshape2::dcast(cos2m, name ~ variable, value.var = "value")

# Now you can use the same syntax as before
top_dim1 <- sub(' \\(.*','', cos2[cos2$Dim.1 > 0.5, 'name'])
df2 = subset(df1, age>19 & age<41)
column_names = c('variable','p','effect_size')
stat_results = data.frame(matrix(nrow=0,ncol=length(column_names)))
names(stat_results) = column_names

vlist = names(df2)[grep('\\(',names(df2))]
r = 1
for(v in vlist){
  x = df2[df2$gender=='Male',v]
  y = df2[df2$gender=='Female',v]
  stat_results[r,'variable'] = v
  stat_results[r,'p'] = t.test(x,y)$p.value
  stat_results[r,'effect_size'] = (mean(x) - mean(y)) / sd(c(x,y))
  r = r + 1
}
stat_results$p.adj = p.adjust(stat_results$p, method='bonferroni')
stat_results$effect = 'ns'
stat_results[which(stat_results$effect_size>0 & stat_results$p.adj<0.05),"effect"] <- "up"
stat_results[which(stat_results$effect_size<0 & stat_results$p.adj<0.05),"effect"] <- "down"

stat_results$abs_effect_size = abs(stat_results$effect_size)
top_effect = sub(' \\(.*','',stat_results[order(stat_results$abs_effect_size, decreasing=T),'variable'][1:13])

top_dim1 = sub(' \\(.*','',cos2[cos2$Dim.1>0.5,'name'])

stat_results$variable = sub(' \\(.*','',stat_results$variable) 
stat_results$d = -log10(stat_results$p.adj)

cols = c("up" = "#ff4545", "down" = "#5072ff", "ns" = "grey50") 
g_volcano = ggplot(stat_results, aes(x=effect_size,y=-log10(p.adj+(1e-300)), colour = effect)) +
  geom_point() +
  geom_label_repel(aes(label=variable), max.overlaps = 20,
                   size=2, fill =fill_alpha('white',0.4), colour="grey35", 
                   box.padding = 0.5, label.padding = 0.15, point.padding = 0,
                   force = 2, max.time = 1,
                   na.rm = T, min.segment.length=0) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed") +
  xlim(-(max(abs(stat_results$effect_size))),(max(abs(stat_results$effect_size)))) +
  scale_colour_manual(values = cols) +
  labs(x = "Effect size (Cohen's d)",
       y = expression('-'*log['10 '] *'(adjusted p value + 1e'^-300*')')) +
  royall_theme() +
  royall_legend_inside()+
  theme(legend.position.inside = c(0.2,0.8)) +
  scale_color_manual(labels = c("High in Females", "ns",'High in Males'), values = c('#F8766D', "grey50",'#00BFC4')) 

ggsave(filename = paste0(dir_figures,'figure1g_volcano.pdf'))

F1G<-g_volcano

#####  Figure 1I Generation ##### ----

## sup, menopause
df_menopause = read.csv(paste0(dir_data,'data_menopause_status.csv'))

# Step 2: Count % of menopause per age
menopause_summary <- df_menopause %>%
  group_by(age) %>%
  summarise(
    total = n(),
    menopause_count = sum(reason_label == "Menopause"),
    menopause_pct = 100 * menopause_count / total
  )
menopause_summary = merge(menopause_summary, gender_distance, by='age', all.x = TRUE)
meno<-ggplot(menopause_summary, aes(x=age, y=distance, colour=menopause_pct)) +
  geom_point() +
  royall_theme() +
  theme(legend.position = 'right') +
  labs(x= 'Age (years)',
       y= str_wrap(width = 25, string = 'Distance between Males and Females (AU)',),
       colour='% menopause') +
  scale_color_gradient(low='orange',high='blue')


ggsave(filename = paste0(dir_figures,'figure1i_menopause.pdf'))

F1I<-meno


#####  Figure 1H Generation #####
#distance to centre

compute_gender_distance_from_centre <- function(data, x = "Dim.1", y = "Dim.2") {}
df = coords_predicted
x = "Dim.1"
y = "Dim.2"
cols = c('age',x,y)
df_female = df[df$gender=='Female', cols]
df_female = df_female[order(df_female$age), ]
names(df_female) = c('age', 'female_1', 'female_2')
df_male = df[df$gender=='Male', cols]
df_male = df_male[order(df_male$age), ]
names(df_male) = c('age', 'male_1', 'male_2')
df = merge(df_male, df_female, by='age')
df = df %>%
  mutate(
    centre_1 = (female_1 + male_1) / 2,
    centre_2 = (female_2 + male_2) / 2,
    dist_male_to_centre   = sqrt((centre_1 - male_1)^2 + (centre_2 - male_2)^2),
    dist_female_to_centre = sqrt((centre_1 - female_1)^2 + (centre_2 - female_2)^2),
    dist_male_to_centre_0   = sqrt((lag(centre_1) - male_1)^2 + (lag(centre_2) - male_2)^2),
    dist_male_to_centre_1   = dist_male_to_centre_0 - lag(dist_male_to_centre),
    dist_female_to_centre_0 = sqrt((lag(centre_1) - female_1)^2 + (lag(centre_2) - female_2)^2),
    dist_female_to_centre_1 = dist_female_to_centre_0 - lag(dist_female_to_centre)
  )

df_distance = rbind(data.frame('age'=df$age,
                               'gender'='Female',
                               'distance'=df[,'dist_female_to_centre_1']),
                    data.frame('age'=df$age,
                               'gender'='Male',
                               'distance'=df[,'dist_male_to_centre_1']))
df_distance$gender = as.factor(df_distance$gender)
# Adding the phases
df_distance$phase <- cut(
  df_distance$age,
  breaks = breaks,
  labels = labels,
  right = FALSE  # age == breakpoint will belong to the later phase
)

F1H<-ggplot(df_distance, aes(x=age,y=distance,fill=gender)) +
  geom_bar(stat='identity',position='identity',alpha=0.5) +
  labs(fill='Gender:',
       x= 'Age (years)',
       y= str_wrap(width = 25, string = "distance to previous years midpoint (AU)"))+
  royall_theme() +
  royall_legend_inside() +
  guides(fill = guide_legend(nrow = 1)) +
  annotate('text', x = 13, y = 1, color='grey50', size = 3, label = 'Phase 1') +
  annotate('text', x = 30, y = 1, color='grey50', size = 3,label = 'Phase 2') +
  annotate('text', x = 50, y = 1, color='grey50', size = 3,label = 'Phase 3') +
  annotate('text', x = 65, y = 1, color='grey50', size = 3,label = 'Phase 4') +
  annotate('text', x = 75, y = 1, color='grey50', size = 3,label = 'Phase 5') +
  geom_vline(data=data.frame(age = distance_model$psi[, "Est."]), aes(xintercept=age, linetype='breakpoints'), size = 1, alpha=0.2) 
ggsave(filename = paste0(dir_figures,'figure1h_age.pdf'))

#####  Figure 1J Generation #####
# Adding the phases
coords_predicted$phase <- cut(
  coords_predicted$age,
  breaks = breaks,
  labels = labels,
  right = FALSE  # age == breakpoint will belong to the later phase
)

eigenvalues = get_eig(data.pca)[1:2,2]
coords_predicted = calculate_weighted_speed_by_group(coords_predicted,
                                                     group_col = 'gender',
                                                     w_x = eigenvalues[1],
                                                     w_y = eigenvalues[2])

F1J<-ggplot(coords_predicted, aes(x=age,y=speed, colour=gender)) +
  annotate('text', x = 13, y = 6, color='grey50', size = 3, label = 'Phase 1') +
  annotate('text', x = 30, y = 6, color='grey50', size = 3,label = 'Phase 2') +
  annotate('text', x = 50, y = 6, color='grey50', size = 3,label = 'Phase 3') +
  annotate('text', x = 65, y = 6, color='grey50', size = 3,label = 'Phase 4') +
  annotate('text', x = 80, y = 6, color='grey50', size = 3,label = 'Phase 5') +
  geom_vline(data=data.frame(age = distance_model$psi[, "Est."]), aes(xintercept=age, linetype='breakpoints'), size = 1, alpha=0.2) +
  geom_point()+
  geom_line() +
  labs(x= 'Age (years)',
       y= str_wrap(width = 25, string = 'Weighted Euclidean Pace (AU)')) +
  royall_theme() +
  royall_legend_inside() +
  guides(colour = guide_legend(nrow = 2),
         shape = guide_legend(nrow = 1)) +
  scale_linetype_manual(values = c('breakpoints' = 'dashed', 'fit' = 'solid'))

ggsave(filename = paste0(dir_figures,'figure1j_speed.pdf'))



##### Figure Compiler #####

fix_title <- theme(
  plot.title.position = "plot",
  plot.title = element_text(hjust = 0.5, size = 14, margin = margin(b = 10))
)

F1 <- arrangeGrob(
  F1A + ggtitle("A") + fix_title,
  F1B + ggtitle("B") + fix_title,
  F1C + ggtitle("C") + fix_title,
  F1D + ggtitle("D") + fix_title,
  F1E + ggtitle("E") + fix_title,
  F1F + ggtitle("F") + fix_title,
  F1G + ggtitle("G") + fix_title,
  F1H + ggtitle("H") + fix_title,
  F1I + ggtitle("I") + fix_title,
  F1J + ggtitle("J") + fix_title,
  ncol = 2
)

Supp_F1 <- arrangeGrob(
  SF1A + ggtitle("A") + fix_title,
  SF1B + ggtitle("B") + fix_title,
  SF1Ca + ggtitle("C(i)") + fix_title,
  SF1Cb + ggtitle("C(ii)") + fix_title,
  plot_blank + ggtitle("C(ii)") + fix_title,
  g_etd_robustness + ggtitle("E") + fix_title,
  ncol = 2
)


ggsave(filename = paste0(dir_figures,'Full Figure 1.pdf'), plot = F1,width = 15, height = 20, dpi = 300)

ggsave(filename = paste0(dir_figures,'Full Supplementary Figure 1.pdf'), plot = Supp_F1,width = 15, height = 20, dpi = 300)
