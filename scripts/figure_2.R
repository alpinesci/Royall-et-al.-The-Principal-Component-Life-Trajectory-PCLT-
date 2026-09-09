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

# Set params
min_age = 9
max_age = 94

# Knhanes ----
# Load preprocessed knhanes data
knhanes_data <- read.csv('data_knhanes.csv', check.names = FALSE)

# Load your curated variable list and normalize to lowercase
knhanes_vlist_df <- read.csv(paste0(dir_dependencies ,'dependency_curated_vars_knhanes.csv'))
knhanes_vlist_df$name <- tolower(knhanes_vlist_df$name)
knhanes_vlist_raw <- knhanes_vlist_df$name

knhanes_data = knhanes_data[knhanes_data$age >= min_age, ]
knhanes_data = knhanes_data[knhanes_data$age <= max_age, ]

vlist <- names(knhanes_data)
vlist <- setdiff(vlist, c("SEQN", "age", "gender"))

df1 = knhanes_data
df1 = df1[rowMeans(is.na(df1[vlist])) < 1, ] 
col_missing_pct <- colMeans(is.na(df1[, vlist, drop = FALSE]))
col_missing_pct
cols_to_keep <- names(col_missing_pct[col_missing_pct <= 0.5])
df1 <- df1[ ,c('SEQN','age','gender', cols_to_keep)]
df1 = na.omit(df1)
vlist = setdiff(names(df1), c('SEQN','age','gender'))

# Create grouping variable
df1$combine <- paste0(df1$age, "£", df1$gender)
df1m <- sapply(
  c('age', vlist),
  function(v) {
    tapply(df1[[v]], df1$combine, mean, na.rm = TRUE)
  }
)
df1m <- as.data.frame(df1m)
df1m$age <- round(df1m$age)
df1m$Group.1 = row.names(df1m)
df1m$gender_pop <- as.factor(sub(".*£", "", df1m$Group.1))
df1m$gender <- as.factor(sub("=.*", "", df1m$gender_pop))
df1m$population <- as.character(sub(".*=", "", df1m$Group.1))
combine_counts <- as.data.frame(table(df1$combine))
names(combine_counts) <- c("combine", "n")
df1m <- merge(df1m, combine_counts,
              by.x = "Group.1",
              by.y = "combine",
              all.x = TRUE)

# Add age labels
df1m <- add_age_labels(df1m, age_col = "age", label_col = "age_label")
df1m[df1m$age==9,'age_label'] <- '9'
df1m[df1m$age==11,'age_label'] <- '11'

vlist_remaining = setdiff(vlist[vlist %in% names(df1m)], c('age','gender','age_label'))
data <- df1m[, vlist_remaining]
row.names(data) <- df1m[, "Group.1"]

data <- data[, which(sapply(data, function(x) var(x, na.rm = TRUE)) > 0)]

data.pca <- prcomp(data, scale. = T)

g_pca_blood_k <- autoplot(data.pca, data = df1m, shape = 'gender', 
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


coords <- get_coords(data.pca, n_dimensions = 2, df1m)
coords_kh = coords

cos2m = get_cos2_melted(data.pca, dims = c(1, 2))
g_cos2_k = ggplot(cos2m, aes(x=variable,y=forcats::fct_rev(name),fill=value)) +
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


g_scree_k <- fviz_eig(data.pca, 
                 addlabels = TRUE)

# Load data
setwd(dir_data)
laboratory_bloods = read.csv('data_laboratory_bloods.csv', check.names = FALSE)
# Initialize data frame
vlist_knh = vlist
vlist_nh = knhanes_vlist_df[knhanes_vlist_df$description %in% vlist, 'nh_description']
vlist = vlist_nh
df1 = laboratory_bloods[,c('SEQN', "age", "gender", vlist)]
# Create grouping variable
df1$combine <- paste0(df1$age, "£", df1$gender)
# Run PCA
result_list <- aggregate_and_pca(df1, vlist, fun = mean, weights = NULL)

df1m <- result_list[[1]]
data.pca <- result_list[[2]]

#####   Figure 1A Generation #####
# Create PCA plot
g_pca_blood_n <- autoplot(data.pca, data = df1m, shape = 'gender', 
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

coords <- get_coords(data.pca, n_dimensions = 2, df1m)
coords_nh = coords

cos2m = get_cos2_melted(data.pca, dims = c(1, 2))
g_cos2_n = ggplot(cos2m, aes(x=variable,y=forcats::fct_rev(name),fill=value)) +
  geom_tile(width=1,height=1) +
  scale_fill_gradient(low = "white",high="#5072ff") +
  labs(fill='cos2') +
  royall_theme() +
  theme(legend.position = 'right',
        axis.title = element_blank(),
        axis.text.x = element_text(angle = 0),
        legend.box.spacing = unit(0, "pt"),
  ) +
  guides(colour = guide_colourbar(position = "right"))

g_scree_n <- fviz_eig(data.pca, 
                 addlabels = TRUE)

# correlation plots -----
df_long <- bind_rows(
  coords_kh %>% mutate(source = "KN"),
  coords_nh %>% mutate(source = "NH")
) %>%
  pivot_longer(
    cols = c(Dim.1, Dim.2),
    names_to = "Dimension",
    values_to = "Value"
  ) %>%
  pivot_wider(
    names_from = source,
    values_from = Value
  )

g_dim_correlation = ggplot(df_long, aes(x = KN, y = NH)) +
  geom_point(alpha = 0.7) +
  facet_grid(Dimension ~ gender, scales = "free") +
  stat_cor(
    method = "spearman",
    aes(label = paste0("ρ = ", round(after_stat(r), 2))),
    label.x.npc = "left",
    label.y.npc = "top",
    size = 3
  ) +
  labs(
    title = "KN vs NH (Spearman Correlation)",
    x = "KN",
    y = "NH"
  ) +
  theme_minimal()


# Combine into one plot ----
fix_title <- theme(
  plot.title.position = "plot",
  plot.title = element_text(hjust = 0.5, size = 14, margin = margin(b = 10))
)

F1 <- arrangeGrob(
  g_pca_blood_n + ggtitle("A") + fix_title,
  g_pca_blood_k + ggtitle("B") + fix_title,
  g_cos2_n + ggtitle("C") + fix_title,
  g_cos2_k + ggtitle("D") + fix_title,
  g_scree_n + ggtitle("E") + fix_title,
  g_scree_k + ggtitle("F") + fix_title,
  g_dim_correlation + ggtitle("G") + fix_title,
  ncol = 2
)

ggsave(filename = paste0(dir_figures,'Full Figure 2.pdf'),
       plot = F1,width = 15, height = 20, dpi = 300, device = cairo_pdf)

