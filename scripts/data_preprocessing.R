rm(list = ls())
while (!is.null(dev.list()))  dev.off()

library(haven)
library(dplyr)

dir_scripts = dirname(rstudioapi::getActiveDocumentContext()$path)
dir_root = dirname(dir_scripts)
dir_data = paste0(dir_root,'/data/')
dir_dependencies = paste0(dir_root,'/dependencies/')

setwd(dir_data)

data_file_table = read.csv(paste0(dir_dependencies,  'dependency_xpt_data_files.csv'))

# Create demographics dataframe ----
demographics_filelist = data_file_table[data_file_table$group == 'demographics', 'file']
demographics_vlist = read.csv(paste0(dir_dependencies, 
                                     'dependency_curated_vars_demo.csv'))

df_demo = NULL
for(f in demographics_filelist){
  df = read_xpt(f)
  df = df[,demographics_vlist$name]
  if(is.null(df_demo)){
    df_demo = df
  } else {
    df_demo = rbind(df_demo, df)
  }
}

for(c in names(df_demo)){
  if(c %in% demographics_vlist$name){
    names(df_demo)[names(df_demo) == c] <- demographics_vlist$description[demographics_vlist$name == c]
  }
}
# Convert gender to string
df_demo$gender <- factor(df_demo$gender, 
                         levels = c(1, 2), 
                         labels = c("Male", "Female"))
rm('df') # tidy up

# Create laboratory data frame ----
laboratory_filelist = sort(data_file_table[data_file_table$group == 'laboratory_bloods', 'file'])
laboratory_filelist_I  = laboratory_filelist[grepl('_I.xpt', laboratory_filelist, ignore.case = T)]
laboratory_filelist_H  = laboratory_filelist[grepl('_H.xpt', laboratory_filelist, ignore.case = T)]
# Load the curated variable list that has already been filtered for collinearity and missingness
laboratory_vlist = read.csv(paste0(dir_dependencies, 'dependency_curated_vars_laboratory_blood.csv'))

df_lab_all = NULL
for(filelist in list(laboratory_filelist_I, laboratory_filelist_H)){
  df_lab_part = NULL
  for(file in filelist){
    df = read_xpt(file)
    cols = c('SEQN', laboratory_vlist$name[laboratory_vlist$name %in% names(df)])
    df = df[,cols]
    if(is.null(df_lab_part)){
      df_lab_part = df
    } else {
      df_lab_part = merge(df_lab_part, df, by='SEQN', all.x = T, all.y = T)
    }
  }
  if(is.null(df_lab_all)){
    df_lab_all = df_lab_part
  } else {
    df_lab_all = rbind(df_lab_all, df_lab_part)
  }
}
for(c in names(df_lab_all)){
  if(c %in% laboratory_vlist$name){
    names(df_lab_all)[names(df_lab_all) == c] <- laboratory_vlist$description[laboratory_vlist$name == c]
  }
}
rm('df_lab_part') # tidy up 

# Merge demographics and laboratory dataframes and remove NAs
df_laboratory_bloods = merge(df_demo, df_lab_all, by='SEQN', all.x = T, all.y = F)
df_laboratory_bloods = na.omit(df_laboratory_bloods)
# Save data
write.csv(df_laboratory_bloods, 'data_laboratory_bloods.csv', row.names = F)

# Create diseae data frame ----
chronic_disease_table = read.csv(paste0(dir_dependencies, "dependency_chronic_conditions.csv"))
disease_cols = chronic_disease_table[chronic_disease_table$chronic_condition_cdc==1,"nhanes_col"]
disease_file_list = sort(data_file_table[data_file_table$group == 'disease', 'file'])

for(f in disease_file_list){
  df = read_xpt(f)
  cols = c('SEQN',disease_cols[which(disease_cols %in% names(df))])
  df = df[ ,cols]
  if(grepl('DIQ',f)){
    if(!exists('df_disease_DIQ')){
      df_disease_DIQ = df
    } else {
      df_disease_DIQ = rbind(df_disease_DIQ, df)
    }
  } else if(grepl('MCQ',f)){
    if(!exists('df_disease_MCQ')){
      df_disease_MCQ = df
    } else {
      df_disease_MCQ = rbind(df_disease_MCQ, df)
    }
  }
}
df_disease = merge(df_disease_DIQ, df_disease_MCQ, by='SEQN', all=T)
df_disease[-1][df_disease[-1]>1] = NA
df_disease$has_disease = as.character(rowSums(df_disease[,2:ncol(df_disease)], na.rm = T))
df_disease[df_disease$has_disease!='0',"has_disease"] = 'chronic'
df_disease[df_disease$has_disease=='0',"has_disease"] = 'nonchronic'
write.csv(df_disease, 'data_chronic_disease_status.csv', row.names = F)

# Create menopause data frame ----
menopause_file_list = sort(data_file_table[data_file_table$group == 'menopause', 'file'])
df_menopause = NULL
for(f in menopause_file_list){
  df = read_xpt(f)
  df = df[,c('SEQN','RHD043')]
  if(is.null(df_menopause)){
    df_menopause = df
    i = 1
  } else {
    df_menopause = rbind(df_menopause, df)
  }
}
# Renmae columns
names(df_menopause) = c('SEQN', 'reason_no_period')
# Merge with demographics data from df_laboratory bloods to keep individuals of interest
df_menopause = merge(df_laboratory_bloods[,names(df_demo)], df_menopause, by='SEQN', all.x = TRUE, all.y = FALSE)
# Keep women only
df_menopause = df_menopause[which(df_menopause$gender=='Female' & !is.na(df_menopause$gender)),]
# Recode reason_no_period
df_menopause <- df_menopause %>%
  mutate(
    reason_label = case_when(
      is.na(reason_no_period) ~ "Has Periods",
      reason_no_period == 1 ~ "Pregnancy",
      reason_no_period == 2 ~ "Breast feeding",
      reason_no_period == 3 ~ "Hysterectomy",
      reason_no_period == 7 ~ "Menopause",
      TRUE ~ NA_character_  # Drop all other codes (9, 77, 99)
    )
  ) %>%
  filter(!is.na(reason_label))
# Save data
write.csv(df_menopause, 'data_menopause_status.csv', row.names = F)

# Create body measures data frame ----
body_measures_filelist = data_file_table[data_file_table$group == 'body_measures', 'file']
body_measures_vlist = read.csv(paste0(dir_dependencies, 
                                      'dependency_curated_vars_body_measures.csv'))

df_body_measures = NULL
for(f in body_measures_filelist){
  df = read_xpt(f)
  cols = body_measures_vlist$name[body_measures_vlist$name %in% names(df)]
  df = df[,cols]
  if(is.null(df_body_measures)){
    df_body_measures = df
  } else {
    df_body_measures = rbind(df_body_measures, df)
  }
}
df_body_measures$bmi = df_body_measures$BMXWT / ((df_body_measures$BMXHT / 100)^2)
for(c in names(df_body_measures)){
  if(c %in% body_measures_vlist$name){
    names(df_body_measures)[names(df_body_measures) == c] <- body_measures_vlist$description[body_measures_vlist$name == c]
  }
}
# Save data
write.csv(df_body_measures, 'data_body_measures.csv', row.names = F)

# Create prescription medication/drug data frame ----
drug_filelist = data_file_table[data_file_table$group == 'drugs', 'file']

df_drugs = NULL
for(f in drug_filelist){
  df = read_xpt(f)
  df = df[,c('SEQN','RXDCOUNT')]
  df = df[!duplicated(df$SEQN),]
  if(is.null(df_drugs)){
    df_drugs = df
  } else {
    df_drugs = rbind(df_drugs, df)
  }
}
df_drugs$drug_count = df_drugs$RXDCOUNT
df_drugs[is.na(df_drugs$drug_count),'drug_count'] = 0
# Save data
write.csv(df_drugs, 'data_drug_counts.csv', row.names = F)

# Create smoking data frame ----

smoking_filelist = data_file_table[data_file_table$group == 'smoking', 'file']
status_vlist = c('SMQ020')

df_smoking <- bind_rows(
  lapply(smoking_filelist, function(f) read_xpt(file.path(dir_data, f)))
) %>%
  mutate(
    across(
      all_of(status_vlist),
      ~ case_when(
        is.na(.)        ~ "non-smoker",
        . %in% c(7, 9)  ~ NA_character_,
        . == 1          ~ "smoker",
        . == 2          ~ "non-smoker"
      )
    )
  )
df_smoking$status = df_smoking[[status_vlist[1]]]
df_smoking = df_smoking[!is.na(df_smoking$status),]
write.csv(df_smoking[,c('SEQN','status')], 'data_smoking_status.csv', row.names = F)

# Create depression data frame -----

depression_filelist = data_file_table[data_file_table$group == 'depression', 'file']

status_vlist <- names(read_xpt(file.path(dir_data, depression_filelist[1]))) |> setdiff("SEQN")

df_depression <- bind_rows(
  lapply(depression_filelist, function(f) read_xpt(file.path(dir_data, f)))
) %>%
  mutate(
    across(
      all_of(status_vlist),
      ~ na_if(., 7) |> na_if(9)
    )
  ) %>%
  # drop rows where ALL status variables are NA
  filter(!if_all(all_of(status_vlist), is.na)) %>%
  # sum values across status variables, ignoring NA
  mutate(
    status_sum = rowSums(across(all_of(status_vlist)), na.rm = TRUE)
  )

df_depression <- df_depression %>%
  mutate(
    status = if_else(status_sum >= 5, "depressed", "not_depressed", missing = "not_depressed")
  )
write.csv(df_depression[,c('SEQN','status')], 'data_depression_status.csv', row.names = F)
  
# Create knhanes data frame ----
# Load your curated variable list and normalize to lowercase
knhanes_vlist_df <- read.csv(paste0(dir_dependencies, 'dependency_curated_vars_knhanes.csv')
)
knhanes_vlist_df$name <- tolower(knhanes_vlist_df$name)
knhanes_vlist_raw <- knhanes_vlist_df$name
# remove he_u variables (urine variables)
knhanes_vlist_raw = knhanes_vlist_raw[!grepl('he_u',knhanes_vlist_raw)]  
# remove metals and parathyroid hormone, due to missingness and lack of biological relevance
removelist = c('he_cd', 'he_hg', 'he_ni', 'he_pb', 'he_zn', 'he_mn', 'he_pth')  
knhanes_vlist_raw <- setdiff(knhanes_vlist_raw, removelist)

# List SAS files
filelist <- list.files(path = dir_data,
                       pattern = ".sas7bdat", full.names = TRUE)

# Initialize list to store dataframes
all_data <- list()
# Loop over each SAS file
for(file in filelist){
  # Read SAS file with Korean encoding
  data <- read_sas(file, encoding = "CP949")
  # Normalize column names to lowercase
  colnames(data) <- tolower(colnames(data))
  # Keep only columns in knhanes_vlist_raw
  # For columns not present, we will add them as NA
  missing_cols <- setdiff(knhanes_vlist_raw, colnames(data))
  if(length(missing_cols) > 0){
    data[missing_cols] <- NA
  }
  data <- data[, knhanes_vlist_raw, drop = FALSE]  # ensure column order matches curated list
  # Append to list
  all_data[[file]] <- data
}
# Merge all dataframes together (row bind)
knhanes_data <- bind_rows(all_data)
rm('all_data','data')
#  Drop rows with missingness in "id", "age", "sex"
knhanes_data <- knhanes_data %>%
  filter(!is.na(id) & !is.na(age) & !is.na(sex))
# Rename columns for clarity
for(c in names(knhanes_data)){
  if(c %in% knhanes_vlist_df$name){
    names(knhanes_data)[names(knhanes_data) == c] <- knhanes_vlist_df$description[knhanes_vlist_df$name == c]
  }
}
# Rename male and female values
knhanes_data$gender <- factor(knhanes_data$gender, 
                                    levels = c(1, 2), 
                                    labels = c("Male", "Female"))
# Save data
write.csv(knhanes_data, 'data_knhanes.csv', row.names = F)




