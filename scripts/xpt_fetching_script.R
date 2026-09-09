rm(list = ls())
library(rvest)
library(haven)
library(httr)
# Set directories
dir_scripts = dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(dir_scripts)
source(file.path(dir_scripts, "config.R"))
dir_root = dirname(dir_scripts)
dir_data = paste0(dir_root,'/data/')
dir_dependencies = paste0(dir_root,'/dependencies/')
setwd(dir_data)
# Read the NHANES data page
url <- "https://wwwn.cdc.gov/nchs/nhanes/search/datapage.aspx"
page <- read_html(url)

# Extract all links on the page
all_links <- page %>% 
  html_nodes("a") %>% 
  html_attr("href")

# Keep only links containting '.XPT' or '.xpt'
xpt_links <- all_links[grepl("\\.XPT$|\\.xpt$", all_links, ignore.case = TRUE)]

# Read the CSV file containing the list of required files
df_filelist<-read.csv(paste0(dir_dependencies, "dependency_xpt_data_files.csv"))
filelist = df_filelist$file

# Loop through each required file and download it
for(i in seq_along(filelist)){
  search_var = paste0('/', filelist[i])
  demo_link <- xpt_links[grepl(search_var, xpt_links, ignore.case = TRUE)][1]
  if (is.na(demo_link)) {
    stop(sprintf("Could not find XPT link for %s", filelist[i]))
  }

  # Download as binary as standard will download it as a .txt file
  full_url <- paste0("https://wwwn.cdc.gov", demo_link)

  # preserves binary preventing .txt formatting
  response <- GET(full_url, write_disk(filelist[i], overwrite = TRUE))
  stop_for_status(response)
  # Sanity check to ensure no corruption or parse issues
  data <- read_xpt(filelist[i])
  print(paste0("Current File Iteration ", filelist[i]))
}
