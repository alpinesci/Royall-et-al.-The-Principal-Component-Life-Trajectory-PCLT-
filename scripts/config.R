##### Setup #####
rm(list = ls())

library(ggplot2)
library(dplyr)
library(ggrepel)
library(gridExtra)
library(ggfortify)
library(factoextra)
library(stats)
library(rstatix)
library(segmented)
library(stringr)
library(ggpubr)
library(tidyr)
library(reshape2)
library(forcats)
library(rlang)
library(purrr)
library(grid)


# Set directories
dir_scripts = dirname(rstudioapi::getActiveDocumentContext()$path)
dir_root = dirname(dir_scripts)
dir_dependencies = paste0(dir_root,'/dependencies/')
dir_data = paste0(dir_root,'/data/')
if (!dir.exists(dir_data)) {
  dir.create(dir_data)
}
dir_results = paste0(dir_root,'/results/')
if (!dir.exists(dir_results)) {
  dir.create(dir_results)
}
dir_figures = paste0(dir_root,'/results/figures/')
if (!dir.exists(dir_figures)) {
  dir.create(dir_figures)
}
setwd(dir_data)

# Set seed
set.seed(42)

# Set parameter range for model exploration
params_npsi_values = 1:7
params_degrees = 1:7

# Set plot configurations
axis_text_size = 7
axis_title_size = 8
legend_text_size = 6
legend_title_size = 7
plot_margins = 0.5

royall_theme <- function(){ 
  font <- "sans"   #assign font family up front
  
  theme_minimal() %+replace%    #replace elements we want to change
    
    theme(
      
      #grid elements
      #panel.grid.major = element_blank(),    #strip major gridlines
      #panel.grid.minor = element_blank(),    #strip minor gridlines
      #axis.ticks = element_blank(),          #strip axis ticks
      
      #text elements
      plot.title = element_text(             
        family = font,                
        face = 'bold',            
        hjust = 0.5,              
        vjust = 0),               
      
      plot.subtitle = element_text(         
        family = font),               
      
      plot.caption = element_text(           
        family = font,                 
        hjust = 1),               
      
      axis.title = element_text(             
        family = font,
        size = axis_title_size),               
      
      axis.text = element_text(  
        family = font,
        size = axis_text_size),
      
      legend.text = element_text(
        family = font,  
        size=legend_text_size),
      
      legend.title = element_text(
        family = font,            
        size=legend_title_size),
      
      plot.margin = unit(
        c(plot_margins,plot_margins,plot_margins,plot_margins), "lines"),
      
      legend.position = "none"
      
    )
}
royall_legend_inside = function(){
  royall_theme() %+replace%    #replace elements we want to change
    theme(legend.position = "inside",
          legend.position.inside = c(0.5,0.8),
          legend.margin = margin(5, 5, 5, 5),
          #legend.key.spacing.x = unit(0, "pt"),
          #legend.key.spacing.y = unit(0, "pt"),
          legend.background = element_rect(fill = alpha("white",0.4), color=alpha('white',0),),
          legend.title=element_blank()
    )
}
# setting up colors
color_grad1 = 'yellow'
color_grad2 = 'blue'
# Colours
colours_list <- c(
  "Female"                    = "#F8766D",
  "Male"                      = "#008080",
  "Female (Full Cohort)"      = "#F8766D",
  "Female (Healthy Subset)"   = "#F5CCC9",
  "Female (Not Depressed Subset)"   = "#F5CCC9",
  "Female (Non-Smoker Subset)"   = "#F5CCC9",
  "Female (Non-Obese Subset)"   = "#F5CCC9",
  "Male (Full Cohort)"        = "#008080",
  "Male (Healthy Subset)"     = "#68D0D3",
  "Male (Non-Smoker Subset)"     = "#68D0D3",
  "Male (Not Depressed Subset)"     = "#68D0D3",
  "Male (Non-Obese Subset)"     = "#68D0D3",
  "polynomial"                = "#8da0cb",
  "segmented"                 = "#e78ac3",
  "total"                     = "#1f78b4",
  "nonchronic"                = "#1b9e77",
  'chronic'                   = "#d95f02",
  "Full Cohort"               = "#1f78b4",
  "Healthy Subset"            = "#1b9e77",
  "not_depressed Subset"            = "#1b9e77",
  "Normal Subset"            = "#1b9e77",
  "non-smoker Subset"            = "#1b9e77"
  
  
  
)

# Shapes
shapes_list <- c(
    "Female (Full Cohort)"      = 16,
    "Female (Healthy Subset)"   = 1,
    "Female (Non-Obese Subset)"   = 1,
    "Female (Non-Smoker Subset)"   = 1,
    "Female (Not Depressed Subset)"   = 1,
    "Male (Full Cohort)"        = 17,
    "Male (Healthy Subset)"     = 2,
    "Male (Non-Obese Subset)"     = 2,
    "Male (Non-Smoker Subset)"     = 2,
    "Male (Not Depressed Subset)"     = 2,
    "Male"                      = 21,
    "Female"                    = 24
)



#making blank plot
blank = data.frame('x'=1:1000,'y'=1:1000)
plot_blank = ggplot(blank, aes(x,y))+
  geom_point(colour ='white') +
  theme_void()

# this function changes the number of decimal places. purely for aesthetics.
scaleFUN1 = function(x) sprintf("%.1f", x)
scaleFUN2 = function(x) sprintf("%.2f", x)


# tidying up variables
keep_vars = c("alldata",'axis_text_size','axis_title_size','color_grad1','color_grad2', 'dir_data','descriptions', 'dir_scripts',
              'dir_results', 'dir_dependencies', 'dir_figures', 'laboratory_bloods', 'keep_vars',
              'legend_text_size','legend_title_size','plot_blank','plot_margins','royall_legend_inside',
              'royall_theme','scaleFUN1','scaleFUN2','speed','vlist','vlist_all','vlist_bloods',
              'shapes_list','colours_list','blood_pressure_pulse','body_measures','weights_2Y',
              'params_npsi_values', 'params_degrees')

rm(list=setdiff(ls(), keep_vars))
