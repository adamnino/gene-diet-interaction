############################################################################################################# 4.
##### 4. Merging all data 
setwd("~/Desktop")
rm(list=ls())
library(tidyverse)
library(dplyr)
cli <- read.csv("cli_clean.csv") 
diet <- read.csv("diet_clean.csv") 
life <- read.csv("life_clean.csv")
snp <- read.csv("snp_clean.csv") # 3 SNPs

############################################################################################################# 4.1
############################ 4.1 Merging all data ##############################
## Merged data containing clinical, diet, metabolites, and SNPs
dfs <- list(cli, life, diet, snp)
merged_data <- reduce(dfs, ~ left_join(.x, .y, by = "ID"))
merged_data  %>% summarise(across(everything(), ~ sum(is.na(.)))) %>% sum()

merged_data <- merged_data %>%
  mutate(
    BMI_group = case_when(
      BMI < 18.5 ~ "Underweight",
      BMI < 23.0 ~ "Normal",
      BMI < 27.5 ~ "Overweight",
      BMI >= 27.5 ~ "Obese"))

# write.csv(merged_data,"~/Desktop/final_data.csv", row.names=FALSE)