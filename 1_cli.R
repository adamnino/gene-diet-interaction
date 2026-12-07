############################################################################################################# 1.
##### 1. Clinical - Imputation (Table S1; Fig.S2) 
setwd("~/Desktop")
rm(list=ls()) 
library(tidyverse)
library(dplyr)
library(ggplot2) 
library(reshape2)
library(VIM) # 1.2 - KNN imputation 
cli <- read.csv("cli_raw.csv")
cli <- cli %>% 
  mutate(across(2:5, as.factor)) %>% 
  mutate(across(c(7:18), as.numeric)) %>% 
  mutate(across(1, as.character))

############################################################################################################# 1.1
################## 1.1 Investigating missingness - Table S1 ####################
Ncc_cli <- tibble(
  Status = c("Incomplete", "Complete"),
  Count = table(complete.cases(cli)),
  Percent = round(100 * table(complete.cases(cli)) / nrow(cli), 2))
Ncc_cli # 0.32% incomplete.
cat("\nOverall missingness:", round(100 * sum(is.na(cli)) / prod(dim(cli)), 2), "%\n\n") # overall missingness is 0.02%

############################################################################################################# 1.2
###################### 1.2 Imputation, Diagnostics - Fig.S2 ####################
set.seed(5)
imp <- kNN(cli, k = 5)

imp_clean <- imp[, 1:ncol(cli)]

imp_clean %>%
  summarise(across(everything(), ~ sum(is.na(.))))

## Diagnostic plot
imp_flags <- imp[, grep("_imp$", names(imp))] # identify imputed values

imp_clean$Data <- imp_flags[, "HDL_imp"] # mark imputed value

imp_clean$Data <- ifelse(imp_clean$Data, "Imputed", "Observed")

ggplot(imp_clean, aes(x = "", y = HDL, color = Data)) +
  geom_jitter(width = 0.2, size = 3) +
  labs(title = "Stripplot of imputed clinical data using KNN imputation",
       y = "HDL-C", x = "") +
  scale_color_manual(values = c("Observed" = "darkblue", "Imputed" = "orange")) +
  theme_minimal() # Fig.S2

imp_clean <- imp_clean[,-19]

# write.csv(imp_clean, "~/Desktop/cli_clean.csv", row.names = FALSE)