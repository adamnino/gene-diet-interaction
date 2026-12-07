############################################################################################################# 3.
##### 3. Diet - Imputation (Fig.S3) 
setwd("~/Desktop")
rm(list=ls())
library(tidyverse)
library(dplyr)
library(ggplot2)
library(VIM) # 3.2 - KNN imputation 
diet <- read.csv("diet_raw.csv")

############################################################################################################# 3.1
####################### 3.1 Investigating missingness ##########################
Ncc_diet <- tibble(
  Status = c("Incomplete", "Complete"),
  Count = table(complete.cases(diet)),
  Percent = round(100 * table(complete.cases(diet)) / nrow(diet), 2))
Ncc_diet # 0.32% incomplete
cat("\nOverall missingness:", round(100 * sum(is.na(diet)) / prod(dim(diet)), 2), "%\n\n") # overall missingness is 0.06%

############################################################################################################# 3.2
###################### 3.2 Imputation, Diagnostics - Fig.S3 ####################
set.seed(5)
imp <- kNN(diet, k = 5)

imp_clean <- imp[, 1:ncol(diet)]

imp_clean %>%
  summarise(across(everything(), ~ sum(is.na(.))))

##  Diagnostic plot
imp_flags <- imp[, grep("_imp$", names(imp))] # identify imputed values

imp_clean$Data <- imp_flags[, "Protein_imp"] # mark imputed value

imp_clean$Data <- ifelse(imp_clean$Data, "Imputed", "Observed")

ggplot(imp_clean, aes(x = "", y = Protein, color = Data)) +
  geom_jitter(width = 0.2, size = 3) +
  labs(title = "Stripplot of imputed diet data using KNN imputation",
       y = "Total protein", x = "") +
  scale_color_manual(values = c("Observed" = "darkblue", "Imputed" = "orange")) +
  theme_minimal() # Fig.S3

imp_clean <- imp_clean[,-6]

# write.csv(imp_clean, "~/Desktop/diet_clean.csv", row.names = FALSE)