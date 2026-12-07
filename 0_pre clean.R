############################################################################################################# 0.
##### 0. Pre cleaning - clinical, diet, and genetic data 
setwd("~/Desktop")
rm(list=ls()) #clear all variables in workplace
library(tidyverse)
library(dplyr)
df <- read.csv("money_pre clean_recoded.csv")
  
############################################################################################################# 0.1
####################### 0.1 Clinical data pre cleaning #########################
cli <- df[,1:20]
cli %>% summarise(across(everything(), ~ sum(is.na(.)))) # 1 NA

## Check autism questionnaire 
cli_auti <- df[,c(1,39:88)] 
cli_auti %>% summarise(across(everything(), ~ sum(is.na(.))))

## Calculating the adult autism spectrum quotient (AQ)
## https://www.advancedassessments.co.uk/resources/Adult-Autism-Screening-Test-Scores.pdf
AQ <- cli_auti[,2:51]
key12 <- c(0,1,0,1,1,1,1,0,1,0,0,1,1,0,0,1,0,1,1,1,1,1,1,0,0,1,0,0,0,0,0,0,1,0,1,0,0,0,1,0,1,1,1,0,1,1,0,0,0,0)
key34 <- c(1,0,1,0,0,0,0,1,0,1,1,0,0,1,1,0,1,0,0,0,0,0,0,1,1,0,1,1,1,1,1,1,0,1,0,1,1,1,0,1,0,0,0,1,0,0,1,1,1,1)

score_df <- as.data.frame(
  sapply(1:50, function(q) {
    ifelse(AQ[[q]] %in% c(1,2), key12[q], key34[q])
  })
)

score_df$sum <- rowSums(score_df)
cli$AQ <- score_df$sum

# write.csv(cli,"~/Desktop/cli_raw.csv", row.names=FALSE)

############################################################################################################# 0.2
######################## 0.2 Genetic data pre cleaning #########################
snp <- df[,c(1,21:31)]

snp <- snp %>%
  mutate(across(where(is.character), ~ na_if(., "?")))
snp %>% summarise(across(everything(), ~ sum(is.na(.)))) # 10 NAs

# write.csv(snp,"~/Desktop/snp_raw.csv", row.names=FALSE)

############################################################################################################# 0.3
######################## 0.3 Diet data pre cleaning ############################
diet <- df[,c(1,32:35)]
diet %>% summarise(across(everything(), ~ sum(is.na(.)))) # 1 NA

#write.csv(diet,"~/Desktop/diet_raw.csv", row.names=FALSE)

############################################################################################################# 0.4
####################### 0.4 Lifestyle data pre cleaning ########################
life <- df[,c(1,36:38)]
life %>% summarise(across(everything(), ~ sum(is.na(.))))

#write.csv(life,"~/Desktop/life_clean.csv", row.names=FALSE)