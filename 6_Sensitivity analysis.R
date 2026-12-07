############################################################################################################# 6.
###### 6. Sensitivity analysis: energy-adjusted protein and carbohydrate intakes (Fig.1&S5; Table S7&8)
setwd("~/Desktop")
rm(list=ls())
library(dplyr)
library(broom)
df <- read.csv("final_data.csv")
df$Protein_AMDR <- (df$Protein*4/df$Tot..energy*100) # 10-35
df$Carbs_AMDR <- (df$Carbs.*4/df$Tot..energy*100) # 45-65
df$Fat_AMDR <- (df$Fat*9/df$Tot..energy*100) # 20-35
df$LDL_HDL <- df$LDL/df$HDL
df$IR <- df$Insulin*df$Glucose/22.5

df <- df %>%
  mutate(across(c(2:4,26), as.factor),
         across(c(5:21,25,27:32), as.numeric),
         across(1, as.character)) %>%
  mutate(across(c("TG","Glucose","HbA1c","Insulin","Tot._PA","IR"), ~ if(is.numeric(.)) log(.) else .))
############################################################################################################# 6.1
############# 6.1 Continuous GRS × energy-adjusted diet - Table S7 #############
## Regress each macronutrient on total energy intake (the residual method)
protein_energy_model <- lm(Protein ~ Tot..energy, data = df)
carb_energy_model <- lm(Carbs. ~ Tot..energy, data = df)
summary(protein_energy_model)
## Add the population mean back to residuals; keeps the adjusted variables on an approximately g/day scale.
df$Protein_adj <- residuals(protein_energy_model) + mean(df$Protein, na.rm = TRUE)
df$Carbs_adj <- residuals(carb_energy_model) + mean(df$Carbs., na.rm = TRUE)

# ## Check distributions
# hist(df$Protein_adj)
# hist(df$Carbs_adj)

## Same fully adjusted covariates as the main analysis; total energy remains in 
## the model, as commonly recommended with the residual method.
model_pro_hdl_adj <- lm(HDL ~ GRS * Protein_adj + Age + Race + Sex + Income + Tot._PA + Tot..energy + BMI, data = df)
model_pro_ratio_adj <- lm(LDL_HDL ~ GRS * Protein_adj + Age + Race + Sex + Income + Tot._PA + Tot..energy + BMI, data = df)
model_carb_ldl_adj <- lm(LDL ~ GRS * Carbs_adj + Age + Race + Sex + Income + Tot._PA + Tot..energy + BMI, data = df)

## Extract beta, 95% CI, and P-values into one table
extract_interaction <- function(model, term, outcome, diet) {
  coef_table <- summary(model)$coefficients
  ci <- confint(model, term, level = 0.95)
  data.frame(
    Outcome = outcome, Diet = diet,
    Beta = coef_table[term, "Estimate"],
    CI_lower = ci[1], CI_upper = ci[2],
    P_interaction = coef_table[term, "Pr(>|t|)"])}

sensitivity_continuous <- bind_rows(
  extract_interaction(model_pro_hdl_adj, "GRS:Protein_adj", "HDL-C", "Energy-adjusted protein"),
  extract_interaction(model_pro_ratio_adj, "GRS:Protein_adj", "LDL-C/HDL-C ratio", "Energy-adjusted protein"),
  extract_interaction(model_carb_ldl_adj, "GRS:Carbs_adj", "LDL-C", "Energy-adjusted carbohydrate"))

sensitivity_continuous <- sensitivity_continuous %>%
  mutate(FDR = p.adjust(P_interaction, method = "fdr")) # FDR correction

sensitivity_continuous # Table S7 

############################################################################################################# 6.2
################ 6.2 Stratified analysis - Fig.1&S5, Table S8 ##################
## Absolute protein and carbohydrate tertiles
cuts_pro. <- quantile(df$Protein, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)
df$Protein_tertile <- cut(df$Protein, breaks = cuts_pro., include.lowest = TRUE,
                          labels = c("Low (<59.37 g/day)",
                                     "Medium (59.37—70.45 g/day)",
                                     "High (>70.45 g/day)"))

cuts_carbs <- quantile(df$Carbs., probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)
df$Carbs_tertile <- cut(df$Carbs., breaks = cuts_carbs, include.lowest = TRUE,
                        labels = c("Low (<292.33 g/day)",
                                   "Medium (292.33—392.24 g/day)",
                                   "High (>392.24 g/day)"))

## Energy-adjusted protein and carbohydrate tertiles
cuts_pro_adj <- quantile(df$Protein_adj, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)

df$Protein_adj_tertile <- cut(df$Protein_adj, breaks = cuts_pro_adj, include.lowest = TRUE,
                              labels = c("Low (<57.48 g/day)",
                                         "Medium (57.48—68.11 g/day)",
                                         "High (>68.11 g/day)"))

cuts_carb_adj <- quantile(df$Carbs_adj, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)

df$Carbs_adj_tertile <- cut(df$Carbs_adj, breaks = cuts_carb_adj, include.lowest = TRUE,
  labels = c("Low (<362.01 g/day)",
             "Medium (362.01—397.22 g/day)",
             "High (>397.22 g/day)"))

## GRS category and covariates
df$GRS_category <- factor(
  ifelse(df$GRS <= median(df$GRS, na.rm = TRUE), "Low GRS", "High GRS"),
  levels = c("Low GRS", "High GRS"))

covariates <- c("Age", "Race", "Sex", "Income", "Tot._PA", "Tot..energy", "BMI")
covariates_no_BMI <- c("Age", "Race", "Sex", "Income", "Tot._PA", "Tot..energy") # sensitivity analysis without BMI

## Function to run GRS-group comparison within each tertile
run_stratified <- function(
    data, outcome, tertile_variable) {
  tertiles <- levels(data[[tertile_variable]])
  results <- lapply(tertiles, function(t) {
    dat_sub <- data[
      data[[tertile_variable]] == t &
        !is.na(data[[tertile_variable]]),]
    
    formula_model <- reformulate(c("GRS_category", covariates), response = outcome) # change Main (covariates); SA1 (covariates_no_BMI)
    
    fit <- lm(formula_model, data = dat_sub)
    coef_name <- "GRS_categoryHigh GRS"
    coefs <- summary(fit)$coefficients
    ci <- confint(fit, coef_name, level = 0.95)
    data.frame(
      Outcome = outcome,
      Tertile_variable = tertile_variable,
      Tertile = t,
      N = nobs(fit),
      Beta = coefs[coef_name, "Estimate"],
      CI_lower = ci[1], CI_upper = ci[2],
      P_value = coefs[coef_name, "Pr(>|t|)"])})
  bind_rows(results)}

## Protein tertiles
pro_hdl <- run_stratified(
  data = df, outcome = "HDL", tertile_variable = "Protein_tertile") # change Protein_adj_tertile; Protein_tertile
pro_ratio <- run_stratified(
  data = df, outcome = "LDL_HDL", tertile_variable = "Protein_tertile") # change Protein_adj_tertile; Protein_tertile

## Carbohydrate tertiles
carb_ldl <- run_stratified(
  data = df, outcome = "LDL", tertile_variable = "Carbs_tertile") # change Carbs_adj_tertile; Carbs_tertile

stratified <- bind_rows(pro_hdl, pro_ratio, carb_ldl) %>% 
  mutate(FDR = p.adjust(P_value, method = "fdr"))
View(stratified) # Main analysis - Table S8; Fig.1&S5

stratified_no_BMI <- stratified
View(stratified_no_BMI) # Sensitivity analysis 1 - Table S8; Fig.S5

stratified_adj <- stratified
View(stratified_adj) # Sensitivity analysis 2 - Table S8; Fig.S5

table(df$Protein_adj_tertile, df$GRS_category) # Table S8
table(df$Carbs_adj_tertile, df$GRS_category) # Table S8

############################################################################################################# 6.3
###### 6.3 Overlap between energy-adjusted low carbs and protein tertiles ######
overlap_table_original <- table(Protein = df$Protein_tertile, Carbohydrate = df$Carbs_tertile)
overlap_table_original
round(prop.table(overlap_table_original) * 100, 1)

## New overlap
overlap_table_adj <- table(Protein = df$Protein_adj_tertile, Carbohydrate = df$Carbs_adj_tertile)
overlap_table_adj # 21 ppl simultaneously in lowest protein and carbohydrate tertiles
round(prop.table(overlap_table_adj) * 100, 1) # 6.7% 
