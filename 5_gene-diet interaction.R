############################################################################################################# 5.
###### 5. Study demographic characteristics, GRS-associated CMH outcomes, and gene-diet interaction (Table 1,S4-S7,9; Fig.1-3,S5)
setwd("~/Desktop")
rm(list=ls())
library(dplyr)
library(tidyverse)
library(ggplot2)
library(moments) # 5. - data normality
library(interactions) # 5.2&5.4 - interaction
library(broom) # 5.2-5.5 - tidy coefficient, SE, and p-value
library(patchwork) # 5.6 - combining figures
df <- read.csv("final_data.csv")
df$Protein_AMDR <- (df$Protein*4/df$Tot..energy*100) # 10-35
df$Carbs_AMDR <- (df$Carbs.*4/df$Tot..energy*100) # 45-65
df$Fat_AMDR <- (df$Fat*9/df$Tot..energy*100) # 20-35
df$LDL_HDL <- df$LDL/df$HDL
df$IR <- df$Insulin*df$Glucose/22.5

## Skewness and kurtosis; excess kurtosis = kurtosis−3
## https://pmc.ncbi.nlm.nih.gov/articles/PMC3591587/#B1; since our sample size is around 300,
##we use Abs_Kurtosis_Excess >= 4 to detect moderate-to-strong non-normality.
skew_vals <- sapply(df, function(x) if (is.numeric(x)) skewness(x, na.rm = TRUE) else NA)
kurt_vals <- sapply(df, function(x) if (is.numeric(x)) kurtosis(x, na.rm = TRUE) - 3 else NA)
normality_summary <- data.frame(
  Variable = names(df),
  Skewness = skew_vals,
  Abs_Skewness = abs(skew_vals),
  Kurtosis_Excess = kurt_vals,
  Abs_Kurtosis_Excess = abs(kurt_vals))

non_normal_vars <- normality_summary[
  (normality_summary$Abs_Skewness >= 2 | normality_summary$Abs_Kurtosis_Excess >= 4) &
    !is.na(normality_summary$Abs_Skewness),]

df <- df %>%
  mutate(across(c(2:4,26), as.factor),
         across(c(5:21,25,27:32), as.numeric),
         across(1, as.character)) %>%
  mutate(across(c("TG","Glucose","HbA1c","Insulin","Tot._PA","IR"), ~ if(is.numeric(.)) log(.) else .))

Malay <- df %>% filter(Race == 1)
Chinese <- df %>% filter(Race == 2) 
Indian <- df %>% filter(Race == 3)
############################################################################################################# 5.1
#### 5.1 CMH outcomes associated-SNPs (linear regression models) - Table S5 ####
## SNPs and risk alleles
risk_alleles <- c(rs12970134 = "A", rs1421085 = "C", rs2237892 = "C")
snp_names <- names(risk_alleles)

## Individual SNP associations with CMH outcomes
coef_p_snps_multi_outcomes <- function(data, risk_alleles) {
  outcomes <- c("HDL","LDL","TG","BMI","WC","SBP","DBP", "Insulin","HbA1c","Glucose","Cholesterol","LDL_HDL","IR")
  covariates <- c("Age","Sex","Race","Income", "Tot..energy","Tot._PA","BMI")
  results <- map_dfr(outcomes, function(outcome) {
    covs <- if (outcome == "BMI") setdiff(covariates, "BMI") else covariates
    map_dfr(names(risk_alleles), function(snp) {
      dosage <- vapply(data[[snp]], function(g) {
        if (is.na(g)) return(NA_real_)
        sum(strsplit(g, "")[[1]] == risk_alleles[[snp]])}, numeric(1))
      model_data <- data %>% mutate(allele_recode = dosage)
      model <- lm(reformulate(c("allele_recode", covs), outcome),
                  data = model_data)
      s <- summary(model)$coefficients["allele_recode", ]
      tibble(
        SNP = snp, outcome = outcome, N = nobs(model),
        beta = unname(s["Estimate"]),
        p_value = unname(s["Pr(>|t|)"]))})})
  results %>%
    mutate(FDR = p.adjust(p_value, method = "fdr"))} # FDR across all 39 tests

results_sig <- coef_p_snps_multi_outcomes(df, risk_alleles)
View(results_sig) # Table S5

############################################################################################################# 5.2.1
############# 5.2.1 	GRS associations with CMH outcomes - Table S6 #############
outcomes <- colnames(df[c(6:16,31,32)]) # 13 cardiometabolic health outcomes 
diet_vars <- colnames(df[c(19:21)]) # 3 dietary variables

## Define base covariate sets for models (when BMI is not an outcome, it is added as covariate in the function)
base_models <- list(
  Model1 = NULL, # no adjustment
  Model2 = c("Age", "Race", "Sex"),  # basic demographic 
  Model2.1 = c("Age", "Race", "Sex", "Income"),  # basic demographic + socialdemographic
  Model2.2 = c("Age", "Race", "Sex", "Tot._PA"),  # basic demographic + lifestyle
  Model2.3 = c("Age", "Race", "Sex", "Tot..energy"),  # basic demographic + dietary
  Model3 = c("Age", "Race", "Sex", "Income", "Tot._PA", "Tot..energy"), # Full adjustment 
  Model3.1 = c("Age", "Race", "Sex", "Income", "Tot._PA"), # basic + socialdemographic + lifestyle
  Model3.2 = c("Age", "Race", "Sex", "Income", "Tot..energy"), # basic + socialdemographic + dietary
  Model3.3 = c("Age", "Race", "Sex", "Tot._PA", "Tot..energy")) # basic + lifestyle + dietary

base_models_race <- list(
  Model1 = NULL, # no adjustment
  Model2 = c("Age", "Sex"),  # basic demographic 
  Model2.1 = c("Age", "Sex", "Income"),  # basic demographic + socialdemographic
  Model2.2 = c("Age", "Sex", "Tot._PA"),  # basic demographic + lifestyle
  Model2.3 = c("Age", "Sex", "Tot..energy"),  # basic demographic + dietary
  Model3 = c("Age", "Sex", "Income", "Tot._PA", "Tot..energy"), # Full adjustment 
  Model3.1 = c("Age", "Sex", "Income", "Tot._PA"), # basic + socialdemographic + lifestyle
  Model3.2 = c("Age", "Sex", "Income", "Tot..energy"), # basic + socialdemographic + dietary
  Model3.3 = c("Age", "Sex", "Tot._PA", "Tot..energy")) # basic + lifestyle + dietary

base_models_SA <- list(Model3 = c("Age", "Race", "Sex", "Income", "Tot._PA", "Tot..energy")) # sensitivity analysis without BMI, model 3 only
base_models_race_SA <- list(Model3 = c("Age", "Sex", "Income", "Tot._PA", "Tot..energy")) # sensitivity analysis without BMI and race, model 3 only

format_num <- function(x) ifelse(is.na(x), NA, 
                                 ifelse(abs(x) < 1e-5, sprintf("%.8f", x),
                                        ifelse(abs(x) < 1e-4, sprintf("%.7f", x),
                                               ifelse(abs(x) < 1e-3, sprintf("%.6f", x), sprintf("%.5f", x)))))

adjust_BMI <- TRUE   # change to FALSE for sensitivity analysis
results_main <- do.call(rbind, lapply(names(base_models), function(m) { # change adjust_BMI_TRUE (base_models; base_models_race); adjust_BMI_FALSE (base_models_SA, base_models_race_SA)
  base_covars <- base_models[[m]] # change adjust_BMI_TRUE (base_models; base_models_race); adjust_BMI_FALSE (base_models_SA, base_models_race_SA)
  do.call(rbind, lapply(outcomes, function(o) { 
    ## Conditionally add BMI to covariates if outcome is not BMI
    if(adjust_BMI && o != "BMI" && !is.null(base_covars)) {covars <- c(base_covars, "BMI")} 
    else {covars <- base_covars}
    
    ## Build formula
    if(!is.null(covars)) {formula_str <- paste(o, "~ GRS +", paste(covars, collapse="+"))} 
    else {formula_str <- paste(o, "~ GRS")}
    
    fit <- lm(as.formula(formula_str), data=df) # change df; Malay; Chinese; Indian
    coefs <- summary(fit)$coefficients
    ci <- confint(fit)
    coef_name <- "GRS" 
    if(coef_name %in% rownames(coefs)) {
      data.frame(Model=m, Outcome=o, 
                 Beta=format_num(coefs[coef_name,"Estimate"]),
                 CI=paste0("(", format_num(ci[coef_name,1]), ", ", format_num(ci[coef_name,2]), ")"),
                 P_value=format_num(coefs[coef_name,"Pr(>|t|)"]),
                 P_numeric=coefs[coef_name,"Pr(>|t|)"])} 
    else {data.frame(Model=m, Outcome=o, 
                     Beta=NA, CI=NA, P_value=NA, P_numeric=NA)}}))})) %>% 
  group_by(Model) %>% # FDR within each model for all outcomes
  mutate(FDR = sprintf("%.5f", p.adjust(P_numeric, method = "fdr"))) %>% filter(P_numeric < 0.05)

results_main_BMI <- results_main
View(results_main_BMI) # Table S6a&b
# results_main_noBMI <- results_main
# View(results_main_noBMI) # Table S6a&b

############################################################################################################# 5.2.2
########### 5.2.2 GRS × dietary intake interaction models - Table S7 ###########
adjust_BMI <- TRUE # change to FALSE for sensitivity analysis
results_interaction <- do.call(rbind, lapply(names(base_models), function(m) { # change base_models; adjust_BMI_FALSE (base_models_SA)
  base_covars <- base_models[[m]] # change base_models; adjust_BMI_FALSE (base_models_SA)
  do.call(rbind, lapply(outcomes, function(o) { 
    do.call(rbind, lapply(diet_vars, function(d) {
      ## Conditionally add BMI to covariates if outcome is not BMI
      if(adjust_BMI && o != "BMI" && !is.null(base_covars)) {covars <- c(base_covars, "BMI")} 
      else {covars <- base_covars}
      
      ## Build formula
      if(!is.null(covars)) {formula_str <- paste(o, "~ GRS *", d, "+", paste(covars, collapse="+"))} 
      else {formula_str <- paste(o, "~ GRS *", d)}
      
      fit <- lm(as.formula(formula_str), data=df)
      coefs <- summary(fit)$coefficients
      ci <- confint(fit)
      coef_name <- paste0("GRS:", d)
      if(coef_name %in% rownames(coefs)) {
        data.frame(Model=m, Outcome=o, Diet=d, 
                   Beta=format_num(coefs[coef_name,"Estimate"]),
                   CI=paste0("(", format_num(ci[coef_name,1]), ", ", format_num(ci[coef_name,2]), ")"),
                   P_interaction=format_num(coefs[coef_name,"Pr(>|t|)"]),
                   P_int_numeric=coefs[coef_name,"Pr(>|t|)"])} 
      else data.frame(Model=m, Outcome=o, Diet=d, 
                      Beta=NA, CI=NA, P_interaction=NA, P_int_numeric=NA)}))}))})) %>% 
  group_by(Model) %>% mutate(FDR=sprintf("%.3f", p.adjust(P_int_numeric, "fdr"))) %>% # FDR within each model for all outcomes
  filter(P_int_numeric < 0.05)

results_interaction_BMI <- results_interaction
View(results_interaction_BMI) # Table S7a-c
# results_interaction_noBMI <- results_interaction
# View(results_interaction_noBMI) # Table S7b&c

############################################################################################################# 5.2.3
#### 5.2.3 Sensitivity analysis: individual SNP × diet interactions - Table S7 ####
## SNP names and corresponding genes
gene_names <- c(rs12970134 = "MC4R", rs1421085 = "FTO", rs2237892 = "KCNQ1")

target_interactions <- tibble(
  Diet = c("Protein", "Protein", "Carbs."),
  Outcome = c("HDL", "LDL_HDL", "LDL")) # targeted diet-outcome combinations

covars_SNP <- c(base_models[["Model3"]], "BMI") # fully adjusted model

## Function for individual SNP × diet interaction models
run_snp_interactions <- function(data, risk_alleles, covars) {
  map_dfr(names(risk_alleles), function(snp) {
    ## Recode SNP according to the number of risk alleles
    dosage <- vapply(data[[snp]], function(g) {
      if (is.na(g)) return(NA_real_)
      sum(strsplit(as.character(g), "")[[1]] == risk_alleles[[snp]])}, numeric(1))
    model_data <- data %>%
      mutate(allele_recode = dosage)
    
    ## Run targeted diet-outcome interaction models
    map_dfr(seq_len(nrow(target_interactions)), function(i) {
      d <- target_interactions$Diet[i]
      o <- target_interactions$Outcome[i]
      formula_str <- paste(o, "~ allele_recode *", d, "+", paste(covars, collapse = " + "))
      fit <- lm(as.formula(formula_str), data = model_data)
      
      coef_name <- paste0("allele_recode:", d)
      tidy(fit, conf.int = TRUE) %>%
        filter(term == coef_name) %>%
        transmute(Gene = unname(gene_names[[snp]]), SNP = snp, Risk_allele = risk_alleles[[snp]],
          Outcome = o, Diet = d, N = nobs(fit), Beta = estimate, CI_lower = conf.low,
          CI_upper = conf.high, P_interaction = p.value)})}) %>%
    ungroup() %>%
    mutate(FDR = p.adjust(P_interaction, method = "fdr"))}

results_snp_interaction_BMI <- run_snp_interactions(df, risk_alleles, covars_SNP)

results_snp_interaction_table <- results_snp_interaction_BMI %>%
  mutate(CI = paste0("(", format_num(CI_lower), ", ", format_num(CI_upper), ")"),
    Beta = format_num(Beta),
    P_interaction = format_num(P_interaction),
    FDR = sprintf("%.3f", FDR)) %>%
  select(Gene, SNP, Risk_allele, Outcome, Diet, N, Beta, CI, P_interaction, FDR)

View(results_snp_interaction_table) # Table S7a

############################################################################################################# 5.2.4
#### 5.2.4 Sensitivity analysis: ethnicity-specific diet and GRS associations - Table S7 ####
target_ethnicity <- tibble(
  Diet = c("Protein", "Protein", "Carbs."),
  Outcome = c("HDL", "LDL_HDL", "LDL"))

covars_ethnicity <- c("Age", "Sex", "Income", "Tot._PA", "Tot..energy", "BMI") # full covariate set excluding Race

results_ethnicity_SA <- map_dfr(seq_len(nrow(target_ethnicity)), function(i) {
  d <- target_ethnicity$Diet[i]
  o <- target_ethnicity$Outcome[i]
  
  ## Main GRS × diet interaction while allowing both diet and GRS associations to differ by ethnicity
  formula_str <- paste(o, "~ GRS *", d, "+ Race *", d, "+ Race * GRS +", paste(covars_ethnicity, collapse = " + "))
  fit <- lm(as.formula(formula_str), data = df)
  coef_name <- paste0("GRS:", d)
  tidy(fit, conf.int = TRUE) %>%
    filter(term == coef_name) %>%
    transmute(Outcome = o, Diet = d, N = nobs(fit), Beta = estimate, 
              CI_lower = conf.low, CI_upper = conf.high, P_interaction = p.value)})

results_ethnicity_table <- results_ethnicity_SA %>%
  mutate(CI = paste0("(", format_num(CI_lower), ", ", format_num(CI_upper), ")"),
    Beta = format_num(Beta), P_interaction = format_num(P_interaction)) %>%
  select(Outcome, Diet, N, Beta, CI, P_interaction)

View(results_ethnicity_table) # Tables S7b&c

############################################################################################################# 5.3.1
#### 5.3.1 Basic demographic characteristics (stratified by sex) - Table S4 #####
## Protein and carbohydrate tertiles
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

## GRS category by median; # median(df$GRS) # median is 2
df$GRS_group <- ifelse(df$GRS <= 2, "Low GRS", "High GRS")
df <- df %>% mutate(GRS_group = factor(GRS_group, levels = c("Low GRS", "High GRS")))

basic <- df %>%
  select(-c(ID)) %>%
  mutate(across(c(TG, Glucose, HbA1c, Insulin, Tot._PA, IR), ~ exp(.x))) %>% # remove IR to view log(IR) for Table S4
  mutate(across(c(21:23), as.factor)) # SNPs

basic$pro_ade_cli <- as.factor(ifelse(basic$Protein_ade < 1, "Below recommendation",
                                ifelse(basic$Protein_ade <= 1.5, "Adequate",
                                       "High")))
  
## Function to summarize numeric and factor variables
summarize_group <- function(data, group_name) {
  ## Numeric group summary
  num_summary <- data %>%
    select(where(is.numeric)) %>%
    summarise(across(everything(),
                     list(mean = ~mean(.x, na.rm = TRUE),
                          sd   = ~sd(.x, na.rm = TRUE)),
                     .names = "{.col}_{.fn}")) %>%
    pivot_longer(everything(),
                 names_to = c("Variable", ".value"),
                 names_pattern = "(.*)_(mean|sd)") %>%
    mutate(Value = sprintf("%.2f ± %.2f", mean, sd), 
           Group = group_name) %>%
    select(Variable, Value, Group, mean, sd)
  
  ## Factor group summary (loop over factors to compute percentages)
  fac_vars <- data %>% select(where(is.factor))
  fac_summary <- lapply(names(fac_vars), function(var) {
    tab <- prop.table(table(fac_vars[[var]])) * 100
    data.frame(Variable = var,
               Level = names(tab),
               Percentage = as.numeric(tab),
               Value = sprintf("%.1f%%", as.numeric(tab)),
               Group = group_name)}) %>% 
    bind_rows()
  bind_rows(num_summary, fac_summary)}

## Format p-values
format_p <- function(p) {
  if (is.na(p)) return(NA)
  if (p < 0.001) "<0.001"
  else if (p < 0.01) formatC(p, format = "e", digits = 1)
  else round(p, 3)}

## Summaries by sex & overall
male_summary   <- summarize_group(filter(basic, Sex == 0), "Male")
female_summary <- summarize_group(filter(basic, Sex == 1), "Female")
overall_summary <- summarize_group(basic, "Overall")
summary_df_sex <- bind_rows(male_summary, female_summary, overall_summary)

p_value_sex <- basic %>%
  select(where(is.numeric)) %>%
  names() %>%
  setNames(., .) %>%
  sapply(function(var) {
    male_vals   <- basic %>% filter(Sex == 0) %>% pull(var)
    female_vals <- basic %>% filter(Sex == 1) %>% pull(var)
    tryCatch(wilcox.test(male_vals, female_vals)$p.value, error = function(e) NA)}) %>%
  (\(x) data.frame(Variable = names(x),
                   P_Value = sapply(x, format_p),
                   P_Value_Numeric = x))() # p-values (Mann-Whitney test)

summary_wide_sex <- summary_df_sex %>%
  pivot_wider(id_cols = c(Variable, Level),
              names_from = Group,
              values_from = Value,
              values_fill = list(Value = "N/A")) %>%
  left_join(p_value_sex, by = "Variable") %>%
  mutate(P_Value = ifelse(duplicated(Variable), NA, P_Value)) # Table S4
view(summary_wide_sex)

############################################################################################################# 5.3.2
#### 5.3.2 Basic demographic characteristics (stratified by GRS) - Table 1 #####
## Summaries by  GRS & overall
low_summary   <- summarize_group(filter(basic, GRS_group == "Low GRS"),"Low GRS") 
high_summary <- summarize_group(filter(basic, GRS_group == "High GRS"),"High GRS") 
overall_summary <- summarize_group(basic, "Overall")
summary_df_grs <- bind_rows(low_summary, high_summary, overall_summary)

p_value_grs <- basic %>%
  select(where(is.numeric)) %>%
  names() %>%
  setNames(., .) %>%
  sapply(function(var) {
    low_vals   <- basic %>% filter(GRS_group == "Low GRS") %>% pull(var) 
    high_vals <- basic %>% filter(GRS_group == "High GRS") %>% pull(var) 
    tryCatch(wilcox.test(low_vals, high_vals)$p.value, error = function(e) NA)}) %>%
  (\(x) data.frame(Variable = names(x),
                   P_Value = sapply(x, format_p),
                   P_Value_Numeric = x))() # p-values (Mann-Whitney test)

summary_wide_grs <- summary_df_grs %>%
  pivot_wider(id_cols = c(Variable, Level),
              names_from = Group,
              values_from = Value,
              values_fill = list(Value = "N/A")) %>%
  left_join(p_value_grs, by = "Variable") %>%
  mutate(P_Value = ifelse(duplicated(Variable), NA, P_Value)) # Table 1
view(summary_wide_grs)

############################################################################################################# 5.4
######### 5.4 Stratified analysis - interaction by category - Fig. S5 ##########
df$GRS_category <- cut(df$GRS, 
                       breaks = c(-Inf, median(df$GRS, na.rm = TRUE), Inf),
                       labels = c("Low GRS", "High GRS"))
covariates <- "Age + Sex + Race + BMI + Tot..energy + Tot._PA + Income"

model_hdl <- lm(as.formula(paste("HDL ~ GRS_category * Protein +", covariates)), data = df) 
model_ldl_hdl_p <- lm(as.formula(paste("LDL_HDL ~ GRS_category * Protein +", covariates)), data = df)
model_ldl <- lm(as.formula(paste("LDL ~ GRS_category * Carbs. +", covariates)), data = df)
model_ldl_hdl_c <- lm(as.formula(paste("LDL_HDL ~ GRS_category * Carbs. +", covariates)), data = df)
ci_hdl_inte <- confint(model_hdl, "GRS_categoryHigh GRS:Protein", level = 0.95)
ci_ldl_hdl_p_inte <- confint(model_ldl_hdl_p, "GRS_categoryHigh GRS:Protein", level = 0.95)
ci_ldl_inte <- confint(model_ldl, "GRS_categoryHigh GRS:Carbs.", level = 0.95)
ci_ldl_hdl_c_inte <- confint(model_ldl_hdl_c, "GRS_categoryHigh GRS:Carbs.", level = 0.95)

cat_inte_results <- data.frame(
  Outcome = c("HDL", "LDL_HDL", "LDL", "LDL_HDL"),
  Interaction = c("GRS_categoryHigh GRS:Protein", 
                  "GRS_categoryHigh GRS:Protein",
                  "GRS_categoryHigh GRS:Carbs.",
                  "GRS_categoryHigh GRS:Carbs."),
  Estimate = c(coef(model_hdl)["GRS_categoryHigh GRS:Protein"],
               coef(model_ldl_hdl_p)["GRS_categoryHigh GRS:Protein"],
               coef(model_ldl)["GRS_categoryHigh GRS:Carbs."],
               coef(model_ldl_hdl_c)["GRS_categoryHigh GRS:Carbs."]),
  CI_lower = c(ci_hdl_inte[1], ci_ldl_hdl_p_inte[1], ci_ldl_inte[1], ci_ldl_hdl_c_inte[1]),
  CI_upper = c(ci_hdl_inte[2], ci_ldl_hdl_p_inte[2], ci_ldl_inte[2], ci_ldl_hdl_c_inte[2]),
  P_value = c(summary(model_hdl)$coefficients["GRS_categoryHigh GRS:Protein", "Pr(>|t|)"],
              summary(model_ldl_hdl_p)$coefficients["GRS_categoryHigh GRS:Protein", "Pr(>|t|)"],
              summary(model_ldl)$coefficients["GRS_categoryHigh GRS:Carbs.", "Pr(>|t|)"],
              summary(model_ldl_hdl_c)$coefficients["GRS_categoryHigh GRS:Carbs.", "Pr(>|t|)"]))
cat_inte_results <- cat_inte_results %>% mutate(FDR = p.adjust(P_value, method = "fdr"))
view(cat_inte_results) # Fig.S5

p_pro <- interact_plot(model_ldl_hdl_p, pred = Protein, modx = GRS_category, # change model_hdl; model_ldl_hdl_p
                       interval = TRUE, plot.points = TRUE, point.shape = TRUE, 
                       colors = c("black", "black"), point.alpha = 0.5, jitter = 0.1,
                       main.title = "Effect of Protein on LDL-C/HDL-C by GRS Category", # change LDL-C/HDL-C; HDL-C
                       x.label = "Protein Intake (g/day)", y.label = "LDL-C/HDL-C - ratio") # change LDL-C/HDL-C - ratio; HDL-C - mmol/L

p_pro + theme(
  plot.title = element_text(size = 16.5), axis.title = element_text(size = 16.5), axis.text = element_text(size = 16.5),
  legend.title = element_text(size = 16.5), legend.text = element_text(size = 13)) # Fig.1

p_carb <- interact_plot(model_ldl, pred = Carbs., modx = GRS_category, # change model_ldl; model_ldl_hdl_c
                        interval = TRUE, plot.points = TRUE, point.shape = TRUE, 
                        colors = c("black", "black"), point.alpha = 0.5, jitter = 0.1,
                        main.title = "Effect of Carbohydrate on LDL-C by GRS Category", # change LDL-C/HDL-C; LDL-C
                        x.label = "Carbohydrate Intake (g/day)", y.label = "LDL-C - mmol/L") # change LDL-C/HDL-C - ratio; LDL-C - mmol/L

p_carb + theme(
  plot.title = element_text(size = 16.5), axis.title = element_text(size = 16.5), axis.text = element_text(size = 16.5),
  legend.title = element_text(size = 16.5), legend.text = element_text(size = 13)) # Fig.S5

############################################################################################################# 5.5
#### 5.5 Characteristics between low/high GRS across protein tertile group - Table S9 ####
# ## Characteristics between low/high GRS in low protein and carbs. tertile group
# l_pc_t <- basic %>%
#   filter(Protein_tertile == "Low (<59.37 g/day)" & Carbs_tertile == "Low (<292.33 g/day)")

tertile_labels <- c("Low (<59.37 g/day)", "Medium (59.37—70.45 g/day)", "High (>70.45 g/day)") # Protein (Table S9a)
# tertile_labels <- c("Low (<292.33 g/day)", "Medium (292.33—392.24 g/day)", "High (>392.24 g/day)") # Carbs (Table S9b)
 
run_table_by_tertile <- function(tertile_label) {
  basic_sub <- basic %>% filter(Protein_tertile == tertile_label) # 1. change Protein_tertile; Carbs_tertile; 2. change basic; l_pc_t
  
  summary_df <- bind_rows(
    summarize_group(filter(basic_sub, GRS_group == "Low GRS"), "Low GRS"),
    summarize_group(filter(basic_sub, GRS_group == "High GRS"), "High GRS"),
    summarize_group(basic_sub, "Overall"))
  
  p_vals <- basic_sub %>%
    select(where(is.numeric)) %>%
    names() %>%
    setNames(., .) %>%
    sapply(function(var) {
      low_vals <- basic_sub %>% filter(GRS_group == "Low GRS") %>% pull(var) 
      high_vals <- basic_sub %>% filter(GRS_group == "High GRS") %>% pull(var)
      tryCatch(wilcox.test(low_vals, high_vals)$p.value, error = function(e) NA)}) %>%
    (\(x) data.frame(Variable = names(x), P_Value = sapply(x, format_p), P_Value_Numeric = x))()

  summary_df %>%
    pivot_wider(id_cols = c(Variable, Level), names_from = Group,
                values_from = Value, values_fill = list(Value = "N/A")) %>%
    left_join(p_vals, by = "Variable") %>%
    mutate(P_Value = ifelse(duplicated(Variable), NA, P_Value))}

## Run for different tertiles between GRS groups
table_low <- run_table_by_tertile(tertile_labels[1]) # Table S9
table_medium <- run_table_by_tertile(tertile_labels[2]) # Table S9
table_high <- run_table_by_tertile(tertile_labels[3]) # Table S9

############################################################################################################# 5.6
########################### 5.6 Figures - Fig.1&2 ##############################
## Figure 1: Visualization analysis - protein intake tertile
make_plot <- function(df, x_var, y_var, x_label, y_label, interaction_term) {
  global_max <- max(df[[y_var]], na.rm = TRUE)
  
  n_labels <- df %>%
    group_by(.data[[x_var]], GRS_group) %>%
    summarise(n = n(), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = GRS_group, values_from = n) %>%
    mutate(label = paste0(.data[[x_var]], "\n", "(Low GRS, n=", `Low GRS`, "; High GRS, n=", `High GRS`, ")"))
  
  df2 <- df %>% left_join(n_labels %>% select(all_of(x_var), label), by = x_var)
  
  ## Getting overall p from the interaction model
  model <- lm(as.formula(paste0(y_var, " ~ GRS*", interaction_term, " + ", covariates)), data = df)
  p_int <- summary(model)$coefficients[paste0("GRS:", interaction_term),"Pr(>|t|)"]
  p_interaction_label <- paste0(
    "Overall~italic(P)[interaction]==",
    if (p_int < 0.01) {
      exp <- floor(log10(p_int))
      mant <- p_int / (10^exp)
      paste0(sprintf("%.2f", mant), "%*%10^", exp)} 
    else {sprintf("%.4f", p_int)})
  
  x_center <- 2
  y_top <- global_max
  
  ggplot(df2, aes(x = .data[[x_var]], y = .data[[y_var]], fill = GRS_group)) +
    stat_summary(fun = mean, geom = "bar", position = position_dodge(0.7), width = 0.7, color = "black") +
    stat_summary(fun.data = mean_se, geom = "errorbar", position = position_dodge(0.7), width = 0.2, color = "black") +
    annotate("text", x = x_center, y = y_top, label = p_interaction_label, parse = TRUE, size = 6) +
    scale_fill_manual(values = c("Low GRS" = "white", "High GRS" = "black")) +
    scale_x_discrete(labels = setNames(n_labels$label, n_labels[[x_var]])) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + 
    labs(x = x_label, y = y_label, fill = NULL) +
    theme_bw(base_family = "Times New Roman", base_size = 15) +
    theme(
      panel.border = element_blank(), # remove background panel border (the box)
      axis.line = element_line(color = "black", linewidth = 1.2),
      axis.ticks = element_line(color = "black", linewidth = 1.2),
      text = element_text(family = "Times New Roman"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 15),
      legend.key.size = unit(0.60, "cm"),
      axis.text.x = element_text(size = 15, lineheight = 1.2, face = "bold"),
      axis.text.y = element_text(size = 15),
      axis.title.x = element_text(size = 18, face = "bold"),
      axis.title.y = element_text(size = 18, face = "bold"))}

fig1_ratio <- make_plot(df, "Protein_tertile", "LDL_HDL", "Tertiles of protein intake (g/day)", "LDL-C/HDL-C - ratio", "Protein")
fig1_ratio # Fig.1

## Figure 2: continuous GRS × protein interaction on HDL-C
model_hdl_cont <- lm(HDL ~ GRS * Protein + Age + Sex + Race + BMI + Income + Tot._PA + Tot..energy, data = df)

coef_hdl <- summary(model_hdl_cont)$coefficients
ci_hdl   <- confint(model_hdl_cont, "GRS:Protein")
beta_hdl <- coef_hdl["GRS:Protein", "Estimate"]
p_hdl    <- coef_hdl["GRS:Protein", "Pr(>|t|)"]

grs_mean <- mean(df$GRS, na.rm = TRUE)
grs_sd   <- sd(df$GRS, na.rm = TRUE)

fig2_hdl <- interact_plot(
  model_hdl_cont,
  pred = Protein, modx = GRS,
  modx.values = grs_mean + c(-1, 0, 1) * grs_sd,
  modx.labels = c("Lower GRS (-1 SD)", "Mean GRS", "Higher GRS (+1 SD)"),
  interval = TRUE, plot.points = FALSE, vary.lty = TRUE,
  colors = rep("black", 3),
  x.label = "Protein intake (g/day)",
  y.label = "Predicted HDL-C (mmol/L)",
  legend.main = "Genetic risk")

fig2_hdl +
  coord_cartesian(ylim = c(1.0, 1.6)) +
  scale_y_continuous(breaks = seq(1.0, 1.6, by = 0.2)) +
  annotate(
    "text",
    x = min(df$Protein, na.rm = TRUE),
    y = max(df$HDL, na.rm = TRUE),
    hjust = 0, size = 5,
    label = sprintf("Pinteraction = %.4f; FDR = 0.404", p_hdl)) +
  theme_bw(base_family = "Times New Roman", base_size = 15) +
  theme(
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 1.2),
    axis.ticks = element_line(color = "black", linewidth = 1.2),
    panel.grid = element_blank(),
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_blank(),
    axis.text = element_text(size = 15),
    axis.title = element_text(size = 18, face = "bold"))