############################################################################################################# 2.
##### 2. Genetic - GRS calculation (Table S1&3; Fig.S4)
setwd("~/Desktop")
rm(list=ls()) 
library(dplyr)
library(tidyr)  
library(purrr)
library(ggplot2)
library(VIM) # 2.1 - KNN Imputation
library(moments) # 2.2 - data normality
library(patchwork)
library(HardyWeinberg) # 2.3 - HWE
snp_raw <- read.csv("snp_raw.csv")

############################################################################################################# 2.1
##################### 2.1 KNN imputation - Fig.S4, Table S1 ####################
snp_imp <- snp_raw[,-1]
missing_counts <- colSums(is.na(snp_imp))
missing_counts[missing_counts > 0] # values that were missing

## Count complete vs. incomplete cases (# of Participants containing missing values)
tibble(Status = c("Incomplete", "Complete"),
       Count = as.numeric(table(complete.cases(snp_imp))),
       Percent = round(100 * table(complete.cases(snp_imp)) / nrow(snp_imp), 2)) # 0.64% incomplete

## Number and proportion of missing values per variable
cbind("# NA" = sort(colSums(is.na(snp_imp))),
      "% NA" = round(sort(colMeans(is.na(snp_imp))) * 100, 2)) # Fig.S4; Table S1

## Overall missingness
cat("\nOverall missingness:", round(100 * sum(is.na(snp_imp)) / prod(dim(snp_imp)), 2), "%\n\n") # 0.21%

pair_levels <- c("A:A", "A:T", "A:C", "A:G",
                 "T:A", "T:T", "T:C", "T:G",
                 "C:A", "C:T", "C:C", "C:G",
                 "G:A", "G:T", "G:C", "G:G") # encode SNP pairs

snp_imp[] <- lapply(snp_imp, function(x) match(x, pair_levels)) # convert all to code
snp_imp[] <- lapply(snp_imp, factor, levels = 1:16)

### Finding the best k before KNN
set.seed(11)
k_vals <- c(3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23)
mask_frac <- 0.05

## Masking observed values
mask <- matrix(runif(nrow(snp_imp) * ncol(snp_imp)) < mask_frac,
               nrow = nrow(snp_imp))
masked_data <- snp_imp
masked_data[mask] <- NA

## Evaluating k
results <- lapply(k_vals, function(k) {
  imp_k <- kNN(masked_data, k = k, imp_var = FALSE)
  truth <- snp_imp[mask]
  pred  <- imp_k[mask]
  acc <- mean(truth == pred, na.rm = TRUE)
  data.frame(k = k, accuracy = acc)})

results <- bind_rows(results)

ggplot(results, aes(k, accuracy)) +
  geom_line() +
  geom_point(size = 2) +
  theme_minimal() +
  labs(title = "kNN imputation accuracy (masked validation)")

best_k <- results$k[which.max(results$accuracy)] # best k = 17

set.seed(17)
imp <- kNN(snp_imp, k = best_k)

imp_clean <- imp[, 1:ncol(snp_imp)]

imp_flags <- imp[, grep("_imp$", names(imp))] # imputation flags

was_imputed <- imp_flags # logical matrix of imputed cells

## Extract only imputed values
imputed_only <- imp_clean
imputed_only[!was_imputed] <- NA

imputed_long <- imputed_only %>%
  mutate(row = row_number()) %>%
  pivot_longer(
    -row,
    names_to = "SNP",
    values_to = "imputed_value") %>%
  filter(!is.na(imputed_value)) # imputed values

### Plotting only imputed SNPs
snps_with_na <- names(imp_flags)[colSums(imp_flags) > 0]
snps_with_na <- sub("_imp$", "", snps_with_na)

plot_snp_imputation <- function(snp_name) {
  df_plot <- data.frame(
    value = imp_clean[[snp_name]],
    Data  = ifelse(imp_flags[[paste0(snp_name, "_imp")]], "Imputed", "Observed"))
  
  ggplot(df_plot, aes(x = "", y = value, color = Data)) +
    geom_jitter(width = 0.2, size = 1.8, alpha = 0.7) +
    labs(title = snp_name, x = "", y = "Genotype (1–16)") +
    scale_color_manual(
      values = c("Observed" = "darkblue", "Imputed" = "orange")) +
    theme_minimal() +
    theme(
      legend.position = "bottom", plot.title = element_text(size = 10, face = "bold"))}

plots <- lapply(snps_with_na, plot_snp_imputation)

combined_plot <- wrap_plots(plots, ncol = 2) +
  plot_annotation(
    title = "SNP Imputation Diagnostics (Observed vs Imputed)",
    theme = theme(plot.title = element_text(size = 14, face = "bold")))
combined_plot # Fig S4

############################################################################################################# 2.2
######################### 2.2 Genotype count - Table S3 ########################
imp_clean %>% summarise(across(everything(), ~ sum(is.na(.))))

## Convert factors (1–16) → characters → pair_levels
snp <- imp_clean
snp[] <- lapply(snp, function(x) {pair_levels[as.integer(x)]})
snp[] <- lapply(snp, function(x) gsub(":", "", x))
risk_alleles <- c("A","C","C") # 3 SNPs
snp_cols <- c("rs12970134", "rs1421085", "rs2237892")

## Genotype counts
df <- read.csv("final_data.csv")
imp_clean$Race <- df$Race
snp$Race <- factor(df$Race,
                   levels = c(1, 2, 3),
                   labels = c("Malay", "Chinese", "Indian"))

snp$Race <- as.character(snp$Race)

snp_hwe <- bind_rows(snp, snp %>% mutate(Race = "Overall"))

genotype_counts <- map_dfr(snp_cols, ~ {
  snp_hwe %>%
    filter(!is.na(.data[[.x]]), !is.na(Race)) %>%
    group_by(Race) %>%
    count(Genotype = .data[[.x]]) %>%
    mutate(
      SNP = .x,
      Count = n,
      Percent = round(100 * Count / sum(Count))) %>%
    ungroup() %>%
    select(Race, SNP, Genotype, Count, Percent)}) %>%
  mutate(Count_Percent = paste0(Count, " (", Percent, "%)"))

############################################################################################################# 2.3
#################### 2.3 HWE & MAF calculations - Table S3 #####################
## Allele frequencies & p-values for HWE
hwe <- genotype_counts

run_hwe_all <- function(hwe, snp_id, race_id) {
  snp_data <- hwe %>%
    filter(SNP == snp_id, Race == race_id) %>%
    mutate(Genotype_std = sapply(strsplit(as.character(Genotype), ""), function(x) paste0(sort(x), collapse = ""))) %>%
    group_by(Genotype_std) %>%
    summarise(Count = sum(Count), .groups = "drop")
  
  allele_counts <- snp_data %>%
    rowwise() %>%
    mutate(alleles = list(strsplit(Genotype_std, "")[[1]])) %>%
    unnest(cols = c(alleles)) %>%
    group_by(alleles) %>%
    summarise(count = sum(Count), .groups = "drop")
  
  if (nrow(allele_counts) != 2) {
    return(data.frame(SNP = snp_id, Race = race_id, p_value = NA, ref_freq = NA, alt_freq = NA))}
  
  alleles_ordered <- allele_counts %>%
    arrange(desc(count)) %>%
    pull(alleles)
  
  ref <- alleles_ordered[1]
  alt <- alleles_ordered[2]
  
  AA <- paste0(ref, ref)
  AB <- paste0(sort(c(ref, alt)), collapse = "")
  BB <- paste0(alt, alt)
  
  x <- c(
    AA = sum(snp_data$Count[snp_data$Genotype_std == AA], na.rm = TRUE),
    AB = sum(snp_data$Count[snp_data$Genotype_std == AB], na.rm = TRUE),
    BB = sum(snp_data$Count[snp_data$Genotype_std == BB], na.rm = TRUE))
  
  x <- as.numeric(x)
  names(x) <- c("AA", "AB", "BB")
  
  x[is.na(x)] <- 0
  total_alleles <- sum(x) * 2
  ref_count <- 2 * x["AA"] + x["AB"]
  alt_count <- 2 * x["BB"] + x["AB"]
  freq_ref <- round(ref_count / total_alleles, 4)
  freq_alt <- round(alt_count / total_alleles, 4)
  
  result <- HWChisq(x, cc = 0, verbose = FALSE)
  
  return(data.frame(
    SNP = snp_id,
    Race = race_id,
    p_value = result$pval,
    ref_freq = paste0(ref, " (", freq_ref, ")"),
    alt_freq = paste0(alt, " (", freq_alt, ")")))} 

snp_list <- unique(hwe$SNP) # 3 SNPs
race_list <- unique(na.omit(hwe$Race))

hwe_results <- do.call(rbind, lapply(snp_list, function(snp) {
  do.call(rbind, lapply(race_list, function(race) {run_hwe_all(hwe, snp, race)}))})) # Table S3
 
############################################################################################################# 2.4
############################ 2.4 GRS calculation ###############################
## Count risk alleles in each genotype
names(risk_alleles) <- snp_cols
count_risk <- function(genotype, risk) stringr::str_count(genotype, risk)

## Add GRS calculation
grs_df <- snp %>%
  rowwise() %>%
  mutate(GRS = sum(
    c_across(all_of(snp_cols)) %>%
      purrr::map2_dbl(risk_alleles[snp_cols], ~ count_risk(.x, .y)),
    na.rm = TRUE)) %>%
  ungroup()

grs_df$ID <- snp_raw$ID

# write.csv(grs_df, "~/Desktop/snp_clean.csv", row.names = FALSE)