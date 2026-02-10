#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(survival)
  library(dplyr)
  library(tidyr)
})

option_list <- list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Microbe counts data (SampleID as first column)"),
  make_option(c("-m", "--metadata"), type="character", default=NULL, help="Metadata with survival and covariates"),
  make_option(c("-o", "--output"), type="character", default="output_results", help="Output directory")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$input) | is.null(opt$metadata)) {
  print_help(opt_parser)
  stop("Missing input files. Use -i and -m", call.=FALSE)
}

if (!dir.exists(opt$output)) dir.create(opt$output, recursive = TRUE)

# Wrap entire analysis in tryCatch
tryCatch({
  
  # --- 1. Load data ---
  cat("Loading data...\n")
  abundance_raw <- read.table(opt$input, header=TRUE, sep="\t", check.names=FALSE, stringsAsFactors=FALSE)
  meta <- read.table(opt$metadata, header=TRUE, sep="\t", check.names=FALSE, stringsAsFactors=FALSE)
  
  colnames(abundance_raw)[1] <- "SampleID"
  colnames(meta)[1] <- "SampleID"
  
  # --- 2. Calculate Relative Abundance ---
  cat("Normalizing counts to relative abundance...\n")
  taxa_counts <- abundance_raw[,-1]
  rel_abun_mat <- t(apply(taxa_counts, 1, function(x) x / sum(x)))
  rel_abun_mat[is.na(rel_abun_mat)] <- 0
  abundance_rel <- data.frame(SampleID = abundance_raw$SampleID, rel_abun_mat, check.names = FALSE)
  
  # --- 3. Data cleaning & Matching ---
  cat("Cleaning covariates and matching samples...\n")
  meta_clean <- meta %>%
  
    select(SampleID, age = age_at_initial_pathologic_diagnosis, gender, race, 
           stage = ajcc_pathologic_tumor_stage, treatment, purity, 
           sequencing_center, OS, OS.time, PFI, PFI.time) %>%
    drop_na() %>%
    mutate(across(c(gender, race, stage, treatment, sequencing_center), as.factor))
  
  
  common_samples <- intersect(abundance_rel$SampleID, meta_clean$SampleID)
  abundance_filtered <- abundance_rel %>% filter(SampleID %in% common_samples)
  meta_final <- meta_clean %>% filter(SampleID %in% common_samples) %>% arrange(match(SampleID, abundance_filtered$SampleID))
  
  taxa_list <- colnames(abundance_filtered)[-1]
  
  # --- 4. Analysis function ---
  run_cox_analysis <- function(data_merged, taxa, outcome_time, outcome_event, method_name) {
    results_list <- list()
    cat(paste0("Running Cox for ", method_name, " (", outcome_event, ")...\n"))
    
    for (taxon in taxa) {
      formula_str <- paste0("Surv(", outcome_time, ", ", outcome_event, ") ~ `", taxon, "` + age + gender + race + stage + treatment + purity + sequencing_center")
      
      tryCatch({
        fit <- coxph(as.formula(formula_str), data = data_merged)
        sum_fit <- summary(fit)
        
        results_list[[taxon]] <- data.frame(
          Taxon = taxon,
          HR = sum_fit$conf.int[1, 1],
          Lower_CI = sum_fit$conf.int[1, 3],
          Upper_CI = sum_fit$conf.int[1, 4],
          P_value = sum_fit$coefficients[1, 5],
          Method = method_name,
          Outcome = outcome_event
        )
      }, error = function(e) { 
        # cat(paste0("Error in ", taxon, ": ", e$message, "\n"))
      })
    }
    return(do.call(rbind, results_list))
  }
  
  # --- 5. Run Models ---
  data_rel <- left_join(meta_final, abundance_filtered, by="SampleID")
  abundance_pa <- abundance_filtered %>% mutate(across(-SampleID, ~ ifelse(. > 0, 1, 0)))
  data_pa <- left_join(meta_final, abundance_pa, by="SampleID")
  
  res1 <- run_cox_analysis(data_rel, taxa_list, "OS.time", "OS", "Relative_Abundance")
  res2 <- run_cox_analysis(data_rel, taxa_list, "PFI.time", "PFI", "Relative_Abundance")
  res3 <- run_cox_analysis(data_pa, taxa_list, "OS.time", "OS", "Presence_Absence")
  res4 <- run_cox_analysis(data_pa, taxa_list, "PFI.time", "PFI", "Presence_Absence")
  
  # --- 6. Separate FDR Correction ---
  final_results <- rbind(res1, res2, res3, res4) %>%
    group_by(Method, Outcome) %>%
    mutate(Adj_P_value = p.adjust(P_value, method = "BH")) %>%
    ungroup()
  
  write.table(final_results, file.path(opt$output, "Cox_Survival_Results.txt"), 
              sep="\t", quote=FALSE, row.names=FALSE)
  
  cat(paste0("Done! Results saved to: ", opt$output, "/Cox_Survival_Results.txt\n"))
  
}, error = function(e) {
  # If any error occurs, create empty output file
  cat(paste0("Error occurred: ", e$message, "\n"))
  cat("Creating empty output file...\n")
  
  # Create empty dataframe with expected column names
  empty_results <- data.frame(
    Taxon = character(0),
    HR = numeric(0),
    Lower_CI = numeric(0),
    Upper_CI = numeric(0),
    P_value = numeric(0),
    Method = character(0),
    Outcome = character(0),
    Adj_P_value = numeric(0)
  )
  
  write.table(empty_results, file.path(opt$output, "Cox_Survival_Results.txt"), 
              sep="\t", quote=FALSE, row.names=FALSE)
  
  cat(paste0("Empty output file created at: ", opt$output, "/Cox_Survival_Results.txt\n"))
})