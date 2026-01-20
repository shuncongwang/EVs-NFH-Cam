
# ============================================================================
# BIOMARKER ANALYSIS
# ============================================================================

run_biomarker_analysis <- function(n_biomarkers = 20, save_results = TRUE) {
  cat("\n=== BIOMARKER SELECTION AND ROC ANALYSIS ===\n")
  
  if (is.null(da_results)) {
    cat("Running differential abundance first...\n")
    run_differential_abundance(save_results = FALSE)
  }
  
  if (is.null(protein_data_long)) {
    cat("Generating data first...\n")
    generate_synthetic_data()
  }
  
  # Select top biomarkers
  top_biomarkers <- da_results %>%
    filter(regulation != "Not significant") %>%
    arrange(p) %>%
    head(n_biomarkers) %>%
    pull(protein)
  
  cat(sprintf("Evaluating %d biomarker candidates...\n", length(top_biomarkers)))
  
  # Calculate AUC for each
  auc_results <- data.frame()
  
  for (biomarker in top_biomarkers) {
    biomarker_data <- protein_data_long %>%
      filter(protein == biomarker) %>%
      mutate(group_binary = ifelse(group == "CRC", 1, 0))
    
    roc_obj <- roc(
      group_binary ~ intensity,
      data = biomarker_data,
      ci = TRUE,
      quiet = TRUE
    )
    
    auc_results <- rbind(auc_results, data.frame(
      protein = biomarker,
      AUC = as.numeric(roc_obj$auc),
      CI_lower = as.numeric(roc_obj$ci[1]),
      CI_upper = as.numeric(roc_obj$ci[3])
    ))
  }
  
  auc_results <- auc_results %>% arrange(desc(AUC))
  
  cat("\nTop 5 biomarkers by AUC:\n")
  print(head(auc_results, 5))
  
  # Plot ROC curves
  if (save_results) {
    png("/home/claude/roc_curves_top5.png", width = 10, height = 8, 
        units = "in", res = 300)
    par(mfrow = c(2, 3))
    for (i in 1:min(5, nrow(auc_results))) {
      biomarker <- auc_results$protein[i]
      biomarker_data <- protein_data_long %>%
        filter(protein == biomarker) %>%
        mutate(group_binary = ifelse(group == "CRC", 1, 0))
      
      roc_obj <- roc(group_binary ~ intensity, data = biomarker_data, 
                     quiet = TRUE)
      plot(roc_obj, main = sprintf("%s\n(AUC = %.3f)", 
                                   biomarker, auc_results$AUC[i]))
    }
    dev.off()
    
    write.csv(auc_results, "/home/claude/biomarker_auc_results.csv", 
              row.names = FALSE)
    cat("\n✓ Saved: biomarker_auc_results.csv, roc_curves_top5.png\n")
  }
  
  invisible(auc_results)
}

# ============================================================================
# RUN ALL ANALYSES
# ============================================================================

run_all <- function() {
  cat("\n")
  cat("============================================================================\n")
  cat("  COMPLETE ANALYSIS PIPELINE\n")
  cat("============================================================================\n")
  
  generate_synthetic_data()
  run_differential_abundance()
  run_wgcna()
  run_enrichment()
  run_biomarker_analysis()
  
  cat("\n")
  cat("============================================================================\n")
  cat("  PIPELINE COMPLETED SUCCESSFULLY\n")
  cat("============================================================================\n")
  cat("\nAll results saved to /home/claude/\n")
}
