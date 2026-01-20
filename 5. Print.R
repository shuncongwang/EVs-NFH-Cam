
# ============================================================================
# HELPER FUNCTION: Summary
# ============================================================================

print_summary <- function() {
  cat("\n=== ANALYSIS SUMMARY ===\n\n")
  
  if (!is.null(da_results)) {
    cat("Differential Abundance:\n")
    cat(sprintf("  - Upregulated: %d\n", sum(da_results$regulation == "Up")))
    cat(sprintf("  - Downregulated: %d\n", sum(da_results$regulation == "Down")))
  }
  
  if (!is.null(module_membership)) {
    n_modules <- length(unique(module_membership$module)) - 1
    cat(sprintf("\nWGCNA:\n"))
    cat(sprintf("  - Modules identified: %d\n", n_modules))
  }
  
  cat("\n")
}

# ============================================================================
# PRINT USAGE INSTRUCTIONS
# ============================================================================

cat("\n")
cat("============================================================================\n")
cat("  MODULAR ANALYSIS PIPELINE LOADED\n")
cat("============================================================================\n")
cat("\nAvailable functions:\n")
cat("  run_all()                    - Run complete pipeline\n")
cat("  generate_synthetic_data()    - Generate synthetic dataset\n")
cat("  run_differential_abundance() - Wilcoxon test & volcano plot\n")
cat("  run_wgcna()                  - Network analysis\n")
cat("  run_enrichment()             - GO/KEGG enrichment\n")
cat("  run_biomarker_analysis()     - ROC/AUC analysis\n")
cat("  print_summary()              - Show results summary\n")
cat("\nExample usage:\n")
cat("  > run_all()  # Run everything\n")
cat("  > run_differential_abundance()  # Run just DA analysis\n")
cat("============================================================================\n")
cat("\n")