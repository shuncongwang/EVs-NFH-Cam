
# ============================================================================
# DIFFERENTIAL ABUNDANCE ANALYSIS
# ============================================================================

run_differential_abundance <- function(p_threshold = 0.05, 
                                       fc_threshold = 0.58,
                                       save_results = TRUE) {
  cat("\n=== DIFFERENTIAL ABUNDANCE ANALYSIS ===\n")
  
  if (is.null(protein_data_long)) {
    cat("Generating data first...\n")
    generate_synthetic_data()
  }
  
  # Wilcoxon rank-sum test
  wilcox_results <- protein_data_long %>%
    group_by(protein) %>%
    wilcox_test(intensity ~ group) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance("p.adj")
  
  # Calculate fold changes
  fc_results <- protein_data_long %>%
    group_by(protein, group) %>%
    summarise(median_intensity = median(intensity), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = median_intensity) %>%
    mutate(log2FC = CRC - Control)
  
  # Combine results
  da_results <<- wilcox_results %>%
    left_join(fc_results, by = "protein") %>%
    mutate(
      significant = p < p_threshold,
      regulation = case_when(
        p >= p_threshold ~ "Not significant",
        log2FC >= fc_threshold ~ "Up",
        log2FC <= -fc_threshold ~ "Down",
        TRUE ~ "Not significant"
      )
    )
  
  # Summary
  cat(sprintf("\nResults:\n"))
  cat(sprintf("  Total proteins: %d\n", nrow(da_results)))
  cat(sprintf("  Upregulated: %d\n", sum(da_results$regulation == "Up")))
  cat(sprintf("  Downregulated: %d\n", sum(da_results$regulation == "Down")))
  cat(sprintf("  Not significant: %d\n", 
              sum(da_results$regulation == "Not significant")))
  
  # Create volcano plot
  p <- ggplot(da_results, aes(x = log2FC, y = -log10(p))) +
    geom_point(aes(color = regulation), alpha = 0.6) +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue", 
                                  "Not significant" = "gray")) +
    geom_hline(yintercept = -log10(p_threshold), linetype = "dashed") +
    geom_vline(xintercept = c(-fc_threshold, fc_threshold), 
               linetype = "dashed") +
    theme_minimal() +
    labs(
      title = "Volcano Plot - Differential Protein Abundance",
      x = "Log2 Fold Change (CRC vs Control)",
      y = "-Log10(p-value)",
      color = "Regulation"
    )
  
  if (save_results) {
    ggsave("/home/claude/volcano_plot.png", p, width = 10, height = 8, dpi = 300)
    write.csv(da_results, "/home/claude/differential_abundance_results.csv", 
              row.names = FALSE)
    cat("\n✓ Saved: differential_abundance_results.csv, volcano_plot.png\n")
  }
  
  invisible(da_results)
}
