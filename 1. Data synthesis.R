# ============================================================================
# Modular Analysis Pipeline - Run Individual Sections
# ============================================================================
# 
# This script allows you to run individual analysis sections separately.
# Useful for testing or when you only need specific analyses.
#
# Usage:
#   source("modular_analysis.R")
#   run_all()                    # Run complete pipeline
#   run_differential_abundance() # Run only DA analysis
#   run_wgcna()                 # Run only WGCNA
#   run_enrichment()            # Run only GO/KEGG enrichment
#   run_biomarker_analysis()    # Run only ROC analysis
# ============================================================================

# Load required libraries
suppressPackageStartupMessages({
  library(rstatix)
  library(WGCNA)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(pROC)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
})

# Global variables to store data between functions
protein_matrix <- NULL
sample_metadata <- NULL
da_results <- NULL
module_membership <- NULL
protein_data_long <- NULL

# ============================================================================
# DATA GENERATION
# ============================================================================

generate_synthetic_data <- function(n_proteins = 5556, 
                                    n_crc_samples = 30, 
                                    n_control_samples = 30) {
  cat("Generating synthetic data...\n")
  set.seed(42)
  
  n_samples <- n_crc_samples + n_control_samples
  
  # Generate protein names
  all_genes <- keys(org.Hs.eg.db, keytype = "SYMBOL")
  protein_names <- sample(all_genes, n_proteins, replace = FALSE)
  
  # Generate expression matrix
  protein_matrix <<- matrix(
    rnorm(n_proteins * n_samples, mean = 20, sd = 2),
    nrow = n_proteins,
    ncol = n_samples
  )
  rownames(protein_matrix) <- protein_names
  colnames(protein_matrix) <- c(
    paste0("CRC_", 1:n_crc_samples),
    paste0("Control_", 1:n_control_samples)
  )
  
  # Introduce differential expression
  n_de_up <- 200
  n_de_down <- 150
  
  de_up_indices <- sample(1:n_proteins, n_de_up)
  protein_matrix[de_up_indices, 1:n_crc_samples] <<- 
    protein_matrix[de_up_indices, 1:n_crc_samples] + 
    runif(n_de_up, min = 0.6, max = 2.5)
  
  de_down_indices <- sample(setdiff(1:n_proteins, de_up_indices), n_de_down)
  protein_matrix[de_down_indices, 1:n_crc_samples] <<- 
    protein_matrix[de_down_indices, 1:n_crc_samples] - 
    runif(n_de_down, min = 0.6, max = 2.5)
  
  # Create sample metadata
  sample_metadata <<- data.frame(
    sample_id = colnames(protein_matrix),
    group = c(rep("CRC", n_crc_samples), rep("Control", n_control_samples)),
    stringsAsFactors = FALSE
  )
  
  # Prepare long format data
  protein_data_long <<- protein_matrix %>%
    as.data.frame() %>%
    tibble::rownames_to_column("protein") %>%
    pivot_longer(
      cols = -protein,
      names_to = "sample_id",
      values_to = "intensity"
    ) %>%
    left_join(sample_metadata, by = "sample_id")
  
  cat(sprintf("✓ Generated %d proteins across %d samples\n", 
              n_proteins, n_samples))
  
  invisible(list(
    protein_matrix = protein_matrix,
    sample_metadata = sample_metadata,
    protein_data_long = protein_data_long
  ))
}
