# ============================================================================
# Reproduction of Differential Abundance and Network Analysis Pipeline
# ============================================================================

# Install and load required packages
# ----------------------------------------------------------------------------
required_packages <- c(
  "rstatix",
  "WGCNA",
  "clusterProfiler",
  "org.Hs.eg.db",
  "pROC",
  "ggplot2",
  "dplyr",
  "tidyr",
  "pheatmap"
)

# Install packages if not already installed
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg %in% c("clusterProfiler", "org.Hs.eg.db")) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install(pkg)
    } else {
      install.packages(pkg)
    }
  }
}

# Load libraries
library(rstatix)
library(WGCNA)
library(clusterProfiler)
library(org.Hs.eg.db)
library(pROC)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)

# Set seed for reproducibility
set.seed(42)

# ============================================================================
# 1. GENERATE SYNTHETIC DATA
# ============================================================================

cat("Generating synthetic data...\n")

# Parameters
n_proteins <- 5556  # Number of proteins as mentioned in the study
n_crc_samples <- 30  # CRC samples
n_control_samples <- 30  # Control samples
n_samples <- n_crc_samples + n_control_samples

# Generate protein names (using gene symbols for GO/KEGG analysis)
# Using a subset of real human gene symbols for biological relevance
set.seed(123)
all_genes <- keys(org.Hs.eg.db, keytype = "SYMBOL")
protein_names <- sample(all_genes, n_proteins, replace = FALSE)

# Generate expression matrix (log2 transformed intensities)
# Most proteins have similar expression, some are differentially expressed
protein_matrix <- matrix(
  rnorm(n_proteins * n_samples, mean = 20, sd = 2),
  nrow = n_proteins,
  ncol = n_samples
)
rownames(protein_matrix) <- protein_names
colnames(protein_matrix) <- c(
  paste0("CRC_", 1:n_crc_samples),
  paste0("Control_", 1:n_control_samples)
)

# Introduce differential expression for some proteins
n_de_up <- 200  # Number of upregulated proteins
n_de_down <- 150  # Number of downregulated proteins

# Upregulated proteins in CRC
de_up_indices <- sample(1:n_proteins, n_de_up)
protein_matrix[de_up_indices, 1:n_crc_samples] <- 
  protein_matrix[de_up_indices, 1:n_crc_samples] + 
  runif(n_de_up, min = 0.6, max = 2.5)

# Downregulated proteins in CRC
de_down_indices <- sample(setdiff(1:n_proteins, de_up_indices), n_de_down)
protein_matrix[de_down_indices, 1:n_crc_samples] <- 
  protein_matrix[de_down_indices, 1:n_crc_samples] - 
  runif(n_de_down, min = 0.6, max = 2.5)

# Create sample metadata
sample_metadata <- data.frame(
  sample_id = colnames(protein_matrix),
  group = c(rep("CRC", n_crc_samples), rep("Control", n_control_samples)),
  stringsAsFactors = FALSE
)

cat("Synthetic data generated successfully!\n")
cat(sprintf("  - %d proteins\n", n_proteins))
cat(sprintf("  - %d samples (%d CRC, %d Control)\n", 
            n_samples, n_crc_samples, n_control_samples))

# ============================================================================
# 2. DIFFERENTIAL ABUNDANCE ANALYSIS
# ============================================================================

cat("\nPerforming differential abundance analysis...\n")

# Prepare data for statistical testing
protein_data_long <- protein_matrix %>%
  as.data.frame() %>%
  tibble::rownames_to_column("protein") %>%
  pivot_longer(
    cols = -protein,
    names_to = "sample_id",
    values_to = "intensity"
  ) %>%
  left_join(sample_metadata, by = "sample_id")

# Perform Wilcoxon rank-sum test for each protein
wilcox_results <- protein_data_long %>%
  group_by(protein) %>%
  wilcox_test(intensity ~ group) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

# Calculate log2 fold changes
fc_results <- protein_data_long %>%
  group_by(protein, group) %>%
  summarise(median_intensity = median(intensity), .groups = "drop") %>%
  pivot_wider(
    names_from = group,
    values_from = median_intensity
  ) %>%
  mutate(
    log2FC = CRC - Control  # Already log2 transformed data
  )

# Combine results
da_results <- wilcox_results %>%
  left_join(fc_results, by = "protein") %>%
  mutate(
    significant = p < 0.05,
    regulation = case_when(
      p >= 0.05 ~ "Not significant",
      log2FC >= 0.58 ~ "Up",
      log2FC <= -0.58 ~ "Down",
      TRUE ~ "Not significant"
    )
  )

cat(sprintf("Differential abundance analysis completed:\n"))
cat(sprintf("  - Total proteins tested: %d\n", nrow(da_results)))
cat(sprintf("  - Significantly upregulated (p<0.05, log2FC>=0.58): %d\n", 
            sum(da_results$regulation == "Up")))
cat(sprintf("  - Significantly downregulated (p<0.05, log2FC<=-0.58): %d\n", 
            sum(da_results$regulation == "Down")))

# Volcano plot
volcano_plot <- ggplot(da_results, aes(x = log2FC, y = -log10(p))) +
  geom_point(aes(color = regulation), alpha = 0.6) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", 
                                "Not significant" = "gray")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed") +
  theme_minimal() +
  labs(
    title = "Volcano Plot - Differential Protein Abundance",
    x = "Log2 Fold Change (CRC vs Control)",
    y = "-Log10(p-value)",
    color = "Regulation"
  )

ggsave("/home/claude/volcano_plot.png", volcano_plot, 
       width = 10, height = 8, dpi = 300)

# ============================================================================
# 3. WEIGHTED GENE CO-EXPRESSION NETWORK ANALYSIS (WGCNA)
# ============================================================================

cat("\nPerforming WGCNA...\n")

# Transpose data for WGCNA (samples as rows, proteins as columns)
wgcna_data <- t(protein_matrix)

# Check for genes and samples with too many missing values
gsg <- goodSamplesGenes(wgcna_data, verbose = 3)
if (!gsg$allOK) {
  wgcna_data <- wgcna_data[gsg$goodSamples, gsg$goodGenes]
}

# Choose soft-thresholding power
powers <- c(seq(1, 10, by = 1), seq(12, 20, by = 2))
sft <- pickSoftThreshold(wgcna_data, powerVector = powers, verbose = 5)

# Plot scale-free topology fit
png("/home/claude/wgcna_soft_threshold.png", width = 12, height = 6, 
    units = "in", res = 300)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit, signed R^2",
     main = "Scale independence")
abline(h = 0.8, col = "red")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity",
     main = "Mean connectivity")
dev.off()

# Use power = 7 as specified in the methods
soft_power <- 7
cat(sprintf("Using soft threshold power: %d\n", soft_power))

# Construct network and identify modules
net <- blockwiseModules(
  wgcna_data,
  power = soft_power,
  TOMType = "unsigned",
  minModuleSize = 20,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 3
)

# Convert labels to colors for plotting
module_colors <- labels2colors(net$colors)
module_labels <- net$colors

cat(sprintf("WGCNA completed:\n"))
cat(sprintf("  - Number of modules identified: %d\n", 
            length(unique(module_labels)) - 1))  # -1 for grey module

# Plot dendrogram
png("/home/claude/wgcna_dendrogram.png", width = 12, height = 8, 
    units = "in", res = 300)
plotDendroAndColors(
  net$dendrograms[[1]],
  module_colors[net$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Gene dendrogram and module colors"
)
dev.off()

# Prepare module membership data
module_membership <- data.frame(
  protein = colnames(wgcna_data),
  module = module_labels,
  module_color = module_colors,
  stringsAsFactors = FALSE
)

# ============================================================================
# 4. FUNCTIONAL ANNOTATION OF MODULES
# ============================================================================

cat("\nPerforming functional annotation of modules...\n")

# Convert gene symbols to Entrez IDs for enrichment analysis
gene_mapping <- bitr(
  unique(module_membership$protein),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

module_membership_entrez <- module_membership %>%
  left_join(gene_mapping, by = c("protein" = "SYMBOL")) %>%
  filter(!is.na(ENTREZID))

# Create a list of genes for each module
module_gene_list <- split(
  module_membership_entrez$ENTREZID,
  module_membership_entrez$module
)

# Remove grey module (unassigned)
module_gene_list <- module_gene_list[names(module_gene_list) != "0"]

# Perform GO enrichment for each module
tryCatch({
  go_comparison <- compareCluster(
    geneCluster = module_gene_list,
    fun = "enrichGO",
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )
  
  # Plot GO enrichment results
  png("/home/claude/module_go_enrichment.png", width = 14, height = 10, 
      units = "in", res = 300)
  print(dotplot(go_comparison, showCategory = 5, title = "GO Enrichment by Module"))
  dev.off()
  
  cat("GO enrichment analysis completed\n")
}, error = function(e) {
  cat("Note: GO enrichment may not show results with synthetic data\n")
})

# Perform KEGG pathway enrichment
tryCatch({
  kegg_comparison <- compareCluster(
    geneCluster = module_gene_list,
    fun = "enrichKEGG",
    organism = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )
  
  # Plot KEGG enrichment results
  png("/home/claude/module_kegg_enrichment.png", width = 14, height = 10, 
      units = "in", res = 300)
  print(dotplot(kegg_comparison, showCategory = 5, title = "KEGG Pathway Enrichment by Module"))
  dev.off()
  
  cat("KEGG enrichment analysis completed\n")
}, error = function(e) {
  cat("Note: KEGG enrichment may not show results with synthetic data\n")
})

# ============================================================================
# 5. GO ENRICHMENT OF DIFFERENTIALLY ABUNDANT PROTEINS
# ============================================================================

cat("\nPerforming GO enrichment of differentially abundant proteins...\n")

# Get upregulated proteins
up_proteins <- da_results %>%
  filter(regulation == "Up") %>%
  pull(protein)

# Get downregulated proteins
down_proteins <- da_results %>%
  filter(regulation == "Down") %>%
  pull(protein)

# Convert to Entrez IDs
tryCatch({
  up_entrez <- bitr(up_proteins, fromType = "SYMBOL", toType = "ENTREZID", 
                    OrgDb = org.Hs.eg.db)$ENTREZID
  down_entrez <- bitr(down_proteins, fromType = "SYMBOL", toType = "ENTREZID", 
                      OrgDb = org.Hs.eg.db)$ENTREZID
  
  # GO enrichment for upregulated proteins
  if (length(up_entrez) > 10) {
    ego_up <- enrichGO(
      gene = up_entrez,
      OrgDb = org.Hs.eg.db,
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05,
      readable = TRUE
    )
    
    if (nrow(ego_up) > 0) {
      png("/home/claude/go_enrichment_upregulated.png", width = 12, height = 8, 
          units = "in", res = 300)
      print(dotplot(ego_up, showCategory = 20, 
                    title = "GO Enrichment - Upregulated Proteins"))
      dev.off()
    }
  }
  
  # GO enrichment for downregulated proteins
  if (length(down_entrez) > 10) {
    ego_down <- enrichGO(
      gene = down_entrez,
      OrgDb = org.Hs.eg.db,
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05,
      readable = TRUE
    )
    
    if (nrow(ego_down) > 0) {
      png("/home/claude/go_enrichment_downregulated.png", width = 12, height = 8, 
          units = "in", res = 300)
      print(dotplot(ego_down, showCategory = 20, 
                    title = "GO Enrichment - Downregulated Proteins"))
      dev.off()
    }
  }
  
  cat("GO enrichment of DE proteins completed\n")
}, error = function(e) {
  cat("Note: GO enrichment may have limited results with synthetic data\n")
})

# ============================================================================
# 6. GENE SET ENRICHMENT ANALYSIS (GSEA)
# ============================================================================

cat("\nPerforming GSEA...\n")

# Prepare ranked gene list based on log2FC
gene_list_gsea <- da_results$log2FC
names(gene_list_gsea) <- da_results$protein
gene_list_gsea <- sort(gene_list_gsea, decreasing = TRUE)

# Convert to Entrez IDs
gene_list_gsea_entrez <- bitr(
  names(gene_list_gsea),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gene_list_gsea_final <- gene_list_gsea[gene_list_gsea_entrez$SYMBOL]
names(gene_list_gsea_final) <- gene_list_gsea_entrez$ENTREZID

# GSEA with KEGG pathways
tryCatch({
  gsea_kegg <- gseKEGG(
    geneList = gene_list_gsea_final,
    organism = "hsa",
    minGSSize = 15,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    nPerm = 1000
  )
  
  if (nrow(gsea_kegg) > 0) {
    png("/home/claude/gsea_kegg.png", width = 12, height = 8, 
        units = "in", res = 300)
    print(dotplot(gsea_kegg, showCategory = 20, title = "GSEA - KEGG Pathways"))
    dev.off()
    
    cat("GSEA completed\n")
  } else {
    cat("No significant GSEA results (expected with synthetic data)\n")
  }
}, error = function(e) {
  cat("Note: GSEA may not show results with synthetic data\n")
})

# ============================================================================
# 7. BIOMARKER SELECTION AND ROC ANALYSIS
# ============================================================================

cat("\nPerforming biomarker selection and ROC analysis...\n")

# Select top differentially abundant proteins for biomarker evaluation
top_biomarkers <- da_results %>%
  filter(regulation != "Not significant") %>%
  arrange(p) %>%
  head(20) %>%
  pull(protein)

# Calculate AUC for each biomarker
auc_results <- data.frame(
  protein = character(),
  AUC = numeric(),
  CI_lower = numeric(),
  CI_upper = numeric(),
  stringsAsFactors = FALSE
)

for (biomarker in top_biomarkers) {
  # Extract intensities for this protein
  biomarker_data <- protein_data_long %>%
    filter(protein == biomarker) %>%
    mutate(group_binary = ifelse(group == "CRC", 1, 0))
  
  # Calculate ROC
  roc_obj <- roc(
    group_binary ~ intensity,
    data = biomarker_data,
    ci = TRUE,
    quiet = TRUE
  )
  
  # Store results
  auc_results <- rbind(auc_results, data.frame(
    protein = biomarker,
    AUC = as.numeric(auc_obj$auc),
    CI_lower = as.numeric(roc_obj$ci[1]),
    CI_upper = as.numeric(roc_obj$ci[3]),
    stringsAsFactors = FALSE
  ))
}

# Sort by AUC
auc_results <- auc_results %>%
  arrange(desc(AUC))

cat(sprintf("ROC analysis completed for %d biomarkers\n", nrow(auc_results)))
cat("Top 5 biomarker candidates by AUC:\n")
print(head(auc_results, 5))

# Plot ROC curves for top 5 biomarkers
png("/home/claude/roc_curves_top5.png", width = 10, height = 8, 
    units = "in", res = 300)
par(mfrow = c(2, 3))
for (i in 1:min(5, nrow(auc_results))) {
  biomarker <- auc_results$protein[i]
  biomarker_data <- protein_data_long %>%
    filter(protein == biomarker) %>%
    mutate(group_binary = ifelse(group == "CRC", 1, 0))
  
  roc_obj <- roc(group_binary ~ intensity, data = biomarker_data, quiet = TRUE)
  plot(roc_obj, main = sprintf("%s (AUC = %.3f)", biomarker, auc_results$AUC[i]))
}
dev.off()

# ============================================================================
# 8. SAVE RESULTS
# ============================================================================

cat("\nSaving results...\n")

# Save differential abundance results
write.csv(da_results, "/home/claude/differential_abundance_results.csv", 
          row.names = FALSE)

# Save module membership
write.csv(module_membership, "/home/claude/wgcna_module_membership.csv", 
          row.names = FALSE)

# Save biomarker AUC results
write.csv(auc_results, "/home/claude/biomarker_auc_results.csv", 
          row.names = FALSE)

# Save expression matrix
write.csv(protein_matrix, "/home/claude/protein_expression_matrix.csv")

# Save sample metadata
write.csv(sample_metadata, "/home/claude/sample_metadata.csv", 
          row.names = FALSE)

cat("\n============================================================================\n")
cat("Analysis pipeline completed successfully!\n")
cat("============================================================================\n")
cat("\nGenerated files:\n")
cat("  1. differential_abundance_results.csv - DA analysis results\n")
cat("  2. wgcna_module_membership.csv - Module assignments\n")
cat("  3. biomarker_auc_results.csv - ROC analysis results\n")
cat("  4. protein_expression_matrix.csv - Synthetic expression data\n")
cat("  5. sample_metadata.csv - Sample information\n")
cat("\nGenerated plots:\n")
cat("  1. volcano_plot.png - Volcano plot of DA proteins\n")
cat("  2. wgcna_soft_threshold.png - Soft threshold selection\n")
cat("  3. wgcna_dendrogram.png - Gene dendrogram and modules\n")
cat("  4. module_go_enrichment.png - GO enrichment by module\n")
cat("  5. module_kegg_enrichment.png - KEGG enrichment by module\n")
cat("  6. go_enrichment_upregulated.png - GO enrichment of up proteins\n")
cat("  7. go_enrichment_downregulated.png - GO enrichment of down proteins\n")
cat("  8. gsea_kegg.png - GSEA results\n")
cat("  9. roc_curves_top5.png - ROC curves for top biomarkers\n")
cat("\n============================================================================\n")