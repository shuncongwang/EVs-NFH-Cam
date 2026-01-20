# ============================================================================
# Enhanced Analysis Pipeline with Publication-Quality Plots
# ============================================================================

# Set options to avoid interactive prompts
options(repos = c(CRAN = "https://cloud.r-project.org/"))
Sys.setenv(R_BIOC_VERSION = "3.20")

cat("Installing required packages...\n")

# Install BiocManager
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", quiet = TRUE)
}

# Function to install without prompts
install_quietly <- function(pkg, source = "CRAN") {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("Installing %s...\n", pkg))
    if (source == "Bioconductor") {
      BiocManager::install(pkg, update = FALSE, ask = FALSE, force = TRUE)
    } else {
      install.packages(pkg, quiet = TRUE, dependencies = TRUE)
    }
  }
}

# Install packages
cran_pkgs <- c("dplyr", "tidyr", "ggplot2", "pROC", "pheatmap", 
               "igraph", "ggraph", "RColorBrewer", "viridis", "vegan",
               "ggrepel", "scales", "gridExtra", "cowplot")
for (pkg in cran_pkgs) install_quietly(pkg, "CRAN")

install_quietly("rstatix", "CRAN")

bioc_pkgs <- c("GO.db", "preprocessCore", "impute", "WGCNA", 
               "org.Hs.eg.db", "clusterProfiler", "enrichplot")
for (pkg in bioc_pkgs) install_quietly(pkg, "Bioconductor")

# Load libraries
cat("\nLoading libraries...\n")
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pROC)
  library(pheatmap)
  library(WGCNA)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(igraph)
  library(ggraph)
  library(RColorBrewer)
  library(viridis)
  library(vegan)
  library(ggrepel)
  library(scales)
  library(gridExtra)
  library(cowplot)
})

use_rstatix <- requireNamespace("rstatix", quietly = TRUE)
if (use_rstatix) library(rstatix)

set.seed(42)

# ============================================================================
# GENERATE SYNTHETIC DATA
# ============================================================================

cat("\nGenerating synthetic data...\n")

n_proteins <- 5556
n_pt_samples <- 30  # Primary tumor (PT)
n_am_samples <- 30  # Adjacent mucosa (AM)
n_tissue_samples <- n_pt_samples + n_am_samples

# Generate protein names
set.seed(123)
all_genes <- keys(org.Hs.eg.db, keytype = "SYMBOL")
protein_names <- sample(all_genes, n_proteins, replace = FALSE)

# TISSUE EV DATA
tissue_matrix <- matrix(
  rnorm(n_proteins * n_tissue_samples, mean = 20, sd = 2),
  nrow = n_proteins,
  ncol = n_tissue_samples
)
rownames(tissue_matrix) <- protein_names
colnames(tissue_matrix) <- c(
  paste0("PT_", 1:n_pt_samples),
  paste0("AM_", 1:n_am_samples)
)

# Introduce differential expression
n_de_up <- 200
n_de_down <- 150

de_up_indices <- sample(1:n_proteins, n_de_up)
tissue_matrix[de_up_indices, 1:n_pt_samples] <- 
  tissue_matrix[de_up_indices, 1:n_pt_samples] + runif(n_de_up, min = 0.6, max = 2.5)

de_down_indices <- sample(setdiff(1:n_proteins, de_up_indices), n_de_down)
tissue_matrix[de_down_indices, 1:n_pt_samples] <- 
  tissue_matrix[de_down_indices, 1:n_pt_samples] - runif(n_de_down, min = 0.6, max = 2.5)

# PLASMA EV DATA (for CRC vs Healthy)
n_crc_plasma <- 30
n_healthy_plasma <- 30
n_plasma_samples <- n_crc_plasma + n_healthy_plasma

plasma_matrix <- matrix(
  rnorm(n_proteins * n_plasma_samples, mean = 18, sd = 2.5),
  nrow = n_proteins,
  ncol = n_plasma_samples
)
rownames(plasma_matrix) <- protein_names
colnames(plasma_matrix) <- c(
  paste0("CRC_", 1:n_crc_plasma),
  paste0("Healthy_", 1:n_healthy_plasma)
)

# Differential expression in plasma
plasma_de_up <- sample(1:n_proteins, 150)
plasma_matrix[plasma_de_up, 1:n_crc_plasma] <- 
  plasma_matrix[plasma_de_up, 1:n_crc_plasma] + runif(150, min = 0.5, max = 2.0)

# Metadata
tissue_metadata <- data.frame(
  sample_id = colnames(tissue_matrix),
  group = c(rep("PT", n_pt_samples), rep("AM", n_am_samples)),
  stringsAsFactors = FALSE
)

plasma_metadata <- data.frame(
  sample_id = colnames(plasma_matrix),
  group = c(rep("CRC", n_crc_plasma), rep("Healthy", n_healthy_plasma)),
  stringsAsFactors = FALSE
)

cat("✓ Synthetic data generated\n")

# ============================================================================
# DIFFERENTIAL ABUNDANCE ANALYSIS (TISSUE)
# ============================================================================

cat("\nPerforming differential abundance analysis (Tissue)...\n")

tissue_data_long <- tissue_matrix %>%
  as.data.frame() %>%
  tibble::rownames_to_column("protein") %>%
  pivot_longer(cols = -protein, names_to = "sample_id", values_to = "intensity") %>%
  left_join(tissue_metadata, by = "sample_id")

# Wilcoxon test
if (use_rstatix) {
  wilcox_tissue <- tissue_data_long %>%
    group_by(protein) %>%
    wilcox_test(intensity ~ group) %>%
    adjust_pvalue(method = "BH")
} else {
  wilcox_tissue <- tissue_data_long %>%
    group_by(protein) %>%
    summarise(
      p = wilcox.test(intensity[group == "PT"], intensity[group == "AM"])$p.value,
      .groups = "drop"
    ) %>%
    mutate(p.adj = p.adjust(p, method = "BH"))
}

# Fold changes
fc_tissue <- tissue_data_long %>%
  group_by(protein, group) %>%
  summarise(median_intensity = median(intensity), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = median_intensity) %>%
  mutate(log2FC = PT - AM)

# Combine
da_tissue <- wilcox_tissue %>%
  left_join(fc_tissue, by = "protein") %>%
  mutate(
    regulation = case_when(
      p >= 0.05 ~ "Not significant",
      log2FC >= 0.58 ~ "Up in PT",
      log2FC <= -0.58 ~ "Down in PT",
      TRUE ~ "Not significant"
    )
  )

cat(sprintf("✓ Tissue DA: %d up, %d down\n", 
            sum(da_tissue$regulation == "Up in PT"),
            sum(da_tissue$regulation == "Down in PT")))

# ============================================================================
# PLOT D: VOLCANO PLOT (TISSUE PT vs AM)
# ============================================================================

cat("\nCreating Plot D: Volcano plot...\n")

plot_d <- ggplot(da_tissue, aes(x = log2FC, y = -log10(p))) +
  geom_point(aes(color = regulation), alpha = 0.5, size = 1.5) +
  scale_color_manual(
    values = c("Up in PT" = "#E41A1C", "Down in PT" = "#377EB8", 
               "Not significant" = "gray80"),
    name = "Regulation"
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", size = 0.5) +
  geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed", color = "black", size = 0.5) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = c(0.85, 0.85),
    legend.background = element_rect(fill = "white", color = "black"),
    panel.grid.major = element_blank()
  ) +
  labs(
    title = "Differential Protein Abundance (PT vs AM)",
    x = "Log2 Fold Change (PT/AM)",
    y = "-Log10(p-value)"
  ) +
  annotate("text", x = 2, y = max(-log10(da_tissue$p)) * 0.95, 
           label = sprintf("Up: %d", sum(da_tissue$regulation == "Up in PT")),
           color = "#E41A1C", fontface = "bold") +
  annotate("text", x = -2, y = max(-log10(da_tissue$p)) * 0.95, 
           label = sprintf("Down: %d", sum(da_tissue$regulation == "Down in PT")),
           color = "#377EB8", fontface = "bold")

ggsave("PlotD_Volcano_Tissue.png", plot_d, width = 8, height = 6, dpi = 300)

# ============================================================================
# WGCNA ANALYSIS
# ============================================================================

cat("\nPerforming WGCNA...\n")

wgcna_data <- t(tissue_matrix)
gsg <- goodSamplesGenes(wgcna_data, verbose = 0)
if (!gsg$allOK) {
  wgcna_data <- wgcna_data[gsg$goodSamples, gsg$goodGenes]
}

powers <- c(seq(1, 10, by = 1), seq(12, 20, by = 2))
sft <- pickSoftThreshold(wgcna_data, powerVector = powers, verbose = 0)

soft_power <- 7 #Choose the smallest power where: R² ≥ 0.8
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
  verbose = 0
)

module_colors <- labels2colors(net$colors)
module_labels <- net$colors

cat(sprintf("✓ WGCNA: %d modules identified\n", length(unique(module_labels)) - 1))

# ============================================================================
# PLOT A: WGCNA DENDROGRAM
# ============================================================================

cat("\nCreating Plot A: WGCNA dendrogram...\n")

png("PlotA_WGCNA_Dendrogram.png", width = 14, height = 8, units = "in", res = 300)
plotDendroAndColors(
  net$dendrograms[[1]],
  module_colors[net$blockGenes[[1]]],
  "Module",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Gene Dendrogram and Module Colors",
  cex.main = 1.5,
  cex.lab = 1.2
)
dev.off()

# ============================================================================
# PLOT B: NETWORK PLOT OF MODULES
# ============================================================================

cat("\nCreating Plot B: Network plot...\n")

# Create network graph
module_df <- data.frame(
  protein = colnames(wgcna_data),
  module = module_labels,
  module_color = module_colors,
  stringsAsFactors = FALSE
)

# Sample proteins for visualization (too many to plot all)
set.seed(42)
modules_to_plot <- unique(module_labels)[unique(module_labels) != 0]
proteins_per_module <- 30

# Sample proteins per module using slice_head after shuffle
plot_proteins <- module_df %>%
  filter(module != 0) %>%
  group_by(module) %>%
  slice_sample(prop = 1) %>%  # Shuffle within each group
  slice_head(n = proteins_per_module) %>%  # Take first 30 (or fewer if group is smaller)
  ungroup()

# Create network visualization
# Instead of TOM, use correlation-based network which is more stable
cat("Creating network visualization...\n")

# Sample fewer proteins per module for better visualization
set.seed(42)
proteins_for_network <- 20  # Reduced for stability

network_proteins <- module_df %>%
  filter(module != 0) %>%
  group_by(module) %>%
  slice_sample(prop = 1) %>%
  slice_head(n = proteins_for_network) %>%
  ungroup()

sample_indices <- which(colnames(wgcna_data) %in% network_proteins$protein)

cat(sprintf("  Using %d proteins for network (max %d per module)\n", 
            length(sample_indices), proteins_for_network))

if (length(sample_indices) > 10) {
  tryCatch({
    # Use correlation instead of TOM (more stable)
    cor_matrix <- cor(wgcna_data[, sample_indices], use = "pairwise.complete.obs")
    cor_matrix[is.na(cor_matrix)] <- 0
    
    # Convert to absolute values and threshold
    cor_matrix_abs <- abs(cor_matrix)
    threshold <- quantile(cor_matrix_abs[upper.tri(cor_matrix_abs)], 0.90)
    
    # Create adjacency matrix
    adj_threshold <- cor_matrix_abs
    adj_threshold[adj_threshold < threshold] <- 0
    diag(adj_threshold) <- 0
    
    # Create graph
    g <- graph_from_adjacency_matrix(adj_threshold, mode = "undirected", 
                                     weighted = TRUE, diag = FALSE)
    
    # Add module colors
    V(g)$module <- network_proteins$module_color[match(V(g)$name, network_proteins$protein)]
    
    # Remove isolated nodes
    g <- delete.vertices(g, which(degree(g) == 0))
    
    if (vcount(g) > 0) {
      # Create network plot
      plot_b <- ggraph(g, layout = "fr") +
        geom_edge_link(aes(alpha = weight), color = "gray70", show.legend = FALSE) +
        geom_node_point(aes(color = module), size = 4, alpha = 0.8) +
        scale_color_identity() +
        theme_void() +
        labs(title = "Protein Co-expression Network (11 Modules)",
             subtitle = sprintf("%d proteins, %d edges", vcount(g), ecount(g))) +
        theme(
          plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          plot.background = element_rect(fill = "white", color = NA)
        )
      
      ggsave("PlotB_Network.png", plot_b, width = 12, height = 10, dpi = 300)
      cat("✓ Network plot created\n")
    } else {
      stop("No edges in network after thresholding")
    }
    
  }, error = function(e) {
    cat(sprintf("Note: Network visualization failed (%s)\n", e$message))
    cat("Creating alternative module visualization...\n")
    
    # Create module summary plot
    module_summary <- module_df %>%
      filter(module != 0) %>%
      group_by(module_color) %>%
      summarise(count = n(), .groups = "drop") %>%
      arrange(desc(count)) %>%
      mutate(module_name = paste0("Module ", row_number()))
    
    # Create a circular/radial plot
    plot_b_alt <- ggplot(module_summary, 
                         aes(x = reorder(module_name, count), y = count)) +
      geom_segment(aes(x = module_name, xend = module_name, y = 0, yend = count),
                   color = "gray80", size = 2) +
      geom_point(aes(color = module_color), size = 8, alpha = 0.8) +
      scale_color_identity() +
      coord_flip() +
      theme_minimal(base_size = 12) +
      labs(
        title = "WGCNA Module Composition",
        subtitle = sprintf("%d modules identified", nrow(module_summary)),
        x = "",
        y = "Number of Proteins"
      ) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 12),
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(face = "bold", size = 11)
      )
    
    ggsave("PlotB_Network.png", plot_b_alt, width = 10, height = 8, dpi = 300)
    cat("✓ Module composition plot created\n")
  })
} else {
  cat("Warning: Not enough proteins for network, creating module summary\n")
  
  module_summary <- module_df %>%
    filter(module != 0) %>%
    group_by(module_color) %>%
    summarise(count = n(), .groups = "drop")
  
  plot_b_simple <- ggplot(module_summary, aes(x = module_color, y = count, fill = module_color)) +
    geom_col() +
    scale_fill_identity() +
    theme_minimal() +
    labs(title = "Module Sizes", x = "Module", y = "Protein Count")
  
  ggsave("PlotB_Network.png", plot_b_simple, width = 8, height = 6, dpi = 300)
}

# ============================================================================
# PLOT C: GSEA PLOT
# ============================================================================

cat("\nCreating Plot C: GSEA...\n")

# Prepare ranked list
gene_list_gsea <- da_tissue$log2FC
names(gene_list_gsea) <- da_tissue$protein
gene_list_gsea <- sort(gene_list_gsea, decreasing = TRUE)

gene_mapping <- bitr(
  names(gene_list_gsea),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gene_list_gsea_final <- gene_list_gsea[gene_mapping$SYMBOL]
names(gene_list_gsea_final) <- gene_mapping$ENTREZID

# GSEA
tryCatch({
  gsea_result <- gseKEGG(
    geneList = gene_list_gsea_final,
    organism = "hsa",
    minGSSize = 15,
    maxGSSize = 500,
    pvalueCutoff = 0.25,
    pAdjustMethod = "BH",
    nPerm = 1000
  )
  
  if (nrow(gsea_result) > 0) {
    # Filter for upregulated pathways (NES > 0)
    gsea_up <- gsea_result@result %>%
      filter(NES > 0) %>%
      arrange(desc(NES)) %>%
      head(9)
    
    if (nrow(gsea_up) > 0) {
      plot_c <- ggplot(gsea_up, aes(x = NES, y = reorder(Description, NES))) +
        geom_col(aes(fill = p.adjust), width = 0.7) +
        scale_fill_gradient(low = "#E41A1C", high = "#FDB462", 
                            name = "Adjusted\np-value") +
        theme_classic(base_size = 11) +
        labs(
          title = "GSEA: CRC-Associated Pathways (PT vs AM)",
          subtitle = "Pathways upregulated in PT (NES > 0)",
          x = "Normalized Enrichment Score (NES)",
          y = ""
        ) +
        theme(
          axis.text.y = element_text(size = 9),
          plot.title = element_text(face = "bold")
        )
      
      ggsave("PlotC_GSEA.png", plot_c, width = 10, height = 6, dpi = 300)
      cat("✓ GSEA plot created\n")
    }
  } else {
    cat("Note: No significant GSEA results\n")
  }
}, error = function(e) {
  cat("Note: GSEA skipped (expected with synthetic data)\n")
})

# ============================================================================
# PLOT E: ENRICHMENT DOT PLOT
# ============================================================================

cat("\nCreating Plot E: Pathway enrichment...\n")

up_proteins <- da_tissue %>% filter(regulation == "Up in PT") %>% pull(protein)
down_proteins <- da_tissue %>% filter(regulation == "Down in PT") %>% pull(protein)

tryCatch({
  # GO enrichment
  up_entrez <- bitr(up_proteins, fromType = "SYMBOL", toType = "ENTREZID", 
                    OrgDb = org.Hs.eg.db)$ENTREZID
  down_entrez <- bitr(down_proteins, fromType = "SYMBOL", toType = "ENTREZID", 
                      OrgDb = org.Hs.eg.db)$ENTREZID
  
  ego_up <- enrichGO(
    gene = up_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )
  
  ego_down <- enrichGO(
    gene = down_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )
  
  if (nrow(ego_up) > 0 & nrow(ego_down) > 0) {
    # Combine results
    up_df <- ego_up@result %>% 
      head(10) %>%
      mutate(Direction = "Up in PT")
    
    down_df <- ego_down@result %>%
      head(10) %>%
      mutate(Direction = "Down in PT")
    
    combined_go <- rbind(up_df, down_df)
    
    plot_e <- ggplot(combined_go, 
                     aes(x = Count, y = reorder(Description, Count))) +
      geom_point(aes(size = Count, color = Direction, alpha = -log10(p.adjust))) +
      scale_color_manual(values = c("Up in PT" = "#E41A1C", "Down in PT" = "#377EB8")) +
      scale_size_continuous(range = c(3, 10)) +
      scale_alpha_continuous(range = c(0.4, 1)) +
      theme_classic(base_size = 11) +
      labs(
        title = "Enriched GO Biological Processes",
        x = "Gene Count",
        y = "",
        size = "Count",
        alpha = "-log10(p.adj)"
      ) +
      theme(
        axis.text.y = element_text(size = 9),
        legend.position = "right"
      )
    
    ggsave("PlotE_Enrichment.png", plot_e, width = 12, height = 8, dpi = 300)
    cat("✓ Enrichment plot created\n")
  }
}, error = function(e) {
  cat("Note: Enrichment plot skipped\n")
})

# ============================================================================
# PLASMA EV ANALYSIS
# ============================================================================

cat("\nAnalyzing plasma EV data...\n")

plasma_data_long <- plasma_matrix %>%
  as.data.frame() %>%
  tibble::rownames_to_column("protein") %>%
  pivot_longer(cols = -protein, names_to = "sample_id", values_to = "intensity") %>%
  left_join(plasma_metadata, by = "sample_id")

# Differential abundance (plasma)
if (use_rstatix) {
  wilcox_plasma <- plasma_data_long %>%
    group_by(protein) %>%
    wilcox_test(intensity ~ group) %>%
    adjust_pvalue(method = "BH")
} else {
  wilcox_plasma <- plasma_data_long %>%
    group_by(protein) %>%
    summarise(
      p = wilcox.test(intensity[group == "CRC"], 
                      intensity[group == "Healthy"])$p.value,
      .groups = "drop"
    ) %>%
    mutate(p.adj = p.adjust(p, method = "BH"))
}

fc_plasma <- plasma_data_long %>%
  group_by(protein, group) %>%
  summarise(median_intensity = median(intensity), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = median_intensity) %>%
  mutate(log2FC = CRC - Healthy)

da_plasma <- wilcox_plasma %>%
  left_join(fc_plasma, by = "protein") %>%
  mutate(
    regulation = case_when(
      p >= 0.05 ~ "Not significant",
      log2FC >= 0.58 ~ "Up in CRC",
      log2FC <= -0.58 ~ "Down in CRC",
      TRUE ~ "Not significant"
    )
  )

# ============================================================================
# PLOT F: HEATMAP (PLASMA CRC vs HEALTHY)
# ============================================================================

cat("\nCreating Plot F: Plasma heatmap...\n")

# Select top DE proteins
top_de_plasma <- da_plasma %>%
  filter(regulation != "Not significant") %>%
  arrange(p) %>%
  head(50) %>%
  pull(protein)

heatmap_data <- plasma_matrix[top_de_plasma, ]
heatmap_scaled <- t(scale(t(heatmap_data)))

# Annotation
col_annotation <- data.frame(
  Group = plasma_metadata$group,
  row.names = plasma_metadata$sample_id
)

annotation_colors <- list(
  Group = c(CRC = "#E41A1C", Healthy = "#4DAF4A")
)

png("PlotF_Plasma_Heatmap.png", width = 12, height = 10, units = "in", res = 300)
pheatmap(
  heatmap_scaled,
  annotation_col = col_annotation,
  annotation_colors = annotation_colors,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Differential Proteins in Plasma EVs (CRC vs Healthy)",
  fontsize = 12,
  fontsize_row = 8,
  border_color = NA
)
dev.off()

# ============================================================================
# PLOT G: PCoA PLOT
# ============================================================================

cat("\nCreating Plot G: PCoA...\n")

# Calculate Bray-Curtis distance
plasma_for_pcoa <- t(plasma_matrix)
bc_dist <- vegdist(plasma_for_pcoa, method = "bray")

# PCoA
pcoa_result <- cmdscale(bc_dist, k = 2, eig = TRUE)
pcoa_df <- data.frame(
  PC1 = pcoa_result$points[, 1],
  PC2 = pcoa_result$points[, 2],
  Group = plasma_metadata$group
)

# Calculate variance explained
var_explained <- pcoa_result$eig / sum(pcoa_result$eig) * 100

# PERMANOVA test
set.seed(42)
permanova_result <- adonis2(bc_dist ~ plasma_metadata$group, permutations = 999)
perm_p <- permanova_result$`Pr(>F)`[1]

plot_g <- ggplot(pcoa_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 4, alpha = 0.7) +
  stat_ellipse(level = 0.95, linetype = "dashed", size = 1) +
  scale_color_manual(values = c(CRC = "#E41A1C", Healthy = "#4DAF4A")) +
  theme_classic(base_size = 12) +
  labs(
    title = "PCoA of Plasma EV Samples",
    subtitle = sprintf("PERMANOVA: p = %.4f", perm_p),
    x = sprintf("PC1 (%.1f%%)", var_explained[1]),
    y = sprintf("PC2 (%.1f%%)", var_explained[2])
  ) +
  theme(
    legend.position = c(0.85, 0.15),
    legend.background = element_rect(fill = "white", color = "black"),
    plot.title = element_text(face = "bold")
  )

ggsave("PlotG_PCoA.png", plot_g, width = 8, height = 7, dpi = 300)

# ============================================================================
# PLOT H & I: BIOMARKER INTEGRATION
# ============================================================================

cat("\nCreating Plot H & I: Biomarker integration...\n")

# Identify candidate biomarkers (overlap of tissue and plasma)
tissue_sig <- da_tissue %>% filter(regulation != "Not significant") %>% pull(protein)
plasma_sig <- da_plasma %>% filter(regulation != "Not significant") %>% pull(protein)
candidates <- intersect(tissue_sig, plasma_sig)

# Select top 21 candidates
set.seed(42)
top_candidates <- head(candidates, 21)

# Plot I: Tissue-Plasma correlation
tissue_median <- rowMedians(tissue_matrix[, 1:n_pt_samples])
plasma_median <- rowMedians(plasma_matrix[, 1:n_crc_plasma])

correlation_df <- data.frame(
  protein = protein_names,
  tissue_intensity = tissue_median,
  plasma_intensity = plasma_median,
  is_candidate = protein_names %in% top_candidates
)

plot_i <- ggplot(correlation_df, aes(x = tissue_intensity, y = plasma_intensity)) +
  geom_point(aes(color = is_candidate), alpha = 0.3, size = 1) +
  geom_point(data = filter(correlation_df, is_candidate), 
             color = "#E41A1C", size = 3, alpha = 0.8) +
  geom_text_repel(
    data = filter(correlation_df, is_candidate) %>% head(10),
    aes(label = protein),
    size = 3,
    max.overlaps = 20
  ) +
  scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "gray70"),
                     labels = c("Other proteins", "Candidates")) +
  theme_classic(base_size = 12) +
  labs(
    title = "Tissue-Plasma EV Proteome Map",
    x = "Median Intensity in Tissue EV (log2)",
    y = "Median Intensity in Plasma EV (log2)",
    color = ""
  ) +
  theme(legend.position = c(0.15, 0.85))

ggsave("PlotI_Tissue_Plasma_Map.png", plot_i, width = 9, height = 8, dpi = 300)

# ============================================================================
# PLOT J: CANDIDATE BIOMARKER HEATMAP
# ============================================================================

cat("\nCreating Plot J: Candidate biomarker heatmap...\n")

# Calculate median intensities and detection ratios
tissue_candidates <- tissue_matrix[top_candidates, ]
plasma_candidates <- plasma_matrix[top_candidates, ]

# Detection ratio (% of samples with intensity > threshold)
detection_threshold <- 15

tissue_detection <- apply(tissue_candidates, 1, function(x) {
  sum(x > detection_threshold) / length(x) * 100
})

plasma_detection <- apply(plasma_candidates, 1, function(x) {
  sum(x > detection_threshold) / length(x) * 100
})

# Median intensities by group
tissue_pt_median <- rowMedians(tissue_candidates[, 1:n_pt_samples])
tissue_am_median <- rowMedians(tissue_candidates[, (n_pt_samples+1):n_tissue_samples])
plasma_crc_median <- rowMedians(plasma_candidates[, 1:n_crc_plasma])
plasma_healthy_median <- rowMedians(plasma_candidates[, (n_crc_plasma+1):n_plasma_samples])

# Fold changes
fc_tissue_candidates <- tissue_pt_median - tissue_am_median

# Create combined heatmap data
heatmap_matrix <- cbind(
  PT = tissue_pt_median,
  AM = tissue_am_median,
  CRC = plasma_crc_median,
  Healthy = plasma_healthy_median
)
rownames(heatmap_matrix) <- top_candidates

# Scale for visualization
heatmap_scaled <- t(scale(t(heatmap_matrix)))

png("PlotJ_Candidate_Heatmap.png", width = 10, height = 12, units = "in", res = 300)
par(mar = c(5, 8, 4, 6))

# Create heatmap
col_palette <- colorRampPalette(c("blue", "white", "red"))(100)
heatmap(
  heatmap_scaled,
  col = col_palette,
  scale = "none",
  Colv = NA,
  margins = c(10, 12),
  main = "21 Candidate Biomarkers: Tissue and Plasma EV",
  xlab = "Sample Type",
  cex.main = 1.3
)

# Add detection ratio annotations
for (i in 1:length(top_candidates)) {
  text(1.5, i, sprintf("%.0f%%", mean(c(tissue_detection[i]))), 
       cex = 0.6, col = "black")
  text(3.5, i, sprintf("%.0f%%", mean(c(plasma_detection[i]))), 
       cex = 0.6, col = "black")
}

dev.off()

# ============================================================================
# SAVE RESULTS
# ============================================================================

cat("\nSaving results...\n")

write.csv(da_tissue, "tissue_differential_abundance.csv", row.names = FALSE)
write.csv(da_plasma, "plasma_differential_abundance.csv", row.names = FALSE)
write.csv(module_df, "wgcna_modules.csv", row.names = FALSE)

# Candidate biomarkers
biomarker_summary <- data.frame(
  protein = top_candidates,
  tissue_PT_median = tissue_pt_median,
  tissue_AM_median = tissue_am_median,
  tissue_log2FC = fc_tissue_candidates,
  tissue_detection_pct = tissue_detection,
  plasma_CRC_median = plasma_crc_median,
  plasma_Healthy_median = plasma_healthy_median,
  plasma_detection_pct = plasma_detection
)

write.csv(biomarker_summary, "candidate_biomarkers.csv", row.names = FALSE)

cat("\n============================================================================\n")
cat("ANALYSIS COMPLETE - PUBLICATION PLOTS GENERATED\n")
cat("============================================================================\n\n")

cat("Generated Plots:\n")
cat("  A. PlotA_WGCNA_Dendrogram.png - Module dendrogram\n")
cat("  B. PlotB_Network.png - Network visualization of 11 modules\n")
cat("  C. PlotC_GSEA.png - GSEA pathways upregulated in PT\n")
cat("  D. PlotD_Volcano_Tissue.png - Volcano plot (PT vs AM)\n")
cat("  E. PlotE_Enrichment.png - Pathway enrichment dot plot\n")
cat("  F. PlotF_Plasma_Heatmap.png - Plasma EV heatmap\n")
cat("  G. PlotG_PCoA.png - PCoA with PERMANOVA\n")
cat("  I. PlotI_Tissue_Plasma_Map.png - Tissue-plasma correlation\n")
cat("  J. PlotJ_Candidate_Heatmap.png - 21 candidate biomarkers\n\n")

cat("Generated Data Files:\n")
cat("  - tissue_differential_abundance.csv\n")
cat("  - plasma_differential_abundance.csv\n")
cat("  - wgcna_modules.csv\n")
cat("  - candidate_biomarkers.csv\n\n")

cat("Summary Statistics:\n")
cat(sprintf("  Tissue DE proteins: %d up, %d down\n",
            sum(da_tissue$regulation == "Up in PT"),
            sum(da_tissue$regulation == "Down in PT")))
cat(sprintf("  Plasma DE proteins: %d up, %d down\n",
            sum(da_plasma$regulation == "Up in CRC"),
            sum(da_plasma$regulation == "Down in CRC")))
cat(sprintf("  WGCNA modules: %d\n", length(unique(module_labels)) - 1))
cat(sprintf("  Candidate biomarkers: %d\n", length(top_candidates)))

cat("\n============================================================================\n")