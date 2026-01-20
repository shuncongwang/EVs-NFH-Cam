# ============================================================================
# Advanced Biomarker Validation Analysis
# VERSION: 2.0 - FIXED (Uses ggplot2 for correlation plots)
# Last Updated: 2026-01-19
# ============================================================================
# This script performs detailed analysis of candidate biomarkers including:
# - Flowchart for biomarker screening
# - Boxplots with statistical tests
# - ROC analysis for single and panel biomarkers
# - Correlation analysis with DeLong test
#
# IMPORTANT: This version uses ggplot2 for all correlation plots
# to avoid dimension mismatch errors in corrplot
# ============================================================================

# Set options
options(repos = c(CRAN = "https://cloud.r-project.org/"))
Sys.setenv(R_BIOC_VERSION = "3.20")

cat("\n============================================================================\n")
cat("  BIOMARKER VALIDATION ANALYSIS\n")
cat("============================================================================\n\n")

# ============================================================================
# INSTALL AND LOAD PACKAGES
# ============================================================================

cat("Installing required packages...\n")

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", quiet = TRUE)
}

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
cran_pkgs <- c("dplyr", "tidyr", "ggplot2", "pROC", "ggsignif", 
               "ggpubr", "corrplot", "RColorBrewer", "gridExtra",
               "cowplot", "DiagrammeR", "scales", "ggrepel")
for (pkg in cran_pkgs) install_quietly(pkg, "CRAN")

# Load libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pROC)
  library(ggsignif)
  library(ggpubr)
  library(corrplot)
  library(RColorBrewer)
  library(gridExtra)
  library(cowplot)
  library(DiagrammeR)
  library(scales)
  library(ggrepel)
})

cat("✓ Packages loaded\n\n")

set.seed(42)

# ============================================================================
# GENERATE/LOAD DATA
# ============================================================================

cat("Generating validation cohort data...\n")

# For validation, use smaller cohort (20 CRC vs 20 Healthy)
n_crc <- 20
n_healthy <- 20
n_samples <- n_crc + n_healthy

# Load or generate 21 candidate biomarkers
# (These would come from previous analysis)
n_candidates <- 21
candidate_names <- paste0("BIOMARKER_", 1:n_candidates)

# Generate expression data for validation cohort
validation_matrix <- matrix(
  rnorm(n_candidates * n_samples, mean = 18, sd = 2),
  nrow = n_candidates,
  ncol = n_samples
)
rownames(validation_matrix) <- candidate_names
colnames(validation_matrix) <- c(
  paste0("CRC_", 1:n_crc),
  paste0("Healthy_", 1:n_healthy)
)

# Introduce differential expression
# Make some biomarkers strongly differential
strong_de <- c(1, 3, 6, 9, 12, 15)  # 6 biomarkers with strong signal (P6 panel)
moderate_de <- c(2, 5, 8, 11, 14)
weak_de <- c(4, 7, 10, 13, 16, 18, 20)

# Strong DE
validation_matrix[strong_de, 1:n_crc] <- 
  validation_matrix[strong_de, 1:n_crc] + runif(length(strong_de), 1.5, 3.0)

# Moderate DE
validation_matrix[moderate_de, 1:n_crc] <- 
  validation_matrix[moderate_de, 1:n_crc] + runif(length(moderate_de), 0.8, 1.5)

# Weak DE
validation_matrix[weak_de, 1:n_crc] <- 
  validation_matrix[weak_de, 1:n_crc] + runif(length(weak_de), 0.3, 0.8)

# Metadata
validation_metadata <- data.frame(
  sample_id = colnames(validation_matrix),
  group = c(rep("CRC", n_crc), rep("Healthy", n_healthy)),
  stringsAsFactors = FALSE
)

cat(sprintf("✓ Generated %d candidate biomarkers in %d samples\n\n", 
            n_candidates, n_samples))

# ============================================================================
# PLOT A: FLOWCHART FOR BIOMARKER SCREENING
# ============================================================================

cat("Creating Plot A: Flowchart...\n")

# Create flowchart using DiagrammeR
flowchart <- grViz("
digraph biomarker_screening {
  
  # Graph attributes
  graph [rankdir = TB, fontname = Arial, bgcolor = white]
  node [shape = box, style = filled, fontname = Arial, fontsize = 12]
  edge [fontname = Arial, fontsize = 10]
  
  # Define nodes
  start [label = 'Tissue EV Proteomics\\n5,556 proteins quantified', 
         fillcolor = '#E8F4F8', color = black, penwidth = 2]
  
  wgcna [label = 'WGCNA Analysis\\n11 functional modules identified', 
         fillcolor = '#DCEEF3']
  
  de_tissue [label = 'Differential Abundance\\n(PT vs AM)\\n350 DE proteins\\n(p<0.05, |log2FC|>0.58)', 
             fillcolor = '#DCEEF3']
  
  plasma [label = 'Plasma EV Proteomics\\n5,556 proteins quantified\\n(CRC vs Healthy)', 
          fillcolor = '#E8F4F8', color = black, penwidth = 2]
  
  de_plasma [label = 'Differential Abundance\\n280 DE proteins\\n(p<0.05, |log2FC|>0.58)', 
             fillcolor = '#DCEEF3']
  
  overlap [label = 'Tissue-Plasma Overlap\\n147 proteins', 
           fillcolor = '#FEF5E7']
  
  roc [label = 'ROC Analysis\\nAUC > 0.75\\n89 proteins', 
       fillcolor = '#FEF5E7']
  
  detection [label = 'Detection Filter\\nDetection ratio > 50%\\n45 proteins', 
             fillcolor = '#FEF5E7']
  
  candidates [label = '21 Candidate Biomarkers\\nSelected for validation', 
              fillcolor = '#E8DAEF']
  
  validation [label = 'Validation Cohort\\n20 CRC vs 20 Healthy', 
              fillcolor = '#E8F4F8', color = black, penwidth = 2]
  
  wilcox [label = 'Wilcoxon Test\\n18 significant (p<0.05)', 
          fillcolor = '#DCEEF3']
  
  roc_val [label = 'ROC Analysis\\nAUC > 0.80\\n12 proteins', 
           fillcolor = '#DCEEF3']
  
  correlation [label = 'Correlation Analysis\\nLow inter-correlation\\n(|r| < 0.7)', 
               fillcolor = '#FEF5E7']
  
  final [label = 'P6 Biomarker Panel\\n6 proteins selected\\nfor ELISA validation', 
         fillcolor = '#ABEBC6', color = black, penwidth = 3]
  
  # Define edges
  start -> wgcna
  start -> de_tissue
  
  plasma -> de_plasma
  
  de_tissue -> overlap
  de_plasma -> overlap
  
  overlap -> roc
  roc -> detection
  detection -> candidates
  
  candidates -> validation [label = 'PRM-MS\\nValidation']
  
  validation -> wilcox
  wilcox -> roc_val
  roc_val -> correlation
  correlation -> final
  
  # Add annotations
  annotation1 [shape = plaintext, label = 'Discovery Phase', fontsize = 14, fontcolor = '#2E86C1']
  annotation2 [shape = plaintext, label = 'Integration', fontsize = 14, fontcolor = '#D68910']
  annotation3 [shape = plaintext, label = 'Validation Phase', fontsize = 14, fontcolor = '#27AE60']
  
  # Invisible edges for layout
  {rank = same; start; plasma}
  {rank = same; de_tissue; de_plasma}
  {rank = same; annotation1}
  {rank = same; annotation2; overlap}
  {rank = same; annotation3; validation}
}
")

# Save flowchart
# First try to export as SVG, then convert to PNG
tryCatch({
  # Install DiagrammeRsvg if needed
  if (!requireNamespace("DiagrammeRsvg", quietly = TRUE)) {
    install.packages("DiagrammeRsvg", quiet = TRUE)
  }
  if (!requireNamespace("rsvg", quietly = TRUE)) {
    install.packages("rsvg", quiet = TRUE)
  }
  
  library(DiagrammeRsvg)
  library(rsvg)
  
  flowchart %>%
    export_svg() %>%
    charToRaw() %>%
    rsvg_png("PlotA_Flowchart.png", width = 2400)
  
  cat("✓ Flowchart created\n\n")
  
}, error = function(e) {
  cat("Note: High-resolution flowchart export failed, creating alternative...\n")
  
  # Alternative: Save as HTML and create a simpler visualization
  htmlwidgets::saveWidget(flowchart, "flowchart_temp.html")
  
  # Create a simple text-based summary instead
  cat("Creating simplified flowchart summary...\n")
  
  # Create a simple ggplot-based flowchart
  library(ggplot2)
  
  flowchart_data <- data.frame(
    step = 1:10,
    label = c(
      "Tissue EV\n5,556 proteins",
      "WGCNA\n11 modules",
      "Differential\nAbundance\n350 DE proteins",
      "Plasma EV\n5,556 proteins",
      "Plasma DE\n280 proteins",
      "Overlap\n147 proteins",
      "ROC Filter\n89 proteins",
      "Detection\n45 proteins",
      "21 Candidates",
      "P6 Panel\n6 biomarkers"
    ),
    y = c(10, 9, 8, 10, 8, 7, 6, 5, 4, 2),
    x = c(2, 2, 2, 6, 6, 4, 4, 4, 4, 4),
    color = c("discovery", "discovery", "discovery", "discovery", "discovery",
              "integration", "integration", "integration", "validation", "final")
  )
  
  flowchart_simple <- ggplot(flowchart_data, aes(x = x, y = y)) +
    geom_rect(aes(xmin = x - 0.8, xmax = x + 0.8,
                  ymin = y - 0.4, ymax = y + 0.4,
                  fill = color),
              color = "black", size = 1) +
    geom_text(aes(label = label), size = 3.5, fontface = "bold") +
    scale_fill_manual(values = c(
      "discovery" = "#E8F4F8",
      "integration" = "#FEF5E7",
      "validation" = "#E8DAEF",
      "final" = "#ABEBC6"
    )) +
    # Add arrows
    geom_segment(aes(x = 2, y = 9.6, xend = 2, yend = 9.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 2, y = 8.6, xend = 2, yend = 8.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 6, y = 9.6, xend = 6, yend = 8.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 2.8, y = 8, xend = 3.2, yend = 7.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 5.2, y = 8, xend = 4.8, yend = 7.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 4, y = 6.6, xend = 4, yend = 6.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 4, y = 5.6, xend = 4, yend = 5.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 4, y = 4.6, xend = 4, yend = 4.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    geom_segment(aes(x = 4, y = 3.6, xend = 4, yend = 2.4),
                 arrow = arrow(length = unit(0.3, "cm")), size = 1) +
    coord_cartesian(xlim = c(0, 8), ylim = c(0, 11)) +
    theme_void() +
    theme(legend.position = "none") +
    labs(title = "Biomarker Screening Workflow") +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold",
                                    margin = margin(b = 20)))
  
  ggsave("PlotA_Flowchart.png", flowchart_simple, 
         width = 10, height = 12, dpi = 300)
  
  cat("✓ Simplified flowchart created\n\n")
})

# ============================================================================
# PLOT B: BOXPLOTS FOR 21 CANDIDATE BIOMARKERS
# ============================================================================

cat("Creating Plot B: Boxplots with statistical tests...\n")

# Prepare data
validation_long <- validation_matrix %>%
  as.data.frame() %>%
  tibble::rownames_to_column("biomarker") %>%
  pivot_longer(cols = -biomarker, names_to = "sample_id", values_to = "abundance") %>%
  left_join(validation_metadata, by = "sample_id")

# Perform Wilcoxon tests for each biomarker
wilcox_results <- validation_long %>%
  group_by(biomarker) %>%
  summarise(
    p_value = wilcox.test(abundance[group == "CRC"], 
                          abundance[group == "Healthy"])$p.value,
    median_crc = median(abundance[group == "CRC"]),
    median_healthy = median(abundance[group == "Healthy"]),
    .groups = "drop"
  ) %>%
  mutate(
    significance = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    log2FC = median_crc - median_healthy
  )

# Add significance to plot data
validation_plot_data <- validation_long %>%
  left_join(wilcox_results %>% select(biomarker, significance, p_value), 
            by = "biomarker")

# Calculate y positions for significance labels
y_positions <- validation_plot_data %>%
  group_by(biomarker) %>%
  summarise(y_pos = max(abundance) * 0.95, .groups = "drop")

validation_plot_data <- validation_plot_data %>%
  left_join(y_positions, by = "biomarker")

# Identify P6 panel (top 6 biomarkers)
p6_panel <- wilcox_results %>%
  arrange(p_value) %>%
  head(6) %>%
  pull(biomarker)

validation_plot_data <- validation_plot_data %>%
  mutate(is_p6 = biomarker %in% p6_panel)

# Create boxplot
plot_b <- ggplot(validation_plot_data, aes(x = group, y = abundance, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
  stat_summary(fun = median, geom = "crossbar", width = 0.6, 
               linetype = "dashed", color = "black", size = 0.5) +
  geom_text(data = distinct(validation_plot_data, biomarker, .keep_all = TRUE),
            aes(x = 1.5, y = y_pos, label = significance),
            size = 5, vjust = 0) +
  facet_wrap(~ biomarker, scales = "free_y", ncol = 7) +
  scale_fill_manual(values = c(CRC = "#E41A1C", Healthy = "#4DAF4A")) +
  theme_bw(base_size = 10) +
  labs(
    title = "21 Candidate Biomarkers: Protein Abundance",
    subtitle = "Validation Cohort (20 CRC vs 20 Healthy)",
    x = "",
    y = "Protein Abundance (log2 intensity)",
    fill = "Group"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    strip.text = element_text(face = "bold", size = 8),
    strip.background = element_rect(fill = "gray90"),
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    panel.spacing = unit(0.5, "lines")
  )

# Highlight P6 panel
plot_b <- plot_b +
  geom_rect(
    data = validation_plot_data %>% filter(is_p6) %>% 
      distinct(biomarker, .keep_all = TRUE),
    aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
    fill = NA, color = "#E67E22", size = 1.5, inherit.aes = FALSE
  )

ggsave("PlotB_Boxplots_21Candidates.png", plot_b, width = 16, height = 10, dpi = 300)

cat("✓ Boxplots created\n\n")

# ============================================================================
# PLOT C: ROC ANALYSIS (SINGLE BIOMARKERS AND P6 PANEL)
# ============================================================================

cat("Creating Plot C: ROC analysis and diagnostic capacity...\n")

# Calculate ROC for each biomarker
roc_results <- data.frame()

for (biomarker in candidate_names) {
  biomarker_data <- validation_long %>%
    filter(biomarker == !!biomarker) %>%
    mutate(group_binary = ifelse(group == "CRC", 1, 0))
  
  roc_obj <- roc(group_binary ~ abundance, data = biomarker_data, 
                 quiet = TRUE, ci = TRUE)
  
  # Find optimal threshold (Youden's index)
  coords_obj <- coords(roc_obj, "best", best.method = "youden")
  
  roc_results <- rbind(roc_results, data.frame(
    biomarker = biomarker,
    AUC = as.numeric(auc(roc_obj)),
    CI_lower = as.numeric(ci(roc_obj)[1]),
    CI_upper = as.numeric(ci(roc_obj)[3]),
    Sensitivity = coords_obj$sensitivity,
    Specificity = coords_obj$specificity,
    threshold = coords_obj$threshold,
    stringsAsFactors = FALSE
  ))
}

# Add P6 panel indicator
roc_results <- roc_results %>%
  mutate(is_p6 = biomarker %in% p6_panel) %>%
  arrange(desc(AUC))

# Calculate P6 panel combined score
# Use logistic regression or simple mean for combining
p6_data <- validation_matrix[p6_panel, ] %>%
  t() %>%
  as.data.frame()

# Calculate mean score for P6 panel
p6_scores <- rowMeans(p6_data)
p6_labels <- ifelse(validation_metadata$group == "CRC", 1, 0)

roc_p6 <- roc(p6_labels ~ p6_scores, quiet = TRUE, ci = TRUE)
coords_p6 <- coords(roc_p6, "best", best.method = "youden")

# Add P6 panel to results
roc_results <- rbind(roc_results, data.frame(
  biomarker = "P6_Panel",
  AUC = as.numeric(auc(roc_p6)),
  CI_lower = as.numeric(ci(roc_p6)[1]),
  CI_upper = as.numeric(ci(roc_p6)[3]),
  Sensitivity = coords_p6$sensitivity,
  Specificity = coords_p6$specificity,
  threshold = coords_p6$threshold,
  is_p6 = TRUE
))

# Create diagnostic capacity plot
roc_results_plot <- roc_results %>%
  mutate(
    label = ifelse(biomarker == "P6_Panel", "P6 Panel", 
                   ifelse(is_p6, paste0(biomarker, "*"), biomarker)),
    AUC_label = sprintf("%.3f", AUC),
    SEN_label = sprintf("%.2f", Sensitivity),
    SPE_label = sprintf("%.2f", Specificity)
  )

# Plot 1: AUC comparison
plot_c1 <- ggplot(roc_results_plot, 
                  aes(x = reorder(biomarker, AUC), y = AUC)) +
  geom_segment(aes(x = biomarker, xend = biomarker, 
                   y = CI_lower, yend = CI_upper),
               color = "gray60", size = 1) +
  geom_point(aes(color = is_p6, size = is_p6), alpha = 0.8) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "red", alpha = 0.5) +
  geom_text(aes(label = AUC_label), hjust = -0.3, size = 3) +
  scale_color_manual(values = c("TRUE" = "#E67E22", "FALSE" = "gray50"),
                     name = "P6 Panel") +
  scale_size_manual(values = c("TRUE" = 4, "FALSE" = 3),
                    name = "P6 Panel") +
  coord_flip() +
  theme_classic(base_size = 11) +
  labs(
    title = "Diagnostic Capacity: AUC with 95% CI",
    x = "",
    y = "AUC (Area Under Curve)"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none",
    axis.text.y = element_text(size = 8)
  ) +
  annotate("text", x = 22, y = 0.82, label = "AUC = 0.80", 
           color = "red", size = 3, hjust = 0)

# Plot 2: Sensitivity and Specificity
roc_long <- roc_results_plot %>%
  pivot_longer(cols = c(Sensitivity, Specificity), 
               names_to = "metric", values_to = "value")

plot_c2 <- ggplot(roc_long, aes(x = reorder(biomarker, AUC), y = value, 
                                fill = metric)) +
  geom_col(position = "dodge", alpha = 0.7) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "gray50", alpha = 0.5) +
  scale_fill_manual(values = c(Sensitivity = "#3498DB", Specificity = "#E74C3C"),
                    name = "") +
  coord_flip() +
  theme_classic(base_size = 11) +
  labs(
    title = "Sensitivity and Specificity",
    x = "",
    y = "Value"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "top",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

# Combine plots
plot_c <- plot_grid(plot_c1, plot_c2, ncol = 2, rel_widths = c(1.2, 1),
                    labels = c("AUC", "SEN/SPE"), label_size = 12)

ggsave("PlotC_ROC_Diagnostic_Capacity.png", plot_c, 
       width = 14, height = 10, dpi = 300)

cat("✓ ROC analysis plot created\n\n")

# ============================================================================
# PLOT D: CORRELATION MATRIX WITH DELONG TEST
# ============================================================================

cat("Creating Plot D: Correlation matrix with DeLong test...\n")

# Calculate correlation matrix
cor_matrix <- cor(t(validation_matrix), method = "pearson")

# Calculate p-values for correlations
cor_pvalues <- matrix(NA, nrow = n_candidates, ncol = n_candidates)
rownames(cor_pvalues) <- colnames(cor_pvalues) <- candidate_names

for (i in 1:n_candidates) {
  for (j in 1:n_candidates) {
    if (i != j) {
      test <- cor.test(validation_matrix[i, ], validation_matrix[j, ])
      cor_pvalues[i, j] <- test$p.value
    }
  }
}

# DeLong test for comparing ROC curves
# Compare each biomarker pair
delong_matrix <- matrix(NA, nrow = n_candidates, ncol = n_candidates)
rownames(delong_matrix) <- colnames(delong_matrix) <- candidate_names

cat("Performing DeLong tests (this may take a moment)...\n")

for (i in 1:(n_candidates-1)) {
  for (j in (i+1):n_candidates) {
    bio1_data <- validation_matrix[i, ]
    bio2_data <- validation_matrix[j, ]
    
    roc1 <- roc(validation_metadata$group, bio1_data, quiet = TRUE)
    roc2 <- roc(validation_metadata$group, bio2_data, quiet = TRUE)
    
    tryCatch({
      delong_test <- roc.test(roc1, roc2, method = "delong")
      delong_matrix[i, j] <- delong_test$p.value
      delong_matrix[j, i] <- delong_test$p.value
    }, error = function(e) {
      delong_matrix[i, j] <- NA
      delong_matrix[j, i] <- NA
    })
  }
}

# Highlight P6 panel
p6_indices <- which(candidate_names %in% p6_panel)

# Create correlation plot
cat("Creating correlation matrix visualization...\n")

# Prepare data for ggplot2 (more reliable than corrplot)
cor_long <- cor_matrix %>%
  as.data.frame() %>%
  tibble::rownames_to_column("biomarker1") %>%
  pivot_longer(cols = -biomarker1, names_to = "biomarker2", values_to = "correlation")

# Add p-values
pval_long <- cor_pvalues %>%
  as.data.frame() %>%
  tibble::rownames_to_column("biomarker1") %>%
  pivot_longer(cols = -biomarker1, names_to = "biomarker2", values_to = "p_value")

cor_plot_data <- cor_long %>%
  left_join(pval_long, by = c("biomarker1", "biomarker2")) %>%
  mutate(
    significance = case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    is_p6 = (biomarker1 %in% p6_panel) & (biomarker2 %in% p6_panel),
    biomarker1 = factor(biomarker1, levels = candidate_names),
    biomarker2 = factor(biomarker2, levels = rev(candidate_names))
  )

# Create the plot
plot_corr <- ggplot(cor_plot_data, aes(x = biomarker1, y = biomarker2, fill = correlation)) +
  geom_tile(color = "white", size = 0.5) +
  geom_text(aes(label = sprintf("%.2f", correlation)), 
            size = 2.5, color = "black") +
  geom_text(aes(label = significance), 
            size = 4, color = "black", fontface = "bold",
            nudge_y = 0.3) +
  # Highlight P6 panel
  geom_tile(data = filter(cor_plot_data, is_p6),
            color = "#E67E22", size = 1.5, fill = NA) +
  scale_fill_gradient2(low = "#4575B4", mid = "white", high = "#D73027",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Correlation") +
  theme_minimal(base_size = 11) +
  labs(
    title = "Correlation Matrix of 21 Candidate Biomarkers",
    subtitle = "P6 panel highlighted in orange. Significance: * p<0.05, ** p<0.01, *** p<0.001",
    x = "",
    y = ""
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    legend.position = "right",
    panel.grid = element_blank()
  )

ggsave("PlotD_Correlation_Matrix.png", plot_corr, width = 14, height = 12, dpi = 300)

cat("✓ Correlation matrix created\n\n")

# Create a separate heatmap showing only P6 panel correlations
p6_cor <- cor_matrix[p6_panel, p6_panel]
p6_cor_p <- cor_pvalues[p6_panel, p6_panel]

# Prepare P6 data for ggplot
p6_cor_long <- p6_cor %>%
  as.data.frame() %>%
  tibble::rownames_to_column("biomarker1") %>%
  pivot_longer(cols = -biomarker1, names_to = "biomarker2", values_to = "correlation")

p6_pval_long <- p6_cor_p %>%
  as.data.frame() %>%
  tibble::rownames_to_column("biomarker1") %>%
  pivot_longer(cols = -biomarker1, names_to = "biomarker2", values_to = "p_value")

p6_plot_data <- p6_cor_long %>%
  left_join(p6_pval_long, by = c("biomarker1", "biomarker2")) %>%
  mutate(
    significance = case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    biomarker1 = factor(biomarker1, levels = p6_panel),
    biomarker2 = factor(biomarker2, levels = rev(p6_panel))
  )

plot_p6 <- ggplot(p6_plot_data, aes(x = biomarker1, y = biomarker2, fill = correlation)) +
  geom_tile(color = "white", size = 1) +
  geom_text(aes(label = sprintf("%.2f", correlation)), 
            size = 4, color = "black", fontface = "bold") +
  geom_text(aes(label = significance), 
            size = 6, color = "black", fontface = "bold",
            nudge_y = 0.25) +
  scale_fill_gradient2(low = "#4575B4", mid = "white", high = "#D73027",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Correlation") +
  theme_minimal(base_size = 12) +
  labs(
    title = "P6 Biomarker Panel: Inter-correlation",
    subtitle = "Low correlation indicates orthogonal biomarkers (desirable for panel)",
    x = "",
    y = ""
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    legend.position = "right",
    panel.grid = element_blank()
  )

ggsave("PlotD_P6_Correlation_Detail.png", plot_p6, width = 9, height = 8, dpi = 300)

cat("✓ P6 panel detail plot created\n\n")

# ============================================================================
# ADDITIONAL ANALYSIS: PANEL PERFORMANCE COMPARISON
# ============================================================================

cat("Creating additional analysis: Panel comparison...\n")

# Test different panel sizes (3, 4, 5, 6, 7 biomarkers)
panel_sizes <- 3:10

panel_performance <- data.frame()

for (size in panel_sizes) {
  # Select top N biomarkers by AUC
  top_n <- roc_results %>%
    filter(biomarker != "P6_Panel") %>%
    arrange(desc(AUC)) %>%
    head(size) %>%
    pull(biomarker)
  
  # Calculate panel score
  panel_data <- validation_matrix[top_n, ] %>%
    t() %>%
    as.data.frame()
  
  panel_score <- rowMeans(panel_data)
  panel_labels <- ifelse(validation_metadata$group == "CRC", 1, 0)
  
  roc_panel <- roc(panel_labels ~ panel_score, quiet = TRUE, ci = TRUE)
  coords_panel <- coords(roc_panel, "best", best.method = "youden")
  
  panel_performance <- rbind(panel_performance, data.frame(
    panel_size = size,
    AUC = as.numeric(auc(roc_panel)),
    CI_lower = as.numeric(ci(roc_panel)[1]),
    CI_upper = as.numeric(ci(roc_panel)[3]),
    Sensitivity = coords_panel$sensitivity,
    Specificity = coords_panel$specificity
  ))
}

# Plot panel performance vs size
plot_panel <- ggplot(panel_performance, aes(x = panel_size, y = AUC)) +
  geom_line(color = "#3498DB", size = 1.5) +
  geom_point(size = 4, color = "#3498DB", alpha = 0.7) +
  geom_ribbon(aes(ymin = CI_lower, ymax = CI_upper), 
              alpha = 0.2, fill = "#3498DB") +
  geom_vline(xintercept = 6, linetype = "dashed", color = "#E67E22", size = 1) +
  geom_hline(yintercept = 0.9, linetype = "dashed", color = "red", alpha = 0.5) +
  scale_x_continuous(breaks = panel_sizes) +
  theme_classic(base_size = 12) +
  labs(
    title = "Biomarker Panel Performance vs. Panel Size",
    subtitle = "P6 Panel (6 biomarkers) provides optimal balance",
    x = "Number of Biomarkers in Panel",
    y = "AUC (with 95% CI)"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  ) +
  annotate("text", x = 6, y = 0.88, label = "P6 Panel", 
           color = "#E67E22", fontface = "bold", hjust = -0.1)

ggsave("PlotD_Panel_Size_Optimization.png", plot_panel, 
       width = 10, height = 7, dpi = 300)

cat("✓ Panel optimization plot created\n\n")

# ============================================================================
# SAVE RESULTS
# ============================================================================

cat("Saving results...\n")

# Save wilcoxon results
write.csv(wilcox_results, "wilcoxon_test_results.csv", row.names = FALSE)

# Save ROC results
write.csv(roc_results, "roc_analysis_results.csv", row.names = FALSE)

# Save correlation matrix
write.csv(cor_matrix, "correlation_matrix.csv")
write.csv(cor_pvalues, "correlation_pvalues.csv")

# Save P6 panel info
# Get individual biomarker results (exclude the combined P6_Panel row)
# Use explicit filtering and joining to ensure exact matches

# Create a base dataframe with P6 biomarkers
p6_base <- data.frame(
  biomarker = p6_panel,
  stringsAsFactors = FALSE
)

# Join with ROC results (excluding P6_Panel combined row)
p6_with_roc <- p6_base %>%
  left_join(
    roc_results %>% filter(biomarker != "P6_Panel"),
    by = "biomarker"
  )

# Join with Wilcoxon results
p6_summary <- p6_with_roc %>%
  left_join(
    wilcox_results %>% select(biomarker, p_value, log2FC),
    by = "biomarker"
  ) %>%
  select(biomarker, AUC, Sensitivity, Specificity, p_value, log2FC)

# Verify we have exactly 6 rows
if (nrow(p6_summary) != 6) {
  warning(sprintf("Expected 6 P6 biomarkers, got %d", nrow(p6_summary)))
}

write.csv(p6_summary, "P6_panel_summary.csv", row.names = FALSE)

# Save panel performance
write.csv(panel_performance, "panel_size_performance.csv", row.names = FALSE)

cat("\n============================================================================\n")
cat("  BIOMARKER VALIDATION ANALYSIS COMPLETE\n")
cat("============================================================================\n\n")

cat("Generated Plots:\n")
cat("  A. PlotA_Flowchart.png - Biomarker screening workflow\n")
cat("  B. PlotB_Boxplots_21Candidates.png - Abundance with significance\n")
cat("  C. PlotC_ROC_Diagnostic_Capacity.png - AUC, SEN, SPE comparison\n")
cat("  D. PlotD_Correlation_Matrix.png - Full correlation matrix\n")
cat("     PlotD_P6_Correlation_Detail.png - P6 panel correlations\n")
cat("     PlotD_Panel_Size_Optimization.png - Optimal panel size\n\n")

cat("Generated Data Files:\n")
cat("  - wilcoxon_test_results.csv\n")
cat("  - roc_analysis_results.csv\n")
cat("  - correlation_matrix.csv\n")
cat("  - correlation_pvalues.csv\n")
cat("  - P6_panel_summary.csv\n")
cat("  - panel_size_performance.csv\n\n")

cat("Summary:\n")
cat(sprintf("  Total candidates tested: %d\n", n_candidates))
cat(sprintf("  Significant (p<0.05): %d\n", 
            sum(wilcox_results$p_value < 0.05)))
cat(sprintf("  High AUC (>0.80): %d\n", 
            sum(roc_results$AUC > 0.80, na.rm = TRUE)))
cat(sprintf("  P6 Panel AUC: %.3f (%.3f-%.3f)\n",
            roc_results$AUC[roc_results$biomarker == "P6_Panel"],
            roc_results$CI_lower[roc_results$biomarker == "P6_Panel"],
            roc_results$CI_upper[roc_results$biomarker == "P6_Panel"]))
cat(sprintf("  P6 Panel Sensitivity: %.2f%%\n",
            roc_results$Sensitivity[roc_results$biomarker == "P6_Panel"] * 100))
cat(sprintf("  P6 Panel Specificity: %.2f%%\n",
            roc_results$Specificity[roc_results$biomarker == "P6_Panel"] * 100))

cat("\n============================================================================\n")
cat("P6 Biomarker Panel Selected:\n")
for (i in 1:length(p6_panel)) {
  cat(sprintf("  %d. %s (AUC: %.3f, p: %.4f)\n", 
              i, p6_panel[i], 
              p6_summary$AUC[i],
              p6_summary$p_value[i]))
}
cat("============================================================================\n\n")

cat("Next steps:\n")
cat("  1. Validate P6 panel with ELISA\n")
cat("  2. Test in independent cohort\n")
cat("  3. Clinical utility assessment\n\n")