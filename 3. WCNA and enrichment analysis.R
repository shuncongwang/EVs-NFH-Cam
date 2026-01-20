
# ============================================================================
# WGCNA
# ============================================================================

run_wgcna <- function(soft_power = 7, 
                      min_module_size = 20,
                      save_results = TRUE) {
  cat("\n=== WEIGHTED GENE CO-EXPRESSION NETWORK ANALYSIS ===\n")
  
  if (is.null(protein_matrix)) {
    cat("Generating data first...\n")
    generate_synthetic_data()
  }
  
  # Transpose for WGCNA
  wgcna_data <- t(protein_matrix)
  
  # Quality control
  gsg <- goodSamplesGenes(wgcna_data, verbose = 0)
  if (!gsg$allOK) {
    wgcna_data <- wgcna_data[gsg$goodSamples, gsg$goodGenes]
  }
  
  cat(sprintf("Using soft threshold power: %d\n", soft_power))
  
  # Construct network
  net <- blockwiseModules(
    wgcna_data,
    power = soft_power,
    TOMType = "unsigned",
    minModuleSize = min_module_size,
    reassignThreshold = 0,
    mergeCutHeight = 0.25,
    numericLabels = TRUE,
    pamRespectsDendro = FALSE,
    saveTOMs = FALSE,
    verbose = 0
  )
  
  # Module colors
  module_colors <- labels2colors(net$colors)
  
  # Module membership
  module_membership <<- data.frame(
    protein = colnames(wgcna_data),
    module = net$colors,
    module_color = module_colors,
    stringsAsFactors = FALSE
  )
  
  n_modules <- length(unique(net$colors)) - 1  # -1 for grey
  cat(sprintf("\n✓ Identified %d modules\n", n_modules))
  
  # Plot dendrogram
  if (save_results) {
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
      main = "Gene Dendrogram and Module Colors"
    )
    dev.off()
    
    write.csv(module_membership, "/home/claude/wgcna_module_membership.csv", 
              row.names = FALSE)
    cat("✓ Saved: wgcna_module_membership.csv, wgcna_dendrogram.png\n")
  }
  
  invisible(list(net = net, module_membership = module_membership))
}

# ============================================================================
# ENRICHMENT ANALYSIS
# ============================================================================

run_enrichment <- function(save_results = TRUE) {
  cat("\n=== FUNCTIONAL ENRICHMENT ANALYSIS ===\n")
  
  if (is.null(da_results)) {
    cat("Running differential abundance first...\n")
    run_differential_abundance(save_results = FALSE)
  }
  
  if (is.null(module_membership)) {
    cat("Running WGCNA first...\n")
    run_wgcna(save_results = FALSE)
  }
  
  # Module enrichment
  cat("\nAnalyzing module enrichment...\n")
  gene_mapping <- bitr(
    unique(module_membership$protein),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db,
    drop = TRUE
  )
  
  module_membership_entrez <- module_membership %>%
    left_join(gene_mapping, by = c("protein" = "SYMBOL")) %>%
    filter(!is.na(ENTREZID))
  
  module_gene_list <- split(
    module_membership_entrez$ENTREZID,
    module_membership_entrez$module
  )
  module_gene_list <- module_gene_list[names(module_gene_list) != "0"]
  
  # GO enrichment for modules
  tryCatch({
    go_comp <- compareCluster(
      geneCluster = module_gene_list,
      fun = "enrichGO",
      OrgDb = org.Hs.eg.db,
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05
    )
    
    if (save_results && nrow(go_comp) > 0) {
      png("/home/claude/module_go_enrichment.png", width = 14, height = 10, 
          units = "in", res = 300)
      print(dotplot(go_comp, showCategory = 5))
      dev.off()
      cat("✓ Saved: module_go_enrichment.png\n")
    }
  }, error = function(e) {
    cat("Note: Limited GO enrichment with synthetic data\n")
  })
  
  # GO enrichment for DE proteins
  cat("\nAnalyzing differentially expressed proteins...\n")
  up_proteins <- da_results %>% filter(regulation == "Up") %>% pull(protein)
  down_proteins <- da_results %>% filter(regulation == "Down") %>% pull(protein)
  
  tryCatch({
    if (length(up_proteins) > 10) {
      up_entrez <- bitr(up_proteins, fromType = "SYMBOL", toType = "ENTREZID", 
                        OrgDb = org.Hs.eg.db, drop = TRUE)$ENTREZID
      
      ego_up <- enrichGO(
        gene = up_entrez,
        OrgDb = org.Hs.eg.db,
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05
      )
      
      if (save_results && nrow(ego_up) > 0) {
        png("/home/claude/go_enrichment_upregulated.png", 
            width = 12, height = 8, units = "in", res = 300)
        print(dotplot(ego_up, showCategory = 20))
        dev.off()
        cat("✓ Saved: go_enrichment_upregulated.png\n")
      }
    }
  }, error = function(e) {
    cat("Note: Limited enrichment results with synthetic data\n")
  })
  
  cat("✓ Enrichment analysis completed\n")
  invisible(NULL)
}
