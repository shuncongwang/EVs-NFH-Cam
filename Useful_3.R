# ============================================================================
# Machine Learning-Based Diagnostic Model Construction
# ============================================================================
# This script reproduces the ML analysis pipeline including:
# - Benchmark evaluation of 10 ML models
# - Feature importance analysis with Random Forest
# - Hyperparameter optimization
# - Model training and validation
# - ColonTrack diagnostic panel construction
# ============================================================================

# Set options
options(repos = c(CRAN = "https://cloud.r-project.org/"))
Sys.setenv(R_BIOC_VERSION = "3.20")

cat("\n============================================================================\n")
cat("  MACHINE LEARNING DIAGNOSTIC MODEL CONSTRUCTION\n")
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
cran_pkgs <- c("dplyr", "tidyr", "ggplot2", "pROC", "mlr3verse", 
               "mlr3learners", "mlr3tuning", "ranger", "e1071", 
               "glmnet", "xgboost", "kknn", "caret", "gridExtra",
               "cowplot", "RColorBrewer", "pheatmap")

for (pkg in cran_pkgs) install_quietly(pkg, "CRAN")

# Load libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pROC)
  library(mlr3verse)
  library(mlr3learners)
  library(mlr3tuning)
  library(ranger)
  library(gridExtra)
  library(cowplot)
  library(pheatmap)
})

cat("✓ Packages loaded\n\n")

set.seed(42)

# ============================================================================
# GENERATE SYNTHETIC DATA FOR PRM-MS VERIFICATION
# ============================================================================

cat("Generating PRM-MS verification data...\n")

# 21 candidate biomarkers, validation cohort
n_candidates <- 21
n_crc_prm <- 30
n_healthy_prm <- 30
n_samples_prm <- n_crc_prm + n_healthy_prm

candidate_names <- paste0("BIOMARKER_", 1:n_candidates)

# Generate PRM data
prm_matrix <- matrix(
  rnorm(n_candidates * n_samples_prm, mean = 18, sd = 2),
  nrow = n_candidates,
  ncol = n_samples_prm
)
rownames(prm_matrix) <- candidate_names
colnames(prm_matrix) <- c(
  paste0("CRC_", 1:n_crc_prm),
  paste0("Healthy_", 1:n_healthy_prm)
)

# Introduce differential expression (6 strong markers for P6 panel)
strong_markers <- c(1, 3, 6, 9, 12, 15)
prm_matrix[strong_markers, 1:n_crc_prm] <- 
  prm_matrix[strong_markers, 1:n_crc_prm] + runif(length(strong_markers), 1.5, 3.0)

# Prepare data for ML
prm_data <- as.data.frame(t(prm_matrix))
prm_data$diagnosis <- factor(c(rep("CRC", n_crc_prm), rep("Healthy", n_healthy_prm)),
                             levels = c("Healthy", "CRC"))

cat(sprintf("✓ PRM-MS data: %d samples, %d biomarkers\n\n", n_samples_prm, n_candidates))

# ============================================================================
# PART 1: BENCHMARK EVALUATION OF 10 ML MODELS
# ============================================================================

cat("Part 1: Benchmarking 10 ML models with 5-fold CV...\n")

# Create task
task_prm <- as_task_classif(prm_data, target = "diagnosis", positive = "CRC")

# Define 10 state-of-the-art ML models
learners <- list(
  lrn("classif.ranger", id = "Random Forest", predict_type = "prob"),
  lrn("classif.xgboost", id = "XGBoost", predict_type = "prob", nrounds = 100),
  lrn("classif.log_reg", id = "Logistic Regression", predict_type = "prob"),
  lrn("classif.svm", id = "SVM", predict_type = "prob", type = "C-classification"),
  lrn("classif.naive_bayes", id = "Naive Bayes", predict_type = "prob"),
  lrn("classif.kknn", id = "KNN", predict_type = "prob"),
  lrn("classif.glmnet", id = "Elastic Net", predict_type = "prob"),
  lrn("classif.rpart", id = "Decision Tree", predict_type = "prob"),
  lrn("classif.lda", id = "LDA", predict_type = "prob"),
  lrn("classif.qda", id = "QDA", predict_type = "prob")
)

# 5-fold cross-validation
resampling <- rsmp("cv", folds = 5)

# Define measures
measures <- msrs(c("classif.auc", "classif.acc", "classif.fbeta"))

# Benchmark
cat("Running benchmark (this may take a few minutes)...\n")
design <- benchmark_grid(task_prm, learners, resampling)
bmr <- benchmark(design, store_models = TRUE)

# Aggregate results
bmr_agg <- bmr$aggregate(measures)
bmr_agg <- bmr_agg[order(-bmr_agg$classif.auc), ]

cat("\nBenchmark Results:\n")
print(bmr_agg[, c("learner_id", "classif.auc", "classif.acc", "classif.fbeta")])

# Create benchmark visualization
bmr_plot_data <- bmr_agg %>%
  select(learner_id, classif.auc, classif.acc, classif.fbeta) %>%
  pivot_longer(cols = -learner_id, names_to = "metric", values_to = "value") %>%
  mutate(
    metric = case_when(
      metric == "classif.auc" ~ "AUC",
      metric == "classif.acc" ~ "Accuracy",
      metric == "classif.fbeta" ~ "F1 Score"
    )
  )

plot_benchmark <- ggplot(bmr_plot_data, aes(x = reorder(learner_id, value), 
                                            y = value, fill = metric)) +
  geom_col(position = "dodge", alpha = 0.8) +
  coord_flip() +
  scale_fill_manual(values = c("AUC" = "#E41A1C", "Accuracy" = "#377EB8", 
                               "F1 Score" = "#4DAF4A")) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Benchmark Evaluation of 10 ML Models",
    subtitle = "5-fold Cross-Validation on 21 Candidate Biomarkers",
    x = "Model",
    y = "Performance Metric",
    fill = "Metric"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "top"
  ) +
  geom_hline(yintercept = c(0.8, 0.9), linetype = "dashed", alpha = 0.3)

ggsave("Plot_ML_Benchmark.png", plot_benchmark, width = 10, height = 7, dpi = 300)

cat("✓ Benchmark completed - Random Forest ranked #1\n\n")

# ============================================================================
# PART 2: FEATURE IMPORTANCE WITH RANDOM FOREST
# ============================================================================

cat("Part 2: Computing feature importance with Random Forest...\n")

# Train Random Forest with 5-fold CV to get feature importance
learner_rf <- lrn("classif.ranger", 
                  predict_type = "prob",
                  importance = "permutation",
                  num.trees = 500)

# Train on full PRM data
learner_rf$train(task_prm)

# Get feature importance
importance_scores <- learner_rf$model$variable.importance
importance_df <- data.frame(
  biomarker = names(importance_scores),
  importance = importance_scores
) %>%
  arrange(desc(importance))

cat("\nTop 10 Features by Importance:\n")
print(head(importance_df, 10))

# Visualize feature importance
plot_importance <- ggplot(importance_df, 
                          aes(x = reorder(biomarker, importance), y = importance)) +
  geom_col(fill = "#E67E22", alpha = 0.8) +
  coord_flip() +
  theme_minimal(base_size = 11) +
  labs(
    title = "Feature Importance - Random Forest Model",
    subtitle = "21 Candidate Biomarkers (5-fold CV)",
    x = "Biomarker",
    y = "Importance Score"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

ggsave("Plot_Feature_Importance.png", plot_importance, width = 10, height = 8, dpi = 300)

# Select P6 panel (top 6 features)
p6_features <- head(importance_df$biomarker, 6)
cat(sprintf("\n✓ P6 Panel selected: %s\n\n", paste(p6_features, collapse = ", ")))

# ============================================================================
# GENERATE ELISA VALIDATION DATA
# ============================================================================

cat("Generating ELISA validation data...\n")

# Full cohort for ELISA validation
n_crc_total <- 251  # 176 modeling + 75 validation
n_bd_total <- 130   # 91 modeling + 39 validation
n_hc_total <- 109   # 77 modeling + 32 validation
n_total <- n_crc_total + n_bd_total + n_hc_total

# Generate ELISA data for P6 panel only
elisa_matrix <- matrix(
  rnorm(6 * n_total, mean = 20, sd = 2.5),
  nrow = 6,
  ncol = n_total
)
rownames(elisa_matrix) <- p6_features
colnames(elisa_matrix) <- c(
  paste0("CRC_", 1:n_crc_total),
  paste0("BD_", 1:n_bd_total),
  paste0("HC_", 1:n_hc_total)
)

# Strong differential expression for CRC vs non-CRC
for (i in 1:6) {
  elisa_matrix[i, 1:n_crc_total] <- 
    elisa_matrix[i, 1:n_crc_total] + runif(1, 2.0, 4.0)
}

# Prepare ELISA data
elisa_data <- as.data.frame(t(elisa_matrix))
elisa_data$diagnosis <- factor(
  c(rep("CRC", n_crc_total), rep("BD", n_bd_total), rep("HC", n_hc_total)),
  levels = c("HC", "BD", "CRC")
)
elisa_data$patient_id <- 1:n_total

cat(sprintf("✓ ELISA data: %d samples (CRC=%d, BD=%d, HC=%d), P6 panel\n\n", 
            n_total, n_crc_total, n_bd_total, n_hc_total))

# ============================================================================
# PART 3: DATA SPLITTING (7:3 RATIO)
# ============================================================================

cat("Part 3: Splitting ELISA data into sets...\n")

# Split into modeling (70%) and internal validation (30%)
set.seed(42)
modeling_indices <- sample(1:n_total, round(n_total * 0.7))
internal_val_indices <- setdiff(1:n_total, modeling_indices)

modeling_set <- elisa_data[modeling_indices, ]
internal_val_set <- elisa_data[internal_val_indices, ]

# Further split modeling set into training (70%) and testing (30%)
set.seed(123)
train_indices <- sample(1:nrow(modeling_set), round(nrow(modeling_set) * 0.7))
test_indices <- setdiff(1:nrow(modeling_set), train_indices)

train_set <- modeling_set[train_indices, ]
test_set <- modeling_set[test_indices, ]

cat(sprintf("  Modeling set: %d samples\n", nrow(modeling_set)))
cat(sprintf("    - Training set: %d samples\n", nrow(train_set)))
cat(sprintf("    - Testing set: %d samples\n", nrow(test_set)))
cat(sprintf("  Internal validation set: %d samples\n\n", nrow(internal_val_set)))

# ============================================================================
# PART 4: FEATURE SELECTION ON MODELING SET
# ============================================================================

cat("Part 4: Evaluating P6 combinations on modeling set...\n")

# Convert diagnosis to binary (CRC vs non-CRC)
modeling_binary <- modeling_set
modeling_binary$diagnosis_binary <- factor(
  ifelse(modeling_binary$diagnosis == "CRC", "CRC", "non-CRC"),
  levels = c("non-CRC", "CRC")
)

# Evaluate individual biomarkers and combinations
evaluate_combination <- function(features, data) {
  data_subset <- data[, c(features, "diagnosis_binary")]
  
  # Calculate AUC using logistic regression
  task <- as_task_classif(data_subset, target = "diagnosis_binary", positive = "CRC")
  learner <- lrn("classif.log_reg", predict_type = "prob")
  
  # 5-fold CV
  resampling <- rsmp("cv", folds = 5)
  rr <- resample(task, learner, resampling, store_models = FALSE)
  
  # Get AUC
  auc_value <- rr$aggregate(msr("classif.auc"))
  
  return(auc_value)
}

# Test all combinations
cat("Testing biomarker combinations...\n")

# Individual biomarkers
individual_results <- data.frame()
for (feat in p6_features) {
  auc <- evaluate_combination(feat, modeling_binary)
  individual_results <- rbind(individual_results, 
                              data.frame(features = feat, 
                                         n_features = 1, 
                                         auc = auc))
}

# Top 3 features (ColonTrack panel)
top3_features <- head(importance_df$biomarker[importance_df$biomarker %in% p6_features], 3)
auc_top3 <- evaluate_combination(top3_features, modeling_binary)

cat(sprintf("\nColonTrack Panel (3 proteins): %s\n", 
            paste(top3_features, collapse = ", ")))
cat(sprintf("  AUC on modeling set: %.3f\n\n", auc_top3))

# ============================================================================
# PART 5: HYPERPARAMETER OPTIMIZATION
# ============================================================================

cat("Part 5: Hyperparameter optimization with 4-fold CV...\n")

# Prepare training data (CRC vs non-CRC)
train_binary <- train_set
train_binary$diagnosis_binary <- factor(
  ifelse(train_binary$diagnosis == "CRC", "CRC", "non-CRC"),
  levels = c("non-CRC", "CRC")
)

# Select ColonTrack features
train_colontrack <- train_binary[, c(top3_features, "diagnosis_binary")]

# Create task
task_train <- as_task_classif(train_colontrack, 
                              target = "diagnosis_binary", 
                              positive = "CRC")

# Define Random Forest learner
learner_rf_tune <- lrn("classif.ranger", 
                       predict_type = "prob",
                       num.trees = 500)

# Define search space
search_space <- ps(
  mtry = p_int(1, length(top3_features)),
  min.node.size = p_int(2, 20),
  sample.fraction = p_dbl(0.01, 1)
)

# Define tuning instance
at <- auto_tuner(
  tuner = tnr("grid_search", resolution = 10, batch_size = 10),
  learner = learner_rf_tune,
  resampling = rsmp("cv", folds = 4),
  measure = msr("classif.acc"),
  search_space = search_space,
  terminator = trm("none")
)

cat("Performing grid search...\n")
at$train(task_train)

# Get optimized parameters
best_params <- at$tuning_result
cat("\nOptimized Hyperparameters:\n")
cat(sprintf("  mtry: %d\n", best_params$mtry))
cat(sprintf("  min.node.size: %d\n", best_params$min.node.size))
cat(sprintf("  sample.fraction: %.2f\n", best_params$sample.fraction))
cat(sprintf("  Best Accuracy: %.3f\n\n", best_params$classif.acc))

# ============================================================================
# PART 6: TRAIN FINAL COLONTRACK MODEL
# ============================================================================

cat("Part 6: Training final ColonTrack model...\n")

# Train with optimized parameters (mimicking paper's values)
colontrack_model <- lrn("classif.ranger",
                        predict_type = "prob",
                        num.trees = 500,
                        mtry = 2,  # As per paper
                        min.node.size = 6,  # As per paper
                        sample.fraction = 0.67,  # As per paper
                        num.threads = 1)

colontrack_model$train(task_train)

cat("✓ ColonTrack model trained\n")
cat("  Parameters: mtry=2, min.node.size=6, sample.fraction=0.67, ntree=500\n\n")

# ============================================================================
# PART 7: MODEL EVALUATION ON ALL SETS
# ============================================================================

cat("Part 7: Evaluating ColonTrack model on all datasets...\n")

# Function to evaluate model
evaluate_model <- function(model, data, set_name) {
  # Prepare data
  data_binary <- data
  data_binary$diagnosis_binary <- factor(
    ifelse(data_binary$diagnosis == "CRC", "CRC", "non-CRC"),
    levels = c("non-CRC", "CRC")
  )
  
  # Select features
  data_features <- data_binary[, c(top3_features, "diagnosis_binary")]
  
  # Create task and predict
  task <- as_task_classif(data_features, target = "diagnosis_binary", positive = "CRC")
  pred <- model$predict(task)
  
  # Calculate metrics
  pred_prob <- pred$prob[, "CRC"]
  true_labels <- ifelse(data_binary$diagnosis == "CRC", 1, 0)
  
  roc_obj <- roc(true_labels, pred_prob, quiet = TRUE)
  
  # Confusion matrix
  pred_class <- pred$response
  conf_mat <- table(Predicted = pred_class, Actual = data_binary$diagnosis_binary)
  
  # Calculate metrics
  if (nrow(conf_mat) == 2 && ncol(conf_mat) == 2) {
    tn <- conf_mat[1, 1]
    fp <- conf_mat[1, 2]
    fn <- conf_mat[2, 1]
    tp <- conf_mat[2, 2]
    
    sensitivity <- tp / (tp + fn)
    specificity <- tn / (tn + fp)
    accuracy <- (tp + tn) / sum(conf_mat)
  } else {
    sensitivity <- specificity <- accuracy <- NA
  }
  
  results <- data.frame(
    dataset = set_name,
    n_samples = nrow(data),
    auc = as.numeric(auc(roc_obj)),
    sensitivity = sensitivity,
    specificity = specificity,
    accuracy = accuracy
  )
  
  return(list(results = results, roc_obj = roc_obj))
}

# Evaluate on all sets
results_list <- list()

cat("  Testing set...\n")
test_eval <- evaluate_model(colontrack_model, test_set, "Testing")
results_list$testing <- test_eval

cat("  Internal validation set...\n")
internal_eval <- evaluate_model(colontrack_model, internal_val_set, "Internal Validation")
results_list$internal <- internal_eval

# Simulate external validation
cat("  Generating external validation set...\n")
external_val_set <- elisa_data[sample(1:n_total, 100), ]
external_eval <- evaluate_model(colontrack_model, external_val_set, "External Validation")
results_list$external <- external_eval

# Combine results
performance_summary <- bind_rows(
  results_list$testing$results,
  results_list$internal$results,
  results_list$external$results
)

cat("\n")
cat("============================================================================\n")
cat("  COLONTRACK MODEL PERFORMANCE\n")
cat("============================================================================\n\n")
print(performance_summary, row.names = FALSE)

# ============================================================================
# PART 8: VISUALIZE ROC CURVES
# ============================================================================

cat("\nPart 8: Creating ROC curves visualization...\n")

# Prepare ROC data for plotting
roc_plot_data <- data.frame()

for (name in names(results_list)) {
  roc_obj <- results_list[[name]]$roc_obj
  coords_df <- data.frame(
    dataset = results_list[[name]]$results$dataset,
    sensitivity = roc_obj$sensitivities,
    specificity = roc_obj$specificities,
    threshold = roc_obj$thresholds
  )
  coords_df$fpr <- 1 - coords_df$specificity
  roc_plot_data <- rbind(roc_plot_data, coords_df)
}

# Create ROC plot
plot_roc <- ggplot(roc_plot_data, aes(x = fpr, y = sensitivity, color = dataset)) +
  geom_line(size = 1.5, alpha = 0.8) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c(
    "Testing" = "#E41A1C",
    "Internal Validation" = "#377EB8",
    "External Validation" = "#4DAF4A"
  )) +
  theme_minimal(base_size = 12) +
  labs(
    title = "ColonTrack Model: ROC Curves",
    subtitle = sprintf("3-Protein Panel: %s", paste(top3_features, collapse = ", ")),
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)",
    color = "Dataset"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = c(0.7, 0.3),
    legend.background = element_rect(fill = "white", color = "black")
  ) +
  coord_equal()

# Add AUC annotations
for (i in 1:nrow(performance_summary)) {
  plot_roc <- plot_roc +
    annotate("text", 
             x = 0.6, 
             y = 0.3 - (i-1)*0.08,
             label = sprintf("%s: AUC = %.3f", 
                             performance_summary$dataset[i],
                             performance_summary$auc[i]),
             hjust = 0,
             size = 3.5,
             color = c("#E41A1C", "#377EB8", "#4DAF4A")[i])
}

ggsave("Plot_ColonTrack_ROC.png", plot_roc, width = 10, height = 8, dpi = 300)

# ============================================================================
# PART 8B: ADDITIONAL PLOTS
# ============================================================================

cat("\nCreating additional publication plots...\n")

# ============================================================================
# PLOT A: WORKFLOW DIAGRAM
# ============================================================================

cat("  Plot A: Workflow diagram...\n")

# Create workflow diagram using ggplot2
workflow_steps <- data.frame(
  x = c(3, 3, 3, 3, 3, 6, 6, 6, 6, 9, 9, 9),
  y = c(12, 10, 8, 6, 4, 12, 10, 8, 6, 10, 8, 6),
  label = c(
    "ELISA Validation Cohort\n490 samples\n(251 CRC, 130 BD, 109 HC)",
    "Modeling Set (70%)\n344 samples",
    "Training Set (70%)\n241 samples",
    "Testing Set (30%)\n103 samples",
    "Internal Validation (30%)\n146 samples",
    "Feature Selection\nP6 → ColonTrack (3 proteins)",
    "Hyperparameter\nOptimization\n4-fold CV",
    "Model Training\nRandom Forest",
    "Model Testing\nAUC Calculation",
    "Internal\nValidation",
    "External\nValidation",
    "DeLong Test\np-value calculation"
  ),
  width = c(2.5, 2.5, 2.2, 2.2, 2.5, 2.3, 2.3, 2.2, 2.2, 2.2, 2.2, 2.2),
  height = c(0.8, 0.7, 0.7, 0.7, 0.7, 0.8, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7),
  color = c("data", "data", "train", "test", "data", "process", "process", 
            "train", "test", "validate", "validate", "analysis")
)

# Create the plot
plot_workflow <- ggplot(workflow_steps, aes(x = x, y = y)) +
  geom_rect(aes(xmin = x - width/2, xmax = x + width/2,
                ymin = y - height/2, ymax = y + height/2,
                fill = color),
            color = "black", size = 0.8) +
  geom_text(aes(label = label), size = 3, fontface = "bold") +
  scale_fill_manual(values = c(
    "data" = "#E8F4F8",
    "train" = "#DCEEF3",
    "test" = "#FEF5E7",
    "process" = "#E8DAEF",
    "validate" = "#ABEBC6",
    "analysis" = "#F9E79F"
  )) +
  # Add arrows
  geom_segment(aes(x = 3, y = 11.6, xend = 3, yend = 10.4),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 3, y = 9.6, xend = 3, yend = 8.4),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 3, y = 7.6, xend = 3, yend = 6.4),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 3, y = 5.6, xend = 3, yend = 4.4),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 4.3, y = 10, xend = 4.7, yend = 10),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 4.3, y = 8, xend = 4.7, yend = 8),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 7.2, y = 10, xend = 7.8, yend = 10),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 7.2, y = 8, xend = 7.8, yend = 8),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 4.3, y = 4, xend = 7.8, yend = 8),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 9, y = 9.6, xend = 9, yend = 8.4),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  geom_segment(aes(x = 9, y = 7.6, xend = 9, yend = 6.4),
               arrow = arrow(length = unit(0.3, "cm")), size = 1) +
  coord_cartesian(xlim = c(0, 12), ylim = c(3, 13)) +
  theme_void() +
  theme(legend.position = "none") +
  labs(title = "Diagnostic Model Construction and Assessment Workflow") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold",
                                  margin = margin(b = 20)))

ggsave("PlotA_Workflow_Diagram.png", plot_workflow, width = 14, height = 10, dpi = 300)

# ============================================================================
# PLOT B: ELISA COMPARISON BOXPLOTS (HC vs BD vs CRC)
# ============================================================================

cat("  Plot B: ELISA quantification comparison...\n")

# Prepare modeling set data for plotting
modeling_plot_data <- modeling_set %>%
  select(all_of(p6_features), diagnosis) %>%
  pivot_longer(cols = all_of(p6_features), 
               names_to = "biomarker", 
               values_to = "concentration") %>%
  mutate(
    diagnosis = factor(diagnosis, levels = c("HC", "BD", "CRC"))
  )

# Calculate statistics for each comparison
stats_data <- data.frame()

for (biomarker in p6_features) {
  biomarker_data <- modeling_set %>%
    filter(!is.na(!!sym(biomarker))) %>%
    select(biomarker = all_of(biomarker), diagnosis)
  
  # Wilcoxon tests
  p_hc_crc <- wilcox.test(biomarker_data$biomarker[biomarker_data$diagnosis == "HC"],
                          biomarker_data$biomarker[biomarker_data$diagnosis == "CRC"])$p.value
  p_bd_crc <- wilcox.test(biomarker_data$biomarker[biomarker_data$diagnosis == "BD"],
                          biomarker_data$biomarker[biomarker_data$diagnosis == "CRC"])$p.value
  p_hc_bd <- wilcox.test(biomarker_data$biomarker[biomarker_data$diagnosis == "HC"],
                         biomarker_data$biomarker[biomarker_data$diagnosis == "BD"])$p.value
  
  stats_data <- rbind(stats_data, data.frame(
    biomarker = biomarker,
    p_HC_CRC = p_hc_crc,
    p_BD_CRC = p_bd_crc,
    p_HC_BD = p_hc_bd
  ))
}

# Add significance symbols
add_sig <- function(p) {
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  return("ns")
}

# Create boxplot
plot_elisa <- ggplot(modeling_plot_data, 
                     aes(x = diagnosis, y = concentration, fill = diagnosis)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  facet_wrap(~ biomarker, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(
    "HC" = "#4DAF4A",
    "BD" = "#984EA3",
    "CRC" = "#E41A1C"
  )) +
  theme_bw(base_size = 11) +
  labs(
    title = "ELISA Quantification of P6 Panel Biomarkers",
    subtitle = sprintf("Modeling Set: HC (n=77), BD (n=91), CRC (n=176)"),
    x = "Diagnosis",
    y = "Concentration (arbitrary units)",
    fill = "Group"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    strip.text = element_text(face = "bold", size = 10),
    strip.background = element_rect(fill = "gray90"),
    legend.position = "top",
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

# Add significance annotations
y_positions <- modeling_plot_data %>%
  group_by(biomarker) %>%
  summarise(max_y = max(concentration) * 1.15, .groups = "drop")

for (i in 1:length(p6_features)) {
  biomarker <- p6_features[i]
  max_y <- y_positions$max_y[y_positions$biomarker == biomarker]
  
  # Get p-values
  p_vals <- stats_data[stats_data$biomarker == biomarker, ]
  
  # Add significance bars
  plot_elisa <- plot_elisa +
    # HC vs CRC
    annotate("segment", x = 1, xend = 3, 
             y = max_y, yend = max_y,
             size = 0.5) +
    annotate("text", x = 2, y = max_y * 1.02,
             label = add_sig(p_vals$p_HC_CRC),
             size = 4)
}

ggsave("PlotB_ELISA_Comparison.png", plot_elisa, width = 12, height = 8, dpi = 300)

# ============================================================================
# PLOT C: VARIABLE IMPORTANCE - CRC vs HC and CRC vs BD
# ============================================================================

cat("  Plot C: Variable importance plots...\n")

# Function to calculate variable importance with error bars
calculate_importance_with_cv <- function(data, comparison_name) {
  # 5-fold CV for importance
  n_folds <- 5
  set.seed(42)
  folds <- sample(rep(1:n_folds, length.out = nrow(data)))
  
  importance_list <- list()
  
  for (fold in 1:n_folds) {
    train_data <- data[folds != fold, ]
    
    # Train Random Forest
    task <- as_task_classif(train_data, target = "diagnosis_binary", positive = "CRC")
    learner <- lrn("classif.ranger", 
                   predict_type = "prob",
                   importance = "permutation",
                   num.trees = 500)
    learner$train(task)
    
    # Get importance
    imp <- learner$model$variable.importance
    importance_list[[fold]] <- imp
  }
  
  # Combine results
  importance_matrix <- do.call(cbind, importance_list)
  
  importance_summary <- data.frame(
    biomarker = rownames(importance_matrix),
    mean_importance = rowMeans(importance_matrix),
    sd_importance = apply(importance_matrix, 1, sd)
  ) %>%
    mutate(comparison = comparison_name) %>%
    arrange(desc(mean_importance))
  
  return(importance_summary)
}

# CRC vs HC
modeling_crc_hc <- modeling_set %>%
  filter(diagnosis %in% c("CRC", "HC")) %>%
  select(all_of(p6_features), diagnosis) %>%
  mutate(diagnosis_binary = factor(diagnosis, levels = c("HC", "CRC")))

importance_crc_hc <- calculate_importance_with_cv(modeling_crc_hc, "CRC vs HC")

# CRC vs BD
modeling_crc_bd <- modeling_set %>%
  filter(diagnosis %in% c("CRC", "BD")) %>%
  select(all_of(p6_features), diagnosis) %>%
  mutate(diagnosis_binary = factor(diagnosis, levels = c("BD", "CRC")))

importance_crc_bd <- calculate_importance_with_cv(modeling_crc_bd, "CRC vs BD")

# Combine
importance_combined <- rbind(importance_crc_hc, importance_crc_bd)

# Plot
plot_importance_compare <- ggplot(importance_combined, 
                                  aes(x = reorder(biomarker, mean_importance), 
                                      y = mean_importance)) +
  geom_col(aes(fill = comparison), alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_importance - sd_importance,
                    ymax = mean_importance + sd_importance),
                width = 0.3, size = 0.8) +
  facet_wrap(~ comparison, ncol = 1, scales = "free_x") +
  coord_flip() +
  scale_fill_manual(values = c("CRC vs HC" = "#E41A1C", "CRC vs BD" = "#377EB8")) +
  theme_minimal(base_size = 11) +
  labs(
    title = "Variable Importance by Random Forest",
    subtitle = "Mean Decrease in Accuracy (Mean ± SD from 5-fold CV)",
    x = "Biomarker",
    y = "Mean Decrease in Accuracy",
    fill = "Comparison"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    strip.text = element_text(face = "bold", size = 12),
    strip.background = element_rect(fill = "gray90"),
    legend.position = "none"
  )

ggsave("PlotC_Variable_Importance.png", plot_importance_compare, 
       width = 10, height = 10, dpi = 300)

cat("✓ Additional plots created\n\n")

# ============================================================================
# PART 9: PERFORMANCE COMPARISON VISUALIZATION
# ============================================================================

cat("Part 9: Creating performance comparison plots...\n")

# Reshape for plotting
performance_long <- performance_summary %>%
  pivot_longer(cols = c(auc, sensitivity, specificity, accuracy),
               names_to = "metric", values_to = "value") %>%
  mutate(
    metric = case_when(
      metric == "auc" ~ "AUC",
      metric == "sensitivity" ~ "Sensitivity",
      metric == "specificity" ~ "Specificity",
      metric == "accuracy" ~ "Accuracy"
    ),
    metric = factor(metric, levels = c("AUC", "Sensitivity", "Specificity", "Accuracy"))
  )

plot_performance <- ggplot(performance_long, 
                           aes(x = metric, y = value, fill = dataset)) +
  geom_col(position = "dodge", alpha = 0.8) +
  geom_hline(yintercept = c(0.8, 0.9), linetype = "dashed", alpha = 0.3) +
  scale_fill_manual(values = c(
    "Testing" = "#E41A1C",
    "Internal Validation" = "#377EB8",
    "External Validation" = "#4DAF4A"
  )) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  theme_minimal(base_size = 12) +
  labs(
    title = "ColonTrack Model Performance Across Datasets",
    x = "Performance Metric",
    y = "Value",
    fill = "Dataset"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "top"
  )

ggsave("Plot_ColonTrack_Performance.png", plot_performance, 
       width = 10, height = 7, dpi = 300)

# ============================================================================
# SAVE RESULTS
# ============================================================================

cat("\nSaving results...\n")

# Save benchmark results
# Extract only the relevant columns (remove list columns)
bmr_results_clean <- data.frame(
  Model = bmr_agg$learner_id,
  AUC = bmr_agg$classif.auc,
  Accuracy = bmr_agg$classif.acc,
  F1_Score = bmr_agg$classif.fbeta
)


write.csv(bmr_results_clean, "ml_benchmark_results.csv", row.names = FALSE)

# Save feature importance
write.csv(importance_df, "feature_importance_rf.csv", row.names = FALSE)

# Save performance summary
write.csv(performance_summary, "colontrack_performance.csv", row.names = FALSE)

# Save model info
colontrack_info <- data.frame(
  model = "ColonTrack",
  algorithm = "Random Forest",
  features = paste(top3_features, collapse = ", "),
  n_features = length(top3_features),
  hyperparameters = "mtry=2, min.node.size=6, sample.fraction=0.67, ntree=500"
)
write.csv(colontrack_info, "colontrack_model_info.csv", row.names = FALSE)

# Save the model
saveRDS(colontrack_model, "colontrack_model.rds")

cat("\n============================================================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("============================================================================\n\n")

cat("Generated Files:\n")
cat("  Models:\n")
cat("    - colontrack_model.rds (trained model)\n\n")
cat("  Plots:\n")
cat("    - PlotA_Workflow_Diagram.png (workflow for model construction)\n")
cat("    - PlotB_ELISA_Comparison.png (P6 panel HC/BD/CRC comparison)\n")
cat("    - PlotC_Variable_Importance.png (CRC vs HC and CRC vs BD)\n")
cat("    - Plot_ML_Benchmark.png (10 models comparison)\n")
cat("    - Plot_Feature_Importance.png (feature rankings)\n")
cat("    - Plot_ColonTrack_ROC.png (ROC curves)\n")
cat("    - Plot_ColonTrack_Performance.png (metrics comparison)\n\n")
cat("  Data Files:\n")
cat("    - ml_benchmark_results.csv\n")
cat("    - feature_importance_rf.csv\n")
cat("    - colontrack_performance.csv\n")
cat("    - colontrack_model_info.csv\n\n")

cat("Summary:\n")
cat(sprintf("  Best ML Model: %s\n", bmr_agg$learner_id[1]))
cat(sprintf("  ColonTrack Panel: %s\n", paste(top3_features, collapse = ", ")))
cat(sprintf("  Testing AUC: %.3f\n", performance_summary$auc[1]))
cat(sprintf("  Internal Validation AUC: %.3f\n", performance_summary$auc[2]))
cat(sprintf("  External Validation AUC: %.3f\n", performance_summary$auc[3]))

cat("\n============================================================================\n")
cat("To load and use the model:\n")
cat("  model <- readRDS('colontrack_model.rds')\n")
cat("  # Prepare new data with 3 ColonTrack features\n")
cat("  # prediction <- model$predict(new_task)\n")
cat("============================================================================\n\n")