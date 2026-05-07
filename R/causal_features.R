#' @title Filter Single-Cell Expression Matrix
#' @description Filters single-cell expression matrix by selecting highly variable genes (HVGs)
#'              and genes expressed in at least 10% of cells
#' @param expr_matrix Gene expression matrix (cells x genes)
#' @param seurat_obj A Seurat object containing HVGs in VariableFeatures
#' @param n_hvg Number of top HVGs to select (default: 5000)
#' @return Filtered expression matrix
#' @importFrom Seurat VariableFeatures
#' @export
filter_expression_matrix <- function(expr_matrix, seurat_obj, n_hvg = 5000) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Seurat package is required for filtering expression matrix")
  }

  if (missing(seurat_obj)) {
    stop("seurat_obj parameter is required")
  }

  if (ncol(expr_matrix) == 0) {
    stop("Expression matrix has no columns (genes)")
  }

  if (nrow(expr_matrix) == 0) {
    stop("Expression matrix has no rows (cells)")
  }

  # Get HVGs from Seurat object
  hvg_genes <- Seurat::VariableFeatures(seurat_obj)
  if (is.null(hvg_genes) || length(hvg_genes) == 0) {
    stop("No variable features found in Seurat object. Run FindVariableFeatures first.")
  }

  # Select top HVGs
  hvg_genes <- hvg_genes[1:min(n_hvg, length(hvg_genes))]

  # Find common genes between HVGs and expression matrix
  common_genes <- intersect(hvg_genes, colnames(expr_matrix))
  if (length(common_genes) == 0) {
    stop("No common genes found between HVGs and expression matrix column names")
  }

  # Subset expression matrix to common genes
  filtered_matrix <- expr_matrix[, common_genes, drop = FALSE]

  # Replace NA with 0
  filtered_matrix[is.na(filtered_matrix)] <- 0

  # Filter for genes expressed in at least 10% of cells
  expressed_genes <- colnames(filtered_matrix)[
    colMeans(filtered_matrix > 0) >= 0.1
  ]

  if (length(expressed_genes) == 0) {
    stop("No genes expressed in at least 10% of cells")
  }

  result <- filtered_matrix[, expressed_genes, drop = FALSE]
  return(result)
}

#' @title Cluster Genes by Expression Pattern
#' @description Performs k-means clustering on gene expression patterns
#' @param expression_matrix Expression matrix (cells x genes)
#' @param max_cluster_size_ratio Maximum cluster size as ratio of total genes (default: 0.1)
#' @param seed Random seed for reproducibility (default: 123)
#' @return List containing gene clusters and clustering information
#' @importFrom stats kmeans dist
#' @importFrom cluster silhouette
#' @export
cluster_genes <- function(expression_matrix, max_cluster_size_ratio = 0.1, seed = 123) {
  if (!requireNamespace("cluster", quietly = TRUE)) {
    stop("cluster package is required for gene clustering")
  }

  set.seed(seed)
  n_genes <- ncol(expression_matrix)

  if (n_genes < 8) {
    stop("Need at least 8 genes for clustering. Found: ", n_genes)
  }

  max_cluster_size <- ceiling(n_genes * max_cluster_size_ratio)

  # Transpose and scale expression matrix
  gene_expr_t <- t(expression_matrix)
  gene_expr_scaled <- scale(gene_expr_t)

  # Remove rows with all NAs
  complete_cases <- complete.cases(gene_expr_scaled)
  if (sum(complete_cases) < 8) {
    stop("Too many NAs after scaling. Need at least 8 complete cases.")
  }
  gene_expr_scaled <- gene_expr_scaled[complete_cases, ]

  # Find optimal k
  wss <- numeric(30)
  silhouette_avg <- numeric(30)

  for (k in 8:30) {
    set.seed(seed)
    kmeans_result <- kmeans(gene_expr_scaled, centers = k, nstart = 25, iter.max = 100)
    wss[k] <- kmeans_result$tot.withinss

    if (k > 1) {
      sil <- cluster::silhouette(kmeans_result$cluster, dist(gene_expr_scaled))
      silhouette_avg[k] <- mean(sil[, 3])
    }
  }

  # Select k based on cluster size constraints
  k_selected <- NULL
  for (k in 8:30) {
    set.seed(seed)
    kmeans_result <- kmeans(gene_expr_scaled, centers = k, nstart = 25, iter.max = 100)
    cluster_sizes <- table(kmeans_result$cluster)

    if (all(cluster_sizes <= max_cluster_size)) {
      k_selected <- k
      break
    }
  }

  if (is.null(k_selected)) {
    k_selected <- 15
  }

  # Perform final clustering
  set.seed(seed)
  final_kmeans <- kmeans(gene_expr_scaled, centers = k_selected, nstart = 25, iter.max = 100)

  gene_clusters <- data.frame(
    gene = colnames(expression_matrix),
    cluster = final_kmeans$cluster,
    stringsAsFactors = FALSE
  )

  return(list(
    clusters = gene_clusters,
    kmeans_obj = final_kmeans,
    k = k_selected,
    cluster_sizes = table(final_kmeans$cluster),
    wss = wss,
    silhouette_avg = silhouette_avg
  ))
}

#' @title Causal Feature Selection using DoubleML
#' @description Performs causal feature selection using Double Machine Learning
#' @param fulldata Data frame containing both outcome and features
#' @param target_var Name of the outcome/target variable (default: "y")
#' @param max_cluster_size_ratio Maximum cluster size ratio for gene clustering (default: 0.1)
#' @param n_folds Number of folds for cross-validation (default: 3)
#' @param n_cores Number of cores for parallel processing (default: NULL = detectCores-1)
#' @param seed Random seed for reproducibility (default: 123)
#' @return List containing DML results and clustering information
#' @importFrom DoubleML DoubleMLData DoubleMLPLR
#' @importFrom mlr3 lrn
#' @importFrom stats p.adjust
#' @importFrom parallel detectCores
#' @importFrom future plan multisession
#' @importFrom future.apply future_lapply
#' @export
causal_feature_selection <- function(fulldata, target_var = "y",
                                     max_cluster_size_ratio = 0.1,
                                     n_folds = 3,
                                     n_cores = NULL,
                                     seed = 123) {

  if (!requireNamespace("DoubleML", quietly = TRUE)) {
    stop("DoubleML package is required for causal feature selection")
  }

  if (!requireNamespace("mlr3", quietly = TRUE)) {
    stop("mlr3 package is required for machine learning learners")
  }

  if (!requireNamespace("future", quietly = TRUE)) {
    stop("future package is required for parallel processing")
  }

  if (!requireNamespace("future.apply", quietly = TRUE)) {
    stop("future.apply package is required for parallel processing")
  }

  if (!target_var %in% colnames(fulldata)) {
    stop("Target variable '", target_var, "' not found in data")
  }

  set.seed(seed)
  y <- fulldata[[target_var]]
  gene_expr <- fulldata[, !colnames(fulldata) %in% target_var, drop = FALSE]
  gene_names <- colnames(gene_expr)

  if (length(gene_names) == 0) {
    stop("No gene expression columns found in data")
  }

  message("Data Information:")
  message("  Number of samples: ", nrow(fulldata))
  message("  Number of genes: ", length(gene_names))

  # Step 1: Cluster genes
  message("\nPerforming gene clustering...")
  set.seed(seed)
  clustering_result <- cluster_genes(gene_expr, max_cluster_size_ratio, seed)
  gene_clusters <- clustering_result$clusters

  message("Clustering result:")
  message("  Number of clusters: ", clustering_result$k)
  message("  Cluster sizes:")
  print(clustering_result$cluster_sizes)

  # Initialize results data frame
  dml_results <- data.frame(
    gene = character(),
    cluster = integer(),
    ate = numeric(),
    se = numeric(),
    pval = numeric(),
    stringsAsFactors = FALSE
  )

  # Setup parallel processing
  if (is.null(n_cores)) {
    n_cores <- parallel::detectCores() - 1
  }

  future::plan(future::multisession, workers = n_cores)

  # Function to perform DML for a single gene
  perform_dml_for_gene <- function(gene_idx) {
    current_gene <- gene_names[gene_idx]
    current_cluster <- gene_clusters$cluster[gene_clusters$gene == current_gene]
    cluster_genes <- gene_clusters$gene[gene_clusters$cluster == current_cluster]
    other_genes <- setdiff(cluster_genes, current_gene)

    if (length(other_genes) == 0) {
      message(paste("Warning: Gene", current_gene, "has no other genes in the cluster"))
      return(NULL)
    }

    tryCatch({
      # Create DoubleML data
      dml_data <- DoubleML::DoubleMLData$new(
        data = fulldata,
        y_col = target_var,
        d_cols = current_gene,
        x_cols = other_genes
      )

      # Define learners
      ml_m <- mlr3::lrn("regr.glmnet", alpha = 0.5, s = 0.01)
      ml_l <- mlr3::lrn("regr.glmnet", alpha = 0.5, s = 0.01)

      # Fit DoubleML model
      dml_plr <- DoubleML::DoubleMLPLR$new(
        dml_data,
        ml_l = ml_l,
        ml_m = ml_m,
        n_folds = n_folds,
        score = "partialling out"
      )
      dml_plr$fit()

      return(data.frame(
        gene = current_gene,
        cluster = current_cluster,
        ate = dml_plr$coef,
        se = dml_plr$se,
        pval = dml_plr$pval,
        stringsAsFactors = FALSE
      ))

    }, error = function(e) {
      message(paste("Error for gene", current_gene, ":", e$message))
      return(NULL)
    })
  }

  # Parallel processing of all genes
  message("\nPerforming causal feature selection...")
  results_list <- future.apply::future_lapply(
    seq_along(gene_names),
    perform_dml_for_gene,
    future.seed = seed
  )

  # Combine valid results
  valid_results <- results_list[!sapply(results_list, is.null)]
  if (length(valid_results) > 0) {
    dml_results <- do.call(rbind, valid_results)
  } else {
    stop("No valid DML results obtained. Check input data and parameters.")
  }

  # Adjust p-values
  dml_results$pval_adj <- p.adjust(dml_results$pval, method = "BH")
  dml_results$significant <- dml_results$pval_adj < 0.05

  # Sort by p-value
  dml_results <- dml_results[order(dml_results$pval), ]

  return(list(
    dml_results = dml_results,
    clustering_result = clustering_result,
    summary = list(
      total_genes = length(gene_names),
      analyzed_genes = nrow(dml_results),
      significant_genes = sum(dml_results$significant, na.rm = TRUE),
      top_clusters = table(dml_results$cluster[dml_results$significant])
    )
  ))
}
