#' @title Find Optimal Cutoff for Binary Encoding
#' @description Determines optimal cutoff for binarizing gene expression
#' @param expr_vector Numeric vector of gene expression values
#' @return Optimal cutoff value
#' @importFrom stats quantile density
#' @importFrom diptest dip.test
#' @importFrom mclust Mclust
#' @export
find_cutoff <- function(expr_vector) {
  if (!requireNamespace("diptest", quietly = TRUE)) {
    stop("diptest package is required for dip test")
  }

  if (!requireNamespace("mclust", quietly = TRUE)) {
    stop("mclust package is required for mixture modeling")
  }

  # Remove NA values
  expr_vector <- expr_vector[!is.na(expr_vector)]

  if (length(expr_vector) < 10) {
    return(quantile(expr_vector, 0.85))
  }

  zero_prop <- mean(expr_vector == 0, na.rm = TRUE)

  # Handle high zero proportion
  if (zero_prop > 0.75) {
    return(quantile(expr_vector, 0.85, na.rm = TRUE))
  }

  thresholds <- numeric(3)
  names(thresholds) <- c("dip", "mixture", "density_valley")

  # Method 1: Dip test (bimodality)
  thresholds[1] <- {
    tryCatch({
      dip_p <- diptest::dip.test(expr_vector)$p.value
      if (dip_p <= 0.05) {
        dens <- density(expr_vector, na.rm = TRUE)
        peaks <- which(diff(sign(diff(dens$y))) == 2) + 1

        if (length(peaks) >= 2) {
          sorted_peaks <- peaks[order(dens$y[peaks], decreasing = TRUE)[1:2]]
          sorted_peaks <- sort(sorted_peaks)

          between <- which(dens$x > dens$x[sorted_peaks[1]] &
                             dens$x < dens$x[sorted_peaks[2]])

          if (length(between) > 0) {
            min_idx <- between[which.min(dens$y[between])]
            dens$x[min_idx]
          } else NA
        } else NA
      } else NA
    }, error = function(e) NA)
  }

  # Method 2: Gaussian mixture model
  thresholds[2] <- {
    tryCatch({
      fit <- mclust::Mclust(expr_vector, G = 2, verbose = FALSE)
      if (!is.null(fit) && fit$G == 2) {
        (fit$parameters$mean[1] + fit$parameters$mean[2]) / 2
      } else NA
    }, error = function(e) NA)
  }

  # Method 3: Density valley
  thresholds[3] <- {
    tryCatch({
      dens <- density(expr_vector, na.rm = TRUE)
      maxima <- which(diff(sign(diff(dens$y))) == -2) + 1

      if (length(maxima) > 0) {
        global_max <- maxima[which.max(dens$y[maxima])]
        minima <- which(diff(sign(diff(dens$y))) == 2) + 1
        after_max <- minima[minima > global_max]

        if (length(after_max) > 0) {
          dens$x[min(after_max)]
        } else NA
      } else NA
    }, error = function(e) NA)
  }

  # Select valid thresholds
  valid_thresholds <- thresholds[!is.na(thresholds)]

  if (length(valid_thresholds) > 0) {
    return(max(valid_thresholds))
  }

  # Fallback: 85th percentile
  return(quantile(expr_vector, 0.85, na.rm = TRUE))
}

#' @title Binary Encoding of Gene Expression
#' @description Encodes gene expression as binary values based on ATE sign
#' @param expr_vector Numeric vector of gene expression values
#' @param ate Average Treatment Effect (ATE) from DML analysis
#' @return Binary encoded vector (1, 0, or -1)
#' @export
encode_gene_expression <- function(expr_vector, ate) {
  cutoff <- find_cutoff(expr_vector)

  if (ate > 0) {
    encoded <- ifelse(expr_vector > cutoff, 1, 0)
  } else {
    encoded <- ifelse(expr_vector > cutoff, -1, 0)
  }

  return(encoded)
}

#' @title Build Binary Feature Matrix
#' @description Constructs binary matrix from single-cell expression data
#' @param scexpr Single-cell expression matrix (cells x genes)
#' @param dml_results Data frame with DML results (must contain 'gene' and 'ate' columns)
#' @return Binary matrix with encoded expression values
#' @export
build_binary_matrix <- function(scexpr, dml_results) {
  if (!"gene" %in% colnames(dml_results)) {
    stop("dml_results must contain 'gene' column")
  }

  if (!"ate" %in% colnames(dml_results)) {
    stop("dml_results must contain 'ate' column")
  }

  common_genes <- intersect(colnames(scexpr), dml_results$gene)

  if (length(common_genes) == 0) {
    stop("No common genes found between expression matrix and DML results")
  }

  scexpr_filtered <- scexpr[, common_genes, drop = FALSE]
  dml_filtered <- dml_results[match(common_genes, dml_results$gene), ]

  binary_mat <- matrix(0, nrow = nrow(scexpr_filtered), ncol = ncol(scexpr_filtered))
  rownames(binary_mat) <- rownames(scexpr_filtered)
  colnames(binary_mat) <- colnames(scexpr_filtered)

  for (i in seq_len(ncol(scexpr_filtered))) {
    gene <- colnames(scexpr_filtered)[i]
    ate <- dml_filtered$ate[dml_filtered$gene == gene]

    if (length(ate) > 0) {
      binary_mat[, i] <- encode_gene_expression(scexpr_filtered[, i], ate[1])
    }
  }

  return(binary_mat)
}

#' @title Calculate Cell Scores
#' @description Computes cell scores from binary matrix
#' @param binary_matrix Binary matrix from build_binary_matrix
#' @return Vector of cell scores
#' @export
calculate_cell_scores <- function(binary_matrix) {
  cell_scores <- rowSums(binary_matrix, na.rm = TRUE)
  return(cell_scores)
}

#' @title Process Gene Expression and Assign Cell States
#' @description Processes gene expression data to compute cell scores and assign states
#' @param scexpr Single-cell expression matrix
#' @param dml_results Data frame with DML results
#' @return List containing binary matrix, cell scores, and cell states
#' @importFrom stats quantile
#' @export
process_gene_expression <- function(scexpr, dml_results) {
  # Build binary matrix
  binary_mat <- build_binary_matrix(scexpr, dml_results)

  # Calculate cell scores
  cell_scores <- calculate_cell_scores(binary_mat)

  # Scale scores
  scaled_scores <- scale(cell_scores)
  scaled_scores[,1] <- 2 * (scaled_scores[,1] - min(scaled_scores[,1], na.rm = TRUE)) /
    diff(range(scaled_scores[,1], na.rm = TRUE)) - 1

  # Define positive and negative subsets
  pos_scores <- scaled_scores[
    scaled_scores > quantile(scaled_scores, 0.65, na.rm = TRUE) &
      scaled_scores < quantile(scaled_scores, 0.95, na.rm = TRUE)
  ]

  neg_scores <- scaled_scores[
    scaled_scores < quantile(scaled_scores, 0.35, na.rm = TRUE) &
      scaled_scores > quantile(scaled_scores, 0.05, na.rm = TRUE)
  ]

  # Find cutpoints
  pos_cutpoint <- cutpoints(pos_scores, 1, 0.95)$cutp
  neg_cutpoint <- cutpoints(neg_scores, 1, 0.95)$cutp

  # Assign cell states
  cell_status <- ifelse(
    scaled_scores > pos_cutpoint,
    "sig_Pos",
    ifelse(scaled_scores < neg_cutpoint, "sig_Neg", "non_Sig")
  )

  return(list(
    binary_matrix = binary_mat,
    cell_scores = scaled_scores,
    cell_status = cell_status,
    cutpoints = list(pos = pos_cutpoint, neg = neg_cutpoint)
  ))
}

#' @title Calculate Gene Entropy
#' @description Compute information entropy for each gene in binary matrix
#' @param bin_matrix Binary matrix (cells x genes) with values -1, 0, 1
#' @return Data frame with gene names and entropy values, sorted descending
#' @export
calculate_gene_entropy <- function(bin_matrix) {
  # Calculate entropy for each column
  entropy_values <- apply(as.data.frame(bin_matrix), 2, function(x) {
    x[x == -1] <- 1
    p <- table(x) / length(x)
    p <- p[p > 0]
    -sum(p * log2(p))
  })

  # Create and sort data frame
  result_df <- data.frame(
    gene = names(entropy_values),
    entropy = entropy_values,
    stringsAsFactors = FALSE
  )

  result_df <- result_df[order(result_df$entropy, decreasing = TRUE), ]
  rownames(result_df) <- NULL

  return(result_df)
}


#' @title Calculate Gene Contribution Scores
#' @description Compute total scores for each gene in binary matrix
#' @param bin_matrix Binary matrix (cells x genes) with values -1, 0, 1
#' @return Data frame with top5 and bottom5 genes, scores, and rank groups
#' @export
calculate_gene_contributions <- function(bin_matrix) {
  # Calculate column sums (gene scores)
  gene_sums <- colSums(bin_matrix, na.rm = TRUE)

  # Get top5 and bottom5 genes
  top_genes <- head(sort(gene_sums, decreasing = TRUE), 5)
  bottom_genes <- head(sort(gene_sums, decreasing = FALSE), 5)

  # Create data frame
  result_df <- data.frame(
    gene = factor(
      c(names(top_genes), names(bottom_genes)),
      levels = c(names(top_genes), rev(names(bottom_genes)))
    ),
    score = c(top_genes, bottom_genes),
    group = rep(c("Top5", "Bottom5"), each = 5)
  )

  rownames(result_df) <- NULL
  return(result_df)
}
