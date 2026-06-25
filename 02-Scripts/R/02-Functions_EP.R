

# ═════════════════════════════════════════════════════════════════════════════
#                                  LIBRARIES
# ═════════════════════════════════════════════════════════════════════════════

# ═════════════════════════════════════════════════════════════════════════════
#                                   LIBRARIES
# ═════════════════════════════════════════════════════════════════════════════

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(grid)
  library(ComplexHeatmap)
  library(circlize)
  library(tools)
  library(stringr)
  library(car)
  library(effectsize)
})


# ═════════════════════════════════════════════════════════════════════════════
#                                  FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════


# ─────────────────────────────────────────────────────────────────────────────
# 1) Data Preprocessing & Transformation
# ─────────────────────────────────────────────────────────────────────────────

#' Generate a simplified Log2FC matrix (-1, 0, 1)
#'
#' This function loads presence/absence and Log2FC tables, filters events 
#' by a minimum number of miRNA families, and discretizes the expression 
#' values into -1 (down), 1 (up), and 0 (no change/NA).
#'
#' @param pre_abs_table_path Path to the TSV presence/absence matrix.
#' @param log2fc_table_path Path to the TSV Log2FC matrix.
#' @param min_families Integer. Minimum number of families per event (default 10).
#' @param output_rds Optional path to save the resulting matrix as an RDS file.
#'
#' @return A numeric matrix with rows as miRNA families and columns as events.
#' @export
generate_simp_log2fc_matrix <- function(
    pre_abs_table_path, 
    log2fc_table_path, 
    min_families = 10,
    output_rds = NULL
) {
  
  # 1) Load data
  # ─────────────────────────────────────────────────────────────────────────────
  if (!file.exists(pre_abs_table_path)) stop("File not found: ", pre_abs_table_path)
  if (!file.exists(log2fc_table_path)) stop("File not found: ", log2fc_table_path)
  
  pre_abs_table <- read.csv(pre_abs_table_path, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
  log2fc_table  <- read.csv(log2fc_table_path, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
  
  # 2) Filtering
  # ─────────────────────────────────────────────────────────────────────────────
  # Identify events (columns) that meet the minimum family threshold
  keep_cols_log2fc <- apply(!is.na(log2fc_table), 2, sum) >= min_families
  
  # Apply column filter
  log2fc_table <- log2fc_table[, keep_cols_log2fc, drop = FALSE]
  
  # Remove empty rows (miRNA families with no data across all kept events)
  log2fc_table <- log2fc_table[!apply(log2fc_table, 1, function(x) all(is.na(x))), , drop = FALSE]
  
  # 3) Discretization (-1, 0, 1)
  # ─────────────────────────────────────────────────────────────────────────────
  # Convert to binary: 1 if up-regulated (>0), -1 if down-regulated (<0), NA stays NA
  log2fc_table_binary <- ifelse(is.na(log2fc_table), NA, ifelse(log2fc_table > 0, 1, -1))
  
  # Replace NAs with 0 and convert to a clean numeric matrix
  pre_simp_matrix <- as.matrix(log2fc_table_binary)
  pre_simp_matrix[is.na(pre_simp_matrix)] <- 0
  
  simp_log2fc_matrix <- matrix(
    as.numeric(pre_simp_matrix),
    ncol = ncol(pre_simp_matrix),
    dimnames = list(rownames(pre_simp_matrix), colnames(pre_simp_matrix))
  )
  
  # Clean column names (remove 'X' prefix if R added it)
  colnames(simp_log2fc_matrix) <- sub("^X", "", colnames(simp_log2fc_matrix))
  
  # 4) Export and return
  # ─────────────────────────────────────────────────────────────────────────────
  if (!is.null(output_rds)) {
    saveRDS(simp_log2fc_matrix, file = output_rds)
  }
  
  return(simp_log2fc_matrix)
}


# ─────────────────────────────────────────────────────────────────────────────
# 2) Heatmap Visualization & Annotation
# ─────────────────────────────────────────────────────────────────────────────


#' Generate a customizable Heatmap for miRNA expression data
#'
#' This function creates a heatmap using ComplexHeatmap, allowing for 
#' automatic clustering, custom row ordering based on data density, 
#' and specialized annotations for stress events and species.
#'
#' @param table Matrix or dataframe with expression values.
#' @param metadata Dataframe containing experimental metadata.
#' @param col_split Column name in metadata to split the heatmap by (e.g., "Species").
#' @param path_out Full path for the output PDF file.
#' @param cluster_c Logical. Whether to cluster columns.
#' @param show_r_names Logical. Whether to show row (miRNA) names.
#' @param additional_annotation Vector of metadata columns to add as annotations.
#' @param annotation_names Vector of display names for the annotations.
#' @param cluster_by_group Optional. Specific group to use as reference for row clustering.
#'
#' @return A Heatmap object (ht_ini) after drawing.
miRNAs_heatmap <- function(table, metadata, col_split, path_out,
                           cluster_c = FALSE, show_r_names = FALSE,
                           additional_annotation = NULL,
                           annotation_names = NULL,
                           cluster_by_group = NULL) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Prepare input matrix
  # ─────────────────────────────────────────────────────────────────────────────
  
  set.seed(123)
  
  # Prepare matrix and ensure numeric consistency
  matrix_heatmap <- as.matrix(table, stringsAsFactors = FALSE)
  mat_num <- matrix(as.numeric(matrix_heatmap), ncol = ncol(matrix_heatmap))
  colnames(mat_num) <- colnames(matrix_heatmap)
  rownames(mat_num) <- rownames(matrix_heatmap)
  
  # Update column names to include grouping information for the heatmap split
  ids_from_matrix <- colnames(mat_num)
  idcs <- match(ids_from_matrix, metadata$Id)
  new_colnames_matrix <- metadata[[col_split]][idcs]
  colnames(mat_num) <- paste(ids_from_matrix, new_colnames_matrix, sep = "/")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) Check the type of input matrix & define colors
  # ─────────────────────────────────────────────────────────────────────────────
  
  # 2.1) Continuous log2FC matrix
  if (any(grepl("\\.", mat_num))) {
    colors_var <- circlize::colorRamp2(c(-3, 0, 3), c("blue", "white", "red"))
    row_clustering <- FALSE
    col_clustering <- FALSE
    
    # 2.2) Discretized matrix (-1, 0, 1)
  } else if (any(mat_num < 0)) {
    colors_var <- circlize::colorRamp2(c(-1, 0, 1), c("#CE5A57", "white", "#F2d57e"))
    row_clustering <- TRUE
    col_clustering <- TRUE
    mat_num[is.na(mat_num)] <- 0
    
    # 2.3) Presence-absence matrix
  } else {
    colors_var <- c("#FFF2AE", "#CE5A57")
    row_clustering <- TRUE
    col_clustering <- TRUE
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3) Row ordering & clustering strategy
  # ─────────────────────────────────────────────────────────────────────────────
  
  if (row_clustering) {
    
    # Split matrix into submatrices per group
    submatrix_list <- lapply(unique(new_colnames_matrix), function(id) {
      col_indices <- id == new_colnames_matrix
      return(mat_num[, col_indices, drop = FALSE])
    })
    
    # Assign names to submatrices based on column names
    list_names <- c()
    for (i in 1:length(submatrix_list)) {
      id <- unique(gsub(".*/(\\w+)", "\\1", colnames(submatrix_list[[i]])))
      list_names <- c(list_names, id)
    }
    names(submatrix_list) <- list_names
    
    # Apply clustering based on the user-defined group or all data
    if (!is.null(cluster_by_group)) {
      if (cluster_by_group == 'All') {
        clustering_results <- hclust(dist(mat_num))
        row_order_clust <- clustering_results$order
      } else {
        clustering_results <- hclust(dist(submatrix_list[[cluster_by_group]]))
        row_order_clust <- clustering_results$order
      }
      
      # Default: Cluster using the group with the highest number of events
    } else {
      columns_num <- sapply(submatrix_list, ncol)
      indx_max_columns <- which.max(columns_num)
      clustering_results <- hclust(dist(submatrix_list[[indx_max_columns]]))
      row_order_clust <- clustering_results$order
    }
    
  } else {
    # Manual ordering: rows with more non-zero values first
    nz_per_row <- rowSums(mat_num != 0, na.rm = TRUE)
    sum_row <- rowSums(mat_num, na.rm = TRUE)
    row_order_clust <- order(nz_per_row, sum_row, decreasing = TRUE)
  }
  

  # ─────────────────────────────────────────────────────────────────────────────
  # 4) Create the heatmap
  # ─────────────────────────────────────────────────────────────────────────────
  
  # 4.1) Generate annotations
  # ─────────────────────────────────────────────────────────────────────────────
  if (length(additional_annotation) != 0) {
    
    columns_to_combine <- c("Id", col_split)
    new_column_names <- c("Events", annotation_names)
    
    annotation_table <- generate_annotation_table(
      metadata,
      columns_to_combine,
      additional_annotation,
      new_column_names
    )
    
    matrix_events <- colnames(mat_num)
    filtered_annotation_table <- subset(annotation_table, annotation_table$Events %in% matrix_events)
    
    index <- match(colnames(mat_num), filtered_annotation_table$Events)
    filtered_annotation_table_sorted <- filtered_annotation_table[index, ]
    filtered_annotation_table_sorted <- subset(filtered_annotation_table_sorted, select = -Events)
    
    # Define color palette for stress categories
    sia_fill <- c(
      "Abiotic"        = "#ACCEFF",
      "Biotic"         = "#78aeef",
      "Abiotic&Biotic" = "#0767A6"
    )
    
    color_list <- list(SIA_category = sia_fill)
    
    annotation <- HeatmapAnnotation(
      df = filtered_annotation_table_sorted,
      which = "col",
      annotation_width = unit(c(1, 4), "cm"),
      gap = unit(1, "mm"),
      show_annotation_name = TRUE,
      col = color_list
    )
    
  } else {
    annotation <- NULL
  }
  
  # 4.2) Visual parameters (padding and font sizes)
  # ─────────────────────────────────────────────────────────────────────────────
  col_lens <- nchar(new_colnames_matrix)
  max_col_lens <- max(col_lens)
  
  if (max_col_lens >= 40) {
    mar_bottom <- 80
  } else if (max_col_lens >= 30 && max_col_lens < 40) {
    mar_bottom <- 60
  } else if (max_col_lens >= 20 && max_col_lens < 30) {
    mar_bottom <- 50
  } else {
    mar_bottom <- 20
  }
  
  if (col_split %in% c("Species", "SIA", "SIA_classification")) {
    col_title_size <- 6
  } else {
    col_title_size <- 13.2
  }
  
  # 4.3) Heatmap assembly
  # ─────────────────────────────────────────────────────────────────────────────
  ht <- Heatmap(
    as.matrix(mat_num),
    column_split = new_colnames_matrix,
    column_title_rot = 90,
    column_title_side = "bottom",
    cluster_columns = col_clustering,
    cluster_column_slices = FALSE,
    show_column_names = FALSE,
    show_column_dend = TRUE,
    column_title_gp = gpar(fontsize = col_title_size),
    row_order = row_order_clust,
    cluster_rows = FALSE,
    row_title = NULL,
    show_row_names = show_r_names,
    show_row_dend = FALSE,
    row_names_gp = grid::gpar(fontsize = 2),
    
    # Borders configuration
    border = TRUE,                            # Draw external black border
    rect_gp = gpar(col = "transparent"),      # Remove grid lines between cells
    
    col = colors_var,
    show_heatmap_legend = FALSE,
    bottom_annotation = annotation
  )
  
  # 4.4) Export to PDF
  # ─────────────────────────────────────────────────────────────────────────────
  path_dir_out <- dirname(path_out)
  if (!dir.exists(path_dir_out)) { dir.create(path_dir_out, recursive = TRUE) }
  
  pdf(file = path_out, width = 14, height = 10)
  ht_ini <- draw(ht, padding = unit(c(mar_bottom, 5, 5, 5), "mm"))
  dev.off()
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5) Export row order (miRNAs)
  # ─────────────────────────────────────────────────────────────────────────────
  
  mat_num_sorted <- mat_num[row_order_clust, , drop = FALSE]
  miRNAs_order <- rownames(mat_num_sorted)
  miRNAs_order_df <- data.frame(miRNAs_order)
  colnames(miRNAs_order_df) <- "miRNAs_order"
  
  file_name <- file_path_sans_ext(basename(path_out))
  write.csv(
    miRNAs_order_df,
    paste0(path_dir_out, "/", file_name, "_row_order.csv"),
    quote = FALSE,
    row.names = FALSE
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6) Export column order (stress events)
  # ─────────────────────────────────────────────────────────────────────────────
  
  col_order <- column_order(ht_ini)
  
  ordered_columns_list <- lapply(seq_along(col_order), function(i) {
    gsub("(\\w+)/.*", "\\1", colnames(mat_num)[col_order[[i]]])
  })
  names(ordered_columns_list) <- names(col_order)
  
  conditions_matrix_list <- lapply(ordered_columns_list, function(vec) {
    vec_filt <- sub("^X", "", vec)
    indices <- match(vec_filt, metadata$ID)
    paste0(metadata$Species[indices], "//", metadata$Comparison[indices])
  })
  
  max_length <- max(sapply(conditions_matrix_list, length))
  
  conditions_matrix_list <- lapply(conditions_matrix_list, function(x) {
    if (length(x) < max_length) c(x, rep(NA, max_length - length(x))) else x[1:max_length]
  })
  
  conditions_matrix_df <- as.data.frame(conditions_matrix_list)
  
  write.csv(
    conditions_matrix_df,
    paste0(path_dir_out, "/", file_name, "_col_order.csv"),
    quote = FALSE,
    row.names = FALSE
  )
  
  return(ht_ini)
}

#' Generate an annotation table for ComplexHeatmap
#'
#' This function prepares a formatting-ready dataframe to be used as 
#' row or column annotations in a heatmap. It combines multiple metadata 
#' columns to form unique identifiers and extracts specific annotation categories.
#'
#' @param metadata Dataframe containing the experimental metadata.
#' @param columns_to_form_samples_column Vector of column names to be combined into a 'Samples' ID.
#' @param columns_to_include Vector of column names to be kept as additional annotations.
#' @param new_column_names Vector of desired names for the resulting columns.
#'
#' @return A dataframe structured for HeatmapAnnotation input.
generate_annotation_table <- function(metadata, 
                                      columns_to_form_samples_column, 
                                      columns_to_include, 
                                      new_column_names) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Construct sample identifiers
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Join specified columns to form the primary 'Samples' column using "/"
  samples_column <- do.call(paste, c(metadata[, columns_to_form_samples_column], sep = "/"))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) Extract annotation data
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Select the additional metadata columns for the annotation bars
  additional_column <- metadata[, columns_to_include]
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3) Format output table
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Create a dataframe with the combined IDs and the selected metadata
  annotation_data <- data.frame(
    Samples = samples_column, 
    Additional = additional_column
  )
  
  # Rename columns according to user specifications
  names(annotation_data) <- new_column_names
  
  return(annotation_data)
}


# ─────────────────────────────────────────────────────────────────────────────
# 3) Statistical Analysis & Distribution Plots
# ─────────────────────────────────────────────────────────────────────────────


#' Build a combined jitter/violin/boxplot for log2_ratio distributions
#'
#' This function creates a layered ggplot visualization combining jittered
#' individual points, a violin density layer, and a boxplot summary for
#' comparing log2_ratio distributions across groups.
#'
#' @param df             Dataframe containing at least the columns specified
#'                       in \code{xvar} and \code{log2_ratio}.
#' @param xvar           Character. Name of the grouping variable to plot on the x-axis.
#' @param col_fill       Named vector of fill colors, one per group level.
#'                       If NULL, a discrete hue palette is used as fallback.
#' @param col_edge       Named vector of border/edge colors, one per group level.
#'                       If NULL, a darker version of the hue palette is used.
#' @param order_by_median Logical. Whether to reorder factor levels by group median
#'                       log2_ratio (ascending). Default is TRUE.
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{plot}{A ggplot object with the combined jitter/violin/boxplot.}
#'   \item{stats}{A dataframe with the median log2_ratio per group, in plot order.}
#' }
make_box_violin_manual_colors <- function(df, xvar,
                                          col_fill = NULL, col_edge = NULL,
                                          order_by_median = TRUE) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Standardize grouping variable as factor
  # ─────────────────────────────────────────────────────────────────────────────
  
  df <- df %>% mutate(.x = as.factor(.data[[xvar]]))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) Compute group medians (used for ordering and returned as output)
  # ─────────────────────────────────────────────────────────────────────────────
  
  stats_summary <- df %>%
    group_by(.x) %>%
    summarise(median_val = median(log2_ratio, na.rm = TRUE), .groups = "drop")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3) Optionally reorder factor levels by median log2_ratio
  # ─────────────────────────────────────────────────────────────────────────────
  
  if (order_by_median) {
    levs       <- stats_summary %>% arrange(median_val) %>% pull(.x)
    df$.x      <- factor(df$.x, levels = levs)
    stats_summary <- stats_summary %>% arrange(match(.x, levs))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4) Resolve color vectors for fill and edge
  # ─────────────────────────────────────────────────────────────────────────────
  
  lvls <- levels(df$.x)
  n    <- length(lvls)
  
  if (is.null(col_fill) || is.null(col_edge)) {
    # Fallback: auto-generate a discrete hue palette
    fill_vals <- setNames(scales::hue_pal()(n), lvls)
    edge_vals <- setNames(scales::hue_pal(l = 35)(n), lvls)
  } else {
    # If a single color is provided, recycle it across all levels
    if (length(col_fill) == 1) {
      fill_vals <- setNames(rep(col_fill, n), lvls)
      edge_vals <- setNames(rep(col_edge, n), lvls)
    } else {
      # Named vector: subset by level name to ensure correct mapping
      fill_vals <- col_fill[lvls]
      edge_vals <- col_edge[lvls]
    }
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5) Build plot: jittered points + violin density + boxplot summary
  # ─────────────────────────────────────────────────────────────────────────────
  
  p <- ggplot(df, aes(x = .x, y = log2_ratio, fill = .x, color = .x)) +
    geom_jitter(
      shape = 21, size = 2, alpha = 0.30, width = 0.20,
      color = "white", stroke = 0.3
    ) +
    geom_violin(alpha = 0.15, color = NA, trim = TRUE) +
    geom_boxplot(width = 0.5, alpha = 0.7, linewidth = 0.8, outlier.shape = NA) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey30", linewidth = 0.6) +
    scale_fill_manual(values = fill_vals) +
    scale_color_manual(values = edge_vals) +
    labs(x = NULL, y = expression(log[2] * "((up+eps)/(down+eps))")) +
    theme_bw(base_size = 18) +
    theme(
      aspect.ratio     = 1,
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.7),
      axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position  = "none"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6) Return plot and summary statistics
  # ─────────────────────────────────────────────────────────────────────────────
  
  return(list(plot = p, stats = stats_summary))
}

#' Compare two groups with assumption checks, statistical test, and effect size
#'
#' This function automates the full pipeline for comparing two groups:
#' Shapiro-Wilk normality test, Levene's homogeneity of variance test,
#' and the appropriate statistical test (Welch t-test or Wilcoxon rank-sum)
#' with its corresponding effect size (Cohen's d or rank-biserial correlation).
#'
#' @param data     Dataframe containing the variables of interest.
#' @param response Character. Name of the numeric response variable (e.g., "log2_ratio").
#' @param group    Character. Name of the grouping variable with exactly two levels.
#' @param alpha    Numeric. Significance threshold for assumption tests (default = 0.05).
#'
#' @return A named list with the following elements:
#' \describe{
#'   \item{shapiro}{Results of the Shapiro-Wilk test (one per group).}
#'   \item{levene}{Result of Levene's test for homogeneity of variances.}
#'   \item{test}{Result of the t-test or Wilcoxon test.}
#'   \item{effect}{Effect size: Cohen's d (parametric) or rank-biserial (non-parametric).}
#'   \item{method}{Character indicating which test was applied: "t-test" or "wilcoxon".}
#' }
compare_two_groups <- function(data, response, group, alpha = 0.05) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Prepare formula and clean data
  # ─────────────────────────────────────────────────────────────────────────────
  
  fml <- as.formula(paste(response, "~", group))
  
  df <- data %>%
    dplyr::select(all_of(c(response, group))) %>%
    na.omit() %>%
    mutate(across(all_of(group), factor))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) Shapiro-Wilk normality test (per group)
  # ─────────────────────────────────────────────────────────────────────────────
  
  shap <- by(df[[response]], df[[group]], shapiro.test)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3) Levene's test for homogeneity of variances
  # ─────────────────────────────────────────────────────────────────────────────
  
  lev <- car::leveneTest(fml, data = df)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4) Evaluate assumptions
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Both groups must pass Shapiro-Wilk to use a parametric test
  both_normal <- all(sapply(shap, function(x) x$p.value) > alpha)
  
  # Levene's p-value determines whether to assume equal variances in t-test
  equal_var <- lev[["Pr(>F)"]][1] > alpha
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5) Statistical test + effect size
  # ─────────────────────────────────────────────────────────────────────────────
  
  if (both_normal) {
    
    # Parametric: Welch t-test (var.equal adjusted from Levene result)
    test   <- t.test(fml, data = df, var.equal = equal_var)
    effect <- effectsize::cohens_d(fml, data = df)
    method <- "t-test"
    
  } else {
    
    # Non-parametric: Wilcoxon rank-sum test
    test   <- wilcox.test(fml, data = df, exact = FALSE)
    effect <- effectsize::rank_biserial(fml, data = df)
    method <- "wilcoxon"
    
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6) Return results invisibly
  # ─────────────────────────────────────────────────────────────────────────────
  
  invisible(list(
    shapiro = shap,
    levene  = lev,
    test    = test,
    effect  = effect,
    method  = method
  ))
}
