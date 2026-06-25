

# ═════════════════════════════════════════════════════════════════════════════
#                                   LIBRARIES
# ═════════════════════════════════════════════════════════════════════════════

suppressMessages({
  library(AnnotationDbi)
  library(Ckmeans.1d.dp)
  library(clusterProfiler)
  library(ComplexHeatmap)
  library(ComplexUpset)
  library(data.table)
  library(dplyr)
  library(dynamicTreeCut)
  library(fmsb)
  library(ggplot2)
  library(ggpubr)
  library(ggthemes)
  library(GOSemSim)
  library(igraph)
  library(purrr)
  library(readr)
  library(rstatix)
  library(scales)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(tools)
  library(colorspace)
  library(writexl)
  library(glue)
})



# ═════════════════════════════════════════════════════════════════════════════
#                                  FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════


# ─────────────────────────────────────────────────────────────────────────────
# 0) Core utilities and small helpers
# ─────────────────────────────────────────────────────────────────────────────

#' Remove version suffix from transcript IDs (e.g., ".1", ".2")
#'
#' Strips trailing numeric version suffixes from transcript or accession 
#' strings to ensure compatibility across different annotation versions.
#'
#' @param x A character vector (or \code{NULL}) containing transcript/accession IDs 
#' with versioning suffixes.
#'
#' @details 
#' Many databases (like Ensembl or NCBI) append a dot and a version number 
#' (e.g., \code{ENST000001.3}). This function uses a regular expression 
#' to remove that suffix, allowing for consistent mapping even if the 
#' version numbers differ between datasets. 
#' 
#' It uses the null-coalescing operator (\code{\%||\%}) to safely handle 
#' \code{NULL} inputs by returning an empty string.
#'
#' @return A character vector with the version suffixes removed.
#'
#' @examples
#' normalize_ver(c("AT1G01010.1", "ENST00000263388.2", NA))
#' # Returns: "AT1G01010" "ENST00000263388" NA
#'
#' @export
#' @keywords internal
#' @noRd
normalize_ver <- function(x) sub("\\.[0-9]+$", "", x %||% "")

#' Combine semicolon-separated values into a single deduplicated string
#'
#' Takes a character vector of semicolon-separated entries (e.g. species or
#' family lists), splits them, removes blanks and NAs, deduplicates, sorts
#' alphabetically, and collapses everything back into a single
#' semicolon-separated string.
#'
#' @param x Character vector. Each element may contain multiple values
#'   separated by semicolons (with optional surrounding whitespace).
#'
#' @return A single character string with unique, sorted values joined by
#'   \code{"; "}. Returns \code{""} if all values are empty or \code{NA}.
#'
#' @examples
#' combine_semicolon_values(c("Arabidopsis; Rosa", "Rosa; Solanum"))
#' # [1] "Arabidopsis; Rosa; Solanum"
#'
#' combine_semicolon_values(c("Poaceae; ", NA, "Poaceae"))
#' # [1] "Poaceae"

combine_semicolon_values <- function(x) {
  x %>%
    stringr::str_split(";\\s*") %>%
    base::unlist() %>%
    stringr::str_trim() %>%
    purrr::discard(~ .x == "" | is.na(.x)) %>%
    base::unique() %>%
    base::sort() %>%
    base::paste(collapse = "; ")
}


# ─────────────────────────────────────────────────────────────────────────────
# 1) File Parsing and Data Extraction Functions
# ─────────────────────────────────────────────────────────────────────────────

#' Parse a single mirGFF3 file and extract ref_miRNA entries
#'
#' This function reads one GFF3/mirGFF3 file, extracts reference miRNA entries
#' (`ref_miRNA`), parses the relevant attributes from the annotation column, and
#' returns a tidy table with path-derived metadata and normalized abundance.
#'
#' @param fp Character scalar. Path to a single GFF3 file.
#' @param include_extras Logical; if `TRUE`, includes `UID` and `Read` in the
#'   output and requires both fields to be present. If `FALSE`, returns only the
#'   legacy columns and does not require `UID` or `Read`.
#'
#' @return A tibble with metadata and abundance columns:
#' \describe{
#'   \item{species}{Species name inferred from the path.}
#'   \item{project}{Project ID inferred from the path.}
#'   \item{library_id}{File name without extension.}
#'   \item{miRNA_fam}{miRNA family extracted from the GFF3 attributes.}
#'   \item{Norm}{Normalized abundance parsed as numeric.}
#'   \item{UID}{Only returned when `include_extras = TRUE`.}
#'   \item{Read}{Only returned when `include_extras = TRUE`.}
#' }
#'
#' @details
#' The function keeps rows annotated as reference miRNAs either through column 3
#' (`ref_miRNA`) or through the `Class=ref_miRNA` attribute. Attribute parsing is
#' case-insensitive and accepts optional spaces after semicolons.
#'
#' @export
read_one_gff <- function(fp, include_extras = TRUE) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Infer metadata from file path
  # ───────────────────────────────────────────────────────────────────────────
  
  # Infer species/project/library from path
  project_dir <- dirname(fp)
  species_dir <- dirname(project_dir)
  species <- basename(species_dir)
  project <- basename(project_dir)
  library_id <- tools::file_path_sans_ext(basename(fp))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Read GFF3 file
  # ───────────────────────────────────────────────────────────────────────────
  
  # Read GFF3 (skip header lines starting with '##')
  gff <- suppressWarnings(
    readr::read_tsv(
      fp,
      comment = "##",
      col_names = FALSE,
      col_types = readr::cols(
        X1 = readr::col_character(), X2 = readr::col_character(), X3 = readr::col_character(),
        X4 = readr::col_character(), X5 = readr::col_character(), X6 = readr::col_character(),
        X7 = readr::col_character(), X8 = readr::col_character(), X9 = readr::col_character()
      ),
      progress = FALSE
    )
  )
  
  if (!ncol(gff)) return(tibble::tibble())
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Keep reference miRNA entries
  # ───────────────────────────────────────────────────────────────────────────
  
  # Keep only ref_miRNA rows (via column or via attributes)
  gff <- gff %>%
    dplyr::filter(is.na(X3) | X3 == "ref_miRNA" | stringr::str_detect(X9, "(?i)Class=ref_miRNA"))
  
  if (nrow(gff) == 0) return(tibble::tibble())
  
  attrs <- gff$X9
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Parse required attributes
  # ───────────────────────────────────────────────────────────────────────────
  
  # Extract miRNA_fam and Norm (always needed)
  miRNA_fam <- stringr::str_match(attrs, "(?i)(?:^|;)\\s*miRNA_fam=([^;]+)")[, 2]
  Norm_chr  <- stringr::str_match(attrs, "(?i)(?:^|;)\\s*Norm=([0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)")[, 2]
  Norm_num  <- suppressWarnings(as.numeric(Norm_chr))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Build output table
  # ───────────────────────────────────────────────────────────────────────────
  
  # 5.1) Extended output with UID and Read
  # ───────────────────────────────────────────────────────────────────────────
  
  if (isTRUE(include_extras)) {
    # Also extract UID and Read; require them to be present
    UID  <- stringr::str_match(attrs, "(?i)(?:^|;)\\s*UID=([^;]+)")[, 2]
    Read <- stringr::str_match(attrs, "(?i)(?:^|;)\\s*Read=([^;]+)")[, 2]
    
    out <- tibble::tibble(
      species = species,
      project = project,
      library_id = library_id,
      miRNA_fam = miRNA_fam,
      UID = UID,
      Read = Read,
      Norm = Norm_num
    ) %>%
      dplyr::filter(!is.na(miRNA_fam), !is.na(UID), !is.na(Read), !is.na(Norm)) %>%
      dplyr::distinct()
  } else {
    
    # 5.2) Legacy output without UID and Read
    # ─────────────────────────────────────────────────────────────────────────
    
    # Legacy: do not include UID/Read, do not require them
    out <- tibble::tibble(
      species = species,
      project = project,
      library_id = library_id,
      miRNA_fam = miRNA_fam,
      Norm = Norm_num
    ) %>%
      dplyr::filter(!is.na(miRNA_fam), !is.na(Norm)) %>%
      dplyr::distinct()
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Return output
  # ───────────────────────────────────────────────────────────────────────────
  
  out
}

#' Parse cDNA FASTA headers into a structured table
#'
#' Scans a directory for a specific species' cDNA FASTA file and extracts 
#' detailed metadata from the header lines (lines starting with ">").
#'
#' @param dir_path Path to the directory containing the Ensembl-style FASTA files.
#' @param species_key A string identifying the species, used to match the filename 
#' (e.g., "Homo_sapiens" or "Arabidopsis_thaliana").
#'
#' @details 
#' The function expects the standard Ensembl header format:
#' \code{>transcript_id seq_type location gene:gene_id gene_biotype:type ...}
#' 
#' It performs the following operations:
#' \enumerate{
#'   \item \bold{File Discovery:} Searches for files matching the pattern 
#'   \code{^species_key.*\.cdna\.all\.fa$}.
#'   \item \bold{Header Extraction:} Reads only the lines starting with ">" to 
#'   minimize memory usage.
#'   \item \bold{Regex Parsing:} Uses regular expressions to capture specific 
#'   fields such as \code{gene_id}, \code{gene_symbol}, \code{chromosome}, and 
#'   \code{description}.
#' }
#'
#' @return A \code{tibble} where each row represents a transcript and columns 
#' contain the extracted metadata. Returns \code{NULL} if no file is found or 
#' the file is empty.
#'
#' @importFrom stringr str_match str_trim
#' @importFrom tibble tibble
#' @export
parse_cdna_headers <- function(dir_path, species_key) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Locate FASTA file: "<Genus>_<species>.*.cdna.all.fa"
  # ───────────────────────────────────────────────────────────────────────────
  fa_file <- list.files(
    dir_path,
    pattern = paste0("^", species_key, ".*\\.cdna\\.all\\.fa$"),
    full.names = TRUE
  )
  
  # Return NULL if not found
  if (length(fa_file) == 0) {
    return(NULL)
  }
  
  # If multiple files match, use the first one
  if (length(fa_file) > 1) {
    fa_file <- fa_file[1]
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Extract Header Lines
  # ───────────────────────────────────────────────────────────────────────────
  headers <- tryCatch(readLines(fa_file, warn = FALSE), error = function(e) NULL)
  if (is.null(headers)) {
    return(NULL)
  }
  
  headers <- headers[grepl("^>", headers)]
  if (!length(headers)) {
    return(NULL)
  }
  
  # Remove initial '>'
  raw <- sub("^>", "", headers)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Parse Fields using Regex
  # ───────────────────────────────────────────────────────────────────────────
  grab <- function(x, pattern) {
    m <- stringr::str_match(x, pattern)
    if (is.null(dim(m))) return(rep(NA_character_, length(x)))
    m[, 2]
  }
  
  # Build the metadata dataframe
  tibble::tibble(
    raw_header         = raw,
    species            = species_key,
    transcript_id      = grab(raw, "^([^\\s]+)"),
    seq_type           = grab(raw, "^[^\\s]+\\s+([^\\s]+)"),
    chromosome         = grab(raw, "\\bchromosome:([^\\s]+)"),
    gene               = grab(raw, "\\bgene:([^\\s]+)"),
    gene_biotype       = grab(raw, "\\bgene_biotype:([^\\s]+)"),
    transcript_biotype = grab(raw, "\\btranscript_biotype:([^\\s]+)"),
    gene_symbol        = grab(raw, "\\bgene_symbol:([^\\s]+)"),
    description        = grab(raw, "\\bdescription:(.+)$") %>% stringr::str_trim()
  )
}



#' Generate a filtered binary presence/absence matrix
#'
#' This function loads a presence/absence table, filters columns (events) 
#' based on a minimum threshold of active miRNA families, and removes 
#' resulting empty rows (families).
#'
#' @param pre_abs_table_path Character. Path to the TSV presence/absence matrix.
#' @param min_families Integer. Minimum number of miRNA families required per event.
#'
#' @return A numeric matrix with rows as miRNA families and filtered events as columns.
#' @export
generate_binary_matrix <- function(pre_abs_table_path, min_families) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Load and preprocess table
  # ─────────────────────────────────────────────────────────────────────────────
  
  # row.names = 1 ensures the first column (miRNA families) is used as row identifiers
  pre_abs_table <- read.csv(
    pre_abs_table_path, 
    sep = "\t", 
    header = TRUE, 
    row.names = 1, 
    check.names = FALSE
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) Filter events by family density
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Count how many families are present (1s) in each column
  sum_cols <- colSums(pre_abs_table, na.rm = TRUE)
  
  # Identify columns that meet the threshold (min_families)
  keep_cols_preabs <- sum_cols >= min_families
  
  # Apply column filter
  pre_abs_table <- pre_abs_table[, keep_cols_preabs, drop = FALSE]
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3) Cleanup rows and format
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Keep only miRNA families that have at least one 1 across the remaining events
  pre_abs_table <- pre_abs_table[
    apply(pre_abs_table, 1, function(x) !all(x == 0 | is.na(x))), 
    , 
    drop = FALSE
  ]
  
  # Final Matrix Generation
  binary_matrix <- as.matrix(pre_abs_table)
  
  # Clean column names (removes the 'X' prefix R often adds to numeric-starting headers)
  colnames(binary_matrix) <- sub("^X", "", colnames(binary_matrix))
  
  return(binary_matrix)
}


# ─────────────────────────────────────────────────────────────────────────────
# 2) miRNA classification functions
# ─────────────────────────────────────────────────────────────────────────────

#' Species and stresses representation proportion
#'
#' Analyzes the distribution of miRNAs across different species and stress 
#' conditions based on a presence-absence matrix.
#'
#' @param pre_abs_table A presence-absence data frame where rows are miRNAs and 
#' columns are experimental events. Column names must follow the format 
#' \code{"X{SpeciesID}.{StressID}"} (e.g., "X1.5").
#'
#' @details 
#' The function performs the following steps:
#' \enumerate{
#'   \item \bold{Parsing:} Extracts Species and Stress identifiers from column 
#'   headers using the dot (\code{.}) as a delimiter.
#'   \item \bold{Species-wise Analysis:} Collapses data to determine if a miRNA 
#'   is present in at least one stress event for each species.
#'   \item \bold{Stress-wise Analysis:} Collapses data to determine if a miRNA 
#'   is present in at least one species for each type of stress.
#'   \item \bold{Proportion Calculation:} Computes the percentage of total 
#'   species and total stresses in which each miRNA is active.
#' }
#'
#' @return A list containing two data frames:
#' \itemize{
#'   \item \bold{species:} Statistics per miRNA regarding its presence across species.
#'   \item \bold{stress:} Statistics per miRNA regarding its presence across stress types.
#' }
#' 
#' @examples
#' # results <- .species_and_stresses_proportion(my_pre_abs_table)
#'
#' @export
.species_and_stresses_proportion <- function(pre_abs_table) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Get species and stresses vectors
  # ───────────────────────────────────────────────────────────────────────────
  species <- c()
  stresses <- c()
  
  # Iterate identifiers
  for (i in 1:ncol(pre_abs_table)) {
    # Split identifier
    event <- colnames(pre_abs_table)[i]
    event_elements = strsplit(event, ".", fixed = TRUE)
    
    # Save species id (removes 'X' often added by R to numeric column names)
    specie <- gsub('X', '', event_elements[[1]][1])
    species <- c(species, specie)
    
    # Save stress id
    stress <- event_elements[[1]][2]
    stresses <- c(stresses, stress)
  }
  
  # Add species and stresses rows to initial dataframe for internal indexing
  pre_abs_table <- rbind(pre_abs_table, species, stresses)
  rownames(pre_abs_table)[nrow(pre_abs_table) - 1] <- "species"
  rownames(pre_abs_table)[nrow(pre_abs_table)] <- "stresses"
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Species Proportion Analysis
  # ───────────────────────────────────────────────────────────────────────────
  specie_v <- unique(as.numeric(pre_abs_table[which(rownames(pre_abs_table) == "species"), ]))
  
  # Create output specie table
  table_mod_sp <- data.frame(matrix(0, nrow = nrow(pre_abs_table) - 2, ncol = max(specie_v)))
  colnames(table_mod_sp) <- 1:max(specie_v)
  rownames(table_mod_sp) <- head(rownames(pre_abs_table), -2)
  
  # Iterate specie vector
  for (i in 1:length(specie_v)) {
    sp <- specie_v[i]
    table_specie <- head(as.data.frame(pre_abs_table[, (pre_abs_table[nrow(pre_abs_table) - 1, ]) == sp]), -2)
    colnames(table_specie) <- colnames(pre_abs_table)[which((pre_abs_table[nrow(pre_abs_table) - 1, ]) == sp)]
    rownames(table_specie) <- head(rownames(pre_abs_table), -2)
    
    for (j in 1:nrow(table_specie)) {
      miRNA <- rownames(table_specie)[j]
      if (any(table_specie[j, ] == 1)) {
        table_mod_sp[miRNA, sp] <- 1
      } else {
        table_mod_sp[miRNA, sp] <- 0
      }
    }
  }
  
  Number_of_sp <- rowSums(table_mod_sp[])
  total_sp <- rep(length(specie_v), times = length(Number_of_sp))
  sp_df <- data.frame(row.names = rownames(table_mod_sp),
                      de_in_sp_number = Number_of_sp, 
                      Total_sp_number = total_sp,
                      proportion_sp = (Number_of_sp * 100) / total_sp)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Stress Proportion Analysis
  # ───────────────────────────────────────────────────────────────────────────
  stress_v <- sort(as.numeric(unique(sapply(strsplit(colnames(pre_abs_table), "\\."), function(x) x[2]))))
  
  # Create output stress table
  table_mod_st <- data.frame(matrix(0, nrow = nrow(pre_abs_table) - 2, ncol = max(stress_v)))
  colnames(table_mod_st) <- 1:max(stress_v)
  rownames(table_mod_st) <- head(rownames(pre_abs_table), -2)
  
  for (i in stress_v) {
    selected_cols <- colnames(pre_abs_table)[sapply(strsplit(colnames(pre_abs_table), "\\."), function(x) x[2] == as.character(i))]
    table_stress <- as.data.frame(head(pre_abs_table[, selected_cols], -2))
    colnames(table_stress) <- selected_cols
    rownames(table_stress) <- head(rownames(pre_abs_table), -2)
    
    for (j in 1:nrow(table_stress)) {
      miRNA <- rownames(table_stress)[j]
      if (any(table_stress[j, ] == 1)) {
        table_mod_st[miRNA, as.character(i)] <- 1
      } else {
        table_mod_st[miRNA, as.character(i)] <- 0
      }
    }
  }
  
  Number_of_st <- rowSums(table_mod_st[])
  total_st <- rep(length(stress_v), times = length(Number_of_st))
  st_df <- data.frame(row.names = rownames(table_mod_st),
                      de_in_st_number = Number_of_st, 
                      Total_st_number = total_st,
                      proportion_st = (Number_of_st * 100) / total_st)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Output Generation
  # ─────────────────────────────────────────────────────────────────────────
  output_list <- list(species = sp_df, stress = st_df)
  return(output_list)
}

#' Classification of miRNAs according to their range of stress response.
#'
#' This function ranks miRNAs based on their stress response range using a 
#' Generality Index. It returns a complete table with all indices (including 
#' distribution percentages) and generates only the Jitter plot.
#'
#' @param pre_abs_table Presence-absence matrix/dataframe of miRNAs across stress events.
#' @param save_table_dir Optional. Directory path to save the resulting classification table.
#' @param save_plot_dir Optional. Directory path to save the jitter plot PDF.
#' @param clustering Logical. Whether to use dynamic clustering for classification.
#' @param col Vector of three colors for the "General", "Intermediate", and "Specific" categories.
#'
#' @return A list containing:
#'   \itemize{
#'     \item \code{plot}: The jitter ggplot object.
#'     \item \code{table}: The indices_table with all calculated proportions and classifications.
#'   }
#' @export
miRNAs_classification <- function(pre_abs_table, save_table_dir = NULL, save_plot_dir = NULL, 
                                  clustering = FALSE, 
                                  col = c("#af82e0", "#e082b5", "#56b5bc")) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Prepare indices and classification
  # ─────────────────────────────────────────────────────────────────────────────
  
  output_list <- list()
  
  # Calculate proportions of species and stresses per miRNA
  proportion_results <- .species_and_stresses_proportion(pre_abs_table)
  
  # Merge and calculate indices
  indices_table <- merge(proportion_results$species, proportion_results$stress, by = "row.names")
  indices_table$sp_index <- indices_table$proportion_sp / 100 
  indices_table$st_index <- indices_table$proportion_st / 100
  indices_table$generality_index <- sqrt(indices_table$sp_index * indices_table$st_index)
  
  # Classification strategy
  if (clustering) {
    X <- as.matrix(indices_table[, c("sp_index", "st_index")])
    d <- dist(X)
    hc <- hclust(d, method = "ward.D2")
    
    cl <- dynamicTreeCut::cutreeDynamic(hc, distM = as.matrix(d), deepSplit = 1, minClusterSize = 3)
    indices_table$cluster <- cl
    
    representatives <- indices_table |>
      dplyr::group_by(cluster) |>
      dplyr::slice(1) |>
      dplyr::ungroup()
    
    ordering <- order(representatives$generality_index, decreasing = TRUE)
    labels <- c("General", "Intermediate", "Specific")
    cluster_labels <- data.frame(
      cluster = representatives$cluster[ordering],
      classification = labels
    )
    
    indices_table <- dplyr::left_join(indices_table, cluster_labels, by = "cluster")
    
  } else {
    indices_table$cluster <- ifelse(indices_table$generality_index > 0.75, 3,
                                    ifelse(indices_table$generality_index < 0.25, 1, 2))
    
    indices_table$classification <- ifelse(indices_table$cluster == 3, "General",
                                           ifelse(indices_table$cluster == 2, "Intermediate", "Specific"))
  }
  
  # Sorting and calculation of "per" (kept for the output table)
  indices_table <- indices_table[order(indices_table$generality_index, decreasing = TRUE), ]
  indices_table$per <- sapply(nrow(indices_table):1, function(i) i * 100 / nrow(indices_table))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) Generate Visualization (ONLY Jitter Plot)
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Color setup
  col_fill <- col
  col_edge <- colorspace::darken(col, amount = 0.4)
  
  # Reproducibility for jitter positions
  set.seed(123)
  
  plot_jitter <- ggplot(indices_table, aes(x = proportion_st, y = proportion_sp, 
                                           fill = as.factor(classification), 
                                           colour = as.factor(classification))) +
    geom_jitter(shape = 21, size = 6, alpha = 0.8, width = 1, stroke = 0.9) +
    scale_fill_manual(values = col_fill, labels = unique(indices_table$classification)) +
    scale_colour_manual(values = col_edge, labels = unique(indices_table$classification)) +
    scale_x_continuous(limits = c(0, 100), expand = c(0.005, 0), breaks = seq(0, 100, by = 20), labels = function(x) paste0(x, "%")) +
    scale_y_continuous(limits = c(0, 100), expand = c(0.005, 0), breaks = seq(0, 100, by = 20), labels = function(x) paste0(x, "%")) +
    labs(x = "Proportion of stresses", y = "Proportion of species") +
    coord_fixed() + 
    theme_bw(base_size = 18) +
    theme(
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.position = "top"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3) Export and Return results
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Structure output table names
  colnames(indices_table) <- c('miRNAs', 'DE_in_sp_number', 'Total_sp_number', 'Proportion_sp',
                               'DE_in_st_number', 'Total_st_number', 'Proportion_st',
                               'Index_sp', 'Index_st', 'Index_generality', 'Cluster', 'Classification', 'Per')
  
  output_list$plot  <- plot_jitter
  output_list$table <- indices_table
  
  # Save table if path provided
  if (!is.null(save_table_dir)) {
    write.csv2(indices_table, 
               file.path(save_table_dir, "miRNA_classification.csv"), 
               quote = FALSE, row.names = FALSE)
  }
  
  # Save plot if path provided
  if (!is.null(save_plot_dir)) {
    ggsave(file.path(save_plot_dir, "miRNAs_classification_jitter_plot.pdf"), 
           plot_jitter, width = 14, height = 10)
  }
  
  return(output_list)
}


# ─────────────────────────────────────────────────────────────────────────────
# 3) GO enrichment functions
# ─────────────────────────────────────────────────────────────────────────────

#' Build BP-only TERM2GENE and TERM2NAME tables
#'
#' Filters an annotation table to Biological Process (BP) and returns a list
#' with mappings suitable for clusterProfiler enrichment.
#'
#' @param df Data frame with columns: go_id, go_name, go_domain, and gene_id.
#' @return A list containing t2g and t2n data frames.
#' @importFrom dplyr filter distinct rename
#' @importFrom stringr str_to_lower
#' @noRd
.build_t2g_t2n_BP <- function(df) {
  # 1) Filter BP terms
  df_bp <- df %>%
    filter(!is.na(go_id), str_to_lower(go_domain) %in% c("biological_process", "bp"))
  
  # 2) Create TERM2GENE
  t2g <- df_bp %>%
    distinct(go_id, gene_id) %>%
    dplyr::rename(term = go_id, gene = gene_id) %>%
    filter(!is.na(term), !is.na(gene))
  
  # 3) Create TERM2NAME
  t2n <- df_bp %>%
    distinct(go_id, go_name) %>%
    dplyr::rename(term = go_id, name = go_name) %>%
    filter(!is.na(term))
  
  list(t2g = t2g, t2n = t2n)
}

#' Per-species BP enrichment by miRNA group (compareCluster)
#'
#' Performs a Comparative Gene Ontology (GO) enrichment analysis for the 
#' Biological Process (BP) domain across different miRNA groups (e.g., General, 
#' Intermediate, Specific) for a single species.
#'
#' @param df_species_bp A data frame containing miRNA target mappings and GO 
#' annotations for the current species. Must include columns `go_id`, 
#' `go_domain`, `gene_id`, and the column specified in `group_col`.
#' @param cdna_go_df A reference data frame containing the GO annotations for 
#' the entire transcriptome (cDNA) of the species. Used to define the 
#' statistical "universe" (background) and TERM2GENE/TERM2NAME mappings.
#' @param group_col Character string specifying the column name in `df_species_bp` 
#' used to group the genes for comparison (default: "Classification").
#' @param p_adj_cutoff Adjusted p-value threshold for significance (default: 0.05).
#' @param minGSSize Minimum size of each gene set for inclusion in the 
#' analysis (default: 10).
#' @param maxGSSize Maximum size of each gene set for inclusion (default: 500).
#'
#' @details
#' This function executes the following workflow:
#' \enumerate{
#'   \item Filters input data to retain only "Biological Process" ontology terms.
#'   \item Aggregates unique gene lists for each category defined in `group_col`.
#'   \item Establishes a statistical background (universe) based on all genes 
#'   annotated in the provided cDNA reference.
#'   \item Executes \code{clusterProfiler::compareCluster} using the \code{enricher} 
#'   function to perform an Over-Representation Analysis (ORA) with 
#'   Benjamini-Hochberg (BH) p-value adjustment.
#' }
#'
#' @return A \code{compareClusterResult} object containing the enrichment 
#' results, or \code{NULL} if no valid genes/terms were found for analysis.
#'
#' @importFrom dplyr filter group_by summarise
#' @importFrom clusterProfiler compareCluster
#' @noRd
.run_species_bp_enrichment_with_universe <- function(df_species_bp, cdna_go_df,
                                                    group_col = "Classification",
                                                    p_adj_cutoff = 0.05,
                                                    minGSSize = 10, maxGSSize = 500) {
  # 1) Filter input to BP
  df_bp <- df_species_bp %>%
    filter(!is.na(go_id)) %>%
    filter(str_to_lower(go_domain) %in% c("biological_process", "bp"))
  
  # 2) Prepare gene lists per group
  gene_lists <- df_bp %>%
    filter(!is.na(.data[[group_col]]), !is.na(gene_id)) %>%
    group_by(.data[[group_col]]) %>%
    summarise(genes = list(unique(gene_id)), .groups = "drop") %>%
    { setNames(.$genes, .[[group_col]]) }
  
  if (!length(gene_lists)) return(NULL)
  
  # 3) Build mappings and define universe
  tg <- .build_t2g_t2n_BP(cdna_go_df)
  universe_bp <- unique(tg$t2g$gene)
  
  # 4) Run compareCluster
  ck <- clusterProfiler::compareCluster(
    geneClusters  = gene_lists,
    fun           = "enricher",
    TERM2GENE     = tg$t2g,
    TERM2NAME     = tg$t2n,
    pAdjustMethod = "BH",
    qvalueCutoff  = p_adj_cutoff,
    universe      = universe_bp,
    minGSSize     = minGSSize,
    maxGSSize     = maxGSSize
  )
  return(ck)
}


#' Cross-species GO BP enrichment with semantic relabeling and visualization
#'
#' An end-to-end pipeline that processes miRNA targets across multiple species, 
#' performs functional GO enrichment (BP domain), harmonizes redundant terms 
#' using semantic similarity (Wang's Algorithm), and generates high-quality 
#' graphical outputs (Radar and Bubble plots).
#'
#' @param input_directory_path Path to the directory containing per-species 
#' target files in .tsv format (naming convention: Genus_species).
#' @param go_terms_dir Path to the directory containing GO annotation files 
#' (`Genus_species_GO_terms.txt`).
#' @param cDNA_dir_for_universe Path to the directory containing cDNA headers 
#' used for defining the gene universe.
#' @param miRNA_generality_df Data frame containing miRNA classifications 
#' (must include `miRNAs` and `Classification` columns).
#' @param output_directory Destination folder for results. Subdirectories 
#' for files and plots will be created automatically.
#' @param output_prefix Optional string prefix for output file names.
#' @param wang_cutoff Semantic similarity threshold (0-1) used to group 
#' redundant GO terms (default: 0.7).
#' @param p_adj_cutoff Adjusted p-value threshold for considering a GO term 
#' significantly enriched.
#' @param collapse_within_cluster Logical; if TRUE, rows containing GO terms 
#' belonging to the same semantic cluster are collapsed into a single 
#' representative entry in the final table.
#' @param minGSSize/maxGSSize Filtering parameters for GO gene set sizes.
#' @param label_width Maximum character width for GO term descriptions in 
#' plot labels (shorter labels improve readability).
#' @param N Number of top (most frequent) GO terms to include in the Radar Plot.
#' @param use_all_cdna_as_universe Logical; if TRUE, uses all genes in the 
#' cDNA as the statistical background. If FALSE, uses only genes targeted 
#' within the input files.
#' @param colors_v Hexadecimal color vector for the General, Intermediate, 
#' and Specific categories.
#'
#' @details
#' The pipeline follows a four-stage workflow:
#' \enumerate{
#'   \item \bold{Per-Species Processing:} Loads data, normalizes IDs, joins 
#'   miRNA classifications, and executes individual enrichment analyses.
#'   \item \bold{Semantic Harmonization:} Aggregates results across all species 
#'   and uses \code{GOSemSim} to calculate semantic distances. Similar terms 
#'   are clustered, and a "global representative" is selected based on 
#'   frequency and significance.
#'   \item \bold{Data Reduction:} Relabels GO terms to ensure consistent 
#'   nomenclature across species, enabling direct cross-species comparisons.
#'   \item \bold{Visualization:} Generates a \emph{Radar Plot} to visualize 
#'   the functional footprint of miRNA groups and a \emph{Bubble Plot} for 
#'   comparative analysis across species.
#' }
#'
#' @return A list containing two sub-lists:
#' \itemize{
#'   \item \bold{Tables:} Data frames including raw results, relabeled terms, 
#'   collapsed clusters, and the semantic mapping dictionary.
#'   \item \bold{Plots:} A \code{recordPlot} object (Radar) and a 
#'   \code{ggplot} object (Bubble).
#' }
#'
#' @export
miRNA_targets_go_enrichment <- function(input_directory_path, go_terms_dir, cDNA_dir_for_universe, miRNA_generality_df,
                                        output_directory,
                                        output_prefix="",
                                        wang_cutoff = 0.7, p_adj_cutoff = 0.05,
                                        collapse_within_cluster = TRUE,
                                        minGSSize = 10, maxGSSize = 500,
                                        label_width = 40,
                                        N = 16,
                                        use_all_cdna_as_universe = FALSE,
                                        colors_v = c("#af82e0", "#e082b5", "#56b5bc")) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1. Enrichment Analysis per Species
  # ───────────────────────────────────────────────────────────────────────────
  
  target_files <- list.files(path = input_directory_path, pattern = "\\.tsv$", full.names = TRUE)
  if (!length(target_files)) stop("No se encontraron ficheros de targets en: ", input_directory_path)
  
  all_species_results <- list()
  anno_chunks <- list()
  
  for (target_annotation_file_path in target_files) {
    message("Procesando: ", basename(target_annotation_file_path))
    
    # 1.1. Load Targets
    species_miRNA_target_df <- fread(target_annotation_file_path, sep = "\t", na.strings = c("", "NA")) %>%
      as_tibble() %>%
      separate(miRNA_Acc., into = c("iso", "miRNA", "ref"), sep = "\\|", remove = FALSE)
    
    # Extract species names
    file_name <- basename(target_annotation_file_path)
    file_name_parts <- strsplit(file_name, "_", fixed = TRUE)[[1]]
    species_key <- paste(file_name_parts[1], file_name_parts[2], sep = "_")
    species_name <- paste(file_name_parts[1], file_name_parts[2], sep = " ")
    
    # 1.2. Parse cDNA for Universe
    species_cdna_df <- parse_cdna_headers(cDNA_dir_for_universe, species_key)
    
    if (is.null(species_cdna_df)) {
      cat("→ Skipping", species_name, "due to missing file or headers.\n")
      next
    }
    
    species_cdna_simplified <- species_cdna_df %>%
      dplyr::select(gene, gene_symbol, description) %>%
      dplyr::distinct()
    
    # 1.3. Load GO Terms and Build Universe
    go_file <- file.path(go_terms_dir, paste0(species_key, "_GO_terms.txt"))
    if (!file.exists(go_file)) {
      warning(sprintf("GO no encontrado para '%s': %s", species_key, go_file))
      next
    }
    
    go_df <- read_tsv(go_file, show_col_types = FALSE) %>%
      dplyr::rename(
        gene_id       = `Gene stable ID`,
        transcript_id = `Transcript stable ID`,
        go_id         = `GO term accession`,
        go_name       = `GO term name`,
        go_def        = `GO term definition`,
        go_evidence   = `GO term evidence code`,
        go_domain     = `GO domain`
      )
    
    cdna_go_df <- species_cdna_simplified %>%
      left_join(go_df,
                by = c("gene" = "gene_id"),
                relationship = "many-to-many")
    
    cdna_go_bp_df <- cdna_go_df %>%
      filter(!is.na(go_domain)) %>%
      filter(str_detect(str_to_lower(go_domain),
                        "^(biological[_ ]process|bp)$")) %>%
      dplyr::rename(gene_id = gene)
    
    # 1.4. Merge GO Terms with miRNA Targets
    species_miRNA_target_df <- species_miRNA_target_df %>%
      mutate(Target_Acc._norm = normalize_ver(`Target_Acc.`)) %>%
      dplyr::rename(gene = Target_Acc._norm)
    
    go_df <- go_df %>%
      mutate(transcript_id_norm = normalize_ver(transcript_id))
    
    species_miRNAs_GO_terms_merged <- species_miRNA_target_df %>%
      left_join(go_df,
                by = c("gene" = "transcript_id_norm"),
                relationship = "many-to-many")
    
    mirna_groups <- miRNA_generality_df %>% transmute(miRNA = miRNAs, Classification)
    species_annot <- species_miRNAs_GO_terms_merged %>%
      left_join(mirna_groups, by = "miRNA")
    
    # Build annotation chunk for global mapping
    anno_chunk <- species_annot %>%
      filter(!is.na(gene_id), !is.na(go_id), !is.na(go_domain)) %>%
      transmute(
        GENE = as.character(gene_id),
        GO   = as.character(go_id),
        ONTOLOGY = case_when(
          str_to_upper(go_domain) %in% c("BP","BIOLOGICAL_PROCESS") ~ "BP",
          str_to_upper(go_domain) %in% c("MF","MOLECULAR_FUNCTION") ~ "MF",
          str_to_upper(go_domain) %in% c("CC","CELLULAR_COMPONENT") ~ "CC",
          TRUE ~ NA_character_
        )
      ) %>%
      filter(!is.na(ONTOLOGY)) %>%
      distinct()
    anno_chunks[[species_name]] <- anno_chunk
    
    # 1.5. Run ORA Enrichment (compareCluster)
    if (use_all_cdna_as_universe){
      ck <- .run_species_bp_enrichment_with_universe(species_annot,
                                                    cdna_go_df = cdna_go_bp_df,
                                                    group_col = "Classification",
                                                    p_adj_cutoff = p_adj_cutoff,
                                                    minGSSize = minGSSize,
                                                    maxGSSize = maxGSSize)
    } else {
      ck <- .run_species_bp_enrichment_with_universe(species_annot,
                                                    cdna_go_df = species_annot,
                                                    group_col = "Classification",
                                                    p_adj_cutoff = p_adj_cutoff,
                                                    minGSSize = minGSSize,
                                                    maxGSSize = maxGSSize)
    }
    
    if (is.null(ck)) {
      message("Sin enriquecimiento BP para: ", species_name)
      next
    }
    
    sig_bp_raw <- as.data.frame(ck) %>%
      select(Cluster, ID, Description, GeneRatio, BgRatio, Count, pvalue, p.adjust, qvalue) %>%
      arrange(Cluster, p.adjust) %>%
      mutate(Species = species_name)
    
    all_species_results[[species_name]] <- sig_bp_raw
  }
  
  if (!length(all_species_results)) stop("No hay resultados de enriquecimiento en ninguna especie.")
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2. Semantic Harmonization (Global)
  # ───────────────────────────────────────────────────────────────────────────
  
  anno_all_combined_df <- bind_rows(anno_chunks) %>%
    dplyr::filter(!is.na(GENE), !is.na(GO), !is.na(ONTOLOGY)) %>%
    dplyr::mutate(
      GENE     = as.character(GENE),
      GO       = as.character(GO),
      ONTOLOGY = toupper(as.character(ONTOLOGY))
    ) %>%
    dplyr::filter(grepl("^GO:\\d{7}$", GO),
                  ONTOLOGY %in% c("BP","MF","CC")) %>%
    dplyr::distinct(GENE, GO, ONTOLOGY, .keep_all = FALSE) %>%
    as.data.frame(stringsAsFactors = FALSE)
  
  semBP <- godata(annoDb = anno_all_combined_df, ont = "BP", computeIC = FALSE)
  all_results_df <- bind_rows(all_species_results, .id = "SpeciesKey")
  
  term2rep <- .build_global_mapping(all_results_df, semData = semBP, cutoff = wang_cutoff)
  
  relabeled <- .apply_global_mapping(all_results_df, term2rep, mode = "relabel")
  collapsed <- .apply_global_mapping(all_results_df, term2rep, mode = "collapse_within_cluster", 
                                    columns_of_interest = c("SpeciesKey", "Cluster", "ID", "Description"))
  
  # Save Files
  output_files_dir <- paste0(output_directory, "/01-Files/")
  dir.create(output_files_dir, recursive = TRUE, showWarnings = FALSE)
  write_tsv(relabeled,   paste0(output_files_dir, output_prefix, "miRNA_targets_GO_BP_relabel_only.tsv"))
  write_tsv(collapsed,   paste0(output_files_dir, output_prefix, "miRNA_targets_GO_BP_collapsed_within_cluster.tsv"))
  write_tsv(term2rep,    paste0(output_files_dir, output_prefix, "miRNA_targets_GO_BP_term2rep.tsv"))
  saveRDS(semBP,         paste0(output_files_dir, output_prefix, "miRNA_targets_GO_BP_semBP_BP_Wang.rds"))
  saveRDS(anno_all_combined_df, paste0(output_files_dir, output_prefix, "miRNA_targets_GO_BP_anno_all_combined.rds"))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3. Visualization
  # ───────────────────────────────────────────────────────────────────────────
  
  # 3.1. Radar plot Preparation
  denom <- collapsed %>%
    distinct(SpeciesKey, Cluster) %>%
    count(Cluster, name = "n_sp")
  
  freq <- collapsed %>%
    distinct(SpeciesKey, Cluster, ID, Description) %>%
    count(Cluster, ID, Description, name = "n_sp_term") %>%
    left_join(denom, by = "Cluster") %>%
    mutate(prop = 100 * n_sp_term / n_sp)
  
  term_by_cluster <- freq %>%
    dplyr::select(Cluster, ID, Description, prop) %>%
    pivot_wider(names_from = Cluster, values_from = prop, values_fill = 0) %>%
    mutate(
      General      = coalesce(General, 0),
      Intermediate = coalesce(Intermediate, 0),
      Specific     = coalesce(Specific, 0)
    ) %>%
    mutate(gen_spec_index = General - Specific,
           prop_sum = General + Intermediate + Specific) %>%
    mutate(axis_label = paste0(ID, " — ", stringr::str_trunc(Description, label_width)))
  
  go_axes <- term_by_cluster %>%
    arrange(desc(prop_sum)) %>%
    slice_head(n = N) %>%
    arrange(desc(gen_spec_index))
  
  wide_for_plot <- go_axes %>%
    dplyr::select(axis_label, General, Intermediate, Specific)
  
  mat <- wide_for_plot %>%
    dplyr::select(axis_label, General, Intermediate, Specific) %>%
    pivot_longer(cols = c(General, Intermediate, Specific),
                 names_to = "Cluster", values_to = "value") %>%
    mutate(Cluster = factor(Cluster, levels = c("General","Intermediate","Specific"))) %>%
    pivot_wider(names_from = axis_label, values_from = value) %>%
    arrange(Cluster)
  
  radar_mat <- mat %>% dplyr::select(-Cluster)
  df_plot <- rbind(
    rep(100, ncol(radar_mat)),
    rep(0,   ncol(radar_mat)),
    radar_mat
  )
  rownames(df_plot) <- c("MAX","MIN", as.character(mat$Cluster))
  colors_fill <- adjustcolor(colors_v, alpha.f = 0.25)
  
  # Draw Standard Radar
  par(mar = c(1, 1, 1, 1))
  radarchart(
    as.data.frame(df_plot), axistype = 0,
    cglcol = "grey85", cglty = 1, cglwd = 0.8,
    pcol = colors_v, pfcol = colors_fill, plwd = 3, plty = 1,
    vlcex = 0.9, seg = 4
  )
  radar <- recordPlot()
  
  output_plots_dir <- paste0(output_directory, "/02-Plots")
  dir.create(output_plots_dir, recursive = TRUE, showWarnings = FALSE)
  pdf(paste0(output_plots_dir, "/",output_prefix, "Function_radar_plot.pdf"), width = 6, height = 6)
  replayPlot(radar)
  dev.off()
  
  # Draw Clean Radar
  radarchart(
    as.data.frame(df_plot), axistype = 0,
    cglcol = "grey85", cglty = 1, cglwd = 0.8,
    pcol = colors_v, pfcol = colors_fill, plwd = 3, plty = 1,
    vlabels = rep("", ncol(df_plot)), seg = 4
  )
  radar_clean <- recordPlot()
  pdf(paste0(output_plots_dir, "/",output_prefix, "Function_radar_plot_clean.pdf"), width = 6, height = 6)
  replayPlot(radar_clean)
  dev.off()
  
  # 3.2. Bubble plot Preparation
  df_id_descriptions <- all_results_df %>%
    select(Description, ID) %>%
    distinct() %>%
    rename(ID_rep = ID)
  
  term2rep_with_description <- term2rep %>%
    left_join(df_id_descriptions, by = c("ID_rep" = "ID_rep"))
  
  df_mapped <- all_results_df %>%
    left_join(term2rep_with_description, by = "ID") %>%
    select(-ID, -Description.x) %>%
    rename(Description = Description.y, ID = ID_rep)
  
  combine_p <- function(pvals, method = c("best", "hmp", "fisher")) {
    method <- match.arg(method)
    pvals <- as.numeric(pvals)
    pvals <- pmax(pvals, .Machine$double.eps)
    if (method == "best") return(min(pvals))
    if (method == "hmp") return(min(length(pvals) / sum(1 / pvals), 1))
    X2 <- -2 * sum(log(pvals))
    return(pchisq(X2, df = 2 * length(pvals), lower.tail = FALSE))
  }
  
  df_collapsed <- df_mapped %>%
    mutate(
      GR_num = as.numeric(str_extract(GeneRatio, "^[0-9]+")),
      GR_den = as.numeric(str_extract(GeneRatio, "(?<=/)[0-9]+")),
      GR = GR_num / GR_den,
      p.adjust = pmax(as.numeric(p.adjust), .Machine$double.eps)
    ) %>%
    group_by(Species, Cluster, ID, Description) %>%
    summarise(
      GR = max(GR, na.rm = TRUE),
      p_comb = combine_p(p.adjust, method = "best"),
      .groups = "drop"
    ) %>%
    mutate(neglog10_padj = -log10(p_comb))
  
  df_mat <- df_collapsed %>%
    mutate(
      Cluster = factor(Cluster, levels = c("General", "Intermediate", "Specific")),
      SpeciesGroup = paste0(Species, "\n", as.character(Cluster))
    )
  
  species_order <- df_mat %>% distinct(Species) %>% arrange(Species) %>% pull(Species)
  speciesgroup_levels <- c(paste0(species_order, "\nGeneral"), paste0(species_order, "\nIntermediate"), paste0(species_order, "\nSpecific"))
  df_mat <- df_mat %>% mutate(SpeciesGroup = factor(SpeciesGroup, levels = speciesgroup_levels))
  
  go_levels <- df_mat %>% group_by(Description) %>% summarise(score = mean(neglog10_padj, na.rm = TRUE), .groups = "drop") %>% arrange(desc(score)) %>% pull(Description)
  df_mat <- df_mat %>% mutate(Description = factor(Description, levels = go_levels))
  
  # Manual Priority for Bubble Plot
  custom_go_levels <- c("protein phosphorylation", "plant organ development", "response to hormone", "cell division", "developmental process", "regulation of DNA-templated transcription", "signal transduction", "lignin catabolic process", "proteolysis", "telomere maintenance", "defense response")
  df_mat <- df_mat %>% mutate(Description = factor(Description, levels = custom_go_levels))
  
  bubble_plot <- ggplot(df_mat, aes(x = SpeciesGroup, y = Description)) +
    geom_point(aes(size = GR, color = neglog10_padj), alpha = 0.85) +
    scale_size_area(max_size = 7, breaks = c(0.05, 0.10, 0.20, 0.40), labels = label_percent(accuracy = 1)) +
    scale_color_viridis_c(option = "magma", direction = 1) +
    labs(x = NULL, y = "GO Biological Process (representative)", size = "GeneRatio (within species)", color = expression(-log[10]~"(adjusted p)")) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.major = element_line(size = 0.2, colour = "grey90"),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      axis.title.y = element_text(size = 9, face = "bold"),
      strip.background = element_blank()
    ) +
    geom_vline(xintercept = 10.5, color = "grey30", linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = 20.5, color = "grey30", linetype = "dashed", linewidth = 0.4)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4. Final Output
  # ───────────────────────────────────────────────────────────────────────────
  
  list(
    Tables = list(
      per_species_raw = all_results_df,
      relabeled = relabeled,
      collapsed_within_cluster = collapsed,
      term2rep = term2rep,
      semBP = semBP,
      anno_all_combined = anno_all_combined_df
    ),
    Plots = list(
      radar = radar,
      bubble = bubble_plot
    )
  )
}


#' Select representative GO term within a semantic cluster (with p.adjust)
#'
#' Evaluates a set of GO terms belonging to the same semantic cluster and selects 
#' a single "global representative" based on cross-species frequency and 
#' statistical significance.
#'
#' @param term_set A character vector of GO IDs belonging to the same cluster.
#' @param df A data frame containing cumulative enrichment results (must include 
#' `ID`, `Species`, and `p.adjust` columns).
#'
#' @details 
#' The selection follows a strict hierarchy to ensure the most biologically 
#' relevant and robust term is chosen:
#' \enumerate{
#'   \item \bold{Frequency:} The term that appears in the highest number of species.
#'   \item \bold{Significance:} If tied, the term with the lowest minimum `p.adjust`.
#'   \item \bold{Stability:} If still tied, the term with the first alphanumeric ID.
#' }
#'
#' @return A single character string (GO ID).
#'
#' @export
#' @importFrom dplyr filter count group_by summarise left_join arrange slice pull
#' @noRd
.pick_global_rep <- function(term_set, df) {
  cand <- df %>% dplyr::filter(ID %in% term_set)
  
  # 1) Frequency across species
  freq <- cand %>% 
    dplyr::count(ID, Species) %>% 
    dplyr::count(ID, name = "sp_freq")
  
  # 2) Best p.adjust (statistical significance)
  best <- cand %>% 
    dplyr::group_by(ID) %>% 
    dplyr::summarise(best_p = min(p.adjust, na.rm = TRUE), .groups = "drop")
  
  # 3) Selection by hierarchy
  dplyr::left_join(freq, best, by = "ID") %>%
    dplyr::arrange(dplyr::desc(sp_freq), best_p, ID) %>%
    dplyr::slice(1) %>%
    dplyr::pull(ID)
}

#' Select representative GO term within a semantic cluster (no p.adjust)
#'
#' An alternative to \code{.pick_global_rep} used when statistical significance 
#' data is unavailable or not required.
#'
#' @param term_set A character vector of GO IDs.
#' @param df A data frame containing results (must include `ID` and `Species`).
#'
#' @details 
#' Selection is based solely on the number of species where the term is found, 
#' with alphanumeric ID as a tie-breaker.
#'
#' @return A single character string (GO ID).
#'
#' @export
#' @noRd
.pick_global_rep_wo_padjust <- function(term_set, df) {
  cand <- df %>% dplyr::filter(ID %in% term_set)
  
  # Selection by frequency and alphanumeric ID only
  cand %>%
    dplyr::count(ID, Species) %>%
    dplyr::count(ID, name = "sp_freq") %>%
    dplyr::arrange(dplyr::desc(sp_freq), ID) %>%
    dplyr::slice(1) %>%
    dplyr::pull(ID)
}

#' Build a global GO-term representative mapping via Wang similarity
#'
#' Clusters GO terms across multiple species using semantic similarity and 
#' maps every term to a cluster "representative" to harmonize results.
#'
#' @param df_all Data frame containing the combined enrichment results from all species.
#' @param semData A \code{GOSemSim} object (created via \code{godata()}) containing 
#' the IC data and ontology mapping.
#' @param cutoff Numeric; the Wang similarity threshold (0 to 1) for grouping terms. 
#' Higher values result in more granular clusters (default: 0.7).
#' @param without_padjust Logical; if TRUE, forces the selection to ignore 
#' significance values even if present.
#'
#' @details 
#' This function automates the reduction of redundant GO terms:
#' \enumerate{
#'   \item It computes a pairwise similarity matrix using \bold{Wang's method}, 
#'   which is based on the topology of the GO graph.
#'   \item It treats the similarity matrix as an adjacency matrix to find 
#'   \bold{connected components} (clusters) using \code{igraph}.
#'   \item For each cluster, it calls the representative selection helpers to 
#'   pick the best ID to represent the group.
#' }
#'
#' @return A tibble with two columns: `ID` (original term) and `ID_rep` 
#' (the assigned global representative).
#'
#' @importFrom GOSemSim termSim
#' @importFrom igraph graph_from_adjacency_matrix components
#' @importFrom tibble tibble
#' @noRd
.build_global_mapping <- function(df_all, semData, cutoff = 0.7, without_padjust = FALSE) {
  
  # 1) Extract unique valid GO terms
  terms <- df_all %>%
    dplyr::filter(grepl("^GO:\\d{7}$", ID)) %>%
    dplyr::distinct(ID) %>%
    dplyr::pull(ID)
  
  if (length(terms) <= 1) {
    return(tibble::tibble(ID = terms, ID_rep = terms))
  }
  
  # 2) Semantic Similarity Matrix (Wang method)
  sim <- suppressWarnings(GOSemSim::termSim(terms, terms, semData = semData, method = "Wang"))
  sim[is.na(sim)] <- 0
  
  # 3) Clustering via graph components
  g <- igraph::graph_from_adjacency_matrix(sim >= cutoff, mode = "undirected", diag = FALSE)
  comps <- igraph::components(g)$membership
  groups <- split(names(comps), comps)
  
  # 4) Representative selection
  use_wo_padjust <- isTRUE(without_padjust)
  if (!use_wo_padjust && !("p.adjust" %in% names(df_all))) {
    warning("`p.adjust` column not found; using frequency selection.", call. = FALSE)
    use_wo_padjust <- TRUE
  }
  
  rep_fun <- if (use_wo_padjust) .pick_global_rep_wo_padjust else .pick_global_rep
  reps <- vapply(groups, rep_fun, character(1), df = df_all)
  
  # 5) Build final mapping table
  tibble::tibble(
    ID     = unlist(groups, use.names = FALSE),
    ID_rep = rep(unname(reps), times = lengths(groups))
  )
}

#' Apply global GO-term mapping
#'
#' Transforms an enrichment data frame by either relabeling GO terms or collapsing 
#' redundant rows based on a pre-computed semantic mapping.
#'
#' @param df_all Data frame with GO enrichment results. Must contain at least 
#' `SpeciesKey`, `Cluster`, `ID`, and `Description`.
#' @param term2rep A mapping tibble (usually generated by \code{.build_global_mapping}) 
#' with columns `ID` and `ID_rep`.
#' @param mode Character; either \code{"relabel"} to keep all rows but add the 
#' representative term (`ID_rep`), or \code{"collapse_within_cluster"} to return 
#' only unique representative terms per group.
#' @param columns_of_interest Character vector of columns to retain when using 
#' the collapse mode (default: `SpeciesKey`, `Cluster`, `ID`, `Description`).
#'
#' @details 
#' \itemize{
#'   \item \bold{relabel:} Performs a left join with the mapping table and adds 
#'   a new column (`ID_rep`) indicating the global representative term. Original 
#'   rows are preserved.
#'   \item \bold{collapse_within_cluster:} Replaces each GO term ID and description 
#'   with its representative equivalent (`ID_rep`), then removes duplicated rows 
#'   within each cluster. The description is reassigned via a join with the original 
#'   ID–Description pairs.
#' }
#'
#' @note 
#' This implementation replaces columns using positional indexing 
#' (via \code{match()}), which assumes stable column names and ordering. 
#' Changes in the input structure may affect the behavior.
#'
#' @return A processed data frame with harmonized GO term identifiers and descriptions.
#'
#' @export
#' @importFrom dplyr left_join mutate select distinct coalesce all_of
#' @noRd
.apply_global_mapping <- function(df_all, term2rep, 
                                  mode = c("relabel", "collapse_within_cluster"), 
                                  columns_of_interest = c("SpeciesKey", "Cluster", "ID", "Description")) {
  
  mode <- match.arg(mode)
  
  # 1) Initial relabeling
  out <- df_all %>%
    dplyr::left_join(term2rep, by = "ID") %>%
    dplyr::mutate(ID_rep = dplyr::coalesce(ID_rep, ID))
  
  if (mode == "relabel") return(out)
  
  # 2) Collapse redundant terms per cluster
  # Map canonical descriptions
  df_subset <- df_all %>%
    dplyr::select(ID, Description) %>%
    dplyr::distinct()
  
  out2 <- out %>%
    dplyr::left_join(df_subset, by = c("ID_rep" = "ID")) %>%
    
    # Replace Description with the representative term description
    dplyr::select(
      1:(match("Description.x", names(.)) - 1),
      Description = Description.y,
      (match("Description.x", names(.)) + 1):(ncol(.))
    ) %>%
    
    # Replace ID with the representative GO ID
    dplyr::select(
      1:(match("ID", names(.)) - 1),
      ID = ID_rep,
      (match("ID", names(.)) + 1):(ncol(.))
    ) %>%
    
    # Keep only requested columns
    dplyr::select(dplyr::all_of(columns_of_interest)) %>%
    dplyr::distinct()
  
  return(out2)
}


# ─────────────────────────────────────────────────────────────────────────────
# 3) miRNAs accumulation functions
# ─────────────────────────────────────────────────────────────────────────────

#' Test whether "general" miRNAs are simply more accumulated
#'
#' This function parses per-library GFF3 outputs, aggregates miRNA family
#' abundances to species and global levels, joins them with a precomputed
#' miRNA generality classification table, performs non-parametric tests across
#' functional groups, and returns the main tables, statistical results, and the
#' final abundance boxplot.
#'
#' @param base_dir Base folder containing per-species/per-project GFF3 files.
#' @param df_groups Data frame with miRNA family classification and indices.
#'   Expected columns: `miRNAs`, `Cluster`, `Index_sp`, and `Index_st`.
#' @param output_dir Output directory where tables and plots will be saved.
#' @param output_prefix Optional prefix added to output file names.
#' @param use_relative Logical; if `TRUE`, applies within-library normalization
#'   as `Norm / sum(Norm)`. If `FALSE`, uses raw `Norm` values.
#' @param min_valid_rows Minimum number of parsed rows required to continue
#'   (default: `1`).
#' @param gff_pattern Regular expression used to identify GFF3 files
#'   (default: `"\\.gff3$"`).
#' @param cluster_colors Character vector with three colors used for the
#'   functional groups.
#'
#' @return A list with three elements:
#' \describe{
#'   \item{Tables}{List of data frames:
#'     \itemize{
#'       \item `fam_per_lib`
#'       \item `fam_mean_by_species`
#'       \item `fam_mean_global`
#'       \item `fam_mean_global_active`
#'     }}
#'   \item{Tests}{List with statistical test results:
#'     \itemize{
#'       \item `kruskal`
#'       \item `wilcox`
#'     }}
#'   \item{Plots}{List with one ggplot object:
#'     \itemize{
#'       \item `boxplot_groups`
#'     }}
#' }
#'
#' @export
summarize_generality_vs_abundance <- function(
    base_dir,
    df_groups,
    output_dir,
    output_prefix = "",
    use_relative = FALSE,
    min_valid_rows = 1,
    gff_pattern = "\\.gff3$",
    cluster_colors = c("#56b5bc", "#e082b5", "#af82e0")
) {

  stopifnot(dir.exists(base_dir))
  req_cols <- c("miRNAs", "Cluster", "Index_sp", "Index_st")
  if (!all(req_cols %in% names(df_groups))) {
    stop("`df_groups` must contain columns: ", paste(req_cols, collapse = ", "))
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Locate and parse GFF3 files
  # ───────────────────────────────────────────────────────────────────────────
  
  gff_files <- list.files(base_dir, pattern = gff_pattern,
                          recursive = TRUE, full.names = TRUE)
  if (length(gff_files) == 0) {
    stop("No GFF3 files found under: ", base_dir)
  }
  
  tbl_raw <- purrr::map_dfr(gff_files, read_one_gff, include_extras = FALSE)
  if (nrow(tbl_raw) < min_valid_rows) {
    stop("Parsed data has too few rows (", nrow(tbl_raw), "). Check attribute patterns.")
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Normalize and aggregate miRNA family abundance
  # ───────────────────────────────────────────────────────────────────────────
  
  # 2.1) Optional within-library normalization
  # ───────────────────────────────────────────────────────────────────────────
  
  if (use_relative) {
    tbl_raw <- tbl_raw %>%
      group_by(species, project, library_id) %>%
      mutate(Norm_rel = Norm / sum(Norm)) %>%
      ungroup()
  }
  
  value_col <- if (use_relative) "Norm_rel" else "Norm"
  
  # 2.2) Aggregate isoforms per family and library
  # ───────────────────────────────────────────────────────────────────────────
  
  fam_per_lib <- tbl_raw %>%
    group_by(species, project, library_id, miRNA_fam) %>%
    summarise(Norm_sum = sum(.data[[value_col]]), .groups = "drop")
  
  # 2.3) Compute species-level and global abundance means
  # ───────────────────────────────────────────────────────────────────────────
  
  fam_mean_by_species <- fam_per_lib %>%
    group_by(miRNA_fam, species) %>%
    summarise(mean_RPM_species = mean(Norm_sum, na.rm = TRUE), .groups = "drop")
  
  fam_mean_global <- fam_mean_by_species %>%
    group_by(miRNA_fam) %>%
    summarise(mean_RPM_global = mean(mean_RPM_species, na.rm = TRUE), .groups = "drop")
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Join functional groups and define active miRNA families
  # ───────────────────────────────────────────────────────────────────────────
  
  df_groups2 <- df_groups %>%
    mutate(
      Index_sp = pmax(Index_sp, 0),
      Index_st = pmax(Index_st, 0),
      G = sqrt(Index_sp * Index_st)
    )
  active_fams <- df_groups2 %>% filter(G > 0) %>% pull(miRNAs)
  fam_mean_global_active <- fam_mean_global %>%
    filter(miRNA_fam %in% active_fams) %>%
    left_join(dplyr::select(df_groups2, miRNAs, Cluster, Index_sp, Index_st, G),
              by = c("miRNA_fam" = "miRNAs")) %>%
    mutate(log_RPM = log10(mean_RPM_global + 1),
           Cluster = as.factor(Cluster))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Statistical tests across functional groups
  # ───────────────────────────────────────────────────────────────────────────
  
  # 4.1) Global Kruskal-Wallis test
  # ───────────────────────────────────────────────────────────────────────────
  
  kruskal_results <- ggpubr::compare_means(
    log_RPM ~ Cluster, 
    data = fam_mean_global_active,
    method = "kruskal.test"
  )
  
  # 4.2) Pairwise Wilcoxon tests
  # ───────────────────────────────────────────────────────────────────────────
  
  wilcox_results <- fam_mean_global_active %>% wilcox_test(log_RPM ~ Cluster, p.adjust.method = "bonferroni")
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Build abundance boxplot
  # ───────────────────────────────────────────────────────────────────────────
  
  # 5.1) Define fill and border colors
  # ───────────────────────────────────────────────────────────────────────────
  
  col_fill <- cluster_colors
  col_edge <- darken(cluster_colors, amount = 0.4)
  
  # 5.2) Create boxplot with jitter, violin, boxplot, and statistics
  # ───────────────────────────────────────────────────────────────────────────
  
  boxplot_groups <- ggplot(fam_mean_global_active, aes(x = Cluster, y = log_RPM, fill = Cluster, color = Cluster)) +
    
    geom_jitter(
      shape = 21, 
      size = 2, 
      alpha = 0.3,
      width = 0.2,
      color = "white",
      stroke = 0.3
    ) +
    
    geom_violin(alpha = 0.15, color = NA, trim = TRUE) +
    
    geom_boxplot(
      width = 0.5, 
      alpha = 0.7, 
      linewidth = 0.8, 
      outlier.shape = NA,
    ) +
    stat_compare_means(
      method = "wilcox.test",
      label  = "p.signif",
      comparisons = list(c("1","2"), c("1","3"), c("2","3")),
      step.increase = 0.12,
      size = 5,
      color = "grey30"
    ) +
    
    scale_fill_manual(values = col_fill) +
    scale_color_manual(values = col_edge) +
    
    labs(
      x = "Functional group (Cluster)",
      y = expression(log[10]*"(Global mean abundance, RPM)"),
    ) +
    
    theme_bw(base_size = 18) +
    theme(
      aspect.ratio = 1,
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.7),
      
      panel.grid.major = element_line(color = "grey90", linewidth = 0.35),
      panel.grid.minor = element_line(color = "grey96", linewidth = 0.20),
      
      axis.title       = element_text(size = 20),
      axis.text        = element_text(size = 16, color = "black"),
      axis.ticks       = element_line(color = "black", linewidth = 0.6),
      
      legend.title     = element_blank(),
      legend.text      = element_text(size = 18),
      legend.position  = "top",
      
    )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Save output tables and plots
  # ───────────────────────────────────────────────────────────────────────────
  
  # 6.1) Save tables
  # ───────────────────────────────────────────────────────────────────────────
  
  if (!dir.exists(paste0(output_dir, "/01-Files/"))) { dir.create(paste0(output_dir, "/01-Files/"), recursive = TRUE) }
  write.table(fam_per_lib, file = paste0(output_dir, "/01-Files/", output_prefix, "Fam_per_lib.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(fam_mean_by_species, file = paste0(output_dir, "/01-Files/", output_prefix, "Fam_mean_by_species.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(fam_mean_global, file = paste0(output_dir, "/01-Files/", output_prefix, "Fam_mean_global.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(fam_mean_global_active, file = paste0(output_dir, "/01-Files/", output_prefix, "Fam_mean_global_active.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  
  # 6.2) Save plot
  # ───────────────────────────────────────────────────────────────────────────
  
  if (!dir.exists(paste0(output_dir, "/02-Plots/"))) { dir.create(paste0(output_dir, "/02-Plots/"), recursive = TRUE) }
  ggsave(
    filename = paste0(output_dir, "/02-Plots/", output_prefix, "miRNAs_accumulation.pdf"), 
    plot = boxplot_groups,
    device = "pdf",
    width = 8,
    height = 8,
    units = "in",
    dpi = 300
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 7) Return output
  # ───────────────────────────────────────────────────────────────────────────
  
  return(list(
    Tables = list(
      fam_per_lib = fam_per_lib,
      fam_mean_by_species = fam_mean_by_species,
      fam_mean_global = fam_mean_global,
      fam_mean_global_active = fam_mean_global_active
    ),
    Tests = list(
      kruskal = kruskal_results,
      wilcox = wilcox_results
    ),
    Plots  = list(
      boxplot_groups = boxplot_groups
    )
  ))
}


#' Test association between miRNA generality and abundance
#'
#' This function evaluates whether the miRNA generality index (`G`) is associated
#' with global miRNA-family abundance (`log_RPM`). It performs normality
#' diagnostics, estimates Kendall rank correlation as the primary association
#' test, fits a descriptive linear model, and generates a scatter plot with
#' linear and LOESS trends.
#'
#' @param df_generality_abundance Data frame with active miRNA families. Expected
#'   columns include `G`, `Cluster`, and either `log_RPM` or `mean_RPM_global`.
#' @param output_dir Output directory where the plot will be saved.
#' @param output_prefix Optional prefix added to the output plot file name.
#' @param cluster_colors Character vector with colors used for the cluster groups.
#' @param print_report Logical; if `TRUE`, prints a console summary of diagnostics
#'   and association tests.
#'
#' @return A list with three elements:
#' \describe{
#'   \item{Tables}{List with the processed input table.}
#'   \item{Tests}{List with Shapiro-Wilk diagnostics, Kendall correlation, linear
#'   model, and tie proportions.}
#'   \item{Plots}{List with one ggplot object: `G_vs_RPM`.}
#' }
#'
#' @export
test_generality_abundance_correlation <- function(
    df_generality_abundance,
    output_dir,
    output_prefix = "",
    cluster_colors = c("#56b5bc", "#e082b5", "#af82e0"),
    print_report = TRUE
) {

  # ───────────────────────────────────────────────────────────────────────────
  # 1) Check and prepare input table
  # ───────────────────────────────────────────────────────────────────────────
  
  if (!"G" %in% names(df_generality_abundance)) {
    stop("Missing required column 'G' in df_generality_abundance.")
  }
  
  if (!"Cluster" %in% names(df_generality_abundance)) {
    stop("Missing required column 'Cluster' in df_generality_abundance.")
  }
  
  if (!"log_RPM" %in% names(df_generality_abundance)) {
    if (!"mean_RPM_global" %in% names(df_generality_abundance)) {
      stop("Missing both 'log_RPM' and 'mean_RPM_global' in df_generality_abundance.")
    }
    df_generality_abundance <- df_generality_abundance %>%
      mutate(log_RPM = log10(mean_RPM_global + 1))
  }
  
  df_generality_abundance <- df_generality_abundance %>%
    filter(is.finite(log_RPM), is.finite(G))
  
  if (nrow(df_generality_abundance) < 3) {
    stop("Too few complete cases for the analysis.")
  }
  
  x <- df_generality_abundance$log_RPM
  y <- df_generality_abundance$G
  n <- length(x)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Diagnostic helper functions
  # ───────────────────────────────────────────────────────────────────────────
  
  # 2.1) Shapiro-Wilk normality test
  # ───────────────────────────────────────────────────────────────────────────
  
  run_shapiro <- function(v) {
    if (length(v) >= 3 && length(v) <= 5000) {
      shapiro.test(v)$p.value
    } else if (length(v) > 5000) {
      set.seed(123)
      shapiro.test(sample(v, 5000))$p.value
    } else {
      NA_real_
    }
  }
  
  # 2.2) Tie proportion
  # ───────────────────────────────────────────────────────────────────────────
  
  prop_ties <- function(v) 1 - (dplyr::n_distinct(v) / length(v))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Run diagnostics
  # ───────────────────────────────────────────────────────────────────────────
  
  p_shap_x <- run_shapiro(x)
  p_shap_y <- run_shapiro(y)
  
  ties_x <- prop_ties(x)
  ties_y <- prop_ties(y)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Association tests and descriptive model
  # ───────────────────────────────────────────────────────────────────────────
  
  kend <- suppressWarnings(cor.test(x, y, method = "kendall", exact = FALSE))
  
  fit    <- lm(G ~ log_RPM, data = df_generality_abundance)
  sumfit <- summary(fit)
  r2     <- sumfit$r.squared
  
  p_shap_resid <- run_shapiro(residuals(fit))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Console report
  # ───────────────────────────────────────────────────────────────────────────
  
  if (isTRUE(print_report)) {
    cat("\n==================== DATA SUMMARY ====================\n")
    cat(sprintf("n = %d\n", n))
    cat(sprintf("Ties (log_RPM): %.1f%% | Ties (G): %.1f%%\n", 100 * ties_x, 100 * ties_y))
    
    cat("\n==================== NORMALITY (Shapiro) ====================\n")
    cat(sprintf("log_RPM: p = %s\n", ifelse(is.na(p_shap_x), "NA (n out of range)", format(p_shap_x, digits = 3))))
    cat(sprintf("G      : p = %s\n", ifelse(is.na(p_shap_y), "NA (n out of range)", format(p_shap_y, digits = 3))))
    cat(sprintf("Residuals (lm): p = %s\n", ifelse(is.na(p_shap_resid), "NA (n out of range)", format(p_shap_resid, digits = 3))))
    
    cat("\n==================== KENDALL CORRELATION (PRIMARY) ====================\n")
    cat(sprintf("Kendall tau = %.3f, p = %.4g\n", kend$estimate, kend$p.value))
    
    cat("\n==================== LINEAR MODEL (DESCRIPTIVE) ====================\n")
    cat("Model: G ~ log_RPM\n")
    cat(sprintf("Slope (beta_log_RPM): %.4f\n", coef(fit)["log_RPM"]))
    cat(sprintf("p-value (beta_log_RPM): %.4g\n", sumfit$coefficients["log_RPM", "Pr(>|t|)"]))
    cat(sprintf("R^2: %.4f (adjusted: %.4f)\n", sumfit$r.squared, sumfit$adj.r.squared))
    
    cat("\n==================== NOTES ====================\n")
    cat("* Kendall τ is the primary association measure here (robust to ties and non-normality).\n")
    cat("* The linear model is descriptive; interpret cautiously if residuals are non-normal.\n")
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Build correlation plot
  # ───────────────────────────────────────────────────────────────────────────
  
  lab_stats <- glue(
    "Kendall τ = {round(kend$estimate, 3)} (p = {format(kend$p.value, digits = 3)})\n",
    "R² (lm) = {round(r2, 3)}\n",
    "Shapiro: x = {ifelse(is.na(p_shap_x), 'NA', format(p_shap_x, digits = 3))} | ",
    "y = {ifelse(is.na(p_shap_y), 'NA', format(p_shap_y, digits = 3))}"
  )
  
  p_G_vs_RPM <- ggplot(
    df_generality_abundance,
    aes(x = log_RPM, y = G, color = as.factor(Cluster))
  ) +
    geom_point(alpha = 0.80) +
    geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 1) +
    geom_smooth(method = "loess", se = TRUE, color = "darkgray", linetype = 2, linewidth = 1) +
    annotate("label", x = Inf, y = Inf, label = lab_stats,
             hjust = 1.02, vjust = 1.02, size = 3.5) +
    scale_color_manual(values = cluster_colors) +
    theme_few() +
    labs(
      title    = "Generality (G) vs abundance (log_RPM) across miRNA families",
      subtitle = "Primary association: Kendall τ | Black: lm | Gray dashed: loess",
      x        = "Abundance (log10 RPM + 1)",
      y        = "Generality index (G)",
      color    = "Cluster"
    )
  
  print(p_G_vs_RPM)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 7) Save plot
  # ───────────────────────────────────────────────────────────────────────────
  
  if (!dir.exists(paste0(output_dir, "/02-Plots/"))) {
    dir.create(paste0(output_dir, "/02-Plots/"), recursive = TRUE)
  }
  
  ggsave(
    filename = paste0(output_dir, "/02-Plots/", output_prefix, "miRNAs_generality_abundance_correlation.pdf"), 
    plot = p_G_vs_RPM,
    device = "pdf",
    width = 16,
    height = 8,
    units = "in",
    dpi = 300
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 8) Return output
  # ───────────────────────────────────────────────────────────────────────────
  
  return(list(
    Tables = list(
      df_generality_abundance = df_generality_abundance
    ),
    Tests = list(
      shapiro = list(
        log_RPM = p_shap_x,
        G = p_shap_y,
        residuals_lm = p_shap_resid
      ),
      ties = list(
        log_RPM = ties_x,
        G = ties_y
      ),
      kendall = kend,
      linear_model = fit,
      linear_model_summary = sumfit
    ),
    Plots = list(
      G_vs_RPM = p_G_vs_RPM
    )
  ))
}


# ───────────────────────────────────────────────────────────────────────────
# 2) UpsetPlot functions
# ───────────────────────────────────────────────────────────────────────────


#' Generate an UpSet plot for miRNA presence/absence patterns
#'
#' This function builds an UpSet plot from a binary miRNA presence/absence matrix.
#' It groups columns according to metadata, identifies miRNA intersection patterns
#' across sets, colors intersections according to miRNA generality classes
#' (General, Intermediate, Specific), optionally applies color gradients, and saves
#' the final UpSet plot.
#'
#' @param mat Binary presence/absence matrix with miRNAs as rows and samples/sets as columns.
#' @param col_split Metadata column used to split the matrix into UpSet sets.
#' @param metadata Data frame containing sample/set metadata.
#' @param miRNA_class_list_table Data frame with miRNA classification information.
#'   Expected columns include `miRNAs`, `Classification`, and `Index_generality`.
#' @param path_out_upset Output file path for the UpSet plot.
#' @param color_cluster Character vector with colors for miRNA classes.
#' @param auxiliary Logical; if `TRUE`, generates auxiliary plots when `col_split == "Species"`.
#' @param row_groups Optional metadata column used to add grouped background stripes.
#' @param row_order Optional vector defining the order of sets in the UpSet plot.
#' @param w Plot width in inches.
#' @param h Plot height in inches.
#' @param gradient Logical; if `TRUE`, applies color gradients within each miRNA class.
#' @param color_group Logical; currently retained for compatibility.
#'
#' @return A data frame summarizing UpSet intersection patterns, including the
#'   number of miRNAs, conditions, and miRNAs associated with each pattern.
#'
#' @export
miRNAs_upset <- function(mat, col_split, metadata, miRNA_class_list_table, path_out_upset, color_cluster = c("#af82e0", "#e082b5", "#56b5bc"), auxiliary = FALSE, row_groups = NULL, row_order=NULL, w=22, h=12, gradient=TRUE, color_group = FALSE){
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Create miRNAs vs sets presence/absence matrix
  # ───────────────────────────────────────────────────────────────────────────
  
  # Prepare  matrix
  mat_ini <- as.matrix(mat, stringsAsFactors =FALSE)
  matrix_upset <- matrix(as.numeric(mat_ini),
                         ncol = ncol(mat_ini))
  colnames(matrix_upset) <- colnames(mat)
  rownames(matrix_upset) <- rownames(mat)
  
  # Create submatrix_list
  submatrix_list <- split_matrix(matrix_upset, col_split, metadata)
  
  # miRNAs that appear at least once in each group
  present_miRNAs_list <-  lapply(submatrix_list, function(matrix) rownames(matrix)[apply(matrix, 1, function(row) any(row == 1))])
  
  # Get the list of all unique elements
  present_miRNAs_list_elements <- unique(unlist(present_miRNAs_list))
  
  # Create the dataframe filled with zeros
  df <- data.frame(matrix(0, ncol = length(present_miRNAs_list), nrow = length(present_miRNAs_list_elements)))
  colnames(df) <- names(present_miRNAs_list)
  rownames(df) <- present_miRNAs_list_elements
  
  # Update the dataframe with ones where needed
  for (col in names(present_miRNAs_list)) {
    indices <- match(present_miRNAs_list[[col]], rownames(df))
    df[indices, col] <- 1
  }
  
  suma_filas <- rowSums(df)
  
  # Get the maximum row-sum value
  maximo <- max(suma_filas) # CHECK WHAT THIS IS USED FOR
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Assign colors to miRNA intersection groups
  # ───────────────────────────────────────────────────────────────────────────
  
  # 2.1) Merge miRNA patterns with classification table
  # ───────────────────────────────────────────────────────────────────────────
  
  # Merge df and clusters table
  miRNA_class_list_table_cluster <- data.frame(miRNA_class_list_table[,c('Classification', 'Index_generality')])
  rownames(miRNA_class_list_table_cluster) <- miRNA_class_list_table$miRNAs
  df_colors_pre =  merge(df, miRNA_class_list_table_cluster, by = "row.names")
  
  # Assign a ranking to each miRNA according to its generality within the cluster (for defining the colors).
  df_colors <- df_colors_pre %>% 
    group_by_all
  
  # Iterate through dataframe rows
  colors <- character(nrow(df_colors))
  for (i in 1:nrow(df_colors)) {
    # Assign the corresponding color based on the value in the "clusters" column
    if (df_colors$Classification[i] == 'Specific' ) {
      colors[i] <- color_cluster[3]
    } else if (df_colors$Classification[i] == 'Intermediate') {
      colors[i] <- color_cluster[2]
    } else if (df_colors$Classification[i] == 'General') {
      colors[i] <- color_cluster[1]
    }
  }
  
  # Remove Classification and Index_generality columns
  df_colors <- df_colors[, !colnames(df_colors) %in% c("Classification", "Index_generality")]
  
  # Create a list with the column names that contain a one
  rows_list <- list()
  for (i in 1:nrow(df_colors)) {
    # Filter columns that have a one in the current row
    ones <- colnames(df_colors)[df_colors[i, 1:ncol(df_colors)] == 1] # e.g Glycine max
    # Assign a color with transparency based on position
    color <- paste0(colors[i], "_", i, sep="") # e.g. "#5FA4C6_1"
    # Add the vector of column names to the list
    rows_list[[color]] <- ones
  }
  
  # 2.2) Detect color discrepancies within identical intersection groups
  # ───────────────────────────────────────────────────────────────────────────
  
  # The case may arise where there is a group of miRNAs with members from
  # different clusters. In those cases, the color of the group will be gray
  color_cluster_discrepancies <- "#6B6B6B"
  
  # Get the index of elements in the list that are duplicated (miRNAs with the
  # same combination of sets).
  indices <- sapply(unique(rows_list), function(x) which(sapply(rows_list, function(y) identical(x, y))))
  
  # Change to gray the colors of those groups that have members that are not from the same cluster.
  discrepancies = FALSE
  for (group in indices) {
    colors <- unique(sapply(names(group), function(x) unlist(strsplit(x, "_"))[1]))
    if (length(colors) > 1) {
      for (element in names(group)) {
        new_name <- gsub("#[[:alnum:]]+_", paste0(color_cluster_discrepancies, "_"), element)
        rows_list[[new_name]] <- rows_list[[element]]
        rows_list[[element]] <- NULL
        discrepancies = TRUE
      }
    }
  }
  
  # 2.3) Add a color gradient within each cluster
  # ───────────────────────────────────────────────────────────────────────────
  
  # If you wish to apply a color gradient based on the number of intersections the group has...
  if (gradient == TRUE && discrepancies == FALSE)  {
    
    color_num_of_possible_intersections <- list()
    
    # Iterate through each element of the list
    for (color_id in names(rows_list)) {
      # Extract the color and the element index
      color <- strsplit(color_id, "_")[[1]][1]
      
      # Compute the length of the vector
      length_of_vec <- length(rows_list[[color_id]])
      
      # Add the length to the corresponding vector
      if (is.null(color_num_of_possible_intersections[[color]])) {
        color_num_of_possible_intersections[[color]] <- c(length_of_vec)
      } else {
        color_num_of_possible_intersections[[color]] <- c(color_num_of_possible_intersections[[color]], length_of_vec)
      }
      
      # Unique
      color_num_of_possible_intersections[[color]] <- unique(color_num_of_possible_intersections[[color]])
    }
    
    # Sort the intersection length vectors
    color_num_of_possible_intersections_sorted <- lapply(color_num_of_possible_intersections, sort, decreasing = TRUE)
    
    # Create a color gradient for each color
    color_gradient_list <- list()
    # Iterate through elements of the list
    for (color in names(color_num_of_possible_intersections_sorted)){
      # Get the number of possible interactions
      number_of_possible_intersecction = length(color_num_of_possible_intersections[[color]])
      
      # Generate a color palette
      color_palette <- colorRampPalette(c(color, "white"))
      color_gradient <- color_palette(number_of_possible_intersecction)
      color_gradient <- c(color, color_gradient[-length(color_gradient)])
      
      # Add the gradient to the new list
      color_gradient_list[[color]] <- color_gradient
    }
    
    # Store the result
    color_gradient_df = data.frame(
      Color = character(0),
      Intersection_length = numeric(0),
      Gradient_color = character(0)
    )
    
    for ( color in names(color_num_of_possible_intersections_sorted)) {
      for ( i in 1:length(color_num_of_possible_intersections_sorted[[color]])) {
        # Create a new row using the information of the lists
        new_row = data.frame(
          Color = color,
          Intersection_length = color_num_of_possible_intersections_sorted[[color]][i],
          Gradient_color = color_gradient_list[[color]][i]
        )
        color_gradient_df <- rbind(color_gradient_df, new_row)
      }
    }
    
    # Iterate through intersections list
    updated_intersections_list <- list()
    for ( color_id in names(rows_list)){
      # Get the color, intersection and intersection_length
      color <- strsplit(color_id, "_")[[1]][1]
      num <- strsplit(color_id, "_")[[1]][2]
      intersection <- rows_list[[color_id]]
      intersection_length <- length(intersection)
      
      # Search color and intersection_length in color_gradient_df to find the gradient color for this intersection
      gradient_color <- subset(color_gradient_df, Color == color & Intersection_length == intersection_length)$Gradient_color
      
      # New color id
      new_color_id <- paste0(gradient_color, "_", num)
      # Add everything to the new intersections list
      updated_intersections_list[[new_color_id]] <- intersection 
      
    }
  } else {
    updated_intersections_list <- rows_list
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Create colored UpSet queries
  # ───────────────────────────────────────────────────────────────────────────
  
  queries_list <- vector("list", length(updated_intersections_list))
  for (i in seq_along(updated_intersections_list)) {
    base_col <- strsplit(names(updated_intersections_list[i]), "_")[[1]][1]
    queries_list[[i]] <- upset_query(
      intersect = updated_intersections_list[[i]],
      fill  = base_col,                         # color
      color = darken(base_col, amount = 0.30),  # border color (a bit darker)
      only_components = "intersections_matrix"
    )
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Sort UpSet rows and create singleton labels
  # ───────────────────────────────────────────────────────────────────────────
  
  # If no predefined order is provided, sort alphabetically
  if (is.null(row_order)) {
    # Sort the df colnames
    row_order_final <- sort(colnames(df))
    
    # If a predefined order is provided, use it.
  } else {
    
    # Split each element of the vector by "/"
    row_vec <- colnames(df)
    
    # Extract only species names from vector 1
    row_names_vec <- sub("/.*", "", row_vec)
    
    # Sort vector 1 according to vector 2 order
    new_order <- order(match(row_names_vec, row_order))
    row_order_final <- colnames(df)[new_order]
  }
  
  # Add miRNA names
  # First, create a list of labels without modifying the original dataframe
  labels <- sapply(split(rownames(df), apply(df, 1, paste, collapse = "")), function(x) {
    if (length(x) > 1) {
      return("")
    } else {
      return(x)
    }
  })
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Build UpSet plot
  # ───────────────────────────────────────────────────────────────────────────
  
  # 5.1) UpSet plot with grouped row stripes
  # ───────────────────────────────────────────────────────────────────────────
  
  if (is.null(row_groups)  != TRUE && is.null(row_order) != TRUE){
    
    # Select the columns of interest depending the type of plot
    metadata_groups <- metadata[, c(col_split, row_groups)]
    
    # Prepare metadata color groups table
    metadata_groups_filt <- metadata_groups[metadata_groups[[col_split]] %in% row_order_final, ]
    metadata_groups_filt <- unique(metadata_groups_filt)
    colnames(metadata_groups_filt) <- c('set', 'clas')
    
    # Assuming that 'row_order' is a vector defining the desired order and 'set' is the column to sort
    metadata_groups_filt <- metadata_groups_filt[order(match(metadata_groups_filt$set, row_order)), ]
    
    ### Generate a vector relating the colors with the groups
    col_clas_v  <- c('white', '#E5E5E5')
    
    # Use as many colors as there are groups.
    colors_v <- rep(col_clas_v, length.out = length(unique(metadata_groups_filt$clas)))
    
    # Colors for groups rows
    color_named_vector <- setNames(colors_v, unique(metadata_groups_filt$clas))
    
    # Plot
    upset_plot <- ComplexUpset::upset(df, intersect = row_order_final, name='', width_ratio=0.1, height_ratio = 3.5,
                                      queries = queries_list, sort_sets=FALSE,
                                      matrix = intersection_matrix(
                                        geom = geom_point(shape = "circle filled", size = 5)
                                      ),
                                      themes=upset_modify_themes(
                                        list('intersections_matrix'=theme(axis.text.y=element_text(size=15))) # change species name text size
                                      ),
                                      stripes=upset_stripes(
                                        geom=geom_segment(linewidth=10),
                                        mapping=aes(color=clas),
                                        colors=color_named_vector,
                                        data=metadata_groups_filt
                                      ),
                                      sort_intersections_by=c('degree', 'cardinality'),
                                      set_sizes = (
                                        upset_set_size() +
                                          geom_text(aes(label = after_stat(count)), hjust = 1.1, stat = "count", size = 5) +
                                          theme(axis.ticks.x = element_line()) +
                                          expand_limits(y = 120)
                                      ),
                                      base_annotations = list(
                                        'Intersection size' = (
                                          intersection_size(
                                            bar_number_threshold = 1,
                                            color = 'grey9',
                                            fill = 'grey80',
                                            text = aes(size = 4) # change size of the numbers above the columns
                                          ) +
                                            geom_text(
                                              mapping = aes(label = labels[apply(df, 1, paste, collapse = "")]), # use generated labels here
                                              position = position_stack(vjust = 25), # Default 17
                                              na.rm = TRUE,
                                              angle = 90,
                                              size = 5 # Default 3
                                            ) +
                                            theme(panel.grid.major = element_blank()) # newly added
                                        )
                                      )
    ) + guides(color = "none")
    
  } else {
    
    # 5.2) UpSet plot without grouped row stripes
    # ─────────────────────────────────────────────────────────────────────────
    
    upset_plot <- ComplexUpset::upset(df, intersect = row_order_final, name='', width_ratio=0.1, height_ratio = 3.5,
                                      queries = queries_list, sort_sets=FALSE,
                                      matrix = intersection_matrix(
                                        geom = geom_point(shape = "circle filled", size = 3)
                                      ),
                                      sort_intersections_by=c('degree', 'cardinality'),
                                      set_sizes = (
                                        upset_set_size()
                                        + geom_text(aes(label=..count..), hjust=1.1, stat='count')
                                        + theme(axis.ticks.x=element_line())
                                        + expand_limits(y=120)
                                      ),
                                      base_annotations = list(
                                        'Intersection size' = (
                                          intersection_size(
                                            bar_number_threshold = 1,
                                            color = 'grey9',
                                            fill = 'grey80'
                                          ) +
                                            geom_text(
                                              mapping = aes(label = labels[apply(df, 1, paste, collapse = "")]), # use generated labels here
                                              position = position_stack(vjust = 25), # Default 17
                                              na.rm = TRUE,
                                              angle = 90,
                                              size = 3
                                            )
                                        )
                                      )
    )
  }
  
  #  Check if 'Species' is present in the vector
  if ("Species" %in% col_split) {
    # Put the species names in italics.
    upset_plot <- upset_plot + theme(axis.text.y = element_text(face="italic"))
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Generate auxiliary species-level plots
  # ───────────────────────────────────────────────────────────────────────────
  
  # Create auxiliary plot
  if (auxiliary == TRUE && col_split == 'Species'){
    
    # Extract directory
    output_dir_path <- dirname(path_out_upset)
    
    # Extract file name without extension
    file_name <- tools::file_path_sans_ext(basename(path_out_upset))
    
    # Create the auxiliary plot
    auxiliary_miRNAs_upset(
      mat_aux = mat,
      metadata = metadata,
      output_file_name = file_name,
      output_dir_path = output_dir_path
    )
    
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 7) Save UpSet plot
  # ───────────────────────────────────────────────────────────────────────────
  
  #ggsave(filename = path_out_upset, plot = upset_plot, width = w, height = h, units = "in", dpi = 700)
  ggsave(filename = path_out_upset, plot = upset_plot, width = w, height = h, units = "in", limitsize = FALSE)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 8) Create pattern table summarizing UpSet intersections
  # ───────────────────────────────────────────────────────────────────────────
  
  pattern_df <- df %>%
    as.data.frame() %>%
    rownames_to_column("miRNA") %>%
    mutate(
      pattern_signature = apply(
        select(., -miRNA),
        1,
        paste0,
        collapse = ""
      ),
      conditions = apply(
        select(., -miRNA),
        1,
        function(x) names(x)[x == 1]
      ),
      n_conditions = lengths(conditions)
    ) %>%
    group_by(pattern_signature, n_conditions) %>%
    summarise(
      n_miRNAs = n(),
      conditions = paste(unique(unlist(conditions)), collapse = "; "),
      miRNAs = paste(miRNA, collapse = "; "),
      .groups = "drop"
    ) %>%
    select(-pattern_signature) %>%
    arrange(desc(n_miRNAs), desc(n_conditions))
  
  return(pattern_df)
}


#' Generate auxiliary plots for species-level UpSet summaries
#'
#' This function creates auxiliary barplots associated with species-level UpSet
#' plots. It summarizes the number of stress events and the number of distinct
#' stress agents associated with each species, adds alternating background colors
#' according to species family, and saves both auxiliary plots.
#'
#' @param mat_aux Binary miRNA presence/absence matrix used to build the UpSet plot.
#' @param metadata Data frame containing species, event, treatment, and family metadata.
#'   Expected columns include `Species_idnum`, `Species`, `Species_family`,
#'   `Treatment_idnum`, and `Id`.
#' @param output_file_name Base output file name used to generate auxiliary plot names.
#' @param output_dir_path Directory where auxiliary plots will be saved.
#'
#' @return Invisibly saves two auxiliary PNG plots:
#' \describe{
#'   \item{events auxiliary plot}{Number of stress events associated with each species.}
#'   \item{stress auxiliary plot}{Number of distinct stress agents associated with each species.}
#' }
#'
#' @export
auxiliary_miRNAs_upset <- function(mat_aux, metadata, output_file_name, output_dir_path){
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Summarize stress events and stress agents per species
  # ───────────────────────────────────────────────────────────────────────────
  
  # 1.1) Count events associated with each species
  # ───────────────────────────────────────────────────────────────────────────
  
  # Count the number of events of each species
  number_of_events_sp <- as.data.frame(
    table(sub("\\..*$", "", colnames(mat_aux))),
    stringsAsFactors = FALSE   # <- important
  )
  colnames(number_of_events_sp) <- c("Species_idnum", "Events_count")
  
  
  # Create a table with the scientific name and the event count
  events_df_pre <-merge(number_of_events_sp, metadata[,c('Species_idnum', 'Species')], by = "Species_idnum", all.x = TRUE)
  events_df_pre <- unique(events_df_pre)
  
  # 1.2) Count stress agents associated with each species
  # ───────────────────────────────────────────────────────────────────────────
  
  # Obtain unique species by removing the 'X' in front of the identifier
  species_ids <- unique(sub("\\..*$", "", colnames(mat_aux)))
  
  # Number of stresses per species dataframe
  num_stresses_per_sp <- data.frame(Species = numeric(), Num_stresses = numeric(), stringsAsFactors = FALSE)
  
  # Iterate through species vector 
  for (id in species_ids) {
    # Get the species name
    species_name <- metadata[metadata$Species_idnum == id,][1,]$Species
    
    # Get the submatrix of the species
    submatrix <- mat_aux[, grep(paste0("^", id, "\\."), colnames(mat_aux)), drop = FALSE]
    
    # Get the number of stresses associated to this species
    number_stress_ids <- length(unique(metadata$Treatment_idnum[ match(colnames(submatrix), metadata$Id) ]))
    
    # Create the new row
    new_row <- data.frame(Species = species_name, Num_stresses = number_stress_ids)
    
    # Add a new row to the dataframe
    num_stresses_per_sp <- rbind(num_stresses_per_sp, new_row)
  }
  
  
  # Order the dataframe using sp_phylo_order vector as reference
  num_stresses_per_sp_sorted <- na.omit(num_stresses_per_sp[match(sp_phylo_order, num_stresses_per_sp$Species),])
  
  # Convert Species column to a factor with levels ordered according to the table
  num_stresses_per_sp_sorted$Species <- factor(num_stresses_per_sp_sorted$Species,
                                               levels = num_stresses_per_sp_sorted$Species)
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Build species-family background color table
  # ───────────────────────────────────────────────────────────────────────────
  
  # Select the columns of interest depending the type of plot
  metadata_groups <- metadata[, c('Species', 'Species_family')]
  
  # Prepare metadata color groups table
  metadata_groups_filt <- metadata_groups[metadata_groups[['Species']] %in% num_stresses_per_sp_sorted$Species, ]
  metadata_groups_filt <- unique(metadata_groups_filt)
  colnames(metadata_groups_filt) <- c('set', 'clas')
  
  # Assuming that 'row_order' is a vector defining the desired order and 'set' is the column to sort
  metadata_groups_filt <- metadata_groups_filt[order(match(metadata_groups_filt$set, num_stresses_per_sp_sorted$Species)), ]
  
  # Create an empty dataframe to include the colors of the background
  metadata_groups_filt_col <- data.frame(Species = character(),
                                         Class = character(), 
                                         Color = character(),
                                         stringsAsFactors = FALSE)
  
  # Add the color column to the dataframe
  col_clas_v  <- c('white', '#CCCCCC')
  
  # Iterate through metadata_groups_filt rows
  for (i in 1:nrow(metadata_groups_filt)){
    
    # Check if it is the first iteration
    if (i == 1){
      
      # Save the family name
      old_class <- metadata_groups_filt[i,]$clas
      
      # Save the first color
      col <- col_clas_v[1]
      
      # Create the new row
      new_row <- data.frame(Species = metadata_groups_filt[i,]$set,
                            Class = metadata_groups_filt[i,]$clas,
                            Color = col)
    }
    
    # The same family
    if (old_class == metadata_groups_filt[i,]$clas){
      
      # Save the family name
      old_class <- metadata_groups_filt[i,]$clas
      
      # Create the new row using the same color as last time.
      new_row <- data.frame(Species = metadata_groups_filt[i,]$set,
                            Class = metadata_groups_filt[i,]$clas,
                            Color = col)
      # Different families
    } else {
      
      # Save the family name
      old_class <- metadata_groups_filt[i,]$clas
      
      # Change the color
      col <- col_clas_v[col_clas_v != col]
      
      # Create the new row
      new_row <- data.frame(Species = metadata_groups_filt[i,]$set,
                            Class = metadata_groups_filt[i,]$clas,
                            Color = col)
    }
    metadata_groups_filt_col <- rbind(metadata_groups_filt_col, new_row)
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Create and save auxiliary plots
  # ───────────────────────────────────────────────────────────────────────────
  
  # 3.1) Create events auxiliary plot
  # ───────────────────────────────────────────────────────────────────────────
  
  # Join the species-stress table and the color-family table
  events_merged_df <- merge(events_df_pre, metadata_groups_filt_col, by = "Species", all.x = TRUE)
  
  # Order the dataframe using sp_phylo_order vector as reference
  events_merged_df_sorted <- na.omit(events_merged_df[match(sp_phylo_order, events_merged_df$Species),])
  
  # Convert Species column to a factor with levels ordered according to the table
  events_merged_df_sorted$Species <- factor(events_merged_df_sorted$Species,
                                            levels = events_merged_df_sorted$Species)
  
  # Compute rectangle coordinates
  events_df <- events_merged_df_sorted %>%
    mutate(xmin = as.numeric(as.factor(Species)) - 0.5,
           xmax = as.numeric(as.factor(Species)) + 0.5,
           ymin = 0,
           ymax = max(events_merged_df_sorted$Events_count) + 7)
  
  # Define unique colors in the Color column
  events_unique_colors <- unique(events_df$Color)
  
  # Assign colors to each unique group in the Color column
  events_color_mapping <- setNames(events_unique_colors, events_unique_colors)
  
  # Create the plot
  events_plot <- ggplot(data = events_df) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Color), alpha = 0.4) +
    geom_bar(data = events_df, aes(x = as.factor(Species), y = Events_count), stat = "identity",
             width = 0.5, position = position_dodge(width = 0.5)) +
    geom_text(aes(x = as.factor(Species), y = Events_count, label = Events_count), hjust = 1.5, size = 6, position = position_dodge(width = 0.5)) + # default size 3
    scale_fill_manual(values = events_color_mapping) +
    coord_flip() +
    scale_y_reverse(limits = c(max(events_merged_df_sorted$Events_count) + 7,0)) +
    theme(panel.background = element_blank(),
          axis.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks.y=element_blank(),
          legend.position = "none") +
    ylab('Number of stress events')
  
  # Save the plot
  events_auxiliary_output_path <- paste0(output_dir_path, '/', output_file_name, '_events_auxiliary.png')
  ggsave(filename = events_auxiliary_output_path, plot = events_plot, width = 3, height = 10, units = "in", dpi = 700) # 1.5
  
  
  # 3.2) Create stress auxiliary plot
  # ───────────────────────────────────────────────────────────────────────────
  
  # Join the species-stress table and the color-family table
  stress_merged_df <- na.omit(merge(num_stresses_per_sp_sorted, metadata_groups_filt_col, by = "Species", all.x = TRUE))
  
  # Order the dataframe using sp_phylo_order vector as reference
  stress_merged_df_sorted <- na.omit(stress_merged_df[match(sp_phylo_order, stress_merged_df$Species),])
  
  # Convert Species column to a factor with levels ordered according to the table
  stress_merged_df_sorted$Species <- factor(stress_merged_df_sorted$Species,
                                            levels = stress_merged_df_sorted$Species)
  
  # Compute rectangle coordinates
  stress_df <- stress_merged_df_sorted %>%
    mutate(xmin = as.numeric(as.factor(Species)) - 0.5,
           xmax = as.numeric(as.factor(Species)) + 0.5,
           ymin = 0,
           ymax = max(events_merged_df_sorted$Events_count) + 7)
  
  # Define unique colors in the Color column
  unique_colors <- unique(stress_df$Color)
  
  # Assign colors to each unique group in the Color column
  color_mapping <- setNames(unique_colors, unique_colors)
  
  # Create the plot
  stress_plot <- ggplot(data = stress_df) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Color), alpha = 0.4) +
    geom_bar(data = stress_df, aes(x = as.factor(Species), y = Num_stresses), stat = "identity",
             width = 0.5, position = position_dodge(width = 0.5)) +
    geom_text(aes(x = as.factor(Species), y = Num_stresses, label = Num_stresses), hjust = 1.5, size = 6, position = position_dodge(width = 0.5)) + # default size 3
    scale_fill_manual(values = color_mapping) +
    coord_flip() +
    scale_y_reverse(limits = c(max(events_merged_df_sorted$Events_count) + 7,0)) +
    theme(panel.background = element_blank(),
          axis.text.y = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks.y= element_blank(),
          legend.position = "none") +
    ylab('Number of stress agents')
  
  # Save the plot
  stress_auxiliary_output_path <- paste0(output_dir_path, '/', output_file_name, '_stress_auxiliary.png')
  ggsave(filename = stress_auxiliary_output_path, plot = stress_plot, width = 3, height = 10, units = "in", dpi = 700)
}


#' Split a matrix into metadata-defined submatrices
#'
#' This function splits a matrix into a list of submatrices using one or more
#' metadata columns as grouping variables. It also renames matrix columns by
#' combining the original column ID with the selected metadata values.
#'
#' @param matrix Input matrix to split. Column names must match values in
#'   `metadata$Id`.
#' @param col_split Character vector with one or more metadata column names used
#'   to define the split groups. For example, `c("Species")` or
#'   `c("Species", "SIA_category")`.
#' @param metadata Data frame containing sample metadata. Must include an `Id`
#'   column matching the column names of `matrix`, plus the columns specified in
#'   `col_split`.
#'
#' @return A named list of submatrices. Each list element corresponds to one
#'   metadata-defined group.
#'
#' @export
split_matrix <- function(matrix, col_split, metadata){
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Prepare matrix
  # ───────────────────────────────────────────────────────────────────────────
  
  # Prepare matrix
  mat <- as.matrix(matrix, stringsAsFactors =FALSE)
  matrix_upset <- matrix(as.numeric(mat),
                         ncol = ncol(mat))
  colnames(matrix_upset) <- colnames(mat)
  rownames(matrix_upset) <- rownames(mat)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Match matrix columns with metadata
  # ───────────────────────────────────────────────────────────────────────────
  
  # Match matrix column IDs with metadata rows
  ids_from_matrix <- colnames(matrix_upset)
  idcs <- match(ids_from_matrix, metadata$Id)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Build new column names and split labels
  # ───────────────────────────────────────────────────────────────────────────
  
  # Create lists for new column names and split labels
  new_col_names_elements_list <- list(id = ids_from_matrix)
  new_split_names_elements_list <- list()
  for (col in col_split) {
    # Elements used to rename matrix columns
    new_col_names_elements_list[[col]] <- metadata[[col]][idcs]
    # Elements used to define split groups
    new_split_names_elements_list[[col]] <- metadata[[col]][idcs]
  }
  
  # Length of the elements list
  length <- length(new_col_names_elements_list[[1]])
  
  # Build new column names and split identifiers
  new_colnames_matrix <- character()
  new_split_names <- character()
  for (i in 1:length) {
    # Combine elements at the same position using "/"
    new_colnames_matrix <- c(new_colnames_matrix, paste(sapply(new_col_names_elements_list, `[`, i), collapse = "/"))
    new_split_names <- c(new_split_names, paste(sapply(new_split_names_elements_list, `[`, i), collapse = "/"))
  }
  colnames(matrix_upset) <- new_colnames_matrix
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Split matrix into submatrices
  # ───────────────────────────────────────────────────────────────────────────
  
  # Create one submatrix per group
  submatrix_list <- lapply(unique(new_split_names), function(id) {
    col_indices <- id == new_split_names 
    return(matrix_upset[, col_indices, drop = FALSE])
  })
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Assign names to submatrix list
  # ───────────────────────────────────────────────────────────────────────────
  
  # Assign names to each submatrix based on metadata grouping
  list_names <- c()
  for (i in 1:length(submatrix_list)) {
    id  <- unique(sub("^[^/]+/", "", colnames(submatrix_list[[i]])))
    list_names <- c(list_names, id)
  }
  names(submatrix_list) <- list_names
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Return output
  # ───────────────────────────────────────────────────────────────────────────
  
  return(submatrix_list)
}



# ───────────────────────────────────────────────────────────────────────────
# 5) Lineage-specificity assessment functions
# ───────────────────────────────────────────────────────────────────────────

#' Expand a slash-separated miRNA string into individual names
#'
#' @param x Character string, potentially containing "/" separators.
#' @return Character vector of trimmed individual miRNA names.
.expand_miRNA <- function(x) trimws(unlist(strsplit(x, "/", fixed = TRUE)))

#' Collapse a character vector into a sorted, semicolon-separated string
#'
#' @param x Character vector of values to format.
#' @return A single string with unique sorted values separated by "; ",
#'   or an empty string if \code{x} is empty.
.fmt <- function(x) if (length(x)) paste(sort(unique(x)), collapse = "; ") else ""

#' Extract the canonical miRNA root name (e.g. "miR156a" -> "miR156")
#'
#' @param s Character string with a full miRNA name.
#' @return Character string with only the numeric root retained.
.clean_mir_name <- function(s) sub("(^miR[0-9]+).*", "\\1", s)

#' Split a matrix into a named list of submatrices by a metadata column
#'
#' @param mat Numeric matrix with sample/event IDs as column names.
#' @param meta_field Character string; name of the column in \code{metadata}
#'   used to define the groups.
#' @param metadata Data frame containing at least columns \code{Id} and
#'   \code{meta_field}.
#' @return Named list of submatrices, one per level of \code{meta_field}.
.split_matrix <- function(mat, meta_field, metadata) {
  ids <- intersect(colnames(mat), metadata$Id)
  mat <- mat[, ids, drop = FALSE]
  md  <- metadata[match(ids, metadata$Id), , drop = FALSE]
  lvls <- unique(md[[meta_field]])
  out <- setNames(vector("list", length(lvls)), lvls)
  for (lv in lvls) {
    cols <- ids[md[[meta_field]] == lv]
    out[[lv]] <- mat[, cols, drop = FALSE]
  }
  out
}

#' Get the set of reactive miRNAs from a (sub)matrix
#'
#' A miRNA is considered reactive if it has at least one non-zero value
#' across all columns of the matrix.
#'
#' @param m Numeric matrix or data frame [miRNA x events].
#' @return Character vector of reactive miRNA names (row names of \code{m}).
.get_reactive_miRNAs <- function(m) {
  if (is.data.frame(m)) m <- as.matrix(m)
  suppressWarnings(storage.mode(m) <- "numeric")
  keep <- rowSums(m != 0, na.rm = TRUE) > 0
  rownames(m)[keep]
}

#' Apply reactive miRNA extraction across a named list of submatrices
#'
#' @param sublist Named list of numeric matrices [miRNA x events].
#' @return Named list of character vectors, one per group, each containing
#'   the reactive miRNA names for that group.
.get_reactive_miRNAs_per_group <- function(sublist) {
  lapply(sublist, .get_reactive_miRNAs)
}

#' Get miRNAs reactive exclusively in one group (not in any other group)
#'
#' @param m_this Numeric matrix for the focal group [miRNA x events].
#' @param sublist_all Named list of all group submatrices, including
#'   \code{m_this}.
#' @return Character vector of miRNA names reactive in \code{m_this} but
#'   absent from all other groups.
.get_specific_present_miRNAs <- function(m_this, sublist_all) {
  mir_this <- .get_reactive_miRNAs(m_this)
  this_name <- names(sublist_all)[sapply(sublist_all, identical, y = m_this)]
  others <- setdiff(names(sublist_all), this_name)
  if (length(others) == 0) return(mir_this)
  mir_others <- unique(unlist(lapply(sublist_all[others], .get_reactive_miRNAs)))
  setdiff(mir_this, mir_others)
}

#' Parse a miRNA database FASTA file into a species–miRNA data frame
#'
#' Reads FASTA headers, extracts species ID and miRNA name, restricts
#' results to the species present in the study, and normalises miRNA names
#' to their canonical root.
#'
#' @param database Character string; path to a mature miRNA FASTA file.
#' @param species_ids Data frame with columns \code{Species_id} and
#'   \code{Species}, used to map IDs to full species names.
#' @return Tibble with columns \code{Species_id}, \code{Species}, and
#'   \code{miRNA} (deduplicated).
.get_miRNA_species_from_db <- function(database, species_ids) {
  lines_db <- readLines(database, warn = FALSE)
  headers_db <- lines_db[startsWith(lines_db, ">")]
  split_headers <- strsplit(headers_db, "[> -]+")
  df_valid <- do.call(rbind, lapply(split_headers, function(x) {
    if (length(x) >= 3 && grepl("[0-9]", x[3])) {
      data.frame(
        Species_id = x[2],
        miRNA      = x[3],
        stringsAsFactors = FALSE
      )
    } else NULL
  }))
  df_valid <- as_tibble(df_valid)
  df_valid$Species <- species_ids$Species[match(df_valid$Species_id, species_ids$Species_id)]
  df_valid <- tidyr::drop_na(df_valid, Species)
  df_valid <- df_valid[, c("Species_id", "Species", "miRNA")]
  df_valid$miRNA <- sub("(^miR[0-9]+).*", "\\1", df_valid$miRNA)
  unique(df_valid)
}

#' Add a Species_family column to a species–miRNA data frame
#'
#' @param df Data frame with at least a \code{Species} column.
#' @param fam_map Data frame with columns \code{Species} and
#'   \code{Species_family}, used as the lookup table.
#' @return \code{df} with an additional \code{Species_family} column.
.add_family <- function(df, fam_map) {
  df$Species_family <- fam_map$Species_family[match(df$Species, fam_map$Species)]
  df
}

#' Get the species and families where a miRNA is present in one database
#'
#' @param db_df Data frame with columns \code{miRNA}, \code{Species}, and
#'   \code{Species_family}, as returned by \code{.get_miRNA_species_from_db}.
#' @param mirna_clean Character string; canonical miRNA root name to look up.
#' @return Named list with two character vectors: \code{species} and
#'   \code{families}.
.presence_by_species <- function(db_df, mirna_clean) {
  sub <- db_df[db_df$miRNA == mirna_clean, c("Species","Species_family"), drop = FALSE]
  if (!nrow(sub)) return(list(species=character(0), families=character(0)))
  list(
    species  = sort(unique(sub$Species)),
    families = sort(unique(sub$Species_family))
  )
}

#' Get the species where a miRNA is present across all three databases
#'
#' Queries miRBase, PmiREN, and sRNAanno and returns per-database and
#' combined species vectors.
#'
#' @param mirna_clean Character string; canonical miRNA root name.
#' @param mirbase_df Data frame for miRBase, as returned by
#'   \code{.get_miRNA_species_from_db}.
#' @param pmiren_df Data frame for PmiREN.
#' @param srnaanno_df Data frame for sRNAanno.
#' @return Named list with four character vectors: \code{miRBase_species},
#'   \code{PmiREN_species}, \code{sRNAanno_species}, and \code{all_species}
#'   (union of the three).
.presence_all_dbs <- function(mirna_clean, mirbase_df, pmiren_df, srnaanno_df) {
  mb <- .presence_by_species(mirbase_df,  mirna_clean)
  pm <- .presence_by_species(pmiren_df,   mirna_clean)
  sa <- .presence_by_species(srnaanno_df, mirna_clean)
  list(
    miRBase_species  = mb$species,
    PmiREN_species   = pm$species,
    sRNAanno_species = sa$species,
    all_species      = sort(unique(c(mb$species, pm$species, sa$species)))
  )
}

#' Map a vector of species names to their corresponding family names
#'
#' @param species_vec Character vector of species names to map.
#' @param fam_map Data frame with columns \code{Species} and
#'   \code{Species_family}.
#' @return Sorted character vector of unique family names. Emits a message
#'   for any species not found in \code{fam_map}.
.species_to_families <- function(species_vec, fam_map) {
  if (length(species_vec) == 0) return(character(0))
  fam_map <- fam_map %>%
    mutate(
      Species = str_squish(as.character(Species)),
      Species_family = str_squish(as.character(Species_family))
    )
  df <- tibble(Species = str_squish(as.character(species_vec))) %>%
    left_join(fam_map, by = "Species")
  missing <- df$Species[is.na(df$Species_family)]
  if (length(missing) > 0) {
    message("⚠️ Missing family for: ", paste(missing, collapse = ", "))
  }
  df %>%
    filter(!is.na(Species_family)) %>%
    pull(Species_family) %>%
    unique() %>%
    sort()
}

#' Build specificity tables for reactive miRNAs using curated databases
#'
#' Given a binary matrix of miRNA responsiveness across events and the event
#' metadata, this function checks if miRNAs that are reactive within a lineage
#' (species/family) are truly lineage-specific, or if they also appear in other
#' lineages according to curated databases (miRBase, PmiREN, sRNAanno) restricted
#' to the species used in the study. It returns: (1) a per-species reactive table
#' with boolean flags, and (2) an aggregated per-miRNA presence table.
#'
#' @param binary_matrix Numeric (0/1) matrix [miRNA x events] of responsiveness.
#' @param info_table_summary Data frame with (at least) columns: Id (event id),
#'   Species, Species_family (and optionally SIA, etc.). One row per event.
#' @param sp_names_df Data frame mapping Species_id -> Species -> Species_family.
#'   Expected columns named: Species_id, Species, Species_category,
#'   Species_classification, Species_family.
#' @param mirbase_fa Path to miRBase mature FASTA.
#' @param pmiren_fa  Path to PmiREN mature FASTA.
#' @param srnaanno_fa Path to sRNAanno mature FASTA.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{Tables}{list with:
#'       \itemize{
#'         \item specificity_df (per reactive species × miRNA, with boolean flags)
#'         \item final_presence_table (per miRNA aggregated presence summary)
#'         \item reactive_by_species, specific_by_species
#'         \item reactive_by_family,  specific_by_family
#'       }}
#'     \item{Internals}{list with:
#'       \itemize{
#'         \item submatrix_species, submatrix_family
#'         \item mirbase_db_df, pmiren_db_df, srnaanno_db_df (parsed DB presence)
#'       }}
#'   }
build_miRNA_specificity_tables <- function(
    binary_matrix,
    info_table_summary,
    sp_names_df,
    mirbase_fa,
    pmiren_fa,
    srnaanno_fa
) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Input validation
  # ───────────────────────────────────────────────────────────────────────────
  stopifnot(is.matrix(binary_matrix) || is.data.frame(binary_matrix))
  if (is.data.frame(binary_matrix)) binary_matrix <- as.matrix(binary_matrix)
  stopifnot(is.data.frame(info_table_summary))
  req_info_cols <- c("Id", "Species", "Species_family")
  if (!all(req_info_cols %in% names(info_table_summary))) {
    stop("info_table_summary must contain columns: ", paste(req_info_cols, collapse = ", "))
  }
  stopifnot(is.data.frame(sp_names_df))
  req_sp_cols <- c("Species_id", "Species", "Species_family")
  if (!all(req_sp_cols %in% names(sp_names_df))) {
    stop("sp_names_df must contain columns: ", paste(req_sp_cols, collapse = ", "))
  }
  stopifnot(file.exists(mirbase_fa), file.exists(pmiren_fa), file.exists(srnaanno_fa))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Prepare database presence data frames
  # ───────────────────────────────────────────────────────────────────────────
  fam_map <- unique(sp_names_df[, c("Species", "Species_family")])
  
  mirbase_db_df  <- .get_miRNA_species_from_db(mirbase_fa,  sp_names_df) %>% .add_family(fam_map)
  pmiren_db_df   <- .get_miRNA_species_from_db(pmiren_fa,   sp_names_df) %>% .add_family(fam_map)
  srnaanno_db_df <- .get_miRNA_species_from_db(srnaanno_fa, sp_names_df) %>% .add_family(fam_map)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Build submatrices and reactive/specific miRNA lists
  # ───────────────────────────────────────────────────────────────────────────
  submatrix_species <- .split_matrix(binary_matrix, "Species",        info_table_summary)
  submatrix_family  <- .split_matrix(binary_matrix, "Species_family", info_table_summary)
  
  reactive_by_species <- .get_reactive_miRNAs_per_group(submatrix_species)
  specific_by_species <- lapply(submatrix_species, function(m) .get_specific_present_miRNAs(m, submatrix_species))
  
  reactive_by_family  <- .get_reactive_miRNAs_per_group(submatrix_family)
  specific_by_family  <- lapply(submatrix_family,  function(m) .get_specific_present_miRNAs(m, submatrix_family))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Build per-species reactive specificity table
  # ───────────────────────────────────────────────────────────────────────────
  rows <- list()
  all_species <- names(reactive_by_species)
  
  for (sp in all_species) {
    sp_family <- fam_map$Species_family[match(sp, fam_map$Species)]
    mirnas_reactive <- reactive_by_species[[sp]]
    if (length(mirnas_reactive) == 0) next
    
    for (mir in mirnas_reactive) {
      for (mir_clean in .expand_miRNA(mir)) {
        mir_clean <- .clean_mir_name(mir_clean)
        
        # 4.1) DB presence: species where this miRNA is present (restricted to study species)
        pres_species <- .presence_all_dbs(mir_clean, mirbase_db_df, pmiren_db_df, srnaanno_db_df)
        
        # 4.2) Families for those species (inside/outside reactive family)
        pres_families <- purrr::imap(pres_species, function(species_vec, nm) {
          .species_to_families(species_vec, fam_map)
        })
        names(pres_families) <- names(pres_species) %>%
          stringr::str_replace("_species$", "_families")
        
        # 4.3) Build booleans for "only reactive in …" and "lineage-specific"
        reactive_species <- names(Filter(function(v) mir_clean %in% .expand_miRNA(v), reactive_by_species))
        reactive_families <- sort(unique(fam_map$Species_family[match(reactive_species, fam_map$Species)]))
        
        present_species_outside  <- length(setdiff(.species_to_families(pres_species$all_species, fam_map), sp_family)) > 0
        present_families_outside <- length(setdiff(.species_to_families(pres_species$all_species, fam_map), sp_family)) > 0
        
        reactive_only_in_species <- (length(setdiff(reactive_species, sp)) == 0)
        reactive_only_in_family  <- (length(setdiff(reactive_families, sp_family)) == 0)
        
        Species_specific <- reactive_only_in_species && !present_species_outside
        Family_specific  <- reactive_only_in_family  && !present_families_outside
        
        # 4.4) Count species and families per database
        n_mirbase_species  <- length(unique(pres_species$miRBase_species))
        n_pmirem_species   <- length(unique(pres_species$PmiREN_species))
        n_srnaanno_species <- length(unique(pres_species$sRNAanno_species))
        n_combined_species <- length(unique(pres_species$all_species))
        
        n_mirbase_families  <- length(unique(.species_to_families(pres_species$miRBase_species, fam_map)))
        n_pmirem_families   <- length(unique(.species_to_families(pres_species$PmiREN_species,  fam_map)))
        n_srnaanno_families <- length(unique(.species_to_families(pres_species$sRNAanno_species, fam_map)))
        n_combined_families <- length(unique(.species_to_families(pres_species$all_species,      fam_map)))
        
        # 4.5) Assemble the row
        rows[[length(rows) + 1]] <- data.frame(
          Species_reactive            = sp,
          Species_family_reactive     = sp_family,
          miRNA                       = mir_clean,
          Is_only_reactive_in_species = reactive_only_in_species,
          Is_only_reactive_in_family  = reactive_only_in_family,
          Species_specific            = Species_specific,
          Family_specific             = Family_specific,
          
          miRBase_present_species     = .fmt(pres_species$miRBase_species),
          PmiREN_present_species      = .fmt(pres_species$PmiREN_species),
          sRNAanno_present_species    = .fmt(pres_species$sRNAanno_species),
          Combined_present_species    = .fmt(pres_species$all_species),
          
          # NUEVO: nº de especies
          miRBase_n_species           = n_mirbase_species,
          PmiREN_n_species            = n_pmirem_species,
          sRNAanno_n_species          = n_srnaanno_species,
          Combined_n_species          = n_combined_species,
          
          # NUEVO: nº de familias
          miRBase_n_families          = n_mirbase_families,
          PmiREN_n_families           = n_pmirem_families,
          sRNAanno_n_families         = n_srnaanno_families,
          Combined_n_families         = n_combined_families,
          
          stringsAsFactors = FALSE
        )
        
      }
    }
  }
  
  specificity_df <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame(
      Species_reactive            = character(),
      Species_family_reactive     = character(),
      miRNA                       = character(),
      Is_only_reactive_in_species = logical(),
      Is_only_reactive_in_family  = logical(),
      Species_specific            = logical(),
      Family_specific             = logical(),
      
      miRBase_present_species     = character(),
      PmiREN_present_species      = character(),
      sRNAanno_present_species    = character(),
      Combined_present_species    = character(),
      
      # NUEVO: nº de especies
      miRBase_n_species           = integer(),
      PmiREN_n_species            = integer(),
      sRNAanno_n_species          = integer(),
      Combined_n_species          = integer(),
      
      # NUEVO: nº de familias
      miRBase_n_families          = integer(),
      PmiREN_n_families           = integer(),
      sRNAanno_n_families         = integer(),
      Combined_n_families         = integer(),
      
      stringsAsFactors = FALSE
    )
  }
  
  # Deduplicate species×miRNA rows
  if (nrow(specificity_df)) {
    specificity_df <- specificity_df[!duplicated(specificity_df[, c("Species_reactive","miRNA")]), ]
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Aggregate per-miRNA presence summary table
  # ───────────────────────────────────────────────────────────────────────────
  
  # For each miRNA, summarize: reactive species/families; species present within
  # the reactive family; species/families present outside it; and final specificity flags.
  if (nrow(specificity_df)) {
    # Helper to split combined species list and intersect with study species list
    study_species <- sort(unique(sp_names_df$Species))
    
    agg <- specificity_df %>%
      mutate(
        Reactive_family = Species_family_reactive,
        Present_species_all = str_split(Combined_present_species, pattern = ";\\s*", simplify = FALSE)
      ) %>%
      group_by(miRNA) %>%
      summarise(
        Reactive_species  = .fmt(sort(unique(Species_reactive))),
        Reactive_families = .fmt(sort(unique(Reactive_family))),
        # Species present in DBs within any reactive family
        Present_species_in_reactive_family = .fmt(sort(unique(
          unlist(purrr::map2(Present_species_all, Reactive_family,
                             ~ {
                               sp_vec <- intersect(.x, study_species)
                               fams   <- fam_map$Species_family[match(sp_vec, fam_map$Species)]
                               sp_vec[fams %in% unique(Reactive_family)]
                             }))
        ))),
        # Species present in DBs outside the reactive family(ies)
        Present_species_outside_reactive_family = .fmt(sort(unique(
          unlist(purrr::map2(Present_species_all, Reactive_family,
                             ~ {
                               sp_vec <- intersect(.x, study_species)
                               fams   <- fam_map$Species_family[match(sp_vec, fam_map$Species)]
                               sp_vec[!(fams %in% unique(Reactive_family))]
                             }))
        ))),
        # Families outside reactive family(ies) where the miRNA is present
        Present_families_outside_reactive_family = .fmt(sort(unique(
          unlist(purrr::map(Present_species_all, ~ {
            sp_vec <- intersect(.x, study_species)
            fams   <- fam_map$Species_family[match(sp_vec, fam_map$Species)]
            fams
          })) %>% setdiff(unlist(strsplit(.fmt(sort(unique(Reactive_family))), ";\\s*")))
        ))),
        # Final boolean flags (true if all reactive instances are lineage-specific)
        Species_specific_all = all(Species_specific, na.rm = TRUE),
        Family_specific_all  = all(Family_specific,  na.rm = TRUE),
        .groups = "drop"
      ) %>%
      arrange(miRNA)
    
    final_presence_table <- agg
  } else {
    final_presence_table <- tibble(
      miRNA = character(),
      Reactive_species = character(),
      Reactive_families = character(),
      Present_species_in_reactive_family = character(),
      Present_species_outside_reactive_family = character(),
      Present_families_outside_reactive_family = character(),
      Species_specific_all = logical(),
      Family_specific_all = logical()
    )
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Return
  # ───────────────────────────────────────────────────────────────────────────
  return(list(
    Tables = list(
      specificity_df        = specificity_df,
      final_presence_table  = final_presence_table,
      reactive_by_species   = reactive_by_species,
      specific_by_species   = specific_by_species,
      reactive_by_family    = reactive_by_family,
      specific_by_family    = specific_by_family
    ),
    Internals = list(
      submatrix_species = submatrix_species,
      submatrix_family  = submatrix_family,
      mirbase_db_df     = mirbase_db_df,
      pmiren_db_df      = pmiren_db_df,
      srnaanno_db_df    = srnaanno_db_df
    )
  ))
}


#' Plot and save the distribution of database annotation breadth per miRNA class
#'
#' Takes a joined specificity/classification data frame and produces a density +
#' proportion overlay plot showing how many plant families annotate each miRNA
#' (combined databases), broken down by generality class (General / Intermediate
#' / Specialist). Saves both the figure (PDF) and the proportional table (XLSX).
#'
#' @param specificity_joined Data frame produced by merging specificity_df with
#'   miRNA classification labels. Must contain columns: miRNA, Classification,
#'   Species_family_reactive, Combined_n_families.
#' @param odir_group_dist Character. Root output directory. Sub-folders
#'   \code{01-Files/} and \code{02-Plots/} are created automatically if absent.
#' @param col_group Named character vector of hex colours for each class.
#'   Defaults to General = "#af82e0", Intermediate = "#e082b5", Specific = "#56b5bc".
#' @param density_adjust Numeric. Bandwidth adjustment passed to
#'   \code{\link[stats]{density}}. Default 0.8.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{plot}{The \code{ggplot} object.}
#'     \item{prop_df}{The proportional frequency table used for plotting.}
#'   }

plot_miRNA_family_distribution <- function(
    specificity_joined,
    odir_group_dist,
    col_group = c(
      "General"      = "#af82e0",
      "Intermediate" = "#e082b5",
      "Specific"     = "#56b5bc"
    ),
    density_adjust = 0.8
) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Build per-miRNA summary
  # ───────────────────────────────────────────────────────────────────────────
  
  # Summarise each miRNA by how many plant families show reactivity in the
  # dataset and how many annotate it across the combined databases
  plot_df_all <- specificity_joined %>%
    distinct(miRNA, Species_family_reactive, .keep_all = TRUE) %>%
    group_by(miRNA) %>%
    summarise(
      Classification      = first(Classification),
      Reactive_n_families = n_distinct(Species_family_reactive),
      DB_n_families       = first(Combined_n_families),
      .groups = "drop"
    )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Compute proportions and densities per class
  # ───────────────────────────────────────────────────────────────────────────
  
  # Proportion per DB_n_families value within each class
  prop_df <- plot_df_all %>%
    count(Classification, DB_n_families, name = "n") %>%
    group_by(Classification) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()
  
  # Density curves per class, computed explicitly for overlay
  dens_df <- plot_df_all %>%
    split(.$Classification) %>%
    purrr::map_df(~ {
      d <- density(.x$DB_n_families, adjust = density_adjust)
      tibble(
        x              = d$x,
        density        = d$y,
        Classification = unique(.x$Classification)
      )
    })
  
  # Scale factor so maximum density aligns with maximum proportion on the y-axis
  scale_factor <- max(prop_df$prop,    na.rm = TRUE) /
    max(dens_df$density, na.rm = TRUE)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Build plot
  # ───────────────────────────────────────────────────────────────────────────
  
  col_group_border <- setNames(darken(col_group, amount = 0.35), names(col_group))
  
  plot_density <- ggplot() +
    
    # Bars: proportion of miRNAs at each DB_n_families value per class
    geom_col(
      data     = prop_df,
      aes(x = DB_n_families, y = prop, fill = Classification),
      width    = 0.95,
      alpha    = 0.18,
      colour   = NA,
      position = "identity"
    ) +
    
    # Shaded density area and line, both rescaled to the proportion axis
    geom_area(
      data     = dens_df,
      aes(x = x, y = density * scale_factor, fill = Classification),
      alpha    = 0.10,
      position = "identity"
    ) +
    geom_line(
      data      = dens_df,
      aes(x = x, y = density * scale_factor, colour = Classification),
      linewidth = 0.9
    ) +
    
    scale_fill_manual(values   = col_group) +
    scale_colour_manual(values = col_group_border) +
    
    scale_x_continuous(
      limits = c(-5, 67),
      breaks = seq(0, 60, by = 10),
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    scale_y_continuous(
      name     = "Proportion within group",
      sec.axis = sec_axis(~ . / scale_factor, name = "Density")
    ) +
    
    labs(x = "Number of families annotated in databases (combined)") +
    
    theme_few() +
    theme(
      legend.position    = "none",
      axis.text.y.left   = element_text(size = 18),
      axis.text.y.right  = element_text(size = 18),
      axis.text.x        = element_text(size = 18),
      axis.title.y.left  = element_text(size = 20),
      axis.title.y.right = element_text(size = 20),
      axis.title.x       = element_text(size = 20),
      panel.background   = element_rect(fill = "white", color = NA),
      panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.7),
      axis.ticks         = element_line(color = "black", linewidth = 0.6),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.35),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank()
    )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Save outputs
  # ───────────────────────────────────────────────────────────────────────────
  
  dir.create(paste0(odir_group_dist, "/01-Files"), recursive = TRUE, showWarnings = FALSE)
  dir.create(paste0(odir_group_dist, "/02-Plots"), recursive = TRUE, showWarnings = FALSE)
  
  ggsave(
    filename  = paste0(odir_group_dist, "/02-Plots/miRNAs_num_families_distribution.pdf"),
    plot      = plot_density,
    width     = 60,
    height    = 10,
    units     = "in",
    limitsize = FALSE
  )
  
  write_xlsx(
    prop_df,
    path = paste0(odir_group_dist, "/01-Files/miRNAs_num_families_distribution.xlsx")
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Return
  # ───────────────────────────────────────────────────────────────────────────
  
  return(list(
    plot    = plot_density,
    prop_df = prop_df
  ))
  
}
