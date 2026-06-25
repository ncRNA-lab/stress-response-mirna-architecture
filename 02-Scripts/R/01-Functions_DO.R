

# ═════════════════════════════════════════════════════════════════════════════
#                                  LIBRARIES
# ═════════════════════════════════════════════════════════════════════════════

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(data.table)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggthemes)
  library(tools)
  library(grid)
})


# ═════════════════════════════════════════════════════════════════════════════
#                                  FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════


# ─────────────────────────────────────────────────────────────────────────────
# 1) Input parsing
# ─────────────────────────────────────────────────────────────────────────────

#' Create info_table_summary
#'
#' @param pre_abs_table_path Path to the TSV presence/absence matrix.
#' @param ids_path Path to the TSV file with comparison/event identifiers.
#' @param species_name_path Path to the CSV file with species information (sep = ';').
#' @param stresses_name_path Path to the CSV file with stress information (sep = ',').
#' @param min_families Minimum number of miRNA families per event.
#' @param output_dir Optional directory to save info_table_summary.tsv.
#'
#' @return A data.frame: info_table_summary.
create_info_table_summary <- function(
    pre_abs_table_path,
    ids_path,
    species_name_path,
    stresses_name_path,
    min_families = 10,
    output_dir = NULL
) {
  op <- options(stringsAsFactors = FALSE)
  on.exit(options(op), add = TRUE)
  
  # 1) Output directory setup
  # ─────────────────────────────────────────────────────────────────────────────
  if (!is.null(output_dir) && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # 2) Load presence/absence matrix and identify retained events
  # ─────────────────────────────────────────────────────────────────────────────
  pre_abs_table <- read.csv(
    pre_abs_table_path,
    sep = "\t",
    header = TRUE,
    row.names = 1,
    check.names = FALSE
  )
  
  retained_events <- colnames(pre_abs_table)[
    colSums(pre_abs_table, na.rm = TRUE) >= min_families
  ]
  
  retained_events <- sub("^X", "", retained_events)
  
  # 3) Load metadata tables
  # ─────────────────────────────────────────────────────────────────────────────
  ids_table <- read.csv(
    ids_path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE
  )
  
  sp_names <- read.csv(
    species_name_path,
    sep = ";",
    header = TRUE,
    check.names = FALSE
  )
  
  colnames(sp_names) <- c(
    "Species_id",
    "Species",
    "Species_category",
    "Species_classification",
    "Species_family"
  )
  
  st_names <- read.csv(
    stresses_name_path,
    sep = ",",
    header = FALSE,
    check.names = FALSE
  )
  
  colnames(st_names) <- c(
    "SIA_id",
    "SIA",
    "SIA_category",
    "SIA_classification",
    "SIA_global_classification"
  )
  
  # 4) Merge identifiers with species and stress metadata
  # ─────────────────────────────────────────────────────────────────────────────
  info_table_pre <- merge(
    ids_table,
    sp_names,
    by.x = "Species",
    by.y = "Species",
    all.x = TRUE
  )
  
  info_table <- merge(
    info_table_pre,
    st_names,
    by.x = "Treatment",
    by.y = "SIA_id",
    all.x = TRUE
  )
  
  # Reorder key columns to the front
  key_cols <- c("Comparsion_id", "Id", "Species", "Treatment")
  present_keys <- intersect(key_cols, names(info_table))
  other_cols <- setdiff(names(info_table), present_keys)
  info_table <- info_table[, c(present_keys, other_cols)]
  
  # 5) Add idnum columns derived from Id
  # ─────────────────────────────────────────────────────────────────────────────
  if ("Id" %in% names(info_table)) {
    id_split <- strsplit(as.character(info_table$Id), split = "\\.")
    max_parts <- max(lengths(id_split))
    
    id_matrix <- do.call(
      rbind,
      lapply(id_split, function(x) {
        length(x) <- max_parts
        x
      })
    )
    
    n_parts_used <- ncol(id_matrix) - 1
    
    if (!is.na(n_parts_used) && n_parts_used > 0) {
      pos_id <- match("Id", names(info_table))
      cols_after_id <- names(info_table)[
        seq.int(pos_id + 1, length.out = n_parts_used)
      ]
      
      for (i in seq_len(min(n_parts_used, length(cols_after_id)))) {
        new_col <- paste0(cols_after_id[i], "_idnum")
        info_table[[new_col]] <- id_matrix[, i]
      }
    }
  }
  
  # 6) Keep only retained events
  # ─────────────────────────────────────────────────────────────────────────────
  info_table_summary <- info_table[
    info_table$Id %in% retained_events,
    ,
    drop = FALSE
  ]
  
  # Add project column derived from Comparsion_id
  if ("Comparsion_id" %in% names(info_table_summary)) {
    info_table_summary$Project <- vapply(
      strsplit(info_table_summary$Comparsion_id, "_"),
      function(x) x[1],
      character(1)
    )
  }
  
  # 7) File export and return
  # ─────────────────────────────────────────────────────────────────────────────
  if (!is.null(output_dir)) {
    write.table(
      info_table_summary,
      file = file.path(output_dir, "info_table_summary.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
  
  return(info_table_summary)
}

#' Combine project-level metadata TSV files into meta_all
#'
#' @param meta_dir Directory containing per-project/group metadata TSV files.
#' @param meta_recursive Whether to search subfolders of meta_dir for TSVs.
#' @param output_dir Optional directory to save meta_all.tsv. If NULL, nothing is saved.
#'
#' @return A data.frame/data.table with all metadata rows and a Group_id column.
combine_metadata_tables <- function(
    meta_dir,
    meta_recursive = FALSE,
    output_dir = NULL
) {
  
  # 1) Output directory setup
  # ─────────────────────────────────────────────────────────────────────────────
  if (!is.null(output_dir) && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # 2) List metadata files
  # ─────────────────────────────────────────────────────────────────────────────
  tsv_files <- list.files(
    meta_dir,
    pattern = "\\.tsv$",
    full.names = TRUE,
    recursive = meta_recursive
  )
  
  if (length(tsv_files) == 0) {
    stop("No .tsv files found in: ", meta_dir)
  }
  
  # 3) Read and combine tables
  # ─────────────────────────────────────────────────────────────────────────────
  tables <- lapply(tsv_files, function(f) {
    data.table::fread(
      f,
      sep = "\t",
      header = TRUE,
      na.strings = c("NA", "", "NaN"),
      data.table = TRUE
    )
  })
  
  meta_all <- data.table::rbindlist(
    tables,
    use.names = TRUE,
    fill = TRUE
  )
  
  # 4) Column validation
  # ─────────────────────────────────────────────────────────────────────────────
  required_cols <- c("Project", "Group")
  missing_cols <- setdiff(required_cols, names(meta_all))
  
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in metadata TSVs: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  # 5) Data transformation and ID creation
  # ─────────────────────────────────────────────────────────────────────────────
  meta_all <- dplyr::mutate(
    meta_all,
    Group = as.character(Group),
    Project = as.character(Project),
    Group_id = paste(Project, Group, sep = "_")
  )
  
  # Reorganize column order
  meta_all <- dplyr::relocate(
    meta_all,
    Group_id,
    .after = "Group"
  )
  
  # 6) File export and return
  # ─────────────────────────────────────────────────────────────────────────────
  if (!is.null(output_dir)) {
    data.table::fwrite(
      meta_all,
      file = file.path(output_dir, "meta_all.tsv"),
      sep = "\t",
      quote = FALSE,
      na = "NA"
    )
  }
  
  return(meta_all)
}

# ─────────────────────────────────────────────────────────────────────────────
# 2) DEA / annotation summarization & workflow reporting
# ─────────────────────────────────────────────────────────────────────────────

# 2.1) Helpers
# ─────────────────────────────────────────────────────────────────────────────

#' Process a unique.tsv file and extract event-level information
#'
#' This function reads a single `*.unique.tsv` file produced during the
#' differential expression analysis of miRNAs. It extracts metadata such as
#' the species, project, and event identifiers, and computes summary statistics
#' about the number of differentially expressed (DE) miRNAs and the number of
#' distinct miRNA families represented in the file.
#'
#' @param fpath Character string. Path to a `.unique.tsv` file.
#' @return A tibble with one row containing:
#' \itemize{
#'   \item \code{Species}: Species name (underscores replaced by spaces).
#'   \item \code{Project}: Project identifier (directory name).
#'   \item \code{Event}: Event identifier (file name without `.unique.tsv`).
#'   \item \code{Num_DE_miRNAs}: Total number of DE miRNA sequences in the file.
#'   \item \code{num_miRNA_fam}: Number of unique miRNA families detected.
#'   \item \code{file_path}: Full path to the input file.
#' }
#'
#' @examples
#' \dontrun{
#'   # Example usage
#'   f <- "/path/to/Arabidopsis_thaliana/PRJNA277424/PRJNA277424_1_0.unique.tsv"
#'   process_unique_file(f)
#' }
#'
#' @seealso \code{\link{fread}} for fast reading of TSV files.
#' @export
.process_unique_file <- function(fpath) {
  
  # 1) Metadata extraction from directory structure
  # ─────────────────────────────────────────────────────────────────────────────
  # Directory structure: base/Species/Project/File
  project_dir <- basename(dirname(fpath))
  species_dir <- basename(dirname(dirname(fpath)))
  
  # Format species name for presentation
  Species <- gsub("_", " ", species_dir)
  
  # Extract event name from filename
  Event <- sub("\\.unique\\.tsv$", "", basename(fpath))
  
  # 2) Initialize summary variables
  # ─────────────────────────────────────────────────────────────────────────────
  Num_DE_miRNAs <- 0L
  num_miRNA_fam <- 0L
  
  # 3) File processing and statistics calculation
  # ─────────────────────────────────────────────────────────────────────────────
  if (file.size(fpath) > 0) {
    dt <- tryCatch(
      data.table::fread(fpath, sep = "\t", header = TRUE, data.table = FALSE, na.strings = c("NA", "")),
      error = function(e) NULL
    )
    
    if (!is.null(dt)) {
      # Count number of differentially expressed sequences
      Num_DE_miRNAs <- nrow(dt)
      
      # Count unique families if the column exists
      if ("miRNA_fam" %in% names(dt)) {
        num_miRNA_fam <- dt %>%
          dplyr::pull(miRNA_fam) %>%
          unique() %>%
          {\(x) x[!is.na(x)]}() %>%
          length()
      } else {
        num_miRNA_fam <- 0L
      }
    }
  }
  
  # 4) Return summarized results
  # ─────────────────────────────────────────────────────────────────────────────
  tibble::tibble(
    Species = Species,
    Project = project_dir,
    Event   = Event,
    Num_DE_miRNAs = as.integer(Num_DE_miRNAs),
    num_miRNA_fam = as.integer(num_miRNA_fam),
    file_path = fpath
  )
}

# 2.2) Functions
# ─────────────────────────────────────────────────────────────────────────────

#' Summarize DEA + annotation results into key output tables
#'
#' This function aggregates results from differential expression analysis (DEA) 
#' and miRNA annotation. It filters events based on sequencing depth and 
#' replication validity, applies manual metadata updates, and generates summary 
#' counts across different stages of the pipeline.
#'
#' @param dea_base_dir Base directory where species subfolders contain *.unique.tsv files.
#' @param pipeline_summary_table Data frame with columns: project, comparison_id, group, 
#'   depth_validity, replicates_validity, and dea_check.
#' @param projects_metadata_df Dataframe containing full project metadata, 
#'   including Group_id, Species, Project, and Treatment.
#' @param st_names Data frame with stress dictionary; must include columns:
#'   SIA_id, SIA, SIA_category, SIA_classification, SIA_global_classification.
#' @param updates_df Optional tibble/data.frame with manual fixes keyed by Group_id. 
#'   If NULL, a default set of manual updates for specific projects is applied.
#' @param min_annot_families Minimum number of unique miRNA families required 
#'   to pass the annotation filter (default 10).
#' @param recursive Whether to search subfolders for *.unique.tsv (default TRUE).
#' @param output_dir Optional folder to save output tables as TSV files (default NULL).
#'
#' @return A named list containing:
#' \itemize{
#'   \item \code{df_final_dea_and_anno_sum}: Complete table with DEA and annotation metrics.
#'   \item \code{summary_counts}: Summary table showing the number of distinct species, 
#'     stresses, and projects at each filtering stage.
#' }
#'
#' @note This function relies on an external helper function \code{.process_unique_file} 
#'   to parse individual event files.
#'
#' @export
summarize_dea_annotation <- function(
    dea_base_dir,
    pipeline_summary_table,
    projects_metadata_df,
    st_names,
    updates_df = NULL,
    min_annot_families = 10,
    recursive = TRUE,
    output_dir = NULL
) {
  
  # 1) Basic checks and setup
  # ─────────────────────────────────────────────────────────────────────────────
  stopifnot(dir.exists(dea_base_dir))
  stopifnot(is.data.frame(pipeline_summary_table))
  stopifnot(is.data.frame(projects_metadata_df))
  stopifnot(is.data.frame(st_names))
  
  if (!is.null(output_dir) && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  write_tsv <- function(x, name) {
    if (is.null(output_dir)) return(invisible(NULL))
    utils::write.table(x, file = file.path(output_dir, paste0(name, ".tsv")),
                       sep = "\t", quote = FALSE, col.names = NA)
  }
  
  # 2) Locate *.unique.tsv and build df_events
  # ─────────────────────────────────────────────────────────────────────────────
  unique_files <- list.files(
    path = dea_base_dir,
    pattern = "\\.unique\\.tsv$",
    recursive = recursive,
    full.names = TRUE
  )
  if (length(unique_files) == 0) stop("No *.unique.tsv files found under: ", dea_base_dir)
  
  df_events <- purrr::map_dfr(unique_files, .process_unique_file) %>%
    dplyr::select(dplyr::any_of(c("Project", "Event", "Num_DE_miRNAs", "num_miRNA_fam"))) %>%
    mutate(
      Event = sub("_EMPTY$", "", Event),
      Group_id = stringr::str_remove(Event, "_0$")
    )
  
  # 3) Data validation and stress dictionary merge
  # ─────────────────────────────────────────────────────────────────────────────
  if (!all(c("comparison_id", "padj<alpha") %in% names(pipeline_summary_table))) {
    stop("pipeline_summary_table must contain columns: comparison_id and 'padj<alpha'.")
  }
  
  required_stress_cols <- c("SIA_id", "SIA", "SIA_category", "SIA_classification", "SIA_global_classification")
  if (!all(required_stress_cols %in% names(st_names))) {
    stop("st_names must contain columns: ", paste(required_stress_cols, collapse = ", "))
  }
  
  # Prepare projects metadata table at group level
  projects_metadata_filtered <- projects_metadata_df %>%
    select(Group_id, Species, Project, Treatment) %>%
    filter(Treatment != "None") %>%
    distinct(Group_id, .keep_all = TRUE) %>% 
    merge(st_names,
          by.x = "Treatment", by.y = "SIA_id",
          all.x = TRUE, sort = FALSE
    )
  
  # 4) Filter by replication and sequencing depth
  # ─────────────────────────────────────────────────────────────────────────────
  df_summary_rep_depth_valid <- pipeline_summary_table %>%
    filter(project != "PRJNA558598") %>%
    dplyr::select(project, comparison_id, group, 'padj<alpha', dplyr::any_of("species_db"), depth_validity, replicates_validity, dea_check) %>%
    filter(depth_validity == "valid", replicates_validity == "valid") %>%
    distinct() %>%
    dplyr::left_join(projects_metadata_filtered, by = c("group" = "Group_id"))
  
  # 5) Filter by Dea validity
  # ─────────────────────────────────────────────────────────────────────────────
  df_summary_dea_valid <- df_summary_rep_depth_valid %>%
    dplyr::select(Species, project, group, Treatment, SIA_category, SIA_classification, SIA_global_classification, 'padj<alpha', dplyr::any_of("species_db"), dea_check) %>%
    filter(dea_check == "OK") %>%
    dplyr::distinct()
  
  # Combine with event-level annotation info
  df_summary_dea_valid_extra <- df_summary_dea_valid %>%
    dplyr::left_join(df_events %>% select(Num_DE_miRNAs, num_miRNA_fam, Group_id), by = c("group" = "Group_id")) %>%
    mutate(
      Group_id = stringr::str_remove(group, "_0$"),
      Project  = project
    ) %>%
    select(-project, -group)
  
  # 6) Apply manual updates
  # ─────────────────────────────────────────────────────────────────────────────
  if (is.null(updates_df)) {
    updates_df <- tibble::tribble(
      ~Group_id,       ~Treatment,                                   ~SIA_category,   ~SIA_classification,  ~SIA_global_classification,
      "PRJNA814871_5", "rhizoglomus-irregulare&heat:heat",    "Abiotic&Biotic","Fungus&Temperature", "Combined abiotic Biotic Stress",
      "PRJNA542785_1", "flooding",                            "Abiotic",       "Flooding",           "Flooding"
    )
  }
  
  df_final_dea_and_anno_sum <- df_summary_dea_valid_extra %>%
    dplyr::rows_update(updates_df, by = "Group_id") %>%
    dplyr::mutate(across(all_of(c("Num_DE_miRNAs", "num_miRNA_fam")), ~ tidyr::replace_na(., 0)))
  
  # 7) Final filtering (Pass De and Pass Annotation)
  # ─────────────────────────────────────────────────────────────────────────────
  df_pass_de <- df_final_dea_and_anno_sum %>%
    dplyr::filter(dea_check == "OK")
  
  df_pass_anno <- df_pass_de %>%
    dplyr::filter(!is.na(num_miRNA_fam), num_miRNA_fam >= min_annot_families)
  
  # Standardize Sra bioproject column
  df_summary_rep_depth_valid$SRA_BioProject <- sub("-.*", "", df_summary_rep_depth_valid$project)
  df_pass_de$SRA_BioProject <- sub("-.*", "", df_pass_de$Project)
  df_pass_anno$SRA_BioProject <- sub("-.*", "", df_pass_anno$Project)
  
  # 8) Summary counts across stages
  # ─────────────────────────────────────────────────────────────────────────────
  count_distincts <- function(x) tibble::tibble(
    distinct_species            = dplyr::n_distinct(x$Species,            na.rm = TRUE),
    distinct_SIA_classification = dplyr::n_distinct(x$SIA_classification, na.rm = TRUE),
    distinct_Group_id           = dplyr::n_distinct(x$Group_id,           na.rm = TRUE),
    distinct_SRA_BioProjects    = dplyr::n_distinct(x$SRA_BioProject,     na.rm = TRUE)
  )
  
  summary_counts <- dplyr::bind_rows(
    "Initial"               = count_distincts(df_summary_rep_depth_valid %>% rename(Group_id = group)),
    "After DE"              = count_distincts(df_pass_de),
    "After DE + Annotation" = count_distincts(df_pass_anno),
    .id = "stage"
  )
  
  # 9) File export and return
  # ─────────────────────────────────────────────────────────────────────────────
  write_tsv(df_final_dea_and_anno_sum,   "df_final_dea_and_anno_sum")
  write_tsv(summary_counts,              "summary_counts")
  
  return(list(
    df_final_dea_and_anno_sum = df_final_dea_and_anno_sum,
    summary_counts            = summary_counts
  ))
}


# ─────────────────────────────────────────────────────────────────────────────
# 3) Dataset overview
# ─────────────────────────────────────────────────────────────────────────────

#' Prepare data for donut plots
#'
#' @param tbl_counts Data frame with labels and values.
#' @param lab_col Character. Column name for labels (default "label").
#' @param val_col Character. Column name for numeric values (default "value").
#'
#' @return A tibble with coordinates for geom_rect (ymax, ymin) and calculated fractions.
make_donut_data <- function(tbl_counts, lab_col = "label", val_col = "value") {
  
  # 1) Data cleaning and transformation
  # ─────────────────────────────────────────────────────────────────────────────
  tibble(
    label = as.character(tbl_counts[[lab_col]]), 
    count = as.numeric(tbl_counts[[val_col]])
  ) %>%
    filter(!is.na(label), !is.na(count), count > 0) %>%
    mutate(
      fraction = count / sum(count), 
      ymax = cumsum(fraction), 
      ymin = dplyr::lag(ymax, default = 0)
    )
}

#' Plot a donut chart with simple styling
#'
#' @param data_donut Data frame generated by make_donut_data.
#' @param fill_map Named vector of colors.
#' @param inner_r Numeric. Radius for the donut hole (default 2).
#' @param outer_r Numeric. Radius for the donut edge (default 4).
#' @param xlim_vec Numeric vector. Limits for the x-axis to control thickness.
#' @param subtitle Character. Plot subtitle.
#' @param stroke Numeric. Thickness of the white borders between segments.
#'
#' @return A ggplot object.
plot_donut_simple <- function(data_donut, fill_map, inner_r = 2, outer_r = 4, 
                              xlim_vec = c(0, 4.2), subtitle = "", stroke = 1.2) {
  
  # 1) Factor alignment and mapping
  # ─────────────────────────────────────────────────────────────────────────────
  if (!is.null(names(fill_map))) {
    data_donut <- data_donut %>% 
      mutate(label = factor(label, levels = names(fill_map)))
  }
  
  # 2) Plot construction
  # ─────────────────────────────────────────────────────────────────────────────
  ggplot(data_donut, aes(ymax = ymax, ymin = ymin, xmax = outer_r, xmin = inner_r, fill = label)) +
    geom_rect(color = "white", linewidth = stroke) +
    coord_polar(theta = "y") + 
    xlim(xlim_vec) +
    scale_fill_manual(values = fill_map, drop = FALSE) +
    theme_void() + 
    theme(
      legend.position = "none", 
      plot.margin = margin(5, 10, 5, 5)
    ) +
    labs(subtitle = subtitle)
}
