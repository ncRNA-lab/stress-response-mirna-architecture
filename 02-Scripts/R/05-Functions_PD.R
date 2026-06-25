
# ═════════════════════════════════════════════════════════════════════════════
#                                   LIBRARIES
# ═════════════════════════════════════════════════════════════════════════════

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(stringr)
  library(tibble)
  library(purrr)
  library(Biostrings)
  library(data.table)
  library(readr)
  library(rlang)
  library(vroom)
  library(ggrepel)
  library(writexl)
  library(car)
  library(colorspace)
  library(waffle)
  library(ggpubr)
})

# ═════════════════════════════════════════════════════════════════════════════
#                                  FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════

# ─────────────────────────────────────────────────────────────────────────────
# 0) Core utilities and small helpers
# ─────────────────────────────────────────────────────────────────────────────

#' Remove version suffix from transcript IDs (e.g., ".1", ".2")
#'
#' Strips trailing numeric version suffixes like ".1", ".2" from transcript /
#' accession strings. Returns empty string when input is `NULL`.
#'
#' @param x Character vector (possibly `NULL`) with transcript/accession IDs.
#'
#' @return Character vector with version suffix removed.
#'
#' @examples
#' .normalize_ver(c("AT1G01010.1", "AT1G01020.2", NA))
#' # "AT1G01010" "AT1G01020" NA
#'
#' @keywords internal
#' @noRd
.normalize_ver <- function(x) sub("\\.[0-9]+$", "", x %||% "")



# ─────────────────────────────────────────────────────────────────────────────
# 1) File Parsing and Data Extraction Functions
# ─────────────────────────────────────────────────────────────────────────────


#' Parse metadata from a DEA annotation .unique.tsv file path
#'
#' Extracts species, project ID, and full comparison/sample identifier from the
#' file path of a miRdeX DEA annotation \code{.unique.tsv} file.
#'
#' The expected path structure is:
#' \code{.../03-DEA_annotation/Species_name/PRJXXXXXX/PRJXXXXXX_N_0.unique.tsv}.
#'
#' @param filepath Character. Path to a \code{.unique.tsv} file generated in the
#'   DEA annotation output directory.
#'
#' @return A data.frame with one row and the following columns:
#'   \code{filepath}, original input path;
#'   \code{Species}, species directory name;
#'   \code{Project}, project directory ID;
#'   \code{full_id}, file-level identifier obtained by removing
#'   \code{.unique.tsv} from the filename.
#'
#' @examples
#' extract_metadata_from_DEA_annotated_file(
#'   "/path/03-DEA_annotation/Arabidopsis_thaliana/PRJNA277424/PRJNA277424_1_0.unique.tsv"
#' )
#'
extract_metadata_from_DEA_annotated_file <- function(filepath) {
  parts   <- strsplit(filepath, "/")[[1]]
  species <- parts[length(parts) - 2]
  project <- parts[length(parts) - 1]
  
  # Extract full identifier from filename: PRJNA277424_1_0.unique.tsv -> PRJNA277424_1_0
  filename   <- basename(filepath)
  full_id    <- sub("\\.unique\\.tsv$", "", filename)
  
  data.frame(
    filepath = filepath,
    Species  = species,
    Project  = project,   # directory level: PRJNA277424
    full_id  = full_id,   # file level: PRJNA277424_1_0
    stringsAsFactors = FALSE
  )
}


#' Read a DEA annotation .unique.tsv file and extract miRNA entries
#'
#' Reads a miRdeX DEA annotation \code{.unique.tsv} file and returns a
#' cleaned dataframe containing only \code{miRNA_fam} and \code{UID}
#' columns, along with associated metadata (species, project, and full_id).
#'
#' Files that cannot be read or that do not contain the required columns
#' are silently skipped by returning \code{NULL}.
#'
#' @param filepath Character. Path to a \code{.unique.tsv} file.
#' @param species Character. Species identifier associated with the file.
#' @param project Character. Project ID associated with the file.
#' @param full_id Character. File-level identifier (e.g. comparison/sample ID).
#'
#' @return A dataframe with columns:
#'   \code{miRNA_fam}, \code{UID}, \code{Species}, \code{Project}, \code{full_id}.
#'   Returns \code{NULL} if the file cannot be read or lacks required columns.
#'
#' @examples
#' read_DEA_annotated_as_df(
#'   filepath = "/path/file.unique.tsv",
#'   species = "Arabidopsis thaliana",
#'   project = "PRJNA277424",
#'   full_id = "PRJNA277424_1_0"
#' )
#'
read_DEA_annotated_as_df <- function(filepath, species, project, full_id) {
  tryCatch({
    df <- readr::read_tsv(filepath, show_col_types = FALSE)
    if (!all(c("miRNA_fam", "UID") %in% colnames(df))) return(NULL)
    df %>%
      dplyr::select(miRNA_fam, UID) %>%
      dplyr::distinct() %>%
      dplyr::mutate(
        Species = species,
        Project = project,
        full_id = full_id
      )
  }, error = function(e) NULL)
}

#' Read a FASTA (cDNA or protein) file into a parsed tibble
#'
#' Reads a FASTA file using \code{Biostrings} and returns a tibble with the
#' raw headers, sequences, and parsed header fields. All output columns are
#' prefixed with \code{"cdna_"} or \code{"prot_"} depending on \code{type}.
#' Multi-line sequences are handled correctly by \code{Biostrings}.
#'
#' @param fpath Character. Path to the FASTA file.
#' @param type Character. One of \code{c("cdna", "pep")}. \code{"cdna"} reads
#'   DNA sequences; \code{"pep"} reads amino-acid sequences.
#'
#' @return A tibble with a \code{Species} column (inferred from the filename
#'   before the first dot), the raw header, the sequence, and parsed fields
#'   extracted from Ensembl Plants-style headers.
#'
#' @importFrom tibble tibble
#' @importFrom stringr str_extract str_match str_detect str_replace

read_fasta_to_df <- function(fpath, type = c("cdna", "pep")) {
  type <- match.arg(type)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Header parsing helpers (used for protein headers)
  # ───────────────────────────────────────────────────────────────────────────
  
  # Extract the first whitespace-delimited token from a header line
  first_token <- function(h) sub("\\s.*$", "", sub("^>", "", h))
  
  # Extract the transcript ID from an Ensembl-style header
  parse_transcript <- function(h) {
    h2 <- sub("^>", "", h)
    m <- stringr::str_match(h2, "transcript:([^\\s]+)")
    ifelse(is.na(m[, 2]), NA_character_, m[, 2])
  }
  
  # Extract the gene ID from an Ensembl-style header
  parse_gene <- function(h) {
    h2 <- sub("^>", "", h)
    m <- stringr::str_match(h2, "gene:([^\\s]+)")
    ifelse(is.na(m[, 2]), NA_character_, m[, 2])
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Read FASTA and build output tibble
  # ───────────────────────────────────────────────────────────────────────────
  
  # Species inferred from the filename prefix before the first dot
  species_name <- sub("\\..*$", "", basename(fpath))
  
  if (type == "cdna") {
    
    # Read DNA FASTA and parse Ensembl Plants-style header fields
    dset    <- Biostrings::readDNAStringSet(fpath)
    headers <- names(dset)
    seqs    <- as.character(dset)
    
    out <- tibble::tibble(
      Species        = species_name,
      cdna_header    = headers,
      cdna_seq       = seqs
    )
    out <- out |>
      dplyr::mutate(
        cdna_transcript_id      = stringr::str_extract(cdna_header, "^[^ ]+"),
        cdna_chromosome         = stringr::str_match(cdna_header, "cdna chromosome:([^ ]+)")[, 2],
        cdna_gene               = stringr::str_match(cdna_header, "\\bgene:([^ ]+)")[, 2],
        cdna_gene_biotype       = stringr::str_match(cdna_header, "\\bgene_biotype:([^ ]+)")[, 2],
        cdna_transcript_biotype = stringr::str_match(cdna_header, "\\btranscript_biotype:([^ ]+)")[, 2],
        cdna_gene_symbol        = stringr::str_match(cdna_header, "\\bgene_symbol:([^ ]+)")[, 2],
        cdna_description        = dplyr::if_else(
          stringr::str_detect(cdna_header, "description:"),
          stringr::str_replace(cdna_header, ".*description:", ""),
          NA_character_
        )
      )
    return(out)
    
  } else {
    
    # Read protein FASTA and parse transcript and gene keys from the header
    aset    <- Biostrings::readAAStringSet(fpath)
    headers <- names(aset)
    seqs    <- as.character(aset)
    
    out <- tibble::tibble(
      Species              = species_name,
      prot_header          = headers,
      prot_seq             = seqs,
      prot_fasta_id        = first_token(headers),
      prot_transcript_key  = parse_transcript(headers),
      prot_gene_key        = parse_gene(headers)
    )
    return(out)
  }
}


#' Read and parse psRNATarget results (.tsv)
#'
#' Reads a psRNATarget output file (tab-separated), splits the `miRNA_Acc.` column
#' into its components (`iso`, `miRNA`, `ref`), and prefixes all columns with
#' `psRNATarget_` to avoid name collisions when joining with other data sources.
#'
#' @param fpath Character. Path to the psRNATarget `.tsv` result file.
#'
#' @return A tibble with all columns prefixed by `psRNATarget_`, including:
#'   - `psRNATarget_iso`, `psRNATarget_miRNA`, `psRNATarget_ref`, and the original data.
#'
#' @examples
#' df <- read_psRNATarget_results("/path/to/Arabidopsis_thaliana_psRNATarget_results.tsv")
#'
#' @importFrom data.table fread
#' @importFrom tidyr separate
#' @importFrom dplyr rename_with
#' @importFrom tibble as_tibble
read_psRNATarget_results <- function(fpath) {
  # Read psRNATarget results as tibble
  df <- data.table::fread(fpath, sep = "\t", na.strings = c("", "NA")) %>%
    tibble::as_tibble()
  
  # Split miRNA_Acc. column into iso / miRNA / ref
  if ("miRNA_Acc." %in% colnames(df)) {
    df <- df %>%
      tidyr::separate(
        miRNA_Acc.,
        into = c("iso", "miRNA", "ref"),
        sep = "\\|",
        remove = FALSE,
        fill = "right"
      ) %>%
      dplyr::mutate(
        ref = if_else(is.na(ref), "ref_miRNA", ref)
      )
  } else {
    warning("Column 'miRNA_Acc.' not found in file: ", fpath)
  }
  
  # Prefix all columns with 'psRNATarget_'
  df <- df %>%
    dplyr::rename_with(~ paste0("psRNATarget_", .x))
  
  # 4. Return parsed tibble
  return(df)
}


#' Read and parse GO term annotation file
#'
#' Reads a GO terms file (e.g. BioMart/Ensembl Plants export), standardizes
#' column names to a consistent schema, and prefixes all columns with `go_`.
#'
#' Expected input columns include:
#' \itemize{
#'   \item Gene stable ID
#'   \item Transcript stable ID
#'   \item GO term accession
#'   \item GO term name
#'   \item GO term definition
#'   \item GO term evidence code
#'   \item GO domain
#' }
#'
#' @param fpath Character. Path to the GO terms file (TSV format).
#'
#' @return A tibble with standardized columns, all prefixed by `go_`:
#'   - `go_gene_id`, `go_transcript_id`, `go_id`, `go_name`,
#'     `go_def`, `go_evidence`, `go_domain`, etc.
#'
#' @examples
#' go_df <- read_go_terms_file("/path/to/Arabidopsis_thaliana_GO_terms.txt")
#'
#' @importFrom readr read_tsv
#' @importFrom dplyr rename rename_with
#' @importFrom tibble as_tibble
read_go_terms_file <- function(fpath) {
  
  # Read GO terms table (TSV)
  df <- readr::read_tsv(fpath, show_col_types = FALSE) %>%
    tibble::as_tibble()
  
  # Standardize key column names (if present)
  df <- df %>%
    dplyr::rename(
      GO_gene_id       = dplyr::any_of("Gene stable ID"),
      GO_transcript_id = dplyr::any_of("Transcript stable ID"),
      GO_id            = dplyr::any_of("GO term accession"),
      GO_name          = dplyr::any_of("GO term name"),
      GO_def           = dplyr::any_of("GO term definition"),
      GO_evidence      = dplyr::any_of("GO term evidence code"),
      GO_domain        = dplyr::any_of("GO domain")
    )
  # 3. Return parsed tibble
  return(df)
}


#' Read InterProScan results and join with keymap
#'
#' Reads an InterProScan TSV result file (standard 15-column format)
#' and a keymap TSV file, then performs a left join by
#' `protein` (from InterProScan) = `fasta_id` (from keymap),
#' appending only the column `Target_Acc.` from the keymap.
#'
#' @param tsv_in Character. Path to the InterProScan TSV results file.
#' @param keymap_in Character. Path to the keymap TSV file.
#'
#' @return A tibble combining InterProScan annotations with the
#'   `Target_Acc.` field from the keymap.
#'
#' @examples
#' # interproscan_df <- read_InterProScan_results(
#' #   tsv_in = "path/to/targets_multifamily.tsv",
#' #   keymap_in = "path/to/targets_keymap.tsv"
#' # )
#'
#' @importFrom vroom vroom cols
#' @importFrom readr read_tsv
#' @importFrom dplyr left_join select
read_InterProScan_results <- function(tsv_in, keymap_in) {
  # Expected InterProScan TSV columns (standard format)
  ips_cols <- c(
    "protein", "md5", "length", "db", "signature_acc", "signature_desc",
    "start", "end", "score", "status", "date",
    "ipr_acc", "ipr_desc", "go_terms", "pathways"
  )
  
  # Read InterProScan TSV file (skip commented lines)
  ips <- vroom::vroom(
    file = tsv_in,
    col_names = ips_cols,
    comment = "#",
    delim = "\t",
    col_types = vroom::cols(
      protein = "c", md5 = "c", length = "i", db = "c",
      signature_acc = "c", signature_desc = "c",
      start = "i", end = "i", score = "c", status = "c",
      date = "c", ipr_acc = "c", ipr_desc = "c",
      go_terms = "c", pathways = "c"
    )
  )
  
  # Read keymap file
  keymap <- readr::read_tsv(keymap_in, show_col_types = FALSE)
  
  # Join by protein = fasta_id (add only Target_Acc.)
  joined <- ips %>%
    dplyr::left_join(
      keymap %>% dplyr::select(fasta_id, `Target_Acc.`),
      by = c("protein" = "fasta_id")
    ) %>%
    dplyr::rename(Transcript_id = "Target_Acc.")
  
  return(joined)
}

# ─────────────────────────────────────────────────────────────────────────────
# 2) miRNA target table construction
# ─────────────────────────────────────────────────────────────────────────────

#' Build selected miRNA target table across species
#'
#' Reads per-species target annotation TSVs, parses the species key from
#' filenames, expands combined miRNA groups (e.g. `"miR170/miR171"`),
#' joins miRNA classification, filters to a user-defined set of selected miRNAs,
#' and appends the plant family for each species.
#'
#' @param input_directory_path Character. Directory with per-species target
#'   annotation TSV files. Filenames must start with "\<Genus\>_\<species\>_".
#' @param miRNA_class_list List. Must contain `$table` with columns:
#'   `miRNAs` (possibly slash-separated) and `Classification`.
#' @param miRNA_vector Character vector. miRNA names to retain after collapsing
#'   groups like `"miR170/miR171"`.
#' @param sp_names Tibble/data.frame with columns `Species` and `Species_family`
#'   to append taxonomy.
#'
#' @return A tibble with the combined target table for the selected miRNAs.
#'
#' @examples
#' # result <- build_miRNA_target_table(
#' #   input_directory_path = "path/to/targets",
#' #   miRNA_class_list = miRNA_class_list,
#' #   miRNA_vector = selected_miRNAs,
#' #   sp_names = sp_names
#' # )
#'
#' @keywords internal
#' @noRd
#' @importFrom dplyr left_join mutate select distinct filter group_by summarise coalesce transmute rename bind_rows
#' @importFrom tidyr separate unnest
#' @importFrom tibble as_tibble
#' @importFrom stringr str_split str_trim str_detect
#' @importFrom rlang .data
build_miRNA_target_table <- function(
    input_directory_path,
    miRNA_class_list,
    miRNA_vector,
    sp_names
) {

  # List target files
  target_files <- list.files(path = input_directory_path, pattern = "\\.tsv$", full.names = TRUE)
  if (!length(target_files)) stop("No target files found in: ", input_directory_path)
  
  all_species_targets_miRNAs <- list()
  
  # Iterate through target files
  for (target_annotation_file_path in target_files) {
    message("Processing: ", basename(target_annotation_file_path))
    
    # Read targets and split miRNA accession
    species_miRNA_target_df <- data.table::fread(
      target_annotation_file_path, sep = "\t", na.strings = c("", "NA")
    ) |>
      tibble::as_tibble() |>
      tidyr::separate(
        `miRNA_Acc.`,
        into = c("iso", "miRNA", "ref_miRNA"),
        sep = "\\|",
        remove = FALSE,
        extra = "merge",
        fill  = "right"
      ) |>
      dplyr::mutate(ref_miRNA = dplyr::coalesce(ref_miRNA, "ref_miRNA"))
    
    
    # Species key/name from filename
    file_name <- basename(target_annotation_file_path)
    file_name_parts <- strsplit(file_name, "_", fixed = TRUE)[[1]]
    species_key <- paste(file_name_parts[1], file_name_parts[2], sep = "_")
    species_name <- paste(file_name_parts[1], file_name_parts[2], sep = " ")
    
    # Normalize target transcript IDs
    species_miRNA_target_df <- species_miRNA_target_df |>
      dplyr::mutate(Target_Acc._norm = .normalize_ver(`Target_Acc.`)) |>
      dplyr::rename(gene = Target_Acc._norm)
    
    # Expand miRNA groups into individual rows
    mirna_groups <- miRNA_class_list$table |>
      dplyr::transmute(
        miRNA = stringr::str_split(miRNAs, "\\s*/\\s*"),
        Classification = Classification
      ) |>
      tidyr::unnest(miRNA) |>
      dplyr::distinct()
    
    # Join classification and add Species
    species_annot <- species_miRNA_target_df |>
      dplyr::left_join(mirna_groups, by = "miRNA") |>
      dplyr::mutate(Species = species_name)
    
    all_species_targets_miRNAs[[species_name]] <- species_annot
  }
  
  # Combine all species
  all_species_targets_miRNAs_df <- dplyr::bind_rows(all_species_targets_miRNAs, .id = "SpeciesKey")
  
  # Map miRNA group members
  map <- all_species_targets_miRNAs_df |>
    dplyr::filter(stringr::str_detect(miRNA, "/")) |>
    dplyr::distinct(miRNA_group = miRNA) |>
    dplyr::mutate(member = stringr::str_split(miRNA_group, "/")) |>
    tidyr::unnest(member) |>
    dplyr::mutate(member = stringr::str_trim(member))
  
  # Compute group-level classification (mode)
  grp_cls <- all_species_targets_miRNAs_df |>
    dplyr::filter(miRNA %in% map$miRNA_group) |>
    dplyr::group_by(miRNA) |>
    dplyr::summarise(
      cls = {
        x <- na.omit(Classification)
        if (length(x)) names(sort(table(x), decreasing = TRUE))[1] else NA_character_
      },
      .groups = "drop"
    )
  
  # Relabel and propagate classification
  all_species_targets_miRNAs_df <- all_species_targets_miRNAs_df |>
    dplyr::left_join(map, by = dplyr::join_by(miRNA == member)) |>
    dplyr::mutate(miRNA = dplyr::coalesce(miRNA_group, miRNA)) |>
    dplyr::left_join(grp_cls, by = dplyr::join_by(miRNA == miRNA)) |>
    dplyr::mutate(Classification = dplyr::coalesce(cls, Classification)) |>
    dplyr::select(-miRNA_group, -cls)
  
  # Filter to selected miRNAs
  species_annot_selected <- all_species_targets_miRNAs_df |>
    dplyr::filter(miRNA %in% miRNA_vector)
  
  # Normalize Species and join family info
  norm_species <- function(x) trimws(x)
  sp_names2 <- sp_names |>
    dplyr::mutate(Species = norm_species(Species)) |>
    dplyr::select(Species, Species_family)
  
  species_annot_selected_fam <- species_annot_selected |>
    dplyr::mutate(Species = norm_species(Species)) |>
    dplyr::left_join(sp_names2, by = "Species")
  
  # Return final dataframe
  species_annot_selected_fam
}



# ─────────────────────────────────────────────────────────────────────────────
# 3) InterProScan input generation
# ─────────────────────────────────────────────────────────────────────────────

#' Build InterProScan input FASTA and keymap from multi-family targets
#'
#' Scans species proteomes (FASTA of amino acids), indexes headers to extract
#' transcript IDs, matches them against a cross-species target table
#' (`species_annot_famSpec_fam`), and writes:
#' \itemize{
#'   \item a FASTA with matched protein sequences (`fa_out`);
#'   \item a TSV keymap with header details and provenance (`keymap_out`);
#'   \item optionally, a CSV of candidate targets per species (`targets_csv`).
#' }
#'
#' Matching rule: **by transcript ID** only (column `Target_Acc.` in
#' `species_annot_famSpec_fam`) against the `transcript:` token in proteome headers.
#'
#' @param proteomes_dir Character. Directory containing species proteome FASTA files
#'   (extensions `.fa` or `.fasta`). Filenames should start with a "\<Genus\>_\<species\>"
#'   prefix, e.g. `Arabidopsis_thaliana.TAIR10.pep.all.fa`.
#' @param fa_out Character. Output path for the InterProScan input FASTA.
#' @param keymap_out Character. Output path for the TSV keymap.
#' @param species_annot_famSpec_fam Tibble/data.frame. The multi-species, family-specific
#'   target table (output of your previous function). Must contain
#'   `Species`, `Target_Acc.`, and `gene`.
#' @param sp_names Tibble/data.frame with columns `Species` and (optionally) others.
#'   Used only to derive canonical `Species` and its underscore form for filename matching.
#' @param targets_csv Optional character path. If not `NULL`, writes a CSV with
#'   distinct candidate targets (`Species`, `Target_Acc.`, `gene`) before matching.
#'
#' @return (Invisibly) a list with:
#'   \itemize{
#'     \item `fa_out`: FASTA output path,
#'     \item `keymap_out`: keymap TSV output path,
#'     \item `n_sequences`: number of sequences written,
#'     \item `keymap`: tibble with the written keymap rows,
#'     \item `selected`: tibble with selected matches (one per `fasta_id`).
#'   }
#'
#' @examples
#' # res <- build_interproscan_inputs(
#' #   proteomes_dir = "/path/to/proteomes",
#' #   fa_out = "interproscan_inputs/targets_multifamily.fa",
#' #   keymap_out = "interproscan_inputs/targets_keymap.tsv",
#' #   species_annot_famSpec_fam = species_annot_famSpec_fam,
#' #   sp_names = sp_names,
#' #   targets_csv = "targets_multifamily.csv"  # optional
#' # )
#'
#' @keywords internal
#' @noRd
#' @importFrom dplyr distinct filter arrange transmute mutate select left_join bind_rows
#' @importFrom tidyr unnest
#' @importFrom readr write_csv write_tsv
#' @importFrom purrr pmap_dfr
#' @importFrom stringr str_match
#' @importFrom tibble tibble
build_interproscan_inputs <- function(
    proteomes_dir,
    fa_out,
    keymap_out,
    species_annot_famSpec_fam,
    sp_names,
    targets_csv = NULL
) {
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Load required packages and initialize output directories
  # ───────────────────────────────────────────────────────────────────────────
  
  # Load required namespaces (fail fast if missing)
  requireNamespace("dplyr", quietly = TRUE)
  requireNamespace("readr", quietly = TRUE)
  requireNamespace("stringr", quietly = TRUE)
  requireNamespace("purrr", quietly = TRUE)
  requireNamespace("Biostrings", quietly = TRUE)
  requireNamespace("tibble", quietly = TRUE)
  
  # Ensure output directory exists
  dir.create(dirname(fa_out), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(keymap_out), recursive = TRUE, showWarnings = FALSE)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Define filename and FASTA header parsing helpers
  # ───────────────────────────────────────────────────────────────────────────
  
  # Helper: convert spaces to underscores for filename prefixes
  to_underscore <- function(x) gsub("\\s+", "_", x)
  
  # Header parsers
  # Extract 'transcript:<ID>' token from FASTA header
  parse_transcript <- function(h) {
    h2 <- sub("^>", "", h)
    m <- stringr::str_match(h2, "transcript:([^\\s]+)")
    ifelse(is.na(m[, 2]), NA_character_, m[, 2])
  }
  
  # Extract 'gene:<ID>' token (kept for completeness; not used for matching here)
  parse_gene <- function(h) {
    h2 <- sub("^>", "", h)
    m <- stringr::str_match(h2, "gene:([^\\s]+)")
    ifelse(is.na(m[, 2]), NA_character_, m[, 2])
  }
  
  # Take first whitespace-delimited token (becomes fasta_id)
  first_token <- function(h) {
    sub("\\s.*$", "", sub("^>", "", h))
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Discover proteome FASTA files and map them to species
  # ───────────────────────────────────────────────────────────────────────────
  
  # List proteome files (.fa|.fasta)
  proteome_files <- list.files(
    proteomes_dir,
    pattern = "\\.(fa|fasta)$",
    full.names = TRUE
  )
  
  if (!length(proteome_files)) {
    stop("No proteome FASTA files found in: ", proteomes_dir)
  }
  
  # Build file table and species underscore map
  pf_df <- tibble::tibble(
    file = proteome_files,
    basename = basename(proteome_files)
  )
  
  sp_map <- sp_names |>
    dplyr::transmute(
      Species,
      Species_underscore = to_underscore(Species)
    )
  
  # Match proteome files to species by filename prefix before first dot
  file2species <- pf_df |>
    dplyr::mutate(prefix = sub("\\..*$", "", .data$basename)) |>
    dplyr::left_join(
      sp_map,
      by = dplyr::join_by(prefix == Species_underscore)
    )
  
  # Warn if any proteomes cannot be mapped to a species
  if (any(is.na(file2species$Species))) {
    warning(
      "Proteome files not mapped to any Species (check filenames):\n",
      paste(file2species$basename[is.na(file2species$Species)], collapse = "\n")
    )
  }
  
  file2species <- file2species |>
    dplyr::filter(!is.na(.data$Species))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Index protein sequences by transcript ID
  # ───────────────────────────────────────────────────────────────────────────
  
  # Index one proteome into a tibble with keys and sequence
  index_one <- function(file, Species) {
    # Read AA sequences
    aa <- Biostrings::readAAStringSet(file)
    hdr <- names(aa)
    
    tibble::tibble(
      Species = Species,
      header = hdr,
      fasta_id = first_token(hdr),
      transcript_key = parse_transcript(hdr),
      gene_key = parse_gene(hdr),
      seq = as.character(aa)
    )
  }
  
  # Index all proteomes into a single table
  prot_idx <- purrr::pmap_dfr(
    list(file2species$file, file2species$Species),
    index_one
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Prepare candidate miRNA target transcripts
  # ───────────────────────────────────────────────────────────────────────────
  
  # Prepare distinct candidate targets (optionally export CSV)
  targets <- species_annot_famSpec_fam |>
    dplyr::distinct(.data$Species, .data$`Target_Acc.`, .data$gene) |>
    dplyr::filter(
      (!is.na(.data$`Target_Acc.`) & .data$`Target_Acc.` != "") |
        (!is.na(.data$gene) & .data$gene != "")
    ) |>
    dplyr::arrange(.data$Species)
  
  if (!is.null(targets_csv)) {
    readr::write_csv(targets, targets_csv)
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Match candidate targets to proteome sequences
  # ───────────────────────────────────────────────────────────────────────────
  
  # Match by Species + transcript ID (Target_Acc.)
  match_tr <- targets |>
    dplyr::filter(
      !is.na(.data$`Target_Acc.`),
      .data$`Target_Acc.` != ""
    ) |>
    dplyr::left_join(
      prot_idx |>
        dplyr::select(
          .data$Species,
          .data$transcript_key,
          .data$fasta_id,
          .data$header,
          .data$seq
        ),
      by = dplyr::join_by(Species, `Target_Acc.` == transcript_key)
    ) |>
    dplyr::mutate(
      match_by = ifelse(!is.na(.data$seq), "transcript", NA_character_)
    )
  
  # Keep only successful matches (with sequence)
  sel_tr <- match_tr |>
    dplyr::filter(!is.na(.data$seq)) |>
    dplyr::select(
      .data$Species,
      .data$`Target_Acc.`,
      .data$gene,
      .data$fasta_id,
      .data$header,
      .data$seq,
      .data$match_by
    )
  
  # Deduplicate by fasta_id (one entry per sequence ID)
  selected <- sel_tr |>
    dplyr::distinct(.data$fasta_id, .keep_all = TRUE)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 7) Write InterProScan FASTA and keymap outputs
  # ───────────────────────────────────────────────────────────────────────────
  
  # Write FASTA (wrapped at width=60 by default)
  aa <- Biostrings::AAStringSet(selected$seq)
  names(aa) <- selected$fasta_id
  
  Biostrings::writeXStringSet(
    aa,
    filepath = fa_out,
    format = "fasta",
    width = 60,
    compress = FALSE
  )
  
  # Write keymap TSV
  keymap <- selected |>
    dplyr::transmute(
      fasta_id,
      header,
      match_by,
      `Target_Acc.`,
      gene,
      Species
    )
  
  readr::write_tsv(keymap, keymap_out)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 8) Report results and return output objects
  # ───────────────────────────────────────────────────────────────────────────
  
  cat("FASTA written to: ", fa_out, "\n")
  cat("Keymap written to:", keymap_out, "\n")
  
  if (nrow(selected) == 0) {
    warning("No sequences were matched. Check Target_Acc. vs proteome headers (transcript:...).")
  }
  
  invisible(list(
    fa_out = fa_out,
    keymap_out = keymap_out,
    n_sequences = length(aa),
    keymap = keymap,
    selected = selected
  ))
}


# ─────────────────────────────────────────────────────────────────────────────
# 4) Species and file correspondence functions
# ─────────────────────────────────────────────────────────────────────────────


#' Build a per-species correspondence table requiring cDNA, pep, psRNATarget and GO terms
#'
#' Escanea cuatro directorios (cDNA, protein/pep, psRNATarget, GO terms), infiere la
#' clave de especie a partir de los nombres de archivo y devuelve **exclusivamente**
#' las especies presentes en los cuatro conjuntos (inner join estricto).
#'
#' Species key:
#' - cDNA / pep: prefijo antes del primer punto (e.g., `Arabidopsis_thaliana`
#'   de `Arabidopsis_thaliana.TAIR10.cdna.all.fa`).
#' - psRNATarget: prefijo antes del primer guion bajo (e.g., `Arabidopsis_thaliana`
#'   de `Arabidopsis_thaliana_psRNATarget...tsv`).
#' - GO terms: prefijo antes de `_GO_terms` (e.g., `Arabidopsis_thaliana`
#'   de `Arabidopsis_thaliana_GO_terms.txt`).
#'
#' @param dir_cdna   Directorio con FASTA cDNA.
#' @param dir_pep    Directorio con FASTA proteínas.
#' @param dir_psrna  Directorio con resultados psRNATarget (.tsv).
#' @param dir_go     Directorio con archivos de términos GO (uno por especie).
#' @param pattern_cdna  Regex para cDNA (por defecto `\\.cdna\\.all\\.fa$`).
#' @param pattern_pep   Regex para pep   (por defecto `\\.pep\\.all\\.fa$`).
#' @param pattern_psrna Regex para psRNATarget (por defecto `"_psRNATarget.*expect_le3\\.tsv$"`).
#' @param pattern_go    Regex para GO terms (por defecto `"_GO_terms\\.txt$"`).
#' @param on_duplicates Cómo tratar múltiples archivos por especie en un
#'   mismo directorio: `"first"` (default), `"error"`, `"all"`.
#'
#' @return Tibble con columnas:
#'   `species`, `cdna_path`, `pep_path`, `psRNAtarget_path`, `go_terms_path`,
#'   conteniendo solo especies presentes en **todos** los conjuntos.
#'
#' @keywords internal
#' @noRd
#' @importFrom tibble tibble
#' @importFrom dplyr arrange count group_by inner_join left_join slice_head ungroup rename
#' @importFrom purrr reduce
.build_species_file_table <- function(
    dir_cdna,
    dir_pep,
    dir_psrna,
    dir_go,
    pattern_cdna  = "\\.cdna\\.all\\.fa$",
    pattern_pep   = "\\.pep\\.all\\.fa$",
    pattern_psrna = "_psRNATarget.*expect_le3\\.tsv$",
    pattern_go    = "_GO_terms\\.txt$",
    on_duplicates = c("first", "error", "all")
) {
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Validate duplicate-handling mode
  # ───────────────────────────────────────────────────────────────────────────
  
  # Select how duplicated species files should be handled
  on_duplicates <- match.arg(on_duplicates)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Define species-name extraction helpers
  # ───────────────────────────────────────────────────────────────────────────
  
  # Extract species key from cDNA/pep filenames using text before first dot
  extract_species_dot <- function(basenames) {
    sub("\\..*$", "", basenames)
  }
  
  # Extract species key from psRNATarget filenames
  extract_species_psrna <- function(basenames) {
    
    # Primary rule: remove everything from "_psRNATarget" onwards
    s <- sub("_psRNATarget.*$", "", basenames)
    
    # Detect filenames where the primary rule did not match
    no_match <- s == basenames
    
    if (any(no_match)) {
      
      # Fallback rule: keep first two underscore-separated tokens
      two_tokens <- sub("^([A-Za-z]+_[A-Za-z]+).*$", "\\1", basenames[no_match])
      
      # Detect filenames where the fallback rule also failed
      still_no <- two_tokens == basenames[no_match]
      
      if (any(still_no)) {
        
        # Final fallback: keep text before first underscore
        two_tokens[still_no] <- sub("_.*$", "", basenames[no_match][still_no])
      }
      
      # Replace unresolved names with fallback species keys
      s[no_match] <- two_tokens
    }
    
    s
  }
  
  # Extract species key from GO term filenames
  extract_species_go <- function(basenames) {
    
    # Primary rule: remove everything from "_GO_terms" onwards
    s <- sub("_GO_terms.*$", "", basenames)
    
    # Detect filenames where the primary rule did not match
    no_match <- s == basenames
    
    if (any(no_match)) {
      
      # Fallback rule: keep first two underscore-separated tokens
      two_tokens <- sub("^([A-Za-z]+_[A-Za-z]+).*$", "\\1", basenames[no_match])
      
      # Detect filenames where the fallback rule also failed
      still_no <- two_tokens == basenames[no_match]
      
      if (any(still_no)) {
        
        # Final fallback: keep text before first underscore
        two_tokens[still_no] <- sub("_.*$", "", basenames[no_match][still_no])
      }
      
      # Replace unresolved names with fallback species keys
      s[no_match] <- two_tokens
    }
    
    s
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Build one species-to-file table per input source
  # ───────────────────────────────────────────────────────────────────────────
  
  # List files, extract species keys, and standardize the path column name
  make_tbl <- function(dir, pattern, colname, extractor_fn) {
    
    # List files matching the expected pattern
    files <- list.files(dir, pattern = pattern, full.names = TRUE)
    
    # Return an empty table if no files are found
    if (length(files) == 0) {
      return(tibble::tibble(species = character(), !!colname := character()))
    }
    
    # Extract basenames and infer species identifiers
    b <- basename(files)
    species <- extractor_fn(b)
    
    # Build source-specific table
    df <- tibble::tibble(species = species, path = files)
    
    # Keep the first file alphabetically when duplicated species are found
    if (on_duplicates == "first") {
      
      # Count duplicated species entries
      dupe_counts <- dplyr::count(df, species)
      
      if (any(dupe_counts$n > 1)) {
        message(sprintf(
          "[%s] %d species with multiple files; taking first alphabetically.",
          colname,
          sum(dupe_counts$n > 1)
        ))
      }
      
      # Sort by species and path, then keep first file per species
      df <- df |>
        dplyr::arrange(species, path) |>
        dplyr::group_by(species) |>
        dplyr::slice_head(n = 1L) |>
        dplyr::ungroup()
      
    } else if (on_duplicates == "error") {
      
      # Count duplicated species entries
      dupe_counts <- dplyr::count(df, species)
      
      # Stop if duplicated species are detected
      if (any(dupe_counts$n > 1)) {
        stop(sprintf(
          "[%s] Multiple files per species. Use on_duplicates = 'first' or 'all'.",
          colname
        ))
      }
    }
    
    # Rename generic path column to the source-specific path column
    dplyr::rename(df, !!colname := path)
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Create source-specific file tables
  # ───────────────────────────────────────────────────────────────────────────
  
  # Build cDNA file table
  cdna_tbl <- make_tbl(
    dir_cdna,
    pattern_cdna,
    "cdna_path",
    extract_species_dot
  )
  
  # Build protein/pep file table
  pep_tbl <- make_tbl(
    dir_pep,
    pattern_pep,
    "pep_path",
    extract_species_dot
  )
  
  # Build psRNATarget file table
  psrna_tbl <- make_tbl(
    dir_psrna,
    pattern_psrna,
    "psRNATarget_path",
    extract_species_psrna
  )
  
  # Build GO terms file table
  go_tbl <- make_tbl(
    dir_go,
    pattern_go,
    "go_terms_path",
    extract_species_go
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Keep only species present in all input sources
  # ───────────────────────────────────────────────────────────────────────────
  
  # Strict inner join across cDNA, pep, psRNATarget and GO tables
  purrr::reduce(
    list(cdna_tbl, pep_tbl, psrna_tbl, go_tbl),
    dplyr::inner_join,
    by = "species"
  ) |>
    dplyr::arrange(species)
}


# ─────────────────────────────────────────────────────────────────────────────
# 5) Multi-source master table construction
# ─────────────────────────────────────────────────────────────────────────────

#' Build the master table across cDNA, protein, psRNATarget, GO terms, and InterProScan
#'
#' Iterates over species discovered across the four input directories (cDNA,
#' protein, psRNATarget, and GO terms), reads per-species files, optionally
#' filters psRNATarget results by a provided miRNA vector, performs raw
#' many-to-many joins (no aggregation), binds all species together, and finally
#' appends InterProScan annotations by Transcript_id.
#'
#' The resulting table contains one row per combination of
#' (miRNA × target × GO term × InterProScan hit), preserving all original
#' relationships without collapsing duplicates.
#'
#' @param cdna_dir_path Character. Directory containing cDNA FASTA files.
#' @param pep_dir_path Character. Directory containing protein FASTA files.
#' @param psrnatarget_dir_path Character. Directory containing psRNATarget TSV files.
#' @param go_terms_dir_path Character. Directory containing GO terms TSV files.
#' @param interpro_tsv_path Character. File path to InterProScan TSV results.
#' @param interpro_keymap_path Character. File path to InterProScan keymap TSV.
#' @param mirna_vector Character vector of miRNA identifiers to retain. If NULL
#'   (default), no filtering is applied and all miRNAs are kept.
#' @param on_duplicates Character. One of c("first", "error", "all"). Passed to
#'   \code{.build_species_file_table()} to control how duplicated species entries
#'   are handled. Default is "first".
#'
#' @return A tibble with one row per (miRNA × target × GO term × InterProScan hit),
#'   including columns from psRNATarget, cDNA, GO terms, protein sequences, and
#'   InterProScan annotations. A \code{Species} column is added during row binding.
#'
#' @details
#' The workflow proceeds as follows:
#' \enumerate{
#'   \item Identify species present in all required data sources.
#'   \item Read per-species cDNA, protein, psRNATarget, and GO files.
#'   \item Optionally filter psRNATarget results by \code{mirna_vector}.
#'   \item Join datasets using transcript-based keys (many-to-many joins allowed).
#'   \item Combine all species into a single table.
#'   \item Append InterProScan annotations by \code{Transcript_id}.
#' }
#'
#' @examples
#' # Example: build table for family-specific miRNAs
#' # final_df <- build_master_table_all_sources(
#' #   cdna_dir_path        = ".../cDNA",
#' #   pep_dir_path         = ".../proteins",
#' #   psrnatarget_dir_path = ".../psRNATarget",
#' #   go_terms_dir_path    = ".../GO_terms",
#' #   interpro_tsv_path    = ".../interpro.tsv",
#' #   interpro_keymap_path = ".../keymap.tsv",
#' #   mirna_vector         = miR_vector_true_specific
#' # )
#'
#' # Example: build table without filtering miRNAs
#' # final_df_all <- build_master_table_all_sources(
#' #   cdna_dir_path        = ".../cDNA",
#' #   pep_dir_path         = ".../proteins",
#' #   psrnatarget_dir_path = ".../psRNATarget",
#' #   go_terms_dir_path    = ".../GO_terms",
#' #   interpro_tsv_path    = ".../interpro.tsv",
#' #   interpro_keymap_path = ".../keymap.tsv"
#' # )
build_master_table_all_sources <- function(cdna_dir_path, pep_dir_path, psrnatarget_dir_path,
                                           go_terms_dir_path, interpro_tsv_path, interpro_keymap_path,
                                           mirna_vector = NULL,
                                           on_duplicates = "first") {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Build species–file table (cDNA ∩ protein ∩ psRNATarget ∩ GO)
  # ─────────────────────────────────────────────────────────────────────────────
  species_info_paths <- .build_species_file_table(
    dir_cdna   = cdna_dir_path,
    dir_pep    = pep_dir_path,
    dir_psrna  = psrnatarget_dir_path,
    dir_go     = go_terms_dir_path,
    on_duplicates = on_duplicates
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) Iterate over species and read per-species files
  # ─────────────────────────────────────────────────────────────────────────────
  cdna_pep_psRNATarget_go_species_list <- list()
  
  for (i in seq_len(nrow(species_info_paths))) {
    
    # ─────────────────────────────────────────────────────────────────────────────
    # 2.1) Get file paths for current species
    # ─────────────────────────────────────────────────────────────────────────────
    species_id   <- species_info_paths$species[i]
    species_name <- gsub("_", " ", species_id)
    
    cdna_path        <- species_info_paths$cdna_path[i]
    pep_path         <- species_info_paths$pep_path[i]
    psRNAtarget_path <- species_info_paths$psRNATarget_path[i]
    go_terms_path    <- species_info_paths$go_terms_path[i]
    
    # ─────────────────────────────────────────────────────────────────────────────
    # 2.2) Read per-species files (no preprocessing)
    # ─────────────────────────────────────────────────────────────────────────────
    cdna_df        <- read_fasta_to_df(cdna_path, type = "cdna")
    pep_df         <- read_fasta_to_df(pep_path,  type = "pep")
    psRNATarget_df <- read_psRNATarget_results(psRNAtarget_path)
    GO_terms_df    <- read_go_terms_file(go_terms_path)
    
    # ─────────────────────────────────────────────────────────────────────────────
    # 2.3) Optional filter: keep only selected miRNAs
    # ─────────────────────────────────────────────────────────────────────────────
    if (!is.null(mirna_vector)) {
      psRNATarget_df <- psRNATarget_df %>%
        dplyr::filter(psRNATarget_miRNA %in% mirna_vector)
    }
    
    # ─────────────────────────────────────────────────────────────────────────────
    # 3) Join tables (row = miRNA × target × GO term)
    # ─────────────────────────────────────────────────────────────────────────────
    # Keys:
    # - cDNA ↔ psRNATarget: cdna_transcript_id == psRNATarget_Target_Acc.
    # - cDNA ↔ GO terms:    cdna_transcript_id == GO_transcript_id
    # - cDNA ↔ proteins:    cdna_transcript_id == prot_transcript_key
    
    cdna_pep_psRNATarget_go_species_df <- psRNATarget_df %>%
      dplyr::left_join(
        cdna_df,
        by = c("psRNATarget_Target_Acc." = "cdna_transcript_id")
      ) %>%
      dplyr::left_join(
        GO_terms_df,
        by = c("psRNATarget_Target_Acc." = "GO_transcript_id"),
        relationship = "many-to-many"
      ) %>%
      dplyr::left_join(
        pep_df,
        by = c("psRNATarget_Target_Acc." = "prot_transcript_key")
      ) %>%
      dplyr::rename(Transcript_id = "psRNATarget_Target_Acc.") %>%
      dplyr::select(-dplyr::any_of(c("Species.x", "Species.y")))
    
    cdna_pep_psRNATarget_go_species_list[[species_name]] <- cdna_pep_psRNATarget_go_species_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4) Bind all species into a single dataframe
  # ─────────────────────────────────────────────────────────────────────────────
  cdna_pep_psRNATarget_go_df <- dplyr::bind_rows(
    cdna_pep_psRNATarget_go_species_list,
    .id = "Species"
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5) Read InterProScan results and keymap
  # ─────────────────────────────────────────────────────────────────────────────
  interproscan_df <- read_InterProScan_results(
    tsv_in    = interpro_tsv_path,
    keymap_in = interpro_keymap_path
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6) Join InterProScan into the master table (by Transcript_id)
  # ─────────────────────────────────────────────────────────────────────────────
  interpro_cols_to_add <- setdiff(colnames(interproscan_df), "Transcript_id")
  
  cdna_pep_psRNATarget_go_interproscan_df <- cdna_pep_psRNATarget_go_df %>%
    dplyr::left_join(
      interproscan_df %>%
        dplyr::select(dplyr::all_of(c("Transcript_id", interpro_cols_to_add))),
      by = "Transcript_id",
      relationship = "many-to-many"
    )
  
  return(cdna_pep_psRNATarget_go_interproscan_df)
}

# ─────────────────────────────────────────────────────────────────────────────
# 6) Protein Domain RRI Analysis
# ─────────────────────────────────────────────────────────────────────────────

#' Run protein domain RRI analysis across species and plant families
#'
#' Quantifies protein domain occurrence among miRNA target genes/transcripts,
#' computes per-species Relative Regulatory Importance (RRI) scores, and summarizes
#' domain-level conservation and evolutionary stability across species and families.
#' It generates scatter plots using continuous scales for family conservation levels.
#'
#' @param interpro_df Dataframe. Integrated target annotation table containing
#'   InterProScan domain annotations. Must include columns \code{Species},
#'   \code{GO_gene_id}, \code{Transcript_id}, \code{db}, \code{ipr_acc}, and
#'   \code{ipr_desc}.
#' @param sp_names Dataframe. Species metadata table. Must contain columns
#'   \code{Species} and \code{Species_family}.
#' @param output_dir Character or \code{NULL}. Output directory where tables and
#'   plots will be saved. If \code{NULL}, no files are written.
#' @param dataset_label Character. Label used in plot titles and output filenames.
#' @param domain_db Character. InterProScan database to retain for the analysis,
#'   typically \code{"Pfam"}.
#' @param make_conservation_plot Logical. Whether to generate the conservation
#'   scatter plot (Species vs. Median RRI).
#' @param make_stability_plot Logical. Whether to generate the stability scatter
#'   plot (MAD vs. Median RRI).
#' @param save_tables Logical. Whether to save output summary tables as Excel
#'   files when \code{output_dir} is provided.
#' @param save_plots Logical. Whether to save generated plots as PDF files when
#'   \code{output_dir} is provided.
#' @param label_rri_threshold Numeric. Minimum median gene RRI value used to label
#'   domains in scatter plots.
#' @param plot_width Numeric. Width, in inches, for saved scatter PDFs.
#' @param plot_height Numeric. Height, in inches, for saved scatter PDFs.
#' @param color_plots Character. Hex color used as the high end of the continuous
#'   color gradient.
#'
#' @return Invisibly returns a list containing the dataset label, count tables,
#'   RRI summaries, and the generated ggplot objects.
#'
#' @importFrom dplyr filter select distinct left_join mutate group_by summarise
#'   arrange ungroup dense_rank desc n_distinct
#' @importFrom ggplot2 ggplot aes geom_point scale_fill_gradientn 
#'   scale_color_gradientn scale_size_continuous scale_x_continuous 
#'   scale_y_continuous labs theme_bw theme element_blank element_line 
#'   element_text margin expansion ggsave guide_colorbar guide_legend
#' @importFrom ggrepel geom_text_repel
#' @importFrom colorspace darken
#' @importFrom stats median mad
#' @importFrom writexl write_xlsx
#'
run_domain_rri_analysis <- function(
    interpro_df,
    sp_names,
    output_dir = NULL,
    dataset_label = "dataset",
    domain_db = "Pfam",
    make_conservation_plot = TRUE,
    make_stability_plot = TRUE,
    save_tables = TRUE,
    save_plots = TRUE,
    label_rri_threshold = 0.45,
    plot_width = 6,
    plot_height = 6,
    color_plots = "#43969D"
) {
  
  requireNamespace("dplyr", quietly = TRUE)
  requireNamespace("ggplot2", quietly = TRUE)
  requireNamespace("ggrepel", quietly = TRUE)
  requireNamespace("writexl", quietly = TRUE)
  requireNamespace("colorspace", quietly = TRUE)
  requireNamespace("scales", quietly = TRUE)
  
  required_cols <- c(
    "Species", "GO_gene_id", "Transcript_id",
    "db", "ipr_acc", "ipr_desc"
  )
  
  missing_cols <- setdiff(required_cols, colnames(interpro_df))
  
  if (length(missing_cols) > 0) {
    stop("Missing columns in interpro_df: ", paste(missing_cols, collapse = ", "))
  }
  
  if (!"Species_family" %in% colnames(sp_names)) {
    stop("sp_names must contain column: Species_family")
  }
  
  if (!is.null(output_dir)) {
    files_dir <- file.path(output_dir, "01-Files")
    plots_dir <- file.path(output_dir, "02-Plots")
    
    if (save_tables) dir.create(files_dir, recursive = TRUE, showWarnings = FALSE)
    if (save_plots)  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
  } else {
    save_tables <- FALSE
    save_plots <- FALSE
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1) Quantification of target genes/transcripts per protein domain
  # ─────────────────────────────────────────────────────────────────────────────
  
  df_counts <- interpro_df %>%
    dplyr::filter(
      db == domain_db,
      !is.na(ipr_acc),  ipr_acc  != "-",
      !is.na(ipr_desc), ipr_desc != "-"
    ) %>%
    dplyr::select(Species, GO_gene_id, Transcript_id, ipr_acc, ipr_desc) %>%
    dplyr::distinct() %>%
    dplyr::left_join(
      sp_names %>% dplyr::select(Species, Species_family),
      by = "Species"
    ) %>%
    dplyr::mutate(
      ipr_desc = ifelse(
        grepl("^Disease resistance", ipr_desc),
        "Disease resistance related domains",
        ipr_desc
      ),
      ipr_acc = ifelse(
        grepl("^Disease resistance", ipr_desc),
        "IPRXXXX",
        ipr_acc
      )
    ) %>%
    dplyr::group_by(Species, Species_family, ipr_acc, ipr_desc) %>%
    dplyr::summarise(
      n_genes = dplyr::n_distinct(GO_gene_id),
      n_transcripts = dplyr::n_distinct(Transcript_id),
      .groups = "drop"
    ) %>%
    dplyr::arrange(Species, dplyr::desc(n_genes))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2) RRI and MAD Calculation
  # ─────────────────────────────────────────────────────────────────────────────
  
  df_importance_rank <- df_counts %>%
    dplyr::group_by(Species) %>%
    dplyr::mutate(
      raw_rank_trans = dplyr::dense_rank(dplyr::desc(n_transcripts)),
      max_rank_species_trans = max(raw_rank_trans),
      rri_trans = ifelse(
        max_rank_species_trans > 1,
        (max_rank_species_trans - raw_rank_trans) /
          (max_rank_species_trans - 1),
        1.0
      ),
      
      raw_rank_genes = dplyr::dense_rank(dplyr::desc(n_genes)),
      max_rank_species_genes = max(raw_rank_genes),
      rri_genes = ifelse(
        max_rank_species_genes > 1,
        (max_rank_species_genes - raw_rank_genes) /
          (max_rank_species_genes - 1),
        1.0
      )
    ) %>%
    dplyr::ungroup()
  
  df_importance_domains <- df_importance_rank %>%
    dplyr::group_by(ipr_acc, ipr_desc) %>%
    dplyr::summarise(
      n_species = dplyr::n_distinct(Species),
      n_families = dplyr::n_distinct(Species_family),
      
      median_rri_trans = median(rri_trans, na.rm = TRUE),
      mad_rri_trans = mad(rri_trans, constant = 1.4826, na.rm = TRUE),
      median_transcripts = median(n_transcripts, na.rm = TRUE),
      total_transcripts = sum(n_transcripts, na.rm = TRUE),
      
      median_rri_genes = median(rri_genes, na.rm = TRUE),
      mad_rri_genes = mad(rri_genes, constant = 1.4826, na.rm = TRUE),
      median_genes = median(n_genes, na.rm = TRUE),
      total_genes = sum(n_genes, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      mad_rri_genes = ifelse(is.na(mad_rri_genes), 0, mad_rri_genes),
      mad_rri_trans = ifelse(is.na(mad_rri_trans), 0, mad_rri_trans)
    )
  
  data_stats <- df_importance_domains %>%
    dplyr::mutate(n_families_fact = as.factor(n_families))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3) Preparation for Continuous Scaling Plots
  # ─────────────────────────────────────────────────────────────────────────────
  
  all_family_levels <- sort(unique(data_stats$n_families))
  max_fam <- max(all_family_levels, na.rm = TRUE)
  
  # Filter data to include only records with >= 60% of max families
  df_importance_domains_ge_min <- df_importance_domains %>%
    dplyr::mutate(prop_families = n_families / max_fam) %>% 
    dplyr::filter(prop_families >= 0.6) %>%
    dplyr::arrange(prop_families)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4) Conservation Plot (Taxonomic Conservation vs RRI)
  # ─────────────────────────────────────────────────────────────────────────────
  
  plot1_conservation <- NULL
  requireNamespace("ggh4x", quietly = TRUE)
  
  if (make_conservation_plot && nrow(df_importance_domains_ge_min) > 0) {
    
    plot1_conservation <- ggplot2::ggplot(
      df_importance_domains_ge_min,
      ggplot2::aes(x = n_species, y = median_rri_genes)
    ) +
      ggplot2::geom_point(
        ggplot2::aes(
          fill = prop_families,
          color = prop_families, 
          size = prop_families
        ),
        shape = 21,
        stroke = 0.8,
        alpha = 0.8
      ) +
      ggplot2::scale_fill_gradientn(
        colors = c("#F1F4F5", color_plots),
        limits = c(0.6, 1),
        labels = scales::label_percent(),
        name = "Families",
        guide = ggplot2::guide_colorbar(order = 1)
      ) +
      ggplot2::scale_color_gradientn(
        colors = colorspace::darken(c("#F1F4F5", color_plots), 0.4),
        limits = c(0.6, 1),
        guide = "none"
      ) +
      ggplot2::scale_size_continuous(
        range = c(2, 7),
        limits = c(0.6, 1),
        labels = scales::label_percent(),
        name = "Families",
        guide = ggplot2::guide_legend(order = 2)
      ) +
      ggplot2::scale_y_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, by = 0.25),
        expand = ggplot2::expansion(mult = 0.05)
      ) +
      ggplot2::scale_x_continuous(
        breaks = seq(
          min(df_importance_domains_ge_min$n_species, na.rm = TRUE),
          max(df_importance_domains_ge_min$n_species, na.rm = TRUE),
          by = 1
        ),
        expand = ggplot2::expansion(add = c(0.6, 0.6))
      ) +
      ggrepel::geom_text_repel(
        data = subset(df_importance_domains_ge_min, median_rri_genes > label_rri_threshold),
        ggplot2::aes(label = ipr_desc),
        size = 3.5,
        fontface = "italic",
        max.overlaps = 40,
        box.padding = 0.8,
        segment.color = "grey50"
      ) +
      ggplot2::labs(
        title = paste0("Regulatory Priority Across Plant Species - ", dataset_label),
        x = "Taxonomic Conservation (Number of Species)",
        y = "Relative Regulatory Importance Index (RRI)"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.35),
        legend.position = "right",
        legend.title = ggplot2::element_text(face = "bold")
      )  +
      ggh4x::force_panelsizes(rows = ggplot2::unit(plot_height, "in"),
                              cols = ggplot2::unit(plot_width, "in"))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5) Stability Plot (Variability vs RRI)
  # ─────────────────────────────────────────────────────────────────────────────
  
  plot2_stability <- NULL
  
  if (make_stability_plot && nrow(df_importance_domains_ge_min) > 0) {
    
    plot2_stability <- ggplot2::ggplot(
      df_importance_domains_ge_min,
      ggplot2::aes(x = mad_rri_genes, y = median_rri_genes)
    ) +
      ggplot2::geom_point(
        ggplot2::aes(
          fill = prop_families,
          color = prop_families,
          size = prop_families
        ),
        shape = 21,
        stroke = 0.8,
        alpha = 0.7
      ) +
      ggplot2::scale_fill_gradientn(
        colors = c("#F1F4F5", color_plots),
        limits = c(0.6, 1),
        labels = scales::label_percent(),
        name = "Families",
        guide = ggplot2::guide_colorbar(order = 1)
      ) +
      ggplot2::scale_color_gradientn(
        colors = colorspace::darken(c("#F1F4F5", color_plots), 0.4),
        limits = c(0.6, 1),
        guide = "none"
      ) +
      ggplot2::scale_size_continuous(
        range = c(2, 7),
        limits = c(0.6, 1),
        labels = scales::label_percent(),
        name = "Families",
        guide = ggplot2::guide_legend(order = 2)
      ) +
      ggplot2::scale_x_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, by = 0.25),
        expand = ggplot2::expansion(mult = 0.05)
      ) +
      ggplot2::scale_y_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, by = 0.25),
        expand = ggplot2::expansion(mult = 0.05)
      ) +
      ggrepel::geom_text_repel(
        data = subset(df_importance_domains_ge_min, median_rri_genes > label_rri_threshold),
        ggplot2::aes(label = ipr_desc),
        size = 3.5,
        fontface = "italic",
        max.overlaps = 40,
        box.padding = 0.8,
        segment.color = "grey50"
      ) +
      ggplot2::labs(
        title = paste0("Evolutionary Robustness of miRNA Targets - ", dataset_label),
        x = "Inter-species Variability (MAD of RRI)",
        y = "Relative Regulatory Importance Index (RRI)"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.35),
        legend.position = "right",
        plot.margin = ggplot2::margin(10, 10, 10, 10),
        legend.title = ggplot2::element_text(face = "bold")
      ) +
      ggh4x::force_panelsizes(rows = ggplot2::unit(plot_height, "in"),
                              cols = ggplot2::unit(plot_width, "in"))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6) Save results
  # ─────────────────────────────────────────────────────────────────────────────
  
  if (save_tables && !is.null(output_dir)) {
    writexl::write_xlsx(df_counts, path = file.path(files_dir, paste0("01-Protein_domains_ngenes_count_", dataset_label, ".xlsx")))
    writexl::write_xlsx(data_stats, path = file.path(files_dir, paste0("02-Protein_domains_rri_mad_", dataset_label, ".xlsx")))
    writexl::write_xlsx(df_importance_domains_ge_min, path = file.path(files_dir, paste0("03-Protein_domains_filtered_summary_", dataset_label, ".xlsx")))
  }
  
  if (save_plots && !is.null(output_dir)) {
    if (!is.null(plot1_conservation)) {
      ggplot2::ggsave(filename = file.path(plots_dir, paste0("01-Plot_conservation_", dataset_label, ".pdf")),
                      plot = plot1_conservation, height = (plot_height+4), width = (plot_width + 4))
    }
    if (!is.null(plot2_stability)) {
      ggplot2::ggsave(filename = file.path(plots_dir, paste0("02-Plot_stability_", dataset_label, ".pdf")),
                      plot = plot2_stability, height = (plot_height+4), width = (plot_width + 4))
    }
  }
  
  invisible(list(
    dataset_label = dataset_label,
    df_counts = df_counts,
    df_importance_rank = df_importance_rank,
    df_importance_domains = df_importance_domains,
    df_importance_domains_ge_min = df_importance_domains_ge_min,
    plots = list(
      conservation = plot1_conservation,
      stability = plot2_stability
    )
  ))
}


# ─────────────────────────────────────────────────────────────────────────────
# 7) Protein Domain Enrichment Analysis
# ─────────────────────────────────────────────────────────────────────────────

#' Run Fisher exact test (one-vs-rest) for a single species-domain-group combination
#'
#' Builds a 2x2 contingency table comparing the number of genes containing a
#' given protein domain in a focal miRNA group versus all other groups combined,
#' for a specific species. The function then performs Fisher’s exact test to
#' evaluate whether the domain is significantly enriched in the focal group.
#'
#' @param sp Character. Species identifier.
#' @param dom Character. Protein domain description (ipr_desc).
#' @param target_group Character. Focal miRNA group to test.
#' @param domain_per_species Dataframe. Domain counts per species, domain, and group.
#' @param bg_per_species Dataframe. Background gene counts per species and group.
#' @param group_names Character vector. All available miRNA groups.
#'
#' @return A dataframe with Fisher test results for the given combination:
#'   species, domain, focal group, odds ratio, p-value, confidence intervals,
#'   and raw counts used in the contingency table. Returns NULL if the test
#'   cannot be performed.
#'
#' @details
#' The function constructs a 2x2 contingency table:
#' \itemize{
#'   \item Rows: focal group vs all other groups combined
#'   \item Columns: genes with the domain vs genes without the domain
#' }
#' Fisher's exact test is used because counts are often small or sparse.
#'
#' @keywords internal
#' @noRd
run_fisher_one_vs_rest <- function(sp, dom, target_group,
                                   domain_per_species,
                                   bg_per_species,
                                   group_names) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Define comparison groups (target vs rest)
  # ───────────────────────────────────────────────────────────────────────────
  
  # Groups used as reference (all groups except the focal one)
  other_groups <- setdiff(group_names, target_group)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Helper: extract counts for a given group
  # ───────────────────────────────────────────────────────────────────────────
  
  # Internal helper: extracts counts for a given group and returns
  # a row with genes with domain, genes without domain, and total background
  get_row <- function(g) {
    
    # Retrieve number of genes carrying the domain for this species and group
    d <- domain_per_species %>%
      dplyr::filter(
        Species == sp,
        ipr_desc == dom,
        group == g
      )
    
    # Retrieve total gene background for this species and group
    bg <- bg_per_species %>%
      dplyr::filter(
        Species == sp,
        group == g
      ) %>%
      dplyr::pull(bg_genes)
    
    # If no background exists for this combination, the test cannot be run
    if (length(bg) == 0) return(NULL)
    
    # If the domain is absent in this group/species, set count to 0
    w <- if (nrow(d) > 0) d$domain_genes[1] else 0
    
    data.frame(
      group   = g,
      with    = w,        # genes carrying the domain
      without = bg - w,   # genes not carrying the domain
      bg      = bg        # total background genes
    )
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Extract counts for focal and reference groups
  # ───────────────────────────────────────────────────────────────────────────
  
  # Extract counts for the focal group
  target <- get_row(target_group)
  
  # If no background exists for the focal group, skip this test
  if (is.null(target)) return(NULL)
  
  # Extract counts for each reference group and stack into a single table
  others <- lapply(other_groups, get_row) %>%
    dplyr::bind_rows()
  
  # If no reference group has background, skip this test
  if (nrow(others) == 0) return(NULL)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Collapse reference groups (one-vs-rest setup)
  # ───────────────────────────────────────────────────────────────────────────
  
  # Collapse all reference groups into a single row by summing their counts
  others_sum <- data.frame(
    with    = sum(others$with),
    without = sum(others$without),
    bg      = sum(others$bg)
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Build contingency table
  # ───────────────────────────────────────────────────────────────────────────
  
  # Build the 2x2 contingency table:
  # rows = focal group vs rest, columns = with domain vs without domain
  mat <- matrix(
    c(
      target$with,     target$without,
      others_sum$with, others_sum$without
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c(target_group, "Others"),
      c("With", "Without")
    )
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Run Fisher exact test
  # ───────────────────────────────────────────────────────────────────────────
  
  # Run Fisher's exact test; returns NULL if the test fails for any reason
  ft <- tryCatch(
    stats::fisher.test(mat, simulate.p.value = FALSE),
    error = function(e) NULL
  )
  
  if (is.null(ft)) return(NULL)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 7) Format and return results
  # ───────────────────────────────────────────────────────────────────────────
  
  # Return a single row with test results and the original counts
  data.frame(
    Species      = sp,
    ipr_desc     = dom,
    group        = target_group,
    comparison   = paste(target_group, "vs Others"),
    odds_ratio   = as.numeric(ft$estimate),
    p_value      = ft$p.value,
    ci_low       = ft$conf.int[1],
    ci_high      = ft$conf.int[2],
    genes_group  = target$with,
    genes_rest   = others_sum$with,
    bg_group     = target$bg,
    bg_rest      = others_sum$bg
  )
}

#' Fisher exact test for domain enrichment per species across miRNA groups
#'
#' For each combination of species, protein domain, and miRNA group, builds a
#' 2x2 contingency table (genes with/without domain, focal group vs rest) and
#' runs Fisher's exact test to detect domains significantly enriched in one
#' group compared to the others. Produces per-species results, a consistency
#' summary across species, and one heatmap per group.
#'
#' @param interpro_list A named list of dataframes, one per miRNA group
#'   (e.g. Generalist, Intermediate, FamilySpecific). Each dataframe must
#'   contain at minimum the columns: Species, GO_gene_id, Transcript_id,
#'   db, ipr_acc, ipr_desc.
#' @param sp_names A dataframe with at least two columns: Species and
#'   Species_family. Used to annotate domains with taxonomic family.
#' @param output_dir Character or NULL. If provided, results are saved under
#'   output_dir/ConvergencePerSpecies/01-Files and .../02-Plots. If NULL,
#'   nothing is saved to disk. Default NULL.
#' @param domain_db Character. Name of the domain database to use for
#'   filtering. Must match values in the db column of the input dataframes.
#'   Default "Pfam".
#' @param save_tables Logical. Whether to save result tables as .xlsx files.
#'   Ignored if output_dir is NULL. Default TRUE.
#' @param save_plots Logical. Whether to save heatmap plots as PDF files.
#'   Ignored if output_dir is NULL. Default TRUE.
#' @param plot_width Numeric. Width of saved plots in inches. Default 12.
#' @param plot_height Numeric. Height of saved plots in inches. Default 8.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 0.} Genes assigned to more than one group within the same
#' species are detected and removed to ensure mutually exclusive group
#' membership before any analysis.
#'
#' \strong{Step 1.} Domain counts per species and group are built from the
#' cleaned input, counting distinct genes per domain. All domains matching
#' the pattern "^Disease resistance" are collapsed into a single category
#' to avoid artificial inflation from highly similar annotations.
#'
#' \strong{Step 2.} The total number of target genes per species and group
#' (background) is computed for use as the denominator in Fisher tests.
#'
#' \strong{Step 3.} Domain-level gene counts are aggregated per species,
#' domain, and group to prepare the input for the Fisher test.
#'
#' \strong{Step 4.} For each combination of species, domain, and focal group,
#' a one-vs-rest Fisher exact test is run. The focal group is compared against
#' all other groups combined. Fisher's exact test is used instead of
#' chi-squared because the majority of domain x species x group combinations
#' have very low counts or zero cells, violating the minimum expected count
#' assumption of chi-squared. P-values are corrected globally using the
#' Benjamini-Hochberg method.
#'
#' \strong{Step 5.} A consistency summary is computed per domain and group,
#' counting in how many species each domain is significantly enriched or
#' depleted, and reporting the median odds ratio across species.
#'
#' \strong{Step 6.} One heatmap is produced per group showing the top 20
#' most consistently enriched domains. Color intensity reflects the log2
#' odds ratio magnitude; grey cells indicate non-significant results.
#' Color scales are group-specific but share a common range across plots
#' for comparability.
#'
#' @return Invisibly returns a named list with the following elements:
#' \describe{
#'   \item{counts_list}{Named list of dataframes with domain counts per
#'     species, one per group.}
#'   \item{bg_per_species}{Dataframe with total background genes per species
#'     and group.}
#'   \item{domain_per_species}{Dataframe with domain gene counts per species,
#'     domain, and group.}
#'   \item{fisher_one_vs_rest}{Dataframe with full Fisher test results for all
#'     species x domain x group combinations, including odds ratio, p-value,
#'     adjusted p-value, and confidence intervals.}
#'   \item{enriched_one_vs_rest}{Subset of fisher_one_vs_rest filtered to
#'     significant results with odds ratio > 1.}
#'   \item{consistency_summary}{Dataframe summarising per domain and group the
#'     number of species with significant enrichment, number with significant
#'     depletion, median odds ratio, and percentage of species enriched.}
#'   \item{plots}{Named list of ggplot2 objects, one heatmap per group.}
#' }
#'
#' @examples
#' # res <- run_domain_enrichment_per_species(
#' #   interpro_list = list(
#' #     Generalist     = df_generalist,
#' #     Intermediate   = df_intermediate,
#' #     FamilySpecific = df_familyspecific
#' #   ),
#' #   sp_names   = sp_names_df,
#' #   output_dir = "/path/to/output",
#' #   domain_db  = "Pfam"
#' # )
#' #
#' # res$consistency_summary
#' # res$plots[["Generalist"]]
#' 
run_domain_enrichment_per_species <- function(
    interpro_list,
    sp_names,
    species_order,
    output_dir = NULL,
    domain_db  = "Pfam",
    save_tables = TRUE,
    save_plots  = TRUE,
    plot_width  = 12,
    plot_height = 8,
    col_group = c("Generalist" = "#af82e0",
                  "Intermediate" = "#e082b5",
                  "FamilySpecific" = "#56b5bc"
    )
) {
  
  requireNamespace("dplyr",   quietly = TRUE)
  requireNamespace("tidyr",   quietly = TRUE)
  requireNamespace("ggplot2", quietly = TRUE)
  requireNamespace("writexl", quietly = TRUE)
  requireNamespace("purrr", quietly = TRUE)
  requireNamespace("scales", quietly = TRUE)
  
  if (!is.null(output_dir)) {
    files_dir <- file.path(output_dir, "ConvergencePerSpecies", "01-Files")
    plots_dir <- file.path(output_dir, "ConvergencePerSpecies", "02-Plots")
    if (save_tables) dir.create(files_dir, recursive = TRUE, showWarnings = FALSE)
    if (save_plots)  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
  } else {
    save_tables <- FALSE
    save_plots  <- FALSE
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Remove genes assigned to more than one group
  # ───────────────────────────────────────────────────────────────────────────
  
  # Get the group names
  group_names <- names(interpro_list)
  
  # Convert list to long format
  interpro_long <- purrr::imap_dfr(interpro_list, ~ .x %>%
                                     dplyr::mutate(group = .y)
  )
  
  # Detect overlapping genes (present in >1 group per species)
  overlap_genes <- interpro_long %>%
    dplyr::filter(!is.na(GO_gene_id), GO_gene_id != "") %>%
    dplyr::distinct(Species, GO_gene_id, group) %>%
    dplyr::count(Species, GO_gene_id, name = "n_groups") %>%
    dplyr::filter(n_groups > 1)
  
  # Summary (optional, for reporting)
  overlap_summary <- overlap_genes %>%
    dplyr::count(Species, name = "removed_genes") %>%
    dplyr::arrange(dplyr::desc(removed_genes))
  
  # Remove overlapping genes
  interpro_long_exclusive <- interpro_long %>%
    dplyr::anti_join(overlap_genes, by = c("Species", "GO_gene_id"))
  
  # Rebuild list (CORRECT mapping group -> data)
  interpro_list_exclusive <- interpro_long_exclusive %>%
    dplyr::ungroup() %>%
    split(.$group)
  
  # Ensure same order as original group_names
  interpro_list_exclusive <- interpro_list_exclusive[group_names]
  
  # Remove group column inside each dataframe
  interpro_list_exclusive <- lapply(interpro_list_exclusive, function(df) {
    df %>% dplyr::select(-group)
  })
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Build domain counts per species per group
  # ───────────────────────────────────────────────────────────────────────────
  
  build_df_counts <- function(interpro_df, group_label) {
    interpro_df %>%
      dplyr::filter(
        db == domain_db,
        !is.na(ipr_acc),  ipr_acc  != "-",
        !is.na(ipr_desc), ipr_desc != "-"
      ) %>%
      dplyr::select(Species, GO_gene_id, Transcript_id, ipr_acc, ipr_desc) %>%
      dplyr::distinct() %>%
      dplyr::left_join(
        sp_names %>% dplyr::select(Species, Species_family),
        by = "Species"
      ) %>%
      dplyr::mutate(
        ipr_desc = ifelse(
          grepl("^Disease resistance", ipr_desc),
          "Disease resistance related domains",
          ipr_desc
        ),
        ipr_acc = ifelse(
          grepl("^Disease resistance", ipr_desc),
          "IPRXXXX",
          ipr_acc
        )
      ) %>%
      dplyr::group_by(Species, Species_family, ipr_acc, ipr_desc) %>%
      dplyr::summarise(
        n_genes       = dplyr::n_distinct(GO_gene_id),
        n_transcripts = dplyr::n_distinct(Transcript_id),
        .groups = "drop"
      ) %>%
      dplyr::mutate(group = group_label)
  }
  
  counts_list <- lapply(group_names, function(g) {
    build_df_counts(interpro_list_exclusive[[g]], g)
  })
  names(counts_list) <- group_names
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Background per species per group
  # ───────────────────────────────────────────────────────────────────────────
  
  bg_per_species <- lapply(group_names, function(g) {
    interpro_list_exclusive[[g]] %>%
      dplyr::filter(!is.na(GO_gene_id)) %>%
      dplyr::distinct(Species, GO_gene_id) %>%
      dplyr::count(Species, name = "bg_genes") %>%
      dplyr::mutate(group = g)
  }) %>%
    dplyr::bind_rows()

  # ───────────────────────────────────────────────────────────────────────────
  # 4) Domain genes per species per group
  # ───────────────────────────────────────────────────────────────────────────
  
  domain_per_species <- lapply(group_names, function(g) {
    counts_list[[g]] %>%
      dplyr::group_by(Species, ipr_desc) %>%
      dplyr::summarise(
        domain_genes = sum(n_genes),
        .groups = "drop"
      ) %>%
      dplyr::mutate(group = g)
  }) %>%
    dplyr::bind_rows()
  
  all_domains <- unique(domain_per_species$ipr_desc)
  all_species <- unique(domain_per_species$Species)
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Fisher one-vs-rest per species per domain per group
  # ───────────────────────────────────────────────────────────────────────────
  
  # Iterate over all combinations of species x domain x group
  # and stack results into a single table
  fisher_one_vs_rest <- lapply(all_species, function(sp) {
    lapply(all_domains, function(dom) {
      lapply(group_names, function(g) {
        run_fisher_one_vs_rest(
          sp, dom, g,
          domain_per_species = domain_per_species,
          bg_per_species     = bg_per_species,
          group_names        = group_names
        )
      }) %>%
        dplyr::bind_rows()
    }) %>%
      dplyr::bind_rows()
  }) %>%
    dplyr::bind_rows() %>%
    dplyr::mutate(
      # Global multiple testing correction across all tests using BH method
      p_adj       = stats::p.adjust(p_value, method = "BH"),
      significant = p_adj < 0.05,
      # Indicates whether enrichment goes towards the focal group or the rest
      direction   = ifelse(odds_ratio > 1, group, "Others"),
      # Proportion of genes carrying the domain relative to background
      prop_group  = genes_group / bg_group,
      prop_rest   = genes_rest  / bg_rest,
      # OR in log2 scale, clamped to avoid extreme values caused by zero cells
      log2_or     = log2(pmin(pmax(odds_ratio, 0.01), 100))
    ) %>%
    dplyr::arrange(p_adj)
  
  enriched_one_vs_rest <- fisher_one_vs_rest %>%
    dplyr::filter(significant, odds_ratio > 1)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6) Consistency summary per domain and group
  # ───────────────────────────────────────────────────────────────────────────
  
  consistency_summary <- fisher_one_vs_rest %>%
    dplyr::group_by(ipr_desc, group) %>%
    dplyr::summarise(
      n_species_tested = dplyr::n(),
      n_sig_enriched   = sum(significant & odds_ratio > 1, na.rm = TRUE),
      n_sig_depleted   = sum(significant & odds_ratio < 1, na.rm = TRUE),
      median_or        = median(odds_ratio[is.finite(odds_ratio)], na.rm = TRUE),
      pct_sig_enriched = round(100 * n_sig_enriched / n_species_tested, 1),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      group,
      dplyr::desc(n_sig_enriched),
      dplyr::desc(median_or)
    )

  
  # ───────────────────────────────────────────────────────────────────────────
  # 7) Heatmap
  # ───────────────────────────────────────────────────────────────────────────
  
  # Select all domains significantly enriched in at least one
  # species/group combination
  enriched_domains <- consistency_summary %>%
    dplyr::filter(n_sig_enriched > 0) %>%
    dplyr::pull(ipr_desc) %>%
    unique()
  
  # Order domains according to the group where they show the
  # highest number of significantly enriched species
  domain_order_consistency <- consistency_summary %>%
    dplyr::filter(ipr_desc %in% enriched_domains) %>%
    dplyr::group_by(ipr_desc) %>%
    dplyr::slice_max(n_sig_enriched, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(group = factor(group, levels = group_names)) %>%
    dplyr::arrange(group, dplyr::desc(n_sig_enriched)) %>%
    dplyr::pull(ipr_desc)
  
  # Prepare dataframe: one row per domain x species x group
  # keeping only domains significantly enriched in at least one
  # species/group combination
  heatmap_full_df <- fisher_one_vs_rest %>%
    dplyr::filter(ipr_desc %in% enriched_domains) %>%
    dplyr::mutate(
      
      # Fill value: absolute log2(OR) for significantly enriched
      # domains (OR > 1). Non-significant cells are shown in grey.
      fill_val = dplyr::if_else(
        significant & odds_ratio > 1,
        abs(log2_or),
        NA_real_
      ),
      
      ipr_desc  = factor(ipr_desc, levels = rev(domain_order_consistency)),
      group     = factor(group, levels = group_names),
      column_id = paste(group, Species, sep = "\n")
    )
  
  # 1. Filter the predefined taxonomic species_order to keep only present species
  existing_species <- species_order[species_order %in% unique(heatmap_full_df$Species)]
  
  # 2. Factorize column_id using the taxonomic levels
  heatmap_full_df <- heatmap_full_df %>%
    dplyr::mutate(Species = factor(Species, levels = existing_species))
  
  # 3. Global OR limit shared across all heatmaps for comparable
  # color intensity scaling
  or_limit <- max(abs(heatmap_full_df$fill_val), na.rm = TRUE)
  
  # Build one heatmap per group
  heatmap_plots <- lapply(group_names, function(g) {
    
    df_g <- heatmap_full_df %>%
      dplyr::filter(group == g)
    
    ggplot2::ggplot(
      df_g,
      ggplot2::aes(
        x    = Species,
        y    = ipr_desc,
        fill = fill_val
      )
    ) +
      ggplot2::geom_tile(
        color     = "white",
        linewidth = 0.3
      ) +
      ggplot2::scale_fill_gradient(
        low      = scales::alpha(col_group[g], 0.15),
        high     = col_group[g],
        na.value = "grey90",
        name     = "log2(OR)",
        limits   = c(0, or_limit)
      ) +
      ggplot2::labs(
        title    = g,
        subtitle = "Color intensity = OR magnitude | Grey = NS",
        x        = NULL,
        y        = NULL
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        axis.text.x     = ggplot2::element_text(
          angle  = 60,
          hjust  = 1,
          size   = 7,
          color  = "black"
        ),
        axis.text.y     = ggplot2::element_text(face = "italic", size = 9, color = "black"),
        strip.text      = ggplot2::element_text(face = "bold"),
        legend.position = "right",
        panel.grid      = ggplot2::element_blank()
      ) +
      ggh4x::force_panelsizes(rows = ggplot2::unit(plot_height, "in"),
                              cols = ggplot2::unit(plot_width, "in"))
  })
  
  # Name the list for easy access
  names(heatmap_plots) <- group_names
  
  # ───────────────────────────────────────────────────────────────────────────
  # 8) Save
  # ───────────────────────────────────────────────────────────────────────────
  
  if (save_tables) {
    writexl::write_xlsx(
      fisher_one_vs_rest,
      file.path(files_dir, "01-Fisher_one_vs_rest_per_species.xlsx")
    )
    
    writexl::write_xlsx(
      enriched_one_vs_rest,
      file.path(files_dir, "02-Enriched_one_vs_rest_only.xlsx")
    )
    
    writexl::write_xlsx(
      consistency_summary,
      file.path(files_dir, "03-Consistency_summary_one_vs_rest.xlsx")
    )
    
    writexl::write_xlsx(
      bg_per_species,
      file.path(files_dir, "04-Background_per_species.xlsx")
    )
    
    writexl::write_xlsx(
      domain_per_species,
      file.path(files_dir, "05-Domain_counts_per_species.xlsx")
    )
  }
  
  if (save_plots) {
    for (g in group_names) {
      ggplot2::ggsave(
        filename = file.path(plots_dir, paste0("Heatmap_", g, ".pdf")),
        plot     = heatmap_plots[[g]],
        device   = "pdf",
        height = (plot_height + 4),
        width = (plot_width + 4)
      )
    }
  }
  
  invisible(list(
    counts_list          = counts_list,
    bg_per_species       = bg_per_species,
    domain_per_species   = domain_per_species,
    fisher_one_vs_rest   = fisher_one_vs_rest,
    enriched_one_vs_rest = enriched_one_vs_rest,
    consistency_summary  = consistency_summary,
    plots                = heatmap_plots
  ))
}
