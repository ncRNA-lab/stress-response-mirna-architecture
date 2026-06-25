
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
  library(colorspace)
  library(igraph)
})
# ═════════════════════════════════════════════════════════════════════════════
#                                  FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════

# ─────────────────────────────────────────────────────────────────────────────
# 0) Core utilities and small helpers
# ─────────────────────────────────────────────────────────────────────────────

.color_to_rgb <- function(col) {
  col <- trimws(col)
  if (is.na(col) || col == "") return(c(NA_real_, NA_real_, NA_real_))
  
  if (str_starts(col, "#")) return(as.numeric(.hex_to_rgb(col)))
  if (str_detect(col, "^rgba?\\(")) return(.rgb_string_to_rgb(col))
  
  stop("Color no soportado (usa #RRGGBB o rgb/rgba): ", col)
}

.hex_to_rgb <- function(hex) {
  hex <- toupper(trimws(hex))
  if (!str_starts(hex, "#")) stop("Color hex debe empezar con '#': ", hex)
  hex <- str_remove(hex, "^#")
  
  # Soporta #RGB -> #RRGGBB
  if (nchar(hex) == 3) {
    hex <- paste0(str_sub(hex, 1, 1), str_sub(hex, 1, 1),
                  str_sub(hex, 2, 2), str_sub(hex, 2, 2),
                  str_sub(hex, 3, 3), str_sub(hex, 3, 3))
  }
  
  if (nchar(hex) != 6) stop("Formato hex no soportado: #", hex)
  
  r <- strtoi(str_sub(hex, 1, 2), base = 16L)
  g <- strtoi(str_sub(hex, 3, 4), base = 16L)
  b <- strtoi(str_sub(hex, 5, 6), base = 16L)
  c(r, g, b)
}

.rgb_to_hex <- function(rgb) {
  if (any(is.na(rgb))) return(NA_character_)
  rgb <- pmin(pmax(round(rgb), 0), 255)
  sprintf("#%02X%02X%02X", rgb[1], rgb[2], rgb[3])
}

.mix_rgb <- function(rgb1, rgb2, w = 0.5) {
  # mezcla: w*rgb1 + (1-w)*rgb2
  w <- pmin(pmax(w, 0), 1)
  w * rgb1 + (1 - w) * rgb2
}

# --- Helper: pretty label for tooltip ---
.pretty_orthology_label <- function(suffix) {
  switch(
    suffix,
    crossfam = "cross-family",
    nonbryo  = "non-bryo",
    nonchlam = "non-chlam",
    suffix
  )
}

#' Null-coalescing operator
#'
#' Returns `a` unless it is `NULL`, in which case returns `b`.
#'
#' @param a,b Any R objects, where `a` may be `NULL`.
#'
#' @return `a` if not `NULL`, otherwise `b`.
#'
#' @examples
#' NULL %||% 5    # 5
#' "x" %||% "y"   # "x"
#'
#' @keywords internal
#' @noRd
`%||%` <- function(a,b) if (is.null(a)) b else a


#' Extract the miRNA family identifier from a miRNA name
#'
#' Parses a miRNA name and returns the canonical family code, defined as the
#' \code{"miR"} prefix followed by the numeric part only — stripping any
#' trailing letters, arm suffixes (\code{-5p}, \code{-3p}), or version
#' suffixes (\code{.1}, \code{.2}, etc.).
#'
#' @param x Character vector of miRNA identifiers.
#'
#' @return A character vector of the same length as \code{x} containing the
#'   family code (e.g. \code{"miR1144a.1"} → \code{"miR1144"},
#'   \code{"miR1151a-5p"} → \code{"miR1151"}, \code{"miR906-3p"} →
#'   \code{"miR906"}). Returns \code{NA} where no match is found.
#'
#' @examples
#' extract_family(c("miR1144a.1", "miR1151a-5p", "miR906-3p"))
#' # [1] "miR1144" "miR1151" "miR906"
extract_family <- function(x) {
  stringr::str_extract(x, "miR[0-9]+")
}

#' Convert a miRNA identifier to its species-prefixed miRBase name
#'
#' Prepends the species code to a miRNA identifier, producing the format used
#' as sequence names in the miRBase FASTA file (e.g. with prefix \code{"ppt"},
#' \code{"miR319"} → \code{"ppt-miR319"}).
#'
#' @param x Character vector of miRNA identifiers without species prefix.
#' @param species_prefix Character scalar. Species prefix to prepend
#'   (e.g. \code{"cre"}, \code{"ppt"}, \code{"ath"}). Default \code{"cre"}.
#'
#' @return A character vector of the same length as \code{x} with
#'   \code{"<species_prefix>-"} prepended to each element.
to_species <- function(x, species_prefix = "cre") {
  paste0(species_prefix, "-", x)
}


#' Look up the RNA sequence of a miRNA in a miRBase object
#'
#' Converts the miRNA identifier to its species-prefixed miRBase name via
#' \code{to_species}, then retrieves the corresponding sequence from a
#' \code{RNAStringSet} object previously loaded from miRBase.
#'
#' @param miR Character scalar. A single miRNA identifier (e.g.
#'   \code{"miR319"}).
#' @param mirbase A named \code{RNAStringSet} whose names are miRBase
#'   identifiers in \code{"<prefix>-miRXXX"} format.
#' @param species_prefix Character scalar. Species prefix passed to
#'   \code{to_species}. Default \code{"cre"}.
#'
#' @return A single character string with the RNA sequence, or
#'   \code{NA_character_} if the identifier is not found in \code{mirbase}.
#'
#' @examples
#' # mirbase <- Biostrings::readRNAStringSet("mature.fa")
#' # lookup_seq("miR319", mirbase, species_prefix = "ppt")
lookup_seq <- function(miR, mirbase, species_prefix = "cre") {
  id      <- to_species(miR, species_prefix)
  matches <- grep(paste0("^", id), names(mirbase), value = TRUE)
  if (length(matches) > 0) {
    as.character(mirbase[[matches[1]]])
  } else {
    NA_character_
  }
}


#' Add plant family information to a species-level table
#'
#' Adds plant family metadata to an input data frame by joining it with a
#' species metadata table.
#'
#' @param df Data frame or tibble. Input table containing a \code{Species}
#'   column.
#' @param sp_names Data frame or tibble. Species metadata table containing
#'   columns \code{Species} and \code{Species_family}.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Selects species names and plant family information from
#' \code{sp_names}.
#'
#' \strong{Step 2.} Joins the selected plant family metadata onto \code{df}
#' using the \code{Species} column.
#'
#' @return A data frame or tibble equivalent to \code{df}, with an added
#' \code{Species_family} column when matching species are found.
#'
#' @examples
#' # df_with_family <- add_family(
#' #   df       = mirna_targets_specific,
#' #   sp_names = sp_names
#' # )
#' #
#' # head(df_with_family)
add_family <- function(df, sp_names) {
  df %>%
    left_join(
      sp_names %>% dplyr::select(Species, Species_family),
      by = "Species"
    )
}

#' Split a comma-separated string of IDs into a character vector
#'
#' Converts a comma-separated list of identifiers into a clean character vector,
#' handling empty strings and \code{NA} values gracefully.
#'
#' @param s Character scalar. A comma-separated string of IDs (e.g.
#'   \code{"g1, g2, g3"}), possibly empty or \code{NA}.
#'
#' @return A character vector of trimmed IDs. Returns \code{character(0)} if
#'   \code{s} is \code{NA} or an empty string.
#'
#' @keywords internal
#' @noRd
#' @importFrom stringr str_split
#' @importFrom purrr discard

split_ids <- function(s) {
  # Return empty vector for NA or empty input
  if (is.na(s) || s == "") character(0)
  # Split on commas (with optional surrounding spaces) and drop any empty tokens
  else stringr::str_split(s, ",\\s*")[[1]] %>% purrr::discard(~ .x == "")
}


# ─────────────────────────────────────────────────────────────────────────────
# 1) Others
# ─────────────────────────────────────────────────────────────────────────────

#' Build a miRNA sequence table and write a DNA-alphabet FASTA file
#'
#' Takes a named list of stress-responsive miRNA vectors, retrieves their
#' sequences from a miRBase FASTA file, annotates each miRNA with its family
#' identifier, and writes a DNA-alphabet FASTA file (Us converted to Ts) to
#' disk. The annotated dataframe is returned invisibly for downstream use.
#'
#' @param mirna_list A named list of character vectors, each containing miRNA
#'   identifiers for a given stress condition (e.g. \code{list(sulfur =
#'   c("miR910", ...), nitrogen = c("miR1144a.1", ...))}). Names are not used
#'   in the output but help document the input.
#' @param mirbase_fasta_file Character scalar. Path to the miRBase mature
#'   miRNA FASTA file (RNA alphabet). The file is read with
#'   \code{Biostrings::readRNAStringSet}.
#' @param output_fasta Character scalar. Full path (including filename) where
#'   the output DNA-alphabet FASTA will be written. Parent directories are
#'   created automatically if they do not exist.
#' @param species_prefix Character scalar. Species prefix used in miRBase
#'   sequence identifiers. Default \code{"cre"} for
#'   \emph{Chlamydomonas reinhardtii}. Used to filter sequences to the target
#'   species after cleaning headers.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Pools all miRNA identifiers from \code{mirna_list},
#' deduplicates them, and sorts them alphabetically.
#'
#' \strong{Step 2.} Extracts the family code for each unique miRNA via
#' \code{extract_family}.
#'
#' \strong{Step 3.} Reads the miRBase FASTA file and cleans sequence names to
#' retain only the miRNA identifier (e.g. strips everything after the first
#' space in the header). Names are extracted generically with \code{^\\S+} so
#' that no species-specific regex is needed at this stage, avoiding NA
#' propagation across the full 48 k-entry object.
#'
#' \strong{Step 4.} Looks up each miRNA sequence via \code{lookup_seq},
#' converting the identifier to its species-prefixed form.
#'
#' \strong{Step 5.} Builds an annotated tibble with columns \code{miRNA},
#' \code{miRNA_fam}, and \code{seq}. Sequences are converted from RNA to DNA
#' alphabet (U → T) and rows with no sequence match are removed.
#'
#' \strong{Step 6.} Formats the FASTA output with headers of the form
#' \code{>miRNA|miRNA_fam} and writes the file to \code{output_fasta},
#' creating parent directories as needed.
#'
#' @return Invisibly returns a tibble with columns:
#' \describe{
#'   \item{\code{miRNA}}{miRNA identifier as provided in \code{mirna_list}.}
#'   \item{\code{miRNA_fam}}{Family code extracted by \code{extract_family}.}
#'   \item{\code{seq}}{DNA-alphabet sequence (U converted to T).}
#' }
#' Rows for miRNAs not found in miRBase are excluded.
#'
#' @examples
#' # mirna_list <- list(
#' #   sulfur   = c("miR910", "miR906-3p", "miR1144a.1"),
#' #   nitrogen = c("miR910", "miR911", "miR1147.1")
#' # )
#' #
#' # miRNA_table <- build_mirna_fasta(
#' #   mirna_list         = mirna_list,
#' #   mirbase_fasta_file = "path/to/mature.fa",
#' #   output_fasta       = "output/Chlamy_miRNAs_miRBase_DNA.fa"
#' # )
#' #
#' # head(miRNA_table)

build_mirna_fasta <- function(mirna_list,
                              mirbase_fasta_file,
                              output_fasta,
                              species_prefix = "cre") {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Input validation
  # ─────────────────────────────────────────────────────────────────────────────
  
  if (!is.list(mirna_list) || length(mirna_list) == 0) {
    stop("`mirna_list` must be a non-empty named list of character vectors.")
  }
  if (!file.exists(mirbase_fasta_file)) {
    stop("miRBase FASTA file not found: ", mirbase_fasta_file)
  }
  if (!is.character(output_fasta) || length(output_fasta) != 1) {
    stop("`output_fasta` must be a single character string.")
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Pool, deduplicate and sort all miRNA identifiers
  # ─────────────────────────────────────────────────────────────────────────────
  
  all_miRNAs <- sort(unique(unlist(mirna_list, use.names = FALSE)))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Extract miRNA family code for each identifier
  # ─────────────────────────────────────────────────────────────────────────────
  
  miRNA_fam <- extract_family(all_miRNAs)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 3. Read miRBase FASTA and clean sequence names
  # ─────────────────────────────────────────────────────────────────────────────
  
  mirbase     <- Biostrings::readRNAStringSet(mirbase_fasta_file)
  # Extract everything before the first space in each header generically,
  # avoiding species-specific regex that would turn all other species to NA
  mirbase_ids <- stringr::str_extract(names(mirbase), "^\\S+")
  names(mirbase) <- mirbase_ids
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 4. Retrieve sequences for each miRNA
  # ─────────────────────────────────────────────────────────────────────────────
  
  seqs <- purrr::map_chr(
    all_miRNAs,
    lookup_seq,
    mirbase        = mirbase,
    species_prefix = species_prefix
  )
  
  n_found   <- sum(!is.na(seqs))
  n_missing <- sum(is.na(seqs))
  
  if (n_missing > 0) {
    missing_ids <- all_miRNAs[is.na(seqs)]
    message(
      n_missing, " miRNA(s) not found in miRBase and will be excluded:\n  ",
      paste(missing_ids, collapse = "\n  ")
    )
  }
  message(n_found, " miRNA(s) matched successfully.")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 5. Build annotated tibble and convert RNA to DNA alphabet
  # ─────────────────────────────────────────────────────────────────────────────
  
  miRNA_table <- tibble::tibble(
    miRNA     = all_miRNAs,
    miRNA_fam = miRNA_fam,
    seq       = seqs
  ) %>%
    dplyr::arrange(miRNA_fam, miRNA) %>%
    # Convert RNA alphabet (U) to DNA alphabet (T) for downstream compatibility
    dplyr::mutate(seq = chartr("U", "T", seq)) %>%
    dplyr::filter(!is.na(seq))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 6. Format and write DNA-alphabet FASTA to disk
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Create output directory if it does not exist
  output_dir <- dirname(output_fasta)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Build FASTA blocks: >miRNA|miRNA_fam \n sequence
  fasta_lines <- miRNA_table %>%
    dplyr::mutate(header = paste0(">", miRNA, "|", miRNA_fam)) %>%
    dplyr::transmute(block = paste(header, seq, sep = "\n")) %>%
    dplyr::pull(block)
  
  writeLines(fasta_lines, output_fasta)
  message("FASTA written to: ", output_fasta)
  
  invisible(miRNA_table)
}


#' Build a miRNA sequence table and write a DNA-alphabet FASTA file
#' from a Marchantia polymorpha psRNATarget-style CSV
#'
#' Takes a named list of miRNA identifiers, retrieves their sequences from
#' a psRNATarget CSV file (column \code{miR_R_Seq}), annotates each miRNA
#' with its family identifier, and writes a DNA-alphabet FASTA file
#' (Us converted to Ts) to disk.
#'
#' @param mirna_list A named list of character vectors containing miRNA
#'   identifiers (e.g. \code{list(control = c("Mpo-miR160", "Mpo-miR166a"))}).
#'   Names are not used in the output but help document the input.
#' @param psrna_csv Character scalar. Path to the psRNATarget CSV file
#'   containing at minimum columns \code{miR_Name} and \code{miR_R_Seq}.
#' @param output_fasta Character scalar. Full path (including filename) where
#'   the output DNA-alphabet FASTA will be written. Parent directories are
#'   created automatically if they do not exist.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Pools all miRNA identifiers from \code{mirna_list},
#' deduplicates them, and sorts them alphabetically.
#'
#' \strong{Step 2.} Extracts the family code for each unique miRNA via
#' \code{extract_family}.
#'
#' \strong{Step 3.} Reads the CSV and builds a lookup table of
#' \code{miR_Name} → \code{miR_R_Seq}, keeping the first occurrence for
#' any duplicated miRNA name (same miRNA can target multiple genes).
#'
#' \strong{Step 4.} Looks up each miRNA sequence from the lookup table.
#'
#' \strong{Step 5.} Builds an annotated tibble with columns \code{miRNA},
#' \code{miRNA_fam}, and \code{seq}. Sequences are converted from RNA to DNA
#' alphabet (U → T) and rows with no sequence match are removed.
#'
#' \strong{Step 6.} Formats the FASTA output with headers of the form
#' \code{>miRNA|miRNA_fam} and writes the file to \code{output_fasta},
#' creating parent directories as needed.
#'
#' @return Invisibly returns a tibble with columns:
#' \describe{
#'   \item{\code{miRNA}}{miRNA identifier as provided in \code{mirna_list}.}
#'   \item{\code{miRNA_fam}}{Family code extracted by \code{extract_family}.}
#'   \item{\code{seq}}{DNA-alphabet sequence (U converted to T).}
#' }
#' Rows for miRNAs not found in the CSV are excluded.
#'
#' @examples
#' # mirna_list <- list(
#' #   control = c("Mpo-miR160", "Mpo-miR166a", "Mpo-miR390")
#' # )
#' #
#' # miRNA_table <- build_mirna_fasta_mpo(
#' #   mirna_list   = mirna_list,
#' #   psrna_csv    = "path/to/Supp_Table_S1.csv",
#' #   output_fasta = "output/Mpo_miRNAs_DNA.fa"
#' # )
#' #
#' # head(miRNA_table)

build_mirna_fasta_mpo <- function(mirna_list,
                                  psrna_csv,
                                  output_fasta,
                                  species_prefix = "Mpo") {
  
  # ───────────────────────────────────────────────────────────────────────────
  # Input validation
  # ───────────────────────────────────────────────────────────────────────────
  
  if (!is.list(mirna_list) || length(mirna_list) == 0) {
    stop("`mirna_list` must be a non-empty named list of character vectors.")
  }
  if (!file.exists(psrna_csv)) {
    stop("CSV file not found: ", psrna_csv)
  }
  if (!is.character(output_fasta) || length(output_fasta) != 1) {
    stop("`output_fasta` must be a single character string.")
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # Step 1. Pool, deduplicate and sort all miRNA identifiers
  # ───────────────────────────────────────────────────────────────────────────
  
  all_miRNAs <- sort(unique(unlist(mirna_list, use.names = FALSE)))
  
  # ───────────────────────────────────────────────────────────────────────────
  # Step 2. Extract miRNA family code for each identifier
  # ───────────────────────────────────────────────────────────────────────────
  
  miRNA_fam <- extract_family(all_miRNAs)
  
  # ───────────────────────────────────────────────────────────────────────────
  # Step 3. Read CSV and build miRNA → sequence lookup table
  # ───────────────────────────────────────────────────────────────────────────
  
  csv_data <- readr::read_csv(
    psrna_csv,
    col_types = readr::cols(.default = readr::col_character()),
    show_col_types = FALSE
  )
  
  required_cols <- c("miR_Name", "miR_R_Seq")
  missing_cols  <- setdiff(required_cols, colnames(csv_data))
  if (length(missing_cols) > 0) {
    stop("CSV is missing required column(s): ", paste(missing_cols, collapse = ", "))
  }
  
  # One miRNA can appear on multiple rows (one per target gene); keep first
  seq_lookup <- csv_data %>%
    dplyr::select(miR_Name, miR_R_Seq) %>%
    dplyr::filter(!is.na(miR_Name), !is.na(miR_R_Seq), miR_R_Seq != "") %>%
    dplyr::distinct(miR_Name, .keep_all = TRUE)
  
  # ───────────────────────────────────────────────────────────────────────────
  # Step 4. Retrieve sequences for each requested miRNA
  # ───────────────────────────────────────────────────────────────────────────
  
  seqs <- purrr::map_chr(
    all_miRNAs,
    function(mir) {
      pattern <- paste0("^", species_prefix, "-", mir)
      matches <- grep(pattern, seq_lookup$miR_Name, value = TRUE)
      if (length(matches) > 0) {
        seq_lookup$miR_R_Seq[seq_lookup$miR_Name == matches[1]]
      } else {
        NA_character_
      }
    }
  )
  
  n_found   <- sum(!is.na(seqs))
  n_missing <- sum(is.na(seqs))
  
  if (n_missing > 0) {
    missing_ids <- all_miRNAs[is.na(seqs)]
    message(
      n_missing, " miRNA(s) not found in CSV and will be excluded:\n  ",
      paste(missing_ids, collapse = "\n  ")
    )
  }
  message(n_found, " miRNA(s) matched successfully.")
  
  # ───────────────────────────────────────────────────────────────────────────
  # Step 5. Build annotated tibble and convert RNA → DNA alphabet
  # ───────────────────────────────────────────────────────────────────────────
  
  miRNA_table <- tibble::tibble(
    miRNA     = all_miRNAs,
    miRNA_fam = miRNA_fam,
    seq       = seqs
  ) %>%
    dplyr::arrange(miRNA_fam, miRNA) %>%
    dplyr::mutate(seq = chartr("U", "T", seq)) %>%
    dplyr::filter(!is.na(seq))
  
  # ───────────────────────────────────────────────────────────────────────────
  # Step 6. Format and write DNA-alphabet FASTA to disk
  # ───────────────────────────────────────────────────────────────────────────
  
  output_dir <- dirname(output_fasta)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  fasta_lines <- miRNA_table %>%
    dplyr::mutate(header = paste0(">", miRNA, "|", miRNA_fam)) %>%
    dplyr::transmute(block = paste(header, seq, sep = "\n")) %>%
    dplyr::pull(block)
  
  writeLines(fasta_lines, output_fasta)
  message("FASTA written to: ", output_fasta)
  
  invisible(miRNA_table)
}

#' Parse cDNA FASTA headers for a given species
#'
#' Locates a species-specific cDNA FASTA file, reads its sequence headers, and
#' extracts transcript- and gene-level metadata into a tibble. If no matching
#' FASTA file is found, the file cannot be read, or no headers are detected,
#' the function returns \code{NULL}.
#'
#' @param dir_path Character scalar. Path to the directory containing cDNA FASTA
#'   files.
#' @param species_key Character scalar. Species key used to identify the FASTA
#'   file, typically in the format \code{"Genus_species"}.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Locates a FASTA file matching the pattern
#' \code{<species_key>.*.cdna.all.fa} inside \code{dir_path}.
#'
#' \strong{Step 2.} Returns \code{NULL} if no matching FASTA file is found.
#'
#' \strong{Step 3.} If multiple matching files are found, keeps the first one.
#'
#' \strong{Step 4.} Reads the FASTA file and retains only header lines beginning
#' with \code{>}.
#'
#' \strong{Step 5.} Removes the leading \code{>} from each header.
#'
#' \strong{Step 6.} Defines a helper extractor used to retrieve metadata fields
#' from each header using regular expressions.
#'
#' \strong{Step 7.} Builds and returns a tibble containing the raw header,
#' species key, transcript identifier, sequence type, chromosome, gene
#' identifier, biotypes, gene symbol, and description.
#'
#' @return A tibble with columns:
#' \describe{
#'   \item{\code{raw_header}}{Original FASTA header without the leading
#'   \code{>}.}
#'   \item{\code{species}}{Species key supplied in \code{species_key}.}
#'   \item{\code{transcript_id}}{Transcript identifier extracted from the first
#'   field of the header.}
#'   \item{\code{seq_type}}{Sequence type extracted from the second header
#'   field.}
#'   \item{\code{chromosome}}{Chromosome annotation, when present.}
#'   \item{\code{gene}}{Gene identifier, when present.}
#'   \item{\code{gene_biotype}}{Gene biotype, when present.}
#'   \item{\code{transcript_biotype}}{Transcript biotype, when present.}
#'   \item{\code{gene_symbol}}{Gene symbol, when present.}
#'   \item{\code{description}}{Free-text gene or transcript description, when
#'   present.}
#' }
#' Returns \code{NULL} when no valid FASTA headers can be parsed.
#'
#' @examples
#' # cdna_tbl <- parse_cdna_headers(
#' #   dir_path    = "path/to/cdna",
#' #   species_key = "Physcomitrium_patens"
#' # )
#' #
#' # head(cdna_tbl)
parse_cdna_headers <- function(dir_path, species_key) {
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Locate the species-specific cDNA FASTA file
  # ─────────────────────────────────────────────────────────────────────────────
  fa_file <- list.files(
    dir_path,
    pattern = paste0("^", species_key, ".*\\.cdna\\.all\\.fa$"),
    full.names = TRUE
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Return NULL if no matching FASTA file exists
  # ─────────────────────────────────────────────────────────────────────────────
  if (length(fa_file) == 0) {
    return(NULL)
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 3. Use the first matching FASTA file when multiple files are found
  # ─────────────────────────────────────────────────────────────────────────────
  if (length(fa_file) > 1) {
    fa_file <- fa_file[1]
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 4. Read FASTA headers from the selected file
  # ─────────────────────────────────────────────────────────────────────────────
  headers <- tryCatch(readLines(fa_file, warn = FALSE), error = function(e) NULL)
  if (is.null(headers)) {
    return(NULL)
  }
  
  headers <- headers[grepl("^>", headers)]
  if (!length(headers)) {
    return(NULL)
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 5. Remove the leading FASTA header marker
  # ─────────────────────────────────────────────────────────────────────────────
  raw <- sub("^>", "", headers)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 6. Define a helper to extract regex capture groups
  # ─────────────────────────────────────────────────────────────────────────────
  grab <- function(x, pattern) {
    m <- stringr::str_match(x, pattern)
    if (is.null(dim(m))) return(rep(NA_character_, length(x)))
    m[, 2]
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 7. Build the cDNA header annotation table
  # ─────────────────────────────────────────────────────────────────────────────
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



#' Check miRNA presence across species-specific reference databases
#'
#' Tests whether input miRNAs are present across a set of study species by
#' searching three reference FASTA databases: miRBase, PmiREN, and sRNAanno.
#' miRNA names are cleaned to their canonical family-like form before matching
#' (e.g. \code{miR156a} becomes \code{miR156}).
#'
#' @param mirna_vec Character vector. miRNA identifiers to test. Entries may
#'   contain multiple miRNAs separated by \code{/}, such as
#'   \code{"miR156a/miR156b"}.
#' @param sp_names_df Data frame. Species metadata table containing at least
#'   columns \code{Species_id} and \code{Species}.
#' @param mirbase_fa Character scalar. Path to the miRBase FASTA file.
#' @param pmiren_fa Character scalar. Path to the PmiREN FASTA file.
#' @param srnaanno_fa Character scalar. Path to the sRNAanno FASTA file.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Validates input types, required columns in
#' \code{sp_names_df}, and existence of the three FASTA database files.
#'
#' \strong{Step 2.} Defines helper functions to split compound miRNA names,
#' format species lists, clean miRNA names, parse FASTA database headers, and
#' retrieve species where each miRNA is present.
#'
#' \strong{Step 3.} Loads and parses miRBase, PmiREN, and sRNAanno FASTA
#' headers into species-miRNA lookup tables restricted to the study species.
#'
#' \strong{Step 4.} Iterates over each input miRNA, expands slash-separated
#' entries, canonicalizes miRNA names, searches each database, and records
#' database-specific and combined species presence.
#'
#' \strong{Step 5.} Returns an empty tibble with the expected columns when no
#' input rows are produced.
#'
#' \strong{Step 6.} Combines all rows into a single tibble and sorts results by
#' clean miRNA name and original input miRNA.
#'
#' @return A tibble with columns:
#' \describe{
#'   \item{\code{miRNA_input}}{Original miRNA entry supplied in
#'   \code{mirna_vec}.}
#'   \item{\code{miRNA_clean}}{Canonical cleaned miRNA name used for matching.}
#'   \item{\code{miRBase_species}}{Semicolon-separated species where the miRNA
#'   was found in miRBase.}
#'   \item{\code{PmiREN_species}}{Semicolon-separated species where the miRNA
#'   was found in PmiREN.}
#'   \item{\code{sRNAanno_species}}{Semicolon-separated species where the miRNA
#'   was found in sRNAanno.}
#'   \item{\code{Combined_species}}{Semicolon-separated union of species found
#'   across all databases.}
#'   \item{\code{N_species_present}}{Number of unique species where the miRNA
#'   was found across all databases.}
#' }
#'
#' @examples
#' # presence_tbl <- check_miRNA_presence_in_species(
#' #   mirna_vec   = c("miR156a", "miR166/miR166b"),
#' #   sp_names_df = sp_names,
#' #   mirbase_fa  = "path/to/mirbase.fa",
#' #   pmiren_fa   = "path/to/pmiren.fa",
#' #   srnaanno_fa = "path/to/srnaanno.fa"
#' # )
#' #
#' # head(presence_tbl)
check_miRNA_presence_in_species <- function(
    mirna_vec,
    sp_names_df,
    mirbase_fa,
    pmiren_fa,
    srnaanno_fa
) {
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Validate inputs and required files
  # ─────────────────────────────────────────────────────────────────────────────
  stopifnot(is.character(mirna_vec))
  stopifnot(is.data.frame(sp_names_df))
  req_sp_cols <- c("Species_id", "Species")
  if (!all(req_sp_cols %in% names(sp_names_df))) {
    stop("sp_names_df must contain columns: ", paste(req_sp_cols, collapse = ", "))
  }
  stopifnot(file.exists(mirbase_fa), file.exists(pmiren_fa), file.exists(srnaanno_fa))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Define helper functions for miRNA cleaning and species lookup
  # ─────────────────────────────────────────────────────────────────────────────
  expand_miRNA <- function(x) trimws(unlist(strsplit(x, "/", fixed = TRUE)))
  fmt <- function(x) if (length(x)) paste(sort(unique(x)), collapse = "; ") else ""
  clean_mir_name <- function(s) sub("(^miR[0-9]+).*", "\\1", s)  # miR156a → miR156
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 3. Parse FASTA database headers into Species/miRNA pairs
  # ─────────────────────────────────────────────────────────────────────────────
  get_miRNA_species_from_db <- function(database, species_ids) {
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
    df_valid$miRNA <- clean_mir_name(df_valid$miRNA)
    unique(df_valid)
  }
  
  presence_by_species <- function(db_df, mirna_clean) {
    sub <- db_df[db_df$miRNA == mirna_clean, "Species", drop = FALSE]
    if (!nrow(sub)) character(0) else sort(unique(sub$Species))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 4. Load miRNA reference databases
  # ─────────────────────────────────────────────────────────────────────────────
  mirbase_db_df  <- get_miRNA_species_from_db(mirbase_fa,  sp_names_df)
  pmiren_db_df   <- get_miRNA_species_from_db(pmiren_fa,   sp_names_df)
  srnaanno_db_df <- get_miRNA_species_from_db(srnaanno_fa, sp_names_df)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 5. Iterate over input miRNAs and collect species presence
  # ─────────────────────────────────────────────────────────────────────────────
  rows <- list()
  
  for (mir_raw in mirna_vec) {
    # Expand compound miRNA entries such as "miR156a/miR156b"
    mir_parts  <- expand_miRNA(mir_raw)
    mir_canon  <- unique(clean_mir_name(mir_parts))
    
    for (mir_clean in mir_canon) {
      sp_mb <- presence_by_species(mirbase_db_df,  mir_clean)
      sp_pm <- presence_by_species(pmiren_db_df,   mir_clean)
      sp_sa <- presence_by_species(srnaanno_db_df, mir_clean)
      
      sp_all <- sort(unique(c(sp_mb, sp_pm, sp_sa)))
      
      rows[[length(rows) + 1]] <- tibble(
        miRNA_input        = mir_raw,
        miRNA_clean        = mir_clean,
        miRBase_species    = fmt(sp_mb),
        PmiREN_species     = fmt(sp_pm),
        sRNAanno_species   = fmt(sp_sa),
        Combined_species   = fmt(sp_all),
        N_species_present  = length(sp_all)
      )
    }
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 6. Return an empty result table when no miRNAs were processed
  # ─────────────────────────────────────────────────────────────────────────────
  if (!length(rows)) {
    return(tibble(
      miRNA_input = character(),
      miRNA_clean = character(),
      miRBase_species = character(),
      PmiREN_species = character(),
      sRNAanno_species = character(),
      Combined_species = character(),
      N_species_present = integer()
    ))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 7. Combine and sort miRNA presence results
  # ─────────────────────────────────────────────────────────────────────────────
  bind_rows(rows) %>%
    arrange(miRNA_clean, miRNA_input)
}


#' Identify ancestral species-specific miRNA target domains
#'
#' Reads psRNATarget predictions, keeps confident miRNA-target interactions,
#' maps target transcripts to GO gene identifiers using cDNA FASTA headers,
#' merges the targets with InterProScan domain annotations, and retains only
#' miRNAs that are specific to the focal species according to miRNA presence
#' across reference species databases.
#'
#' @param species_name Character scalar. Full species name, e.g.
#'   \code{"Physcomitrium patens"}.
#' @param psRNATarget_path Character scalar. Path to the psRNATarget output
#'   table.
#' @param interproscan_path Character scalar. Path to the InterProScan TSV
#'   annotation file.
#' @param cdna_dir_path Character scalar. Path to the directory containing cDNA
#'   FASTA files used to map transcript identifiers to gene identifiers.
#' @param sp_names Data frame. Species metadata table used by
#'   \code{check_miRNA_presence_in_species} and \code{add_family}.
#' @param mirbase_fa Character scalar. Path to the miRBase FASTA file.
#' @param pmiren_fa Character scalar. Path to the PmiREN FASTA file.
#' @param srnaanno_fa Character scalar. Path to the sRNAanno FASTA file.
#' @param expectation_cutoff Numeric scalar. Maximum psRNATarget expectation
#'   score retained as a confident interaction. Default \code{3}.
#' @param normalize_interproscan_target_acc Logical scalar. If \code{TRUE},
#'   removes the final dot-suffix from InterProScan target accessions before
#'   joining. Default \code{TRUE}.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 0.} Derives the cDNA species key from \code{species_name} by
#' replacing spaces with underscores.
#'
#' \strong{Step 1.} Reads psRNATarget predictions, filters interactions by
#' \code{expectation_cutoff}, keeps miRNA and target accessions, removes
#' duplicates, and separates the miRNA UID from the clean miRNA identifier.
#'
#' \strong{Step 1b.} Parses cDNA FASTA headers, when available, and maps
#' target transcript identifiers to GO gene identifiers.
#'
#' \strong{Step 2.} Reads InterProScan annotations and optionally normalizes
#' target accessions.
#'
#' \strong{Step 3.} Merges psRNATarget interactions with InterProScan domain
#' annotations.
#'
#' \strong{Step 4.} Checks miRNA presence across species using miRBase, PmiREN,
#' and sRNAanno FASTA files, then flags miRNAs specific to the focal species.
#'
#' \strong{Step 5.} Keeps only species-specific miRNAs and their annotated
#' targets, adds plant family information, and reports unmapped transcripts.
#'
#' @return A tibble containing species-specific miRNA-target interactions
#' merged with InterProScan annotations, GO gene identifiers when available,
#' species information, and plant family information.
#'
#' @examples
#' # specific_domains <- get_ancestral_specific_miRNA_target_domains(
#' #   species_name       = "Physcomitrium patens",
#' #   psRNATarget_path   = "path/to/psRNATarget.tsv",
#' #   interproscan_path  = "path/to/interproscan.tsv",
#' #   cdna_dir_path      = "path/to/cdna",
#' #   sp_names           = sp_names,
#' #   mirbase_fa         = "path/to/mirbase.fa",
#' #   pmiren_fa          = "path/to/pmiren.fa",
#' #   srnaanno_fa        = "path/to/srnaanno.fa"
#' # )
get_ancestral_specific_miRNA_target_domains <- function(
    species_name,
    psRNATarget_path,
    interproscan_path,
    cdna_dir_path,
    sp_names,
    mirbase_fa,
    pmiren_fa,
    srnaanno_fa,
    expectation_cutoff = 3,
    normalize_interproscan_target_acc = TRUE
) {
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(readr)
    library(stringr)
    library(purrr)
    library(tibble)
  })
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 0. Derive species key from species name
  # ─────────────────────────────────────────────────────────────────────────────
  cdna_species_key <- gsub(" ", "_", species_name)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Read psRNATarget and keep confident interactions
  # ─────────────────────────────────────────────────────────────────────────────
  ps_df <- read_tsv(
    psRNATarget_path,
    comment = "#",
    show_col_types = FALSE
  ) %>%
    filter(Expectation <= expectation_cutoff) %>%
    dplyr::select(miRNA = miRNA_Acc., Target_Acc.) %>%
    distinct() %>%
    separate(
      col  = miRNA,
      into = c("UID", "miRNA"),
      sep  = "\\|",
      remove = TRUE
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1b. Add GO gene ID using cDNA FASTA headers, if available
  # ─────────────────────────────────────────────────────────────────────────────
  cdna_tbl <- parse_cdna_headers(
    dir_path    = cdna_dir_path,
    species_key = cdna_species_key
  )
  
  if (is.null(cdna_tbl)) {
    message("Note: No cDNA FASTA found / parsed for ", species_name,
            ". GO_gene_id will be set to NA.")
    ps_df <- ps_df %>%
      mutate(GO_gene_id = NA_character_) %>%
      dplyr::rename(Transcript_id = Target_Acc.)
  } else {
    tx2gene <- cdna_tbl %>%
      transmute(
        Transcript_id = transcript_id,
        GO_gene_id    = gene
      ) %>%
      distinct() %>%
      filter(!is.na(Transcript_id), Transcript_id != "")
    
    ps_df <- ps_df %>%
      left_join(tx2gene, by = c("Target_Acc." = "Transcript_id")) %>%
      dplyr::rename(Transcript_id = Target_Acc.)
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Read InterProScan and normalize target IDs if requested
  # ─────────────────────────────────────────────────────────────────────────────
  ipr_df <- read_tsv(
    interproscan_path,
    col_names = c(
      "Target_Acc", "md5", "length", "db", "signature_acc", "signature_desc",
      "start", "end", "score", "status", "date", "ipr_acc", "ipr_desc",
      "go_terms", "pathways"
    ),
    show_col_types = FALSE
  )
  
  if (isTRUE(normalize_interproscan_target_acc)) {
    ipr_df <- ipr_df %>%
      mutate(Target_Acc = sub("\\.[^.]+$", "", Target_Acc))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 3. Merge psRNATarget with InterProScan annotations
  # ─────────────────────────────────────────────────────────────────────────────
  mirna_targets_annot <- ps_df %>%
    left_join(
      ipr_df,
      by = c("Transcript_id" = "Target_Acc"),
      relationship = "many-to-many"
    ) %>%
    mutate(Species = species_name)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 4. Identify miRNAs and test species-specificity
  # ─────────────────────────────────────────────────────────────────────────────
  stress_reactive_miRNAs <- unique(mirna_targets_annot$miRNA)
  
  presence_tbl <- check_miRNA_presence_in_species(
    mirna_vec   = stress_reactive_miRNAs,
    sp_names_df = sp_names,
    mirbase_fa  = mirbase_fa,
    pmiren_fa   = pmiren_fa,
    srnaanno_fa = srnaanno_fa
  )
  
  presence_tbl <- presence_tbl %>%
    mutate(
      species_list = ifelse(
        Combined_species == "" | is.na(Combined_species),
        list(character(0)),
        str_split(Combined_species, ";\\s*")
      ),
      is_specific_to_species = map_lgl(
        species_list,
        ~ {
          if (species_name == "Marchantia polymorpha" && length(.x) == 0) return(TRUE)
          length(.x) > 0 && all(.x == species_name)
        }
      )
    ) %>%
    dplyr::select(-species_list)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 5. Keep only species-specific miRNAs and their targets
  # ─────────────────────────────────────────────────────────────────────────────
  specific_miRNAs <- presence_tbl %>%
    filter(is_specific_to_species) %>%
    pull(miRNA_clean) %>%
    unique()
  
  mirna_targets_specific <- mirna_targets_annot %>%
    filter(miRNA %in% specific_miRNAs)
  
  # Add plant family
  mirna_targets_specific <- add_family(mirna_targets_specific, sp_names)
  
  # Optional message for unmapped transcripts
  unmapped_n <- sum(is.na(mirna_targets_specific$GO_gene_id))
  if (unmapped_n > 0) {
    message(
      "Note: ", unmapped_n,
      " target transcripts could not be mapped to a GO_gene_id from cDNA headers."
    )
  }
  
  return(mirna_targets_specific)
}




#' Build a per-species correspondence table requiring pep and psRNATarget files
#'
#' Scans two directories (protein/pep and psRNATarget), infers the species key
#' from file names, and returns only species present in both sets (strict inner
#' join). Species keys are extracted as follows: for pep files, the prefix
#' before the first dot (e.g. \code{Arabidopsis_thaliana} from
#' \code{Arabidopsis_thaliana.TAIR10.pep.all.fa}); for psRNATarget files, the
#' prefix before \code{_psRNATarget} (e.g. \code{Arabidopsis_thaliana} from
#' \code{Arabidopsis_thaliana_psRNATarget...tsv}).
#'
#' @param dir_pep Character. Directory containing protein FASTA files.
#' @param dir_psrna Character. Directory containing psRNATarget result files
#'   (\code{.tsv}).
#' @param pattern_pep Character. Regex to match pep files. Default
#'   \code{"\\.pep\\.all\\.fa$"}.
#' @param pattern_psrna Character. Regex to match psRNATarget files. Default
#'   \code{"_psRNATarget.*expect_le3\\.tsv$"}.
#' @param on_duplicates Character. How to handle multiple files per species in
#'   the same directory: \code{"first"} (default), \code{"error"}, or
#'   \code{"all"}.
#'
#' @return A tibble with columns \code{species}, \code{pep_path}, and
#'   \code{psRNAtarget_path}, containing only species present in both sets.
#'
#' @keywords internal
#' @noRd
#' @importFrom tibble tibble
#' @importFrom dplyr arrange count group_by inner_join slice_head ungroup rename

build_species_file_table_pep_psrna <- function(
    dir_pep,
    dir_psrna,
    pattern_pep   = "\\.pep\\.all\\.fa$",
    pattern_psrna = "_psRNATarget.*expect_le3\\.tsv$",
    on_duplicates = c("first", "error", "all")
) {
  on_duplicates <- match.arg(on_duplicates)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Species key extractor helpers
  # ───────────────────────────────────────────────────────────────────────────
  
  # Extract species from pep filenames: prefix before the first dot
  extract_species_dot <- function(basenames) sub("\\..*$", "", basenames)
  
  # Extract species from psRNATarget filenames: prefix before "_psRNATarget",
  # falling back to the first two underscore-separated tokens
  extract_species_psrna <- function(basenames) {
    s <- sub("_psRNATarget.*$", "", basenames)
    no_match <- s == basenames
    if (any(no_match)) {
      two_tokens <- sub("^([A-Za-z]+_[A-Za-z]+).*$", "\\1", basenames[no_match])
      still_no <- two_tokens == basenames[no_match]
      if (any(still_no)) {
        two_tokens[still_no] <- sub("_.*$", "", basenames[no_match][still_no])
      }
      s[no_match] <- two_tokens
    }
    s
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Generic helper: build a species → file-path tibble for one directory
  # ───────────────────────────────────────────────────────────────────────────
  
  make_tbl <- function(dir, pattern, colname, extractor_fn) {
    files <- list.files(dir, pattern = pattern, full.names = TRUE)
    if (length(files) == 0) {
      return(tibble::tibble(species = character(), !!colname := character()))
    }
    b <- basename(files)
    species <- extractor_fn(b)
    df <- tibble::tibble(species = species, path = files)
    
    if (on_duplicates == "first") {
      dupe_counts <- dplyr::count(df, species)
      if (any(dupe_counts$n > 1)) {
        message(sprintf("[%s] %d species with multiple files; taking first alphabetically.",
                        colname, sum(dupe_counts$n > 1)))
      }
      df <- df |>
        dplyr::arrange(species, path) |>
        dplyr::group_by(species) |>
        dplyr::slice_head(n = 1L) |>
        dplyr::ungroup()
    } else if (on_duplicates == "error") {
      dupe_counts <- dplyr::count(df, species)
      if (any(dupe_counts$n > 1)) {
        stop(sprintf("[%s] Multiple files per species. Use on_duplicates = 'first' or 'all'.", colname))
      }
    }
    dplyr::rename(df, !!colname := path)
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Build per-directory tables and return their inner join
  # ───────────────────────────────────────────────────────────────────────────
  
  pep_tbl   <- make_tbl(dir_pep,   pattern_pep,   "pep_path",         extract_species_dot)
  psrna_tbl <- make_tbl(dir_psrna, pattern_psrna, "psRNAtarget_path", extract_species_psrna)
  
  dplyr::inner_join(pep_tbl, psrna_tbl, by = "species") |>
    dplyr::arrange(species)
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

#' Read and parse psRNATarget result files
#'
#' Reads a psRNATarget output file (tab-separated), splits the \code{miRNA_Acc.}
#' column into its components (\code{iso}, \code{miRNA}, \code{ref}), and
#' prefixes all columns with \code{psRNATarget_} to avoid name collisions when
#' joining with other data sources.
#'
#' @param fpath Character. Path to the psRNATarget \code{.tsv} result file.
#'
#' @return A tibble with all original columns prefixed by \code{psRNATarget_},
#'   including the additional split columns \code{psRNATarget_iso},
#'   \code{psRNATarget_miRNA}, and \code{psRNATarget_ref}.
#'
#' @importFrom data.table fread
#' @importFrom tidyr separate
#' @importFrom dplyr rename_with
#' @importFrom tibble as_tibble

read_psRNATarget_results <- function(fpath) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Read file and split miRNA_Acc. into iso / miRNA / ref
  # ───────────────────────────────────────────────────────────────────────────
  
  df <- data.table::fread(fpath, sep = "\t", na.strings = c("", "NA")) %>%
    tibble::as_tibble()
  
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
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Prefix all columns and return
  # ───────────────────────────────────────────────────────────────────────────
  
  df %>%
    dplyr::rename_with(~ paste0("psRNATarget_", .x))
}

#' Build master table joining psRNATarget and protein data
#'
#' Iterates over species discovered in the protein and psRNATarget folders,
#' and for each species reads the psRNATarget TSV and protein FASTA files,
#' then performs a many-to-many join between them.
#'
#' @param pep_dir_path Character. Directory with protein FASTA files.
#' @param psrnatarget_dir_path Character. Directory with psRNATarget TSV files.
#' @param on_duplicates One of \code{c("first", "error", "all")}. Passed to
#'   \code{build_species_file_table_pep_psrna()}. Default \code{"first"}.
#'
#' @return A tibble with one row per (miRNA × target × protein), containing
#'   columns from psRNATarget and protein FASTA. Rows with any \code{NA} are
#'   dropped before returning.

build_master_table_psRNAtarget_proteins <- function(
    pep_dir_path,
    psrnatarget_dir_path,
    on_duplicates = "first"
) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Build species-file table (protein ∩ psRNATarget)
  # ───────────────────────────────────────────────────────────────────────────
  
  species_info_paths <- build_species_file_table_pep_psrna(
    dir_pep   = pep_dir_path,
    dir_psrna = psrnatarget_dir_path,
    on_duplicates = on_duplicates
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Iterate over species and read protein + psRNATarget files
  # ───────────────────────────────────────────────────────────────────────────
  
  pep_psRNAtarget_species_list <- list()
  
  for (i in seq_len(nrow(species_info_paths))) {
    
    # Original species ID (with underscore) and readable name (spaces)
    species_id   <- species_info_paths$species[i]
    species_name <- gsub("_", " ", species_id)
    
    # File paths for the current species
    pep_path         <- species_info_paths$pep_path[i]
    psRNAtarget_path <- species_info_paths$psRNAtarget_path[i]
    
    # Read per-species files
    pep_df         <- read_fasta_to_df(pep_path,  type = "pep")
    psRNAtarget_df <- read_psRNATarget_results(psRNAtarget_path)
    
    # ─────────────────────────────────────────────────────────────────────────
    # 2.1) Join tables: psRNATarget_Target_Acc. ↔ prot_transcript_key
    # ─────────────────────────────────────────────────────────────────────────
    
    pep_psRNAtarget_species_df <- psRNAtarget_df %>%
      dplyr::left_join(
        pep_df,
        by = c("psRNATarget_Target_Acc." = "prot_transcript_key")
      ) %>%
      dplyr::rename(Transcript_id = "psRNATarget_Target_Acc.") %>%
      dplyr::select(-dplyr::any_of(c("Species.x", "Species.y"))) %>%
      tidyr::drop_na()
    
    pep_psRNAtarget_species_list[[species_name]] <- pep_psRNAtarget_species_df
  }
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Bind all species into a single dataframe
  # ───────────────────────────────────────────────────────────────────────────
  
  pep_psRNAtarget_df <- dplyr::bind_rows(
    pep_psRNAtarget_species_list,
    .id = "Species"
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Return
  # ───────────────────────────────────────────────────────────────────────────
  
  return(pep_psRNAtarget_df)
}




#' Expand Orthofinder orthogroups and keep only miRNA-targeted gene pairs
#'
#' Reads an Orthofinder TSV file for a focal species, expands all peptide-level
#' ortholog combinations, maps peptides to genes using a psRNAtarget-like
#' annotation table, and returns only orthologous gene pairs in which
#' \strong{both genes are targeted by at least one miRNA} (i.e. both are present
#' in \code{annot_pep}).
#'
#' The focal species name is inferred from the basename of \code{f}, with the
#' trailing \code{.tsv} removed. This name must match a column in the
#' Orthofinder table.
#'
#' @param f Character scalar. Path to an Orthofinder orthogroups TSV file.
#'   The basename (without \code{.tsv}) must correspond to the focal species
#'   column in the file.
#' @param annot_pep A data frame or tibble with at least the columns
#'   \code{Species}, \code{GO_gene_id} and \code{protein}, typically derived
#'   from psRNAtarget output. Each row represents one miRNA-target interaction
#'   at the protein/peptide level.
#'
#' @return A tibble with columns \code{Orthogroup}, \code{Species_focal},
#'   \code{Species_ortholog}, \code{Focal_pep_id}, \code{Ortholog_pep_id},
#'   \code{Focal_gene_id}, and \code{Ortholog_gene_id}, restricted to
#'   orthologous gene pairs where both genes appear in \code{annot_pep}.
#'
#' @keywords internal
#' @noRd
#'
#' @importFrom readr read_tsv
#' @importFrom dplyr transmute mutate select distinct left_join rename filter pull
#' @importFrom tidyr unnest
#' @importFrom purrr map
#' @importFrom stringr str_remove

get_mirna_regulated_ortholog_pairs <- function(f, annot_pep) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Infer focal species from file name and read orthogroup table
  # ───────────────────────────────────────────────────────────────────────────
  
  focal_species <- basename(f) %>% stringr::str_remove("\\.tsv$")
  
  df <- readr::read_tsv(f, show_col_types = FALSE)
  stopifnot(all(c("Orthogroup", "Species", "Orthologs") %in% colnames(df)))
  stopifnot(any(colnames(df) == focal_species))
  focal_col <- focal_species
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Build all peptide pair combinations
  # ───────────────────────────────────────────────────────────────────────────
  
  pairs <- df %>%
    dplyr::transmute(
      Orthogroup,
      other_species = .data$Species,
      focal_species = focal_species,
      focal_raw     = .data[[focal_col]],
      orthologs_raw = .data$Orthologs
    ) %>%
    dplyr::mutate(
      focal_list = purrr::map(focal_raw, split_ids),
      ortho_list = purrr::map(orthologs_raw, split_ids)
    ) %>%
    dplyr::select(
      Orthogroup, focal_species, other_species,
      focal_list, ortho_list
    ) %>%
    tidyr::unnest(focal_list, keep_empty = FALSE) %>%
    tidyr::unnest(ortho_list, keep_empty = FALSE) %>%
    dplyr::rename(
      focal_gene    = focal_list,
      ortholog_gene = ortho_list
    ) %>%
    dplyr::distinct() %>%
    dplyr::mutate(
      focal_join_id    = focal_gene,
      ortholog_join_id = ortholog_gene
    )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Prepare minimal annotation table and miRNA-targeted gene index
  # ───────────────────────────────────────────────────────────────────────────
  
  # One row per Species × gene × protein; used for both focal and ortholog joins
  annot_min <- annot_pep %>%
    dplyr::select(Species, GO_gene_id, protein) %>%
    dplyr::distinct()
  
  # Genes targeted by at least one miRNA (used to filter both sides of each pair)
  genes_with_miRNA <- annot_min %>%
    dplyr::pull(GO_gene_id) %>%
    unique()
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Merge Orthofinder pairs with psRNATarget annotation
  # ───────────────────────────────────────────────────────────────────────────
  
  # 4.1) Focal species: keep only peptides that are miRNA targets
  # ─────────────────────────────────────────────────────────────────────────
  
  pairs_f <- pairs %>%
    dplyr::left_join(
      annot_min,
      by = c("focal_join_id" = "protein"),
      relationship = "many-to-many"
    ) %>%
    dplyr::filter(!is.na(GO_gene_id))
  
  # 4.2) Ortholog species: keep only peptides that are miRNA targets
  # ─────────────────────────────────────────────────────────────────────────
  
  pairs_fo <- pairs_f %>%
    dplyr::left_join(
      annot_min,
      by = c("ortholog_join_id" = "protein"),
      relationship = "many-to-many"
    ) %>%
    dplyr::rename(
      Species_focal    = Species.x,
      Species_ortholog = Species.y,
      Focal_gene_id    = GO_gene_id.x,
      Ortholog_gene_id = GO_gene_id.y
    ) %>%
    dplyr::filter(!is.na(Ortholog_gene_id))
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5) Retain only pairs where both genes are miRNA targets and return
  # ───────────────────────────────────────────────────────────────────────────
  
  pairs_fo %>%
    dplyr::filter(
      Focal_gene_id    %in% genes_with_miRNA,
      Ortholog_gene_id %in% genes_with_miRNA
    ) %>%
    dplyr::transmute(
      Orthogroup,
      Species_focal,
      Species_ortholog,
      Focal_pep_id    = .data$focal_gene,
      Ortholog_pep_id = .data$ortholog_gene,
      Focal_gene_id,
      Ortholog_gene_id
    ) %>%
    dplyr::distinct()
}



#' Annotate network nodes for domain co-occurrence visualization
#'
#' Adds visNetwork-ready node attributes to a domain-level node dataframe,
#' including color, label, node size value, convergence score, and HTML tooltip
#' text. The function supports gene-level or transcript-level orthology
#' convergence scoring and dynamically adapts tooltip labels to the detected or
#' provided orthology suffix.
#'
#' @param nodes_df A dataframe containing domain/node-level metrics. Must contain
#'   at minimum \code{id} and the columns required by the selected orthology
#'   suffix and \code{use_gene_level} option, such as
#'   \code{prop_gene_with_*_ortholog} or
#'   \code{prop_trans_with_*_ortholog}. Depending on the suffix, node size also
#'   requires either \code{n_families_domain}, \code{median_rri_genes}, or
#'   \code{median_rri_trans}.
#' @param use_gene_level Logical. If TRUE, node color is based on the
#'   gene-level orthology proportion column
#'   \code{prop_gene_with_*_ortholog}. If FALSE, node color is based on the
#'   transcript-level orthology proportion column
#'   \code{prop_trans_with_*_ortholog}. Default TRUE.
#' @param pal A color palette function, for example from
#'   \code{colorRampPalette}. It must accept \code{n_cols} and return a vector
#'   of colors.
#' @param n_cols Integer. Number of color gradient steps used to map convergence
#'   scores to node colors. Default 100.
#' @param orthology_suffix Character or NULL. Orthology suffix used to identify
#'   orthology-related columns, for example \code{"crossfam"},
#'   \code{"nonbryo"}, or \code{"nonchlam"}. If NULL, the suffix is detected
#'   automatically with \code{.detect_orthology_suffix}. Default NULL.
#' @param cols_to_show Character vector or NULL. Column names to display in the
#'   HTML tooltip. If NULL, all columns defined in the internal tooltip
#'   dictionary and present in \code{nodes_df} are shown. Default NULL.
#'
#' @details
#' The function is designed to annotate domain-network node tables before
#' visualization with \code{visNetwork}.
#'
#' \strong{Step 1.} Detects or receives the orthology suffix and creates a
#' human-readable orthology label using \code{.pretty_orthology_label}.
#'
#' \strong{Step 2.} Selects the convergence score column dynamically. Gene-level
#' mode uses \code{prop_gene_with_*_ortholog}; transcript-level mode uses
#' \code{prop_trans_with_*_ortholog}.
#'
#' \strong{Step 3.} Builds a dictionary of human-readable tooltip labels for
#' domain abundance, species breadth, RRI, MAD, and orthology metrics.
#'
#' \strong{Step 4.} Determines which columns are shown in the tooltip. If
#' \code{cols_to_show} is NULL, all known tooltip columns present in
#' \code{nodes_df} are displayed.
#'
#' \strong{Step 5.} Defines node size values using a hybrid strategy. For the
#' \code{"crossfam"} suffix, node size represents family breadth through
#' \code{n_families_domain}. For other suffixes, node size represents regulatory
#' importance using either \code{median_rri_genes} or
#' \code{median_rri_trans}.
#'
#' \strong{Step 6.} Adds the final node annotation columns:
#' \code{conv_score}, \code{color}, \code{label}, \code{value}, and
#' HTML-formatted \code{title}.
#'
#' @return A dataframe equal to \code{nodes_df} with additional columns:
#' \describe{
#'   \item{conv_score}{Selected gene-level or transcript-level orthology
#'     convergence score.}
#'   \item{color}{Node color mapped from \code{conv_score} using \code{pal}.}
#'   \item{label}{Node label, copied from \code{id}.}
#'   \item{value}{Node size value. Uses family breadth for
#'     \code{"crossfam"} networks and median RRI for other networks.}
#'   \item{title}{HTML tooltip containing selected node metrics.}
#' }
#'
#' @examples
#' pal <- colorRampPalette(c("#4A6FA5", "#dcdcdc", "#c24a3a"))
#'
#' nodes_gene <- annotate_nodes_network(
#'   nodes_df = nodes_raw,
#'   use_gene_level = TRUE,
#'   pal = pal,
#'   orthology_suffix = "nonbryo"
#' )
#'
#' nodes_trans <- annotate_nodes_network(
#'   nodes_df = nodes_raw,
#'   use_gene_level = FALSE,
#'   pal = pal,
#'   orthology_suffix = "nonchlam",
#'   cols_to_show = c(
#'     "ipr_acc",
#'     "n_species",
#'     "median_rri_trans",
#'     "prop_trans_with_nonchlam_ortholog"
#'   )
#' )
annotate_nodes_network <- function(nodes_df,
                                   use_gene_level = TRUE,
                                   pal,
                                   n_cols = 100,
                                   orthology_suffix = NULL,
                                   cols_to_show = NULL) {
  
  # 1) Detect suffix and prepare dynamic labels
  # Use provided suffix or detect it automatically from the dataframe
  suffix <- orthology_suffix %||% .detect_orthology_suffix(nodes_df)
  ortho_label <- .pretty_orthology_label(suffix)
  
  # Determine which column defines the convergence score
  conv_col <- if (use_gene_level) {
    paste0("prop_gene_with_", suffix, "_ortholog")
  } else {
    paste0("prop_trans_with_", suffix, "_ortholog")
  }
  
  # 2) Define Name Dictionary for Tooltip (HTML)
  # Maps technical column names to human-readable English labels
  friendly_names <- list(
    ipr_acc             = "Domain Accession",
    n_families_domain   = "Families with Domain",
    n_trans_domain      = "Total Isoforms",
    n_gene_domain       = "Total Genes",
    mean_trans_domain   = "Mean Isoforms/Species",
    median_trans_domain = "Median Isoforms/Species",
    mean_gene_domain    = "Mean Genes/Species",
    median_gene_domain  = "Median Genes/Species",
    n_species           = "Number of Species",
    median_rri_trans    = "Median RRI (Transcripts)",
    median_rri_genes    = "Median RRI (Genes)",
    mad_rri_trans       = "MAD RRI (Transcripts)",
    mad_rri_genes       = "MAD RRI (Genes)"
  )
  
  # Dynamically add orthology-related columns to the dictionary
  friendly_names[[paste0("n_trans_with_", suffix, "_ortholog")]]    <- paste("Isoforms with", ortho_label)
  friendly_names[[paste0("n_gene_with_", suffix, "_ortholog")]]     <- paste("Genes with", ortho_label)
  friendly_names[[paste0("prop_trans_with_", suffix, "_ortholog")]] <- paste("Prop. Isoforms with", ortho_label)
  friendly_names[[paste0("prop_gene_with_", suffix, "_ortholog")]]  <- paste("Prop. Genes with", ortho_label)
  
  # 3) Decide which columns to display
  # If NULL, show all columns defined in friendly_names that exist in the dataframe
  if (is.null(cols_to_show)) {
    cols_to_show <- intersect(names(friendly_names), names(nodes_df))
  }
  
  # 4) Node Size Logic (hybrid strategy)
  value_vec <- if (suffix == "crossfam") {
    # Tracheophyta: taxonomic breadth
    nodes_df[["n_families_domain"]]
  } else {
    # Bryophyta / Chlamydomonas: regulatory importance
    if (use_gene_level) {
      nodes_df[["median_rri_genes"]]
    } else {
      nodes_df[["median_rri_trans"]]
    }
  }
  
  # 5) Generate Annotation
  nodes_df %>%
    mutate(
      conv_score = .data[[conv_col]],
      
      # Map convergence score to a color from the palette
      color = pal(n_cols)[pmax(1, pmin(n_cols, round(conv_score * (n_cols - 1)) + 1))],
      
      label = id,
      value = value_vec,
      
      # Dynamic Title (Tooltip) Construction using purrr
      title = purrr::pmap_chr(dplyr::select(., all_of(cols_to_show), id), function(...) {
        row_data <- list(...)
        # Start HTML string with the ID in bold
        html_text <- paste0("<p style='font-family:arial;'><b>", row_data$id, "</b><br/>")
        
        # Iterate through selected columns to build the tooltip rows
        for (col in cols_to_show) {
          val <- row_data[[col]]
          label_display <- friendly_names[[col]] %||% col
          
          # Format numeric values: no decimals for integers, 3 decimals for floats
          if (is.numeric(val)) {
            val_fmt <- if (val %% 1 == 0) as.character(val) else sprintf("%.3f", val)
          } else {
            val_fmt <- as.character(val)
          }
          
          html_text <- paste0(html_text, "<b>", label_display, ":</b> ", val_fmt, "<br/>")
        }
        
        paste0(html_text, "</p>")
      })
    )
}

#' Build ancestral-specific domain co-occurrence network data
#'
#' Constructs node and edge dataframes for miRNA-targeted protein domain
#' co-occurrence networks in ancestral-specific target sets. The function is
#' valid for both bryophyte and Chlamydomonas target datasets and returns
#' ready-to-use dataframes for visNetwork or Cytoscape-style workflows.
#'
#' @param targets_df A dataframe with miRNA target domain annotations. Must
#'   contain at minimum: Species, Species_family, Transcript_id, GO_gene_id,
#'   db, ipr_acc, ipr_desc.
#' @param orth_pairs_df A dataframe with ortholog pairs between regulated
#'   transcripts/genes. Must contain: Species_focal, Species_ortholog,
#'   Focal_pep_id, Family_ortholog, Ortholog_pep_id, Ortholog_gene_id.
#' @param sp2fam A dataframe mapping species to taxonomic families. Must contain:
#'   Species and Species_family.
#' @param pal A color palette function, for example from
#'   \code{colorRampPalette}, used by \code{annotate_nodes_network}.
#' @param clade Character. Focal clade to analyse. One of
#'   \code{"bryophyta"} or \code{"chlamydomonas"}. For \code{"bryophyta"},
#'   focal families are Marchantiaceae and Funariaceae and the orthology suffix
#'   is \code{"nonbryo"}. For \code{"chlamydomonas"}, the focal family is
#'   Chlamydomonadaceae and the orthology suffix is \code{"nonchlam"}.
#' @param min_families_pair Integer or NULL. Minimum number of distinct focal
#'   families in which a domain pair must co-occur to be retained as an edge.
#'   If NULL, defaults to 2 for bryophyta and 1 for Chlamydomonas.
#' @param domain_db Character. Domain database to retain from the \code{db}
#'   column. Default \code{"Pfam"}.
#' @param n_cols Integer. Number of color gradient steps used by
#'   \code{annotate_nodes_network}. Default 100.
#' @param cols_to_show Character vector or NULL. Column names to display in
#'   node tooltips, passed to \code{annotate_nodes_network}. Default NULL.
#'
#' @details
#' The function preserves the same logic used in the bryophyte and
#' Chlamydomonas domain-network scripts, but parameterises the clade-specific
#' parts.
#'
#' \strong{Step 1.} Filters target annotations to the selected domain database,
#' removes missing or placeholder annotations, and keeps valid species and
#' family metadata. Domains annotated as \code{"Disease resistance*"} are
#' collapsed into a single category with accession \code{"IPRXXXX"}.
#'
#' \strong{Step 2.} Builds a unique domain × transcript table and generates all
#' pairwise domain combinations per transcript. Domain pairs are canonically
#' ordered to avoid duplicated \code{A-B} and \code{B-A} edges.
#'
#' \strong{Step 3.} Aggregates all detected domain pairs into an unfiltered raw
#' edge table with species, family, transcript, and gene counts.
#'
#' \strong{Step 4.} Filters edges according to
#' \code{min_families_pair}. The default is 2 for bryophyta and 1 for
#' Chlamydomonas.
#'
#' \strong{Step 5.} Computes clade-specific orthology metrics. For bryophyta,
#' orthologs outside Marchantiaceae and Funariaceae are summarised using the
#' \code{"nonbryo"} suffix. For Chlamydomonas, orthologs outside
#' Chlamydomonadaceae are summarised using the \code{"nonchlam"} suffix.
#'
#' \strong{Step 6.} Computes domain-level abundance, orthology proportions, and
#' relative rank importance values at transcript and gene level.
#'
#' \strong{Step 7.} Computes pair-level RRI values before network filtering,
#' separately for transcript-level and gene-level domain-pair abundance.
#'
#' \strong{Step 8.} Builds the raw node table, appends family breadth, and flags
#' domains as isolated when they are not present in any filtered edge.
#'
#' \strong{Step 9.} Calls \code{annotate_nodes_network} twice to produce
#' gene-level and transcript-level annotated node tables.
#'
#' \strong{Step 10.} Builds two edge tables: one where edge width is based on
#' gene-level pair RRI and another where edge width is based on transcript-level
#' pair RRI.
#'
#' @return A named list with the following elements:
#' \describe{
#'   \item{clade}{Selected focal clade.}
#'   \item{orthology_suffix}{Orthology suffix used internally:
#'     \code{"nonbryo"} or \code{"nonchlam"}.}
#'   \item{nodes_gene}{Annotated node dataframe using gene-level convergence
#'     scoring.}
#'   \item{nodes_trans}{Annotated node dataframe using transcript-level
#'     convergence scoring.}
#'   \item{edges_gene}{visNetwork-ready edge dataframe with widths based on
#'     gene-level pair RRI.}
#'   \item{edges_trans}{visNetwork-ready edge dataframe with widths based on
#'     transcript-level pair RRI.}
#'   \item{edges_raw}{Unfiltered domain-pair edge table.}
#'   \item{domains_df}{Filtered valid domain annotation dataframe used
#'     internally.}
#'   \item{domain_importance}{Domain-level RRI and abundance summary table.}
#'   \item{pair_importance_gene}{Gene-level pair RRI summary table.}
#'   \item{pair_importance_trans}{Transcript-level pair RRI summary table.}
#' }
#'
#' @examples
#' pal <- colorRampPalette(c("#4A6FA5", "#dcdcdc", "#c24a3a"))
#'
#' net_bryo <- build_domain_network_data_ancestral(
#'   targets_df = dplyr::bind_rows(
#'     mirna_targets_specific_domains_phys,
#'     mirna_targets_specific_domains_march
#'   ),
#'   orth_pairs_df = orth_pairs_targets_trach_and_ancestral_specific_with_fam,
#'   sp2fam = sp2fam,
#'   pal = pal,
#'   clade = "bryophyta"
#' )
#'
#' net_chlam <- build_domain_network_data_ancestral(
#'   targets_df = mirna_targets_specific_domains_chlam,
#'   orth_pairs_df = orth_pairs_targets_trach_and_ancestral_specific_with_fam,
#'   sp2fam = sp2fam,
#'   pal = pal,
#'   clade = "chlamydomonas"
#' )
#'
#' # Gene-level network
#' net_bryo$nodes_gene
#' net_bryo$edges_gene
#'
#' # Transcript-level network
#' net_chlam$nodes_trans
#' net_chlam$edges_trans
build_domain_network_data_ancestral <- function(
    targets_df,
    orth_pairs_df,
    sp2fam,
    pal,
    clade = c("bryophyta", "chlamydomonas"),
    min_families_pair = NULL,
    domain_db = "Pfam",
    n_cols = 100,
    cols_to_show = NULL,
    keep_isolated = TRUE
) {
  
  clade <- match.arg(clade)
  
  # Set clade-specific orthology parameters
  if (clade == "bryophyta") {
    focal_families   <- c("Marchantiaceae", "Funariaceae")
    orthology_suffix <- "nonbryo"
    min_families_pair <- min_families_pair %||% 2L
  } else {
    focal_families   <- c("Chlamydomonadaceae")
    orthology_suffix <- "nonchlam"
    min_families_pair <- min_families_pair %||% 1L
  }
  
  # Define focal species based on their family annotation
  focal_species <- sp2fam %>%
    filter(Species_family %in% focal_families) %>%
    pull(Species) %>%
    unique()
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Filter valid domains and append family metadata
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Keep only the requested domain database and drop placeholder annotations
  domains_df <- targets_df %>% 
    filter(
      db == domain_db,
      !is.na(ipr_acc),  ipr_acc  != "-",
      !is.na(ipr_desc), ipr_desc != "-",
      !is.na(Species), !is.na(Species_family)
    ) %>%
    mutate(
      # Collapse all "Disease resistance*" annotations into one category
      ipr_desc = ifelse(grepl("^Disease resistance", ipr_desc),
                        "Disease resistance related domains",
                        ipr_desc),
      # Assign a fixed accession to the collapsed disease-resistance category
      ipr_acc  = ifelse(grepl("^Disease resistance", ipr_desc),
                        "IPRXXXX",
                        ipr_acc)
    ) %>%
    dplyr::select(Species, Transcript_id, GO_gene_id, ipr_acc, ipr_desc, Species_family) %>%
    distinct()
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Generate pairwise domain combinations per transcript
  # ─────────────────────────────────────────────────────────────────────────────
  
  # One row per unique domain-transcript combination
  transcript_domains <- domains_df %>%
    distinct(Species, Species_family, Transcript_id, GO_gene_id, ipr_desc)
  
  # Build all pairwise domain combinations within each transcript
  domain_pairs <- transcript_domains %>%
    group_by(Species, Species_family, Transcript_id, GO_gene_id) %>%
    summarise(domains = list(sort(unique(ipr_desc))), .groups = "drop") %>%
    mutate(
      pairs = map(domains, ~ {
        d <- .x
        if (length(d) < 2) return(NULL)
        as.data.frame(t(combn(d, 2)), stringsAsFactors = FALSE)
      })
    ) %>%
    unnest(pairs, keep_empty = FALSE) %>%
    dplyr::rename(domA = V1, domB = V2) %>%
    mutate(
      domA_norm = pmin(domA, domB),
      domB_norm = pmax(domA, domB)
    ) %>%
    dplyr::select(-domA, -domB) %>%
    dplyr::rename(domA = domA_norm, domB = domB_norm)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Build raw edge table
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Aggregate pairwise counts across transcripts
  edges_raw <- domain_pairs %>%
    group_by(domA, domB) %>%
    summarise(
      n_species_pair  = n_distinct(Species),
      n_families_pair = n_distinct(Species_family),
      total_isoforms  = n_distinct(paste(Species, Transcript_id, sep = "::")),
      total_genes     = n_distinct(paste(Species, GO_gene_id, sep = "::")),
      .groups = "drop"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4. Filter edges
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Keep only pairs co-occurring in at least min_families_pair distinct families
  edges_filtered <- edges_raw %>%
    filter(n_families_pair >= min_families_pair)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5. Compute clade-specific orthology metrics
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Retain ortholog pairs where the focal transcript belongs to the selected clade
  gene_orth <- orth_pairs_df %>%
    filter(
      Species_focal %in% focal_species,
      !(Species_ortholog %in% focal_species)
    ) %>%
    group_by(Focal_pep_id) %>%
    summarise(
      n_ortholog_families = n_distinct(Family_ortholog),
      n_ortholog_trans    = n_distinct(Ortholog_pep_id),
      n_ortholog_genes    = n_distinct(Ortholog_gene_id),
      n_ortholog_species  = n_distinct(Species_ortholog),
      .groups = "drop"
    ) %>%
    mutate(has_ortholog = TRUE) %>%
    dplyr::rename(Transcript_id = Focal_pep_id)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6. Compute domain-level statistics
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Join orthology flags to the domain x transcript x gene table
  by_trans_and_gene <- domains_df %>%
    distinct(ipr_acc, ipr_desc, Transcript_id, GO_gene_id, Species) %>%
    left_join(gene_orth, by = "Transcript_id") %>%
    mutate(
      has_ortholog        = replace_na(has_ortholog, FALSE),
      n_ortholog_families = replace_na(n_ortholog_families, 0L),
      n_ortholog_genes    = replace_na(n_ortholog_genes, 0L),
      n_ortholog_trans    = replace_na(n_ortholog_trans, 0L)
    )
  
  # Aggregate domain-level orthology statistics
  domain_orth <- by_trans_and_gene %>%
    group_by(ipr_acc, ipr_desc) %>%
    summarise(
      n_trans_domain = n_distinct(Transcript_id),
      n_gene_domain  = n_distinct(GO_gene_id),
      n_trans_with_ortholog = n_distinct(Transcript_id[has_ortholog]),
      prop_trans_with_ortholog = if_else(n_trans_domain > 0,
                                         n_trans_with_ortholog / n_trans_domain,
                                         0),
      n_gene_with_ortholog = n_distinct(GO_gene_id[
        ave(has_ortholog, GO_gene_id, FUN = any)
      ]),
      prop_gene_with_ortholog = if_else(n_gene_domain > 0,
                                        n_gene_with_ortholog / n_gene_domain,
                                        0),
      .groups = "drop"
    ) %>%
    dplyr::rename(
      !!paste0("n_trans_with_", orthology_suffix, "_ortholog") :=
        n_trans_with_ortholog,
      !!paste0("prop_trans_with_", orthology_suffix, "_ortholog") :=
        prop_trans_with_ortholog,
      !!paste0("n_gene_with_", orthology_suffix, "_ortholog") :=
        n_gene_with_ortholog,
      !!paste0("prop_gene_with_", orthology_suffix, "_ortholog") :=
        prop_gene_with_ortholog
    )
  
  # Per-species transcript and gene counts per domain
  trans_and_gene_per_species <- by_trans_and_gene %>%
    group_by(ipr_acc, ipr_desc, Species) %>%
    summarise(
      n_trans_domain = n_distinct(Transcript_id),
      n_gene_domain  = n_distinct(GO_gene_id),
      .groups = "drop"
    )
  
  # Compute domain-level RRI values
  df_importance_domains <- trans_and_gene_per_species %>%
    group_by(Species) %>%
    mutate(
      raw_rank_trans = dense_rank(dplyr::desc(n_trans_domain)),
      max_rank_species_trans = max(raw_rank_trans),
      rri_trans = ifelse(max_rank_species_trans > 1,
                         (max_rank_species_trans - raw_rank_trans) /
                           (max_rank_species_trans - 1),
                         1.0),
      raw_rank_genes = dense_rank(dplyr::desc(n_gene_domain)),
      max_rank_species_genes = max(raw_rank_genes),
      rri_genes = ifelse(max_rank_species_genes > 1,
                         (max_rank_species_genes - raw_rank_genes) /
                           (max_rank_species_genes - 1),
                         1.0)
    ) %>%
    ungroup() %>%
    group_by(ipr_acc, ipr_desc) %>%
    summarise(
      n_species = n_distinct(Species),
      median_rri_trans    = median(rri_trans, na.rm = TRUE),
      mad_rri_trans       = mad(rri_trans, constant = 1.4826, na.rm = TRUE),
      total_trans         = sum(n_trans_domain, na.rm = TRUE),
      mean_trans_domain   = mean(n_trans_domain, na.rm = TRUE),
      median_trans_domain = median(n_trans_domain, na.rm = TRUE),
      median_rri_genes    = median(rri_genes, na.rm = TRUE),
      mad_rri_genes       = mad(rri_genes, constant = 1.4826, na.rm = TRUE),
      total_genes         = sum(n_gene_domain, na.rm = TRUE),
      mean_gene_domain    = mean(n_gene_domain, na.rm = TRUE),
      median_gene_domain  = median(n_gene_domain, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      mad_rri_trans = replace_na(mad_rri_trans, 0),
      mad_rri_genes = replace_na(mad_rri_genes, 0)
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 7. Compute pair-level RRI before network filtering
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Helper function to compute transcript-level or gene-level pair RRI
  compute_pair_rri <- function(level = c("trans", "gene")) {
    
    level <- match.arg(level)
    
    if (level == "trans") {
      domain_presence <- by_trans_and_gene %>%
        distinct(Species, Transcript_id, GO_gene_id, ipr_acc, ipr_desc)
      
      pair_counts <- domain_presence %>%
        group_by(Species, Transcript_id, GO_gene_id) %>%
        summarise(domains = list(sort(unique(ipr_desc))), .groups = "drop") %>%
        mutate(
          pairs = map(domains, ~ {
            if (length(.x) < 2) return(NULL)
            combn(.x, 2, simplify = FALSE)
          })
        ) %>%
        dplyr::select(-domains) %>%
        unnest(pairs) %>%
        mutate(
          domain_1 = map_chr(pairs, 1),
          domain_2 = map_chr(pairs, 2)
        ) %>%
        group_by(Species, domain_1, domain_2) %>%
        summarise(
          n_trans_pair = n_distinct(Transcript_id),
          n_gene_pair_from_trans = n_distinct(GO_gene_id),
          .groups = "drop"
        )
      
      pair_importance <- pair_counts %>%
        group_by(Species) %>%
        mutate(
          raw_rank_pair_trans = dense_rank(dplyr::desc(n_trans_pair)),
          max_rank_species_pair_trans = max(raw_rank_pair_trans),
          rri_pair_trans = ifelse(max_rank_species_pair_trans > 1,
                                  (max_rank_species_pair_trans - raw_rank_pair_trans) /
                                    (max_rank_species_pair_trans - 1),
                                  1.0)
        ) %>%
        ungroup() %>%
        group_by(domain_1, domain_2) %>%
        summarise(
          n_species_pair_rri = n_distinct(Species),
          median_rri_pair_trans = median(rri_pair_trans, na.rm = TRUE),
          mad_rri_pair_trans = mad(rri_pair_trans, constant = 1.4826, na.rm = TRUE),
          total_trans_pair = sum(n_trans_pair, na.rm = TRUE),
          mean_trans_pair = mean(n_trans_pair, na.rm = TRUE),
          median_trans_pair = median(n_trans_pair, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        mutate(mad_rri_pair_trans = replace_na(mad_rri_pair_trans, 0))
      
    } else {
      domain_presence <- by_trans_and_gene %>%
        distinct(Species, GO_gene_id, ipr_acc, ipr_desc)
      
      pair_counts <- domain_presence %>%
        group_by(Species, GO_gene_id) %>%
        summarise(domains = list(sort(unique(ipr_desc))), .groups = "drop") %>%
        mutate(
          pairs = map(domains, ~ {
            if (length(.x) < 2) return(NULL)
            combn(.x, 2, simplify = FALSE)
          })
        ) %>%
        dplyr::select(-domains) %>%
        unnest(pairs) %>%
        mutate(
          domain_1 = map_chr(pairs, 1),
          domain_2 = map_chr(pairs, 2)
        ) %>%
        group_by(Species, domain_1, domain_2) %>%
        summarise(n_gene_pair = n_distinct(GO_gene_id), .groups = "drop")
      
      pair_importance <- pair_counts %>%
        group_by(Species) %>%
        mutate(
          raw_rank_pair_genes = dense_rank(dplyr::desc(n_gene_pair)),
          max_rank_species_pair_genes = max(raw_rank_pair_genes),
          rri_pair_genes = ifelse(max_rank_species_pair_genes > 1,
                                  (max_rank_species_pair_genes - raw_rank_pair_genes) /
                                    (max_rank_species_pair_genes - 1),
                                  1.0)
        ) %>%
        ungroup() %>%
        group_by(domain_1, domain_2) %>%
        summarise(
          n_species_pair_rri = n_distinct(Species),
          median_rri_pair_genes = median(rri_pair_genes, na.rm = TRUE),
          mad_rri_pair_genes = mad(rri_pair_genes, constant = 1.4826, na.rm = TRUE),
          total_gene_pair = sum(n_gene_pair, na.rm = TRUE),
          mean_gene_pair = mean(n_gene_pair, na.rm = TRUE),
          median_gene_pair = median(n_gene_pair, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        mutate(mad_rri_pair_genes = replace_na(mad_rri_pair_genes, 0))
    }
    
    pair_importance
  }
  
  # Calculate pair-level RRI on all detected pairs before edge filtering
  df_importance_pairs_trans <- compute_pair_rri("trans")
  df_importance_pairs_gene  <- compute_pair_rri("gene")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 8. Build raw node table and flag isolated nodes
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Domains present in at least one filtered edge
  domains_in_edges <- unique(c(edges_filtered$domA, edges_filtered$domB))
  
  # Append taxonomic breadth for all domains
  domains_n_families <- domains_df %>%
    group_by(ipr_desc) %>%
    summarise(n_families_domain = n_distinct(Species_family), .groups = "drop") %>%
    dplyr::rename(id = ipr_desc)
  
  # Merge RRI and orthology summaries
  nodes_raw <- df_importance_domains %>%
    left_join(domain_orth, by = c("ipr_acc", "ipr_desc")) %>%
    dplyr::rename(id = ipr_desc) %>%
    dplyr::select(-total_trans, -total_genes) %>%
    left_join(domains_n_families, by = "id") %>%
    mutate(is_isolated = !id %in% domains_in_edges)
  
  # Optionally remove isolated nodes
  if (!keep_isolated) {
    nodes_raw <- nodes_raw %>%
      filter(!is_isolated)
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 9. Annotate nodes with convergence scores and visual style
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Gene-level annotation
  nodes_gene <- annotate_nodes_network(
    nodes_df = nodes_raw,
    use_gene_level = TRUE,
    pal = pal,
    n_cols = n_cols,
    orthology_suffix = orthology_suffix,
    cols_to_show = cols_to_show
  )
  
  # Isoform-level annotation
  nodes_trans <- annotate_nodes_network(
    nodes_df = nodes_raw,
    use_gene_level = FALSE,
    pal = pal,
    n_cols = n_cols,
    orthology_suffix = orthology_suffix,
    cols_to_show = cols_to_show
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 10. Build visNetwork-ready edge tables with pair-level RRI
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Build gene-level edge table
  edges_gene <- edges_filtered %>%
    transmute(
      from = domA,
      to   = domB,
      n_species_pair,
      n_families_pair,
      total_isoforms,
      total_genes
    ) %>%
    mutate(
      domain_1 = pmin(from, to),
      domain_2 = pmax(from, to)
    ) %>%
    left_join(df_importance_pairs_gene, by = c("domain_1", "domain_2")) %>%
    mutate(
      width = ifelse(is.na(median_rri_pair_genes), 1, 1 + median_rri_pair_genes * 14),
      value = width,
      title = paste0(
        "<p><b>", from, " – ", to, "</b><br/>",
        "Families with pair: ", n_families_pair, "<br/>",
        "Species with pair: ", n_species_pair, "<br/>",
        "Total genes with pair: ", total_genes, "<br/>",
        "Pair-level median RRI (genes): ", round(median_rri_pair_genes, 3), "<br/>",
        "Pair-level MAD RRI (genes): ", round(mad_rri_pair_genes, 3), "<br/>",
        "Species represented in pair-RRI: ", n_species_pair_rri, "<br/>",
        "Mean genes with pair: ", round(mean_gene_pair, 2), "<br/>",
        "Median genes with pair: ", round(median_gene_pair, 2), "</p>"
      )
    )
  
  # Build transcript-level edge table
  edges_trans <- edges_filtered %>%
    transmute(
      from = domA,
      to   = domB,
      n_species_pair,
      n_families_pair,
      total_isoforms,
      total_genes
    ) %>%
    mutate(
      domain_1 = pmin(from, to),
      domain_2 = pmax(from, to)
    ) %>%
    left_join(df_importance_pairs_trans, by = c("domain_1", "domain_2")) %>%
    mutate(
      width = ifelse(is.na(median_rri_pair_trans), 1, 1 + median_rri_pair_trans * 14),
      value = width,
      title = paste0(
        "<p><b>", from, " – ", to, "</b><br/>",
        "Families with pair: ", n_families_pair, "<br/>",
        "Species with pair: ", n_species_pair, "<br/>",
        "Total isoforms with pair: ", total_isoforms, "<br/>",
        "Pair-level median RRI (transcripts): ", round(median_rri_pair_trans, 3), "<br/>",
        "Pair-level MAD RRI (transcripts): ", round(mad_rri_pair_trans, 3), "<br/>",
        "Species represented in pair-RRI: ", n_species_pair_rri, "<br/>",
        "Mean transcripts with pair: ", round(mean_trans_pair, 2), "<br/>",
        "Median transcripts with pair: ", round(median_trans_pair, 2), "</p>"
      )
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 11. Return results
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    clade = clade,
    orthology_suffix = orthology_suffix,
    nodes_gene = nodes_gene,
    nodes_trans = nodes_trans,
    edges_gene = edges_gene,
    edges_trans = edges_trans,
    edges_raw = edges_raw,
    domains_df = domains_df,
    domain_importance = df_importance_domains,
    pair_importance_gene = df_importance_pairs_gene,
    pair_importance_trans = df_importance_pairs_trans
  )
}



#' Filter network nodes by edge presence or minimum gene-level RRI
#'
#' Retains nodes from a node dataframe that either appear in at least one edge
#' as source or target, or, if isolated, have a minimum value in
#' \code{median_rri_genes}. This is useful for keeping all connected nodes while
#' retaining only high-importance disconnected domains.
#'
#' @param nodes A dataframe of network nodes, typically a \code{nodes_gene}
#'   dataframe. Must contain a column matching \code{domain_col} and a numeric
#'   \code{median_rri_genes} column.
#' @param edges A dataframe of network edges. Must contain a \code{from} column
#'   and a \code{to} column whose values correspond to node ids in
#'   \code{nodes}.
#' @param min_median_rri_genes Numeric. Minimum \code{median_rri_genes} value
#'   required to retain an isolated node. Connected nodes are retained
#'   regardless of this threshold.
#' @param domain_col Character. Name of the column in \code{nodes} that holds
#'   the domain identifier, used to match against \code{edges}. Default
#'   \code{"id"}.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Collects the union of all node ids that appear in either
#' the \code{from} or \code{to} column of \code{edges}. These are considered
#' connected nodes and are retained unconditionally.
#'
#' \strong{Step 2.} Identifies isolated nodes — those whose value in
#' \code{domain_col} does not appear in the edge set — and retains only those
#' with \code{median_rri_genes >= min_median_rri_genes}.
#'
#' \strong{Step 3.} Returns the subset of \code{nodes} corresponding to the
#' union of connected nodes and qualifying isolated high-RRI nodes, preserving
#' the original row order and all columns.
#'
#' @return A dataframe with the same columns as \code{nodes}, containing only
#'   the rows that pass the filter.
#'
#' @examples
#' # Keep all connected nodes, plus isolated nodes with median gene-level RRI >= 2
#' nodes_filt <- filter_nodes_by_edges_or_min_rri(
#'   nodes = net_family_specific$nodes_gene,
#'   edges = net_family_specific$edges_gene,
#'   min_median_rri_genes = 2
#' )
#'
#' # Use a different domain identifier column
#' nodes_filt <- filter_nodes_by_edges_or_min_rri(
#'   nodes = net_generalist$nodes_gene,
#'   edges = net_generalist$edges_gene,
#'   min_median_rri_genes = 1.5,
#'   domain_col = "id"
#' )
filter_nodes_by_edges_or_min_rri <- function(nodes,
                                             edges,
                                             min_median_rri_genes,
                                             domain_col = "id") {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Input validation
  # ─────────────────────────────────────────────────────────────────────────────
  
  if (!is.data.frame(nodes)) stop("`nodes` must be a dataframe.")
  if (!is.data.frame(edges)) stop("`edges` must be a dataframe.")
  if (!domain_col %in% names(nodes)) {
    stop("Column '", domain_col, "' not found in `nodes`. ",
         "Use the `domain_col` argument to specify the correct column name.")
  }
  if (!"median_rri_genes" %in% names(nodes)) {
    stop("`nodes` must contain a 'median_rri_genes' column.")
  }
  if (!is.numeric(nodes$median_rri_genes)) {
    stop("`median_rri_genes` must be numeric.")
  }
  if (!"from" %in% names(edges)) stop("`edges` must contain a 'from' column.")
  if (!"to"   %in% names(edges)) stop("`edges` must contain a 'to' column.")
  if (!is.numeric(min_median_rri_genes) || length(min_median_rri_genes) != 1) {
    stop("`min_median_rri_genes` must be a single numeric value.")
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Collect all node ids that appear in at least one edge
  # ─────────────────────────────────────────────────────────────────────────────
  
  connected_ids <- union(edges$from, edges$to)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Identify isolated nodes passing the median RRI genes threshold
  # ─────────────────────────────────────────────────────────────────────────────
  
  isolated_passing_ids <- nodes %>%
    dplyr::filter(
      !.data[[domain_col]] %in% connected_ids,
      .data[["median_rri_genes"]] >= min_median_rri_genes
    ) %>%
    dplyr::pull(.data[[domain_col]])
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 3. Subset nodes, preserving original row order and all columns
  # ─────────────────────────────────────────────────────────────────────────────
  
  ids_to_keep    <- union(connected_ids, isolated_passing_ids)
  nodes_filtered <- nodes %>% dplyr::filter(.data[[domain_col]] %in% ids_to_keep)
  
  return(nodes_filtered)
}



#' Prepare network nodes and edges for Cytoscape visualization
#'
#' Updates node colors and computes edge colors and widths for export to
#' Cytoscape. Node \code{color.background} and \code{color.border} are derived
#' from the existing \code{color} column. Edge colors are blended from the
#' background colors of their endpoint nodes, and edge \code{value} is set
#' from the gene-level pair RRI already present in the edge table.
#'
#' @param nodes_df A node dataframe containing at minimum columns \code{id},
#'   \code{color} (hexadecimal, used to derive background and border) and
#'   \code{color.background} (used for edge color blending).
#'
#' @param edges_df An edge dataframe containing at minimum columns \code{from},
#'   \code{to} and \code{median_rri_pair_genes}.
#'
#' @param min_width Numeric. Minimum edge width assigned when
#'   \code{median_rri_pair_genes} is \code{NA} or zero. Default \code{1}.
#'
#' @param max_width Numeric. Maximum edge width assigned when
#'   \code{median_rri_pair_genes} equals 1. Default \code{15}.
#'
#' @details
#' \strong{Nodes:} \code{color.background} is set from \code{color} and
#' \code{color.border} is darkened by 0.45 via \code{colorspace::darken}.
#'
#' \strong{Edges:} \code{value} and \code{width} are mapped from
#' \code{median_rri_pair_genes} onto the interval
#' [\code{min_width}, \code{max_width}] using
#' \code{min_width + median_rri_pair_genes * (max_width - min_width)}.
#' Edges with \code{NA} receive \code{min_width}. Edge \code{color} is
#' blended at 50/50 from the \code{color.background} of the two endpoint
#' nodes using the internal helpers \code{.color_to_rgb}, \code{.mix_rgb}
#' and \code{.rgb_to_hex}.
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{\code{nodes}}{Input \code{nodes_df} with updated
#'     \code{color.background} and \code{color.border}.}
#'   \item{\code{edges}}{Input \code{edges_df} with updated \code{value},
#'     \code{width} and \code{color} columns.}
#' }
#'
#' @examples
#' \dontrun{
#'
#' net_cyto <- prepare_network_for_cytoscape(
#'   nodes_df  = net_bryo_dfs$nodes,
#'   edges_df  = net_bryo_dfs$edges
#' )
#'
#' # Custom width range
#' net_cyto <- prepare_network_for_cytoscape(
#'   nodes_df  = net_bryo_dfs$nodes,
#'   edges_df  = net_bryo_dfs$edges,
#'   min_width = 0.5,
#'   max_width = 10
#' )
#'
#' net_cyto$nodes
#' net_cyto$edges
#'
#' }
prepare_network_for_cytoscape <- function(nodes_df,
                                          edges_df,
                                          min_width = 1,
                                          max_width = 15) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Update node colors
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes_processed <- nodes_df %>%
    dplyr::mutate(
      color.background = color,
      color.border     = colorspace::darken(color, amount = 0.45)
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Update edge value/width and blend edge colors
  # ─────────────────────────────────────────────────────────────────────────────
  
  node_color_map <- nodes_processed %>%
    dplyr::select(id, node_bg = `color.background`) %>%
    dplyr::distinct() %>%
    dplyr::mutate(node_bg = as.character(node_bg))
  
  edges_processed <- edges_df %>%
    dplyr::mutate(
      width = dplyr::if_else(
        is.na(median_rri_pair_genes),
        min_width,
        min_width + median_rri_pair_genes * (max_width - min_width)
      ),
      value = width
    ) %>%
    dplyr::left_join(node_color_map, by = c("from" = "id")) %>%
    dplyr::rename(from_bg = node_bg) %>%
    dplyr::left_join(node_color_map, by = c("to" = "id")) %>%
    dplyr::rename(to_bg = node_bg) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      color = {
        rgb_from <- .color_to_rgb(from_bg)
        rgb_to   <- .color_to_rgb(to_bg)
        .rgb_to_hex(.mix_rgb(rgb_from, rgb_to, w = 0.5))
      }
    ) %>%
    dplyr::ungroup()
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Return
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    nodes = nodes_processed,
    edges = edges_processed
  )
}

#' Assign unified module labels across Tracheophyta, Bryophyta and Chlorophyta
#'
#' Performs Leiden community detection for Bryophyta and Chlorophyta networks
#' and assigns unified module identifiers using previously defined module
#' labels from Tracheophyta-derived reference networks.
#'
#' Module numbering is always derived exclusively from Family-specific (FS)
#' Tracheophyta modules. Generalist and Intermediate summaries are used only
#' to align fragment letters when a number is split across multiple modules.
#'
#' \strong{Naming logic:}
#' \enumerate{
#'   \item A module's number comes solely from its overlap with FS modules.
#'         Generalist and Intermediate never contribute numbers to the label.
#'   \item If a module has no overlap with any FS module it is considered
#'         "pure" and receives a new sequential number (\code{MB}/\code{MC}).
#'   \item For Chlorophyta pure modules, Bryophyta pure modules are checked
#'         first before assigning a new number.
#' }
#'
#' \strong{Fragment letter logic (per-number, Option B):}
#'
#' When a reference number \code{n} (from FS) appears in two or more modules
#' of the current network (whether as primary or secondary reference within FS),
#' all such modules are fragments of \code{n} and receive a per-number letter.
#' Letters are aligned against prior labeled networks in this order:
#' \itemize{
#'   \item Bryophyta: FS → Generalist → Intermediate
#'   \item Chlorophyta: FS → Generalist → Intermediate → Bryophyta
#' }
#' If a prior network already has the number split, the current network's
#' fragments inherit the matching letters based on node overlap
#' (\code{min_shared}). Fragments with insufficient overlap get the next
#' available letter ordered by descending \code{n_nodes}.
#'
#' @param net_fam_spec A module-level label summary dataframe for the
#'   Tracheophyta Family-specific network, as returned in
#'   \code{$fam_spec$label_summary} by
#'   \code{assign_module_labels_tracheophyta}. Must contain columns
#'   \code{node_ids} (list), \code{local_label}, \code{ref_nums} (list).
#'   \code{MFS} prefixes are internally renamed to \code{MT}.
#'
#' @param nodes_generalist A node-level dataframe for the Tracheophyta
#'   Generalist network with at minimum columns \code{id} and
#'   \code{local_label}. Used only for fragment letter alignment.
#'   As returned in \code{$generalist$nodes_labeled}.
#'
#' @param nodes_intermediate A node-level dataframe for the Tracheophyta
#'   Intermediate network with at minimum columns \code{id} and
#'   \code{local_label}. Used only for fragment letter alignment.
#'   As returned in \code{$intermediate$nodes_labeled}.
#'
#' @param summary_generalist_full The full label summary for Generalist,
#'   as returned in \code{$generalist$label_summary}. Must contain
#'   \code{node_ids}, \code{ref_nums} and \code{local_label}.
#'
#' @param summary_intermediate_full The full label summary for Intermediate,
#'   as returned in \code{$intermediate$label_summary}. Must contain
#'   \code{node_ids}, \code{ref_nums} and \code{local_label}.
#'
#' @param net_bryophyta A network list for Bryophyta containing:
#'   \describe{
#'     \item{\code{nodes}}{Node dataframe with at least an \code{id} column}
#'     \item{\code{edges}}{Edge dataframe compatible with
#'     \code{igraph::graph_from_data_frame}}
#'   }
#'
#' @param net_chlorophyta A network list for Chlorophyta with the same
#'   structure as \code{net_bryophyta}.
#'
#' @param leiden_resolution Numeric. Resolution parameter passed to
#'   \code{igraph::cluster_leiden}. Default \code{1}.
#'
#' @param leiden_iterations Integer. Number of Leiden optimization iterations.
#'   Default \code{1000}.
#'
#' @param min_shared Integer. Minimum shared nodes required to inherit a
#'   fragment letter from a prior network, or to match Bryophyta pure modules
#'   during Chlorophyta assignment. Default \code{2}.
#'
#' @return A named list with three elements:
#' \describe{
#'   \item{\code{bryophyta}}{List with \code{nodes_labeled} and
#'     \code{label_summary}.}
#'   \item{\code{chlorophyta}}{List with \code{nodes_labeled} and
#'     \code{label_summary}.}
#' }
#'
#' @examples
#' \dontrun{
#'
#' trach <- assign_module_labels_tracheophyta(
#'   net_fam_spec     = net_famSpec_dfs,
#'   net_generalist   = net_generalist_dfs,
#'   net_intermediate = net_intermediate_dfs
#' )
#'
#' clades <- assign_module_labels_clades(
#'   net_fam_spec              = trach$fam_spec$label_summary,
#'   nodes_generalist          = trach$generalist$nodes_labeled,
#'   nodes_intermediate        = trach$intermediate$nodes_labeled,
#'   summary_generalist_full   = trach$generalist$label_summary,
#'   summary_intermediate_full = trach$intermediate$label_summary,
#'   net_bryophyta             = net_bryo_dfs,
#'   net_chlorophyta           = net_chlam_dfs
#' )
#'
#' bryo_nodes  <- clades$bryophyta$nodes_labeled
#' chlam_nodes <- clades$chlorophyta$nodes_labeled
#'
#' }
assign_module_labels_clades <- function(
    net_fam_spec,
    nodes_generalist,
    nodes_intermediate,
    summary_generalist_full,
    summary_intermediate_full,
    net_bryophyta,
    net_chlorophyta,
    leiden_resolution = 1,
    leiden_iterations = 1000,
    min_shared        = 2
) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Helper functions
  # ─────────────────────────────────────────────────────────────────────────────
  
  extract_num <- function(label) {
    as.integer(stringr::str_extract(
      as.character(label),
      "(?<=[A-Z]{2,3})\\d+"
    ))
  }
  
  replace_prefix <- function(label, old_prefix, new_prefix) {
    stringr::str_replace(
      as.character(label),
      paste0("^", old_prefix),
      new_prefix
    )
  }
  
  make_letters <- function(n) LETTERS[seq_len(n)]
  
  # Extract fragment letter for a specific number from a label
  # e.g. extract_letter_for_num("MB29B", 29) -> "B"
  #      extract_letter_for_num("MB1Ax29B", 29) -> "B"
  extract_letter_for_num <- function(label, num) {
    pat <- paste0(num, "([A-Z]?)(?:x|$)")
    m   <- regmatches(label, regexpr(pat, label, perl = TRUE))
    if (length(m) == 0 || m == "") return(NA_character_)
    letter <- sub(paste0(num, "([A-Z]?).*"), "\\1", m)
    if (letter == "") NA_character_ else letter
  }
  
  # Build node-level reference map (id -> ref_num) from a node-level table
  build_ref <- function(nodes) {
    nodes %>%
      dplyr::select(id, local_label) %>%
      dplyr::filter(!is.na(local_label)) %>%
      dplyr::distinct() %>%
      dplyr::mutate(ref_num = extract_num(local_label))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Prepare Tracheophyta reference labels
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Rename MFS -> MT in the FS summary (kept for return and letter alignment)
  nodes_trach <- net_fam_spec %>%
    dplyr::mutate(
      local_label      = replace_prefix(local_label,      "MFS", "MT"),
      module_new_label = replace_prefix(module_new_label, "MFS", "MT")
    )
  
  summary_fs_full <- nodes_trach
  
  # Expand FS label_summary (module-level with node_ids list) into node-level
  # table for building the reference map
  ref_trach <- net_fam_spec %>%
    dplyr::select(node_ids, local_label) %>%
    tidyr::unnest(node_ids) %>%
    dplyr::rename(id = node_ids) %>%
    dplyr::mutate(
      local_label = replace_prefix(local_label, "MFS", "MT")
    ) %>%
    build_ref()
  
  # FS ref_num is the ONLY source of module numbers for Bryo and Chlam.
  # Generalist and Intermediate node tables are used only for letter alignment
  # via their summaries, not for numbering.
  all_used_nums <- c(
    ref_trach$ref_num,
    # Also reserve numbers already used in Gen and Int to avoid collisions
    extract_num(nodes_generalist$local_label),
    extract_num(nodes_intermediate$local_label)
  ) %>%
    na.omit() %>%
    unique()
  
  max_used_num <- max(all_used_nums, na.rm = TRUE)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Leiden community detection
  # ─────────────────────────────────────────────────────────────────────────────
  
  run_leiden <- function(net, module_col) {
    
    g <- igraph::graph_from_data_frame(
      d        = net$edges,
      directed = FALSE
    )
    
    cl <- igraph::cluster_leiden(
      graph              = g,
      objective_function = "modularity",
      weights            = NULL,
      resolution         = leiden_resolution,
      beta               = 0.01,
      n_iterations       = leiden_iterations
    )
    
    connected_df <- data.frame(
      id        = igraph::V(g)$name,
      module_id = as.character(igraph::membership(cl)),
      stringsAsFactors = FALSE
    )
    
    isolated_ids <- setdiff(net$nodes$id, igraph::V(g)$name)
    
    isolated_df <- if (length(isolated_ids) > 0) {
      data.frame(
        id        = isolated_ids,
        module_id = paste0("singleton_", seq_along(isolated_ids)),
        stringsAsFactors = FALSE
      )
    } else {
      data.frame(id = character(0), module_id = character(0))
    }
    
    dplyr::bind_rows(connected_df, isolated_df) %>%
      dplyr::rename(!!module_col := module_id)
  }
  
  modules_bryo  <- run_leiden(net_bryophyta,   "module_id_bryo")
  modules_chlam <- run_leiden(net_chlorophyta, "module_id_chlam")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Summarize overlap against FS reference ONLY
  #    ref_nums contains only FS numbers — Gen/Int never contribute numbers
  # ─────────────────────────────────────────────────────────────────────────────
  
  summarise_against_ref_trach <- function(modules_df, module_col) {
    
    modules_df %>%
      dplyr::left_join(ref_trach, by = "id") %>%
      dplyr::group_by(.data[[module_col]]) %>%
      dplyr::summarise(
        n_nodes  = dplyr::n(),
        node_ids = list(sort(unique(id))),
        ref_nums = list(sort(unique(na.omit(ref_num)))),
        .groups  = "drop"
      ) %>%
      dplyr::mutate(
        primary_ref = purrr::map_int(ref_nums, function(x) {
          if (length(x) == 0L) NA_integer_ else x[1L]
        }),
        secondary_refs = purrr::map(ref_nums, function(x) {
          if (length(x) <= 1L) integer(0) else x[-1L]
        })
      )
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4. Fragment letter assignment (Option B, per-number, prior-aligned)
  #
  #    prior_summaries: list of label_summary dataframes from prior networks.
  #    Each must have node_ids (list), ref_nums (list), local_label columns.
  #    Letters for each fragmented FS number are aligned against those summaries.
  # ─────────────────────────────────────────────────────────────────────────────
  
  assign_fragment_letters <- function(summary_df,
                                      module_col,
                                      prior_summaries = list()) {
    
    summary_df$letter_map <- vector("list", nrow(summary_df))
    for (i in seq_len(nrow(summary_df))) {
      summary_df$letter_map[[i]] <- setNames(character(0), character(0))
    }
    
    # Only FS numbers are in ref_nums, so all fragmentation is FS-based
    all_nums <- sort(unique(unlist(summary_df$ref_nums)))
    
    for (n in all_nums) {
      
      contains_n <- which(
        purrr::map_lgl(summary_df$ref_nums, ~ n %in% .x)
      )
      
      if (length(contains_n) <= 1L) next
      
      # Collect prior fragments of number n from all prior_summaries
      prior_fragments <- purrr::map_dfr(prior_summaries, function(ps) {
        
        if (!all(c("ref_nums", "local_label", "node_ids") %in% names(ps))) {
          return(tibble::tibble())
        }
        
        ps %>%
          dplyr::filter(
            !is.na(local_label),
            purrr::map_lgl(ref_nums, ~ n %in% .x)
          ) %>%
          dplyr::mutate(
            prior_letter = purrr::map_chr(
              local_label,
              ~ extract_letter_for_num(.x, n)
            )
          ) %>%
          dplyr::filter(!is.na(prior_letter)) %>%
          dplyr::select(node_ids, prior_letter)
      })
      
      node_overlap_count <- function(x, y) length(intersect(x, y))
      
      if (nrow(prior_fragments) > 0) {
        
        overlap_mat <- matrix(
          0L,
          nrow = length(contains_n),
          ncol = nrow(prior_fragments)
        )
        
        for (i in seq_along(contains_n)) {
          cur_nodes <- summary_df$node_ids[[contains_n[i]]]
          for (j in seq_len(nrow(prior_fragments))) {
            overlap_mat[i, j] <- node_overlap_count(
              cur_nodes,
              prior_fragments$node_ids[[j]]
            )
          }
        }
        
        used_prior_letters <- character(0)
        assigned_letters   <- rep(NA_character_, length(contains_n))
        
        flat_order <- order(-as.vector(overlap_mat))
        
        for (pos in flat_order) {
          i_cur   <- ((pos - 1L) %% length(contains_n)) + 1L
          j_prior <- ((pos - 1L) %/% length(contains_n)) + 1L
          
          if (!is.na(assigned_letters[i_cur])) next
          if (prior_fragments$prior_letter[j_prior] %in% used_prior_letters) next
          if (overlap_mat[i_cur, j_prior] < min_shared) next
          
          assigned_letters[i_cur] <- prior_fragments$prior_letter[j_prior]
          used_prior_letters <- c(
            used_prior_letters,
            prior_fragments$prior_letter[j_prior]
          )
        }
        
        used_letters   <- unique(c(used_prior_letters, na.omit(assigned_letters)))
        unassigned_idx <- which(is.na(assigned_letters))
        
        if (length(unassigned_idx) > 0) {
          stable_order  <- unassigned_idx[
            order(-summary_df$n_nodes[contains_n[unassigned_idx]])
          ]
          avail_letters <- setdiff(LETTERS, used_letters)
          for (k in seq_along(stable_order)) {
            assigned_letters[stable_order[k]] <- avail_letters[k]
            used_letters <- c(used_letters, avail_letters[k])
          }
        }
        
      } else {
        
        stable_order     <- order(-summary_df$n_nodes[contains_n])
        assigned_letters <- character(length(contains_n))
        assigned_letters[stable_order] <- make_letters(length(contains_n))
      }
      
      for (i in seq_along(contains_n)) {
        lm <- summary_df$letter_map[[contains_n[i]]]
        lm[as.character(n)] <- assigned_letters[i]
        summary_df$letter_map[[contains_n[i]]] <- lm
      }
    }
    
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5. Assemble local_label from ref_nums + letter_map
  # ─────────────────────────────────────────────────────────────────────────────
  
  build_labels_from_letter_map <- function(summary_df, prefix) {
    
    summary_df$local_label <- NA_character_
    
    has_refs <- which(
      purrr::map_lgl(summary_df$ref_nums, ~ length(.x) > 0L)
    )
    
    for (i in has_refs) {
      nums  <- summary_df$ref_nums[[i]]
      lm    <- summary_df$letter_map[[i]]
      
      parts <- purrr::map_chr(nums, function(n) {
        letter <- if (as.character(n) %in% names(lm)) lm[[as.character(n)]] else ""
        paste0(n, letter)
      })
      
      summary_df$local_label[i] <- paste0(
        prefix,
        parts[1L],
        if (length(parts) > 1L)
          paste0("x", paste(parts[-1L], collapse = "x"))
        else
          ""
      )
    }
    
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6. Assign new sequential numbers to unlabeled (pure) modules
  #    ordered by descending n_nodes
  # ─────────────────────────────────────────────────────────────────────────────
  
  assign_new_numbers <- function(summary_df, prefix, start_num) {
    
    idx_unlab <- which(is.na(summary_df$local_label))
    
    if (length(idx_unlab) > 0) {
      unlab_order <- idx_unlab[order(-summary_df$n_nodes[idx_unlab])]
      summary_df$local_label[unlab_order] <- paste0(
        prefix,
        seq(from = start_num + 1L, length.out = length(unlab_order))
      )
    }
    
    attr(summary_df, "last_num") <- start_num + length(idx_unlab)
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 7. Full pipeline for one clade network
  # ─────────────────────────────────────────────────────────────────────────────
  
  label_clade_network <- function(modules_df,
                                  module_col,
                                  prefix,
                                  start_num,
                                  prior_summaries = list()) {
    
    # Summarise against FS reference ONLY for numbering
    summary_df <- summarise_against_ref_trach(modules_df, module_col)
    
    # Assign per-number fragment letters aligned against prior networks
    summary_df <- assign_fragment_letters(
      summary_df, module_col, prior_summaries
    )
    
    # Build labels from ref_nums + letter_map
    summary_df <- build_labels_from_letter_map(summary_df, prefix)
    
    # Pure modules (no FS overlap) remain NA -> new numbers assigned below
    summary_df <- assign_new_numbers(summary_df, prefix, start_num)
    
    summary_df %>% dplyr::arrange(.data[[module_col]])
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 8. Build Bryophyta labels
  #    Numbers:  FS only
  #    Letters:  aligned against FS, Generalist, Intermediate summaries
  #    Pure:     new MB numbers
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_bryo <- label_clade_network(
    modules_df      = modules_bryo,
    module_col      = "module_id_bryo",
    prefix          = "MB",
    start_num       = max_used_num,
    prior_summaries = list(
      summary_fs_full,
      summary_generalist_full,
      summary_intermediate_full
    )
  )
  
  last_num_after_bryo <- attr(summary_bryo, "last_num")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 9. Build Chlorophyta labels
  #    Numbers:  FS only
  #    Letters:  aligned against FS, Generalist, Intermediate, Bryophyta
  #    Pure:     inherit from pure Bryophyta first, then new MC numbers
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_chlam <- label_clade_network(
    modules_df      = modules_chlam,
    module_col      = "module_id_chlam",
    prefix          = "MC",
    start_num       = last_num_after_bryo,
    prior_summaries = list(
      summary_fs_full,
      summary_generalist_full,
      summary_intermediate_full,
      summary_bryo
    )
  )
  
  # ── Pure Chlorophyta: try to inherit number from pure Bryophyta ───────────
  # Pure = no FS overlap (primary_ref NA) and still unlabeled
  
  bryo_pure <- summary_bryo %>%
    dplyr::filter(is.na(primary_ref)) %>%
    dplyr::mutate(bryo_num = extract_num(local_label))
  
  chlam_pure_idx <- which(
    is.na(summary_chlam$primary_ref) & is.na(summary_chlam$local_label)
  )
  
  if (length(chlam_pure_idx) > 0 && nrow(bryo_pure) > 0) {
    
    node_overlap_count <- function(x, y) length(intersect(x, y))
    
    shared_pairs <- purrr::map_dfr(chlam_pure_idx, function(i) {
      ch_nodes <- summary_chlam$node_ids[[i]]
      purrr::map_dfr(seq_len(nrow(bryo_pure)), function(j) {
        tibble::tibble(
          module_id_chlam = summary_chlam$module_id_chlam[i],
          bryo_num        = bryo_pure$bryo_num[j],
          bryo_n_nodes    = bryo_pure$n_nodes[j],
          n_shared        = node_overlap_count(
            ch_nodes, bryo_pure$node_ids[[j]]
          )
        )
      })
    }) %>%
      dplyr::filter(n_shared >= min_shared)
    
    if (nrow(shared_pairs) > 0) {
      
      for (bn in sort(unique(shared_pairs$bryo_num))) {
        
        pairs_bn <- shared_pairs %>% dplyr::filter(bryo_num == bn)
        
        chlam_rows <- which(
          summary_chlam$module_id_chlam %in% pairs_bn$module_id_chlam &
            is.na(summary_chlam$primary_ref) &
            is.na(summary_chlam$local_label)
        )
        
        if (length(chlam_rows) == 0) next
        
        if (length(chlam_rows) == 1) {
          summary_chlam$local_label[chlam_rows] <- paste0("MC", bn)
        } else {
          stable_order <- chlam_rows[
            order(
              -pairs_bn$n_shared[
                match(
                  summary_chlam$module_id_chlam[chlam_rows],
                  pairs_bn$module_id_chlam
                )
              ],
              -summary_chlam$n_nodes[chlam_rows]
            )
          ]
          letters_here <- make_letters(length(stable_order))
          for (k in seq_along(stable_order)) {
            summary_chlam$local_label[stable_order[k]] <-
              paste0("MC", bn, letters_here[k])
          }
        }
      }
    }
  }
  
  # Assign truly new MC numbers to anything still unlabeled
  summary_chlam <- assign_new_numbers(
    summary_chlam,
    prefix    = "MC",
    start_num = last_num_after_bryo
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 10. Final summaries with formatted labels
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_bryo <- summary_bryo %>%
    dplyr::mutate(
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  summary_chlam <- summary_chlam %>%
    dplyr::mutate(
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 11. Attach labels back to node tables
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes_bryo_out <- net_bryophyta$nodes %>%
    dplyr::left_join(modules_bryo, by = "id") %>%
    dplyr::left_join(
      summary_bryo %>%
        dplyr::select(module_id_bryo, local_label, module_new_label),
      by = "module_id_bryo"
    )
  
  nodes_chlam_out <- net_chlorophyta$nodes %>%
    dplyr::left_join(modules_chlam, by = "id") %>%
    dplyr::left_join(
      summary_chlam %>%
        dplyr::select(module_id_chlam, local_label, module_new_label),
      by = "module_id_chlam"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 12. Return
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    bryophyta = list(
      nodes_labeled = nodes_bryo_out,
      label_summary = summary_bryo
    ),
    chlorophyta = list(
      nodes_labeled  = nodes_chlam_out,
      label_summary = summary_chlam
    )
  )
}



#' Generate orthology and RRI module boxplots for a labeled network
#'
#' Takes a single labeled network and produces two publication-ready boxplots:
#'
#' \enumerate{
#'   \item \strong{Orthology plot}: distribution of a user-defined orthology
#'     column per module, all nodes included.
#'   \item \strong{RRI plot}: distribution of \code{median_rri_genes} per
#'     module, restricted to nodes above the per-module 75th percentile or above
#'     \code{min_rri_threshold}.
#' }
#'
#' Both plots share the same module order on the Y axis, defined by descending
#' median orthology, ties broken by descending node count.
#'
#' @param net_labeled A named list with at least a \code{nodes_labeled}
#'   element. This dataframe must contain \code{local_label}, the column
#'   specified in \code{orthology_col}, and the column specified in
#'   \code{rri_col}.
#' @param orthology_col Character. Name of the orthology column to plot.
#'   Default \code{"prop_gene_with_crossfam_ortholog"}.
#' @param rri_col Character. Name of the RRI column to plot.
#'   Default \code{"median_rri_genes"}.
#' @param min_rri_threshold Numeric. Minimum RRI value retained in the RRI plot,
#'   in addition to the per-module 75th percentile rule. Default \code{1}.
#' @param pal_orth A color palette function used to color modules by their
#'   median orthology. Default uses a blue-grey-red gradient.
#' @param pal_rri A color palette function used to color modules by their
#'   per-module 75th percentile RRI. Default uses a warm sequential gradient.
#' @param n_cols Integer. Number of gradient steps in both palettes.
#'   Default \code{100}.
#' @param darken_amount Numeric. Amount by which to darken fill colors to
#'   produce box border colors. Default \code{0.4}.
#' @param min_n_boxplot Integer. Minimum number of nodes, or filtered nodes
#'   for RRI, required to draw the boxplot layer. Groups below this threshold
#'   show only the median line and jittered points. Default \code{5}.
#' @param point_size Numeric. Size of jittered points. Default \code{2.2}.
#' @param point_stroke Numeric. Stroke width of jittered points.
#'   Default \code{0.4}.
#' @param box_linewidth Numeric. Linewidth of boxplot borders.
#'   Default \code{0.5}.
#' @param median_linewidth Numeric. Linewidth of the median line.
#'   Default \code{0.5}.
#' @param title_orth Character. Title for the orthology plot.
#'   Default \code{"Orthology per Module"}.
#' @param title_rri Character. Title for the RRI plot.
#'   Default \code{"RRI per Module (top 25%)"}.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Computes per-module summary statistics: node count, median
#' orthology using \code{orthology_col}, and 75th-percentile RRI using
#' \code{rri_col}. Module order is defined by descending median orthology,
#' descending node count, and module label as a stable tiebreaker.
#'
#' \strong{Step 2.} Maps per-module median orthology values to fill and border
#' colors using \code{pal_orth}, and maps per-module 75th-percentile RRI values
#' to fill and border colors using \code{pal_rri}.
#'
#' \strong{Step 3.} Builds the orthology boxplot with jittered points, a median
#' line, and a conditional boxplot for modules with at least
#' \code{min_n_boxplot} nodes.
#'
#' \strong{Step 4.} Filters nodes to the per-module top 25 percent by
#' \code{rri_col}, or those with \code{rri_col >= min_rri_threshold}, and builds
#' the RRI boxplot using the same module order.
#'
#' \strong{Step 5.} Returns both plots in a named list.
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{\code{plot_orth}}{A ggplot2 object for the orthology boxplot.}
#'   \item{\code{plot_rri}}{A ggplot2 object for the RRI boxplot.}
#' }
#'
#' @examples
#' plots_trach <- plot_module_boxplots(
#'   unified_module_names_clades$tracheophyta,
#'   orthology_col = "prop_gene_with_crossfam_ortholog"
#' )
#'
#' plots_bryo <- plot_module_boxplots(
#'   unified_module_names_clades$bryophyta,
#'   orthology_col = "prop_gene_with_nonbryo_ortholog"
#' )
#'
#' plots_chlam <- plot_module_boxplots(
#'   unified_module_names_clades$chlorophyta,
#'   orthology_col = "prop_gene_with_nonchlam_ortholog"
#' )
#'
plot_module_boxplots <- function(net_labeled,
                                 orthology_col     = "prop_gene_with_crossfam_ortholog",
                                 rri_col           = "median_rri_genes",
                                 min_rri_threshold = 1,
                                 pal_orth          = colorRampPalette(c("#4A6FA5", "#dcdcdc", "#c24a3a")),
                                 pal_rri           = colorRampPalette(c("#f5edd9", "#e0d1b4", "#9e7c3f")),
                                 n_cols            = 100,
                                 darken_amount     = 0.4,
                                 min_n_boxplot     = 5,
                                 point_size        = 2.2,
                                 point_stroke      = 0.4,
                                 box_linewidth     = 0.5,
                                 median_linewidth  = 0.5,
                                 title_orth        = "Orthology per Module",
                                 title_rri         = "RRI per Module (top 25%)") {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Input validation
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes <- net_labeled$nodes_labeled
  
  required_cols <- c("local_label", orthology_col, rri_col)
  missing_cols  <- setdiff(required_cols, names(nodes))
  
  if (length(missing_cols) > 0) {
    stop(
      "nodes_labeled is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Compute per-module summaries and define shared module order
  # ─────────────────────────────────────────────────────────────────────────────
  
  module_summary <- nodes %>%
    dplyr::group_by(local_label) %>%
    dplyr::summarise(
      n_nodes     = dplyr::n(),
      median_orth = median(.data[[orthology_col]], na.rm = TRUE),
      q75_rri     = as.numeric(
        quantile(.data[[rri_col]], 0.75, na.rm = TRUE, type = 7)
      ),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      dplyr::desc(median_orth),
      dplyr::desc(n_nodes),
      local_label
    )
  
  module_levels <- module_summary$local_label
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Map module statistics to fill and border colors
  # ─────────────────────────────────────────────────────────────────────────────
  
  module_summary <- module_summary %>%
    dplyr::mutate(
      pal_idx_orth = pmax(
        1L,
        pmin(n_cols, round(median_orth * (n_cols - 1)) + 1L)
      ),
      fill_orth   = pal_orth(n_cols)[pal_idx_orth],
      border_orth = colorspace::darken(fill_orth, amount = darken_amount)
    )
  
  rng_rri <- range(module_summary$q75_rri, na.rm = TRUE)
  
  module_summary <- module_summary %>%
    dplyr::mutate(
      q75_scaled = if (diff(rng_rri) == 0) {
        0.5
      } else {
        (q75_rri - rng_rri[1]) / diff(rng_rri)
      },
      pal_idx_rri = pmax(
        1L,
        pmin(n_cols, floor(q75_scaled * (n_cols - 1)) + 1L)
      ),
      fill_rri   = pal_rri(n_cols)[pal_idx_rri],
      border_rri = colorspace::darken(fill_rri, amount = darken_amount)
    )
  
  fill_orth_map   <- with(module_summary, setNames(fill_orth,   local_label))
  border_orth_map <- with(module_summary, setNames(border_orth, local_label))
  fill_rri_map    <- with(module_summary, setNames(fill_rri,    local_label))
  border_rri_map  <- with(module_summary, setNames(border_rri,  local_label))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Shared theme
  # ─────────────────────────────────────────────────────────────────────────────
  
  theme_module <- ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = "white", color = NA),
    panel.border     = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.3),
    panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.2),
    panel.grid.minor = ggplot2::element_line(color = "grey96", linewidth = 0.1),
    axis.title       = ggplot2::element_text(size = 16, face = "bold"),
    axis.text.x      = ggplot2::element_text(size = 10, color = "black"),
    axis.text.y      = ggplot2::element_text(size = 10, color = "black"),
    axis.ticks       = ggplot2::element_line(color = "black", linewidth = 0.3),
    legend.position  = "none",
    plot.margin      = ggplot2::margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 3. Orthology boxplot
  # ─────────────────────────────────────────────────────────────────────────────
  
  df_orth <- nodes %>%
    dplyr::left_join(
      module_summary %>%
        dplyr::select(local_label, n_nodes),
      by = "local_label"
    ) %>%
    dplyr::mutate(
      local_label = factor(local_label, levels = rev(module_levels))
    )
  
  plot_orth <- ggplot2::ggplot(
    df_orth,
    ggplot2::aes(
      x     = local_label,
      y     = .data[[orthology_col]],
      fill  = local_label,
      color = local_label
    )
  ) +
    ggplot2::geom_jitter(
      shape  = 21,
      size   = point_size,
      stroke = point_stroke,
      alpha  = 0.6,
      width  = 0.25,
      color  = "white"
    ) +
    ggplot2::stat_summary(
      fun  = median,
      geom = "errorbar",
      ggplot2::aes(
        ymin = ggplot2::after_stat(y),
        ymax = ggplot2::after_stat(y)
      ),
      width     = 0.5,
      linewidth = median_linewidth
    ) +
    ggplot2::geom_boxplot(
      data             = dplyr::filter(df_orth, n_nodes >= min_n_boxplot),
      width            = 0.5,
      alpha            = 0.8,
      linewidth        = box_linewidth,
      median.linewidth = median_linewidth,
      outlier.shape    = NA
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.25),
      oob    = scales::squish,
      expand = ggplot2::expansion(mult = 0.05)
    ) +
    ggplot2::scale_fill_manual(values  = fill_orth_map,   drop = FALSE) +
    ggplot2::scale_color_manual(values = border_orth_map, drop = FALSE) +
    ggplot2::labs(
      title = title_orth,
      x     = "Module",
      y     = orthology_col
    ) +
    ggplot2::coord_flip(ylim = c(0, 1)) +
    theme_module
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 4. RRI boxplot
  # ─────────────────────────────────────────────────────────────────────────────
  
  df_rri <- nodes %>%
    dplyr::left_join(
      module_summary %>%
        dplyr::select(local_label, q75_rri),
      by = "local_label"
    ) %>%
    dplyr::filter(
      !is.na(.data[[rri_col]]),
      is.finite(.data[[rri_col]])
    ) %>%
    dplyr::group_by(local_label) %>%
    dplyr::filter(
      .data[[rri_col]] >= q75_rri |
        .data[[rri_col]] >= min_rri_threshold
    ) %>%
    dplyr::mutate(n_rri_subset = dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      local_label = factor(local_label, levels = rev(module_levels))
    )
  
  plot_rri <- ggplot2::ggplot(
    df_rri,
    ggplot2::aes(
      x     = local_label,
      y     = .data[[rri_col]],
      fill  = local_label,
      color = local_label
    )
  ) +
    ggplot2::geom_jitter(
      shape  = 21,
      size   = point_size,
      stroke = point_stroke,
      alpha  = 0.5,
      width  = 0.2,
      color  = "white"
    ) +
    ggplot2::stat_summary(
      fun  = median,
      geom = "errorbar",
      ggplot2::aes(
        ymin = ggplot2::after_stat(y),
        ymax = ggplot2::after_stat(y)
      ),
      width     = 0.5,
      linewidth = median_linewidth
    ) +
    ggplot2::geom_boxplot(
      data             = dplyr::filter(df_rri, n_rri_subset >= min_n_boxplot),
      width            = 0.5,
      alpha            = 0.8,
      linewidth        = box_linewidth,
      median.linewidth = median_linewidth,
      outlier.shape    = NA
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.25),
      oob    = scales::squish,
      expand = ggplot2::expansion(mult = 0.05)
    ) +
    ggplot2::scale_fill_manual(values  = fill_rri_map,   drop = FALSE) +
    ggplot2::scale_color_manual(values = border_rri_map, drop = FALSE) +
    ggplot2::labs(
      title = title_rri,
      x     = "Module",
      y     = rri_col
    ) +
    ggplot2::coord_flip(ylim = c(0, 1)) +
    theme_module
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 5. Return both plots
  # ─────────────────────────────────────────────────────────────────────────────
  list(
    tables = list(
      df_orth = df_orth,
      df_rri = df_rri
    ), 
    plots = list(
      plot_orth = plot_orth,
      plot_rri  = plot_rri
    )
  )
}







generate_integrated_network_dataframes <- function(
    nodes_trach,
    edges_trach,
    nodes_bryo,
    edges_bryo,
    nodes_chlam,
    edges_chlam,
    trach_orthology_col = "prop_gene_with_crossfam_ortholog",
    bryo_orthology_col  = "prop_gene_with_nonbryo_ortholog",
    chlam_orthology_col = "prop_gene_with_nonchlam_ortholog",
    id_col              = "id",
    label_col           = "local_label",
    leiden_resolution   = 1,
    leiden_iterations   = 1000,
    scale_factor        = 300,
    seed                = 123
) {
  
  # ---------------------------------------------------------------------------
  # Helper functions
  # ---------------------------------------------------------------------------
  
  choose_majority_label <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA_character_)
    tab <- sort(table(x), decreasing = TRUE)
    names(tab)[1]
  }
  
  extract_module_number <- function(x) {
    out <- gsub("\\D", "", x)
    ifelse(out == "", NA_character_, out)
  }
  
  get_network_layout <- function(nodes_df, edges_df, scale_factor = 300, seed = 123) {
    
    g_temp <- igraph::graph_from_data_frame(
      d = edges_df %>% dplyr::select(from, to),
      directed = FALSE,
      vertices = data.frame(name = nodes_df$id)
    )
    
    set.seed(seed)
    coords <- igraph::layout_with_fr(g_temp)
    
    data.frame(
      id = igraph::V(g_temp)$name,
      x  = coords[, 1] * scale_factor,
      y  = coords[, 2] * scale_factor,
      stringsAsFactors = FALSE
    ) %>%
      dplyr::mutate(
        x = x - mean(x),
        y = y - mean(y)
      )
  }
  
  standardise_nodes <- function(nodes, network_name, orthology_col) {
    
    required_cols <- c(id_col, label_col, orthology_col)
    missing_cols  <- setdiff(required_cols, names(nodes))
    
    if (length(missing_cols) > 0) {
      stop(
        "Missing columns in ", network_name, " nodes: ",
        paste(missing_cols, collapse = ", ")
      )
    }
    
    nodes %>%
      dplyr::rename(
        node_name  = dplyr::all_of(id_col),
        node_label = dplyr::all_of(label_col),
        orth_score = dplyr::all_of(orthology_col)
      ) %>%
      dplyr::mutate(
        node_label = gsub(" \\(n=.*\\)", "", as.character(node_label)),
        network    = network_name
      )
  }
  
  standardise_edges <- function(edges, network_name) {
    
    required_cols <- c("from", "to")
    missing_cols  <- setdiff(required_cols, names(edges))
    
    if (length(missing_cols) > 0) {
      stop(
        "Missing columns in ", network_name, " edges: ",
        paste(missing_cols, collapse = ", ")
      )
    }
    
    edges %>%
      dplyr::mutate(
        network = network_name,
        n1 = pmin(as.character(from), as.character(to)),
        n2 = pmax(as.character(from), as.character(to))
      )
  }
  
  # ---------------------------------------------------------------------------
  # Step 1. Build unified raw nodes dataframe
  # ---------------------------------------------------------------------------
  
  all_nodes_raw <- dplyr::bind_rows(
    standardise_nodes(nodes_trach, "trach", trach_orthology_col),
    standardise_nodes(nodes_bryo,  "bryo",  bryo_orthology_col),
    standardise_nodes(nodes_chlam, "chlam", chlam_orthology_col)
  )
  
  # ---------------------------------------------------------------------------
  # Step 2. Build unified raw edges dataframe
  # ---------------------------------------------------------------------------
  
  all_edges_raw <- dplyr::bind_rows(
    standardise_edges(edges_trach, "trach"),
    standardise_edges(edges_bryo,  "bryo"),
    standardise_edges(edges_chlam, "chlam")
  )
  
  # ---------------------------------------------------------------------------
  # Step 3. Build integrated graph
  # ---------------------------------------------------------------------------
  
  g_integrated <- igraph::graph_from_data_frame(
    d = all_edges_raw %>% dplyr::select(n1, n2),
    directed = FALSE,
    vertices = data.frame(name = unique(all_nodes_raw$node_name))
  )
  
  # ---------------------------------------------------------------------------
  # Step 4. Keep components containing nodes present in at least two clades
  # ---------------------------------------------------------------------------
  
  shared_nodes_v <- all_nodes_raw %>%
    dplyr::group_by(node_name) %>%
    dplyr::summarise(
      n_networks = dplyr::n_distinct(network),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_networks >= 2) %>%
    dplyr::pull(node_name)
  
  components_membership <- igraph::components(g_integrated)$membership
  
  valid_components <- unique(
    components_membership[names(components_membership) %in% shared_nodes_v]
  )
  
  nodes_to_keep <- names(
    components_membership[components_membership %in% valid_components]
  )
  
  # ---------------------------------------------------------------------------
  # Step 5. Leiden clustering on the integrated graph
  # ---------------------------------------------------------------------------
  
  cl_integrated <- igraph::cluster_leiden(
    graph              = g_integrated,
    objective_function = "modularity",
    weights            = NULL,
    resolution         = leiden_resolution,
    beta               = 0.01,
    n_iterations       = leiden_iterations
  )
  
  integrated_modularity <- igraph::modularity(
    g_integrated,
    igraph::membership(cl_integrated)
  )
  
  integrated_network_modules_df <- data.frame(
    node_name     = igraph::V(g_integrated)$name,
    int_module_id = as.factor(igraph::membership(cl_integrated)),
    stringsAsFactors = FALSE
  )
  
  all_nodes_raw_with_int_modules <- all_nodes_raw %>%
    dplyr::inner_join(
      integrated_network_modules_df,
      by = "node_name"
    )
  
  # ---------------------------------------------------------------------------
  # Step 6. Create global integrated module labels
  # ---------------------------------------------------------------------------
  
  integrated_id_map <- all_nodes_raw_with_int_modules %>%
    dplyr::group_by(int_module_id) %>%
    dplyr::summarise(
      has_trach = any(network == "trach"),
      has_bryo  = any(network == "bryo"),
      has_chlam = any(network == "chlam"),
      ref_num = dplyr::case_when(
        has_trach ~ extract_module_number(
          choose_majority_label(node_label[network == "trach"])
        ),
        has_bryo ~ extract_module_number(
          choose_majority_label(node_label[network == "bryo"])
        ),
        has_chlam ~ extract_module_number(
          choose_majority_label(node_label[network == "chlam"])
        ),
        TRUE ~ as.character(dplyr::first(int_module_id))
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      prefix = paste0(
        dplyr::if_else(has_trach, "T", ""),
        dplyr::if_else(has_bryo,  "B", ""),
        dplyr::if_else(has_chlam, "C", "")
      ),
      global_module_id = paste0("M", prefix, ref_num)
    )
  
  all_nodes_raw_with_global_labels <- all_nodes_raw_with_int_modules %>%
    dplyr::left_join(
      integrated_id_map %>%
        dplyr::select(int_module_id, global_module_id),
      by = "int_module_id"
    )
  
  # ---------------------------------------------------------------------------
  # Step 7. Build selected clean edges dataframe
  # ---------------------------------------------------------------------------
  
  selected_edges_clean <- all_edges_raw %>%
    dplyr::filter(
      n1 %in% nodes_to_keep,
      n2 %in% nodes_to_keep
    ) %>%
    dplyr::group_by(n1, n2) %>%
    dplyr::summarise(
      presence = paste(sort(unique(network)), collapse = "_"),
      n        = dplyr::n_distinct(network),
      .groups  = "drop"
    ) %>%
    dplyr::mutate(
      from          = n1,
      to            = n2,
      edge_presence = presence,
      edge_width    = n * 3,
      edge_title    = paste("Interaction present in:", presence)
    )
  
  # ---------------------------------------------------------------------------
  # Step 8. Build selected clean nodes dataframe
  # ---------------------------------------------------------------------------
  
  selected_nodes_clean <- all_nodes_raw_with_global_labels %>%
    dplyr::filter(node_name %in% nodes_to_keep) %>%
    dplyr::group_by(node_name, global_module_id) %>%
    dplyr::summarise(
      presence_networks = paste(sort(unique(network)), collapse = "_"),
      n_networks        = dplyr::n_distinct(network),
      orth_median       = median(orth_score, na.rm = TRUE),
      orth_trach        = suppressWarnings(median(orth_score[network == "trach"], na.rm = TRUE)),
      orth_bryo         = suppressWarnings(median(orth_score[network == "bryo"],  na.rm = TRUE)),
      orth_chlam        = suppressWarnings(median(orth_score[network == "chlam"], na.rm = TRUE)),
      .groups           = "drop"
    ) %>%
    dplyr::mutate(
      id    = node_name,
      label = node_name,
      value = dplyr::case_when(
        n_networks == 3 ~ 35,
        n_networks == 2 ~ 25,
        TRUE            ~ 15
      ),
      title = paste0(
        "<b>", node_name, "</b>",
        "<br><b>Module:</b> ", global_module_id,
        "<br><b>Clade presence:</b> ", presence_networks,
        "<br><b>Orthology (median):</b> ",
        ifelse(is.finite(orth_median), round(orth_median, 3), "NA"),
        "<br><b>Orthology by clade:</b>",
        "<br>trach = ", ifelse(is.finite(orth_trach), round(orth_trach, 3), "NA"),
        "<br>bryo  = ", ifelse(is.finite(orth_bryo),  round(orth_bryo, 3), "NA"),
        "<br>chlam = ", ifelse(is.finite(orth_chlam), round(orth_chlam, 3), "NA")
      )
    )
  
  # ---------------------------------------------------------------------------
  # Step 9. Add fixed layout coordinates
  # ---------------------------------------------------------------------------
  
  coords_df <- get_network_layout(
    nodes_df     = selected_nodes_clean,
    edges_df     = selected_edges_clean,
    scale_factor = scale_factor,
    seed         = seed
  )
  
  selected_nodes_clean <- selected_nodes_clean %>%
    dplyr::left_join(coords_df, by = "id") %>%
    dplyr::mutate(fixed = FALSE)
  
  # ---------------------------------------------------------------------------
  # Step 10. Create node and edge dataframes for orthology and clade views
  # ---------------------------------------------------------------------------
  
  ortho_pal <- scales::col_numeric(
    palette = c("#4A6FA5", "#dcdcdc", "#c24a3a"),
    domain  = c(0, 1)
  )
  
  clade_pal <- c(
    "chlam"            = "#7AD7F0",
    "bryo"             = "#82A03F",
    "trach"            = "#9C6644",
    "bryo_trach"       = "#4A5D23",
    "bryo_chlam"       = "#2A9D8F",
    "chlam_trach"      = "#1D3557",
    "bryo_chlam_trach" = "#815EAD"
  )
  
  nodes_ortho_df <- selected_nodes_clean %>%
    dplyr::mutate(
      color = ortho_pal(orth_median)
    )
  
  nodes_clades_df <- selected_nodes_clean %>%
    dplyr::mutate(
      color = clade_pal[presence_networks]
    )
  
  edges_ortho_df <- selected_edges_clean %>%
    dplyr::transmute(
      from,
      to,
      width = edge_width,
      title = edge_title
    )
  
  edges_clades_df <- selected_edges_clean %>%
    dplyr::transmute(
      from,
      to,
      width = edge_width,
      color = clade_pal[edge_presence],
      title = edge_title
    )
  
  # ---------------------------------------------------------------------------
  # Return all relevant dataframes
  # ---------------------------------------------------------------------------
  
  list(
    raw = list(
      nodes = all_nodes_raw,
      edges = all_edges_raw
    ),
    
    integrated_modules = list(
      node_modules = integrated_network_modules_df,
      module_map   = integrated_id_map,
      modularity   = integrated_modularity
    ),
    
    selected = list(
      nodes = selected_nodes_clean,
      edges = selected_edges_clean
    ),
    
    orthology_network = list(
      nodes = nodes_ortho_df,
      edges = edges_ortho_df
    ),
    
    clades_network = list(
      nodes = nodes_clades_df,
      edges = edges_clades_df
    )
  )
}




#' Generate module-level dumbbell plots for integrated network orthology and RRI
#'
#' Builds dumbbell plots summarizing the range of orthology and RRI values
#' across clades/networks for each integrated module in a multi-clade network.
#'
#' Two plots are generated:
#'
#' \enumerate{
#'   \item \strong{Orthology dumbbell plot}: for each integrated module,
#'   displays the minimum and maximum median orthology values observed across
#'   clades/networks.
#'
#'   \item \strong{RRI dumbbell plot}: for each integrated module, displays the
#'   minimum and maximum median RRI values calculated from nodes belonging to
#'   the per-network top 25 percent RRI distribution or exceeding a user-defined
#'   minimum RRI threshold.
#' }
#'
#' The function operates directly on the output of
#' \code{generate_integrated_network_dataframes()} and reconstructs the
#' integrated node-module mapping internally.
#'
#' @param integrated_network_dfs A named list returned by
#'   \code{generate_integrated_network_dataframes()}.
#'
#' @param rri_col Character. Name of the numeric column containing RRI values.
#'   Default \code{"median_rri_genes"}.
#'
#' @param min_rri_threshold Numeric. Minimum RRI value retained for calculating
#'   module-level RRI medians, in addition to the per-network 75th percentile
#'   rule. Nodes are retained if they belong to the top 25 percent RRI values
#'   within their network or if their RRI value is greater than or equal to
#'   this threshold. Default \code{0.5}.
#'
#' @param use_selected_nodes Logical. If \code{TRUE}, only nodes retained in
#'   the final integrated network are used for calculations. If \code{FALSE},
#'   all raw nodes are used. Default \code{TRUE}.
#'
#' @param theme_plot A ggplot2 theme object applied to both plots.
#'   Default \code{ggplot2::theme_classic()}.
#'
#' @param pal_orth_colors Character vector of colors used for the orthology
#'   gradient scale. Default is a blue-grey-red palette.
#'
#' @param pal_rri_colors Character vector of colors used for the RRI gradient
#'   scale. Default is a light-to-dark beige palette.
#'
#' @param module_order Character vector specifying the display order of
#'   \code{global_module_id} levels in both plots, from top to bottom.
#'   If \code{NULL} (default), modules are ordered automatically by prefix
#'   group (MBC, MTC, MTB, MTBC) and then by descending maximum orthology
#'   score within each group.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Reconstructs the integrated node table by combining:
#'
#' \itemize{
#'   \item raw node information
#'   \item integrated module assignments
#'   \item global integrated module labels
#' }
#'
#' Optionally filters to only those nodes retained in the final integrated
#' network.
#'
#' \strong{Step 2.} Calculates, for each integrated module and network:
#'
#' \itemize{
#'   \item the median orthology score
#'   \item the median RRI value among nodes belonging to the per-network
#'   top 25 percent RRI distribution or exceeding
#'   \code{min_rri_threshold}
#' }
#'
#' \strong{Step 3.} Builds module-level dumbbell summary tables containing the
#' minimum and maximum values observed across clades/networks for each module.
#' The \code{global_module_id} factor levels are set according to
#' \code{module_order} when supplied, or derived automatically otherwise. The
#' same ordering is applied to both the orthology and RRI dumbbell tables.
#'
#' \strong{Step 4.} Generates orthology and RRI dumbbell plots using:
#'
#' \itemize{
#'   \item a grey connecting segment representing the inter-clade range
#'   \item colored endpoints representing minimum and maximum values
#' }
#'
#' \strong{Step 5.} Returns both plots together with all intermediate summary
#' dataframes.
#'
#' @return A named list with two elements:
#'
#' \describe{
#'
#'   \item{\code{plots}}{
#'   A named list containing:
#'
#'   \itemize{
#'     \item \code{plot_orth}: orthology dumbbell plot
#'     \item \code{plot_rri}: RRI dumbbell plot
#'   }
#'   }
#'
#'   \item{\code{dataframes}}{
#'   A named list containing:
#'
#'   \itemize{
#'     \item \code{all_nodes_raw_with_global_labels}
#'     \item \code{median_orth_df}
#'     \item \code{dumbell_orth_df}
#'     \item \code{median_rri_values_for_q75_df}
#'     \item \code{dumbell_median_rri_q75_df}
#'     \item \code{module_mapping_int}
#'   }
#'   }
#' }
#'
#' @examples
#' # Default automatic ordering
#' dumbbell_integrated <- plot_integrated_network_dumbbells(
#'   integrated_network_dfs = integrated_network_dfs
#' )
#'
#' # Custom module order (top to bottom in the plot)
#' dumbbell_integrated <- plot_integrated_network_dumbbells(
#'   integrated_network_dfs = integrated_network_dfs,
#'   module_order = c("MTBC1", "MBC2", "MTC3", "MTB1")
#' )
#'
#' # Custom RRI threshold
#' dumbbell_integrated <- plot_integrated_network_dumbbells(
#'   integrated_network_dfs = integrated_network_dfs,
#'   min_rri_threshold = 0.5
#' )
#'
#' dumbbell_integrated$plots$plot_orth
#' dumbbell_integrated$plots$plot_rri
#'
#' dumbbell_integrated$dataframes$dumbell_orth_df
#' dumbbell_integrated$dataframes$dumbell_median_rri_q75_df

plot_integrated_network_dumbbells <- function(
    integrated_network_dfs,
    rri_col = "median_rri_genes",
    min_rri_threshold = 0.5,
    use_selected_nodes = TRUE,
    theme_plot = ggplot2::theme_classic(),
    pal_orth_colors = c("#4A6FA5", "#dcdcdc", "#c24a3a"),
    pal_rri_colors = c(
      colorspace::lighten("#e0d1b4", 0.4),
      "#e0d1b4",
      colorspace::darken("#e0d1b4", 0.4)
    ),
    module_order = NULL
) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1. Reconstruct integrated node table
  # ───────────────────────────────────────────────────────────────────────────
  
  all_nodes_raw <- integrated_network_dfs$raw$nodes
  node_modules  <- integrated_network_dfs$integrated_modules$node_modules
  module_map    <- integrated_network_dfs$integrated_modules$module_map
  
  required_cols <- c("node_name", "network", "orth_score", rri_col)
  missing_cols  <- setdiff(required_cols, names(all_nodes_raw))
  
  if (length(missing_cols) > 0) {
    stop(
      "integrated_network_dfs$raw$nodes is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  all_nodes_raw_with_global_labels <- all_nodes_raw %>%
    dplyr::inner_join(node_modules, by = "node_name") %>%
    dplyr::left_join(
      module_map %>%
        dplyr::select(int_module_id, global_module_id),
      by = "int_module_id"
    )
  
  # Keep only selected nodes if requested
  if (use_selected_nodes) {
    
    nodes_to_keep <- integrated_network_dfs$selected$nodes$id
    
    all_nodes_raw_with_global_labels <- 
      all_nodes_raw_with_global_labels %>%
      dplyr::filter(node_name %in% nodes_to_keep)
  }
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2. Orthology dumbbell summary
  # ───────────────────────────────────────────────────────────────────────────
  
  median_orth_df <- all_nodes_raw_with_global_labels %>%
    dplyr::group_by(global_module_id, network) %>%
    dplyr::summarise(
      median_orth_module = median(orth_score, na.rm = TRUE),
      .groups = "drop"
    )
  
  dumbell_orth_df <- median_orth_df %>%
    dplyr::group_by(global_module_id) %>%
    dplyr::summarise(
      min_orth   = min(median_orth_module, na.rm = TRUE),
      max_orth   = max(median_orth_module, na.rm = TRUE),
      n_networks = dplyr::n(),
      .groups = "drop"
    ) %>%
    {
      if (!is.null(module_order)) {
        
        # User-defined module order
        dplyr::mutate(
          .,
          global_module_id = factor(
            global_module_id,
            levels = rev(module_order)
          )
        ) %>%
          dplyr::arrange(global_module_id)
        
      } else {
        
        # Automatic ordering by module class and orthology
        dplyr::mutate(
          .,
          prefix_order = dplyr::case_when(
            grepl("^MBC\\d",  global_module_id) ~ 1,
            grepl("^MTC\\d",  global_module_id) ~ 2,
            grepl("^MTB\\d",  global_module_id) ~ 3,
            grepl("^MTBC\\d", global_module_id) ~ 4,
            TRUE ~ 5
          )
        ) %>%
          dplyr::arrange(prefix_order, dplyr::desc(max_orth)) %>%
          dplyr::mutate(
            global_module_id = factor(
              global_module_id,
              levels = rev(unique(global_module_id))
            )
          ) %>%
          dplyr::select(-prefix_order)
      }
    }
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3. RRI dumbbell summary
  # ───────────────────────────────────────────────────────────────────────────
  
  median_rri_values_for_q75_df <- all_nodes_raw_with_global_labels %>%
    
    # Remove invalid values
    dplyr::filter(
      !is.na(!!rlang::sym(rri_col)),
      is.finite(!!rlang::sym(rri_col))
    ) %>%
    
    # Compute per-network Q75 threshold
    dplyr::group_by(global_module_id, network) %>%
    dplyr::mutate(
      q75_threshold = quantile(
        !!rlang::sym(rri_col),
        probs = 0.75,
        na.rm = TRUE
      )
    ) %>%
    
    # Keep top quartile OR values above threshold
    dplyr::filter(
      !!rlang::sym(rri_col) >= q75_threshold |
        !!rlang::sym(rri_col) >= min_rri_threshold
    ) %>%
    
    # Compute representative module median
    dplyr::summarise(
      median_rri_values_for_q75 = median(
        !!rlang::sym(rri_col),
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  dumbell_median_rri_q75_df <- median_rri_values_for_q75_df %>%
    dplyr::group_by(global_module_id) %>%
    dplyr::summarise(
      min_rri_q75 = min(median_rri_values_for_q75, na.rm = TRUE),
      max_rri_q75 = max(median_rri_values_for_q75, na.rm = TRUE),
      n_networks  = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      global_module_id = factor(
        global_module_id,
        levels = levels(dumbell_orth_df$global_module_id)
      )
    ) %>%
    dplyr::arrange(global_module_id)
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4. Module membership table
  # ───────────────────────────────────────────────────────────────────────────
  
  module_mapping_int <- all_nodes_raw_with_global_labels %>%
    dplyr::semi_join(
      dumbell_median_rri_q75_df,
      by = "global_module_id"
    ) %>%
    dplyr::select(
      dplyr::any_of(c("node_name", "ipr_acc", "global_module_id"))
    ) %>%
    dplyr::distinct()
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 5. Shared plot theme
  # ───────────────────────────────────────────────────────────────────────────
  
  theme_module <- ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = "white", color = NA),
    panel.border     = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.3),
    panel.grid.major = ggplot2::element_line(color = "grey92", linewidth = 0.2),
    panel.grid.minor = ggplot2::element_line(color = "grey96", linewidth = 0.1),
    axis.title       = ggplot2::element_text(size = 16, face = "bold"),
    axis.text.x      = ggplot2::element_text(size = 10, color = "black"),
    axis.text.y      = ggplot2::element_text(size = 10, color = "black"),
    axis.ticks       = ggplot2::element_line(color = "black", linewidth = 0.3),
    legend.position  = "none",
    plot.margin      = ggplot2::margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 6. Orthology dumbbell plot
  # ───────────────────────────────────────────────────────────────────────────
  
  plot_orth <- ggplot2::ggplot(
    dumbell_orth_df,
    ggplot2::aes(y = global_module_id)
  ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = min_orth,
        xend = max_orth,
        yend = global_module_id
      ),
      color = "#e6e6e6",
      linewidth = 1.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = min_orth, color = min_orth),
      size = 3
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = max_orth, color = max_orth),
      size = 3
    ) +
    ggplot2::scale_color_gradientn(
      colors = pal_orth_colors,
      limits = c(0, 1),
      name = "Score"
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1),
      breaks = c(0.25, 0.5, 0.75, 1),
      labels = c("0.25", "0.5", "0.75", "1"),
      expand = ggplot2::expansion(mult = c(0.1, 0.1))
    ) +
    ggplot2::labs(
      title = "Ortholog Score",
      x = "Median Score",
      y = NULL
    ) +
    theme_plot +
    ggplot2::coord_flip() +
    theme_module
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 7. RRI dumbbell plot
  # ───────────────────────────────────────────────────────────────────────────
  
  plot_rri <- ggplot2::ggplot(
    dumbell_median_rri_q75_df,
    ggplot2::aes(y = global_module_id)
  ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = min_rri_q75,
        xend = max_rri_q75,
        yend = global_module_id
      ),
      color = "#e6e6e6",
      linewidth = 1.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = min_rri_q75, color = min_rri_q75),
      size = 3
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = max_rri_q75, color = max_rri_q75),
      size = 3
    ) +
    ggplot2::scale_color_gradientn(
      colors = pal_rri_colors,
      limits = c(0, 1),
      name = "RRI"
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1),
      breaks = c(0.25, 0.5, 0.75, 1),
      labels = c("0.25", "0.5", "0.75", "1"),
      expand = ggplot2::expansion(mult = c(0.1, 0.1))
    ) +
    ggplot2::labs(
      title = "Median RRI Genes",
      x = "Median of Top RRI",
      y = NULL
    ) +
    theme_plot +
    ggplot2::coord_flip() +
    theme_module
  
  
  # ───────────────────────────────────────────────────────────────────────────
  # 8. Return outputs
  # ───────────────────────────────────────────────────────────────────────────
  
  list(
    plots = list(
      plot_orth = plot_orth,
      plot_rri  = plot_rri
    ),
    dataframes = list(
      all_nodes_raw_with_global_labels = all_nodes_raw_with_global_labels,
      median_orth_df = median_orth_df,
      dumbell_orth_df = dumbell_orth_df,
      median_rri_values_for_q75_df = median_rri_values_for_q75_df,
      dumbell_median_rri_q75_df = dumbell_median_rri_q75_df,
      module_mapping_int = module_mapping_int
    )
  )
}


#' Extract target protein sequences from psRNATarget results
#'
#' Given a psRNATarget TSV file (already filtered by expectation) and a
#' peptide FASTA file, extracts the protein sequences of predicted miRNA
#' targets and writes them to a FASTA file.
#'
#' @param psrnatarget_path Character. Path to the filtered psRNATarget TSV file.
#' @param pep_fasta_path Character. Path to the species peptide FASTA file.
#' @param output_fasta_path Character. Path for the output FASTA file.
#'
#' @return Invisibly returns the number of sequences written.
extract_target_protein_sequences <- function(
    psrnatarget_path,
    pep_fasta_path,
    output_fasta_path
) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Read psRNATarget results and extract unique target IDs
  # ───────────────────────────────────────────────────────────────────────────
  
  psrnatarget_df <- read_psRNATarget_results(psrnatarget_path)
  
  # Keep only unique transcript IDs
  target_ids <- unique(psrnatarget_df$`psRNATarget_Target_Acc.`)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Read peptide FASTA and filter to targets
  # ───────────────────────────────────────────────────────────────────────────
  
  pep_df <- read_fasta_to_df(pep_fasta_path, type = "pep")
  
  # Retain only proteins matching the predicted targets
  target_pep_df <- pep_df %>%
    dplyr::filter(prot_transcript_key %in% target_ids)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Write output FASTA
  # ───────────────────────────────────────────────────────────────────────────
  
  seqs <- Biostrings::AAStringSet(target_pep_df$prot_seq)
  names(seqs) <- target_pep_df$prot_transcript_key
  
  # Create output directory if it doesn't exist
  output_dir <- dirname(output_fasta_path)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  Biostrings::writeXStringSet(seqs, filepath = output_fasta_path)
  
  invisible(length(seqs))
}