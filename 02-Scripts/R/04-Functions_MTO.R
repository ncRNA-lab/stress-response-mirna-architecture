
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
  library(ggthemes)
})

# ═════════════════════════════════════════════════════════════════════════════
#                                  FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════

# ─────────────────────────────────────────────────────────────────────────────
# 0) Core utilities and small helpers
# ─────────────────────────────────────────────────────────────────────────────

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
# 1) File Parsing and Data Extraction Functions
# ─────────────────────────────────────────────────────────────────────────────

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


#' Compute the fraction of targets with a co-specific ortholog in another plant family
#'
#' For a given set of miRNA targets (\code{df_specific}), computes the fraction
#' that have at least one ortholog in a \strong{different} plant family also
#' targeted by a miRNA of the same class. Matching is done at the
#' \strong{peptide/transcript} level.
#'
#' @param df_specific Data frame with columns \code{Species_base} and
#'   \code{TargetID} (one row per target peptide).
#' @param pairs_df Data frame of ortholog pairs with columns
#'   \code{Species_focal}, \code{Family_focal}, \code{Focal_pep_id},
#'   \code{Species_ortholog}, \code{Family_ortholog}, and
#'   \code{Ortholog_pep_id}.
#'
#' @return Numeric scalar: fraction of targets in \code{df_specific} that have
#'   at least one co-specific ortholog across plant families. Returns
#'   \code{NA_real_} if \code{df_specific} is empty, and \code{0} if no
#'   co-specific pairs exist.

compute_fraction_cospecific_pairs <- function(df_specific, pairs_df) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Build the observed target set and early-exit if empty
  # ───────────────────────────────────────────────────────────────────────────
  
  spec_ids <- df_specific %>%
    dplyr::distinct(Species_base, TargetID)
  
  n_spec_total <- nrow(spec_ids)
  if (n_spec_total == 0) return(NA_real_)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Flag specific targets and annotate both sides of the ortholog pairs
  # ───────────────────────────────────────────────────────────────────────────
  
  spec_flags <- spec_ids %>%
    dplyr::mutate(is_specific = TRUE)
  
  pairs_with_flags <- pairs_df %>%
    dplyr::left_join(
      spec_flags,
      by = c("Species_focal" = "Species_base",
             "Focal_pep_id"  = "TargetID")
    ) %>%
    dplyr::rename(focal_specific = is_specific) %>%
    dplyr::left_join(
      spec_flags,
      by = c("Species_ortholog" = "Species_base",
             "Ortholog_pep_id" = "TargetID")
    ) %>%
    dplyr::rename(ortholog_specific = is_specific)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Identify co-specific cross-family pairs and compute fraction
  # ───────────────────────────────────────────────────────────────────────────
  
  # Keep only pairs where both peptides are specific and belong to different families
  cospecific_pairs <- pairs_with_flags %>%
    dplyr::filter(
      focal_specific    == TRUE,
      ortholog_specific == TRUE,
      !is.na(Family_focal),
      !is.na(Family_ortholog),
      Family_focal      != Family_ortholog
    )
  
  if (nrow(cospecific_pairs) == 0) {
    return(0)
  }
  
  # Targets that have at least one co-specific ortholog in a different family
  genes_with_cospecific <- union(
    cospecific_pairs$Focal_pep_id,
    cospecific_pairs$Ortholog_pep_id
  )
  
  n_spec_with_cospecific <- sum(spec_ids$TargetID %in% genes_with_cospecific)
  
  n_spec_with_cospecific / n_spec_total
}


#' Compute the fraction of target genes with a co-specific ortholog in another plant family
#'
#' Gene-level counterpart of \code{compute_fraction_cospecific_pairs()}. For a
#' given set of miRNA target genes (\code{df_specific}), computes the fraction
#' that have at least one orthologous gene in a \strong{different} plant family
#' also targeted by a miRNA of the same class. Matching is done at the
#' \strong{gene} level (\code{Focal_gene_id} / \code{Ortholog_gene_id}).
#'
#' @param df_specific Data frame with columns \code{Species_base} and
#'   \code{TargetID} (one row per target gene).
#' @param pairs_df Data frame of ortholog pairs with columns
#'   \code{Species_focal}, \code{Family_focal}, \code{Focal_gene_id},
#'   \code{Species_ortholog}, \code{Family_ortholog}, and
#'   \code{Ortholog_gene_id}.
#'
#' @return Numeric scalar: fraction of target genes in \code{df_specific} that
#'   have at least one co-specific ortholog across plant families. Returns
#'   \code{NA_real_} if \code{df_specific} is empty, and \code{0} if no
#'   co-specific pairs exist.

compute_fraction_cospecific_pairs_AT_GENE_LEVEL <- function(df_specific, pairs_df) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Build the observed target set and early-exit if empty
  # ───────────────────────────────────────────────────────────────────────────
  
  spec_ids <- df_specific %>%
    dplyr::distinct(Species_base, TargetID)
  
  n_spec_total <- nrow(spec_ids)
  if (n_spec_total == 0) return(NA_real_)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Flag specific targets and annotate both sides of the ortholog pairs
  # ───────────────────────────────────────────────────────────────────────────
  
  spec_flags <- spec_ids %>%
    dplyr::mutate(is_specific = TRUE)
  
  pairs_with_flags <- pairs_df %>%
    dplyr::left_join(
      spec_flags,
      by = c("Species_focal" = "Species_base",
             "Focal_gene_id"  = "TargetID")
    ) %>%
    dplyr::rename(focal_specific = is_specific) %>%
    dplyr::left_join(
      spec_flags,
      by = c("Species_ortholog" = "Species_base",
             "Ortholog_gene_id" = "TargetID")
    ) %>%
    dplyr::rename(ortholog_specific = is_specific)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Identify co-specific cross-family pairs and compute fraction
  # ───────────────────────────────────────────────────────────────────────────
  
  # Keep only pairs where both genes are specific and belong to different families
  cospecific_pairs <- pairs_with_flags %>%
    dplyr::filter(
      focal_specific    == TRUE,
      ortholog_specific == TRUE,
      !is.na(Family_focal),
      !is.na(Family_ortholog),
      Family_focal      != Family_ortholog
    )
  
  if (nrow(cospecific_pairs) == 0) {
    return(0)
  }
  
  # Genes that have at least one co-specific ortholog in a different family
  genes_with_cospecific <- union(
    cospecific_pairs$Focal_gene_id,
    cospecific_pairs$Ortholog_gene_id
  )
  
  n_spec_with_cospecific <- sum(spec_ids$TargetID %in% genes_with_cospecific)
  
  n_spec_with_cospecific / n_spec_total
}


#' Run one null-model simulation at the peptide/transcript level
#'
#' For each species, randomly draws the same number of targets as observed for
#' a given miRNA class from the full universe of miRNA targets, preserving
#' per-species counts. The co-specific fraction is then computed on this
#' simulated set using \code{compute_fraction_cospecific_pairs()}.
#'
#' @param n_targets_vec Named numeric vector. Names are species identifiers
#'   (\code{Species_base}); values are the number of class-specific targets
#'   to sample for that species.
#' @param universe_df Data frame with at least columns \code{Species_base} and
#'   \code{TargetID}, representing all miRNA targets available for sampling.
#' @param pairs_df Data frame of ortholog pairs passed directly to
#'   \code{compute_fraction_cospecific_pairs()}.
#'
#' @return Numeric scalar: co-specific fraction for the simulated target set,
#'   or \code{NA_real_} if no valid targets could be sampled.

run_one_simulation <- function(n_targets_vec, universe_df, pairs_df) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Sample targets per species, capped at the available universe size
  # ───────────────────────────────────────────────────────────────────────────
  
  sim_dfs <- lapply(names(n_targets_vec), function(sp) {
    n_t <- n_targets_vec[[sp]]
    
    universe_sp <- universe_df %>%
      dplyr::filter(Species_base == sp)
    
    if (nrow(universe_sp) == 0) return(NULL)
    
    # Effective number of targets cannot exceed the available universe
    n_t_eff <- min(n_t, nrow(universe_sp))
    if (n_t_eff == 0) return(NULL)
    
    universe_sp %>%
      dplyr::slice_sample(n = n_t_eff, replace = FALSE)
  })
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Combine species slices and compute co-specific fraction
  # ───────────────────────────────────────────────────────────────────────────
  
  # Drop NULL elements (species with no universe or no sampling)
  sim_dfs <- sim_dfs[!vapply(sim_dfs, is.null, logical(1))]
  if (length(sim_dfs) == 0) return(NA_real_)
  
  # Simulated set of class targets
  sim_all <- dplyr::bind_rows(sim_dfs)
  if (nrow(sim_all) == 0) return(NA_real_)
  
  # Compute fraction of simulated targets that have
  # at least one co-class ortholog in another family
  compute_fraction_cospecific_pairs(
    df_specific = sim_all,
    pairs_df    = pairs_df
  )
}


#' Run one null-model simulation at the gene level
#'
#' Gene-level counterpart of \code{run_one_simulation()}. For each species,
#' randomly draws the same number of target genes as observed for a given miRNA
#' class from the full universe of miRNA target genes, preserving per-species
#' counts. The co-specific fraction is then computed on this simulated set
#' using \code{compute_fraction_cospecific_pairs_AT_GENE_LEVEL()}.
#'
#' @param n_targets_vec Named numeric vector. Names are species identifiers
#'   (\code{Species_base}); values are the number of class-specific target
#'   genes to sample for that species.
#' @param universe_df Data frame with at least columns \code{Species_base} and
#'   \code{TargetID}, representing all miRNA target genes available for
#'   sampling.
#' @param pairs_df Data frame of ortholog pairs passed directly to
#'   \code{compute_fraction_cospecific_pairs_AT_GENE_LEVEL()}.
#'
#' @return Numeric scalar: co-specific fraction for the simulated target set,
#'   or \code{NA_real_} if no valid targets could be sampled.

run_one_simulation_AT_GENE_LEVEL <- function(n_targets_vec, universe_df, pairs_df) {
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Sample target genes per species, capped at the available universe size
  # ───────────────────────────────────────────────────────────────────────────
  
  sim_dfs <- lapply(names(n_targets_vec), function(sp) {
    n_t <- n_targets_vec[[sp]]
    
    universe_sp <- universe_df %>%
      dplyr::filter(Species_base == sp)
    
    if (nrow(universe_sp) == 0) return(NULL)
    
    # Effective number of targets cannot exceed the available universe
    n_t_eff <- min(n_t, nrow(universe_sp))
    if (n_t_eff == 0) return(NULL)
    
    universe_sp %>%
      dplyr::slice_sample(n = n_t_eff, replace = FALSE)
  })
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Combine species slices and compute co-specific fraction
  # ───────────────────────────────────────────────────────────────────────────
  
  # Drop NULL elements (species with no universe or no sampling)
  sim_dfs <- sim_dfs[!vapply(sim_dfs, is.null, logical(1))]
  if (length(sim_dfs) == 0) return(NA_real_)
  
  # Simulated set of class targets
  sim_all <- dplyr::bind_rows(sim_dfs)
  if (nrow(sim_all) == 0) return(NA_real_)
  
  # Compute fraction of simulated targets that have
  # at least one co-class ortholog in another family
  compute_fraction_cospecific_pairs_AT_GENE_LEVEL(
    df_specific = sim_all,
    pairs_df    = pairs_df
  )
}

#' Plot null distribution against observed co-specific fraction
#'
#' Generates a density + histogram overlay of a null distribution of
#' co-specific fractions (expressed as percentages), with a vertical dashed
#' line marking the observed value. A text annotation reports the observed
#' value, the null mean ± SD, and the empirical p-value.
#'
#' @param null_vec Numeric vector. Raw co-specific fractions from null
#'   model iterations (values between 0 and 1).
#' @param obs_value Numeric scalar. Observed co-specific fraction (0 to 1).
#' @param null_mean Numeric scalar. Mean of \code{null_vec}.
#' @param null_sd Numeric scalar. Standard deviation of \code{null_vec}.
#' @param p_value Numeric scalar. Empirical p-value to display.
#' @param p_direction Character. Direction label appended to the p-value
#'   annotation (e.g. \code{"(obs > null)"}). Default \code{"(obs > null)"}.
#' @param class_label Character. Label for the miRNA class shown in the plot.
#'   Default \code{"Clase"}.
#' @param line_color Character. Color of the observed-value vertical line.
#'   Default \code{"black"}.
#' @param x_min Numeric. Left limit of the x-axis (percentage scale).
#'   Default \code{0}.
#' @param x_max Numeric. Right limit of the x-axis (percentage scale).
#'   Default \code{0}.
#'
#' @return A \code{ggplot} object.

plot_null_vs_obs <- function(null_vec,
                             obs_value,
                             null_mean,
                             null_sd,
                             p_value,
                             p_direction = "(obs > null)",
                             class_label = "Clase",
                             line_color = "black",
                             x_min = 0,
                             x_max = 0) {
  
  suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tibble)
    library(ggthemes)
  })
  
  # ───────────────────────────────────────────────────────────────────────────
  # 1) Convert fractions to percentages and compute density curve
  # ───────────────────────────────────────────────────────────────────────────
  
  null_perc <- na.omit(null_vec) * 100
  obs_perc  <- obs_value * 100
  mean_perc <- null_mean * 100
  sd_perc   <- null_sd * 100
  
  dens_data <- density(null_perc, from = x_min, to = x_max, n = 512)
  df_dens <- tibble(x = dens_data$x, y = dens_data$y)
  y_max <- max(df_dens$y)
  
  # ───────────────────────────────────────────────────────────────────────────
  # 2) Build annotation label
  # ───────────────────────────────────────────────────────────────────────────
  
  p_str <- if (p_value < 0.001) "< 0.001" else paste0("= ", signif(p_value, 3))
  
  stats_label <- paste0(
    "Obs = ", round(obs_perc, 1), "%\n",
    "Nulo: ", round(mean_perc, 1), "% ± ", round(sd_perc, 1), "%\n",
    "p ", p_direction, " ", p_str
  )
  
  # ───────────────────────────────────────────────────────────────────────────
  # 3) Define visual parameters
  # ───────────────────────────────────────────────────────────────────────────
  
  # Histogram bars (lighter so the density area overlay is visible on top)
  bar_fill   <- "grey88"
  bar_border <- "grey75"
  bar_alpha  <- 0.45
  bar_lwd    <- 0.25
  
  # Density area (slightly darker than bars to stand out)
  area_fill  <- "grey78"
  area_alpha <- 0.5
  
  dens_line_color <- "grey54"
  
  # ───────────────────────────────────────────────────────────────────────────
  # 4) Build and return plot
  # ───────────────────────────────────────────────────────────────────────────
  
  ggplot() +
    geom_histogram(
      data = tibble(frac = null_perc),
      aes(x = frac, y = after_stat(density)),
      bins = 100,
      fill = bar_fill,
      color = bar_border,
      linewidth = bar_lwd,
      alpha = bar_alpha
    ) +
    geom_area(
      data = df_dens,
      aes(x = x, y = y),
      fill = area_fill,
      alpha = area_alpha
    ) +
    geom_line(
      data = df_dens,
      aes(x = x, y = y),
      color = dens_line_color,
      linewidth = 0.9
    ) +
    geom_vline(
      xintercept = obs_perc,
      color = line_color,
      linetype = "dashed",
      linewidth = 1.2
    ) +
    annotate(
      "text",
      x = (x_min + 10), y = y_max * 0.95,
      label = stats_label,
      hjust = 1, vjust = 1,
      size = 5, family = "sans"
    ) +
    scale_x_continuous(
      breaks = seq(x_min, x_max, by = 5),
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    scale_y_continuous(
      breaks = seq(0, 0.8, by = 0.2),
      expand = expansion(mult = c(0.05, 0.12)),
      name = "Density"
    ) +
    coord_cartesian(xlim = c(x_min, x_max), ylim = c(0, 0.8)) +
    labs(x = "Fracción de genes con ortólogo co-regulado (%)") +
    theme_few() +
    theme(
      aspect.ratio = 1,
      axis.text.y       = element_text(size = 17),
      axis.text.x       = element_text(size = 17),
      axis.title.y      = element_text(size = 19, margin = margin(r = 12)),
      axis.title.x      = element_text(size = 19, margin = margin(t = 12)),
      panel.background  = element_rect(fill = "white", color = NA),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.ticks        = element_line(color = "black", linewidth = 0.6),
      panel.grid.major.y = element_line(color = "grey94", linewidth = 0.4),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank()
    )
}








