
# ═════════════════════════════════════════════════════════════════════════════
#                                   LIBRARIES
# ═════════════════════════════════════════════════════════════════════════════

# ─────────────────────────────────────────────────────────────────────────────
# 1) Global settings & dependencies
# ─────────────────────────────────────────────────────────────────────────────

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(rlang)
})

# ═════════════════════════════════════════════════════════════════════════════
#                                  FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════



# --- Helper: detect which orthology suffix exists in nodes_df ---
.detect_orthology_suffix <- function(nodes_df,
                                     candidates = c("crossfam", "nonbryo", "nonchlam")) {
  hits <- candidates[
    vapply(candidates, function(s) {
      paste0("prop_gene_with_", s) %in% names(nodes_df) ||
        paste0("prop_prot_with_", s) %in% names(nodes_df)
    }, logical(1))
  ]
  
  if (length(hits) == 0) {
    stop("No encuentro columnas tipo prop_gene_with_{crossfam|nonbryo|nonchlam} en nodes_df.")
  }
  if (length(hits) > 1) {
    stop("Encuentro más de un tipo de ortología en el mismo nodes_df: ",
         paste(hits, collapse = ", "), ".")
  }
  hits[[1]]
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


#' Split a comma-separated string of IDs into a character vector
#'
#' Converts a comma-separated list of identifiers into a clean character vector,
#' handling empty strings and NA values gracefully.
#'
#' @param s Character scalar. A comma-separated string of IDs (e.g., "g1, g2, g3"),
#'   possibly empty or NA.
#'
#' @return A character vector of IDs. Returns `character(0)` if `s` is empty or `NA`.
#'
#' @examples
#' .split_ids("gene1, gene2, gene3")
#' .split_ids(NA_character_)
#' .split_ids("")
#'
#' @keywords internal
#' @noRd
#' @importFrom stringr str_split
#' @importFrom purrr discard
.split_ids <- function(s) {
  if (is.na(s) || s == "") {
    character(0)
  } else {
    stringr::str_split(s, ",\\s*")[[1]] %>%
      purrr::discard(~ .x == "")
  }
}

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



## FALTA EDITAR ESTA FUNCIÓN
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
#'   from psRNAtarget output. Each row represents one miRNA–target interaction
#'   at the protein/peptide level.
#'
#' @return A tibble with columns:
#'   \itemize{
#'     \item \code{Orthogroup}
#'     \item \code{Species_focal}
#'     \item \code{Species_ortholog}
#'     \item \code{Focal_pep_id}
#'     \item \code{Ortholog_pep_id}
#'     \item \code{Focal_gene_id}
#'     \item \code{Ortholog_gene_id}
#'   }
#'   restricted to orthologous gene pairs where both genes appear in
#'   \code{annot_pep} (i.e. both are targeted by at least one miRNA).
#'
#' @examples
#' \dontrun{
#' pairs_mirna <- read_expand_orthogroups(
#'   f = "Actinidia_chinensis.tsv",
#'   annot_pep = psRNAtarget_protein_df
#' )
#' }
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
  # ---- Infer focal species from file name ----
  focal_species <- basename(f) %>% stringr::str_remove("\\.tsv$")
  
  # ---- Read orthogroup table ----
  df <- readr::read_tsv(f, show_col_types = FALSE)
  stopifnot(all(c("Orthogroup", "Species", "Orthologs") %in% colnames(df)))
  stopifnot(any(colnames(df) == focal_species))
  focal_col <- focal_species
  
  # ---- Build all peptide pair combinations ----
  pairs <- df %>%
    dplyr::transmute(
      Orthogroup,
      other_species = .data$Species,
      focal_species = focal_species,
      focal_raw     = .data[[focal_col]],
      orthologs_raw = .data$Orthologs
    ) %>%
    dplyr::mutate(
      focal_list = purrr::map(focal_raw, .split_ids),
      ortho_list = purrr::map(orthologs_raw, .split_ids)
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
  
  
  # ---- Minimal annotation: only miRNA-targeted proteins/genes ----
  annot_min <- annot_pep %>%
    dplyr::select(Species, GO_gene_id, protein) %>%
    dplyr::distinct()
  
  # Vector of genes that are targets of at least one miRNA
  genes_with_miRNA <- annot_min %>%
    dplyr::pull(GO_gene_id) %>%
    unique()
  
  # ---- Merge Orthofinder with psRNAtarget info (focal species) ----
  pairs_f <- pairs %>%
    dplyr::left_join(
      annot_min,
      by = c("focal_join_id" = "protein"),
      relationship = "many-to-many"
    ) %>%
    # keep only focal peptides that are miRNA targets (have a GO_gene_id)
    dplyr::filter(!is.na(GO_gene_id))
  
  # ---- Merge Orthofinder with psRNAtarget info (ortholog species) ----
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
    # keep only ortholog peptides that are miRNA targets
    dplyr::filter(!is.na(Ortholog_gene_id))
  
  # ---- Keep only pairs where BOTH genes are miRNA targets ----
  pairs_fo_filtered <- pairs_fo %>%
    dplyr::filter(
      Focal_gene_id    %in% genes_with_miRNA,
      Ortholog_gene_id %in% genes_with_miRNA
    )
  
  # ---- Prepare output ----
  pairs_fo_filtered %>%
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



#' Build domain co-occurrence network data for visNetwork or Cytoscape
#'
#' Constructs node and edge dataframes for a protein domain co-occurrence
#' network from InterProScan annotations and cross-family orthology data.
#' The function returns ready-to-use dataframes for visualization but does
#' not generate the network itself.
#'
#' @param interproscan_df A dataframe with InterProScan annotations. Must
#'   contain at minimum: Species, prot_fasta_id, GO_gene_id, db, ipr_acc,
#'   ipr_desc.
#' @param orth_pairs_df A dataframe with labeled ortholog pairs. Must contain:
#'   Focal_pep_id, Family_focal, Family_ortholog, Ortholog_pep_id,
#'   Ortholog_gene_id.
#' @param sp_names A dataframe mapping species to taxonomic families. Must
#'   contain: Species, Species_family.
#' @param df_importance_domains A dataframe with domain-level regulatory
#'   importance metrics. Must contain: ipr_acc, median_rri_trans,
#'   mad_rri_trans, median_rri_genes, mad_rri_genes, n_species.
#' @param pal A color palette function (e.g. from colorRampPalette) used to
#'   map convergence scores to node colors.
#' @param min_families_pair Integer. Minimum number of distinct plant families
#'   in which a domain pair must co-occur to be retained as an edge.
#'   Default 3.
#' @param use_gene_level Logical. If TRUE, convergence scoring and node sizing
#'   are computed at the gene level; if FALSE, at the isoform (transcript)
#'   level. Default TRUE.
#' @param domain_db Character. Domain database to retain from the db column
#'   of interproscan_df. Default "Pfam".
#' @param orthology_suffix Character. Orthology type to use for convergence
#'   scoring. One of "crossfam", "nonbryo", or "nonchlam". Default "crossfam".
#' @param n_cols Integer. Number of color gradient steps used when mapping
#'   convergence scores to the palette. Default 100.
#' @param cols_to_show Character vector or NULL. Column names to display in
#'   node tooltips. If NULL, all columns present in the friendly name
#'   dictionary are shown. Default NULL.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Filters interproscan_df to the chosen domain database,
#' removes missing or placeholder annotations, and joins species family
#' metadata. Domains annotated as "Disease resistance*" are collapsed into
#' a single category with accession IPRXXXX.
#'
#' \strong{Step 2.} Builds a unique domain × transcript table, then generates
#' all pairwise domain combinations per transcript. Pairs are canonically
#' ordered (alphabetical) to avoid duplicates.
#'
#' \strong{Step 3.} Aggregates pairwise counts across transcripts to produce
#' raw edges with species and family coverage metrics.
#'
#' \strong{Step 4.} Filters edges to those present in at least
#' \code{min_families_pair} distinct plant families, then formats them for
#' visNetwork (from, to, value, title).
#'
#' \strong{Step 5.} Derives protein-level cross-family orthology metrics
#' from orth_pairs_df: number of distinct families, proteins, and genes
#' with at least one cross-family ortholog.
#'
#' \strong{Step 6.} Computes domain-level summary statistics (total proteins,
#' genes, per-species means and medians, orthology proportions at protein and
#' gene level).
#'
#' \strong{Step 7.} Builds the raw node table for all domains (not just those
#' present in edges). Taxonomic breadth is appended and each domain is flagged
#' with \code{is_isolated = TRUE} if it does not appear in any filtered edge.
#' The table is then collapsed to one row per node.
#'
#' \strong{Step 8.} Joins RRI, MAD, and species count metadata, then calls
#' \code{annotate_nodes_network} twice to produce gene-level and
#' isoform-level annotated node tables. Visual style columns
#' (color.background, color.border, borderWidth) are appended.
#'
#' \strong{Step 9.} Produces a colored edge table by blending the background
#' colors of the two endpoint nodes for each edge (for Cytoscape use).
#'
#' @return A named list with the following elements:
#' \describe{
#'   \item{nodes_gene}{Annotated node dataframe using gene-level convergence
#'     scoring, ready for visNetwork or Cytoscape. Includes all domains;
#'     isolated nodes are flagged with \code{is_isolated = TRUE}.}
#'   \item{nodes_trans}{Annotated node dataframe using isoform-level
#'     convergence scoring. Includes all domains;
#'     isolated nodes are flagged with \code{is_isolated = TRUE}.}
#'   \item{edges}{Edge dataframe formatted for visNetwork (from, to, value,
#'     title).}
#'   \item{edges_colored}{Edge dataframe with blended endpoint colors, for
#'     Cytoscape input.}
#' }
#'
#' @examples
#' # pal <- colorRampPalette(c("#4A6FA5", "#dcdcdc", "#c24a3a"))
#' #
#' # net_data <- build_domain_network_data(
#' #   interproscan_df       = my_interproscan_df,
#' #   orth_pairs_df         = my_orth_pairs_df,
#' #   sp_names              = sp_names,
#' #   df_importance_domains = df_importance_domains,
#' #   pal                   = pal,
#' #   min_families_pair     = 3,
#' #   use_gene_level        = TRUE,
#' #   domain_db             = "Pfam",
#' #   orthology_suffix      = "crossfam"
#' # )
#' #
#' # # All nodes (connected + isolated)
#' # net_data$nodes_gene
#' #
#' # # Connected nodes only
#' # net_data$nodes_gene %>% filter(!is_isolated)
#' #
#' # net_data$edges

build_domain_network_data <- function(interproscan_df,
                                      orth_pairs_df,
                                      sp_names,
                                      df_importance_domains,
                                      pal,
                                      min_families_pair = 3L,
                                      use_gene_level    = TRUE,
                                      domain_db         = "Pfam",
                                      orthology_suffix  = "crossfam",
                                      n_cols            = 100,
                                      cols_to_show      = NULL) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Filter valid domains and append family metadata
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Keep only the requested domain database and drop placeholder annotations
  domains_df <- interproscan_df %>%
    filter(
      db == domain_db,
      !is.na(ipr_acc),  ipr_acc  != "-",
      !is.na(ipr_desc), ipr_desc != "-"
    ) %>%
    dplyr::select(Species, prot_fasta_id, GO_gene_id, ipr_acc, ipr_desc) %>%
    distinct() %>%
    # Join species-to-family mapping
    left_join(
      sp_names %>% dplyr::select(Species, Species_family),
      by = "Species"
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
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Generate pairwise domain combinations per transcript
  # ─────────────────────────────────────────────────────────────────────────────
  
  # One row per unique domain-transcript combination (with family metadata)
  transcript_domains <- domains_df %>%
    distinct(Species, Species_family, prot_fasta_id, ipr_desc)
  
  # Build all pairwise domain combinations within each transcript
  domain_pairs <- transcript_domains %>%
    group_by(Species, Species_family, prot_fasta_id) %>%
    summarise(domains = list(unique(ipr_desc)), .groups = "drop") %>%
    mutate(
      pairs = map(domains, ~ {
        d <- .x
        if (length(d) < 2) return(NULL)
        as.data.frame(t(combn(d, 2)), stringsAsFactors = FALSE)
      })
    ) %>%
    tidyr::unnest(pairs, keep_empty = FALSE) %>%
    dplyr::rename(domA = V1, domB = V2) %>%
    # Canonically order each pair so (A, B) and (B, A) are treated as the same
    mutate(
      domA_norm = pmin(domA, domB),
      domB_norm = pmax(domA, domB)
    ) %>%
    dplyr::select(-domA, -domB) %>%
    dplyr::rename(domA = domA_norm, domB = domB_norm)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Build raw edge table (domain pair aggregation)
  # ─────────────────────────────────────────────────────────────────────────────
  
  edges_raw <- domain_pairs %>%
    group_by(domA, domB) %>%
    summarise(
      n_species_pair  = n_distinct(Species),
      n_families_pair = n_distinct(Species_family),
      total_prots     = n_distinct(paste(Species, prot_fasta_id, sep = "::")),
      .groups = "drop"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4. Filter edges and format for visNetwork
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Keep only pairs co-occurring in at least min_families_pair distinct families
  edges_filtered <- edges_raw %>%
    filter(n_families_pair >= min_families_pair)
  
  # Build visNetwork-compatible edge table
  edges_vis <- edges_filtered %>%
    transmute(
      from  = domA,
      to    = domB,
      value = n_families_pair,   # Edge thickness encodes taxonomic breadth
      title = paste0(
        "<p><b>", domA, " – ", domB, "</b><br/>",
        "Families with pair: ", n_families_pair, "<br/>",
        "Species with pair: ",  n_species_pair,  "<br/>",
        "Total transcripts: ",  total_prots,     "</p>"
      )
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5. Compute protein-level cross-family orthology metrics
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Retain only cross-family pairs (exclude same-family orthologs)
  gene_conv <- orth_pairs_df %>%
    filter(Family_focal != Family_ortholog) %>%
    group_by(Focal_pep_id) %>%
    summarise(
      n_crossfam_ortholog_families = n_distinct(Family_ortholog),
      n_crossfam_ortholog_prot     = n_distinct(Ortholog_pep_id),
      n_crossfam_ortholog_genes    = n_distinct(Ortholog_gene_id),
      .groups = "drop"
    ) %>%
    mutate(has_crossfam_ortholog = TRUE) %>%
    dplyr::rename(prot_fasta_id = Focal_pep_id)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6. Compute domain-level statistics (abundance + orthology proportions)
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Join orthology flags to the domain x protein x gene table
  by_prot_and_gene <- domains_df %>%
    distinct(ipr_acc, ipr_desc, prot_fasta_id, GO_gene_id, Species) %>%
    left_join(gene_conv, by = "prot_fasta_id") %>%
    # Proteins with no cross-family ortholog receive FALSE / 0
    mutate(
      has_crossfam_ortholog        = replace_na(has_crossfam_ortholog, FALSE),
      n_crossfam_ortholog_families = replace_na(n_crossfam_ortholog_families, 0L),
      n_crossfam_ortholog_genes    = replace_na(n_crossfam_ortholog_genes,    0L),
      n_crossfam_ortholog_prot     = replace_na(n_crossfam_ortholog_prot,     0L)
    ) %>%
    distinct(
      ipr_acc, ipr_desc, prot_fasta_id, GO_gene_id, Species,
      has_crossfam_ortholog,
      n_crossfam_ortholog_families,
      n_crossfam_ortholog_genes,
      n_crossfam_ortholog_prot
    )
  
  # Per-species protein counts per domain (used for mean / median)
  prot_per_species <- by_prot_and_gene %>%
    group_by(ipr_acc, ipr_desc, Species) %>%
    summarise(n_prot_domain_species = n_distinct(prot_fasta_id), .groups = "drop")
  
  # Per-species gene counts per domain (used for mean / median)
  gene_per_species <- by_prot_and_gene %>%
    group_by(ipr_acc, ipr_desc, Species) %>%
    summarise(n_gene_domain_species = n_distinct(GO_gene_id), .groups = "drop")
  
  # Aggregate domain-level statistics
  domain_conv <- by_prot_and_gene %>%
    group_by(ipr_acc, ipr_desc) %>%
    summarise(
      n_prot_domain      = n_distinct(prot_fasta_id),
      mean_prot_domain   = mean(
        prot_per_species$n_prot_domain_species[prot_per_species$ipr_acc == cur_group()$ipr_acc],
        na.rm = TRUE
      ),
      median_prot_domain = median(
        prot_per_species$n_prot_domain_species[prot_per_species$ipr_acc == cur_group()$ipr_acc],
        na.rm = TRUE
      ),
      n_gene_domain      = n_distinct(GO_gene_id),
      mean_gene_domain   = mean(
        gene_per_species$n_gene_domain_species[gene_per_species$ipr_acc == cur_group()$ipr_acc],
        na.rm = TRUE
      ),
      median_gene_domain = median(
        gene_per_species$n_gene_domain_species[gene_per_species$ipr_acc == cur_group()$ipr_acc],
        na.rm = TRUE
      ),
      # Isoform-level orthology
      n_prot_with_crossfam    = n_distinct(prot_fasta_id[has_crossfam_ortholog]),
      prop_prot_with_crossfam = if_else(
        n_prot_domain > 0, n_prot_with_crossfam / n_prot_domain, 0
      ),
      # Gene-level orthology (a gene is TRUE if any isoform has a crossfam ortholog)
      n_gene_with_crossfam    = n_distinct(GO_gene_id[
        ave(has_crossfam_ortholog, GO_gene_id, FUN = any)
      ]),
      prop_gene_with_crossfam = if_else(
        n_gene_domain > 0, n_gene_with_crossfam / n_gene_domain, 0
      ),
      .groups = "drop"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 7. Build raw node table (all domains) and flag isolated nodes
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes_raw <- domains_df %>%
    left_join(domain_conv, by = c("ipr_acc", "ipr_desc")) %>%
    dplyr::rename(id = ipr_desc)
  
  # Domains present in at least one filtered edge
  domains_in_edges <- unique(c(edges_vis$from, edges_vis$to))
  
  # Append taxonomic breadth for ALL domains (not just connected ones)
  domain_family_counts <- nodes_raw %>%
    distinct(id, Species_family) %>%
    group_by(id) %>%
    summarise(n_families_domain = n_distinct(Species_family), .groups = "drop")
  
  nodes_vis <- nodes_raw %>%
    left_join(domain_family_counts, by = "id") %>%
    # Flag domains that do not appear in any filtered edge
    mutate(is_isolated = !id %in% domains_in_edges)
  
  # Collapse to one row per node for visNetwork compatibility
  nodes_vis_unique <- nodes_vis %>%
    group_by(id) %>%
    summarise(
      ipr_acc               = dplyr::first(na.omit(ipr_acc)),
      id                    = dplyr::first(na.omit(id)),
      is_isolated           = dplyr::first(is_isolated),
      n_families_domain     = max(n_families_domain,   na.rm = TRUE),
      # Isoform-level abundance
      n_trans_domain        = max(n_prot_domain,        na.rm = TRUE),
      mean_trans_domain     = max(mean_prot_domain,     na.rm = TRUE),
      median_trans_domain   = max(median_prot_domain,   na.rm = TRUE),
      # Gene-level abundance
      n_gene_domain         = max(n_gene_domain,        na.rm = TRUE),
      mean_gene_domain      = max(mean_gene_domain,     na.rm = TRUE),
      median_gene_domain    = max(median_gene_domain,   na.rm = TRUE),
      # Cross-family orthology – isoform level
      n_trans_with_crossfam_ortholog    = max(n_prot_with_crossfam,    na.rm = TRUE),
      prop_trans_with_crossfam_ortholog = max(prop_prot_with_crossfam, na.rm = TRUE),
      # Cross-family orthology – gene level
      n_gene_with_crossfam_ortholog     = max(n_gene_with_crossfam,    na.rm = TRUE),
      prop_gene_with_crossfam_ortholog  = max(prop_gene_with_crossfam, na.rm = TRUE),
      .groups = "drop"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 8. Annotate nodes with convergence scores and visual style
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Join RRI, MAD, and species count metadata
  nodes_vis_unique_rri <- nodes_vis_unique %>%
    left_join(
      df_importance_domains %>%
        dplyr::select(ipr_acc, median_rri_trans, mad_rri_trans,
               median_rri_genes, mad_rri_genes, n_species),
      by = "ipr_acc"
    )
  
  # Gene-level annotation (convergence scoring + tooltip)
  nodes_gene <- annotate_nodes_network(
    nodes_df         = nodes_vis_unique_rri,
    use_gene_level   = TRUE,
    pal              = pal,
    n_cols           = n_cols,
    orthology_suffix = orthology_suffix,
    cols_to_show     = cols_to_show
  ) %>%
    mutate(
      color.background    = color,
      color.border        = colorspace::darken(color, amount = 0.45),
      borderWidth         = 2.5,
      borderWidthSelected = 5
    )
  
  # Isoform-level annotation (convergence scoring + tooltip)
  nodes_trans <- annotate_nodes_network(
    nodes_df         = nodes_vis_unique_rri,
    use_gene_level   = FALSE,
    pal              = pal,
    n_cols           = n_cols,
    orthology_suffix = orthology_suffix,
    cols_to_show     = cols_to_show
  ) %>%
    mutate(
      color.background    = color,
      color.border        = colorspace::darken(color, amount = 0.45),
      borderWidth         = 2.5,
      borderWidthSelected = 5
    )
  
  # Sanity check: all edge endpoints must exist in both node tables
  stopifnot(all(edges_vis$from %in% nodes_gene$id))
  stopifnot(all(edges_vis$to   %in% nodes_gene$id))
  stopifnot(all(edges_vis$from %in% nodes_trans$id))
  stopifnot(all(edges_vis$to   %in% nodes_trans$id))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 9. Build colored edge table (for Cytoscape export)
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Extract node background colors to blend into edge colors
  node_color_map <- nodes_gene %>%
    dplyr::select(id, node_bg = color.background) %>%
    distinct() %>%
    mutate(node_bg = as.character(node_bg))
  
  # Blend source and target node colors at 50% for each edge
  edges_colored <- edges_vis %>%
    left_join(node_color_map, by = c("from" = "id")) %>%
    dplyr::rename(from_bg = node_bg) %>%
    left_join(node_color_map, by = c("to" = "id")) %>%
    dplyr::rename(to_bg = node_bg) %>%
    rowwise() %>%
    mutate(
      color = {
        rgb_from <- .color_to_rgb(from_bg)
        rgb_to   <- .color_to_rgb(to_bg)
        .rgb_to_hex(.mix_rgb(rgb_from, rgb_to, w = 0.5))
      }
    ) %>%
    ungroup()
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 10. Return results
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    nodes_gene    = nodes_gene,
    nodes_trans   = nodes_trans,
    edges         = edges_vis,
    edges_colored = edges_colored
  )
}


#' Filter a domain network to modules containing at least one enriched domain
#'
#' Takes a network list produced by \code{prepare_network_for_cytoscape} and
#' returns a filtered version keeping only the connected components (modules)
#' that contain at least one domain significantly enriched in the focal group.
#' Isolated nodes that are enriched are also retained. Non-enriched isolated
#' nodes are dropped.
#'
#' @param net_data A named list as returned by \code{prepare_network_for_cytoscape},
#'   containing elements \code{nodes} and \code{edges}.
#' @param enrichment_df A dataframe with domain enrichment results. Must
#'   contain at minimum the columns \code{ipr_desc}, \code{group}, and
#'   \code{Species}. Optionally, if \code{min_families} is used, it must
#'   also contain \code{Species_family}.
#' @param focal_group Character. The group label to filter enrichment results
#'   by. Must match values in the \code{group} column of \code{enrichment_df}
#'   (e.g. "Generalist", "Intermediate", "FamilySpecific").
#' @param min_species Integer or NULL. If provided, only domains enriched in
#'   at least this many distinct species are retained. Default NULL.
#' @param min_families Integer or NULL. If provided, only domains enriched in
#'   at least this many distinct plant families are retained. Requires
#'   \code{Species_family} to be present in \code{enrichment_df}. Default NULL.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Subsets \code{enrichment_df} to the focal group and applies 
#' taxonomic filters (\code{min_species}, \code{min_families}).
#'
#' \strong{Step 2.} Builds an \code{igraph} object from the edge list to compute
#' connected components (modules).
#'
#' \strong{Step 3.} Identifies modules that contain at least one enriched
#' domain. Enriched isolated nodes are also identified for retention.
#'
#' \strong{Step 4.} Filters the \code{nodes} and \code{edges} dataframes to 
#' retain only those belonging to valid modules or enriched isolated nodes.
#'
#' @return A named list with the filtered network:
#' \describe{
#'   \item{nodes}{Filtered node dataframe containing only nodes from enriched modules or enriched isolated nodes.}
#'   \item{edges}{Filtered edge dataframe containing only connections between the retained nodes.}
#' }
#'
#' @examples
#' # net_filtered <- filter_network_by_enrichment(
#' #   net_data      = net_ready,
#' #   enrichment_df = my_enrichment_results,
#' #   focal_group   = "Generalist",
#' #   min_species   = 3
#' # )

filter_network_by_enrichment <- function(net_data,
                                         enrichment_df,
                                         focal_group,
                                         min_species  = NULL,
                                         min_families = NULL) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Extract enriched domains for the focal group and apply optional filters
  # ─────────────────────────────────────────────────────────────────────────────
  
  enrichment_focal <- enrichment_df %>%
    filter(group == focal_group)
  
  if (!is.null(min_species)) {
    enrichment_focal <- enrichment_focal %>%
      group_by(ipr_desc) %>%
      filter(n_distinct(Species) >= min_species) %>%
      ungroup()
  }
  
  if (!is.null(min_families)) {
    if (!"Species_family" %in% names(enrichment_focal)) {
      stop("Column 'Species_family' not found in enrichment_df.")
    }
    enrichment_focal <- enrichment_focal %>%
      group_by(ipr_desc) %>%
      filter(n_distinct(Species_family) >= min_families) %>%
      ungroup()
  }
  
  enriched_domains <- enrichment_focal %>%
    pull(ipr_desc) %>%
    unique()
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Compute connected components (modules) from the edge list
  # ─────────────────────────────────────────────────────────────────────────────
  
  g <- igraph::graph_from_data_frame(
    d        = net_data$edges %>% dplyr::select(from, to),
    directed = FALSE,
    vertices = net_data$nodes %>% filter(!is_isolated) %>% dplyr::select(id)
  )
  
  components    <- igraph::components(g)
  module_lookup <- tibble(
    id        = names(components$membership),
    module_id = as.integer(components$membership)
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Identify modules containing at least one enriched domain
  # ─────────────────────────────────────────────────────────────────────────────
  
  modules_to_keep <- module_lookup %>%
    filter(id %in% enriched_domains) %>%
    pull(module_id) %>%
    unique()
  
  nodes_to_keep_connected <- module_lookup %>%
    filter(module_id %in% modules_to_keep) %>%
    pull(id)
  
  nodes_to_keep_isolated <- net_data$nodes %>%
    filter(is_isolated, id %in% enriched_domains) %>%
    pull(id)
  
  nodes_to_keep <- union(nodes_to_keep_connected, nodes_to_keep_isolated)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4. Filter nodes and edges
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes_filtered <- net_data$nodes %>% filter(id %in% nodes_to_keep)
  edges_filtered <- net_data$edges %>% filter(from %in% nodes_to_keep, to %in% nodes_to_keep)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5. Return filtered network list
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    nodes = nodes_filtered,
    edges = edges_filtered
  )
}


#' Filter network nodes by edge presence or domain allowlist
#'
#' Retains nodes from a \code{nodes_gene} dataframe that either appear in at
#' least one edge (as source or target) or, if isolated, are present in a
#' user-supplied vector of domains of interest. This is useful for keeping
#' biologically relevant isolated nodes — such as domains enriched across
#' multiple plant families — without retaining all disconnected nodes.
#'
#' @param nodes A dataframe of network nodes, typically the \code{nodes_gene}
#'   element returned by \code{filter_network_by_enrichment}. Must contain a
#'   column matching \code{domain_col}.
#' @param edges A dataframe of network edges. Must contain a \code{from} column
#'   and a \code{to} column whose values correspond to node ids in
#'   \code{nodes}.
#' @param keep_domains Character vector. Domain names that should be retained
#'   even if they are isolated (i.e. absent from \code{edges}). Typically
#'   generated upstream by selecting domains enriched in at least two distinct
#'   plant families within a given miRNA group. Defaults to
#'   \code{character(0)}, in which case only connected nodes are kept.
#' @param domain_col Character. Name of the column in \code{nodes} that holds
#'   the domain identifier, used to match against \code{edges} and
#'   \code{keep_domains}. Default \code{"id"}.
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
#' present in \code{keep_domains}.
#'
#' \strong{Step 3.} Returns the subset of \code{nodes} corresponding to the
#' union of connected nodes and qualifying isolated nodes, preserving the
#' original row order and all columns.
#'
#' @return A dataframe with the same columns as \code{nodes}, containing only
#'   the rows that pass the filter.
#'
#' @examples
#' # ── Generate per-group vectors of broadly enriched protein domains ──────────
#' #
#' # domains_by_group <- prot_domain_enrichment_results %>%
#' #   dplyr::left_join(
#' #     sp_names %>% dplyr::select(Species, Species_family),
#' #     by = "Species"
#' #   ) %>%
#' #   dplyr::group_by(group, ipr_desc) %>%
#' #   dplyr::summarise(
#' #     n_families = dplyr::n_distinct(Species_family),
#' #     .groups    = "drop"
#' #   ) %>%
#' #   dplyr::filter(n_families >= 2)
#' #
#' # domains_generalist      <- domains_by_group %>%
#' #   dplyr::filter(group == "Generalist")     %>% dplyr::pull(ipr_desc)
#' #
#' # domains_intermediate    <- domains_by_group %>%
#' #   dplyr::filter(group == "Intermediate")   %>% dplyr::pull(ipr_desc)
#' #
#' # domains_family_specific <- domains_by_group %>%
#' #   dplyr::filter(group == "FamilySpecific") %>% dplyr::pull(ipr_desc)
#' #
#' # ── Filter nodes ────────────────────────────────────────────────────────────
#' #
#' # nodes_filt <- filter_nodes_by_edges_or_domains(
#' #   nodes        = net_family_specific$nodes_gene,
#' #   edges        = net_family_specific$edges,
#' #   keep_domains = domains_family_specific
#' # )
#' #
#' # # Keep only connected nodes (no domain allowlist)
#' # nodes_filt <- filter_nodes_by_edges_or_domains(
#' #   nodes = net_generalist$nodes_gene,
#' #   edges = net_generalist$edges
#' # )

filter_nodes_by_edges_or_domains <- function(nodes,
                                             edges,
                                             keep_domains = character(0),
                                             domain_col   = "id") {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Input validation
  # ─────────────────────────────────────────────────────────────────────────────
  
  if (!is.data.frame(nodes)) stop("`nodes` must be a dataframe.")
  if (!is.data.frame(edges)) stop("`edges` must be a dataframe.")
  if (!domain_col %in% names(nodes)) {
    stop("Column '", domain_col, "' not found in `nodes`. ",
         "Use the `domain_col` argument to specify the correct column name.")
  }
  if (!"from" %in% names(edges)) stop("`edges` must contain a 'from' column.")
  if (!"to"   %in% names(edges)) stop("`edges` must contain a 'to' column.")
  if (!is.character(keep_domains)) stop("`keep_domains` must be a character vector.")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Collect all node ids that appear in at least one edge
  # ─────────────────────────────────────────────────────────────────────────────
  
  connected_ids <- union(edges$from, edges$to)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Identify isolated nodes that are present in the domain allowlist
  # ─────────────────────────────────────────────────────────────────────────────
  
  isolated_passing_ids <- nodes %>%
    dplyr::filter(
      !.data[[domain_col]] %in% connected_ids,
      .data[[domain_col]] %in% keep_domains
    ) %>%
    dplyr::pull(.data[[domain_col]])
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 3. Subset nodes, preserving original row order and all columns
  # ─────────────────────────────────────────────────────────────────────────────
  
  ids_to_keep    <- union(connected_ids, isolated_passing_ids)
  nodes_filtered <- nodes %>% dplyr::filter(.data[[domain_col]] %in% ids_to_keep)

  return(nodes_filtered)
}


#' Prepare network data for Cytoscape (Nodes and Edges)
#'
#' This function processes both node and edge dataframes to make them compatible 
#' with Cytoscape. It normalizes taxonomic conservation (number of families) 
#' for both nodes and edges and blends background colors for edges.
#'
#' @param nodes_df A dataframe containing node information. Must contain 
#'   \code{id}, \code{color.background}, and \code{n_families_domain}.
#' @param edges_df A dataframe containing edge connections. Must contain 
#'   \code{from}, \code{to}, and \code{value} (number of families).
#'
#' @details
#' \strong{Step 1. Node Normalization:} Calculates a relative value for nodes 
#' by dividing \code{n_families_domain} by the maximum value in the node set.
#'
#' \strong{Step 2. Edge Normalization:} Updates the \code{value} column by 
#' dividing it by the maximum value found in the edge set.
#'
#' \strong{Step 3. Edge Color Blending:} Maps the \code{color.background} of 
#' endpoint nodes and blends them at 50%.
#'
#' @return A named list containing:
#' \describe{
#'   \item{nodes}{Dataframe with the updated \code{value} column.}
#'   \item{edges}{Dataframe with the normalized \code{value} and blended \code{color}.}
#' }

prepare_network_for_cytoscape <- function(nodes_df, edges_df) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Process Nodes: Normalize family conservation
  # ─────────────────────────────────────────────────────────────────────────────
  
  max_fam_nodes <- max(nodes_df$n_families_domain, na.rm = TRUE)
  
  nodes_processed <- nodes_df %>%
    mutate(
      value = n_families_domain / max_fam_nodes
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Process Edges: Normalize value and blend colors
  # ─────────────────────────────────────────────────────────────────────────────
  
  # A. Normalize edge value (taxonomic conservation of the pair)
  max_fam_edges <- max(edges_df$value, na.rm = TRUE)
  
  # B. Map colors and update values
  node_color_map <- nodes_processed %>%
    dplyr::select(id, node_bg = `color.background`) %>%
    distinct() %>%
    mutate(node_bg = as.character(node_bg))
  
  edges_processed <- edges_df %>%
    # Update value to percentage/proportion
    mutate(value = value / max_fam_edges) %>%
    # Join colors
    left_join(node_color_map, by = c("from" = "id")) %>%
    dplyr::rename(from_bg = node_bg) %>%
    left_join(node_color_map, by = c("to" = "id")) %>%
    dplyr::rename(to_bg = node_bg) %>%
    rowwise() %>%
    mutate(
      color = {
        rgb_from <- .color_to_rgb(from_bg)
        rgb_to   <- .color_to_rgb(to_bg)
        .rgb_to_hex(.mix_rgb(rgb_from, rgb_to, w = 0.5))
      }
    ) %>%
    ungroup()
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Return as a named list
  # ─────────────────────────────────────────────────────────────────────────────
  
  return(list(
    nodes = nodes_processed,
    edges = edges_processed
  ))
}

#' Build a boxplot of orthology levels across network groups
#'
#' Takes the nodes_gene dataframes from multiple filtered networks and
#' produces a single boxplot comparing the distribution of orthology levels
#' across groups. Each point represents one node. Node colors are derived from
#' the group median mapped to the same palette used in the network visualization,
#' ensuring visual consistency.
#'
#' @param net_list A named list where each element is a filtered network list
#'   as returned by \code{filter_network_by_enrichment}. Names are used as
#'   group labels on the plot axis.
#' @param score_col Character. Name of the orthology score column to plot from
#'   \code{nodes_gene}. Default \code{"prop_gene_with_crossfam_ortholog"}.
#' @param pal A color palette function, for example from
#'   \code{colorRampPalette}, used to map the median orthology level of each
#'   group to a fill color. Should be the same palette used in the network
#'   visualization for consistency.
#' @param group_order Character vector or NULL. Controls the left-to-right
#'   display order of groups on the x axis. Must contain the same names as
#'   \code{net_list}. If NULL, groups appear in the order provided by
#'   \code{net_list}. Default NULL.
#' @param n_cols Integer. Number of color gradient steps in the palette.
#'   Default 100.
#' @param darken_amount Numeric. Amount by which to darken the fill color to
#'   produce the box border color, passed to \code{colorspace::darken}.
#'   Default 0.45.
#' @param min_n_boxplot Integer. Minimum number of nodes required to draw the
#'   boxplot layer. Groups with fewer nodes show only the median line and
#'   jittered points. Default 5.
#' @param point_size Numeric. Size of jittered points. Default 2.
#' @param point_stroke Numeric. Stroke width of jittered points. Default 0.3.
#' @param box_linewidth Numeric. Linewidth of the boxplot border. Default 0.6.
#' @param median_linewidth Numeric. Linewidth of the median line. Default 1.5.
#' @param add_stats Logical. Whether to perform statistical testing and add
#'   significant pairwise comparisons to the plot. Default TRUE.
#' @param p_label Character. Column from the post-hoc results to use as the
#'   significance label in the plot. Common options are \code{"p.adj.signif"}
#'   or \code{"p.adj"}. Default \code{"p.adj.signif"}.
#' @param title Character. Plot title.
#'   Default \code{"Convergence Score per Network"}.
#' @param subtitle Character or NULL. Plot subtitle. Default NULL.
#' @param x_lab Character. X axis label. Default \code{"Group"}.
#' @param y_lab Character. Y axis label.
#'   Default \code{"Prop. genes with ortholog"}.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Extracts \code{nodes_gene} from each network in
#' \code{net_list}, selects the node id and the chosen score column, and binds
#' them into a single long dataframe with a \code{group} column derived from the
#' names of \code{net_list}. If \code{group_order} is provided, it is validated
#' against the names of \code{net_list} and used to set the factor level order
#' controlling the left-to-right display of groups on the x axis.
#'
#' \strong{Step 2.} Computes the median orthology level per group and maps it
#' to a palette index. The box border color is derived by darkening the fill
#' color with \code{colorspace::darken}.
#'
#' \strong{Step 3.} Computes per-group node counts, used to conditionally apply
#' the boxplot layer only to groups meeting \code{min_n_boxplot}.
#'
#' \strong{Step 4.} If \code{add_stats = TRUE}, performs Shapiro-Wilk tests per
#' group and a Levene test for homogeneity of variances. If all groups pass
#' normality and variances are homogeneous, an ANOVA is used as the global test,
#' followed by Tukey HSD for pairwise comparisons when significant. Otherwise,
#' a Kruskal-Wallis test is used as the global test, followed by pairwise
#' Wilcoxon tests with Benjamini-Hochberg correction when significant.
#'
#' \strong{Step 5.} Builds the ggplot object with jittered points, a median line
#' via \code{stat_summary}, and a conditional boxplot for groups with sufficient
#' observations. The y axis is extended above 1 to provide space for
#' significance annotations while keeping the plotted score range visually
#' focused on 0 to 1.
#'
#' \strong{Step 6.} Adds significant pairwise comparisons to the plot using
#' \code{ggpubr::stat_pvalue_manual}, if post-hoc testing was run and significant
#' adjusted p-values are found.
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{\code{plot}}{A ggplot2 object.}
#'   \item{\code{stat_results}}{A list containing the statistical test results,
#'   or NULL if \code{add_stats = FALSE}.}
#' }
#'
#' @examples
#' # pal <- colorRampPalette(c("#4A6FA5", "#dcdcdc", "#c24a3a"))
#' #
#' # # Default order, as provided in net_list
#' # res <- plot_orthology_boxplot(
#' #   net_list = list(
#' #     Generalist     = net_generalist_filt,
#' #     Intermediate   = net_intermediate_filt,
#' #     FamilySpecific = net_family_specific_filt
#' #   ),
#' #   pal   = pal,
#' #   title = "Orthology levels per network group"
#' # )
#' #
#' # res$plot
#' # res$stat_results
#' #
#' # # Custom order
#' # res <- plot_orthology_boxplot(
#' #   net_list = list(
#' #     Generalist     = net_generalist_filt,
#' #     Intermediate   = net_intermediate_filt,
#' #     FamilySpecific = net_family_specific_filt
#' #   ),
#' #   pal         = pal,
#' #   group_order = c("FamilySpecific", "Intermediate", "Generalist"),
#' #   title       = "Orthology levels per network group"
#' # )
#' #
#' # res$plot

plot_orthology_boxplot <- function(net_list,
                                   score_col        = "prop_gene_with_crossfam_ortholog",
                                   pal,
                                   group_order      = NULL,
                                   n_cols           = 100,
                                   darken_amount    = 0.45,
                                   min_n_boxplot    = 5,
                                   point_size       = 2,
                                   point_stroke     = 0.3,
                                   box_linewidth    = 0.6,
                                   median_linewidth = 1.5,
                                   add_stats        = TRUE,
                                   p_label          = "p.adj.signif",
                                   title            = "Convergence Score per Network",
                                   subtitle         = NULL,
                                   x_lab            = "Group",
                                   y_lab            = "Prop. genes with ortholog") {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Build combined long dataframe from all networks
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Validate group_order if provided
  if (!is.null(group_order)) {
    unknown <- setdiff(group_order, names(net_list))
    missing <- setdiff(names(net_list), group_order)
    if (length(unknown) > 0) stop("group_order contains names not found in net_list: ", paste(unknown, collapse = ", "))
    if (length(missing) > 0) stop("group_order is missing names present in net_list: ", paste(missing, collapse = ", "))
    display_order <- group_order
  } else {
    display_order <- names(net_list)
  }
  
  df_plot <- purrr::imap_dfr(net_list, function(net, group_name) {
    net$nodes_gene %>%
      dplyr::select(id, score = all_of(score_col)) %>%
      mutate(group = group_name)
  }) %>%
    mutate(group = factor(group, levels = display_order))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Compute per-group median and derive fill / edge colors from palette
  # ─────────────────────────────────────────────────────────────────────────────
  
  group_stats <- df_plot %>%
    group_by(group) %>%
    summarise(
      n_nodes      = n(),
      median_score = median(score, na.rm = TRUE),
      .groups      = "drop"
    ) %>%
    mutate(
      pal_index  = pmax(1, pmin(n_cols, round(median_score * (n_cols - 1)) + 1)),
      fill_color = pal(n_cols)[pal_index],
      edge_color = colorspace::darken(fill_color, amount = darken_amount)
    )
  
  fill_colors <- setNames(group_stats$fill_color, as.character(group_stats$group))
  edge_colors <- setNames(group_stats$edge_color, as.character(group_stats$group))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Subset for conditional boxplot layer
  # ─────────────────────────────────────────────────────────────────────────────
  
  df_boxplot <- df_plot %>%
    left_join(group_stats %>% dplyr::select(group, n_nodes), by = "group") %>%
    filter(n_nodes >= min_n_boxplot)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4. Statistical testing pipeline
  # ─────────────────────────────────────────────────────────────────────────────
  
  stat_results <- NULL
  
  if (add_stats) {
    
    # --- 4.1 Normality: Shapiro-Wilk per group ---
    # Only applicable for n >= 3 and n <= 5000 (Shapiro-Wilk limitation)
    shapiro_results <- df_plot %>%
      group_by(group) %>%
      filter(n() >= 3, n() <= 5000) %>%
      summarise(
        shapiro_p = tryCatch(
          shapiro.test(score)$p.value,
          error = function(e) NA_real_
        ),
        .groups = "drop"
      ) %>%
      mutate(normal = shapiro_p > 0.05)
    
    all_normal <- all(shapiro_results$normal, na.rm = TRUE)
    
    # --- 4.2 Homogeneity of variances: Levene test ---
    # Computed regardless, but only used for the parametric branch
    levene_result <- tryCatch(
      rstatix::levene_test(df_plot, score ~ group),
      error = function(e) NULL
    )
    equal_variances <- if (!is.null(levene_result)) levene_result$p > 0.05 else FALSE
    
    # --- 4.3 Global test ---
    # Parametric (ANOVA) only if all groups are normal AND variances are equal
    use_parametric <- all_normal && equal_variances
    
    if (use_parametric) {
      global_test <- rstatix::anova_test(df_plot, score ~ group)
      global_method <- "ANOVA"
    } else {
      global_test <- rstatix::kruskal_test(df_plot, score ~ group)
      global_method <- "Kruskal-Wallis"
    }
    
    global_p <- if (use_parametric) global_test$p else global_test$p
    
    # --- 4.4 Post-hoc pairwise comparisons ---
    # Only run if global test is significant
    if (global_p < 0.05) {
      if (use_parametric) {
        # Tukey HSD for ANOVA
        posthoc <- rstatix::tukey_hsd(df_plot, score ~ group) %>%
          rstatix::add_xy_position(x = "group")
        posthoc_method <- "Tukey HSD"
      } else {
        # Wilcox test with BH correction for Kruskal-Wallis
        posthoc <- rstatix::pairwise_wilcox_test(
          df_plot,
          score ~ group,
          p.adjust.method = "BH"
        ) %>%
          rstatix::add_xy_position(x = "group")
        posthoc_method <- "Pairwise Wilcoxon (BH)"
      }
    } else {
      posthoc        <- NULL
      posthoc_method <- "None (global test not significant)"
    }
    
    # Collect all results in a named list for external inspection
    stat_results <- list(
      shapiro          = shapiro_results,
      levene           = levene_result,
      all_normal       = all_normal,
      equal_variances  = equal_variances,
      use_parametric   = use_parametric,
      global_method    = global_method,
      global_test      = global_test,
      posthoc_method   = posthoc_method,
      posthoc          = posthoc
    )
    
    # Print a short decision summary to the console
    message("── Statistical testing summary ──────────────────────────")
    message("Normality (Shapiro-Wilk):    ", ifelse(all_normal, "PASS", "FAIL"))
    message("Equal variances (Levene):    ", ifelse(equal_variances, "PASS", "FAIL"))
    message("Global test used:            ", global_method, " (p = ", signif(global_p, 3), ")")
    message("Post-hoc method:             ", posthoc_method)
    message("─────────────────────────────────────────────────────────")
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5. Build ggplot
  # ─────────────────────────────────────────────────────────────────────────────
  
  p <- ggplot(df_plot, aes(x = group, y = score, fill = group, color = group)) +
    
    # LAYER 1: Jittered points (background)
    geom_jitter(
      shape  = 21,
      size   = point_size,
      stroke = point_stroke,
      alpha  = 0.6,
      width  = 0.25,
      color  = "white"
    ) +
    
    # LAYER 2: Median line (all groups)
    stat_summary(
      fun  = median,
      geom = "errorbar",
      aes(ymin = after_stat(y), ymax = after_stat(y)),
      width     = 0.5,
      linewidth = median_linewidth
    ) +
    
    # LAYER 3: Boxplot (only groups with n >= min_n_boxplot)
    geom_boxplot(
      data          = df_boxplot,
      width         = 0.5,
      alpha         = 0.8,
      linewidth     = box_linewidth,
      median.linewidth = median_linewidth,
      outlier.shape = NA
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, 0.25),
      expand = expansion(mult = c(0.02, 0.15))
    ) +
    coord_cartesian(ylim = c(0, 1.25), clip = "off") +
    
    scale_fill_manual(values  = fill_colors, drop = FALSE) +
    scale_color_manual(values = edge_colors, drop = FALSE) +
    
    labs(title = title, subtitle = subtitle, x = x_lab, y = y_lab) +
    
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.3),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.2),
      panel.grid.minor = element_line(color = "grey96", linewidth = 0.1),
      axis.title       = element_text(size = 16, face = "bold"),
      axis.text.x      = element_text(size = 10, color = "black"),
      axis.text.y      = element_text(size = 10, color = "black"),
      axis.ticks       = element_line(color = "black", linewidth = 0.3),
      legend.position  = "none",
      plot.margin      = margin(5.5, 5.5, 5.5, 5.5, "pt")
    )
  
  # --- Add significance annotations if post-hoc was run ---
  if (add_stats && !is.null(stat_results$posthoc)) {
    # Filter to significant pairs only
    sig_posthoc <- stat_results$posthoc %>% filter(p.adj < 0.05)
    
    if (nrow(sig_posthoc) > 0) {
      p <- p + ggpubr::stat_pvalue_manual(
        sig_posthoc,
        label      = p_label,    # "p.adj.signif" (*, **, ***) or "p.adj" (numeric)
        tip.length = 0.01,
        color      = "black",
        size       = 3.5
      )
    }
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6. Return plot and statistical results
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    plot         = p,
    stat_results = stat_results
  )
}




# =============================================================================
# MODULE LABELING: FAMILY-SPECIFIC (REFERENCE), GENERALIST & INTERMEDIATE
# =============================================================================
# Assigns unified module labels across three co-occurrence networks using a
# hierarchical naming strategy:
#
#   1) FamilySpecific (reference): modules labeled MFS1, MFS2, ...
#   2) Generalist:
#        a) Shares nodes with a FamilySpecific module  → inherits its number
#           e.g. MG1, MG1A, MG1B (letter suffix when multiple map to same ref)
#        b) No FamilySpecific reference               → new number after last MFS
#           e.g. MG29, MG30, ...
#   3) Intermediate:
#        a) Shares nodes with a FamilySpecific module  → inherits its number
#           e.g. MI1, MI1A, ...
#        b) No FamilySpecific ref but shares nodes with a pure Generalist module
#           → inherits the number already assigned to that Generalist module
#           e.g. MI29, MI30, ...
#        c) No reference in either network            → new number after last
#           assigned number
# =============================================================================


# ─────────────────────────────────────────────────────────────────────────────
# X. Functions to assign unified names to the functional modules of three networks.
# ─────────────────────────────────────────────────────────────────────────────


#' Extract the primary reference number from a vector of reference integers
#'
#' Returns the smallest value in \code{x} after removing \code{NA}s, which is
#' treated as the primary (most important) reference module number. If the
#' vector is empty after cleaning, returns \code{NA_integer_}.
#'
#' @param x Integer vector of reference module numbers.
#'
#' @return A single integer or \code{NA_integer_}.
get_primary_ref <- function(x) {
  x <- sort(unique(na.omit(x)))
  if (length(x) == 0) return(NA_integer_)
  x[1]
}

#' Extract secondary reference numbers from a vector of reference integers
#'
#' Returns all values in \code{x} except the smallest (primary), after removing
#' \code{NA}s. Used to build the \code{xN} suffix that encodes additional
#' reference memberships in a module label (e.g. \code{MFS1x3} means the module
#' maps primarily to reference 1 and secondarily to reference 3).
#'
#' @param x Integer vector of reference module numbers.
#'
#' @return An integer vector, possibly of length zero.
get_secondary_refs <- function(x) {
  x <- sort(unique(na.omit(x)))
  if (length(x) <= 1) return(integer(0))
  x[-1]
}

#' Build a secondary-reference key string
#'
#' Collapses a vector of secondary reference numbers into a single string
#' joined by \code{"x"}, for use as a label suffix (e.g. \code{c(3, 7)}
#' becomes \code{"3x7"}). Returns an empty string if \code{x} is empty.
#'
#' @param x Integer vector of secondary reference numbers.
#'
#' @return A single character string.
make_secondary_key <- function(x) {
  x <- sort(unique(na.omit(x)))
  if (length(x) == 0) "" else paste0(x, collapse = "x")
}

#' Generate a sequence of suffix letters
#'
#' Returns the first \code{n} uppercase letters of the alphabet, used to
#' disambiguate modules that map to the same reference number
#' (e.g. \code{MG1A}, \code{MG1B}, \code{MG1C}).
#'
#' @param n Integer. Number of letters to generate.
#'
#' @return A character vector of length \code{n}.
make_suffix_letters <- function(n) {
  LETTERS[seq_len(n)]
}

#' Extract the split letter from an existing module label
#'
#' Given a label such as \code{"MG1A"} or \code{"MG1Ax3"}, extracts the single
#' uppercase letter that follows the numeric part. Returns \code{NA} if no
#' letter is found. Used when aligning split letters across networks so that
#' modules sharing many nodes receive the same letter.
#'
#' @param lbl Character vector of module labels.
#' @param prefix Character. Label prefix, e.g. \code{"MG"} or \code{"MI"}.
#' @param ref_num Integer. The reference number embedded in the label.
#'
#' @return A character vector of the same length as \code{lbl}, with \code{NA}
#'   where no letter was found.
extract_split_letter <- function(lbl, prefix, ref_num) {
  pat <- paste0("^", prefix, ref_num, "([A-Z])(?:x.*)?$")
  stringr::str_match(lbl, pat)[, 2]
}

#' Extract the numeric part of a module label
#'
#' Parses a label such as \code{"MG29"} or \code{"MFS5x2"} and returns the
#' integer immediately following the prefix. Returns \code{NA_integer_} if no
#' number is found.
#'
#' @param lbl Character vector of module labels.
#' @param prefix Character. Label prefix, e.g. \code{"MFS"}, \code{"MG"}, or
#'   \code{"MI"}.
#'
#' @return An integer vector of the same length as \code{lbl}.
extract_module_number <- function(lbl, prefix) {
  as.integer(stringr::str_match(lbl, paste0("^", prefix, "(\\d+)"))[, 2])
}


#' Compute the number of shared nodes between two node-id lists
#'
#' A simple helper used to populate overlap matrices when deciding which split
#' letter a module should inherit from a counterpart network.
#'
#' @param nodes1 Character vector of node ids.
#' @param nodes2 Character vector of node ids.
#'
#' @return A single integer: the number of ids present in both vectors.
node_overlap <- function(nodes1, nodes2) {
  length(intersect(nodes1, nodes2))
}


#' Build a module-to-node-list lookup table
#'
#' For each unique module id in \code{mod_df}, collects the sorted vector of
#' node ids belonging to that module. The result is used to compute pairwise
#' node overlaps between modules from different networks.
#'
#' @param mod_df A dataframe with at least an \code{id} column (node ids) and
#'   a module membership column.
#' @param module_col Character. Name of the module membership column in
#'   \code{mod_df}.
#'
#' @return A dataframe with two columns: \code{module_id} and \code{node_ids}
#'   (a list-column of character vectors).
build_module_nodes <- function(mod_df, module_col) {
  mod_df %>%
    dplyr::group_by(across(all_of(module_col))) %>% 
    dplyr::summarise(node_ids = list(sort(unique(id))), .groups = "drop") %>%
    dplyr::rename(module_id = !!rlang::sym(module_col))
}

#' Identify pure module ids (no overlap with reference network)
#'
#' A module is considered "pure" if none of its member nodes appear in the
#' reference mapping table (\code{ref_map}). Pure modules are candidates for
#' receiving new numbers or for cross-secondary-network label inheritance.
#'
#' @param mod_df A dataframe with at least an \code{id} column and a module
#'   membership column.
#' @param col_name Character. Name of the module membership column.
#' @param ref_map A dataframe with at least an \code{id} column and a
#'   \code{ref_num} column, as produced when building the reference mapping.
#'
#' @return A character vector of module ids that have no reference overlap.
find_pure_ids <- function(mod_df, col_name, ref_map) {
  mod_df %>%
    dplyr::left_join(ref_map, by = "id") %>%
    dplyr::group_by(across(all_of(col_name))) %>%
    dplyr::summarise(has_ref = any(!is.na(ref_num)), .groups = "drop") %>%
    dplyr::filter(!has_ref) %>%
    dplyr::pull(all_of(col_name))
}

#' Assign new sequential numbers to unlabeled modules
#'
#' For every row in \code{df} where \code{local_label} is still \code{NA},
#' assigns a label of the form \code{<prefix><n>} using integers starting at
#' \code{start_num + 1}. Rows are processed in their current order, so the
#' caller is responsible for sorting \code{df} before calling this function if
#' a specific priority is desired.
#'
#' The last number used is stored as the attribute \code{"last_new_num"} on the
#' returned dataframe, so the caller can chain consecutive numbering across
#' networks.
#'
#' @param df A dataframe with a \code{local_label} column (character).
#' @param prefix Character. Label prefix, e.g. \code{"MG"} or \code{"MI"}.
#' @param start_num Integer. Numbering starts at \code{start_num + 1}.
#'
#' @return \code{df} with \code{NA} labels filled in, plus the attribute
#'   \code{"last_new_num"} recording the last integer used.
assign_new_numbers <- function(df, prefix, start_num) {
  idx <- which(is.na(df$local_label))
  if (length(idx) > 0) {
    df$local_label[idx] <- paste0(
      prefix,
      seq(from = start_num + 1, length.out = length(idx))
    )
  }
  attr(df, "last_new_num") <- start_num + length(idx)
  df
}

#' Assign reference-based labels to a secondary network using a counterpart
#'
#' For modules in \code{df_target} that share a primary reference number with
#' one or more modules in \code{df_other} (the already-labeled counterpart
#' network), this function tries to assign the same split letter to modules
#' that share the most nodes, ensuring visual consistency across networks.
#' Modules with no counterpart overlap receive the next available letter.
#' Modules with a unique primary reference (no split needed) receive no letter.
#'
#' @param df_target A summary dataframe for the network being labeled. Must
#'   contain columns \code{local_label} (character, may be \code{NA}),
#'   \code{primary_ref} (integer), \code{secondary_key} (character),
#'   \code{n_nodes} (integer), \code{median_val} (numeric), \code{node_ids}
#'   (list-column), and the module id column named by \code{target_module_col}.
#' @param df_other A summary dataframe for the already-labeled counterpart
#'   network. Same structure as \code{df_target}, with labels already assigned
#'   in \code{local_label}.
#' @param target_prefix Character. Label prefix for the target network,
#'   e.g. \code{"MG"}.
#' @param other_prefix Character. Label prefix for the counterpart network,
#'   e.g. \code{"MFS"} or \code{"MG"}.
#' @param target_module_col Character. Name of the module id column in
#'   \code{df_target}.
#' @param other_module_col Character. Name of the module id column in
#'   \code{df_other}.
#'
#' @return \code{df_target} with \code{local_label} filled in for all modules
#'   that have a primary reference number.
assign_labels_from_counterpart <- function(df_target,
                                           df_other,
                                           target_prefix,
                                           other_prefix,
                                           target_module_col,
                                           other_module_col) {
  
  # Ensure local_label column exists
  if (!"local_label" %in% names(df_target)) {
    df_target <- df_target %>% dplyr::mutate(local_label = NA_character_)
  }
  
  primary_vals <- sort(unique(na.omit(df_target$primary_ref)))
  
  for (p in primary_vals) {
    
    idx <- which(df_target$primary_ref == p)
    
    # ── Single module maps to this reference: no letter needed ───────────────
    if (length(idx) == 1) {
      secs <- df_target$secondary_key[idx]
      df_target$local_label[idx] <- if (is.na(secs) || secs == "") {
        paste0(target_prefix, p)
      } else {
        paste0(target_prefix, p, "x", secs)
      }
      next
    }
    
    # ── Multiple modules map to same reference: assign split letters ──────────
    
    # Look up letters already used by the counterpart network for this ref
    other_candidates <- df_other %>%
      dplyr::filter(primary_ref == p) %>%
      dplyr::mutate(
        existing_letter = extract_split_letter(local_label, other_prefix, p)
      ) %>%
      dplyr::filter(!is.na(existing_letter))
    
    assigned_letters <- rep(NA_character_, length(idx))
    names(assigned_letters) <- idx
    
    # If counterpart has letters for this ref, try to match by node overlap
    if (nrow(other_candidates) > 0) {
      target_nodes  <- df_target$node_ids[idx]
      other_nodes   <- other_candidates$node_ids
      other_letters <- other_candidates$existing_letter
      
      # Build overlap matrix: rows = target modules, cols = other modules
      overlap_mat <- matrix(
        0,
        nrow = length(idx),
        ncol = nrow(other_candidates),
        dimnames = list(
          as.character(idx),
          other_candidates[[other_module_col]]
        )
      )
      
      for (i in seq_along(idx)) {
        for (j in seq_len(nrow(other_candidates))) {
          overlap_mat[i, j] <- node_overlap(target_nodes[[i]], other_nodes[[j]])
        }
      }
      
      # Greedy assignment: highest overlap first, each row/col used only once
      combos <- expand.grid(
        i = seq_along(idx),
        j = seq_len(nrow(other_candidates)),
        stringsAsFactors = FALSE
      ) %>%
        dplyr::mutate(
          score = purrr::map2_dbl(i, j, ~ overlap_mat[.x, .y])
        ) %>%
        dplyr::arrange(dplyr::desc(score), i, j)
      
      used_i <- integer(0)
      used_j <- integer(0)
      
      for (k in seq_len(nrow(combos))) {
        i <- combos$i[k]
        j <- combos$j[k]
        if (!(i %in% used_i) && !(j %in% used_j)) {
          assigned_letters[i] <- other_letters[j]
          used_i <- c(used_i, i)
          used_j <- c(used_j, j)
        }
      }
    }
    
    # Assign new letters to any target modules still without a letter
    missing_pos <- which(is.na(assigned_letters))
    if (length(missing_pos) > 0) {
      used_letters      <- assigned_letters[!is.na(assigned_letters)]
      available_letters <- setdiff(LETTERS, used_letters)
      
      # Stable ordering: largest modules first, then by median_val, then by id
      stable_order <- order(
        -df_target$n_nodes[idx][missing_pos],
        -df_target$median_val[idx][missing_pos],
        as.character(df_target[[target_module_col]][idx][missing_pos])
      )
      missing_pos <- missing_pos[stable_order]
      assigned_letters[missing_pos] <- available_letters[seq_along(missing_pos)]
    }
    
    # Write final labels
    for (k in seq_along(idx)) {
      secs <- df_target$secondary_key[idx[k]]
      df_target$local_label[idx[k]] <- if (is.na(secs) || secs == "") {
        paste0(target_prefix, p, assigned_letters[k])
      } else {
        paste0(target_prefix, p, assigned_letters[k], "x", secs)
      }
    }
  }
  
  df_target
}

#' Inherit labels from a pure-module network for a secondary network
#'
#' For modules in \code{df_target} that have no reference label yet (i.e.
#' \code{primary_ref} is \code{NA} and \code{local_label} is \code{NA}), looks
#' for shared nodes with pure modules in \code{df_source} (a secondary network
#' that has already been labeled). If a sufficient number of nodes are shared,
#' the target module inherits the numeric part of the source label.
#'
#' This implements step 3b of the labeling hierarchy: Intermediate modules that
#' are absent from FamilySpecific but share nodes with pure Generalist modules
#' receive the same number as those Generalist modules.
#'
#' @param df_target A summary dataframe for the network being labeled
#'   (Intermediate). Must contain \code{local_label}, \code{primary_ref},
#'   \code{n_nodes}, \code{median_val}, \code{node_ids}, and the module id
#'   column named by \code{target_module_col}.
#' @param df_source A summary dataframe for the already-labeled secondary
#'   network (Generalist). Must contain \code{local_label}, \code{primary_ref},
#'   \code{node_ids}, and the module id column named by \code{source_module_col}.
#' @param target_prefix Character. Label prefix for the target network,
#'   e.g. \code{"MI"}.
#' @param source_prefix Character. Label prefix for the source network,
#'   e.g. \code{"MG"}.
#' @param target_module_col Character. Name of the module id column in
#'   \code{df_target}.
#' @param source_module_col Character. Name of the module id column in
#'   \code{df_source}.
#' @param min_shared Integer. Minimum number of shared nodes required to
#'   inherit a label. Default \code{2}.
#'
#' @return \code{df_target} with \code{local_label} filled in for modules that
#'   meet the sharing threshold with a pure source module.
assign_labels_from_pure_source <- function(df_target,
                                           df_source,
                                           target_prefix,
                                           source_prefix,
                                           target_module_col,
                                           source_module_col,
                                           min_shared = 2) {
  
  # ── Identify pure source modules (no reference) and extract their numbers ──
  pure_source <- df_source %>%
    dplyr::filter(is.na(primary_ref)) %>%
    dplyr::mutate(
      source_num = extract_module_number(local_label, source_prefix)
    ) %>%
    dplyr::select(
      dplyr::all_of(source_module_col),
      source_num,
      n_nodes,
      median_val,
      node_ids
    )
  
  if (nrow(pure_source) == 0) return(df_target)
  
  # ── Identify target modules that still need a label ───────────────────────
  unlabeled_idx <- which(is.na(df_target$primary_ref) & is.na(df_target$local_label))
  if (length(unlabeled_idx) == 0) return(df_target)
  
  # ── For each unlabeled target module, find the best matching source module ─
  # Best = highest node overlap, tie-broken by source module size and median_val
  match_records <- purrr::map_dfr(unlabeled_idx, function(i) {
    target_nodes <- df_target$node_ids[[i]]
    
    overlaps <- purrr::map_int(
      pure_source$node_ids,
      ~ node_overlap(target_nodes, .x)
    )
    
    best_j <- which.max(overlaps)
    best_overlap <- overlaps[best_j]
    
    if (best_overlap < min_shared) return(NULL)
    
    tibble::tibble(
      target_idx  = i,
      source_num  = pure_source$source_num[best_j],
      n_shared    = best_overlap
    )
  })
  
  if (nrow(match_records) == 0) return(df_target)
  
  # ── Assign labels, adding split letters where multiple targets match ───────
  for (num in sort(unique(match_records$source_num))) {
    
    rows <- match_records %>% dplyr::filter(source_num == num)
    idx  <- rows$target_idx
    
    if (length(idx) == 1) {
      df_target$local_label[idx] <- paste0(target_prefix, num)
    } else {
      # Stable order: most shared nodes first, then module size, then id
      stable_order <- order(
        -rows$n_shared,
        -df_target$n_nodes[idx],
        -df_target$median_val[idx],
        as.character(df_target[[target_module_col]][idx])
      )
      idx2 <- idx[stable_order]
      letters_here <- make_suffix_letters(length(idx2))
      
      for (k in seq_along(idx2)) {
        df_target$local_label[idx2[k]] <- paste0(target_prefix, num, letters_here[k])
      }
    }
  }
  
  df_target
}

#' Assign unified module labels across Family-specific, Generalist and
#' Intermediate Tracheophyta networks
#'
#' Performs Leiden community detection for all three networks (Family-specific,
#' Generalist and Intermediate) and assigns unified module identifiers
#' hierarchically.
#'
#' The function propagates module numbering as follows:
#'
#' \enumerate{
#'   \item Family-specific modules are detected via Leiden and labeled
#'         sequentially as \code{MFS1}, \code{MFS2}, ...
#'   \item Generalist modules inherit numbering from Family-specific. Modules
#'         with no overlap receive new \code{MG} numbers.
#'   \item Intermediate modules inherit numbering first from Family-specific,
#'         then from Generalist pure modules (those without any inherited
#'         Family-specific reference). Modules with no overlap in either
#'         receive new \code{MI} numbers.
#' }
#'
#' @param net_fam_spec A network list for Family-specific containing:
#'   \describe{
#'     \item{\code{nodes}}{Node dataframe with at least an \code{id} column}
#'     \item{\code{edges}}{Edge dataframe compatible with
#'     \code{igraph::graph_from_data_frame}}
#'   }
#'
#' @param net_generalist A network list for Generalist with the same
#'   structure as \code{net_fam_spec}.
#'
#' @param net_intermediate A network list for Intermediate with the same
#'   structure as \code{net_fam_spec}.
#'
#' @param leiden_resolution Numeric. Resolution parameter passed to
#'   \code{igraph::cluster_leiden}. Higher values produce more communities.
#'   Default \code{1}.
#'
#' @param leiden_iterations Integer. Number of Leiden optimization iterations.
#'   Default \code{1000}.
#'
#' @param min_shared Integer. Minimum number of shared node ids required to
#'   consider two modules as overlapping during module inheritance or
#'   Generalist-Intermediate pure-module matching. Default \code{2}.
#'
#' @details
#' The function proceeds through the following major steps:
#'
#' \strong{Step 1. Leiden community detection}
#'
#' Leiden clustering is independently performed for all three networks using
#' \code{igraph::cluster_leiden}. Isolated nodes are retained as singleton
#' modules.
#'
#' \strong{Step 2. Family-specific labeling}
#'
#' Family-specific modules receive sequential labels \code{MFS1}, \code{MFS2},
#' ..., ordered by decreasing module size for stable numbering.
#'
#' \strong{Step 3. Hierarchical inheritance — Generalist}
#'
#' Generalist modules are compared against Family-specific modules by node id
#' overlap. If overlapping ids are found, the corresponding \code{MFS} number
#' is inherited with the \code{MG} prefix. When multiple Generalist modules
#' inherit the same reference number, split suffixes (\code{A}, \code{B},
#' \code{C}, ...) are assigned based on module size. Secondary inherited
#' references are encoded using the \code{x} notation
#' (e.g. \code{MG12Ax15x22}). Unassigned Generalist modules receive new
#' sequential \code{MG} numbers.
#'
#' \strong{Step 4. Hierarchical inheritance — Intermediate}
#'
#' Intermediate modules are compared first against Family-specific, then
#' against Generalist pure modules (those without any inherited Family-specific
#' reference). If the overlap in node ids reaches \code{min_shared}, the
#' Intermediate module reuses the corresponding numbering scheme with the
#' \code{MI} prefix. Any remaining Intermediate modules receive new sequential
#' \code{MI} numbers.
#'
#' \strong{Step 5. Assignment of new module numbers}
#'
#' New numbers always start after the maximum module number already assigned
#' across all networks to avoid collisions.
#'
#' \strong{Step 6. Final assembly}
#'
#' Final labels are merged back into the node dataframes and formatted as:
#'
#' \preformatted{
#' MFS3 (n=87)
#' MG12A (n=53)
#' MI104 (n=17)
#' }
#'
#' @return A named list with three elements:
#'
#' \describe{
#'   \item{\code{fam_spec}}{
#'     A list containing:
#'     \describe{
#'       \item{\code{nodes_labeled}}{Family-specific nodes with assigned
#'       \code{MFS} module labels}
#'       \item{\code{label_summary}}{Module-level summary dataframe}
#'     }
#'   }
#'
#'   \item{\code{generalist}}{
#'     A list containing:
#'     \describe{
#'       \item{\code{nodes_labeled}}{Generalist nodes with assigned \code{MG}
#'       module labels}
#'       \item{\code{label_summary}}{Module-level summary dataframe}
#'     }
#'   }
#'
#'   \item{\code{intermediate}}{
#'     A list containing:
#'     \describe{
#'       \item{\code{nodes_labeled}}{Intermediate nodes with assigned \code{MI}
#'       module labels}
#'       \item{\code{label_summary}}{Module-level summary dataframe}
#'     }
#'   }
#' }
#'
#' @examples
#' \dontrun{
#'
#' unified_modules <- assign_module_labels_tracheophyta(
#'   net_fam_spec     = FamSpec_network_dfs,
#'   net_generalist   = Generalist_network_dfs,
#'   net_intermediate = Intermediate_network_dfs
#' )
#'
#' # Access Family-specific node labels
#' fs_nodes <- unified_modules$fam_spec$nodes_labeled
#'
#' # Access Generalist module summary
#' gen_summary <- unified_modules$generalist$label_summary
#'
#' # Access Intermediate node labels
#' int_nodes <- unified_modules$intermediate$nodes_labeled
#'
#' }
assign_module_labels_tracheophyta <- function(
    net_fam_spec,
    net_generalist,
    net_intermediate,
    leiden_resolution = 1,
    leiden_iterations = 1000,
    min_shared        = 2
) {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Helper functions
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Extract numeric part from labels such as MG12A -> 12
  extract_num <- function(label) {
    as.integer(stringr::str_extract(
      as.character(label),
      "(?<=[A-Z]{2,3})\\d+"
    ))
  }
  
  # Generate A/B/C... split suffixes
  make_letters <- function(n) {
    LETTERS[seq_len(n)]
  }
  
  # Build standardized reference dataframe from a labeled node table
  build_ref <- function(nodes) {
    nodes %>%
      dplyr::select(id, local_label) %>%
      dplyr::filter(!is.na(local_label)) %>%
      dplyr::distinct() %>%
      dplyr::mutate(ref_num = extract_num(local_label))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Leiden community detection (all three networks)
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
    
    # Connected nodes
    connected_df <- data.frame(
      id        = igraph::V(g)$name,
      module_id = as.character(igraph::membership(cl)),
      stringsAsFactors = FALSE
    )
    
    # Isolated nodes retained as singleton modules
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
  
  modules_fs  <- run_leiden(net_fam_spec,     "module_id_fs")
  modules_gen <- run_leiden(net_generalist,   "module_id_gen")
  modules_int <- run_leiden(net_intermediate, "module_id_int")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Label Family-specific modules sequentially (MFS1, MFS2, ...)
  #    ordered by decreasing module size for stable numbering
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_fs <- modules_fs %>%
    dplyr::group_by(module_id_fs) %>%
    dplyr::summarise(
      n_nodes  = dplyr::n(),
      node_ids = list(sort(unique(id))),
      .groups  = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(n_nodes), module_id_fs) %>%
    dplyr::mutate(
      local_label      = paste0("MFS", dplyr::row_number()),
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  # Max number used — new MG/MI numbers must start above this
  max_used_num <- nrow(summary_fs)
  
  # Attach labels to FS node table and build reference
  nodes_fs_out <- net_fam_spec$nodes %>%
    dplyr::left_join(modules_fs, by = "id") %>%
    dplyr::left_join(
      summary_fs %>%
        dplyr::select(module_id_fs, local_label, module_new_label),
      by = "module_id_fs"
    )
  
  ref_fam_spec <- build_ref(nodes_fs_out)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Summarize overlap of a module set against a reference
  # ─────────────────────────────────────────────────────────────────────────────
  
  summarise_against_ref <- function(modules_df,
                                    module_col,
                                    ref_df) {
    modules_df %>%
      dplyr::left_join(ref_df, by = "id") %>%
      dplyr::group_by(.data[[module_col]]) %>%
      dplyr::summarise(
        n_nodes  = dplyr::n(),
        node_ids = list(sort(unique(id))),
        ref_nums = list(sort(unique(na.omit(ref_num)))),
        .groups  = "drop"
      ) %>%
      dplyr::mutate(
        
        # Main inherited number
        primary_ref = purrr::map_int(ref_nums, function(x) {
          if (length(x) == 0) NA_integer_ else x[1]
        }),
        
        # Secondary merged references
        secondary_refs = purrr::map(ref_nums, function(x) {
          if (length(x) <= 1) integer(0) else x[-1]
        }),
        
        # Format secondary refs as x12x15...
        secondary_key = purrr::map_chr(secondary_refs, function(x) {
          if (length(x) == 0) "" else paste0(x, collapse = "x")
        })
      )
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4. Assign labels from inherited references
  # ─────────────────────────────────────────────────────────────────────────────
  
  assign_labels_from_summary <- function(summary_df,
                                         module_col,
                                         prefix) {
    
    summary_df <- summary_df %>%
      dplyr::mutate(local_label = NA_character_)
    
    primary_vals <- sort(unique(na.omit(summary_df$primary_ref)))
    
    for (p in primary_vals) {
      
      idx <- which(summary_df$primary_ref == p)
      
      if (length(idx) == 1) {
        
        secs <- summary_df$secondary_key[idx]
        
        summary_df$local_label[idx] <- if (is.na(secs) || secs == "") {
          paste0(prefix, p)
        } else {
          paste0(prefix, p, "x", secs)
        }
        
      } else {
        
        # Multiple modules inheriting the same number: A/B/C... by size
        stable_order <- order(
          -summary_df$n_nodes[idx],
          as.character(summary_df[[module_col]][idx])
        )
        
        idx2         <- idx[stable_order]
        letters_here <- make_letters(length(idx2))
        
        for (k in seq_along(idx2)) {
          
          secs <- summary_df$secondary_key[idx2[k]]
          
          summary_df$local_label[idx2[k]] <- if (is.na(secs) || secs == "") {
            paste0(prefix, p, letters_here[k])
          } else {
            paste0(prefix, p, letters_here[k], "x", secs)
          }
        }
      }
    }
    
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5. Assign new sequential numbers to unlabeled modules
  # ─────────────────────────────────────────────────────────────────────────────
  
  assign_new_numbers <- function(summary_df,
                                 prefix,
                                 start_num) {
    
    idx <- which(is.na(summary_df$local_label))
    
    if (length(idx) > 0) {
      summary_df$local_label[idx] <- paste0(
        prefix,
        seq(from = start_num + 1, length.out = length(idx))
      )
    }
    
    attr(summary_df, "last_num") <- start_num + length(idx)
    
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6. Inheritance logic against a single reference
  # ─────────────────────────────────────────────────────────────────────────────
  
  inherit_from_ref <- function(modules_df,
                               module_col,
                               prefix,
                               ref_df,
                               start_num) {
    
    tmp_summary <- summarise_against_ref(modules_df, module_col, ref_df)
    tmp_summary <- assign_labels_from_summary(tmp_summary, module_col, prefix)
    tmp_summary <- assign_new_numbers(tmp_summary, prefix, start_num)
    
    tmp_summary %>%
      dplyr::arrange(.data[[module_col]])
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 7. Pure-module Generalist -> Intermediate matching
  #    Mirrors assign_chlam_from_bryo_pure() from the reference function
  # ─────────────────────────────────────────────────────────────────────────────
  
  node_overlap <- function(x, y) length(intersect(x, y))
  
  assign_int_from_gen_pure <- function(int_summary,
                                       gen_summary) {
    
    # Pure Generalist modules = those with no inherited Family-specific ref
    gen_pure <- gen_summary %>%
      dplyr::filter(is.na(primary_ref)) %>%
      dplyr::mutate(gen_num = extract_num(local_label)) %>%
      dplyr::select(module_id_gen, gen_num, node_ids, n_nodes)
    
    int_pure_idx <- which(
      is.na(int_summary$primary_ref) &
        is.na(int_summary$local_label)
    )
    
    if (length(int_pure_idx) == 0 || nrow(gen_pure) == 0) {
      return(int_summary)
    }
    
    # Compute pairwise overlaps between pure modules
    shared_pairs <- purrr::map_dfr(int_pure_idx, function(i) {
      
      int_nodes <- int_summary$node_ids[[i]]
      
      purrr::map_dfr(seq_len(nrow(gen_pure)), function(j) {
        tibble::tibble(
          module_id_int = int_summary$module_id_int[i],
          module_id_gen = gen_pure$module_id_gen[j],
          gen_num       = gen_pure$gen_num[j],
          gen_n_nodes   = gen_pure$n_nodes[j],
          n_shared      = node_overlap(int_nodes, gen_pure$node_ids[[j]])
        )
      })
    }) %>%
      dplyr::filter(n_shared >= min_shared) %>%
      dplyr::arrange(
        module_id_int,
        dplyr::desc(n_shared),
        dplyr::desc(gen_n_nodes),
        gen_num,
        module_id_gen
      ) %>%
      dplyr::distinct(module_id_int, .keep_all = TRUE)
    
    if (nrow(shared_pairs) == 0) return(int_summary)
    
    int_summary <- int_summary %>%
      dplyr::left_join(
        shared_pairs %>% dplyr::select(module_id_int, gen_num, n_shared),
        by = "module_id_int"
      )
    
    for (num in sort(unique(na.omit(int_summary$gen_num)))) {
      
      idx <- which(
        is.na(int_summary$primary_ref) &
          is.na(int_summary$local_label) &
          int_summary$gen_num == num
      )
      
      if (length(idx) == 1) {
        
        int_summary$local_label[idx] <- paste0("MI", num)
        
      } else if (length(idx) > 1) {
        
        stable_order <- order(
          -int_summary$n_shared[idx],
          -int_summary$n_nodes[idx],
          as.character(int_summary$module_id_int[idx])
        )
        
        idx2         <- idx[stable_order]
        letters_here <- make_letters(length(idx2))
        
        for (k in seq_along(idx2)) {
          int_summary$local_label[idx2[k]] <- paste0("MI", num, letters_here[k])
        }
      }
    }
    
    int_summary %>%
      dplyr::select(-dplyr::any_of(c("gen_num", "n_shared")))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 8. Build Generalist labels
  #    Single reference: Family-specific
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_gen <- inherit_from_ref(
    modules_df = modules_gen,
    module_col = "module_id_gen",
    prefix     = "MG",
    ref_df     = ref_fam_spec,
    start_num  = max_used_num
  )
  
  last_num_after_gen <- attr(summary_gen, "last_num")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 9. Build Intermediate labels
  #    Primary reference:   Family-specific
  #    Secondary reference: Generalist pure modules
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_int <- inherit_from_ref(
    modules_df = modules_int,
    module_col = "module_id_int",
    prefix     = "MI",
    ref_df     = ref_fam_spec,
    start_num  = last_num_after_gen
  )
  
  # Temporarily remove labels from pure Intermediate modules
  # to allow Generalist-number reuse
  summary_int <- summary_int %>%
    dplyr::mutate(
      local_label = dplyr::if_else(
        is.na(primary_ref),
        NA_character_,
        local_label
      )
    )
  
  # Reuse Generalist numbering for pure Intermediate modules when overlap exists
  summary_int <- assign_int_from_gen_pure(
    int_summary = summary_int,
    gen_summary = summary_gen
  )
  
  # Assign truly new MI numbers to anything still unlabeled
  summary_int <- assign_new_numbers(
    summary_int,
    prefix    = "MI",
    start_num = last_num_after_gen
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 10. Final summaries with formatted labels
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_gen <- summary_gen %>%
    dplyr::mutate(
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  summary_int <- summary_int %>%
    dplyr::mutate(
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 11. Attach labels back to node tables
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes_gen_out <- net_generalist$nodes %>%
    dplyr::left_join(modules_gen, by = "id") %>%
    dplyr::left_join(
      summary_gen %>%
        dplyr::select(module_id_gen, local_label, module_new_label),
      by = "module_id_gen"
    )
  
  nodes_int_out <- net_intermediate$nodes %>%
    dplyr::left_join(modules_int, by = "id") %>%
    dplyr::left_join(
      summary_int %>%
        dplyr::select(module_id_int, local_label, module_new_label),
      by = "module_id_int"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 12. Return
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    fam_spec = list(
      nodes_labeled = nodes_fs_out,
      label_summary = summary_fs
    ),
    
    generalist = list(
      nodes_labeled = nodes_gen_out,
      label_summary = summary_gen
    ),
    
    intermediate = list(
      nodes_labeled = nodes_int_out,
      label_summary = summary_int
    )
  )
}



#' Assign unified module labels across Family-specific, Generalist and
#' Intermediate Tracheophyta networks
#'
#' Performs Leiden community detection for all three networks (Family-specific,
#' Generalist and Intermediate) and assigns unified module identifiers
#' hierarchically.
#'
#' The function propagates module numbering as follows:
#'
#' \enumerate{
#'   \item Family-specific modules are detected via Leiden and labeled
#'         sequentially as \code{MFS1}, \code{MFS2}, ... ordered by descending
#'         median \code{val_col} then descending size.
#'   \item Generalist modules inherit numbering from Family-specific. When a
#'         reference number appears in more than one Generalist module (whether
#'         as primary or secondary reference), all such modules receive a
#'         per-number fragment letter (\code{A}, \code{B}, ...) derived by
#'         comparing node overlap with any pre-existing fragments in
#'         Family-specific. Modules with no overlap receive new \code{MG}
#'         numbers.
#'   \item Intermediate modules follow the same logic, checking
#'         Family-specific first and then Generalist for letter alignment.
#'         For each reference number that appears across multiple Intermediate
#'         modules, fragment letters are aligned against existing fragments in
#'         both Family-specific and Generalist (whichever is more informative).
#'         Modules with no overlap in either network receive new \code{MI}
#'         numbers.
#' }
#'
#' Fragment letters are assigned per reference number independently. A module
#' spanning two fragmented reference numbers receives a letter for each, e.g.
#' \code{MI1Ax29B} means "fragment A of reference 1, fragment B of reference
#' 29".
#'
#' @param net_fam_spec A network list for Family-specific containing:
#'   \describe{
#'     \item{\code{nodes}}{Node dataframe with at least an \code{id} column}
#'     \item{\code{edges}}{Edge dataframe compatible with
#'     \code{igraph::graph_from_data_frame}}
#'   }
#'
#' @param net_generalist A network list for Generalist with the same
#'   structure as \code{net_fam_spec}.
#'
#' @param net_intermediate A network list for Intermediate with the same
#'   structure as \code{net_fam_spec}.
#'
#' @param val_col Character. Name of the numeric column in the node dataframes
#'   used to compute per-module median values for ordering modules during label
#'   assignment. Modules with higher median values receive lower numbers.
#'   Default \code{"prop_gene_with_crossfam_ortholog"}.
#'
#' @param leiden_resolution Numeric. Resolution parameter passed to
#'   \code{igraph::cluster_leiden}. Higher values produce more communities.
#'   Default \code{1}.
#'
#' @param leiden_iterations Integer. Number of Leiden optimization iterations.
#'   Default \code{1000}.
#'
#' @param min_shared Integer. Minimum number of shared node ids required to
#'   inherit a fragment letter from a previous network's fragment. Also used
#'   as the threshold for Generalist pure-module matching in Intermediate.
#'   Default \code{2}.
#'
#' @details
#'
#' \strong{Fragment letter logic (Option B)}
#'
#' For each reference number \code{n} that appears in the \code{ref_nums} of
#' at least two modules in the current network (whether \code{n} is a primary
#' or secondary reference), fragmentation is detected and letters are assigned
#' as follows:
#'
#' \enumerate{
#'   \item Look up existing fragments of \code{n} in previously labeled
#'         networks (Family-specific for Generalist; both Family-specific and
#'         Generalist for Intermediate).
#'   \item For each current module containing \code{n}, compute node overlap
#'         with each existing fragment. If the overlap meets \code{min_shared},
#'         inherit that fragment's letter.
#'   \item Modules with insufficient overlap with any existing fragment, or
#'         when there are no prior fragments, receive the next available letter
#'         ordered by descending \code{median_val} then descending \code{n_nodes}.
#'   \item If \code{n} appears in only one module → no letter suffix for that
#'         number.
#' }
#'
#' Letters are stored per number in a module-level list column
#' \code{letter_map} (a named character vector \code{number -> letter}) and
#' assembled into the final label at the end.
#'
#' @return A named list with three elements:
#'
#' \describe{
#'   \item{\code{fam_spec}}{
#'     A list containing:
#'     \describe{
#'       \item{\code{nodes_labeled}}{Family-specific nodes with assigned
#'       \code{MFS} module labels}
#'       \item{\code{label_summary}}{Module-level summary dataframe}
#'     }
#'   }
#'
#'   \item{\code{generalist}}{
#'     A list containing:
#'     \describe{
#'       \item{\code{nodes_labeled}}{Generalist nodes with assigned \code{MG}
#'       module labels}
#'       \item{\code{label_summary}}{Module-level summary dataframe}
#'     }
#'   }
#'
#'   \item{\code{intermediate}}{
#'     A list containing:
#'     \describe{
#'       \item{\code{nodes_labeled}}{Intermediate nodes with assigned \code{MI}
#'       module labels}
#'       \item{\code{label_summary}}{Module-level summary dataframe}
#'     }
#'   }
#' }
#'
#' @examples
#' \dontrun{
#'
#' unified_modules <- assign_module_labels_tracheophyta(
#'   net_fam_spec     = FamSpec_network_dfs,
#'   net_generalist   = Generalist_network_dfs,
#'   net_intermediate = Intermediate_network_dfs
#' )
#'
#' fs_nodes  <- unified_modules$fam_spec$nodes_labeled
#' gen_nodes <- unified_modules$generalist$nodes_labeled
#' int_nodes <- unified_modules$intermediate$nodes_labeled
#'
#' }
assign_module_labels_tracheophyta <- function(
    net_fam_spec,
    net_generalist,
    net_intermediate,
    val_col           = "prop_gene_with_crossfam_ortholog",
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
  
  make_letters <- function(n) LETTERS[seq_len(n)]
  
  # Extract fragment letter for a specific number from a label
  # e.g. extract_letter_for_num("MG29B", 29) -> "B"
  #      extract_letter_for_num("MG1Ax29B", 29) -> "B"
  #      extract_letter_for_num("MG1Ax29B", 1)  -> "A"
  extract_letter_for_num <- function(label, num) {
    # Pattern: the number followed by an optional letter before end/x
    pat <- paste0(num, "([A-Z]?)(?:x|$)")
    m   <- regmatches(label, regexpr(pat, label, perl = TRUE))
    if (length(m) == 0 || m == "") return(NA_character_)
    letter <- sub(paste0(num, "([A-Z]?).*"), "\\1", m)
    if (letter == "") NA_character_ else letter
  }
  
  # Build standardized reference dataframe from a labeled node table
  build_ref <- function(nodes) {
    nodes %>%
      dplyr::select(id, local_label) %>%
      dplyr::filter(!is.na(local_label)) %>%
      dplyr::distinct() %>%
      dplyr::mutate(ref_num = extract_num(local_label))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 1. Leiden community detection (all three networks)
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
  
  modules_fs  <- run_leiden(net_fam_spec,     "module_id_fs")
  modules_gen <- run_leiden(net_generalist,   "module_id_gen")
  modules_int <- run_leiden(net_intermediate, "module_id_int")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 2. Label Family-specific modules sequentially (MFS1, MFS2, ...)
  #    ordered by descending median val_col then descending size
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_fs <- modules_fs %>%
    dplyr::left_join(
      net_fam_spec$nodes %>%
        dplyr::select(id, val = dplyr::all_of(val_col)),
      by = "id"
    ) %>%
    dplyr::group_by(module_id_fs) %>%
    dplyr::summarise(
      n_nodes    = dplyr::n(),
      median_val = median(val, na.rm = TRUE),
      node_ids   = list(sort(unique(id))),
      .groups    = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(median_val), dplyr::desc(n_nodes), module_id_fs) %>%
    dplyr::mutate(
      local_label      = paste0("MFS", dplyr::row_number()),
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  max_used_num <- nrow(summary_fs)
  
  nodes_fs_out <- net_fam_spec$nodes %>%
    dplyr::left_join(modules_fs, by = "id") %>%
    dplyr::left_join(
      summary_fs %>%
        dplyr::select(module_id_fs, local_label, module_new_label),
      by = "module_id_fs"
    )
  
  ref_fam_spec <- build_ref(nodes_fs_out)
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 3. Summarize overlap of a module set against a reference
  # ─────────────────────────────────────────────────────────────────────────────
  
  summarise_against_ref <- function(modules_df,
                                    module_col,
                                    ref_df,
                                    nodes_val_df = NULL) {
    modules_df %>%
      dplyr::left_join(ref_df, by = "id") %>%
      { if (!is.null(nodes_val_df))
        dplyr::left_join(
          .,
          nodes_val_df %>%
            dplyr::select(id, val = dplyr::all_of(val_col)),
          by = "id"
        )
        else
          dplyr::mutate(., val = NA_real_)
      } %>%
      dplyr::group_by(.data[[module_col]]) %>%
      dplyr::summarise(
        n_nodes    = dplyr::n(),
        median_val = median(val, na.rm = TRUE),
        node_ids   = list(sort(unique(id))),
        ref_nums   = list(sort(unique(na.omit(ref_num)))),
        .groups    = "drop"
      ) %>%
      dplyr::mutate(
        primary_ref = purrr::map_int(ref_nums, function(x) {
          if (length(x) == 0) NA_integer_ else x[1L]
        }),
        secondary_refs = purrr::map(ref_nums, function(x) {
          if (length(x) <= 1L) integer(0) else x[-1L]
        })
      )
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 4. Core label builder: assign_fragment_letters
  #
  #    For every reference number n that appears in ref_nums of >= 2 modules
  #    (whether as primary or secondary), we assign a per-number letter.
  #    Letters are aligned against prior_summary when provided.
  #
  #    prior_summary must contain: node_ids, local_label (already assigned).
  #    It may cover multiple prior networks; we pass a list of them.
  # ─────────────────────────────────────────────────────────────────────────────
  
  assign_fragment_letters <- function(summary_df,
                                      module_col,
                                      prior_summaries = list()) {
    
    # letter_map: for each module row, a named character vector num -> letter
    summary_df$letter_map <- vector("list", nrow(summary_df))
    for (i in seq_len(nrow(summary_df))) {
      summary_df$letter_map[[i]] <- setNames(character(0), character(0))
    }
    
    # Collect all reference numbers that appear in this network
    all_nums <- sort(unique(unlist(summary_df$ref_nums)))
    
    for (n in all_nums) {
      
      # Which modules in this network contain number n (primary or secondary)?
      contains_n <- which(purrr::map_lgl(summary_df$ref_nums, ~ n %in% .x))
      
      # Only one module -> no letter needed for this number
      if (length(contains_n) <= 1L) next
      
      # ── Try to align letters against prior networks ────────────────────────
      # Collect prior fragments of number n from all prior_summaries
      prior_fragments <- purrr::map_dfr(prior_summaries, function(ps) {
        ps %>%
          dplyr::filter(
            !is.na(local_label),
            purrr::map_lgl(
              if ("ref_nums" %in% names(ps)) ref_nums
              else purrr::map(local_label, ~ list(extract_num(.x))),
              ~ n %in% .x
            )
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
      
      # Build overlap matrix: current modules (rows) x prior fragments (cols)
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
        
        # Greedily assign: best overlap first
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
        
        # Modules still unassigned -> give next available letters
        used_letters <- unique(c(
          used_prior_letters,
          na.omit(assigned_letters)
        ))
        
        # Order unassigned by desc(median_val), desc(n_nodes) for consistency
        unassigned_idx <- which(is.na(assigned_letters))
        
        if (length(unassigned_idx) > 0) {
          stable_order <- unassigned_idx[
            order(
              -summary_df$median_val[contains_n[unassigned_idx]],
              -summary_df$n_nodes[contains_n[unassigned_idx]]
            )
          ]
          
          avail_letters <- setdiff(LETTERS, used_letters)
          
          for (k in seq_along(stable_order)) {
            assigned_letters[stable_order[k]] <- avail_letters[k]
            used_letters <- c(used_letters, avail_letters[k])
          }
        }
        
      } else {
        
        # No prior fragments: assign A/B/C... by desc(median_val), desc(n_nodes)
        stable_order <- order(
          -summary_df$median_val[contains_n],
          -summary_df$n_nodes[contains_n]
        )
        
        assigned_letters <- character(length(contains_n))
        assigned_letters[stable_order] <- make_letters(length(contains_n))
      }
      
      # Store letters in letter_map
      for (i in seq_along(contains_n)) {
        lm <- summary_df$letter_map[[contains_n[i]]]
        lm[as.character(n)] <- assigned_letters[i]
        summary_df$letter_map[[contains_n[i]]] <- lm
      }
    }
    
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 5. Assemble final local_label from ref_nums + letter_map
  #
  #    Format: prefix + primary_num + primary_letter + "x" + sec_num +
  #            sec_letter + ...
  #    e.g.  MI1Ax29B,  MG29A,  MI1x29  (no letter when not fragmented)
  # ─────────────────────────────────────────────────────────────────────────────
  
  build_labels_from_letter_map <- function(summary_df, prefix) {
    
    summary_df$local_label <- NA_character_
    
    has_refs <- which(purrr::map_lgl(summary_df$ref_nums, ~ length(.x) > 0))
    
    for (i in has_refs) {
      nums   <- summary_df$ref_nums[[i]]
      lm     <- summary_df$letter_map[[i]]
      
      parts <- purrr::map_chr(nums, function(n) {
        letter <- if (as.character(n) %in% names(lm)) lm[[as.character(n)]] else ""
        paste0(n, letter)
      })
      
      summary_df$local_label[i] <- paste0(
        prefix,
        parts[1],
        if (length(parts) > 1) paste0("x", paste(parts[-1], collapse = "x")) else ""
      )
    }
    
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 6. Assign new sequential numbers to unlabeled modules
  #    ordered by desc(median_val), desc(n_nodes)
  # ─────────────────────────────────────────────────────────────────────────────
  
  assign_new_numbers <- function(summary_df, prefix, start_num) {
    
    idx_unlab <- which(is.na(summary_df$local_label))
    
    if (length(idx_unlab) > 0) {
      
      unlab_order <- idx_unlab[
        order(
          -summary_df$median_val[idx_unlab],
          -summary_df$n_nodes[idx_unlab]
        )
      ]
      
      summary_df$local_label[unlab_order] <- paste0(
        prefix,
        seq(from = start_num + 1L, length.out = length(unlab_order))
      )
    }
    
    attr(summary_df, "last_num") <- start_num + length(idx_unlab)
    summary_df
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 7. Full pipeline for one secondary network
  # ─────────────────────────────────────────────────────────────────────────────
  
  label_secondary_network <- function(modules_df,
                                      module_col,
                                      prefix,
                                      ref_df,
                                      start_num,
                                      nodes_val_df   = NULL,
                                      prior_summaries = list()) {
    
    summary_df <- summarise_against_ref(
      modules_df, module_col, ref_df, nodes_val_df
    )
    
    # Assign per-number fragment letters (aligned against prior networks)
    summary_df <- assign_fragment_letters(
      summary_df, module_col, prior_summaries
    )
    
    # Build local_label from ref_nums + letter_map
    summary_df <- build_labels_from_letter_map(summary_df, prefix)
    
    # Assign new numbers to modules with no reference
    summary_df <- assign_new_numbers(summary_df, prefix, start_num)
    
    summary_df %>% dplyr::arrange(.data[[module_col]])
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 8. Build Generalist labels
  #    Reference: Family-specific
  #    Prior for letter alignment: Family-specific summary
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_gen <- label_secondary_network(
    modules_df      = modules_gen,
    module_col      = "module_id_gen",
    prefix          = "MG",
    ref_df          = ref_fam_spec,
    start_num       = max_used_num,
    nodes_val_df    = net_generalist$nodes,
    prior_summaries = list(summary_fs)
  )
  
  last_num_after_gen <- attr(summary_gen, "last_num")
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 9. Build Intermediate labels
  #    Reference:           Family-specific
  #    Prior for letters:   Family-specific + Generalist
  #    Secondary reference: Generalist pure modules (for MI modules with no
  #                         FS overlap)
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_int <- label_secondary_network(
    modules_df      = modules_int,
    module_col      = "module_id_int",
    prefix          = "MI",
    ref_df          = ref_fam_spec,
    start_num       = last_num_after_gen,
    nodes_val_df    = net_intermediate$nodes,
    prior_summaries = list(summary_fs, summary_gen)
  )
  
  # ── Pure Intermediate modules: try to inherit from pure Generalist ─────────
  # "Pure" = no FS reference (primary_ref is NA) and still unlabeled
  
  gen_pure <- summary_gen %>%
    dplyr::filter(is.na(primary_ref)) %>%
    dplyr::mutate(gen_num = extract_num(local_label))
  
  int_pure_idx <- which(
    is.na(summary_int$primary_ref) & is.na(summary_int$local_label)
  )
  
  if (length(int_pure_idx) > 0 && nrow(gen_pure) > 0) {
    
    node_overlap_count <- function(x, y) length(intersect(x, y))
    
    # Compute pairwise overlaps: pure-INT modules x pure-GEN modules
    shared_pairs <- purrr::map_dfr(int_pure_idx, function(i) {
      int_nodes <- summary_int$node_ids[[i]]
      purrr::map_dfr(seq_len(nrow(gen_pure)), function(j) {
        tibble::tibble(
          module_id_int = summary_int$module_id_int[i],
          gen_num       = gen_pure$gen_num[j],
          gen_label     = gen_pure$local_label[j],
          gen_node_ids  = list(gen_pure$node_ids[[j]]),
          gen_n_nodes   = gen_pure$n_nodes[j],
          n_shared      = node_overlap_count(int_nodes, gen_pure$node_ids[[j]])
        )
      })
    }) %>%
      dplyr::filter(n_shared >= min_shared)
    
    if (nrow(shared_pairs) > 0) {
      
      # For each gen_num that appears, check if multiple INT modules share it
      # -> assign fragment letters aligned with gen labels
      for (gn in sort(unique(shared_pairs$gen_num))) {
        
        pairs_gn <- shared_pairs %>% dplyr::filter(gen_num == gn)
        
        # Row indices in summary_int that overlap with this gen_num
        int_rows <- which(
          summary_int$module_id_int %in% pairs_gn$module_id_int &
            is.na(summary_int$primary_ref) &
            is.na(summary_int$local_label)
        )
        
        if (length(int_rows) == 0) next
        
        if (length(int_rows) == 1) {
          summary_int$local_label[int_rows] <- paste0("MI", gn)
        } else {
          # Multiple INT modules -> assign letters by overlap desc
          stable_order <- int_rows[
            order(
              -pairs_gn$n_shared[
                match(
                  summary_int$module_id_int[int_rows],
                  pairs_gn$module_id_int
                )
              ],
              -summary_int$n_nodes[int_rows]
            )
          ]
          letters_here <- make_letters(length(stable_order))
          for (k in seq_along(stable_order)) {
            summary_int$local_label[stable_order[k]] <-
              paste0("MI", gn, letters_here[k])
          }
        }
      }
    }
  }
  
  # Assign truly new MI numbers to anything still unlabeled
  summary_int <- assign_new_numbers(
    summary_int,
    prefix    = "MI",
    start_num = last_num_after_gen
  )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 10. Final summaries with formatted labels
  # ─────────────────────────────────────────────────────────────────────────────
  
  summary_fs <- summary_fs %>%
    dplyr::mutate(
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  summary_gen <- summary_gen %>%
    dplyr::mutate(
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  summary_int <- summary_int %>%
    dplyr::mutate(
      module_new_label = paste0(local_label, " (n=", n_nodes, ")")
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 11. Attach labels back to node tables
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes_gen_out <- net_generalist$nodes %>%
    dplyr::left_join(modules_gen, by = "id") %>%
    dplyr::left_join(
      summary_gen %>%
        dplyr::select(module_id_gen, local_label, module_new_label),
      by = "module_id_gen"
    )
  
  nodes_int_out <- net_intermediate$nodes %>%
    dplyr::left_join(modules_int, by = "id") %>%
    dplyr::left_join(
      summary_int %>%
        dplyr::select(module_id_int, local_label, module_new_label),
      by = "module_id_int"
    )
  
  # ─────────────────────────────────────────────────────────────────────────────
  # 12. Return
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    fam_spec = list(
      nodes_labeled = nodes_fs_out,
      label_summary = summary_fs
    ),
    generalist = list(
      nodes_labeled = nodes_gen_out,
      label_summary = summary_gen
    ),
    intermediate = list(
      nodes_labeled = nodes_int_out,
      label_summary = summary_int
    )
  )
}


#' Generate orthology and RRI module boxplots for a labeled network
#'
#' Takes a single labeled network (one element from the output of
#' \code{assign_module_labels_tracheophyta}) and produces two publication-ready boxplots:
#'
#' \enumerate{
#'   \item \strong{Orthology plot}: distribution of
#'     \code{prop_gene_with_crossfam_ortholog} per module, all nodes included.
#'   \item \strong{RRI plot}: distribution of \code{median_rri_genes} per
#'     module, restricted to nodes above the per-module 75th percentile.
#' }
#'
#' Both plots share the same module order on the Y axis (descending median
#' orthology, ties broken by descending node count), ensuring visual
#' consistency when panels are assembled side by side.
#'
#' @param net_labeled A named list with at least a \code{nodes_labeled}
#'   element — a dataframe as returned by \code{assign_module_labels_tracheophyta} for one
#'   network. Must contain columns \code{local_label},
#'   \code{prop_gene_with_crossfam_ortholog}, and \code{median_rri_genes}.
#' @param pal_orth A color palette function (e.g. from
#'   \code{colorRampPalette}) used to color modules by their median orthology.
#'   Should match the palette used across all networks for visual consistency.
#'   Default uses a blue–grey–red gradient.
#' @param pal_rri A color palette function used to color modules by their
#'   per-module 75th percentile RRI. Default uses a warm sequential gradient.
#' @param n_cols Integer. Number of gradient steps in both palettes.
#'   Default \code{100}.
#' @param darken_amount Numeric. Amount by which to darken fill colors to
#'   produce box border colors. Default \code{0.4}.
#' @param min_n_boxplot Integer. Minimum number of nodes (or filtered nodes
#'   for RRI) required to draw the boxplot layer. Groups below this threshold
#'   show only the median line and jittered points. Default \code{5}.
#' @param point_size Numeric. Size of jittered points. Default \code{2.2}.
#' @param point_stroke Numeric. Stroke width of jittered points. Default
#'   \code{0.4}.
#' @param box_linewidth Numeric. Linewidth of boxplot borders. Default
#'   \code{0.5}.
#' @param median_linewidth Numeric. Linewidth of the median line. Default
#'   \code{0.5}.
#' @param title_orth Character. Title for the orthology plot. Default
#'   \code{"Orthology per Module"}.
#' @param title_rri Character. Title for the RRI plot. Default
#'   \code{"RRI per Module (top 25%)"}.
#'
#' @details
#' The function proceeds through the following steps:
#'
#' \strong{Step 1.} Computes per-module summary statistics (median orthology,
#' node count) and derives the module display order: descending median
#' orthology, ties broken by descending node count, then by label
#' alphabetically as a final stable tiebreaker.
#'
#' \strong{Step 2.} Maps per-module median orthology values to fill and border
#' colors using \code{pal_orth}, and maps per-module 75th-percentile RRI
#' values to fill and border colors using \code{pal_rri}.
#'
#' \strong{Step 3.} Builds the orthology boxplot with three layers: jittered
#' points, a median line via \code{stat_summary}, and a conditional boxplot
#' for modules meeting \code{min_n_boxplot}.
#'
#' \strong{Step 4.} Filters nodes to the per-module top 25% by
#' \code{median_rri_genes} and builds the RRI boxplot with the same three-
#' layer structure, preserving the module order established in Step 1.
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
#' # result <- assign_module_labels(
#' #   net_fam_spec     = net_famSpec_dfs,
#' #   net_generalist   = net_generalist_dfs,
#' #   net_intermediate = net_intermediate_dfs
#' # )
#' #
#' # plots_fam  <- plot_module_boxplots(result$fam_spec)
#' # plots_gen  <- plot_module_boxplots(result$generalist)
#' # plots_int  <- plot_module_boxplots(result$intermediate)
#' #
#' # plots_fam$plot_orth
#' # plots_fam$plot_rri

plot_module_boxplots <- function(net_labeled,
                                 min_rri_threshold = 1,
                                 pal_orth         = colorRampPalette(c("#4A6FA5", "#dcdcdc", "#c24a3a")),
                                 pal_rri          = colorRampPalette(c("#f5edd9", "#e0d1b4", "#9e7c3f")),
                                 n_cols           = 100,
                                 darken_amount    = 0.4,
                                 min_n_boxplot    = 5,
                                 point_size       = 2.2,
                                 point_stroke     = 0.4,
                                 box_linewidth    = 0.5,
                                 median_linewidth = 0.5,
                                 title_orth       = "Orthology per Module",
                                 title_rri        = "RRI per Module (top 25%)") {
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Input validation
  # ─────────────────────────────────────────────────────────────────────────────
  
  nodes <- net_labeled$nodes_labeled
  
  required_cols <- c("local_label", "prop_gene_with_crossfam_ortholog", "median_rri_genes")
  missing_cols  <- setdiff(required_cols, names(nodes))
  if (length(missing_cols) > 0) {
    stop("nodes_labeled is missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 1. Compute per-module summaries and define shared module order
  # ─────────────────────────────────────────────────────────────────────────────
  
  module_summary <- nodes %>%
    dplyr::group_by(local_label) %>%
    dplyr::summarise(
      n_nodes       = dplyr::n(),
      median_orth   = median(prop_gene_with_crossfam_ortholog, na.rm = TRUE),
      q75_rri       = as.numeric(quantile(median_rri_genes, 0.75, na.rm = TRUE, type = 7)),
      .groups       = "drop"
    ) %>%
    # Module order: descending median orthology, then descending n_nodes,
    # then alphabetical label as stable tiebreaker
    dplyr::arrange(dplyr::desc(median_orth), dplyr::desc(n_nodes), local_label)
  
  # Factor levels: first in arrange = top of the flipped Y axis
  module_levels <- module_summary$local_label
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 2. Map module statistics to fill and border colors
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Orthology colors: median_orth mapped to pal_orth
  module_summary <- module_summary %>%
    dplyr::mutate(
      pal_idx_orth   = pmax(1L, pmin(n_cols, round(median_orth * (n_cols - 1)) + 1L)),
      fill_orth      = pal_orth(n_cols)[pal_idx_orth],
      border_orth    = colorspace::darken(fill_orth, amount = darken_amount)
    )
  
  # RRI colors: q75_rri scaled to [0, 1] across modules, then mapped to pal_rri
  rng_rri <- range(module_summary$q75_rri, na.rm = TRUE)
  module_summary <- module_summary %>%
    dplyr::mutate(
      q75_scaled     = if (diff(rng_rri) == 0) 0.5
      else (q75_rri - rng_rri[1]) / diff(rng_rri),
      pal_idx_rri    = pmax(1L, pmin(n_cols, floor(q75_scaled * (n_cols - 1)) + 1L)),
      fill_rri       = pal_rri(n_cols)[pal_idx_rri],
      border_rri     = colorspace::darken(fill_rri, amount = darken_amount)
    )
  
  # Named color vectors for ggplot scale_*_manual
  fill_orth_map   <- with(module_summary, setNames(fill_orth,   local_label))
  border_orth_map <- with(module_summary, setNames(border_orth, local_label))
  fill_rri_map    <- with(module_summary, setNames(fill_rri,    local_label))
  border_rri_map  <- with(module_summary, setNames(border_rri,  local_label))
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Shared theme (style consistency across both plots)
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
  
  # Apply module factor order and attach n_nodes for conditional boxplot layer
  df_orth <- nodes %>%
    dplyr::left_join(
      module_summary %>% dplyr::select(local_label, n_nodes),
      by = "local_label"
    ) %>%
    dplyr::mutate(
      local_label = factor(local_label, levels = rev(module_levels))
    )
  
  plot_orth <- ggplot2::ggplot(
    df_orth,
    ggplot2::aes(
      x     = local_label,
      y     = prop_gene_with_crossfam_ortholog,
      fill  = local_label,
      color = local_label
    )
  ) +
    
    # LAYER 1: Jittered points (background)
    ggplot2::geom_jitter(
      shape  = 21,
      size   = point_size,
      stroke = point_stroke,
      alpha  = 0.6,
      width  = 0.25,
      color  = "white"
    ) +
    
    # LAYER 2: Median line (all modules, including singletons)
    ggplot2::stat_summary(
      fun  = median,
      geom = "errorbar",
      ggplot2::aes(ymin = ggplot2::after_stat(y), ymax = ggplot2::after_stat(y)),
      width     = 0.5,
      linewidth = median_linewidth
    ) +
    
    # LAYER 3: Boxplot (only modules with n >= min_n_boxplot)
    ggplot2::geom_boxplot(
      data          = dplyr::filter(df_orth, n_nodes >= min_n_boxplot),
      width         = 0.5,
      alpha         = 0.8,
      linewidth     = box_linewidth,
      median.linewidth = median_linewidth,
      outlier.shape = NA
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
      y     = "Prop. genes with cross-family ortholog"
    ) +
    ggplot2::coord_flip(ylim = c(0, 1)) +
    theme_module
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 4. RRI boxplot (per-module top 25% filter)
  # ─────────────────────────────────────────────────────────────────────────────
  
  # Filter to per-module q75 and count remaining points per module
  df_rri <- nodes %>%
    dplyr::left_join(
      module_summary %>% dplyr::select(local_label, q75_rri),
      by = "local_label"
    ) %>%
    dplyr::filter(!is.na(median_rri_genes), is.finite(median_rri_genes)) %>%
    dplyr::group_by(local_label) %>%
    dplyr::filter(median_rri_genes >= q75_rri | median_rri_genes >= min_rri_threshold) %>%
    dplyr::mutate(n_rri_subset = dplyr::n()) %>%
    dplyr::ungroup() %>%
    # Preserve the same module order as the orthology plot
    dplyr::mutate(local_label = factor(local_label, levels = rev(module_levels)))
  
  plot_rri <- ggplot2::ggplot(
    df_rri,
    ggplot2::aes(
      x     = local_label,
      y     = median_rri_genes,
      fill  = local_label,
      color = local_label
    )
  ) +
    
    # LAYER 1: Jittered points (background)
    ggplot2::geom_jitter(
      shape  = 21,
      size   = point_size,
      stroke = point_stroke,
      alpha  = 0.5,
      width  = 0.2,
      color  = "white"
    ) +
    
    # LAYER 2: Median line (all modules)
    ggplot2::stat_summary(
      fun  = median,
      geom = "errorbar",
      ggplot2::aes(ymin = ggplot2::after_stat(y), ymax = ggplot2::after_stat(y)),
      width     = 0.5,
      linewidth = median_linewidth
    ) +
    
    # LAYER 3: Boxplot (only modules with enough points after q75 filter)
    ggplot2::geom_boxplot(
      data          = dplyr::filter(df_rri, n_rri_subset >= min_n_boxplot),
      width         = 0.5,
      alpha         = 0.8,
      linewidth     = box_linewidth,
      median.linewidth = median_linewidth,
      outlier.shape = NA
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
      title    = title_rri,
      x        = "Module",
      y        = "RRI"
    ) +
    ggplot2::coord_flip(ylim = c(0, 1)) +
    theme_module
  
  # ─────────────────────────────────────────────────────────────────────────────
  # Step 5. Return both plots
  # ─────────────────────────────────────────────────────────────────────────────
  
  list(
    tables = list(
      df_orth = df_orth,
      df_rri  = df_rri
    ),
    plots = list(
      plot_orth = plot_orth,
      plot_rri  = plot_rri
    )
  )
}
