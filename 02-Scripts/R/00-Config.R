# ─────────────────────────────────────────────────────────────────────────────
# 00-Config.R
# Centralized paths for the miRNA comparative analysis
# ─────────────────────────────────────────────────────────────────────────────

library(yaml)
library(here)

# ─────────────────────────────────────────────────────────────────────────────
# 1) User configuration
# ─────────────────────────────────────────────────────────────────────────────

config <- yaml::read_yaml(here::here("00-Config.yml"))
root_path <- normalizePath(config$root_path, mustWork = FALSE)
iroot_path <- file.path(root_path, config$input_dir)
oroot_path <- file.path(root_path, config$output_dir)

# ─────────────────────────────────────────────────────────────────────────────
# 2) Main input directories
# ─────────────────────────────────────────────────────────────────────────────

additional_data_dir <- file.path(iroot_path, "01-Additional_data")
databases_dir       <- file.path(additional_data_dir, "02-Databases")
metadata_dir        <- file.path(additional_data_dir, "03-Metadata")
species_info_dir    <- file.path(additional_data_dir, "04-Species_and_stresses_information")

mirdex_dir             <- file.path(iroot_path, "02-miRdeX_output")
psrnatarget_dir_path   <- file.path(iroot_path, "03-psRNATarget_output")
orthofinder_dir_path   <- file.path(iroot_path, "04-OrthoFinder_output")
interproscan_group_dir_path <- file.path(iroot_path, "05-InterProScan_output")
ancestral_common_dir   <- file.path(iroot_path, "06-Ancestral_species_data")

# ─────────────────────────────────────────────────────────────────────────────
# 3) Shared metadata and species files
# ─────────────────────────────────────────────────────────────────────────────

projects_metadata_dir_path <- metadata_dir

species_name_path <- file.path(
  species_info_dir,
  "species_id.csv"
)

stresses_name_path <- file.path(
  species_info_dir,
  "stresses_id.csv"
)

cdna_dir_path <- file.path(
  additional_data_dir,
  "05-Species_cDNA"
)

pep_dir_path <- file.path(
  additional_data_dir,
  "06-Species_pep"
)

go_dir_path <- file.path(
  additional_data_dir,
  "07-Species_GO_terms"
)

# ─────────────────────────────────────────────────────────────────────────────
# 4) miRNA database files
# ─────────────────────────────────────────────────────────────────────────────

mirbase_fasta_file <- file.path(
  databases_dir,
  "miRBase",
  "mirbase_mature.fa"
)

pmiren_fasta_file <- file.path(
  databases_dir,
  "PmiREN",
  "pmiren_mature.fa"
)

srnaanno_fasta_file <- file.path(
  databases_dir,
  "sRNAanno",
  "srnaanno_mature.fa"
)

# ─────────────────────────────────────────────────────────────────────────────
# 5) miRdeX output files
# ─────────────────────────────────────────────────────────────────────────────

mirdex_annotation_dir <- file.path(
  mirdex_dir,
  "07-Annotation"
)

anno_gff3_dir <- file.path(
  mirdex_annotation_dir,
  "02-miRNA_isomiR_annotation"
)

dea_anno_dir_path <- file.path(
  mirdex_annotation_dir,
  "03-DEA_annotation"
)

mirdex_global_matrices_dir <- file.path(
  mirdex_dir,
  "08-Global_matrices"
)

pre_abs_table_path <- file.path(
  mirdex_global_matrices_dir,
  "miRNA_fam_presence_absence_table.tsv"
)

log2fc_table_path <- file.path(
  mirdex_global_matrices_dir,
  "miRNA_fam_shrunken_log2fc_table.tsv"
)

ids_path <- file.path(
  mirdex_global_matrices_dir,
  "comparisons_ids.tsv"
)

mirdex_workflow_report_dir <- file.path(
  mirdex_dir,
  "09-Workflow_report"
)

pipeline_summary_files <- list.files(
  mirdex_workflow_report_dir,
  pattern = "^mirdex_summary_.*\\.tsv$",
  full.names = TRUE
)

if(length(pipeline_summary_files) == 0){
  pipeline_summary_path <- file.path(
    mirdex_workflow_report_dir,
    "mirdex_summary_[date].tsv"
  )
} else {
  pipeline_summary_path <- pipeline_summary_files[1]
}

# ─────────────────────────────────────────────────────────────────────────────
# 6) InterProScan grouped input files
# ─────────────────────────────────────────────────────────────────────────────

interproscan_tsv_Generalist_path <- file.path(
  interproscan_group_dir_path,
  "targets_multifamily_Generalist.tsv"
)

interproscan_tsv_Intermediate_path <- file.path(
  interproscan_group_dir_path,
  "targets_multifamily_Intermediate.tsv"
)

interproscan_tsv_famSpec_path <- file.path(
  interproscan_group_dir_path,
  "targets_multifamily_famSpec.tsv"
)

# ─────────────────────────────────────────────────────────────────────────────
# 7) Main output directories
# ─────────────────────────────────────────────────────────────────────────────

checkpoint_root_dir <- file.path(oroot_path, "00-Checkpoint_data")

odir_summary    <- file.path(oroot_path, "01-Summary")
odir_expression <- file.path(oroot_path, "02-Expression_plots")
paper_out_dir   <- file.path(oroot_path, "05-Paper_dataframes")

# ─────────────────────────────────────────────────────────────────────────────
# 8) Checkpoint directories
# ─────────────────────────────────────────────────────────────────────────────

checkpoint_data_overview_dir <- file.path(
  checkpoint_root_dir,
  "01-Data_overview"
)

checkpoint_classification_dir <- file.path(
  checkpoint_root_dir,
  "02-miRNA_classification"
)

checkpoint_orthology_dir <- file.path(
  checkpoint_root_dir,
  "03-miRNA_targets_orthology"
)

checkpoint_protein_domains_dir <- file.path(
  checkpoint_root_dir,
  "04-miRNA_targets_protein_domains"
)

checkpoint_tracheophyta_networks_dir <- file.path(
  checkpoint_root_dir,
  "05-Tracheophyta_networks"
)

checkpoint_ancestral_networks_dir <- file.path(
  checkpoint_root_dir,
  "06-Bryophyta_and_Chlorophyta_networks"
)

idir_checkpoints_do        <- checkpoint_data_overview_dir
idir_checkpoints_class     <- checkpoint_classification_dir
idir_checkpoints_ortho     <- checkpoint_orthology_dir
idir_checkpoints_orth      <- checkpoint_orthology_dir
idir_checkpoints_trach_net <- checkpoint_tracheophyta_networks_dir

infor_table_summary_path <- file.path(
  checkpoint_data_overview_dir,
  "info_table_summary.rds"
)

# ─────────────────────────────────────────────────────────────────────────────
# 9) miRNA group analysis output directories
# ─────────────────────────────────────────────────────────────────────────────

mirna_groups_analysis_dir <- file.path(
  oroot_path,
  "03-miRNA_groups_analysis"
)

odir_group_class <- file.path(
  mirna_groups_analysis_dir,
  "01-Classification"
)

odir_group_func <- file.path(
  mirna_groups_analysis_dir,
  "02-Groups_functions"
)

odir_group_acc <- file.path(
  mirna_groups_analysis_dir,
  "03-Groups_accumulation"
)

odir_group_upset <- file.path(
  mirna_groups_analysis_dir,
  "04-Groups_upset"
)

odir_group_dist <- file.path(
  mirna_groups_analysis_dir,
  "05-Groups_families_distribution"
)

# ─────────────────────────────────────────────────────────────────────────────
# 10) Family-specific miRNA target orthology output directories
# ─────────────────────────────────────────────────────────────────────────────

fs_mirna_analysis_dir <- file.path(
  oroot_path,
  "04-Family_specific_miRNA_analysis"
)

odir_famspec_orth_transcript <- file.path(
  fs_mirna_analysis_dir,
  "01-Orthology",
  "01-Transcript_level"
)

odir_famspec_orth_gene <- file.path(
  fs_mirna_analysis_dir,
  "01-Orthology",
  "02-Gene_level"
)

# ─────────────────────────────────────────────────────────────────────────────
# 11) Protein domain analysis output directories
# ─────────────────────────────────────────────────────────────────────────────

protein_domains_analysis_dir <- file.path(
  oroot_path,
  "04-Protein_domains-Orthology"
)

odir_famspec_dom_path <- file.path(
  protein_domains_analysis_dir,
  "02-Protein_domains"
)

common_for_is <- file.path(
  odir_famspec_dom_path,
  "00-InterProScan_input"
)

fasta_for_interproscan_Generalist_path <- file.path(
  common_for_is,
  "01-All_miRNAs",
  "targets_multifamily_Generalist.fa"
)

interproscan_keymap_Generalist_path <- file.path(
  common_for_is,
  "01-All_miRNAs",
  "targets_keymap_Generalist.tsv"
)

for_interproscan_in_csv_Generalist_path <- file.path(
  common_for_is,
  "01-All_miRNAs",
  "targets_multifamily_Generalist.csv"
)

fasta_for_interproscan_Intermediate_path <- file.path(
  common_for_is,
  "01-All_miRNAs",
  "targets_multifamily_Intermediate.fa"
)

interproscan_keymap_Intermediate_path <- file.path(
  common_for_is,
  "01-All_miRNAs",
  "targets_keymap_Intermediate.tsv"
)

for_interproscan_in_csv_Intermediate_path <- file.path(
  common_for_is,
  "01-All_miRNAs",
  "targets_multifamily_Intermediate.csv"
)

fasta_for_interproscan_famSpec_path <- file.path(
  common_for_is,
  "02-Family_specific_miRNAs",
  "targets_multifamily_famSpec.fa"
)

interproscan_keymap_famSpec_path <- file.path(
  common_for_is,
  "02-Family_specific_miRNAs",
  "targets_keymap_famSpec.tsv"
)

for_interproscan_in_csv_famSpec_path <- file.path(
  common_for_is,
  "02-Family_specific_miRNAs",
  "targets_multifamily_famSpec.csv"
)

# ─────────────────────────────────────────────────────────────────────────────
# 12) Tracheophyta network output directories
# ─────────────────────────────────────────────────────────────────────────────

trach_network_analysis_dir <- file.path(
  oroot_path,
  "05-Networks",
  "01-Tracheophyta"
)

odir_cytoscape <- file.path(
  trach_network_analysis_dir,
  "00-Cytoscape_input_dataframes"
)

odir_networks <- file.path(
  trach_network_analysis_dir,
  "01-Networks"
)

odir_ED_networks <- file.path(
  trach_network_analysis_dir,
  "02-Enriched_domains_networks"
)

odir_plots <- file.path(
  trach_network_analysis_dir,
  "03-Networks_associated_plots"
)

# ─────────────────────────────────────────────────────────────────────────────
# 13) Bryophyta, Chlorophyta and integrated network input directories
# ─────────────────────────────────────────────────────────────────────────────

marchantia_dir_path <- file.path(
  ancestral_common_dir,
  "01-Marchantia_polymorpha"
)

physcomitrium_dir_path <- file.path(
  ancestral_common_dir,
  "02-Physcomitrium_patens"
)

chlamydomonas_dir_path <- file.path(
  ancestral_common_dir,
  "03-Chlamydomonas_reinhardtii"
)

marchantia_cdna_path <- file.path(
  marchantia_dir_path,
  "01-Species_cDNA"
)

physcomitrium_cdna_path <- file.path(
  physcomitrium_dir_path,
  "01-Species_cDNA"
)

chlamydomonas_cdna_path <- file.path(
  chlamydomonas_dir_path,
  "01-Species_cDNA"
)

marchantia_pep_path <- file.path(
  marchantia_dir_path,
  "02-Species_pep"
)

physcomitrium_pep_path <- file.path(
  physcomitrium_dir_path,
  "02-Species_pep"
)

chlamydomonas_pep_path <- file.path(
  chlamydomonas_dir_path,
  "02-Species_pep"
)

marchantia_psrnatarget_path <- file.path(
  marchantia_dir_path,
  "03-psRNATarget_output",
  "Marchantia_polymorpha_psrnatarget_results.tsv"
)

physcomitrium_psrnatarget_path <- file.path(
  physcomitrium_dir_path,
  "03-psRNATarget_output",
  "Physcomitrium_patens_psrnatarget_results.tsv"
)

chlamydomonas_psrnatarget_path <- file.path(
  chlamydomonas_dir_path,
  "03-psRNATarget_output",
  "Chlamydomonas_reinhardtii_psrnatarget_results.tsv"
)

marchantia_interproscan_path <- file.path(
  marchantia_dir_path,
  "04-InterProScan_output",
  "Marchantia_polymorpha_interproscan_results.tsv"
)

physcomitrium_interproscan_path <- file.path(
  physcomitrium_dir_path,
  "04-InterProScan_output",
  "Physcomitrium_patens_interproscan_results.tsv"
)

chlamydomonas_interproscan_path <- file.path(
  chlamydomonas_dir_path,
  "04-InterProScan_output",
  "Chlamydomonas_reinhardtii_interproscan_results.tsv"
)

orthofinder_all_ancestral_dir_path <- file.path(
  ancestral_common_dir,
  "04-OrthoFinder_all_with_ancestral"
)

# ─────────────────────────────────────────────────────────────────────────────
# 14) Bryophyta, Chlorophyta and integrated network output directories
# ─────────────────────────────────────────────────────────────────────────────

Bryophyta_network_analysis_dir <- file.path(
  oroot_path,
  "05-Networks",
  "02-Bryophyta"
)

Chlamydomonas_network_analysis_dir <- file.path(
  oroot_path,
  "05-Networks",
  "03-Chlorophyta"
)

Integrated_network_analysis_dir <- file.path(
  oroot_path,
  "05-Networks",
  "04-Network_integration"
)

odir_cytoscape_bryo <- file.path(
  Bryophyta_network_analysis_dir,
  "00-Cytoscape_input_dataframes"
)

odir_seqs_bryo <- file.path(
  Bryophyta_network_analysis_dir,
  "00-miRNA_conserved_seqs"
)

odir_networks_bryo <- file.path(
  Bryophyta_network_analysis_dir,
  "01-Networks"
)

odir_plots_bryo <- file.path(
  Bryophyta_network_analysis_dir,
  "02-Networks_associated_plots"
)

odir_cytoscape_chlam <- file.path(
  Chlamydomonas_network_analysis_dir,
  "00-Cytoscape_input_dataframes"
)

odir_seqs_chlam <- file.path(
  Chlamydomonas_network_analysis_dir,
  "00-miRNA_seqs"
)

odir_networks_chlam <- file.path(
  Chlamydomonas_network_analysis_dir,
  "01-Networks"
)

odir_plots_chlam <- file.path(
  Chlamydomonas_network_analysis_dir,
  "02-Networks_associated_plots"
)

odir_networks_integrated <- file.path(
  Integrated_network_analysis_dir,
  "01-Networks"
)

odir_plots_integrated <- file.path(
  Integrated_network_analysis_dir,
  "02-Networks_associated_plots"
)

# ─────────────────────────────────────────────────────────────────────────────
# 15) Validate required input files and directories
# ─────────────────────────────────────────────────────────────────────────────

required_files <- c(
  species_name_path,
  stresses_name_path,
  pipeline_summary_path,
  mirbase_fasta_file,
  pmiren_fasta_file,
  srnaanno_fasta_file,
  pre_abs_table_path,
  log2fc_table_path,
  ids_path,
  interproscan_tsv_Generalist_path,
  interproscan_tsv_Intermediate_path,
  interproscan_tsv_famSpec_path,
  marchantia_psrnatarget_path,
  physcomitrium_psrnatarget_path,
  chlamydomonas_psrnatarget_path,
  marchantia_interproscan_path,
  physcomitrium_interproscan_path,
  chlamydomonas_interproscan_path
)

required_directories <- c(
  additional_data_dir,
  databases_dir,
  metadata_dir,
  species_info_dir,
  cdna_dir_path,
  pep_dir_path,
  go_dir_path,
  mirdex_dir,
  psrnatarget_dir_path,
  orthofinder_dir_path,
  interproscan_group_dir_path,
  ancestral_common_dir,
  mirdex_annotation_dir,
  anno_gff3_dir,
  dea_anno_dir_path,
  mirdex_global_matrices_dir,
  mirdex_workflow_report_dir,
  marchantia_dir_path,
  physcomitrium_dir_path,
  chlamydomonas_dir_path,
  marchantia_cdna_path,
  physcomitrium_cdna_path,
  chlamydomonas_cdna_path,
  marchantia_pep_path,
  physcomitrium_pep_path,
  chlamydomonas_pep_path,
  orthofinder_all_ancestral_dir_path
)

missing_files <- required_files[!file.exists(required_files)]
missing_directories <- required_directories[!dir.exists(required_directories)]

if(length(missing_files) > 0 || length(missing_directories) > 0){
  
  error_message <- c()
  
  if(length(missing_files) > 0){
    error_message <- c(
      error_message,
      "Missing required files:",
      paste0("  - ", missing_files),
      ""
    )
  }
  
  if(length(missing_directories) > 0){
    error_message <- c(
      error_message,
      "Missing required directories:",
      paste0("  - ", missing_directories)
    )
  }
  
  stop(
    paste(error_message, collapse = "\n"),
    call. = FALSE
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# 16) Create output directories
# ─────────────────────────────────────────────────────────────────────────────

output_dirs <- c(
  odir_summary,
  odir_expression,
  paper_out_dir,
  checkpoint_data_overview_dir,
  checkpoint_classification_dir,
  checkpoint_orthology_dir,
  checkpoint_protein_domains_dir,
  checkpoint_tracheophyta_networks_dir,
  checkpoint_ancestral_networks_dir,
  odir_group_class,
  odir_group_func,
  odir_group_acc,
  odir_group_upset,
  odir_group_dist,
  odir_famspec_orth_transcript,
  odir_famspec_orth_gene,
  odir_famspec_dom_path,
  common_for_is,
  dirname(fasta_for_interproscan_Generalist_path),
  dirname(fasta_for_interproscan_Intermediate_path),
  dirname(fasta_for_interproscan_famSpec_path),
  odir_cytoscape,
  odir_networks,
  odir_ED_networks,
  odir_plots,
  odir_cytoscape_bryo,
  odir_seqs_bryo,
  odir_networks_bryo,
  odir_plots_bryo,
  odir_cytoscape_chlam,
  odir_seqs_chlam,
  odir_networks_chlam,
  odir_plots_chlam,
  odir_networks_integrated,
  odir_plots_integrated
)

invisible(lapply(output_dirs, dir.create, recursive = TRUE, showWarnings = FALSE))