# A comparative resource reveals evolutionary layering of stress-responsive microRNA networks in green plants

This repository contains the code and documentation associated with the manuscript **"A comparative resource reveals evolutionary layering of stress-responsive microRNA networks in green plants"**. Created to ensure transparency and reproducibility, this repository provides the scripts, input file descriptions, and documentation required to understand and reproduce the analytical workflow followed in our study.

## Repository Structure

The contents of this repository are organized into three main directories:

- **`01-Docs/`** – Technical documentation, pipeline parameters, software versions, and execution guides.
- **`02-Scripts/`** – R Markdown scripts and core functions implementing the analytical framework.
- **`03-Input/`** – Input files required for the analyses. For large datasets not included in this repository, corresponding subdirectories contain `README.md` files describing their expected contents, file formats, and directory structure.

## Input Data Availability and Organization

Due to storage limitations, selected large input datasets and outputs from external bioinformatic tools are not included in this repository. The complete research resource, including input datasets, computational outputs, and publication-associated data, is available in [Zenodo](ZENODO_DOI_LINK).

Before executing the analytical workflow, users must obtain the required input files and place them in their corresponding locations within the `03-Input/` directory, following the standardized repository structure. The `README.md` files provided within each subdirectory describe the expected contents, file formats, and filenames.

The `samplesheet.csv` file provides the SRA run accessions used in this study. The corresponding experimental metadata files are not included and should be reconstructed using information from the original SRA records and prepared according to the requirements described in the miRdeX-nf documentation.

## Workflow Stages

The analytical workflow followed in this study consisted of two main stages:

1. **Identification of Stress-Responsive miRNAs:** Trimming, alignment, differential expression analysis, and miRNA annotation under stress conditions. This core stage was managed using the [miRdeX-nf](https://github.com/antoglz/miRdeX-nf) (version 1.0.0; [Zenodo DOI](https://doi.org/10.5281/zenodo.25083733)) pipeline.

2. **Global Analysis of miRNA-Mediated Stress Responses:** Downstream analyses across multiple species and stress types to identify global and specific regulatory patterns in miRNA-mediated stress responses across Viridiplantae.

Detailed information regarding script execution order, pipeline commands, and external inputs is available in the [Analysis Workflow Guide](./01-Docs/02-Analysis_workflow.md), while the specific software, tool, and package versions utilized across both stages are documented in [Software Versions](./01-Docs/01-Software_versions.md).

## Citation & License

- **License:** The original code provided in this repository is distributed under the [MIT License](./LICENSE.txt).
- **Citation:** If you use the code provided in this repository, please cite the associated manuscript.

  > TODO