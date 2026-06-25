# A comparative resource reveals evolutionary layering of stress-responsive microRNA networks in green plants

This repository contains the code associated with the manuscript **“A comparative resource reveals evolutionary layering of stress-responsive microRNA networks in green plants”**. Created to ensure transparency and reproducibility, this repository provides the scripts, required input file descriptions, and step-by-step guides necessary to replicate the analytical workflow followed in our study.

## Repository Structure

The contents of this repository are organized into three main directories:

- **`01-Docs/`** – Technical documentation, pipeline parameters, software versions, and execution guides.
- **`02-Scripts/`** – R Markdown scripts and core functions implementing the analytical framework.
- **`03-Input/`** – Input files required to reproduce the analyses. For large files not hosted here, subdirectories contain `README.md` files describing the expected content and file format.

## Workflow Stages

The analytical workflow followed in this study consisted of two main stages:

1. **Identification of Stress-Responsive miRNAs:** Trimming, alignment, differential expression analysis, and miRNA annotation under stress conditions. This core stage was managed via the [miRdeX-nf](https://github.com/antoglz/miRdeX-nf) pipeline.
2. **Global Analysis of miRNA-Mediated Stress Responses:** Downstream analysis across multiple species and stress types to identify global and specific regulatory patterns in miRNA-mediated stress responses across Viridiplantae.

Detailed information regarding script execution order, pipeline commands, and external inputs is available in the [**Analysis Workflow Guide**](./01-Docs/02-Analysis_workflow.md), while the specific software, tool, and package versions utilized across both stages are documented in [**Software Versions**](./01-Docs/01-Software_versions.md).

## Citation & License

- **License:** [MIT](LICENSE)
- **Citation:** If you use this code, please cite:
  > *Authors. (2026). Title. Journal Name.* [DOI link]