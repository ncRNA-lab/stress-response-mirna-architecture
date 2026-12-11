# Software and Environment Specifications

## 1. miRdeX-nf Dependencies

**Workflow Engine:** Nextflow (v26.04.0)

**Pipeline:** miRdeX-nf (v1.0.0)

Tools versions:

| Process | Tool | Version |
| :--- | :--- | :--- |
| **ADD_SEQUENCES_BLAST** | `seqkit` | v2.10.0 |
| **ANNOTATE_DEA_RESULTS** | `r-base`<br>`argparse`<br>`ape`<br>`tidyverse` | 4.5.0<br>2.2.5<br>5.8.1<br>2.0.0 |
| **BLAST_BLASTN** | `blast` | 2.16.0+ |
| **BLAST_MAKEBLASTDB** | `blast` | 2.16.0+ |
| **BOWTIE_ALIGN_DB** | `bowtie`<br>`samtools` | 1.3.1<br>1.2 |
| **BOWTIE_BUILD** | `bowtie` | 1.3.1 |
| **BUILD_MIRNA_EVENT_MATRIX** | `python`<br>`pandas`<br>`natsort` | 3.8.20<br>1.4.1<br>8.0.0 |
| **COUNTS_MATRIX_RAW** | `python`<br>`numpy`<br>`pandas` | 3.8.20<br>1.23.1<br>1.4.1 |
| **DIFFEXPANALYSIS** | `r-base`<br>`argparse`<br>`dendextend`<br>`DESeq2`<br>`ff`<br>`htmltools`<br>`plotly`<br>`RColorBrewer`<br>`readr`<br>`SARTools`<br>`stringr`<br>`tibble`<br>`tidyverse`<br>`ggthemes`<br>`DEGreport`<br>`paletteer`<br>`gtools` | 4.4.2<br>2.2.5<br>1.19.0<br>1.46.0<br>4.5.2<br>0.5.8.1<br>4.10.4<br>1.1.3<br>2.1.5<br>1.8.1<br>1.5.1<br>3.2.1<br>2.0.0<br>5.1.0<br>1.42.0<br>1.6.0<br>3.9.5 |
| **FASTP** | `fastp` | 0.23.4 |
| **ISOMIRS_MIRNA_CLASSIFICATION** | `python`<br>`pandas`<br>`biopython` | 3.8.2<br>1.4.1<br>1.8 |
| **LIBRARIES_VALIDATION** | `python`<br>`numpy`<br>`pandas` | 3.8.20<br>1.23.1<br>1.4.1 |
| **SEQKIT_FQ2FA** | `seqkit` | 2.10.0 |
| **SEQKIT_RMDUP** | `seqkit` | v2.10.0 |

---

## 2. Downstream Analysis Environment

**R version:** R version 4.4.1 (2024-06-14)

**Platform:** `aarch64-apple-darwin20`

Packages versions:

| Package | Version |
| :--- | :--- |
| `AnnotationDbi` | v1.68.0 |
| `Biostrings` | v2.74.1 |
| `car` | v3.1.3 |
| `circlize` | v0.4.16 |
| `Ckmeans.1d.dp` | v4.3.5 |
| `clusterProfiler` | v4.16.6 |
| `colorspace` | v2.1.2 |
| `ComplexHeatmap` | v2.22.0 |
| `ComplexUpset` | v1.3.6 |
| `data.table` | v1.18.2.1 |
| `dplyr` | v1.2.0 |
| `dynamicTreeCut` | v1.63.1 |
| `effectsize` | v1.0.1 |
| `fmsb` | v0.7.6 |
| `ggplot2` | v4.0.2 |
| `ggpubr` | v0.6.2 |
| `ggrepel` | v0.9.6 |
| `ggthemes` | v5.2.0 |
| `glue` | v1.8.0 |
| `GOSemSim` | v2.32.0 |
| `here` | v1.0.2 |
| `igraph` | v2.1.1 |
| `knitr` | v1.51 |
| `patchwork` | v1.3.2 |
| `purrr` | v1.2.1 |
| `readr` | v2.1.6 |
| `rlang` | v1.1.7 |
| `rstatix` | v0.7.3 |
| `scales` | v1.4.0 |
| `stringr` | v1.6.0 |
| `tibble` | v3.3.1 |
| `tidyr` | v1.3.2 |
| `tidyverse` | v2.0.0 |
| `visNetwork` | v2.1.4 |
| `vroom` | v1.6.7 |
| `waffle` | v1.0.2 |
| `writexl` | v1.5.4 |