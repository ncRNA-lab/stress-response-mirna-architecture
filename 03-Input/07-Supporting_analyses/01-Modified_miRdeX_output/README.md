# Modified miRdeX-nf output files

This directory contains miRdeX-nf results generated using alternative filtering and differential expression criteria for the supporting analyses. Prior to differential expression analysis, low-abundance sRNAs were filtered out by requiring at least 5 counts in at least 2 samples. Subsequently, sRNAs were considered differentially expressed when they met an absolute log2 fold-change threshold of |log2FC| ≥ 1 and an adjusted P-value (FDR) ≤ 0.05. These results were used to assess the robustness of the miRNA classification relative to the original analysis.

Only the subset of the complete miRdeX-nf output structure required for the supporting analyses is expected here. Detailed information on the pipeline is available in the [miRdeX-nf documentation](https://github.com/antoglz/miRdeX-nf).

Directory structure:

```text
01-Modified_miRdeX_output/
├── 07-Annotation/
│   ├── 02-miRNA_isomiR_annotation/
│   └── 03-DEA_annotation/
│
├── 08-Global_matrices/
│   ├── miRNA_fam_presence_absence_table.tsv
│   ├── miRNA_fam_shrunken_log2fc_table.tsv
│   └── comparisons_ids.tsv
│
└── 09-Workflow_report/
    └── mirdex_summary_[date].tsv
```

Directory description:

- `07-Annotation/`  
  Contains miRNA annotation tables and differential expression annotations for individual stress events under the modified criteria.

- `08-Global_matrices/`  
  Contains global matrices integrating the modified miRdeX-nf results across the analyzed BioProjects, including the presence/absence matrix used in classification stability analyses.

- `09-Workflow_report/`  
  Contains the execution summary produced by miRdeX-nf for the modified analysis.

The `[date]` placeholder represents the date/time suffix of the generated summary file. The modified outputs must be generated separately; they are not interchangeable with the original miRdeX-nf results in `03-Input/02-miRdeX_output/`.
