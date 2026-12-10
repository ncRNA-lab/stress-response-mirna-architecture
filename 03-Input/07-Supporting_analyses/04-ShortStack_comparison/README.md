# Shared miRNA annotations between miRdeX-nf and ShortStack

This directory contains the table of mature miRNA sequences shared between the miRdeX-nf-based approach and ShortStack, used in supporting analyses that compare annotations from the two approaches.

Expected file:

```text
04-ShortStack_comparison/
└── shared_miRNA_sequences.tsv
```

The TSV file contains the shared mature miRNA sequence annotations used to select or evaluate the overlapping miRNA set. It is an **input for the supporting analysis** and is distinct from the reference miRNA FASTA databases included under `03-Input/01-Additional_data/02-Databases/`.