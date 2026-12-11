# Angiosperm cDNA sequence files

This directory contains the species-specific cDNA reference sequence datasets obtained from Ensembl Plants for the angiosperm species analyzed in this study. These sequences were used for miRNA target prediction analyses. One FASTA file is expected per species.

The cDNA reference sequences for Bryophyta and Chlorophyta are stored separately in their respective subdirectories under `03-Input/06-Ancestral_species_data/`.

Expected file name format:

```text
Actinidia_chinensis.Red5_PS1_1.69.0.cdna.all.fa
Arabidopsis_thaliana.TAIR10.cdna.all.fa
...
```

Example FASTA format:

```text
>AT5G16970.1 cdna chromosome:TAIR10:5:5575973:5578086:-1 gene:AT5G16970 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:AER description:alkenal reductase [Source:NCBI gene (formerly Entrezgene);Acc:831560]
AGATGACTCTATAAAAGCAGCGGCGTCATCGAGAGAAACCGAAGAAGAAGCAGTAACAAA
TTTGGTGAAGTCACGAGAATCAACGATGACGGCGACGAACAAGCAAGTCATATTGAAAGA
CTACGTGAGTGGTTTCCCTACGGAATCCGATTTCGATTTCACTACCACCACCGTCGAACT
...
```