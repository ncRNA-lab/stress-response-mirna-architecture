# Angiosperm peptide sequence files

This directory contains the species-specific protein sequence datasets (`.pep`) obtained from Ensembl Plants for the angiosperm species analyzed in this study. These sequences were used for orthology inference analyses with OrthoFinder. One FASTA file is expected per species.

The protein reference sequences for Bryophyta and Chlorophyta are stored separately in their respective subdirectories under `03-Input/06-Ancestral_species_data/`.

Expected file name format:

```text
Actinidia_chinensis.Red5_PS1_1.69.0.pep.all.fa
Arabidopsis_thaliana.TAIR10.pep.all.fa
Brassica_napus.AST_PRJEB5043_v1.pep.all.fa
...
```

Example FASTA format:

```text
>AT5G16970.1 pep chromosome:TAIR10:5:5575973:5578086:-1 gene:AT5G16970 transcript:AT5G16970.1 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:AER description:alkenal reductase [Source:NCBI gene (formerly Entrezgene);Acc:831560]
MTATNKQVILKDYVSGFPTESDFDFTTTTVELRVPEGTNSVLVKNLYLSCDPYMRIRMGK
PDPSTAALAQAYTPGQPIQGYGVSRIIESGHPDYKKGDLLWGIVAWEEYSVITPMTHAHF
KIQHTDVPLSYYTGLLGMPGMTAYAGFYEVCSPKEGETVYVSAASGAVGQLVGQLAKMMG
...
```