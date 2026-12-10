# TarDB miRNA–target interaction files

This directory contains species-specific miRNA–target interaction files obtained from **TarDB**, used to compare psRNATarget predictions with publicly available degradome-supported interactions. Each species is represented by a `.deg` file.

Expected file names:

```text
03-TarDB/
├── Arabidopsis_thaliana.deg
├── Glycine_max.deg
├── ...
└── Zea_mays.deg
```

Example file format (excerpt from `Arabidopsis_thaliana.deg`):

```text
miRNA_ID	Target_ID	Allen_Score	P_Val
============================================================
ath-miR156d-5p	AT1G53160.1	0	0.00937
tar 5' CUGCUCUCUCUCUUCUGUCA 3'
       x|||||x|||||||||||||
miR 3' CACGAGUGAGAGAAGACAGU 5'
============================================================
ath-miR156d-5p	AT1G69170.1	0	0.00247
tar 5' GUGCUCUCUCUCUUCUGUCA 3'
       ||||||x|||||||||||||
```
