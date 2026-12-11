# TarDB miRNA–target interaction files

This directory contains miRNA–target interaction evidence obtained from TarDB and used to validate psRNATarget predictions against publicly available degradome-supported interactions.

The dataset currently includes one species-specific `.deg` file for *Arabidopsis thaliana*.

Expected file name:

```text
Arabidopsis_thaliana.deg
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

The TarDB evidence was used in the supporting analysis to compare predicted miRNA–target interactions from psRNATarget with experimentally supported degradome interactions.