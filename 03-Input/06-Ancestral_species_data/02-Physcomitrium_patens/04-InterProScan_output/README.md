# Physcomitrium patens InterProScan output files

This directory contains the InterProScan protein domain annotation results generated for predicted targets of lineage-specific miRNAs in *Physcomitrium patens*. One tab-separated file is expected for this species.

InterProScan annotations of the complete reference proteome are stored separately under `03-Input/07-Supporting_analyses/02-InterProScan_complete_proteomes/`.

Expected file name:

```text
Physcomitrium_patens_interproscan_results.tsv
```

Example table format:

```text
Pp3c13_16430V3.2	4a7fdcbab4f58a6d5e7c9f1f5c1baf24	624	Pfam	PF00069	Protein kinase domain	45	312	2.3E-87	T	21-11-2025	IPR000719	Protein kinase domain	GO:0004672(InterPro)|GO:0005524(InterPro)	Reactome:R-HSA-6802949|...
Pp3c13_16430V3.2	4a7fdcbab4f58a6d5e7c9f1f5c1baf24	624	SUPERFAMILY	SSF56112	Protein kinase-like domain	39	318	5.4E-102	T	21-11-2025	IPR011009	Protein kinase-like domain superfamily	GO:0004672(InterPro)	Reactome:R-HSA-6802949|...
Pp3c13_16430V3.2	4a7fdcbab4f58a6d5e7c9f1f5c1baf24	624	CDD	cd00180	STKc_CAMK	52	307	0.0	T	21-11-2025	IPR017441	Protein kinase, ATP binding site	GO:0005524(InterPro)	-
Pp3c13_16430V3.2	4a7fdcbab4f58a6d5e7c9f1f5c1baf24	624	Coils	Coil	Coil	410	442	-	T	21-11-2025	-	-	-	-
```