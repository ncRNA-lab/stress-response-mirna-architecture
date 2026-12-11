# Marchantia polymorpha InterProScan output files

This directory contains the InterProScan protein domain annotation results generated for predicted targets of lineage-specific miRNAs in *Marchantia polymorpha*. One tab-separated file is expected for this species.

InterProScan annotations of the complete reference proteome are stored separately under `03-Input/07-Supporting_analyses/02-InterProScan_complete_proteomes/`.

Expected file name:

```text
Marchantia_polymorpha_interproscan_results.tsv
```

Example table format:

```text
Mp6g04140.1.cds	65f082a20906005569bc97ba4f0cf6d0	527	FunFam	G3DSA:3.65.10.10:FF:000009	3-phosphoshikimate 1-carboxyvinyltransferase	321	525	3.0E-114	T	21-11-2025	-	-
Mp6g04140.1.cds	65f082a20906005569bc97ba4f0cf6d0	527	SUPERFAMILY	SSF55205	EPT/RTPC-like	91	523	2.62E-125	T	21-11-2025	IPR013792	RNA 3'-terminal phosphate cyclase/enolpyruvate transferase, alpha/beta	GO:0003824(InterPro)	Reactome:R-BTA-5689880|Reactome:R-BTA-6791226|...
Mp6g04140.1.cds	65f082a20906005569bc97ba4f0cf6d0	527	Gene3D	G3DSA:3.65.10.10	Enolpyruvate transferase domain	320	526	1.1E-73	T	21-11-2025	IPR036968	Enolpyruvate transferase domain superfamily	GO:0016765(InterPro)	Reactome:R-MTU-964903
Mp6g04140.1.cds	65f082a20906005569bc97ba4f0cf6d0	527	Pfam	PF00275	EPSP synthase (3-phosphoshikimate 1-carboxyvinyltransferase)	95	520	0.0	T	21-11-2025	IPR001986	Enolpyruvate transferase domain	GO:0016765(InterPro)	Reactome:R-MTU-964903
```