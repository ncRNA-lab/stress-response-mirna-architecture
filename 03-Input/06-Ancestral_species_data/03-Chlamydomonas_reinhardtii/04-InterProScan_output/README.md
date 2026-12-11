# Chlamydomonas reinhardtii InterProScan output files

This directory contains the InterProScan protein domain annotation results generated for predicted targets of lineage-specific miRNAs in *Chlamydomonas reinhardtii*. One tab-separated file is expected for this species.

InterProScan annotations of the complete reference proteome are stored separately under `03-Input/07-Supporting_analyses/02-InterProScan_complete_proteomes/`.

Expected file name:

```text
Chlamydomonas_reinhardtii_interproscan_results.tsv
```

Example table format:

```text
PNW81046	079077fdc08fcb46e525a32aa548ec1e	926	MobiDBLite	mobidb-lite	consensus disorder prediction	28	40	-	T	20-11-2025	-	-	-	-
PNW81046	079077fdc08fcb46e525a32aa548ec1e	926	PANTHER	PTHR46788	EF-HAND CALCIUM-BINDING DOMAIN-CONTAINING PROTEIN 5	315	926	0.0	T	20-11-2025	-	-	-	-
PNW81046	079077fdc08fcb46e525a32aa548ec1e	926	Gene3D	G3DSA:1.20.920.20	-	784	926	4.0E-11	T	20-11-2025	-	-	-	-
PNW72962	c7084b9865175285c552ad962a964d34	2083	ProSiteProfiles	PS50082	Trp-Asp (WD) repeats profile.	1783	1824	8.503359	T	20-11-2025	IPR001680	WD40 repeat	GO:0005515(InterPro)	Reactome:R-BTA-1296041|Reactome:R-BTA-141430|...
```