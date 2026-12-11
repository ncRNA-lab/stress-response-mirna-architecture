# InterProScan complete-proteome annotation files

This directory contains species-specific protein domain annotation tables obtained by running InterProScan on the complete reference proteomes of all 18 species analyzed in this study, including 15 angiosperm species, two Bryophyta species, and one Chlorophyta species.

These annotations provide the proteome background for the supporting protein domain enrichment analyses.

These data differ from the InterProScan results for predicted miRNA target proteins stored under `03-Input/05-InterProScan_output/` and in the species-specific subdirectories under `03-Input/06-Ancestral_species_data/`. These input datasets serve different purposes and should be retained separately.

Expected directory contents:

```text
02-InterProScan_complete_proteomes/
├── Actinidia_chinensis.tsv
├── Arabidopsis_thaliana.tsv
├── Brassica_napus.tsv
├── Brassica_rapa.tsv
├── Capsicum_annuum.tsv
├── Chlamydomonas_reinhardtii.tsv
├── Cucumis_melo.tsv
├── Glycine_max.tsv
├── Marchantia_polymorpha.tsv
├── Medicago_truncatula.tsv
├── Musa_acuminata.tsv
├── Oryza_sativa.tsv
├── Physcomitrium_patens.tsv
├── Solanum_lycopersicum.tsv
├── Solanum_tuberosum.tsv
├── Triticum_aestivum.tsv
├── Vitis_vinifera.tsv
├── Zea_mays.tsv
└── README.md
```

Each `.tsv` file contains the InterProScan annotations for the complete reference proteome of the corresponding species. The species name is used as the file name.

Example table format:

```text
Protein_Accession	MD5	Length	Analysis	Signature_Accession	Signature_Description	Start	End	Score	Status	Date	InterPro_Accession	InterPro_Description	GO_Annotations	Pathway_Annotations
PAC:32956007.CDS.1	dc3c6e0e231d9701a80f540a25f853ed	258	ProSiteProfiles	PS50222	EF-hand calcium-binding domain profile.	222	257	11.528597	T	30-04-2026	IPR002048	EF-hand domain	GO:0005509(InterPro)	Reactome:R-BTA-111447|Reactome:R-BTA-114508|Reactome:R-BTA-114608|...
PAC:32956007.CDS.1	dc3c6e0e231d9701a80f540a25f853ed	258	CDD	cd00051	EFh	113	173	1.49115E-19	T	30-04-2026	IPR002048	EF-hand domain	GO:0005509(InterPro)	Reactome:R-BTA-111447|Reactome:R-BTA-114508|Reactome:R-BTA-114608|...
PAC:32956007.CDS.1	dc3c6e0e231d9701a80f540a25f853ed	258	Gene3D	G3DSA:1.10.238.10	-	186	256	2.7E-21	T	30-04-2026	-	-	-	-
```

Column headers are included in this example for readability. Long pathway annotation fields were shortened using `...`.