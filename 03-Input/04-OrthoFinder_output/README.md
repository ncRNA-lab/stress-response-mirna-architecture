# OrthoFinder output files

This directory contains the orthology tables generated from the `Orthologues/` directory produced by OrthoFinder. One tab-separated file is expected per species.

Expected file name format:

```text
Arabidopsis_thaliana_orthofinder_results.tsv
Brassica_napus_orthofinder_results.tsv
...
```

Example table format:

```text
Orthogroup	Species	Arabidopsis_thaliana.TAIR10.pep.all	Orthologs
OG0000002	Actinidia_chinensis.Red5_PS1_1.69.0.pep.all	AT5G46500.1, AT5G46500.3, AT5G46500.4, AT5G46500.2	PSS19009
OG0000002	Medicago_truncatula.MtrunA17r5.0_ANR.pep.all	AT5G46500.1, AT5G46500.3, AT5G46500.4, AT5G46500.2	RHN50224.1
OG0000002	Solanum_tuberosum.SolTub_3.0.pep.all	AT5G46500.1, AT5G46500.3, AT5G46500.4, AT5G46500.2	PGSC0003DMT400044609
OG0000002	Glycine_max.Glycine_max_v2.1.pep.all	AT5G46500.1, AT5G46500.3, AT5G46500.4, AT5G46500.2	KRH65661
OG0000002	Vitis_vinifera.ASM3070453v1.pep.all	AT5G46500.1, AT5G46500.3, AT5G46500.4, AT5G46500.2	Vitis12g01459.t01.CDS, Vitis18g02338.t01.CDS, Vitis18g02343.t01.CDS
OG0000002	Brassica_napus.AST_PRJEB5043_v1.pep.all	AT5G46500.1, AT5G46500.3, AT5G46500.4, AT5G46500.2	CDY16879, CDX87668
```