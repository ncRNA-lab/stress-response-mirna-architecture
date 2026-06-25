# OrthoFinder results including ancestral land plant lineages

This directory contains OrthoFinder orthology inference results generated using a combined dataset including tracheophyte species together with *Marchantia polymorpha*, *Physcomitrium patens*, and *Chlamydomonas reinhardtii*. Each tab-separated file corresponds to one reference species and contains orthogroup assignments together with the orthologous proteins identified across all included species.

Example file names:

```text
Actinidia_chinensis.Red5_PS1_1.69.0.pep.all.tsv
Arabidopsis_thaliana.TAIR10.pep.all.tsv
Brassica_napus.AST_PRJEB5043_v1.pep.all.tsv
...
Marchantia_polymorpha.MpTak1_v7.1.pep.all.tsv
Physcomitrium_patens.Phypa_V3.pep.all.tsv
Chlamydomonas_reinhardtii.Chlamydomonas_reinhardtii_v5.5.pep.all.tsv
...
```

Example table format:

```text
Orthogroup	Species	Arabidopsis_thaliana.TAIR10.pep.all	Orthologs
OG0000002	Brassica_rapa.Brapa_1.0.pep.all	ATMG00750.1	Bra001858.1-P
OG0000002	Capsicum_annuum.ASM51225v2.pep.all	ATMG00750.1	PHT68454, PHT65908, PHT93409, PHT83627
OG0000002	Glycine_max.Glycine_max_v2.1.pep.all	ATMG00750.1	KRH72094, KRH62901
OG0000002	Marchantia_polymorpha.MpTak1_v7.1.pep.all	ATMG00750.1	Mp3g07970.1.cds1
OG0000002	Medicago_truncatula.MtrunA17r5.0_ANR.pep.all	ATMG00750.1	RHN67160.1, RHN56113.1, RHN45066.1, RHN65587.1
OG0000002	Oryza_sativa.IRGSP-1.0.pep.all	ATMG00750.1	Os09t0122300-01, Os12t0292200-01
OG0000002	Solanum_tuberosum.SolTub_3.0.pep.all	ATMG00750.1	PGSC0003DMT400088418, PGSC0003DMT400031498
OG0000002	Vitis_vinifera.ASM3070453v1.pep.all	ATMG00750.1	Vitis10g00819.t01.CDS, Vitis06g00989.t01.CDS, Vitis04g00810.t01.CDS, ...
OG0000003	Actinidia_chinensis.Red5_PS1_1.69.0.pep.all	AT1G10370.1, AT1G10360.1	PSR85037, PSS13553, PSS13551, ...
```