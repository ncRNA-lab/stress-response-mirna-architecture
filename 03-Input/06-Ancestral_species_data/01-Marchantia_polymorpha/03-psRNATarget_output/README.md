# Marchantia polymorpha psRNATarget output files

This directory contains the filtered psRNATarget prediction results generated for *Marchantia polymorpha*. One tab-separated file is expected for this species. Only interactions with an expectation score ≤ 3.0 were retained.

Expected file name:

```text
Marchantia_polymorpha_psrnatarget_results.tsv
```

Example table format:

```text
miRNA_Acc.	Target_Acc.	Expectation	UPE$	miRNA_start	miRNA_end	Target_start	Target_end	miRNA_aligned_fragment	alignment	Target_aligned_fragment	Inhibition	Target_Desc.	Multiplicity
Mpo-miR11674.1|miR11674	Mp6g05800.1	0.0	-1.0	1	21	2413	2433	UCAAGUUCACUUGCAGGAGCC	 ::::::::::::::::::::	CGCUCCUGCAAGUGAACUUGA	Cleavage	cdna primary_assembly:MpTak1_v7.1:6:7139728:7146893:1 gene:Mp6g05800 gene_biotype:protein_coding transcript_biotype:protein_coding	2
Mpo-miR11692.1|miR11692	Mp6g03240.1	0.0	-1.0	1	21	907	927	UUAGAGAUACCUGCAAGUUCG	.::::::::::::::::::::	UGAACUUGCAGGUAUCUCUAA	Cleavage	cdna primary_assembly:MpTak1_v7.1:6:4366090:4369721:1 gene:Mp6g03240 gene_biotype:protein_coding transcript_biotype:protein_coding	1
```