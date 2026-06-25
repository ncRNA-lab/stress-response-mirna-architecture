# psRNATarget output files

This directory contains the filtered psRNATarget prediction results generated for each species analyzed in the study. One tab-separated file is expected per species. Only interactions with expectation score ≤ 3.0 were retained.

Expected file name format:

```text
Arabidopsis_thaliana_psRNATarget.expect_le3.tsv
Brassica_napus_psRNATarget.expect_le3.tsv
...
```

Example table format:

```text
miRNA_Acc.	Target_Acc.	Expectation	UPE$	miRNA_start	miRNA_end	Target_start	Target_end	miRNA_aligned_fragment	alignment	Target_aligned_fragment	Inhibition	Target_Desc.	Multiplicity
iso-20-5R3JB8L6|miR8175|ref_miRNA	AT3G44580.1	0.0	-1.0	1	20	70	89	GAUCCCCGGCAACGGCGCCA	::::::::::::::::::::	UGGCGCCGUUGCCGGGGAUC	Cleavage	cdna chromosome:TAIR10:3:16160338:16161837:-1 gene:AT3G44580 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:AT3G44580 description:uncharacterized protein	1
iso-20-XFO250F5|miR156|ref_miRNA	AT1G27370.6	0.0	-1.0	1	20	2739	2758	UGACAGAAGAGAGAGAGCAC	::::::::::::::::::::	GUGCUCUCUCUCUUCUGUCA	Cleavage	cdna chromosome:TAIR10:1:9505115:9508542:-1 gene:AT1G27370 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:SPL10 description:squamosa promoter binding protein-like 10	2
```