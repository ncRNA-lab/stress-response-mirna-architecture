# Chlamydomonas reinhardtii psRNATarget output files

This directory contains the filtered psRNATarget prediction results generated for *Chlamydomonas reinhardtii*. One tab-separated file is expected for this species. Only interactions with an expectation score ≤ 3.0 were retained.

Expected file name:

```text
Chlamydomonas_reinhardtii_psrnatarget_results.tsv
```

Example table format:

```text
miRNA_Acc.	Target_Acc.	Expectation	UPE$	miRNA_start	miRNA_end	Target_start	Target_end	miRNA_aligned_fragment	alignment	Target_aligned_fragment	Inhibition	Target_Desc.	Multiplicity
miR1144b|miR1144	PNW83840	0.0	-1.0	1	22	1581	1602	UGGGUAGUGUGGCGGCAGGCAG	::::::::::::::::::::::	CUGCCUGCCGCCACACUACCCA	Cleavage	cdna chromosome:Chlamydomonas_reinhardtii_v5.5:4:615738:621421:-1 gene:CHLRE_04g217943v5 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:Cre04.g217943 description:hypothetical protein	1
miR1145.1|miR1145	PNW73599	0.0	-1.0	1	21	470	490	UUGGGGCCCAGCAGGUCCUGG	:::::::::::::::::::::	CCAGGACCUGCUGGGCCCCAA	Cleavage	cdna chromosome:Chlamydomonas_reinhardtii_v5.5:13:550643:553466:1 gene:CHLRE_13g565301v5 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:Cre13.g565301 description:hypothetical protein	2
```