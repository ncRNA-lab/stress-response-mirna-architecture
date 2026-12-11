# Physcomitrium patens psRNATarget output files

This directory contains the filtered psRNATarget prediction results generated for *Physcomitrium patens*. One tab-separated file is expected for this species. Only interactions with an expectation score ≤ 3.0 were retained.

Expected file name:

```text
Physcomitrium_patens_psrnatarget_results.tsv
```

Example table format:

```text
miRNA_Acc.	Target_Acc.	Expectation	UPE$	miRNA_start	miRNA_end	Target_start	Target_end	miRNA_aligned_fragment	alignment	Target_aligned_fragment	Inhibition	Target_Desc.	Multiplicity
iso-21-86R5DB2PD|miR900	Pp3c13_16430V3.2	0.0	-1.0	1	21	426	446	UCCCAGGUACAAGAACACAGC	:::::::::::::::::::::	GCUGUGUUCUUGUACCUGGGA	Cleavage	cdna chromosome:Phypa_V3:13:11878483:11882575:-1 gene:Pp3c13_16430 gene_biotype:protein_coding transcript_biotype:protein_coding	1
iso-21-FNOU7FF0B|miR2083	Pp3c13_16000V3.1	0.0	-1.0	1	21	334	354	AGAUUGACGAGUGCAAGAAGA	:::::::::::::::::::::	UCUUCUUGCACUCGUCAAUCU	Cleavage	cdna chromosome:Phypa_V3:13:11624457:11626986:1 gene:Pp3c13_16000 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:PprbcS1	1
```