# Angiosperm psRNATarget output files

This directory contains the filtered psRNATarget prediction results generated for the angiosperm species analyzed in this study. Target predictions were performed using stress-responsive canonical miRNA sequences identified through miRdeX-nf and species-specific cDNA reference sequences.

One tab-separated file is expected per species. Only interactions with an expectation score ≤ 3.0 were retained.

The psRNATarget prediction results for Bryophyta and Chlorophyta are stored separately in their respective subdirectories under `03-Input/06-Ancestral_species_data/`.

Detailed information regarding target prediction methodology and parameters is provided in [03-External_tools_execution.md](../../01-Docs/03-External_tools_execution.md).

Expected file name format:

```text
Arabidopsis_thaliana_psRNATargetJob-1758709272361469.expect_le3.tsv
Brassica_napus_psRNATarget.expect_le3.tsv
...
```

Example table format:

```text
miRNA_Acc.	Target_Acc.	Expectation	UPE$	miRNA_start	miRNA_end	Target_start	Target_end	miRNA_aligned_fragment	alignment	Target_aligned_fragment	Inhibition	Target_Desc.	Multiplicity
iso-20-5R3JB8L6|miR8175|ref_miRNA	AT3G44580.1	0.0	-1.0	1	20	70	89	GAUCCCCGGCAACGGCGCCA	::::::::::::::::::::	UGGCGCCGUUGCCGGGGAUC	Cleavage	cdna chromosome:TAIR10:3:16160338:16161837:-1 gene:AT3G44580 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:AT3G44580 description:uncharacterized protein	1
iso-20-XFO250F5|miR156|ref_miRNA	AT1G27370.6	0.0	-1.0	1	20	2739	2758	UGACAGAAGAGAGAGAGCAC	::::::::::::::::::::	GUGCUCUCUCUCUUCUGUCA	Cleavage	cdna chromosome:TAIR10:1:9505115:9508542:-1 gene:AT1G27370 gene_biotype:protein_coding transcript_biotype:protein_coding gene_symbol:SPL10 description:squamosa promoter binding protein-like 10	2
```