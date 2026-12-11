# Angiosperm GO annotation tables

This directory contains the Gene Ontology (GO) annotation tables retrieved from Ensembl BioMart for the angiosperm species analyzed in this study.

One tab-separated annotation table is expected per species.

Expected file name format:

```text
Actinidia_chinensis_GO_terms.txt
Arabidopsis_thaliana_GO_terms.txt
Brassica_napus_GO_terms.txt
...
```

Example table format:

```text
Gene stable ID	Transcript stable ID	GO term accession	GO term name	GO term definition	GO term evidence code	GO domain
AT4G36648	AT4G36648.1	GO:0006412	translation	The cellular metabolic process in which a protein is formed...	IEA	biological_process
AT4G36648	AT4G36648.1	GO:0030533	triplet codon-amino acid adaptor activity	The codon binding activity of a tRNA that positions...	IEA	molecular_function
AT1G18745	AT1G18745.1	GO:0006396	RNA processing	Any process involved in the conversion of one or more...	IEA	biological_process
...
```