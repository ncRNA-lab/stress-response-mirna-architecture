# Metadata files

This directory can be used to store the metadata files referenced by the master `samplesheet.csv` used as input for the miRdeX-nf pipeline.

Each metadata file defines the experimental design associated with a sequencing project, including sample information, experimental conditions, biological replicates, and the design formula required for differential expression analysis.

Example directory content:

```text
03-Metadata/
├── acch_m_PRJNA645761.tsv
├── agmo_m_PRJNA431719.tsv
├── agmo_m_PRJNA742257.tsv
└── ...
```

Expected file format:

```text
*.tsv
```

Metadata files must be tab-separated text files and should follow the format required by the miRdeX-nf pipeline. The metadata filenames should match the paths or filenames specified in the corresponding samplesheet.csv. For details about the required columns, accepted values, and how each metadata file must be referenced from the samplesheet.csv, please refer to the miRdeX-nf [documentation](https://github.com/antoglz/miRdeX-nf).
