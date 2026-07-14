# GEO and GitHub alignment plan

## GEO

Use GEO/SRA for authoritative data deposition:

- Cornea accession: `GSE336875`
- Trigeminal ganglion accession: `GSE336872`

Recommended GEO contents:

- FASTQ or processed count matrices, according to GEO requirements.
- Sample metadata matching `config/samples.tsv`.
- Genome/reference information: mouse mm10.
- Library information: poly(A) RNA-seq, paired-end 2 × 100 bp, DNBSEQ-T7.

## GitHub

Use GitHub for code and documentation:

- Scripts and reusable functions.
- Sample metadata file.
- Environment files.
- Reproducibility documentation.
- No raw FASTQ/BAM or large count workbooks unless journal explicitly requires it and file size is acceptable.

## Manuscript statement

The manuscript should point readers to both resources:

- GEO for the data.
- GitHub/Zenodo for the analysis code and exact version used for the manuscript.
