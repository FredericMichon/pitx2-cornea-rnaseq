# Pitx2 cornea RNA-seq reanalysis

Reproducible code for the bulk RNA-seq reanalysis accompanying the manuscript:

**Progressive corneal denervation in Pitx2-associated developmental glaucoma with female-predominant corneal remodeling**

This repository reproduces the analysis of BGI raw read-count matrices from cornea and trigeminal ganglion samples in a balanced 2 × 2 design:

- sex: female, male
- genotype: `Pitx2+/+` control, `Pitx2egl1/egl1` mutant
- tissue: cornea, trigeminal ganglion
- n = 5 biological replicates per sex × genotype group per tissue

The code runs sample QC, molecular sex-marker checks, PyDESeq2 factorial differential expression, prespecified contrasts, effect-size diagnostics, KEGG over-representation analysis, preranked KEGG GSEA, volcano plots, and summary tables.

## Repository contents

```text
config/
  samples.tsv                  # sample sheet mapping sample IDs to raw Excel columns
  analysis.yml                 # analysis parameters used in the manuscript
scripts/
  01_build_matrices.py          # import BGI workbooks and build rounded count matrices
  02_qc.py                      # library size, PCA, correlations, molecular sex audit
  03_deseq2_factorial.py        # PyDESeq2 model and prespecified contrasts
  04_effect_size_diagnostics.py # log2FC, p-value, pi1 and attenuation diagnostics
  05_kegg.py                    # KEGG ORA and preranked GSEA
  06_make_figures_and_tables.py # volcano plots and manuscript summary tables
src/pitx2rnaseq/               # reusable helper functions
docs/                          # GitHub, reproducibility and manuscript documentation
```

## Raw data

Raw count files are not committed to GitHub. Place the eight BGI Excel workbooks in `data/raw/` before running the pipeline. The expected filenames and read-count columns are listed in `config/samples.tsv`.

If your local files have suffixes such as `(1)` or `(2)`, either rename them to the expected names in `config/samples.tsv`, or edit the `file` column of `config/samples.tsv`.

## Installation

Create and activate the conda environment:

```bash
conda env create -f environment.yml
conda activate pitx2-rnaseq
```

Alternative with pip:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Run the full workflow

```bash
bash run_all.sh
```

Expected outputs:

```text
data/processed/   # rounded count matrices and gene annotations
results/qc/       # QC tables, PCA, correlations, molecular sex audit
results/de/       # PyDESeq2 full result tables and DEG summary
results/figures/  # volcano plots and effect-size diagnostics
results/kegg/     # KEGG ORA and GSEA tables
results/tables/   # manuscript-oriented summary tables
```

## Statistical model

For each tissue, the primary model is:

```text
expression ~ sex + genotype + sex:genotype
```

Reference levels are female and control.

Prespecified contrasts:

1. female mutant vs female control
2. male mutant vs male control
3. female vs male control
4. female vs male mutant
5. sex-by-genotype interaction, encoded as male genotype effect minus female genotype effect

Strict DEG definition:

```text
adjusted p value < 0.05 and |log2 fold change| >= 1
```

## Notes on count values

BGI described the supplied matrices as gene-level raw read-count exports after alignment and counting. The exported matrices contained occasional half-integer values. Since DESeq2/PyDESeq2 expects integer counts, these values are rounded to the nearest integer using a half-up convention before modeling. The original raw Excel files should be retained for audit.

## Main outputs expected from the manuscript analysis

The manuscript reports:

- cornea, female mutant vs control: 634 strict DEGs
- cornea, male mutant vs control: 0 strict DEGs
- cornea, sex-by-genotype interaction: no FDR-significant individual gene
- trigeminal ganglion, female mutant vs control: 6 strict DEGs
- trigeminal ganglion, male mutant vs control: 0 strict DEGs

The exact numbers may differ slightly if package versions or raw filenames differ.

## Citation

See `CITATION.cff`.

## License

MIT License. See `LICENSE`.
