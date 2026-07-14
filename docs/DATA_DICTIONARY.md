# Data dictionary

## config/samples.tsv

| Column | Description |
|---|---|
| sample | Unique sample identifier used in output files. |
| tissue | Tissue analyzed. Values: `cornea`, `trigeminal_ganglion`. |
| sex | Biological sex. Values: `female`, `male`. |
| genotype | Genotype group. Values: `control`, `mutant`. |
| file | Name of the BGI raw-count workbook expected in `data/raw/`. |
| read_count_column | Exact read-count column to extract from the workbook. |
| paired_tissues_pooled | Description of pooled bilateral tissue input. |
| notes | Free-text sample note. |

## Differential-expression outputs

Files: `results/de/<tissue>/<comparison>.tsv.gz`

| Column | Description |
|---|---|
| gene_id | Gene identifier from BGI count matrix. |
| baseMean | Mean normalized count across samples. |
| log2FoldChange | PyDESeq2 log2 fold-change estimate for the contrast. |
| lfcSE | Standard error of log2 fold-change. |
| stat | Wald statistic. |
| pvalue | Raw Wald-test p value. |
| padj | Benjamini-Hochberg adjusted p value after independent filtering/Cook's filtering. |

## Strict DEG definition

A strict DEG is defined as:

```text
padj < 0.05 and |log2FoldChange| >= 1
```

## Effect-size diagnostic outputs

| File | Description |
|---|---|
| cornea_female_vs_male_genotype_effects.tsv.gz | Gene-level female and male genotype effects plus interaction p values. |
| cornea_effect_size_correlation_summary.tsv | Pearson, Spearman and slope summaries. |
| cornea_pvalue_pi1_summary.tsv | Raw p-value distribution summaries and Storey pi1 estimates. |
| cornea_attenuation_summary.tsv | Median absolute female and male effects within female strict DEGs. |
