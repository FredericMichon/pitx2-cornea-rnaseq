# Release notes — v1.0.0

Version used for the Experimental Eye Research submission.

## Contents

- BGI Excel count-matrix import and integer rounding.
- Sample metadata and molecular sex-marker audit.
- PyDESeq2 factorial model: `~ sex + genotype + sex:genotype`.
- Prespecified contrasts for cornea and trigeminal ganglion.
- Strict DEG tables and summary counts.
- Corneal effect-size diagnostics: female-vs-male log2FC, attenuation slope, directional concordance, male p-value histogram, interaction p-value histogram, Storey pi1.
- KEGG ORA and preranked KEGG GSEA.
- Volcano plots and manuscript-oriented summary tables.

## Known limitations

- Raw data are not stored in this repository.
- Storey pi1 is used as a descriptive aggregate diagnostic, not as a direct estimate of independent truly dimorphic genes.
- Bulk RNA-seq cannot distinguish cellular-composition changes from within-cell transcriptional regulation.
