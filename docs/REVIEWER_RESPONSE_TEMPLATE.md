# Anticipated reviewer-response template for RNA-seq reproducibility

## Comment: Please provide scripts and raw data allowing reproduction of RNA-seq analyses.

**Response:** We agree. We have deposited a reproducible analysis repository containing the sample sheet, analysis scripts, environment files, and documentation required to reproduce the RNA-seq quality control, factorial PyDESeq2 differential-expression analysis, effect-size diagnostics, and KEGG analyses from the deposited count matrices. The repository is available at [GitHub URL], with a versioned release archived at [Zenodo DOI, if available]. We have updated the Data Availability section accordingly.

## Comment: DESeq2 requires integer counts, but the count matrix contains half-integer values.

**Response:** BGI described the supplied matrices as gene-level read-count exports generated after alignment and counting. The exported files contained occasional half-integer values, consistent with fractional assignment or export-level processing. Because DESeq2/PyDESeq2 requires integer counts, these values were rounded to the nearest integer using a half-up rule before modeling. The original unrounded matrices were retained for audit, and this procedure is now stated explicitly in the Methods.

## Comment: A significant result in one sex and not in the other is not evidence of an interaction.

**Response:** We agree and revised the manuscript accordingly. We used a factorial model including sex, genotype, and the sex-by-genotype interaction. Sex-stratified contrasts are reported descriptively, while the formal interaction test is used to assess whether genotype effects differ statistically between sexes. No individual interaction gene survived FDR correction. We therefore describe the molecular result as female-predominant and hypothesis-generating rather than as a proven sex-specific mechanism.

## Comment: The female-predominant RNA-seq signal may reflect cellular composition or immune infiltration.

**Response:** We agree. Because the RNA-seq was performed on whole cornea, the inflammatory-remodeling profile may reflect altered cell composition, immune recruitment, epithelial/stromal remodeling, or resident-cell transcriptional regulation. We have tempered the language throughout the manuscript and now present CD45/CD68 immunostaining, RNAscope, spatial transcriptomics, or single-cell approaches as appropriate validation steps.
