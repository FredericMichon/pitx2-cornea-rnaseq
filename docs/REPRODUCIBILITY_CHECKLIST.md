# Reproducibility checklist

Before submission or public release, verify each item.

## Data

- [ ] GEO accessions are public or reviewer-accessible.
- [ ] Raw count workbooks can be downloaded or are available as supplementary files.
- [ ] `config/samples.tsv` matches the exact filenames and count-column names.
- [ ] No private animal-facility, personnel, or reviewer metadata are committed.

## Code

- [ ] Repository runs from a clean clone.
- [ ] `conda env create -f environment.yml` completes.
- [ ] `bash run_all.sh` completes without manual edits.
- [ ] `results/de/DEG_summary.tsv` reproduces the manuscript DEG counts.
- [ ] `results/qc/*sex_marker_audit.tsv` confirms sample sex annotations.
- [ ] `results/figures/cornea_interaction_pvalue_histogram.png` and `results/figures/cornea_male_pvalue_histogram.png` are generated.

## Versioning

- [ ] `CITATION.cff` contains the final GitHub URL.
- [ ] `codemeta.json` contains the final GitHub URL.
- [ ] A release tag exists, e.g. `v1.0.0`.
- [ ] Optional Zenodo DOI is added to README, CITATION.cff and manuscript.

## Manuscript consistency

- [ ] Methods cite PyDESeq2 0.5.4 and DESeq2 framework.
- [ ] Count rounding is explicitly described.
- [ ] Data Availability section gives GEO and GitHub/Zenodo links.
- [ ] Storey pi1 is described as a descriptive aggregate diagnostic, not as the fraction of truly dimorphic independent genes.
