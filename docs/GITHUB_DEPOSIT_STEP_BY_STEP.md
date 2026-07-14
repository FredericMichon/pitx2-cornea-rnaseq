# Step-by-step GitHub deposit guide

## 1. Prepare the repository locally

Unzip the repository template, then open a terminal in the unzipped folder:

```bash
cd pitx2-cornea-rnaseq-code
```

Do not put raw patient/animal data or large sequencing files in GitHub. Put raw count workbooks in `data/raw/` only for local execution. The `.gitignore` file prevents them from being committed.

## 2. Install dependencies and test the workflow locally

```bash
conda env create -f environment.yml
conda activate pitx2-rnaseq
bash run_all.sh
```

Check that these files exist after running:

```bash
results/de/DEG_summary.tsv
results/figures/cornea_genotype_effects_female_strict_DEGs.png
results/figures/cornea_interaction_pvalue_histogram.png
results/qc/cornea_sex_marker_audit.tsv
```

## 3. Initialize Git

```bash
git init
git branch -M main
git status
```

## 4. Add and commit files

```bash
git add README.md LICENSE CITATION.cff codemeta.json requirements.txt environment.yml .gitignore \
        config docs scripts src run_all.sh data/raw/README.md results/.gitkeep results/*/.gitkeep

git commit -m "Initial reproducible RNA-seq analysis workflow"
```

## 5. Create the GitHub repository

In GitHub:

1. Click **New repository**.
2. Suggested name: `pitx2-cornea-rnaseq`.
3. Choose visibility:
   - **Private** while the manuscript is under review.
   - **Public** at acceptance or submission, depending on journal policy.
4. Do **not** initialize with README, license or `.gitignore`, because these already exist locally.
5. Create the repository.

## 6. Link local repository to GitHub and push

Replace `USERNAME` by your GitHub user or organization name:

```bash
git remote add origin https://github.com/USERNAME/pitx2-cornea-rnaseq.git
git push -u origin main
```

GitHub's official instructions for adding locally hosted code use the same `git init`, `git remote add origin`, and `git push -u origin main` pattern.

## 7. Create a release and archive it

For a stable manuscript version:

```bash
git tag -a v1.0.0 -m "Version used for Experimental Eye Research submission"
git push origin v1.0.0
```

On GitHub:

1. Go to **Releases**.
2. Click **Draft a new release**.
3. Select tag `v1.0.0`.
4. Title: `Version used for Experimental Eye Research submission`.
5. Add a short release note.
6. Publish release.

Optional but recommended: archive the release on Zenodo and add the Zenodo DOI to `CITATION.cff`, `README.md`, and the manuscript Data Availability section.

## 8. Make the repository citable

Keep `CITATION.cff` at the repository root. GitHub uses this file to show citation instructions automatically.

Before public release, edit:

```text
CITATION.cff
codemeta.json
README.md
```

Replace:

```text
https://github.com/USERNAME/pitx2-cornea-rnaseq
```

with the final URL.

## 9. What not to commit

Do not commit:

- FASTQ files
- BAM/SAM files
- raw `.xlsx` count workbooks if GEO/SRA is the authoritative data repository
- private reviewer correspondence
- unpublished patient-identifiable or animal-facility metadata
- large derived result folders unless the journal requires them

The repository should contain the code, sample sheet, documentation, and lightweight result tables required to reproduce the analysis from deposited data.
