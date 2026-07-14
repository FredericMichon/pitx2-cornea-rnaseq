#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference

from pitx2rnaseq.io import read_samples, prefilter_counts


def run_stats(dds: DeseqDataSet, contrast: np.ndarray, name: str, out_dir: Path, n_cpus: int) -> pd.DataFrame:
    contrast = np.asarray(contrast, dtype=float)
    st = DeseqStats(dds, contrast=contrast, cooks_filter=True, independent_filter=True, quiet=True, n_cpus=n_cpus)
    st.summary()
    res = st.results_df.copy()
    res.index.name = "gene_id"
    res.to_csv(out_dir / f"{name}.tsv.gz", sep="\t", compression="gzip")
    return res.reset_index()


def count_summary(res: pd.DataFrame, tissue: str, comparison: str, genes_total: int, genes_prefiltered: int, alpha: float, abs_lfc: float) -> dict:
    padj = res["padj"]
    lfc = res["log2FoldChange"]
    up = (padj < alpha) & (lfc >= abs_lfc)
    down = (padj < alpha) & (lfc <= -abs_lfc)
    return {
        "tissue": tissue,
        "comparison": comparison,
        "genes_total": genes_total,
        "genes_prefiltered": genes_prefiltered,
        "padj_nonNA": int(padj.notna().sum()),
        "FDR05": int((padj < alpha).sum()),
        "Up_strict": int(up.sum()),
        "Down_strict": int(down.sum()),
        "Strict_total": int((up | down).sum()),
        "min_padj": float(padj.dropna().min()) if padj.notna().any() else np.nan,
    }


def main() -> None:
    p = argparse.ArgumentParser(description="Run factorial PyDESeq2 models and prespecified contrasts.")
    p.add_argument("--processed-dir", default="data/processed", type=Path)
    p.add_argument("--samples", default="config/samples.tsv", type=Path)
    p.add_argument("--out-dir", default="results/de", type=Path)
    p.add_argument("--min-reads", default=10, type=int)
    p.add_argument("--min-samples", default=5, type=int)
    p.add_argument("--alpha", default=0.05, type=float)
    p.add_argument("--abs-lfc", default=1.0, type=float)
    p.add_argument("--n-cpus", default=4, type=int)
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    samples = read_samples(args.samples)
    all_summaries = []

    for tissue in samples["tissue"].drop_duplicates():
        tissue_dir = args.out_dir / tissue
        tissue_dir.mkdir(parents=True, exist_ok=True)
        counts_gs = pd.read_csv(args.processed_dir / f"{tissue}_counts_rounded.csv.gz", index_col=0, low_memory=False)
        total_genes = counts_gs.shape[0]
        counts_gs = prefilter_counts(counts_gs, args.min_reads, args.min_samples)
        meta = samples[samples["tissue"].eq(tissue)].copy().set_index("sample").loc[counts_gs.columns]
        meta["sex"] = pd.Categorical(meta["sex"], categories=["female", "male"])
        meta["genotype"] = pd.Categorical(meta["genotype"], categories=["control", "mutant"])

        counts_sg = counts_gs.T.astype(int)
        inference = DefaultInference(n_cpus=args.n_cpus)
        dds = DeseqDataSet(
            counts=counts_sg,
            metadata=meta[["sex", "genotype"]],
            design="~ sex + genotype + sex:genotype",
            refit_cooks=True,
            inference=inference,
            quiet=True,
        )
        dds.deseq2()

        # Use condition contrast vectors to avoid relying on formula-generated column names.
        female_mut = dds.cond(sex="female", genotype="mutant")
        female_ctrl = dds.cond(sex="female", genotype="control")
        male_mut = dds.cond(sex="male", genotype="mutant")
        male_ctrl = dds.cond(sex="male", genotype="control")

        contrasts = {
            "Female_Mutant_vs_Control": female_mut - female_ctrl,
            "Male_Mutant_vs_Control": male_mut - male_ctrl,
            "Female_vs_Male_Control": female_ctrl - male_ctrl,
            "Female_vs_Male_Mutant": female_mut - male_mut,
            "SexGenotype_Interaction_MaleMinusFemale": (male_mut - male_ctrl) - (female_mut - female_ctrl),
        }
        pd.DataFrame({k: v for k, v in contrasts.items()}).to_csv(tissue_dir / "contrast_vectors.tsv", sep="\t", index=False)

        for comp, vector in contrasts.items():
            res = run_stats(dds, vector, comp, tissue_dir, args.n_cpus)
            all_summaries.append(count_summary(res, tissue, comp, total_genes, counts_gs.shape[0], args.alpha, args.abs_lfc))

        # Save size factors when available. PyDESeq2 stores them in different
        # locations depending on the version, so use a robust fallback.
        sf_values = None

        if "size_factors" in dds.obs.columns:
            sf_values = np.asarray(dds.obs["size_factors"]).ravel()
        elif "size_factors" in dds.obsm:
            sf_values = np.asarray(dds.obsm["size_factors"]).ravel()
        elif hasattr(dds, "size_factors"):
            sf_values = np.asarray(dds.size_factors).ravel()

        if sf_values is not None:
            sf = pd.Series(sf_values, index=counts_sg.index, name="size_factor")
            sf.to_csv(tissue_dir / "size_factors.tsv", sep="\t")
        else:
            print(f"Warning: size factors not found for {tissue}; continuing without size_factors.tsv")

    pd.DataFrame(all_summaries).to_csv(args.out_dir / "DEG_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
