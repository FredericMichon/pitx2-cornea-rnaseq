#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from pitx2rnaseq.io import read_samples

SEX_MARKERS = ["Xist", "Uty", "Ddx3y", "Eif2s3y", "Kdm5d"]


def cpm(counts: pd.DataFrame) -> pd.DataFrame:
    return counts.divide(counts.sum(axis=0), axis=1) * 1e6


def main() -> None:
    p = argparse.ArgumentParser(description="Sample QC, PCA and molecular sex audit.")
    p.add_argument("--processed-dir", default="data/processed", type=Path)
    p.add_argument("--samples", default="config/samples.tsv", type=Path)
    p.add_argument("--out-dir", default="results/qc", type=Path)
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    samples = read_samples(args.samples)

    for tissue in samples["tissue"].drop_duplicates():
        counts = pd.read_csv(args.processed_dir / f"{tissue}_counts_rounded.csv.gz", index_col=0, low_memory=False)
        ann = pd.read_csv(args.processed_dir / f"{tissue}_gene_annotation.tsv", sep="\t")
        meta = samples[samples["tissue"].eq(tissue)].copy()
        meta = meta.set_index("sample").reindex(list(counts.columns))
        meta.index.name = "sample"
        meta = meta.reset_index()

        qc = pd.DataFrame({
            "sample": counts.columns,
            "library_size": counts.sum(axis=0).values,
            "detected_genes": (counts > 0).sum(axis=0).values,
        }).merge(meta, on="sample", how="left")
        qc.to_csv(args.out_dir / f"{tissue}_sample_qc.tsv", sep="\t", index=False)

        log_cpm = np.log2(cpm(counts) + 1)
        corr = log_cpm.corr()
        corr.to_csv(args.out_dir / f"{tissue}_sample_correlation.tsv", sep="\t")

        plt.figure(figsize=(7, 6))
        im = plt.imshow(corr.values, vmin=0.85, vmax=1, aspect="auto")
        plt.colorbar(im, label="Pearson r")
        plt.xticks(range(len(corr.columns)), corr.columns, rotation=90, fontsize=6)
        plt.yticks(range(len(corr.index)), corr.index, fontsize=6)
        plt.title(f"{tissue}: sample correlation")
        plt.tight_layout()
        plt.savefig(args.out_dir / f"{tissue}_correlation_heatmap.png", dpi=300)
        plt.close()

        top_var = log_cpm.var(axis=1).sort_values(ascending=False).head(min(5000, log_cpm.shape[0])).index
        X = log_cpm.loc[top_var].T
        pcs = PCA(n_components=5).fit_transform(StandardScaler(with_std=False).fit_transform(X))
        pca_df = pd.DataFrame(pcs, index=X.index, columns=[f"PC{i}" for i in range(1, 6)]).reset_index().rename(columns={"index": "sample"})
        pca_df = pca_df.merge(meta, on="sample", how="left")
        pca_df.to_csv(args.out_dir / f"{tissue}_pca_scores.tsv", sep="\t", index=False)

        plt.figure(figsize=(5, 4))
        for (sex, genotype), sub in pca_df.groupby(["sex", "genotype"], observed=True):
            plt.scatter(sub["PC1"], sub["PC2"], label=f"{sex} {genotype}", s=45)
            for _, row in sub.iterrows():
                plt.text(row["PC1"], row["PC2"], row["sample"], fontsize=6)
        plt.xlabel("PC1")
        plt.ylabel("PC2")
        plt.legend(frameon=False, fontsize=7)
        plt.title(f"{tissue}: PCA")
        plt.tight_layout()
        plt.savefig(args.out_dir / f"{tissue}_pca.png", dpi=300)
        plt.close()

        symbol_to_gene = ann.dropna(subset=["gene_symbol"]).drop_duplicates("gene_symbol").set_index("gene_symbol")["gene_id"].to_dict()
        rows = []
        for symbol in SEX_MARKERS:
            gid = symbol_to_gene.get(symbol)
            if gid in counts.index:
                for sample, value in counts.loc[gid].items():
                    rows.append({"sample": sample, "gene_symbol": symbol, "gene_id": gid, "raw_count": value})
        sex_audit = pd.DataFrame(rows).merge(meta, on="sample", how="left")
        sex_audit.to_csv(args.out_dir / f"{tissue}_sex_marker_audit.tsv", sep="\t", index=False)
        print(f"QC completed for {tissue}")


if __name__ == "__main__":
    main()
