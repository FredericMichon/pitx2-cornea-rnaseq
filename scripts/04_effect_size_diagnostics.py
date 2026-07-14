#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from pitx2rnaseq.stats import correlation_summary, directional_concordance, storey_pi1
from pitx2rnaseq.plotting import save_effect_scatter, save_pvalue_hist


def main() -> None:
    p = argparse.ArgumentParser(description="Effect-size diagnostics for the corneal female/male genotype asymmetry.")
    p.add_argument("--de-dir", default="results/de/cornea", type=Path)
    p.add_argument("--out-dir", default="results/figures", type=Path)
    p.add_argument("--alpha", default=0.05, type=float)
    p.add_argument("--abs-lfc", default=1.0, type=float)
    args = p.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    female = pd.read_csv(args.de_dir / "Female_Mutant_vs_Control.tsv.gz", sep="\t")
    male = pd.read_csv(args.de_dir / "Male_Mutant_vs_Control.tsv.gz", sep="\t")
    interaction = pd.read_csv(args.de_dir / "SexGenotype_Interaction_MaleMinusFemale.tsv.gz", sep="\t")

    merged = female[["gene_id", "log2FoldChange", "pvalue", "padj"]].rename(columns={
        "log2FoldChange": "female_log2FC", "pvalue": "female_pvalue", "padj": "female_padj"
    }).merge(
        male[["gene_id", "log2FoldChange", "pvalue", "padj"]].rename(columns={
            "log2FoldChange": "male_log2FC", "pvalue": "male_pvalue", "padj": "male_padj"
        }), on="gene_id", how="inner"
    ).merge(
        interaction[["gene_id", "log2FoldChange", "pvalue", "padj"]].rename(columns={
            "log2FoldChange": "interaction_log2FC", "pvalue": "interaction_pvalue", "padj": "interaction_padj"
        }), on="gene_id", how="left"
    )

    female_strict = (merged["female_padj"] < args.alpha) & (merged["female_log2FC"].abs() >= args.abs_lfc)
    merged["female_strict_DEG"] = female_strict

    summaries = []
    for label, df in [("all_prefiltered", merged), ("female_strict_DEGs", merged.loc[female_strict])]:
        corr = correlation_summary(df["female_log2FC"], df["male_log2FC"])
        conc = directional_concordance(df["female_log2FC"], df["male_log2FC"])
        summaries.append({"set": label, **corr, **{f"direction_{k}": v for k, v in conc.items()}})

    p_male = merged["male_pvalue"].dropna()
    p_int = merged["interaction_pvalue"].dropna()
    p_summary = pd.DataFrame([
        {"contrast": "Male_Mutant_vs_Control", "n": len(p_male), "p_lt_0_05": int((p_male < 0.05).sum()), "p_lt_0_05_fraction": float((p_male < 0.05).mean()), "median_p": float(p_male.median()), "storey_pi1": storey_pi1(p_male)},
        {"contrast": "SexGenotype_Interaction_MaleMinusFemale", "n": len(p_int), "p_lt_0_05": int((p_int < 0.05).sum()), "p_lt_0_05_fraction": float((p_int < 0.05).mean()), "median_p": float(p_int.median()), "storey_pi1": storey_pi1(p_int)},
    ])

    med = merged.loc[female_strict, ["female_log2FC", "male_log2FC"]].abs().median()
    attenuation = med["male_log2FC"] / med["female_log2FC"] if med["female_log2FC"] != 0 else np.nan
    pd.DataFrame(summaries).to_csv(args.out_dir / "cornea_effect_size_correlation_summary.tsv", sep="\t", index=False)
    p_summary.to_csv(args.out_dir / "cornea_pvalue_pi1_summary.tsv", sep="\t", index=False)
    pd.DataFrame([{"median_abs_female_log2FC": med["female_log2FC"], "median_abs_male_log2FC": med["male_log2FC"], "male_female_attenuation_ratio": attenuation}]).to_csv(args.out_dir / "cornea_attenuation_summary.tsv", sep="\t", index=False)
    merged.to_csv(args.out_dir / "cornea_female_vs_male_genotype_effects.tsv.gz", sep="\t", index=False, compression="gzip")

    save_effect_scatter(merged, args.out_dir / "cornea_genotype_effects_all_genes.png", "Cornea genotype effects: all prefiltered genes")
    save_effect_scatter(merged.loc[female_strict], args.out_dir / "cornea_genotype_effects_female_strict_DEGs.png", "Cornea genotype effects: female strict DEGs")
    save_pvalue_hist(p_male, args.out_dir / "cornea_male_pvalue_histogram.png", "Male mutant vs control", p_summary.loc[0, "storey_pi1"])
    save_pvalue_hist(p_int, args.out_dir / "cornea_interaction_pvalue_histogram.png", "Sex-by-genotype interaction", p_summary.loc[1, "storey_pi1"])


if __name__ == "__main__":
    main()
