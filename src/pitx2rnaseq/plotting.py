from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def save_volcano(res: pd.DataFrame, out: Path, title: str, alpha: float = 0.05, abs_lfc: float = 1.0) -> None:
    df = res.copy()
    p = df["padj"].fillna(1.0).clip(lower=1e-300)
    x = df["log2FoldChange"]
    y = -np.log10(p)
    sig_up = (df["padj"] < alpha) & (df["log2FoldChange"] >= abs_lfc)
    sig_down = (df["padj"] < alpha) & (df["log2FoldChange"] <= -abs_lfc)
    plt.figure(figsize=(6, 5))
    plt.scatter(x, y, s=6, alpha=0.35)
    plt.scatter(x[sig_up], y[sig_up], s=8, alpha=0.65)
    plt.scatter(x[sig_down], y[sig_down], s=8, alpha=0.65)
    plt.axvline(abs_lfc, linestyle="--", linewidth=1)
    plt.axvline(-abs_lfc, linestyle="--", linewidth=1)
    plt.axhline(-np.log10(alpha), linestyle="--", linewidth=1)
    plt.xlabel("log2 fold change")
    plt.ylabel("-log10 adjusted p-value")
    plt.title(title)
    plt.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out, dpi=300)
    plt.close()


def save_pvalue_hist(pvalues: pd.Series, out: Path, title: str, pi1: float | None = None) -> None:
    p = pvalues.dropna().astype(float)
    plt.figure(figsize=(5, 4))
    plt.hist(p, bins=np.linspace(0, 1, 31), edgecolor="black")
    plt.xlabel("raw p-value")
    plt.ylabel("gene count")
    t = title if pi1 is None or np.isnan(pi1) else f"{title}\nStorey pi1 = {pi1:.2f}"
    plt.title(t)
    plt.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out, dpi=300)
    plt.close()


def save_effect_scatter(df: pd.DataFrame, out: Path, title: str) -> None:
    plt.figure(figsize=(5, 5))
    plt.scatter(df["female_log2FC"], df["male_log2FC"], s=6, alpha=0.35)
    lim = np.nanmax(np.abs(df[["female_log2FC", "male_log2FC"]].to_numpy()))
    lim = max(lim, 1)
    plt.plot([-lim, lim], [-lim, lim], linestyle="--", linewidth=1)
    plt.axhline(0, linewidth=0.8)
    plt.axvline(0, linewidth=0.8)
    plt.xlabel("Female genotype effect, log2FC")
    plt.ylabel("Male genotype effect, log2FC")
    plt.title(title)
    plt.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out, dpi=300)
    plt.close()
