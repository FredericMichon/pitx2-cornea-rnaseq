#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Set

import pandas as pd
import requests
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import gseapy as gp


def read_gmt(path: Path) -> Dict[str, Set[str]]:
    gene_sets = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                gene_sets[parts[0]] = set(parts[2:])
    return gene_sets


def download(url: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    path.write_bytes(r.content)


def ora(gene_set: set[str], universe: set[str], pathways: dict[str, set[str]]) -> pd.DataFrame:
    rows = []
    for name, members in pathways.items():
        m = members & universe
        if len(m) < 5:
            continue

        a = len(gene_set & m)
        b = len(gene_set - m)
        c = len(m - gene_set)
        d = len(universe - gene_set - m)

        if a == 0:
            continue

        odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({
            "pathway": name,
            "overlap": a,
            "pathway_size": len(m),
            "gene_set_size": len(gene_set),
            "odds_ratio": odds,
            "pvalue": p,
            "genes": ";".join(sorted(gene_set & m)),
        })

    out = pd.DataFrame(rows)
    if out.empty:
        return out

    out["FDR"] = multipletests(out["pvalue"], method="fdr_bh")[1]
    return out.sort_values(["FDR", "pvalue"])


def best_stat_by_symbol(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse duplicate gene symbols by keeping the row with largest |stat|."""
    rows = []
    for symbol, sub in df.groupby("gene_symbol", sort=False):
        idx = sub["stat"].abs().idxmax()
        rows.append(sub.loc[idx, ["gene_symbol", "stat"]])
    out = pd.DataFrame(rows)
    return out.sort_values("stat", ascending=False)


def main() -> None:
    p = argparse.ArgumentParser(description="KEGG ORA and preranked GSEA from PyDESeq2 outputs.")
    p.add_argument("--de-dir", default="results/de", type=Path)
    p.add_argument("--processed-dir", default="data/processed", type=Path)
    p.add_argument("--out-dir", default="results/kegg", type=Path)
    p.add_argument("--gmt", default="data/processed/mouse_msigdb_kegg_2022-02-16.gmt", type=Path)
    p.add_argument("--gmt-url", default="https://ziemann-lab.net/public/msigdb_mouse/mouse_msigdb_kegg_2022-02-16.gmt")
    p.add_argument("--alpha", default=0.05, type=float)
    p.add_argument("--abs-lfc", default=1.0, type=float)
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    download(args.gmt_url, args.gmt)
    pathways = read_gmt(args.gmt)

    for tissue_dir in [p for p in args.de_dir.iterdir() if p.is_dir()]:
        tissue = tissue_dir.name

        anno_path = args.processed_dir / f"{tissue}_gene_annotation.tsv"
        if not anno_path.exists():
            raise FileNotFoundError(f"Missing annotation file: {anno_path}")

        anno = pd.read_csv(anno_path, sep="\t", dtype=str)
        if "gene_id" not in anno.columns:
            anno = anno.rename(columns={anno.columns[0]: "gene_id"})

        anno["gene_id"] = anno["gene_id"].astype(str)
        anno["gene_symbol"] = anno["gene_symbol"].fillna("").astype(str).str.strip()

        for path in tissue_dir.glob("*.tsv.gz"):
            if path.name == "contrast_vectors.tsv":
                continue

            comp = path.name.replace(".tsv.gz", "")
            res = pd.read_csv(path, sep="\t", dtype={"gene_id": str})

            res["gene_id"] = res["gene_id"].astype(str)
            res = res.merge(anno[["gene_id", "gene_symbol"]], on="gene_id", how="left")
            res["gene_symbol"] = res["gene_symbol"].fillna("").astype(str).str.strip()

            # KEGG GMT uses mouse gene symbols, not numeric gene IDs.
            usable = res["gene_symbol"].ne("") & res["padj"].notna()

            universe = set(res.loc[usable, "gene_symbol"])

            up = set(res.loc[
                usable & (res["padj"] < args.alpha) & (res["log2FoldChange"] >= args.abs_lfc),
                "gene_symbol"
            ])

            down = set(res.loc[
                usable & (res["padj"] < args.alpha) & (res["log2FoldChange"] <= -args.abs_lfc),
                "gene_symbol"
            ])

            for direction, genes in [("up", up), ("down", down)]:
                out = ora(genes, universe, pathways)
                out.to_csv(
                    args.out_dir / f"{tissue}__{comp}__KEGG_ORA_{direction}.tsv",
                    sep="\t",
                    index=False,
                )

            ranking_input = res.loc[
                res["gene_symbol"].ne("") & res["stat"].notna(),
                ["gene_symbol", "stat"]
            ].copy()

            ranking = best_stat_by_symbol(ranking_input)

            if len(ranking) >= 100:
                try:
                    prerank = gp.prerank(
                        rnk=ranking,
                        gene_sets=str(args.gmt),
                        min_size=10,
                        max_size=500,
                        permutation_num=1000,
                        outdir=None,
                        seed=20260714,
                        verbose=False,
                    )
                    prerank.res2d.to_csv(
                        args.out_dir / f"{tissue}__{comp}__KEGG_GSEA.tsv",
                        sep="\t",
                        index=False,
                    )
                except LookupError as e:
                    print(f"Warning: GSEA skipped for {tissue} {comp}: {e}")


if __name__ == "__main__":
    main()
