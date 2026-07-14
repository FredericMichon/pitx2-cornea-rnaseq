#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pitx2rnaseq.plotting import save_volcano


def main() -> None:
    p = argparse.ArgumentParser(description="Generate manuscript-oriented volcano plots and summary tables.")
    p.add_argument("--de-dir", default="results/de", type=Path)
    p.add_argument("--out-figures", default="results/figures", type=Path)
    p.add_argument("--out-tables", default="results/tables", type=Path)
    args = p.parse_args()
    args.out_figures.mkdir(parents=True, exist_ok=True)
    args.out_tables.mkdir(parents=True, exist_ok=True)

    summary = pd.read_csv(args.de_dir / "DEG_summary.tsv", sep="\t")
    summary.to_csv(args.out_tables / "Table1_DEG_summary.tsv", sep="\t", index=False)

    for tissue_dir in [p for p in args.de_dir.iterdir() if p.is_dir()]:
        tissue = tissue_dir.name
        for path in tissue_dir.glob("*.tsv.gz"):
            comp = path.name.replace(".tsv.gz", "")
            res = pd.read_csv(path, sep="\t")
            save_volcano(res, args.out_figures / f"{tissue}__{comp}__volcano.png", f"{tissue}: {comp}")
            strict = res.loc[(res["padj"] < 0.05) & (res["log2FoldChange"].abs() >= 1)].copy()
            strict.sort_values("padj").head(100).to_csv(args.out_tables / f"{tissue}__{comp}__strict_DEGs_top100.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
