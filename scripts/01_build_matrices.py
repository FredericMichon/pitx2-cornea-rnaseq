#!/usr/bin/env python
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pitx2rnaseq.io import read_samples, build_tissue_matrix


def main() -> None:
    p = argparse.ArgumentParser(description="Build rounded count matrices from BGI workbooks.")
    p.add_argument("--raw-dir", default="data/raw", type=Path)
    p.add_argument("--samples", default="config/samples.tsv", type=Path)
    p.add_argument("--out-dir", default="data/processed", type=Path)
    args = p.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    samples = read_samples(args.samples)
    samples.to_csv(args.out_dir / "sample_metadata.tsv", sep="\t", index=False)

    for tissue in samples["tissue"].drop_duplicates():
        counts, annotation = build_tissue_matrix(samples, args.raw_dir, tissue)
        counts.to_csv(args.out_dir / f"{tissue}_counts_rounded.csv.gz", compression="gzip")
        annotation.to_csv(args.out_dir / f"{tissue}_gene_annotation.tsv", sep="\t")
        print(f"{tissue}: {counts.shape[0]} genes x {counts.shape[1]} samples")


if __name__ == "__main__":
    main()
