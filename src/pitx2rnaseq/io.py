from __future__ import annotations

from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
from typing import Iterable

import numpy as np
import pandas as pd


def round_half_up_array(values: pd.DataFrame | pd.Series) -> pd.DataFrame | pd.Series:
    """Round count values to integer using half-up convention.

    BGI count exports may contain occasional half-integers. DESeq2/PyDESeq2 require
    integer counts, so values are rounded to the nearest integer with .5 rounded
    upward. Missing values are treated as zero.
    """
    def _round(x):
        if pd.isna(x):
            return 0
        return int(Decimal(str(float(x))).quantize(Decimal("1"), rounding=ROUND_HALF_UP))

    if isinstance(values, pd.Series):
        return values.map(_round).astype(np.int64)
    return values.apply(lambda s: s.map(_round)).astype(np.int64)


def clean_gene_symbol(x: object) -> str:
    if pd.isna(x):
        return ""
    return str(x).strip().strip("'").strip('"')


def read_bgi_count_workbook(path: Path) -> pd.DataFrame:
    """Read one BGI Excel workbook and return gene annotation plus count columns.

    The workbooks are expected to contain columns similar to:
    Gene ID, Gene Symbol, Type, <sample> Read Count, ...
    Empty columns are ignored.
    """
    df = pd.read_excel(path, sheet_name=0, engine="openpyxl")
    df = df.dropna(axis=1, how="all")
    rename = {df.columns[0]: "gene_id", df.columns[1]: "gene_symbol", df.columns[2]: "feature_type"}
    df = df.rename(columns=rename)
    df["gene_id"] = df["gene_id"].astype(str).map(clean_gene_symbol)
    df["gene_symbol"] = df["gene_symbol"].map(clean_gene_symbol)
    df["feature_type"] = df["feature_type"].astype(str).map(clean_gene_symbol)
    return df


def build_tissue_matrix(samples: pd.DataFrame, raw_dir: Path, tissue: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build a gene x sample count matrix for one tissue from sample metadata."""
    subset = samples.loc[samples["tissue"].eq(tissue)].copy()
    if subset.empty:
        raise ValueError(f"No samples found for tissue={tissue!r}")

    per_file: dict[str, pd.DataFrame] = {}
    matrices = []
    annotation = None

    for fname, fmeta in subset.groupby("file", sort=False):
        path = raw_dir / fname
        if not path.exists():
            raise FileNotFoundError(f"Missing raw workbook: {path}")
        df = per_file.setdefault(fname, read_bgi_count_workbook(path))

        if annotation is None:
            annotation = df[["gene_id", "gene_symbol", "feature_type"]].copy()
        else:
            if not annotation["gene_id"].equals(df["gene_id"]):
                raise ValueError(f"Gene order mismatch in {fname}; align by gene_id before proceeding.")

        for _, row in fmeta.iterrows():
            col = row["read_count_column"]
            if col not in df.columns:
                available = [c for c in df.columns if "Read Count" in str(c)]
                raise KeyError(f"Column {col!r} not found in {fname}. Available read-count columns: {available}")
            matrices.append(pd.DataFrame({row["sample"]: df[col]}))

    counts = pd.concat([annotation[["gene_id"]]] + matrices, axis=1)
    counts = counts.set_index("gene_id")
    counts = round_half_up_array(counts)
    return counts, annotation.set_index("gene_id")


def read_samples(path: Path) -> pd.DataFrame:
    samples = pd.read_csv(path, sep="\t")
    required = {"sample", "tissue", "sex", "genotype", "file", "read_count_column"}
    missing = required.difference(samples.columns)
    if missing:
        raise ValueError(f"Missing required columns in sample sheet: {sorted(missing)}")
    samples["sex"] = pd.Categorical(samples["sex"], categories=["female", "male"], ordered=False)
    samples["genotype"] = pd.Categorical(samples["genotype"], categories=["control", "mutant"], ordered=False)
    return samples


def prefilter_counts(counts: pd.DataFrame, min_reads: int = 10, min_samples: int = 5) -> pd.DataFrame:
    keep = (counts >= min_reads).sum(axis=1) >= min_samples
    return counts.loc[keep].copy()
