from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def _make_unique(adata: ad.AnnData) -> ad.AnnData:
    adata.obs_names_make_unique()
    adata.var_names_make_unique()
    return adata


def _is_10x_dir(path: Path) -> bool:
    names = {p.name for p in path.iterdir()} if path.is_dir() else set()
    return "matrix.mtx.gz" in names or "matrix.mtx" in names


def load_10x_sample(path: Path, sample_id: str | None = None) -> ad.AnnData:
    if not _is_10x_dir(path):
        raise ValueError(
            f"{path} is not a 10x directory; expected matrix.mtx(.gz), "
            "barcodes.tsv(.gz), and features.tsv(.gz) or genes.tsv(.gz)"
        )
    adata = sc.read_10x_mtx(path, var_names="gene_symbols", cache=False)
    adata.obs["sample_id"] = sample_id or path.name
    adata.obs_names = [f"{adata.obs['sample_id'].iloc[0]}:{name}" for name in adata.obs_names]
    return _make_unique(adata)


def load_counts_csv(path: Path, orientation: str = "genes_by_cells") -> ad.AnnData:
    """Load a count CSV.

    ``genes_by_cells`` is the common export layout: genes are rows and cells
    are columns. Use ``cells_by_genes`` when each row is already a cell.
    """
    frame = pd.read_csv(path, index_col=0)
    if frame.empty:
        raise ValueError(f"Count matrix is empty: {path}")
    if orientation == "genes_by_cells":
        frame = frame.T
    elif orientation != "cells_by_genes":
        raise ValueError("orientation must be genes_by_cells or cells_by_genes")
    numeric = frame.apply(pd.to_numeric, errors="coerce")
    if numeric.isna().any().any():
        raise ValueError("Count CSV contains missing or non-numeric values")
    if (numeric.to_numpy() < 0).any():
        raise ValueError("Count CSV contains negative counts")
    adata = ad.AnnData(sparse.csr_matrix(numeric.to_numpy(dtype=np.float32)))
    adata.obs_names = numeric.index.astype(str)
    adata.var_names = numeric.columns.astype(str)
    adata.obs["sample_id"] = path.stem
    return _make_unique(adata)


def load_input(path: str | Path, csv_orientation: str = "genes_by_cells") -> ad.AnnData:
    """Load .h5ad, .csv, one 10x directory, or a parent of 10x samples."""
    path = Path(path).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"Input not found: {path}")
    if path.is_file():
        suffix = path.suffix.lower()
        if suffix == ".h5ad":
            return _make_unique(sc.read_h5ad(path))
        if suffix == ".csv":
            return load_counts_csv(path, csv_orientation)
        raise ValueError("Supported file inputs are .h5ad and .csv")
    if _is_10x_dir(path):
        return load_10x_sample(path)

    sample_dirs = sorted(p for p in path.iterdir() if p.is_dir() and _is_10x_dir(p))
    if not sample_dirs:
        raise ValueError(
            f"No 10x sample directories found under {path}. Expected either a "
            "single 10x folder or one subfolder per sample."
        )
    parts = [load_10x_sample(sample_dir) for sample_dir in sample_dirs]
    combined = ad.concat(parts, join="outer", fill_value=0, merge="same")
    return _make_unique(combined)
