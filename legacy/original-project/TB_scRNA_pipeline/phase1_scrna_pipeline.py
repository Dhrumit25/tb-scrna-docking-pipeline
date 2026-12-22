"""Phase 1: multi-sample scRNA-seq processing for GSE296399.

Run with the Python environment where Scanpy and Scrublet are installed:
    python phase1_scrna_pipeline.py

This script deliberately does *not* guess clinical labels for the four samples.
Add verified GEO metadata to SAMPLE_METADATA before performing any condition-wise
comparison or claiming a biological difference between samples.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path

import matplotlib
import numba

# Give Numba a small, explicit, writable cache. If Scanpy hangs during import,
# repair the local Scanpy/Numba environment instead of disabling Numba JIT:
# Scanpy's sparse normalization requires it.
PROJECT_ROOT = Path(__file__).resolve().parents[1]
NUMBA_CACHE_DIR = PROJECT_ROOT / "phase1_results" / ".numba_cache"
os.environ.setdefault("NUMBA_CACHE_DIR", str(NUMBA_CACHE_DIR))

# Work around a local Windows Numba disk-cache hang while retaining JIT itself.
# This only affects functions declared as Scanpy imports; it does not change the
# numerical method. Restore the original decorator immediately afterward.
_original_njit = numba.njit


def _njit_without_disk_cache(*args, **kwargs):
    kwargs["cache"] = False
    return _original_njit(*args, **kwargs)


numba.njit = _njit_without_disk_cache

matplotlib.use("Agg")  # Save figures without opening interactive windows.
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scrublet as scr

numba.njit = _original_njit


# -----------------------------------------------------------------------------
# Configuration: review these values after examining the generated QC figures.
# -----------------------------------------------------------------------------
DATA_DIR = PROJECT_ROOT / "GSE296399_RAW"
RESULTS_DIR = PROJECT_ROOT / "phase1_results"

SAMPLE_METADATA = {
    # Do not replace "unknown" until the label has been verified from GEO.
    "10S_5513_H3": {"condition": "unknown"},
    "10S_5513_H6": {"condition": "unknown"},
    "SP16_002655_A3": {"condition": "unknown"},
    "SP16_040417_B3": {"condition": "unknown"},
}

# These are starting thresholds, not universal biological truths. Inspect the
# per-sample QC plots and change them only with a recorded reason.
MIN_GENES = 300
MAX_GENES = 6500
MAX_MT_PERCENT = 15.0
MIN_CELLS_PER_GENE = 3
EXPECTED_DOUBLET_RATE = 0.06
N_TOP_HVGS = 3000
LEIDEN_RESOLUTION = 0.5
RANDOM_SEED = 42

# Used for interpretation, not automatic annotation. A cluster needs several
# coherent markers before it should be assigned a cell-type label.
MARKER_PANEL = {
    "macrophage_monocyte": ["LYZ", "LST1", "TYROBP", "FCER1G", "CTSD", "C1QA", "C1QB", "C1QC"],
    "spp1_macrophage": ["SPP1", "APOC1", "APOE", "LGALS3", "GPNMB", "CTSB"],
    "t_cell": ["CD3D", "CD3E", "TRAC", "IL7R", "NKG7"],
    "b_cell": ["MS4A1", "CD79A", "CD74", "HLA-DRA"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19"],
}


def setup_output_directories() -> dict[str, Path]:
    """Create a predictable result structure, keeping code and results separate."""
    folders = {
        "qc": RESULTS_DIR / "01_qc",
        "integration": RESULTS_DIR / "02_integration",
        "markers": RESULTS_DIR / "03_markers",
        "objects": RESULTS_DIR / "04_objects",
    }
    for folder in folders.values():
        folder.mkdir(parents=True, exist_ok=True)
    return folders


def save_current_figure(path: Path) -> None:
    plt.savefig(path, bbox_inches="tight", dpi=300)
    plt.close()


def load_and_qc_one_sample(sample_id: str, folders: dict[str, Path]) -> sc.AnnData:
    """Load one 10x folder, record pre-filter QC, filter, and call doublets."""
    sample_path = DATA_DIR / sample_id
    required_files = [sample_path / name for name in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")]
    missing = [str(path) for path in required_files if not path.exists()]
    if missing:
        raise FileNotFoundError(f"{sample_id} is not a complete 10x matrix. Missing: {missing}")

    adata = sc.read_10x_mtx(sample_path, var_names="gene_symbols", cache=False)
    adata.var_names_make_unique()
    adata.obs_names = [f"{sample_id}_{barcode}" for barcode in adata.obs_names]
    adata.obs["sample_id"] = sample_id
    for column, value in SAMPLE_METADATA[sample_id].items():
        adata.obs[column] = value

    # Human mitochondrial genes conventionally start with MT-.
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    qc_before = adata.obs[["sample_id", "n_genes_by_counts", "total_counts", "pct_counts_mt"]].copy()
    qc_before.to_csv(folders["qc"] / f"{sample_id}_cell_qc_before_filtering.csv")
    sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"], jitter=0.25, multi_panel=True, show=False)
    save_current_figure(folders["qc"] / f"{sample_id}_violin_before_filtering.png")
    sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt", show=False)
    save_current_figure(folders["qc"] / f"{sample_id}_scatter_before_filtering.png")

    cells_before = adata.n_obs
    # Boolean indexing is clearer than several filters and records exactly what
    # was removed. Counts are still unmodified at this point.
    keep_cells = (
        (adata.obs["n_genes_by_counts"] >= MIN_GENES)
        & (adata.obs["n_genes_by_counts"] <= MAX_GENES)
        & (adata.obs["pct_counts_mt"] <= MAX_MT_PERCENT)
    )
    adata = adata[keep_cells].copy()
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)
    if adata.n_obs < 50:
        raise ValueError(f"{sample_id}: only {adata.n_obs} cells remain after QC; review thresholds before continuing.")

    # Save untouched filtered counts for later checks and count-aware tools.
    adata.layers["counts"] = adata.X.copy()
    scrub = scr.Scrublet(adata.layers["counts"], expected_doublet_rate=EXPECTED_DOUBLET_RATE)
    doublet_scores, predicted_doublets = scrub.scrub_doublets(
        min_counts=2, min_cells=3, min_gene_variability_pctl=85, n_prin_comps=30
    )
    adata.obs["doublet_score"] = doublet_scores
    adata.obs["predicted_doublet"] = predicted_doublets
    adata = adata[~adata.obs["predicted_doublet"]].copy()
    if adata.n_obs < 50:
        raise ValueError(f"{sample_id}: fewer than 50 singlets remain; do not continue without reviewing QC.")

    summary = pd.DataFrame(
        [{
            "sample_id": sample_id,
            "cells_before_qc": cells_before,
            "cells_after_basic_qc": int(keep_cells.sum()),
            "predicted_doublets_removed": int(predicted_doublets.sum()),
            "cells_after_doublet_removal": adata.n_obs,
            "genes_after_filtering": adata.n_vars,
        }]
    )
    summary.to_csv(folders["qc"] / f"{sample_id}_qc_summary.csv", index=False)
    return adata


def main() -> None:
    folders = setup_output_directories()
    logging.basicConfig(filename=RESULTS_DIR / "phase1_run.log", level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    logging.info("Phase 1 started")

    if not DATA_DIR.exists():
        raise FileNotFoundError(f"DATA_DIR does not exist: {DATA_DIR}")
    sample_ids = list(SAMPLE_METADATA)
    print(f"Loading {len(sample_ids)} samples: {', '.join(sample_ids)}")
    processed_samples = [load_and_qc_one_sample(sample_id, folders) for sample_id in sample_ids]

    # Concatenation preserves the per-sample counts layer and sample identity.
    adata = sc.concat(processed_samples, join="outer", label="sample_id", keys=sample_ids, index_unique=None, fill_value=0)
    adata.obs["sample_id"] = adata.obs["sample_id"].astype(str)
    adata.layers["counts"] = adata.layers["counts"].copy()
    adata.write(folders["objects"] / "phase1_after_qc_before_normalization.h5ad")

    # Standard normalization and feature selection. .raw retains all normalized
    # genes for marker plots and differential expression after HVG subsetting.
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=N_TOP_HVGS, batch_key="sample_id", flavor="seurat")
    sc.pl.highly_variable_genes(adata, show=False)
    save_current_figure(folders["integration"] / "highly_variable_genes.png")
    adata.raw = adata
    adata = adata[:, adata.var["highly_variable"]].copy()

    sc.pp.scale(adata, max_value=10)
    n_pcs = min(50, adata.n_obs - 1, adata.n_vars - 1)
    if n_pcs < 2:
        raise ValueError("Too few cells or highly variable genes for PCA.")
    sc.tl.pca(adata, n_comps=n_pcs, svd_solver="arpack", random_state=RANDOM_SEED)
    sc.pl.pca_variance_ratio(adata, n_pcs=n_pcs, log=False, show=False)
    save_current_figure(folders["integration"] / "pca_variance_ratio.png")

    # Harmony is optional. Falling back to uncorrected PCA is explicit in the log
    # so it can never be mistaken for batch-corrected integration.
    representation = "X_pca"
    try:
        sc.external.pp.harmony_integrate(adata, key="sample_id", basis="X_pca", adjusted_basis="X_pca_harmony")
        representation = "X_pca_harmony"
        logging.info("Harmony batch correction completed")
    except (ImportError, ModuleNotFoundError) as error:
        logging.warning("Harmony unavailable; using uncorrected PCA. Install harmonypy to enable it. %s", error)
        print("Harmony not installed: continuing with uncorrected PCA. Install harmonypy before final analysis.")

    n_neighbors = min(15, adata.n_obs - 1)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=min(30, n_pcs), use_rep=representation, random_state=RANDOM_SEED)
    sc.tl.leiden(adata, resolution=LEIDEN_RESOLUTION, key_added="leiden", random_state=RANDOM_SEED)
    sc.tl.umap(adata, random_state=RANDOM_SEED)
    sc.pl.umap(adata, color=["sample_id", "leiden"], show=False)
    save_current_figure(folders["integration"] / "umap_by_sample_and_cluster.png")

    available_markers = sorted({gene for genes in MARKER_PANEL.values() for gene in genes if gene in adata.raw.var_names})
    sc.pl.dotplot(adata, available_markers, groupby="leiden", use_raw=True, show=False)
    save_current_figure(folders["markers"] / "cell_type_marker_dotplot.png")
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=True)
    sc.get.rank_genes_groups_df(adata, group=None).to_csv(folders["markers"] / "cluster_markers_wilcoxon.csv", index=False)

    cluster_by_sample = pd.crosstab(adata.obs["leiden"], adata.obs["sample_id"])
    cluster_by_sample.to_csv(folders["markers"] / "cluster_composition_by_sample.csv")
    adata.uns["phase1_parameters"] = {
        "min_genes": MIN_GENES, "max_genes": MAX_GENES, "max_mt_percent": MAX_MT_PERCENT,
        "expected_doublet_rate": EXPECTED_DOUBLET_RATE, "integration_representation": representation,
    }
    adata.write(folders["objects"] / "phase1_integrated_unannotated.h5ad")
    print(f"Finished. Review results in: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
