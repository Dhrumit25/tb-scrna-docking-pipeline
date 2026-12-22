from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

from .config import ScrnaConfig
from .enrichment import hypergeometric_enrichment, read_gmt

LOGGER = logging.getLogger(__name__)


def _save_figure(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    LOGGER.info("Wrote %s", path)


def calculate_qc(adata: ad.AnnData, config: ScrnaConfig) -> ad.AnnData:
    """Add per-cell QC metrics without filtering anything yet."""
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("Input AnnData has no cells or no genes")
    adata = adata.copy()
    adata.var["mt"] = [
        str(gene).startswith(config.mito_prefixes) for gene in adata.var_names
    ]
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    return adata


def qc_plots(adata: ad.AnnData, output_dir: Path) -> None:
    metrics = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, metric in zip(axes, metrics, strict=True):
        sns.violinplot(y=adata.obs[metric], ax=ax, inner="quartile", cut=0)
        ax.set_title(metric)
        ax.set_ylabel("")
    _save_figure(fig, output_dir / "qc_violin.png")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    sns.scatterplot(
        data=adata.obs, x="total_counts", y="n_genes_by_counts", s=8, ax=axes[0]
    )
    axes[0].set_title("Library size vs detected genes")
    sns.scatterplot(
        data=adata.obs, x="total_counts", y="pct_counts_mt", s=8, ax=axes[1]
    )
    axes[1].set_title("Library size vs mitochondrial percentage")
    _save_figure(fig, output_dir / "qc_scatter.png")


def filter_cells_and_genes(
    adata: ad.AnnData, config: ScrnaConfig
) -> tuple[ad.AnnData, dict[str, Any]]:
    """Apply transparent QC filters and return before/after counts.

    Low-gene barcodes often contain little usable RNA, extremely high-gene
    barcodes can be multiplets, and a high mitochondrial fraction often marks
    damaged cells. The exact cutoffs remain dataset-specific.
    """
    before_cells, before_genes = adata.n_obs, adata.n_vars
    keep = (
        (adata.obs["n_genes_by_counts"] >= config.min_genes)
        & (adata.obs["n_genes_by_counts"] <= config.max_genes)
        & (adata.obs["pct_counts_mt"] <= config.max_mito_percent)
    )
    filtered = adata[keep].copy()
    if filtered.n_obs < 20:
        raise ValueError(
            f"Only {filtered.n_obs} cells remain after QC. Inspect qc plots and "
            "relax min_genes/max_genes/max_mito_percent for this dataset."
        )
    sc.pp.filter_genes(filtered, min_cells=config.min_cells_per_gene)
    if filtered.n_vars < 50:
        raise ValueError(
            f"Only {filtered.n_vars} genes remain after QC; check the input and filters."
        )
    summary = {
        "cells_before_qc": int(before_cells),
        "cells_after_qc": int(filtered.n_obs),
        "cells_removed": int(before_cells - filtered.n_obs),
        "genes_before_qc": int(before_genes),
        "genes_after_qc": int(filtered.n_vars),
        "mitochondrial_genes_detected": int(filtered.var["mt"].sum()),
    }
    return filtered, summary


def preprocess_and_cluster(adata: ad.AnnData, config: ScrnaConfig) -> ad.AnnData:
    """Normalize, select variable genes, embed, cluster, and compute UMAP."""
    adata = adata.copy()
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=config.target_sum)
    sc.pp.log1p(adata)
    adata.raw = adata

    n_top = min(config.n_top_genes, adata.n_vars)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat")
    if int(adata.var["highly_variable"].sum()) < 10:
        raise ValueError("Too few highly variable genes were detected")
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata_hvg, max_value=10)

    n_pcs = min(config.n_pcs, adata_hvg.n_obs - 1, adata_hvg.n_vars - 1)
    if n_pcs < 2:
        raise ValueError("Not enough cells/genes for PCA")
    sc.tl.pca(adata_hvg, n_comps=n_pcs, random_state=config.random_seed)
    n_neighbors = min(config.n_neighbors, adata_hvg.n_obs - 1)
    sc.pp.neighbors(
        adata_hvg,
        n_neighbors=n_neighbors,
        n_pcs=n_pcs,
        random_state=config.random_seed,
    )
    sc.tl.leiden(
        adata_hvg,
        resolution=config.leiden_resolution,
        random_state=config.random_seed,
        key_added="leiden",
        flavor="leidenalg",
    )
    sc.tl.umap(adata_hvg, random_state=config.random_seed)

    # Keep the full gene matrix for markers/DEG while carrying the embedding
    # and clusters computed from highly variable genes.
    adata.obs["leiden"] = adata_hvg.obs["leiden"].astype(str).astype("category")
    adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
    adata.obsm["X_umap"] = adata_hvg.obsm["X_umap"]
    adata.uns["pca"] = adata_hvg.uns.get("pca", {})
    adata.uns["neighbors"] = adata_hvg.uns.get("neighbors", {})
    adata.obsp["distances"] = adata_hvg.obsp["distances"]
    adata.obsp["connectivities"] = adata_hvg.obsp["connectivities"]
    return adata


def embedding_plots(adata: ad.AnnData, output_dir: Path) -> None:
    coords = pd.DataFrame(
        adata.obsm["X_umap"], columns=["UMAP1", "UMAP2"], index=adata.obs_names
    )
    coords["leiden"] = adata.obs["leiden"].astype(str).to_numpy()
    fig, ax = plt.subplots(figsize=(7, 6))
    sns.scatterplot(
        data=coords, x="UMAP1", y="UMAP2", hue="leiden", s=10, linewidth=0, ax=ax
    )
    ax.set_title("UMAP coloured by Leiden cluster")
    ax.legend(title="Cluster", bbox_to_anchor=(1.02, 1), loc="upper left", markerscale=2)
    _save_figure(fig, output_dir / "umap_leiden.png")

    if "sample_id" in adata.obs:
        coords["sample_id"] = adata.obs["sample_id"].astype(str).to_numpy()
        fig, ax = plt.subplots(figsize=(7, 6))
        sns.scatterplot(
            data=coords, x="UMAP1", y="UMAP2", hue="sample_id", s=10, linewidth=0, ax=ax
        )
        ax.set_title("UMAP coloured by sample")
        ax.legend(title="Sample", bbox_to_anchor=(1.02, 1), loc="upper left", markerscale=2)
        _save_figure(fig, output_dir / "umap_sample.png")

    variance = np.asarray(adata.uns.get("pca", {}).get("variance_ratio", []), dtype=float)
    if variance.size:
        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.plot(np.arange(1, variance.size + 1), variance * 100, marker="o", ms=3)
        ax.set_xlabel("Principal component")
        ax.set_ylabel("Variance explained (%)")
        ax.set_title("PCA variance explained")
        _save_figure(fig, output_dir / "pca_variance.png")


def rank_markers(
    adata: ad.AnnData, groupby: str = "leiden", top_n: int = 25
) -> pd.DataFrame:
    if groupby not in adata.obs:
        raise ValueError(f"Metadata column not found: {groupby}")
    if adata.obs[groupby].nunique() < 2:
        raise ValueError(f"Need at least two groups in {groupby} for marker analysis")
    sc.tl.rank_genes_groups(
        adata,
        groupby=groupby,
        method="wilcoxon",
        key_added="rank_genes_groups",
        use_raw=True,
    )
    markers = sc.get.rank_genes_groups_df(adata, group=None, key="rank_genes_groups")
    markers = markers.rename(columns={"group": groupby})
    return (
        markers.sort_values([groupby, "pvals_adj", "scores"], ascending=[True, True, False])
        .groupby(groupby, observed=True)
        .head(top_n)
        .reset_index(drop=True)
    )


def compare_groups(
    adata: ad.AnnData, config: ScrnaConfig
) -> pd.DataFrame | None:
    if not (config.groupby and config.group_a and config.group_b):
        return None
    if config.groupby not in adata.obs:
        raise ValueError(f"Metadata column not found: {config.groupby}")
    present = set(adata.obs[config.groupby].astype(str))
    missing = {config.group_a, config.group_b} - present
    if missing:
        raise ValueError(f"Groups not present in {config.groupby}: {sorted(missing)}")
    subset = adata[
        adata.obs[config.groupby].astype(str).isin([config.group_a, config.group_b])
    ].copy()
    subset.obs["_comparison"] = subset.obs[config.groupby].astype(str).astype("category")
    sc.tl.rank_genes_groups(
        subset,
        groupby="_comparison",
        groups=[config.group_a],
        reference=config.group_b,
        method="wilcoxon",
        key_added="group_deg",
        use_raw=True,
    )
    result = sc.get.rank_genes_groups_df(
        subset, group=config.group_a, key="group_deg"
    )
    result.insert(0, "comparison", f"{config.group_a}_vs_{config.group_b}")
    return result.sort_values(["pvals_adj", "scores"], ascending=[True, False])


def marker_heatmap(adata: ad.AnnData, markers: pd.DataFrame, output_dir: Path) -> None:
    # Take markers round-robin by cluster. Taking the first 30 rows would
    # show almost only the first cluster because the marker table is grouped.
    top_genes: list[str] = []
    by_cluster = [
        group["names"].astype(str).tolist()
        for _, group in markers.groupby("leiden", observed=True, sort=True)
    ]
    rank = 0
    while len(top_genes) < 30 and any(rank < len(group) for group in by_cluster):
        for group in by_cluster:
            if rank >= len(group):
                continue
            gene = group[rank]
            if gene in adata.var_names and gene not in top_genes:
                top_genes.append(gene)
            if len(top_genes) >= 30:
                break
        rank += 1
    if not top_genes:
        return
    # Display each cluster's markers together rather than in selection order.
    selected = set(top_genes)
    top_genes = [
        gene for group in by_cluster for gene in group if gene in selected
    ]
    matrix = adata[:, top_genes].X
    if hasattr(matrix, "toarray"):
        matrix = matrix.toarray()
    frame = pd.DataFrame(np.asarray(matrix), columns=top_genes)
    frame["leiden"] = adata.obs["leiden"].astype(str).to_numpy()
    means = frame.groupby("leiden", observed=True).mean(numeric_only=True)
    # Z-score each gene across clusters so patterns are visible despite very
    # different absolute expression levels.
    scaled = (means - means.mean()) / means.std(ddof=0).replace(0, 1)
    fig, ax = plt.subplots(figsize=(max(8, len(top_genes) * 0.35), 5))
    sns.heatmap(scaled, cmap="vlag", center=0, ax=ax)
    ax.set_title("Mean marker expression by Leiden cluster (gene-wise z-score)")
    ax.set_xlabel("Gene")
    ax.set_ylabel("Cluster")
    _save_figure(fig, output_dir / "marker_heatmap.png")


def run_scrna(
    adata: ad.AnnData, output_dir: str | Path, config: ScrnaConfig
) -> dict[str, Any]:
    """Run QC through markers/DEG/enrichment and write a complete result set."""
    config.validate()
    output_dir = Path(output_dir)
    figures = output_dir / "figures"
    tables = output_dir / "tables"
    figures.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)

    LOGGER.info("Input: %s cells x %s genes", adata.n_obs, adata.n_vars)
    with_qc = calculate_qc(adata, config)
    with_qc.obs.to_csv(tables / "cell_qc_before_filtering.csv")
    qc_plots(with_qc, figures)

    filtered, summary = filter_cells_and_genes(with_qc, config)
    LOGGER.info("After QC: %s cells x %s genes", filtered.n_obs, filtered.n_vars)
    processed = preprocess_and_cluster(filtered, config)
    embedding_plots(processed, figures)

    cluster_counts = (
        processed.obs["leiden"].value_counts().sort_index().rename_axis("leiden")
    )
    cluster_counts.rename("cells").to_csv(tables / "cluster_counts.csv")
    processed.obs.to_csv(tables / "cell_metadata_processed.csv")

    markers = rank_markers(processed, "leiden", config.marker_top_n)
    markers.to_csv(tables / "cluster_markers.csv", index=False)
    marker_heatmap(processed, markers, figures)

    deg = compare_groups(processed, config)
    if deg is not None:
        deg.to_csv(tables / "group_deg.csv", index=False)

    enrichment_status = "not_requested"
    if config.enrichment_gmt:
        query_source = deg if deg is not None else markers
        significant = query_source[
            (query_source["pvals_adj"] < 0.05) & (query_source["logfoldchanges"] > 0)
        ].sort_values("pvals_adj")
        query = significant["names"].astype(str).head(config.enrichment_top_n).tolist()
        if not query:
            query = query_source["names"].astype(str).head(config.enrichment_top_n).tolist()
        enrichment = hypergeometric_enrichment(
            query,
            processed.var_names.astype(str).tolist(),
            read_gmt(config.enrichment_gmt),
        )
        enrichment.to_csv(tables / "enrichment.csv", index=False)
        enrichment_status = f"completed_{len(enrichment)}_terms"

    processed.uns["pipeline_config"] = config.to_dict()
    processed.uns["pipeline_summary"] = summary
    processed.write_h5ad(output_dir / "processed.h5ad")

    summary.update(
        {
            "clusters": int(processed.obs["leiden"].nunique()),
            "marker_rows": int(len(markers)),
            "group_deg_rows": int(len(deg)) if deg is not None else 0,
            "enrichment": enrichment_status,
            "config": config.to_dict(),
            "outputs": {
                "processed_h5ad": "processed.h5ad",
                "figures": sorted(p.name for p in figures.glob("*.png")),
                "tables": sorted(p.name for p in tables.glob("*.csv")),
            },
        }
    )
    (output_dir / "run_summary.json").write_text(
        json.dumps(summary, indent=2, default=str) + "\n", encoding="utf-8"
    )
    return summary
