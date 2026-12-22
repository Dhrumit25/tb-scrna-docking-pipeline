from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def make_demo_adata(seed: int = 42) -> ad.AnnData:
    """Create a tiny, clearly synthetic dataset for smoke tests and teaching.

    Three expression programmes are planted so QC, PCA, neighbours, Leiden,
    UMAP, markers and enrichment all have something real to compute. This is
    not TB data and must never be presented as a biological result.
    """
    rng = np.random.default_rng(seed)
    n_cells_per_group = 90
    groups = ["macrophage_like", "t_cell_like", "epithelial_like"]
    marker_genes = {
        "macrophage_like": [f"MAC{i:02d}" for i in range(30)],
        "t_cell_like": [f"TCELL{i:02d}" for i in range(30)],
        "epithelial_like": [f"EPI{i:02d}" for i in range(30)],
    }
    background = [f"GENE{i:03d}" for i in range(260)]
    mito = [f"MT-{i}" for i in range(13)]
    genes = background + sum(marker_genes.values(), []) + mito
    gene_index = {gene: i for i, gene in enumerate(genes)}

    rows: list[np.ndarray] = []
    labels: list[str] = []
    samples: list[str] = []
    for group in groups:
        for cell_no in range(n_cells_per_group):
            counts = rng.poisson(0.55, len(genes)).astype(float)
            for gene in marker_genes[group]:
                counts[gene_index[gene]] += rng.poisson(7.0)
            # A few deliberately poor cells make the QC filters visible.
            if cell_no < 4:
                counts[:] = rng.poisson(0.03, len(genes))
            if 4 <= cell_no < 8:
                for gene in mito:
                    counts[gene_index[gene]] += rng.poisson(25.0)
            rows.append(counts)
            labels.append(group)
            samples.append(f"demo_sample_{(cell_no % 2) + 1}")

    matrix = np.vstack(rows)
    adata = ad.AnnData(sparse.csr_matrix(matrix.astype(np.float32)))
    adata.obs_names = [f"demo_cell_{i:04d}" for i in range(adata.n_obs)]
    adata.var_names = genes
    adata.obs["true_group"] = pd.Categorical(labels)
    adata.obs["sample_id"] = pd.Categorical(samples)
    adata.obs["condition"] = pd.Categorical(
        ["case" if i % 2 == 0 else "control" for i in range(adata.n_obs)]
    )
    adata.uns["demo_warning"] = "Synthetic teaching data; not a biological dataset."
    return adata


def write_demo_gmt(path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "MACROPHAGE_PROGRAMME\tSynthetic macrophage markers\t"
        + "\t".join(f"MAC{i:02d}" for i in range(30)),
        "T_CELL_PROGRAMME\tSynthetic T-cell markers\t"
        + "\t".join(f"TCELL{i:02d}" for i in range(30)),
        "EPITHELIAL_PROGRAMME\tSynthetic epithelial markers\t"
        + "\t".join(f"EPI{i:02d}" for i in range(30)),
        "BACKGROUND_PROGRAMME\tSynthetic background genes\t"
        + "\t".join(f"GENE{i:03d}" for i in range(40)),
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path
