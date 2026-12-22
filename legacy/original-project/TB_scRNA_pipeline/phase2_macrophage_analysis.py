"""Phase 2: conservative macrophage-state analysis of GSE296399.

Inputs are the Phase 1 AnnData files. Outputs are written to a new directory,
so Phase 1 remains unchanged. This is exploratory state analysis; it does not
compare disease groups because verified donor/condition metadata are absent.
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib
import numba

# Local Windows workaround: retain Numba JIT but prevent a disk-cache hang while
# Scanpy imports its sparse-array helpers.
_original_njit = numba.njit


def _njit_without_disk_cache(*args, **kwargs):
    kwargs["cache"] = False
    return _original_njit(*args, **kwargs)


numba.njit = _njit_without_disk_cache
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

numba.njit = _original_njit

try:
    import gseapy as gp
except ImportError:
    gp = None


PROJECT_ROOT = Path(__file__).resolve().parents[1]
PHASE1_DIR = PROJECT_ROOT / "phase1_results"
RESULTS_DIR = PROJECT_ROOT / "phase2_macrophage_results"
FULL_OBJECT = PHASE1_DIR / "04_objects" / "phase1_integrated_unannotated.h5ad"
COUNTS_OBJECT = PHASE1_DIR / "04_objects" / "phase1_after_qc_before_normalization.h5ad"
RANDOM_SEED = 42

# These labels were assigned from multiple independent markers in the Phase 1
# Wilcoxon table. Cluster 7 is cycling but lineage-uncertain, so it is excluded.
CLUSTER_ANNOTATION = {
    "0": ("T cell-like (IL7R/GZMA)", "high", "TRAC, ZAP70, CD2, IL7R, GZMA"),
    "1": ("SPP1+ IDO1+ inflammatory myeloid", "high", "LYZ, ITGAX, SPP1, IDO1, GPNMB, C1QC"),
    "2": ("Alveolar type 2 epithelial-like", "high", "SFTPA1, SFTPB, SFTPC, SFTPD, ABCA3"),
    "3": ("C1Q/APOC1 macrophage-like", "high", "C1QA, C1QB, C1QC, APOE, APOC1, CD163"),
    "4": ("Fibroblast-like", "high", "COL1A1, COL1A2, COL3A1, DCN, LUM"),
    "5": ("Vascular endothelial-like", "high", "VWF, PECAM1, CDH5, KDR, EGFL7"),
    "6": ("Alveolar type 1 epithelial-like", "medium", "AGER, GPRC5A, CAV1, AQP4, HOPX"),
    "7": ("Cycling immune-like; lineage uncertain", "medium", "MKI67, TOP2A, LSP1, CORO1A"),
    "8": ("Plasma cell-like", "high", "MZB1, XBP1, JCHAIN, IGKC, SDC1"),
    "9": ("Regulatory T cell-like", "high", "TRAC, FOXP3, CTLA4, IL2RA, TIGIT"),
    "10": ("MARCO/FABP4 alveolar macrophage-like", "high", "MARCO, FABP4, PPARG, MRC1, APOE, C1QA"),
    "11": ("Neutrophil-like", "high", "S100A8, S100A9, CSF3R, FPR1, MMP25"),
    "12": ("B cell-like", "high", "MS4A1, CD79A, CD79B, CD37, CD74"),
    "13": ("Mast cell-like", "high", "KIT, TPSG1, CPA3, HDC, MS4A2"),
    "14": ("Lymphatic endothelial-like", "high", "CCL21, FLT4, PROX1, LYVE1, PDPN"),
    "15": ("Ciliated epithelial-like", "high", "FOXJ1, TPPP3, RSPH1, DNAAF1, DNAI1"),
}

MACROPHAGE_PARENT_CLUSTERS = ["1", "3", "10"]
PARENT_STATE_LABELS = {
    "1": "SPP1_IDO1_inflammatory_myeloid",
    "3": "C1Q_APOC1_macrophage",
    "10": "MARCO_FABP4_alveolar_macrophage",
}

MACROPHAGE_MARKERS = [
    "SPP1", "IDO1", "ITGAX", "LYZ", "LST1", "TYROBP", "FCER1G", "CTSD", "CTSB",
    "C1QA", "C1QB", "C1QC", "APOE", "APOC1", "GPNMB", "LGALS3", "CD163",
    "MARCO", "FABP4", "PPARG", "MRC1", "OLR1", "S100A8", "S100A9", "FCN1",
    "HLA-DRA", "CD74", "IFITM3", "IL1B", "TNF",
]


def save_figure(path: Path) -> None:
    plt.savefig(path, bbox_inches="tight", dpi=300)
    plt.close()


def make_directories() -> dict[str, Path]:
    folders = {
        "annotation": RESULTS_DIR / "01_annotation",
        "macrophage": RESULTS_DIR / "02_macrophage_reclustering",
        "de": RESULTS_DIR / "03_state_marker_genes",
        "enrichment": RESULTS_DIR / "04_enrichment",
        "objects": RESULTS_DIR / "05_objects",
    }
    for folder in folders.values():
        folder.mkdir(parents=True, exist_ok=True)
    return folders


def export_annotation_table(folder: Path) -> None:
    rows = [
        {"leiden_cluster": cluster, "proposed_label": label, "confidence": confidence, "supporting_markers": markers,
         "included_in_macrophage_subset": cluster in MACROPHAGE_PARENT_CLUSTERS}
        for cluster, (label, confidence, markers) in CLUSTER_ANNOTATION.items()
    ]
    pd.DataFrame(rows).sort_values("leiden_cluster", key=lambda x: x.astype(int)).to_csv(
        folder / "phase1_cluster_annotation.csv", index=False
    )


def enrich_state_markers(markers: pd.DataFrame, state: str, outdir: Path) -> None:
    """Run Enrichr only for a macrophage-state marker list; never silently fail."""
    status_path = outdir / f"{state}_enrichment_status.txt"
    genes = markers.loc[
        (markers["group"].astype(str) == state)
        & (markers["pvals_adj"] < 0.05)
        & (markers["logfoldchanges"] > 0.25),
        "names",
    ].dropna().drop_duplicates().head(200).tolist()
    if len(genes) < 10:
        status_path.write_text("Too few positive marker genes for enrichment.\n")
        return
    if gp is None:
        status_path.write_text("gseapy is not installed; enrichment was not run.\n")
        return
    try:
        result = gp.enrichr(
            gene_list=genes,
            gene_sets=["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"],
            organism="human",
            outdir=None,
            no_plot=True,
        )
        result.results.to_csv(outdir / f"{state}_enrichment.csv", index=False)
        status_path.unlink(missing_ok=True)
    except Exception as error:  # Network/service failures should be visible.
        status_path.write_text(f"Enrichment did not complete: {error}\n")


def main() -> None:
    folders = make_directories()
    if not FULL_OBJECT.exists() or not COUNTS_OBJECT.exists():
        raise FileNotFoundError("Required Phase 1 AnnData objects were not found.")

    # This object contains the Phase 1 clusters and enables a transparent full-data annotation.
    full = sc.read_h5ad(FULL_OBJECT)
    full.obs["cell_type_broad"] = full.obs["leiden"].astype(str).map(lambda x: CLUSTER_ANNOTATION[x][0])
    full.obs["annotation_confidence"] = full.obs["leiden"].astype(str).map(lambda x: CLUSTER_ANNOTATION[x][1])
    full.write(folders["objects"] / "phase2_full_dataset_annotated.h5ad")
    export_annotation_table(folders["annotation"])

    # Start again from the saved post-QC count matrix, not the scaled HVG matrix.
    # This preserves all genes for correct macrophage-specific HVG selection.
    counts = sc.read_h5ad(COUNTS_OBJECT)
    counts.obs["leiden_parent"] = full.obs.loc[counts.obs_names, "leiden"].astype(str)
    counts.obs["cell_type_broad"] = counts.obs["leiden_parent"].map(lambda x: CLUSTER_ANNOTATION[x][0])
    counts.obs["macrophage_parent_state"] = counts.obs["leiden_parent"].map(PARENT_STATE_LABELS).fillna("not_macrophage")
    mac = counts[counts.obs["leiden_parent"].isin(MACROPHAGE_PARENT_CLUSTERS)].copy()
    if mac.n_obs < 100:
        raise ValueError("Macrophage subset is unexpectedly small; stop and inspect the Phase 1 annotations.")

    mac.layers["counts"] = mac.X.copy()
    mac.write(folders["objects"] / "phase2_macrophage_counts_before_normalization.h5ad")
    sc.pp.normalize_total(mac, target_sum=1e4)
    sc.pp.log1p(mac)
    sc.pp.highly_variable_genes(mac, n_top_genes=min(2000, mac.n_vars), batch_key="sample_id", flavor="seurat")
    mac.raw = mac
    mac = mac[:, mac.var["highly_variable"]].copy()
    sc.pp.scale(mac, max_value=10)
    n_pcs = min(40, mac.n_obs - 1, mac.n_vars - 1)
    sc.tl.pca(mac, n_comps=n_pcs, svd_solver="arpack", random_state=RANDOM_SEED)

    representation = "X_pca"
    try:
        sc.external.pp.harmony_integrate(mac, key="sample_id", basis="X_pca", adjusted_basis="X_pca_harmony")
        representation = "X_pca_harmony"
    except (ImportError, ModuleNotFoundError) as error:
        (folders["macrophage"] / "integration_status.txt").write_text(
            f"Harmony unavailable; used uncorrected PCA. Reason: {error}\n"
        )

    sc.pp.neighbors(mac, n_neighbors=min(15, mac.n_obs - 1), n_pcs=min(30, n_pcs), use_rep=representation, random_state=RANDOM_SEED)
    sc.tl.leiden(mac, resolution=0.45, key_added="macrophage_leiden", random_state=RANDOM_SEED)
    sc.tl.umap(mac, random_state=RANDOM_SEED)
    sc.pl.umap(mac, color=["sample_id", "leiden_parent", "macrophage_parent_state", "macrophage_leiden"], show=False)
    save_figure(folders["macrophage"] / "macrophage_umap.png")

    present_markers = [gene for gene in MACROPHAGE_MARKERS if gene in mac.raw.var_names]
    sc.pl.dotplot(mac, present_markers, groupby="macrophage_leiden", use_raw=True, show=False)
    save_figure(folders["macrophage"] / "macrophage_state_marker_dotplot.png")

    # Exploratory state markers: cells are not independent biological replicates.
    sc.tl.rank_genes_groups(mac, groupby="macrophage_leiden", method="wilcoxon", use_raw=True)
    macrophage_markers = sc.get.rank_genes_groups_df(mac, group=None)
    macrophage_markers.to_csv(folders["de"] / "macrophage_recluster_markers_wilcoxon.csv", index=False)
    sc.tl.rank_genes_groups(mac, groupby="macrophage_parent_state", reference="rest", method="wilcoxon", use_raw=True)
    parent_markers = sc.get.rank_genes_groups_df(mac, group=None)
    parent_markers.to_csv(folders["de"] / "macrophage_parent_state_markers_wilcoxon.csv", index=False)

    for state in sorted(mac.obs["macrophage_parent_state"].unique()):
        enrich_state_markers(parent_markers, state, folders["enrichment"])

    mac.uns["phase2_parameters"] = {
        "macrophage_parent_clusters": MACROPHAGE_PARENT_CLUSTERS,
        "integration_representation": representation,
        "warning": "State marker tests are exploratory and are not donor-level condition comparisons.",
    }
    mac.write(folders["objects"] / "phase2_macrophage_reclustered.h5ad")
    print(f"Phase 2 completed. Results: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
