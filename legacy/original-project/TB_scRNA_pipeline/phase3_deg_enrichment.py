"""Phase 3: clean macrophage-state DEG, GO, KEGG, Reactome, and host-response prioritization.

This is state-level exploratory analysis, not a donor-level TB-versus-control test.
It uses only the cleaned Phase 2 macrophage object.
"""
from __future__ import annotations
from pathlib import Path
import numba
_original_njit = numba.njit
def _no_disk_cache(*args, **kwargs):
    kwargs["cache"] = False
    return _original_njit(*args, **kwargs)
numba.njit = _no_disk_cache
import scanpy as sc
import pandas as pd
numba.njit = _original_njit
import gseapy as gp

PROJECT_ROOT = Path(__file__).resolve().parents[1]
INPUT = PROJECT_ROOT / "phase2_macrophage_results" / "06_clean_macrophages" / "phase2_clean_macrophage_reclustered.h5ad"
OUT = PROJECT_ROOT / "phase3_deg_enrichment_results"
FDR = 0.05
MIN_LOGFC = 0.25
STATE_NAMES = {
    "0": "C1Q_CD163_tissue_macrophage",
    "1": "SPP1_ITGAX_inflammatory_macrophage",
    "2": "inflammatory_monocyte_like",
    "3": "MARCO_FABP4_alveolar_macrophage",
}
LIBRARIES = ["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"]

def enrich(genes: list[str], state: str, folder: Path) -> None:
    """Save each database separately; leave a clear status file if Enrichr is unavailable."""
    if len(genes) < 10:
        (folder / f"{state}_status.txt").write_text("Too few positive DEGs for enrichment.\n")
        return
    try:
        result = gp.enrichr(gene_list=genes[:200], gene_sets=LIBRARIES, organism="human", outdir=None, no_plot=True)
        result.results.to_csv(folder / f"{state}_GO_KEGG_Reactome_enrichment.csv", index=False)
    except Exception as exc:
        (folder / f"{state}_status.txt").write_text(f"Enrichment did not complete: {exc}\n")

def main() -> None:
    if not INPUT.exists():
        raise FileNotFoundError(f"Clean Phase 2 object not found: {INPUT}")
    deg_dir, enr_dir, target_dir = OUT / "01_deg", OUT / "02_enrichment", OUT / "03_host_response_prioritization"
    for d in (deg_dir, enr_dir, target_dir): d.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(INPUT)
    adata.obs["macrophage_state"] = adata.obs["clean_macrophage_leiden"].astype(str).map(STATE_NAMES)
    if adata.obs["macrophage_state"].isna().any():
        raise ValueError("A clean macrophage cluster is missing an annotation.")

    # Wilcoxon is suitable for exploratory cell-state marker ranking. We request
    # detection fractions, retain the complete table, and apply explicit filters.
    sc.tl.rank_genes_groups(adata, groupby="macrophage_state", method="wilcoxon", use_raw=True,
                            reference="rest", pts=True, tie_correct=True)
    all_deg = sc.get.rank_genes_groups_df(adata, group=None)
    all_deg.to_csv(deg_dir / "all_macrophage_state_DEG_wilcoxon.csv", index=False)
    significant = all_deg[(all_deg["pvals_adj"] < FDR) & (all_deg["logfoldchanges"] > MIN_LOGFC)].copy()
    significant.to_csv(deg_dir / "significant_upregulated_macrophage_state_DEGs.csv", index=False)
    pd.crosstab(adata.obs["macrophage_state"], adata.obs["sample_id"]).to_csv(deg_dir / "state_by_sample_cell_counts.csv")

    for state in sorted(adata.obs["macrophage_state"].unique()):
        genes = significant.loc[significant["group"].astype(str) == state, "names"].dropna().drop_duplicates().tolist()
        pd.DataFrame({"gene": genes}).to_csv(enr_dir / f"{state}_input_DEGs.csv", index=False)
        enrich(genes, state, enr_dir)

    # This is deliberately a host-response shortlist, not a microbial docking
    # target list. Human DEG genes cannot be substituted for M. tuberculosis
    # protein targets such as InhA or EthR.
    spp1_state = "SPP1_ITGAX_inflammatory_macrophage"
    target = significant[significant["group"].astype(str) == spp1_state].copy()
    target["priority_score"] = target["logfoldchanges"].clip(lower=0) * (-target["pvals_adj"].clip(lower=1e-300).map(__import__("math").log10))
    target["interpretation"] = "Host macrophage-state candidate for literature/druggability review; not a direct M. tuberculosis docking target."
    target.sort_values("priority_score", ascending=False).head(100).to_csv(
        target_dir / "SPP1_inflammatory_host_response_candidates_for_review.csv", index=False
    )
    (target_dir / "READ_ME_FIRST.txt").write_text(
        "These are human host-response genes from the SPP1+ macrophage state.\n"
        "They require literature, safety, and druggability review. They must not be docked to InhA/EthR.\n"
        "InhA/EthR docking uses M. tuberculosis protein structures and a separate FDA-drug library.\n"
    )
    adata.write(OUT / "phase3_clean_macrophage_states_with_DEG.h5ad")
    print(f"Phase 3 complete. Results: {OUT}")

if __name__ == "__main__":
    main()
