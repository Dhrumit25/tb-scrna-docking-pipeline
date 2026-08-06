"""Phase 4, Track A: host-response target prioritization from macrophage-state DEGs.

Input is the completed Phase 3 output only. This script never touches any
M. tuberculosis protein data. Its output is a hypothesis-generating shortlist
for literature/druggability review, not a final target list and not a docking
input for InhA/EthR (see phase4_pathogen_target_prep.py for that track).
"""
from __future__ import annotations

from pathlib import Path

import numba

_original_njit = numba.njit


def _njit_without_disk_cache(*args, **kwargs):
    kwargs["cache"] = False
    return _original_njit(*args, **kwargs)


numba.njit = _njit_without_disk_cache
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import seaborn as sns

numba.njit = _original_njit

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PHASE3_DIR = PROJECT_ROOT / "phase3_deg_enrichment_results"
DEG_FILE = PHASE3_DIR / "01_deg" / "significant_upregulated_macrophage_state_DEGs.csv"
ADATA_FILE = PHASE3_DIR / "phase3_clean_macrophage_states_with_DEG.h5ad"
ENRICHMENT_DIR = PHASE3_DIR / "02_enrichment"

OUT = PROJECT_ROOT / "phase4_host_response_prioritization_results"
FDR = 0.05
MIN_LOGFC = 0.25

# Starting, literature-based panels for host-directed-therapy hypothesis
# generation. These are NOT exhaustive and NOT a validated final gene set —
# extend/correct them against current literature before drawing conclusions.
# A gene can legitimately belong to more than one panel.
GENE_PANELS = {
    "hypoxia_HIF1": ["HIF1A", "VEGFA", "SLC2A1", "PGK1", "LDHA", "CA9", "ANGPTL4", "BNIP3", "PDK1", "NDRG1"],
    "TNF_NFKB_inflammation": ["TNF", "NFKB1", "NFKB2", "TNFAIP3", "IL1B", "IL6", "CXCL8", "PTGS2", "NOS2"],
    "angiogenesis": ["VEGFA", "ANGPT2", "FLT1", "KDR", "PGF", "TEK"],
    "lipid_handling": ["APOE", "APOC1", "PLIN2", "FABP4", "FABP5", "LPL", "ABCA1", "CD36", "SOAT1"],
    "granuloma_ECM_remodelling": ["MMP9", "MMP12", "MMP14", "SPP1", "TIMP1", "COL1A1", "COL3A1", "FN1"],
    "kynurenine_immunosuppression": ["IDO1", "IL4I1", "KYNU", "TDO2", "AHR"],
}

# Substrings used only to flag potentially relevant enrichment terms for a
# human reader to check; this is a coarse text filter, not a semantic match.
ENRICHMENT_KEYWORDS = {
    "hypoxia_HIF1": ["hypoxia", "hif-1", "hif1"],
    "TNF_NFKB_inflammation": ["tnf", "nf-kappa", "nf-kb", "inflammatory response"],
    "angiogenesis": ["angiogenesis", "vasculature development"],
    "lipid_handling": ["lipid", "cholesterol", "fatty acid"],
    "granuloma_ECM_remodelling": ["extracellular matrix", "collagen", "matrix metalloprotein"],
    "kynurenine_immunosuppression": ["tryptophan", "kynurenine"],
}


def make_directories() -> dict[str, Path]:
    folders = {
        "candidates": OUT / "01_candidate_targets",
        "evidence": OUT / "02_pathway_evidence",
        "figures": OUT / "03_figures",
    }
    for folder in folders.values():
        folder.mkdir(parents=True, exist_ok=True)
    return folders


def save_figure(path: Path) -> None:
    plt.tight_layout()
    plt.savefig(path, dpi=300, bbox_inches="tight")
    plt.close()


def build_gene_to_panels() -> dict[str, list[str]]:
    """A gene may appear in several panels; keep the mapping explicit and inspectable."""
    mapping: dict[str, list[str]] = {}
    for panel, genes in GENE_PANELS.items():
        for gene in genes:
            mapping.setdefault(gene, []).append(panel)
    return mapping


def candidate_targets(deg: pd.DataFrame, gene_to_panels: dict[str, list[str]], folders: dict[str, Path]) -> pd.DataFrame:
    significant = deg[(deg["pvals_adj"] < FDR) & (deg["logfoldchanges"] > MIN_LOGFC)].copy()
    significant["panel_categories"] = significant["names"].map(lambda gene: gene_to_panels.get(gene))
    matched = significant[significant["panel_categories"].notna()].copy()
    matched = matched.explode("panel_categories").rename(columns={"panel_categories": "panel_category"})
    matched["caution"] = (
        "Hypothesis-generating only. Confirm panel membership and biological "
        "relevance against current literature before treating this as a target."
    )
    matched = matched.sort_values(["panel_category", "group", "pvals_adj"])
    matched.to_csv(folders["candidates"] / "host_response_candidate_targets.csv", index=False)

    per_state_panel_counts = (
        matched.groupby(["group", "panel_category"], observed=True).size().unstack(fill_value=0)
    )
    per_state_panel_counts.to_csv(folders["candidates"] / "panel_hits_by_macrophage_state.csv")
    return matched


def pathway_evidence(folders: dict[str, Path]) -> None:
    """Flag enrichment terms that match panel keywords, per state; a coarse aid, not proof."""
    if not ENRICHMENT_DIR.exists():
        (folders["evidence"] / "status.txt").write_text(
            f"Enrichment directory not found: {ENRICHMENT_DIR}. Run phase3_deg_enrichment.py first.\n"
        )
        return
    for file in sorted(ENRICHMENT_DIR.glob("*_GO_KEGG_Reactome_enrichment.csv")):
        state = file.name.replace("_GO_KEGG_Reactome_enrichment.csv", "")
        terms = pd.read_csv(file)
        term_column = "Term" if "Term" in terms.columns else terms.columns[0]
        rows = []
        for panel, keywords in ENRICHMENT_KEYWORDS.items():
            hits = terms[terms[term_column].str.lower().str.contains("|".join(keywords), na=False)]
            for _, row in hits.iterrows():
                rows.append({"panel_category": panel, "term": row[term_column], "raw_row": row.to_dict()})
        if rows:
            pd.DataFrame(
                [{"panel_category": r["panel_category"], "term": r["term"]} for r in rows]
            ).drop_duplicates().to_csv(folders["evidence"] / f"{state}_panel_keyword_matches.csv", index=False)


def heatmap_figure(matched: pd.DataFrame, folders: dict[str, Path]) -> None:
    counts = matched.groupby(["panel_category", "group"], observed=True).size().unstack(fill_value=0)
    if counts.empty:
        return
    plt.figure(figsize=(1.2 * counts.shape[1] + 3, 0.6 * counts.shape[0] + 2))
    sns.heatmap(counts, annot=True, fmt="d", cmap="Reds", cbar_kws={"label": "significant DEGs in panel"})
    plt.xlabel("Macrophage state")
    plt.ylabel("Host-response panel")
    plt.title("Significant DEGs per host-response panel, by macrophage state")
    save_figure(folders["figures"] / "panel_hits_heatmap.png")


def feature_umaps(gene_to_panels: dict[str, list[str]], folders: dict[str, Path]) -> None:
    if not ADATA_FILE.exists():
        return
    adata = sc.read_h5ad(ADATA_FILE)
    present = [gene for gene in gene_to_panels if gene in adata.raw.var_names]
    if not present:
        return
    sc.pl.umap(adata, color=present, use_raw=True, ncols=4, show=False, cmap="Reds")
    save_figure(folders["figures"] / "host_response_panel_gene_umaps.png")


def main() -> None:
    if not DEG_FILE.exists():
        raise FileNotFoundError(f"Phase 3 DEG file not found: {DEG_FILE}. Run phase3_deg_enrichment.py first.")
    folders = make_directories()
    deg = pd.read_csv(DEG_FILE)
    gene_to_panels = build_gene_to_panels()
    matched = candidate_targets(deg, gene_to_panels, folders)
    pathway_evidence(folders)
    heatmap_figure(matched, folders)
    feature_umaps(gene_to_panels, folders)
    print(f"Track A complete. Review: {folders['candidates'] / 'host_response_candidate_targets.csv'}")
    print("This is a hypothesis-generating shortlist only; it is not a docking input.")


if __name__ == "__main__":
    main()
