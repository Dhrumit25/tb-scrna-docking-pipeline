# Phase 2: macrophage states and pathway enrichment

This analysis first annotates the Phase 1 clusters, then reclusters only three well-supported myeloid/macrophage parent clusters: `1`, `3`, and `10`.

It produces a separate `phase2_macrophage_results` directory. It never overwrites Phase 1.

The three starting macrophage states are:

- Cluster 1: `SPP1+ IDO1+ inflammatory myeloid` — SPP1, IDO1, ITGAX, GPNMB, C1QC, LYZ.
- Cluster 3: `C1Q/APOC1 macrophage-like` — C1QA/B/C, APOE, APOC1, CD163.
- Cluster 10: `MARCO/FABP4 alveolar macrophage-like` — MARCO, FABP4, PPARG, MRC1, APOE.

Run from PowerShell:

```powershell
python .\phase2_macrophage_analysis.py
```

The pathway results are exploratory macrophage-state enrichments. They are not a TB-versus-control analysis because sample/donor metadata has not yet been verified.

Review these outputs first:

1. `01_annotation/phase1_cluster_annotation.csv`
2. `02_macrophage_reclustering/macrophage_umap.png`
3. `02_macrophage_reclustering/macrophage_state_marker_dotplot.png`
4. `03_state_marker_genes/macrophage_recluster_markers_wilcoxon.csv`
5. `04_enrichment/*_enrichment.csv` or the matching status file
