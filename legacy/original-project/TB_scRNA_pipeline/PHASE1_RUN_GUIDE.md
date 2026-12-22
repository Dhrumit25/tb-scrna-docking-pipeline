# Phase 1: safe first run

The code processes all four GSE296399 10x folders independently for quality control, combines the singlet cells, then performs integration, clustering, and initial marker discovery.

Run it from the folder containing the script:

```powershell
python .\phase1_scrna_pipeline.py
```

Before running, ensure these packages are installed in that same Python environment:

```powershell
python -m pip install scanpy scrublet "harmonypy==0.0.10" leidenalg
```

The first run writes results to `phase1_results/` in the project root. Do not use the biological conclusions yet. First inspect the `01_qc` plots and CSV files.

Important checks before changing QC thresholds:

1. Compare each sample's `*_violin_before_filtering.png` and `*_scatter_before_filtering.png`.
2. Review each `*_qc_summary.csv`; a dramatic drop in one sample needs an explanation.
3. Confirm Harmony ran by checking `phase1_run.log` for `Harmony batch correction completed` and by checking that `integration_representation` is `X_pca_harmony` in the final object. If it is not, install `harmonypy==0.0.10` and rerun before treating clusters as integrated.
4. Read `cell_type_marker_dotplot.png` and `cluster_markers_wilcoxon.csv` together. Do not label a cluster from one marker alone.
5. Fill in real sample condition/donor metadata only after verifying it against GEO sample records.

The pipeline intentionally stops if a sample has fewer than 50 cells after filtering or doublet removal. That is a safety check, not an error to bypass.
