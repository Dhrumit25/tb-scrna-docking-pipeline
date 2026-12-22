"""Create publication-style figures from completed Phase 3 DEG/enrichment results."""
from __future__ import annotations
from pathlib import Path
import numba
_orig = numba.njit
def _no_cache(*args, **kwargs):
    kwargs['cache'] = False
    return _orig(*args, **kwargs)
numba.njit = _no_cache
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
numba.njit = _orig

PROJECT_ROOT = Path(__file__).resolve().parents[1]
ROOT = PROJECT_ROOT / "phase3_deg_enrichment_results"
ADATA = ROOT / 'phase3_clean_macrophage_states_with_DEG.h5ad'
DEG = ROOT / '01_deg' / 'all_macrophage_state_DEG_wilcoxon.csv'
ENRICHMENT = ROOT / '02_enrichment'
OUT = ROOT / '04_figures'
FDR, LOGFC = 0.05, 0.25
FEATURES = ['SPP1','IDO1','ITGAX','C1QC','APOE','MARCO','FABP4','PPARG']

def save(path: Path):
    plt.tight_layout(); plt.savefig(path, dpi=300, bbox_inches='tight'); plt.close()

def adjusted_column(frame: pd.DataFrame) -> str:
    return next(c for c in frame.columns if c.lower().replace(' ', '') in {'adjustedp-value','adjustedpvalue'})

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if not ADATA.exists() or not DEG.exists():
        raise FileNotFoundError('Run phase3_deg_enrichment.py successfully before creating figures.')
    deg = pd.read_csv(DEG)
    adata = sc.read_h5ad(ADATA)

    # One volcano plot per macrophage state.
    for state, x in deg.groupby('group', sort=True):
        x = x.copy(); x['minus_log10_fdr'] = -np.log10(x['pvals_adj'].clip(lower=1e-300))
        significant = (x['pvals_adj'] < FDR) & (x['logfoldchanges'] > LOGFC)
        plt.figure(figsize=(7, 5))
        plt.scatter(x['logfoldchanges'], x['minus_log10_fdr'], s=5, color='#B8B8B8', alpha=.55, linewidths=0)
        plt.scatter(x.loc[significant, 'logfoldchanges'], x.loc[significant, 'minus_log10_fdr'], s=7, color='#C62828', alpha=.75, linewidths=0)
        plt.axvline(LOGFC, color='black', linestyle='--', linewidth=.7); plt.axhline(-np.log10(FDR), color='black', linestyle='--', linewidth=.7)
        plt.xlabel('Log fold-change'); plt.ylabel('-log10 adjusted p-value'); plt.title(f'{state}: state-marker DEGs')
        save(OUT / f'{state}_volcano.png')

    # GO, KEGG, and Reactome pathway dot plots, one panel for every state.
    for file in ENRICHMENT.glob('*_GO_KEGG_Reactome_enrichment.csv'):
        state = file.name.replace('_GO_KEGG_Reactome_enrichment.csv', '')
        x = pd.read_csv(file); padj = adjusted_column(x)
        fig, axes = plt.subplots(1, 3, figsize=(17, 6))
        for ax, database in zip(axes, ['GO_Biological_Process_2023', 'KEGG_2021_Human', 'Reactome_2022']):
            y = x[x['Gene_set'].eq(database)].sort_values(padj).head(10).sort_values(padj, ascending=False)
            if y.empty:
                ax.set_axis_off(); continue
            score = -np.log10(y[padj].clip(lower=1e-300))
            sizes = y['Overlap'].str.split('/').str[0].astype(float) * 8
            ax.scatter(score, y['Term'], s=sizes, c=score, cmap='Reds', edgecolors='black', linewidths=.25)
            ax.set_title(database.replace('_', ' ')); ax.set_xlabel('-log10 adjusted p-value')
        fig.suptitle(f'{state}: enriched pathways', y=1.02, fontsize=14)
        fig.tight_layout(); fig.savefig(OUT / f'{state}_GO_KEGG_Reactome_dotplot.png', dpi=300, bbox_inches='tight'); plt.close(fig)

    # Feature UMAPs use the final clean macrophage object.
    present = [g for g in FEATURES if g in adata.raw.var_names]
    sc.pl.umap(adata, color=['macrophage_state', *present], use_raw=True, ncols=3, show=False, cmap='Reds')
    save(OUT / 'clean_macrophage_state_and_feature_umaps.png')

    # Compact dot plot of the strongest five significant genes for each state.
    top = []
    for state, x in deg.groupby('group', sort=True):
        top.extend(x[(x['pvals_adj'] < FDR) & (x['logfoldchanges'] > LOGFC)].head(5)['names'].tolist())
    sc.pl.dotplot(adata, list(dict.fromkeys(top)), groupby='macrophage_state', use_raw=True, show=False)
    save(OUT / 'top_state_marker_dotplot.png')
    print(f'Figures saved to: {OUT}')

if __name__ == '__main__':
    main()
