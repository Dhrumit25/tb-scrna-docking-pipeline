"""Validate clean macrophage states against published GSE296399 macrophage programmes.

Reference: Pyle et al., mBio 2025, DOI 10.1128/mbio.01559-25.
This validates expression programmes; it does not force one-to-one cluster names.
"""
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
import pandas as pd
import scanpy as sc
numba.njit = _orig

PROJECT_ROOT = Path(__file__).resolve().parents[1]
INPUT = PROJECT_ROOT / "phase3_deg_enrichment_results" / "phase3_clean_macrophage_states_with_DEG.h5ad"
OUT = INPUT.parent / '05_published_reference_validation'
PANELS = {
    'published_M_SPP1_tissue_remodelling': ['SPP1','MMP9','MIF','LYZ'],
    'published_M_IL4I1_kynurenine': ['IL4I1','IDO1','KYNU'],
    'published_M_STAB1_immunosuppressive': ['STAB1','SIGLEC1','F13A1','IL10'],
    'published_M_FABP4_alveolar': ['FABP4','MRC1','PPARG','MCEMP1'],
}

def save(path):
    plt.savefig(path, dpi=300, bbox_inches='tight'); plt.close()

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if not INPUT.exists(): raise FileNotFoundError('Run phase3_deg_enrichment.py first.')
    adata = sc.read_h5ad(INPUT)
    group = 'macrophage_state'
    all_genes = []
    rows = []
    for programme, genes in PANELS.items():
        present = [g for g in genes if g in adata.raw.var_names]
        missing = sorted(set(genes)-set(present)); all_genes.extend(present)
        rows.append({'published_programme': programme, 'present_genes': ', '.join(present), 'missing_genes': ', '.join(missing)})
        if present:
            sc.pl.umap(adata, color=present, use_raw=True, ncols=len(present), show=False, cmap='Reds')
            save(OUT / f'{programme}_feature_umaps.png')
    pd.DataFrame(rows).to_csv(OUT/'published_marker_panel_availability.csv', index=False)
    sc.pl.dotplot(adata, list(dict.fromkeys(all_genes)), groupby=group, use_raw=True, show=False)
    save(OUT/'published_macrophage_programme_dotplot.png')
    # Mean log-normalized expression per final state for transparent comparison.
    expression = adata.raw.to_adata()[:, list(dict.fromkeys(all_genes))].to_df()
    expression[group] = adata.obs[group].values
    expression.groupby(group, observed=True).mean().T.to_csv(OUT/'published_programme_mean_expression_by_state.csv')
    print(f'Published-reference validation figures saved to: {OUT}')

if __name__ == '__main__': main()
