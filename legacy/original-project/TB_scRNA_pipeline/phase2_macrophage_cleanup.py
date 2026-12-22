"""Remove non-myeloid contaminants revealed by the first macrophage reclustering."""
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
import scanpy as sc
numba.njit = _orig

PROJECT_ROOT = Path(__file__).resolve().parents[1]
ROOT = PROJECT_ROOT / "phase2_macrophage_results"
COUNTS = ROOT / '05_objects' / 'phase2_macrophage_counts_before_normalization.h5ad'
INITIAL = ROOT / '05_objects' / 'phase2_macrophage_reclustered.h5ad'
OUT = ROOT / '06_clean_macrophages'
KEEP = {'0', '1', '3', '4', '5'}
MARKERS = ['SPP1','IDO1','ITGAX','LYZ','LST1','TYROBP','FCER1G','CTSB','C1QA','C1QB','C1QC','APOE','APOC1','GPNMB','LGALS3','CD163','MARCO','FABP4','PPARG','MRC1','OLR1','S100A8','S100A9','VCAN','HLA-DRA','CD74']

def save(path):
    plt.savefig(path, dpi=300, bbox_inches='tight'); plt.close()

OUT.mkdir(parents=True, exist_ok=True)
initial = sc.read_h5ad(INITIAL)
counts = sc.read_h5ad(COUNTS)
counts.obs['initial_macrophage_leiden'] = initial.obs.loc[counts.obs_names, 'macrophage_leiden'].astype(str)
counts.obs['retained_after_contaminant_review'] = counts.obs['initial_macrophage_leiden'].isin(KEEP)
counts.obs[['initial_macrophage_leiden','retained_after_contaminant_review']].to_csv(OUT/'contaminant_review_by_cell.csv')
clean = counts[counts.obs['retained_after_contaminant_review']].copy()
clean.layers['counts'] = clean.X.copy()
sc.pp.normalize_total(clean, target_sum=1e4); sc.pp.log1p(clean)
sc.pp.highly_variable_genes(clean, n_top_genes=min(2000, clean.n_vars), batch_key='sample_id', flavor='seurat')
clean.raw = clean; clean = clean[:, clean.var.highly_variable].copy()
sc.pp.scale(clean, max_value=10)
npcs = min(40, clean.n_obs-1, clean.n_vars-1)
sc.tl.pca(clean, n_comps=npcs, svd_solver='arpack', random_state=42)
rep='X_pca'
try:
    sc.external.pp.harmony_integrate(clean, key='sample_id', basis='X_pca', adjusted_basis='X_pca_harmony'); rep='X_pca_harmony'
except (ImportError, ModuleNotFoundError): pass
sc.pp.neighbors(clean, n_neighbors=min(15, clean.n_obs-1), n_pcs=min(30,npcs), use_rep=rep, random_state=42)
sc.tl.leiden(clean, resolution=0.4, key_added='clean_macrophage_leiden', random_state=42)
sc.tl.umap(clean, random_state=42)
sc.pl.umap(clean, color=['sample_id','initial_macrophage_leiden','clean_macrophage_leiden'], show=False); save(OUT/'clean_macrophage_umap.png')
present=[g for g in MARKERS if g in clean.raw.var_names]
sc.pl.dotplot(clean, present, groupby='clean_macrophage_leiden', use_raw=True, show=False); save(OUT/'clean_macrophage_marker_dotplot.png')
sc.tl.rank_genes_groups(clean, 'clean_macrophage_leiden', method='wilcoxon', use_raw=True)
sc.get.rank_genes_groups_df(clean, group=None).to_csv(OUT/'clean_macrophage_markers_wilcoxon.csv', index=False)
clean.uns['cleanup_note']='Retained initial clusters 0,1,3,4,5; excluded lymphoid and epithelial contaminants revealed during reclustering.'
clean.uns['integration_representation']=rep
clean.write(OUT/'phase2_clean_macrophage_reclustered.h5ad')
print(f'Clean macrophage analysis complete: {clean.n_obs} cells, {clean.obs.clean_macrophage_leiden.nunique()} clusters')
