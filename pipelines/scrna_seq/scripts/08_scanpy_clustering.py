#!/usr/bin/env python3
"""08_scanpy_clustering.py — Neighbors, UMAP, tSNE, and Leiden clustering

Workflow:
    1. Load integrated AnnData object
    2. Compute neighbors using integrated representation
    3. Run UMAP and tSNE
    4. Leiden clustering at multiple resolutions
    5. Generate UMAP plots per resolution
    6. Save clustered AnnData object
"""

import sys
import os
import warnings
import numpy as np
import scanpy as sc
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore', category=FutureWarning)

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'lib'))
from parse_config import parse_config

config_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), '..', 'config.sh')
cfg = parse_config(config_path)

print("=== Scanpy Clustering ===")
outdir = os.path.join(cfg['OUTPUT_DIR'], '08_scanpy_clustering')
os.makedirs(outdir, exist_ok=True)
sc.settings.figdir = outdir
sc.settings.set_figure_params(dpi=150, frameon=False)

# ── Parameters ──────────────────────────────────────────────────────────────
clustering_dims = int(cfg.get('CLUSTERING_DIMS', 30))
resolutions_str = cfg.get('CLUSTER_RESOLUTIONS', '0.2,0.4,0.6,0.8,1.0')
resolutions = [float(r.strip()) for r in resolutions_str.split(',')]
umap_point_size = float(cfg.get('UMAP_POINT_SIZE', 0.5))

# Scale point size for scanpy (Scanpy uses different scale than Seurat)
scanpy_point_size = max(10, int(umap_point_size * 30))

print(f"Clustering dims: {clustering_dims}")
print(f"Resolutions: {resolutions}")

# ── Load integrated AnnData ────────────────────────────────────────────────
int_h5ad = os.path.join(cfg['OUTPUT_DIR'], '06_scanpy_integration', 'scanpy_integrated.h5ad')
if not os.path.exists(int_h5ad):
    raise FileNotFoundError(f"Integrated AnnData object not found: {int_h5ad}")

adata = sc.read_h5ad(int_h5ad)
print(f"Loaded {adata.n_obs} cells, {adata.n_vars} genes")

# ── Use integrated representation ──────────────────────────────────────────
use_rep = 'X_pca_integrated'
if use_rep not in adata.obsm:
    print(f"Warning: {use_rep} not found, falling back to X_pca")
    use_rep = 'X_pca'

# ── Neighbors ───────────────────────────────────────────────────────────────
print("Computing neighbors...")
sc.pp.neighbors(adata, n_neighbors=20, n_pcs=clustering_dims, use_rep=use_rep)

# ── UMAP ────────────────────────────────────────────────────────────────────
print("Computing UMAP...")
sc.tl.umap(adata, min_dist=0.3)

# ── tSNE ────────────────────────────────────────────────────────────────────
print("Computing tSNE...")
sc.tl.tsne(adata, n_pcs=clustering_dims, use_rep=use_rep)

# ── Sample and group UMAPs ──────────────────────────────────────────────────
print("Generating sample/group plots...")
sc.pl.umap(adata, color=['sample', 'group'], ncols=2, size=scanpy_point_size,
           save='_sample_group.pdf')
sc.pl.tsne(adata, color=['sample', 'group'], ncols=2, size=scanpy_point_size,
           save='_sample_group.pdf')

# ── Leiden clustering at multiple resolutions ───────────────────────────────
print("Running Leiden clustering at multiple resolutions...")
cluster_summary = []

for res in resolutions:
    key_name = f'leiden_res_{res}'
    print(f"  Resolution {res}...")
    sc.tl.leiden(adata, resolution=res, key_added=key_name, flavor='igraph',
                 n_iterations=2, directed=False)

    n_clusters = adata.obs[key_name].nunique()
    cluster_summary.append({'resolution': res, 'n_clusters': n_clusters})
    print(f"    -> {n_clusters} clusters")

# Save cluster summary
summary_df = pd.DataFrame(cluster_summary)
summary_df.to_csv(os.path.join(outdir, 'cluster_resolution_summary.tsv'), sep='\t', index=False)
print("\nCluster resolution summary:")
print(summary_df.to_string(index=False))

# ── UMAP plots per resolution ──────────────────────────────────────────────
print("\nGenerating per-resolution UMAP plots...")
for res in resolutions:
    key_name = f'leiden_res_{res}'
    res_label = str(res).replace('.', '_')
    n_clusters = adata.obs[key_name].nunique()

    # UMAP
    fig, ax = plt.subplots(figsize=(8, 7))
    sc.pl.umap(adata, color=key_name, size=scanpy_point_size,
               title=f'UMAP - Leiden res={res} ({n_clusters} clusters)',
               legend_loc='on data', legend_fontsize=8, ax=ax, show=False)
    fig.savefig(os.path.join(outdir, f'umap_leiden_res_{res_label}.pdf'),
                bbox_inches='tight', dpi=150)
    plt.close(fig)

    # tSNE
    fig, ax = plt.subplots(figsize=(8, 7))
    sc.pl.tsne(adata, color=key_name, size=scanpy_point_size,
               title=f'tSNE - Leiden res={res} ({n_clusters} clusters)',
               legend_loc='on data', legend_fontsize=8, ax=ax, show=False)
    fig.savefig(os.path.join(outdir, f'tsne_leiden_res_{res_label}.pdf'),
                bbox_inches='tight', dpi=150)
    plt.close(fig)

# ── UMAP split by sample at middle resolution ──────────────────────────────
mid_idx = len(resolutions) // 2
mid_res = resolutions[mid_idx]
mid_key = f'leiden_res_{mid_res}'

samples = adata.obs['sample'].unique()
n_samples = len(samples)

fig, axes = plt.subplots(1, n_samples, figsize=(7 * n_samples, 6))
if n_samples == 1:
    axes = [axes]
for i, sample in enumerate(samples):
    mask = adata.obs['sample'] == sample
    sc.pl.umap(adata[mask], color=mid_key, size=scanpy_point_size,
               title=f'{sample} (res={mid_res})', legend_loc='right margin',
               legend_fontsize=6, ax=axes[i], show=False)
fig.suptitle(f'UMAP - Leiden res={mid_res}, split by sample', fontsize=14)
fig.tight_layout()
fig.savefig(os.path.join(outdir, 'umap_split_by_sample.pdf'), bbox_inches='tight', dpi=150)
plt.close(fig)

# ── Cluster composition per sample ─────────────────────────────────────────
print("Computing cluster composition...")
for res in resolutions:
    key_name = f'leiden_res_{res}'
    ct = pd.crosstab(adata.obs[key_name], adata.obs['sample'])
    ct_pct = ct.div(ct.sum(axis=0), axis=1) * 100
    res_label = str(res).replace('.', '_')
    ct.to_csv(os.path.join(outdir, f'cluster_composition_res_{res_label}.tsv'), sep='\t')

# ── Set default clustering to middle resolution ────────────────────────────
adata.obs['leiden'] = adata.obs[mid_key].copy()
print(f"\nDefault clustering set to Leiden resolution {mid_res} "
      f"({adata.obs['leiden'].nunique()} clusters)")

# ── Save ────────────────────────────────────────────────────────────────────
adata.write(os.path.join(outdir, 'scanpy_clustered.h5ad'))
print("=== Scanpy Clustering Complete ===")
