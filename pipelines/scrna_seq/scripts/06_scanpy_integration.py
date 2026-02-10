#!/usr/bin/env python3
"""06_scanpy_integration.py — Scanpy normalization, HVG selection, PCA, and integration

Workflow:
    1. Load QC-filtered AnnData object
    2. Doublet detection with Scrublet (per sample)
    3. Remove predicted doublets
    4. Normalize (total-count + log1p)
    5. Highly variable gene selection
    6. PCA
    7. Integration via Harmony or Scanorama (configurable)
    8. Save integrated AnnData object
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

print("=== Scanpy Integration ===")
outdir = os.path.join(cfg['OUTPUT_DIR'], '06_scanpy_integration')
os.makedirs(outdir, exist_ok=True)
sc.settings.figdir = outdir
sc.settings.set_figure_params(dpi=150, frameon=False)

# ── Parameters ──────────────────────────────────────────────────────────────
n_var_features = int(cfg.get('N_VARIABLE_FEATURES', 2000))
int_dims = int(cfg.get('INTEGRATION_DIMS', 30))
int_method = cfg.get('INTEGRATION_METHOD', 'CCA')
# For Scanpy, we use harmony by default (CCA/RPCA are Seurat-specific)
scanpy_int_method = 'harmony'  # alternatives: 'scanorama', 'bbknn'

print(f"HVGs: {n_var_features}, PCs: {int_dims}, Integration: {scanpy_int_method}")

# ── Load QC-filtered AnnData ────────────────────────────────────────────────
qc_h5ad = os.path.join(cfg['OUTPUT_DIR'], '04_scanpy_qc', 'scanpy_qc.h5ad')
if not os.path.exists(qc_h5ad):
    raise FileNotFoundError(f"QC AnnData object not found: {qc_h5ad}")

adata = sc.read_h5ad(qc_h5ad)
print(f"Loaded {adata.n_obs} cells, {adata.n_vars} genes from QC object")

# ── Doublet detection with Scrublet (per sample) ───────────────────────────
import scrublet as scr

samples = adata.obs['sample'].unique()
doublet_scores_all = np.zeros(adata.n_obs)
predicted_doublets_all = np.zeros(adata.n_obs, dtype=bool)
doublet_stats = []

for sid in samples:
    print(f"\n--- Scrublet: {sid} ---")
    mask = adata.obs['sample'] == sid
    adata_sub = adata[mask].copy()
    n_before = adata_sub.n_obs

    # Initialize Scrublet
    scrub = scr.Scrublet(adata_sub.X, expected_doublet_rate=min(n_before * 0.008 / 1000, 0.10))

    # Run Scrublet
    doublet_scores, predicted_doublets = scrub.scrub_doublets(
        min_counts=2, min_cells=3, min_gene_variability_pctl=85,
        n_prin_comps=int_dims, verbose=False
    )

    n_doublets = predicted_doublets.sum()
    print(f"  Identified {n_doublets} doublets out of {n_before} cells")

    # Store results
    idx = np.where(mask)[0]
    doublet_scores_all[idx] = doublet_scores
    predicted_doublets_all[idx] = predicted_doublets

    doublet_stats.append({
        'sample': sid,
        'n_before': n_before,
        'n_doublets': int(n_doublets),
        'n_after': n_before - int(n_doublets)
    })

    # Save Scrublet histogram
    try:
        fig = scrub.plot_histogram()
        if fig is not None:
            if isinstance(fig, tuple):
                fig[0].savefig(os.path.join(outdir, f'scrublet_hist_{sid}.pdf'), bbox_inches='tight')
                plt.close(fig[0])
            else:
                fig.savefig(os.path.join(outdir, f'scrublet_hist_{sid}.pdf'), bbox_inches='tight')
                plt.close(fig)
    except Exception:
        pass

# Add doublet info to adata
adata.obs['doublet_score'] = doublet_scores_all
adata.obs['predicted_doublet'] = predicted_doublets_all

# Save doublet summary
doublet_df = pd.DataFrame(doublet_stats)
doublet_df.to_csv(os.path.join(outdir, 'doublet_summary.tsv'), sep='\t', index=False)
print("\nDoublet removal summary:")
print(doublet_df.to_string(index=False))

# Remove doublets
n_total_before = adata.n_obs
adata = adata[~adata.obs['predicted_doublet']].copy()
n_total_after = adata.n_obs
print(f"\nRemoved {n_total_before - n_total_after} doublets total "
      f"({100 * (n_total_before - n_total_after) / n_total_before:.1f}%)")
print(f"Remaining: {n_total_after} cells")

# ── Normalization ───────────────────────────────────────────────────────────
print("\nNormalizing...")
# Store raw counts
adata.layers['counts'] = adata.X.copy()

# Total-count normalize to 10,000 reads per cell
sc.pp.normalize_total(adata, target_sum=1e4)
# Log transform
sc.pp.log1p(adata)
# Store log-normalized as a layer for later use
adata.layers['lognorm'] = adata.X.copy()

# ── Highly variable genes ──────────────────────────────────────────────────
print(f"Selecting {n_var_features} highly variable genes...")
sc.pp.highly_variable_genes(
    adata,
    n_top_genes=n_var_features,
    batch_key='sample',
    flavor='seurat_v3',
    layer='counts'
)

n_hvg = adata.var['highly_variable'].sum()
print(f"Selected {n_hvg} HVGs")

# Plot HVGs
sc.pl.highly_variable_genes(adata, save='_hvg.pdf')

# ── PCA ─────────────────────────────────────────────────────────────────────
print("Running PCA...")
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=int_dims, svd_solver='arpack')

# Variance ratio plot
sc.pl.pca_variance_ratio(adata, n_pcs=int_dims, save='_variance_ratio.pdf')

# ── Integration ─────────────────────────────────────────────────────────────
if scanpy_int_method == 'harmony':
    print("\nRunning Harmony integration...")
    try:
        import harmonypy
    except ImportError:
        raise ImportError("harmonypy is required for Harmony integration. "
                          "Install with: pip install harmonypy")

    sc.external.pp.harmony_integrate(adata, key='sample', basis='X_pca',
                                      adjusted_basis='X_pca_harmony',
                                      max_iter_harmony=20)
    adata.obsm['X_pca_integrated'] = adata.obsm['X_pca_harmony'].copy()
    print("Harmony integration complete")

elif scanpy_int_method == 'scanorama':
    print("\nRunning Scanorama integration...")
    try:
        import scanorama
    except ImportError:
        raise ImportError("scanorama is required. Install with: pip install scanorama")

    sc.external.pp.scanorama_integrate(adata, key='sample', basis='X_pca',
                                        adjusted_basis='X_pca_scanorama')
    adata.obsm['X_pca_integrated'] = adata.obsm['X_pca_scanorama'].copy()
    print("Scanorama integration complete")

else:
    print(f"No integration method applied, using raw PCA")
    adata.obsm['X_pca_integrated'] = adata.obsm['X_pca'].copy()

# ── Quick UMAP for visualization of integration ────────────────────────────
print("Computing UMAP for integration visualization...")
sc.pp.neighbors(adata, n_pcs=int_dims, use_rep='X_pca_integrated')
sc.tl.umap(adata)

sc.pl.umap(adata, color=['sample', 'group'], ncols=2, save='_integrated.pdf')

# ── Save ────────────────────────────────────────────────────────────────────
print(f"\nFinal integrated object: {adata.n_obs} cells, {adata.n_vars} genes")
adata.write(os.path.join(outdir, 'scanpy_integrated.h5ad'))

print("=== Scanpy Integration Complete ===")
