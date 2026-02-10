#!/usr/bin/env python3
"""13_trajectory_scvelo.py — RNA velocity analysis with scVelo

Workflow:
    1. Load scanpy h5ad from clustering step
    2. Load loom files from velocyto for each sample
    3. Merge spliced/unspliced counts into AnnData
    4. Preprocess: filter, normalize, compute moments
    5. Estimate RNA velocity (stochastic mode)
    6. Build velocity graph
    7. Generate velocity embedding stream plots
    8. Save velocity-annotated h5ad

Usage: python 13_trajectory_scvelo.py [config_path]
"""

import sys
import os
import glob
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'lib'))
from parse_config import parse_config

config_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), '..', 'config.sh')
cfg = parse_config(config_path)

import scanpy as sc
import scvelo as scv
import anndata as ad

print("=== scVelo RNA Velocity Analysis ===")

# -- Setup ------------------------------------------------------------------
outdir = os.path.join(cfg['OUTPUT_DIR'], '13_trajectory_scvelo')
os.makedirs(outdir, exist_ok=True)

scv.settings.figdir = outdir
scv.settings.set_figure_params('scvelo', dpi=150, frameon=False)

cell_type_col = cfg.get('DE_CELL_TYPE_COLUMN', 'cell_type')
point_size = cfg.get('UMAP_POINT_SIZE', 0.5)
if isinstance(point_size, str):
    point_size = float(point_size)

# -- Load scanpy h5ad from clustering step ----------------------------------
h5ad_path = os.path.join(cfg['OUTPUT_DIR'], '08_scanpy_clustering', 'scanpy_clustered.h5ad')
if not os.path.isfile(h5ad_path):
    print(f"ERROR: Clustered h5ad not found: {h5ad_path}")
    sys.exit(1)

adata = sc.read_h5ad(h5ad_path)
print(f"Loaded clustered AnnData: {adata.n_obs} cells, {adata.n_vars} genes")

# -- Load loom files from velocyto ------------------------------------------
print("Loading velocyto loom files...")
velocyto_dir = os.path.join(cfg['OUTPUT_DIR'], '02_velocyto')

# Read sample list
sample_list_path = os.path.join(cfg['OUTPUT_DIR'], 'sample_list.txt')
with open(sample_list_path) as f:
    samples = [line.strip() for line in f if line.strip()]

loom_adatas = []
for sid in samples:
    # velocyto output can be in different locations depending on the runner
    loom_patterns = [
        os.path.join(velocyto_dir, sid, '*.loom'),
        os.path.join(velocyto_dir, sid, 'velocyto', '*.loom'),
    ]
    loom_files = []
    for pattern in loom_patterns:
        loom_files.extend(glob.glob(pattern))

    if not loom_files:
        print(f"  WARNING: No loom file found for sample {sid}, skipping")
        continue

    loom_path = loom_files[0]
    print(f"  Loading {sid}: {loom_path}")
    ldata = scv.read(loom_path, cache=False)

    # Harmonize cell barcodes between loom and h5ad
    # Loom barcodes are typically: SampleID:BARCODEx
    # h5ad barcodes may be: BARCODE-1-SampleID or BARCODE-1
    # We need to match them
    ldata.obs.index = [bc.split(':')[-1].replace('x', '-1') for bc in ldata.obs.index]
    ldata.obs['sample'] = sid

    # Prefix with sample ID to match concatenated h5ad
    ldata.obs.index = [f"{bc}-{sid}" for bc in ldata.obs.index]

    ldata.var_names_make_unique()
    loom_adatas.append(ldata)
    print(f"    {ldata.n_obs} cells loaded from loom")

if not loom_adatas:
    print("ERROR: No loom files could be loaded. Exiting.")
    sys.exit(1)

# Concatenate all loom data
ldata_combined = ad.concat(loom_adatas, join='outer')
ldata_combined.var_names_make_unique()
print(f"Combined loom data: {ldata_combined.n_obs} cells")

# -- Merge spliced/unspliced into clustered AnnData -------------------------
print("Merging velocity data with clustered AnnData...")

# Find common cells
common_cells = adata.obs.index.intersection(ldata_combined.obs.index)
print(f"Common cells between h5ad and loom: {len(common_cells)}")

if len(common_cells) < 100:
    print("WARNING: Very few common cells found. Attempting alternative barcode matching...")
    # Try without sample suffix
    adata_barcodes_base = [bc.rsplit('-', 1)[0] if '-' in bc else bc for bc in adata.obs.index]
    loom_barcodes_base = [bc.rsplit('-', 1)[0] if '-' in bc else bc for bc in ldata_combined.obs.index]

    adata_bc_map = dict(zip(adata_barcodes_base, adata.obs.index))
    loom_bc_map = dict(zip(loom_barcodes_base, ldata_combined.obs.index))

    common_base = set(adata_barcodes_base) & set(loom_barcodes_base)
    print(f"  Common cells with relaxed matching: {len(common_base)}")

    if len(common_base) > len(common_cells):
        # Remap loom index to match adata
        new_loom_index = []
        for bc in ldata_combined.obs.index:
            base = bc.rsplit('-', 1)[0] if '-' in bc else bc
            if base in adata_bc_map:
                new_loom_index.append(adata_bc_map[base])
            else:
                new_loom_index.append(bc)
        ldata_combined.obs.index = new_loom_index
        common_cells = adata.obs.index.intersection(ldata_combined.obs.index)
        print(f"  After remapping: {len(common_cells)} common cells")

if len(common_cells) < 50:
    print("ERROR: Too few common cells for velocity analysis. Exiting.")
    sys.exit(1)

# Subset both to common cells
adata = adata[common_cells].copy()
ldata_combined = ldata_combined[common_cells].copy()

# Transfer spliced/unspliced layers
# scVelo expects 'spliced' and 'unspliced' layers
if 'spliced' in ldata_combined.layers:
    adata.layers['spliced'] = ldata_combined.layers['spliced']
elif 'matrix' in ldata_combined.layers:
    adata.layers['spliced'] = ldata_combined.layers['matrix']

if 'unspliced' in ldata_combined.layers:
    adata.layers['unspliced'] = ldata_combined.layers['unspliced']

# If X in ldata is the spliced counts and no layers, use X
if 'spliced' not in adata.layers:
    adata.layers['spliced'] = ldata_combined.X.copy()

print(f"Merged AnnData: {adata.n_obs} cells, {adata.n_vars} genes")
print(f"Layers: {list(adata.layers.keys())}")

# -- scVelo preprocessing ---------------------------------------------------
print("Preprocessing for velocity estimation...")
scv.pp.filter_and_normalize(adata, min_shared_counts=20, n_top_genes=2000)
scv.pp.moments(adata, n_pcs=30, n_neighbors=30)

# -- Estimate velocity (stochastic mode) ------------------------------------
print("Estimating RNA velocity (stochastic mode)...")
scv.tl.velocity(adata, mode='stochastic')

# -- Build velocity graph ---------------------------------------------------
print("Computing velocity graph...")
scv.tl.velocity_graph(adata)

# -- Velocity confidence and pseudotime ------------------------------------
print("Computing velocity confidence and pseudotime...")
scv.tl.velocity_confidence(adata)
scv.tl.velocity_pseudotime(adata)

# -- Plots ------------------------------------------------------------------
print("Generating velocity plots...")

# Velocity embedding stream plot colored by cell type
fig, ax = plt.subplots(figsize=(10, 8))
scv.pl.velocity_embedding_stream(adata, basis='umap', color=cell_type_col,
                                  size=point_size * 50, ax=ax, show=False,
                                  title='RNA Velocity — Cell Type')
fig.savefig(os.path.join(outdir, 'velocity_stream_celltype.pdf'), bbox_inches='tight')
plt.close(fig)

# Velocity embedding stream plot colored by group
if 'group' in adata.obs.columns:
    fig, ax = plt.subplots(figsize=(10, 8))
    scv.pl.velocity_embedding_stream(adata, basis='umap', color='group',
                                      size=point_size * 50, ax=ax, show=False,
                                      title='RNA Velocity — Group')
    fig.savefig(os.path.join(outdir, 'velocity_stream_group.pdf'), bbox_inches='tight')
    plt.close(fig)

# Velocity embedding arrows colored by cell type
fig, ax = plt.subplots(figsize=(10, 8))
scv.pl.velocity_embedding(adata, basis='umap', color=cell_type_col, arrow_length=3,
                           arrow_size=1.5, size=point_size * 50, ax=ax, show=False,
                           title='RNA Velocity Arrows — Cell Type')
fig.savefig(os.path.join(outdir, 'velocity_arrows_celltype.pdf'), bbox_inches='tight')
plt.close(fig)

# Velocity pseudotime
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis='umap', color='velocity_pseudotime',
                color_map='gnuplot', size=point_size * 50, ax=ax, show=False,
                title='Velocity Pseudotime')
fig.savefig(os.path.join(outdir, 'velocity_pseudotime.pdf'), bbox_inches='tight')
plt.close(fig)

# Velocity confidence
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.embedding(adata, basis='umap', color='velocity_confidence',
                color_map='magma', size=point_size * 50, ax=ax, show=False,
                title='Velocity Confidence')
fig.savefig(os.path.join(outdir, 'velocity_confidence.pdf'), bbox_inches='tight')
plt.close(fig)

# Speed and coherence plots
fig, axes = plt.subplots(1, 2, figsize=(18, 8))
sc.pl.embedding(adata, basis='umap', color='velocity_length',
                color_map='coolwarm', size=point_size * 50, ax=axes[0], show=False,
                title='Velocity Speed')
sc.pl.embedding(adata, basis='umap', color='velocity_confidence',
                color_map='magma', size=point_size * 50, ax=axes[1], show=False,
                title='Velocity Confidence')
fig.savefig(os.path.join(outdir, 'velocity_speed_confidence.pdf'), bbox_inches='tight')
plt.close(fig)

# Top velocity genes
top_genes = adata.var['fit_likelihood'].sort_values(ascending=False).index[:30]
if len(top_genes) > 0:
    try:
        scv.pl.scatter(adata, basis=list(top_genes[:6]), ncols=3,
                       save=os.path.join(outdir, 'velocity_top_genes.pdf'),
                       show=False)
    except Exception as e:
        print(f"  WARNING: Could not plot top velocity genes: {e}")

# -- Save pseudotime values -------------------------------------------------
pt_df = adata.obs[['velocity_pseudotime', 'velocity_confidence']].copy()
if cell_type_col in adata.obs.columns:
    pt_df[cell_type_col] = adata.obs[cell_type_col]
if 'group' in adata.obs.columns:
    pt_df['group'] = adata.obs['group']
if 'sample' in adata.obs.columns:
    pt_df['sample'] = adata.obs['sample']
pt_df.to_csv(os.path.join(outdir, 'velocity_pseudotime_values.tsv'), sep='\t')

# -- Save velocity-annotated h5ad ------------------------------------------
adata.write(os.path.join(outdir, 'scvelo_velocity.h5ad'))
print(f"Saved velocity-annotated h5ad: {adata.n_obs} cells, {adata.n_vars} genes")

# -- Summary stats -----------------------------------------------------------
print(f"\nVelocity Summary:")
print(f"  Cells: {adata.n_obs}")
print(f"  Genes used: {adata.n_vars}")
print(f"  Mean velocity confidence: {adata.obs['velocity_confidence'].mean():.3f}")
print(f"  Velocity pseudotime range: {adata.obs['velocity_pseudotime'].min():.3f} - "
      f"{adata.obs['velocity_pseudotime'].max():.3f}")

print("\n=== scVelo RNA Velocity Analysis Complete ===")
