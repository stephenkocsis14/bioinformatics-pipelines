#!/usr/bin/env python3
"""17_scanpy_visualization.py — Comprehensive Scanpy visualization

Workflow:
    1. Load clustered h5ad from scanpy clustering step
    2. UMAP colored by clusters, sample, cell_type, group
    3. tSNE embedding (computed if not present)
    4. Feature plots for canonical marker genes
    5. Violin plots for QC metrics and marker genes
    6. Dotplots of marker genes per cluster
    7. Heatmap of top marker genes
    8. Stacked bar plots of cell type proportions
    9. Save all figures as PDF

Usage: python 17_scanpy_visualization.py [config_path]
"""

import sys
import os
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'lib'))
from parse_config import parse_config

config_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), '..', 'config.sh')
cfg = parse_config(config_path)

import scanpy as sc

print("=== Scanpy Visualization ===")

# -- Setup ------------------------------------------------------------------
outdir = os.path.join(cfg['OUTPUT_DIR'], '17_scanpy_visualization')
os.makedirs(outdir, exist_ok=True)

sc.settings.figdir = outdir
sc.settings.set_figure_params(dpi=150, frameon=False, fontsize=10)

cell_type_col = cfg.get('DE_CELL_TYPE_COLUMN', 'cell_type')
point_size = cfg.get('UMAP_POINT_SIZE', 0.5)
if isinstance(point_size, str):
    point_size = float(point_size)

# -- Load clustered h5ad ---------------------------------------------------
h5ad_path = os.path.join(cfg['OUTPUT_DIR'], '08_scanpy_clustering', 'scanpy_clustered.h5ad')
if not os.path.isfile(h5ad_path):
    print(f"ERROR: Clustered h5ad not found: {h5ad_path}")
    sys.exit(1)

adata = sc.read_h5ad(h5ad_path)
print(f"Loaded AnnData: {adata.n_obs} cells, {adata.n_vars} genes")

# -- Ensure embeddings exist ------------------------------------------------
if 'X_umap' not in adata.obsm:
    print("Computing UMAP embedding...")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata)

if 'X_tsne' not in adata.obsm:
    print("Computing tSNE embedding...")
    sc.tl.tsne(adata, n_pcs=30)

# -- Determine available annotation columns ---------------------------------
obs_cols = adata.obs.columns.tolist()
cluster_col = None
for candidate in ['leiden', 'louvain', 'clusters', 'seurat_clusters']:
    if candidate in obs_cols:
        cluster_col = candidate
        break

if cluster_col is None:
    # Use the first categorical column as fallback
    for col in obs_cols:
        if adata.obs[col].dtype.name == 'category':
            cluster_col = col
            break

print(f"Cluster column: {cluster_col}")
print(f"Available obs columns: {obs_cols}")

# Determine which color-by columns to use
color_by_cols = []
for col in [cluster_col, 'sample', 'group', cell_type_col]:
    if col is not None and col in obs_cols:
        color_by_cols.append(col)
color_by_cols = list(dict.fromkeys(color_by_cols))  # deduplicate preserving order

print(f"Color-by columns: {color_by_cols}")

# ============================================================================
# 1. UMAP plots
# ============================================================================
print("\nGenerating UMAP plots...")

for col in color_by_cols:
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.umap(adata, color=col, size=point_size * 50, ax=ax, show=False,
               title=f'UMAP — {col}', frameon=True)
    fig.savefig(os.path.join(outdir, f'umap_{col}.pdf'), bbox_inches='tight')
    plt.close(fig)

# Combined UMAP panel
n_panels = len(color_by_cols)
if n_panels > 0:
    fig, axes = plt.subplots(1, min(n_panels, 4), figsize=(8 * min(n_panels, 4), 7))
    if n_panels == 1:
        axes = [axes]
    for i, col in enumerate(color_by_cols[:4]):
        sc.pl.umap(adata, color=col, size=point_size * 30, ax=axes[i], show=False,
                   title=col, frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'umap_combined.pdf'), bbox_inches='tight')
    plt.close(fig)

# ============================================================================
# 2. tSNE plots
# ============================================================================
print("Generating tSNE plots...")

for col in color_by_cols:
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.tsne(adata, color=col, size=point_size * 50, ax=ax, show=False,
               title=f'tSNE — {col}', frameon=True)
    fig.savefig(os.path.join(outdir, f'tsne_{col}.pdf'), bbox_inches='tight')
    plt.close(fig)

# ============================================================================
# 3. QC metric plots
# ============================================================================
print("Generating QC metric plots...")

qc_features = []
for feat in ['n_genes_by_counts', 'total_counts', 'pct_counts_mt',
             'nFeature_RNA', 'nCount_RNA', 'percent.mt']:
    if feat in adata.obs.columns:
        qc_features.append(feat)

if qc_features and cluster_col:
    fig, axes = plt.subplots(1, len(qc_features), figsize=(6 * len(qc_features), 6))
    if len(qc_features) == 1:
        axes = [axes]
    for i, feat in enumerate(qc_features):
        sc.pl.violin(adata, feat, groupby=cluster_col, rotation=45,
                     ax=axes[i], show=False)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'qc_violin_by_cluster.pdf'), bbox_inches='tight')
    plt.close(fig)

# QC features on UMAP
for feat in qc_features:
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.umap(adata, color=feat, size=point_size * 50, ax=ax, show=False,
               color_map='viridis', title=f'UMAP — {feat}', frameon=True)
    fig.savefig(os.path.join(outdir, f'umap_qc_{feat}.pdf'), bbox_inches='tight')
    plt.close(fig)

# ============================================================================
# 4. Feature plots for marker genes
# ============================================================================
print("Generating feature plots for marker genes...")

# Define canonical marker genes (commonly used in scRNA-seq)
canonical_markers = {
    'T cells': ['CD3D', 'CD3E', 'CD4', 'CD8A', 'CD8B'],
    'B cells': ['CD19', 'MS4A1', 'CD79A', 'CD79B'],
    'NK cells': ['GNLY', 'NKG7', 'NCAM1', 'KLRD1'],
    'Monocytes': ['CD14', 'LYZ', 'FCGR3A', 'MS4A7'],
    'Dendritic cells': ['FCER1A', 'CST3', 'ITGAX'],
    'Macrophages': ['CD68', 'CD163', 'MARCO'],
    'Fibroblasts': ['COL1A1', 'COL1A2', 'DCN', 'LUM'],
    'Epithelial': ['EPCAM', 'KRT18', 'KRT19'],
    'Endothelial': ['PECAM1', 'VWF', 'CDH5'],
    'Platelets': ['PPBP', 'PF4'],
}

# Filter to genes present in the dataset
all_marker_genes = []
marker_genes_present = {}
for ct, genes in canonical_markers.items():
    present = [g for g in genes if g in adata.var_names]
    if present:
        marker_genes_present[ct] = present
        all_marker_genes.extend(present)

all_marker_genes = list(dict.fromkeys(all_marker_genes))  # deduplicate

if all_marker_genes:
    # Feature plots on UMAP (grid)
    n_genes = len(all_marker_genes)
    n_cols = 4
    n_rows = (n_genes + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 4.5 * n_rows))
    axes_flat = axes.flatten() if n_rows > 1 or n_cols > 1 else [axes]

    for i, gene in enumerate(all_marker_genes):
        sc.pl.umap(adata, color=gene, size=point_size * 20, ax=axes_flat[i],
                   show=False, color_map='Reds', frameon=True, title=gene)

    # Hide empty axes
    for j in range(len(all_marker_genes), len(axes_flat)):
        axes_flat[j].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'feature_plots_canonical_markers.pdf'), bbox_inches='tight')
    plt.close(fig)

    # Per cell type marker panels
    for ct, genes in marker_genes_present.items():
        ct_safe = ct.replace(' ', '_').replace('/', '_')
        if len(genes) > 0:
            fig, axes = plt.subplots(1, len(genes), figsize=(5 * len(genes), 4.5))
            if len(genes) == 1:
                axes = [axes]
            for i, gene in enumerate(genes):
                sc.pl.umap(adata, color=gene, size=point_size * 30, ax=axes[i],
                           show=False, color_map='Reds', frameon=True, title=gene)
            fig.suptitle(ct, fontsize=14, y=1.02)
            fig.tight_layout()
            fig.savefig(os.path.join(outdir, f'feature_{ct_safe}.pdf'), bbox_inches='tight')
            plt.close(fig)

# ============================================================================
# 5. Violin plots for marker genes
# ============================================================================
print("Generating violin plots for marker genes...")

groupby_col = cell_type_col if cell_type_col in obs_cols else cluster_col

if all_marker_genes and groupby_col:
    # Plot in batches of 6 genes
    batch_size = 6
    for batch_idx in range(0, len(all_marker_genes), batch_size):
        batch_genes = all_marker_genes[batch_idx:batch_idx + batch_size]
        fig, axes = plt.subplots(len(batch_genes), 1,
                                  figsize=(max(10, 0.8 * adata.obs[groupby_col].nunique()),
                                           3 * len(batch_genes)))
        if len(batch_genes) == 1:
            axes = [axes]
        for i, gene in enumerate(batch_genes):
            sc.pl.violin(adata, gene, groupby=groupby_col, rotation=45,
                         ax=axes[i], show=False, stripplot=False)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, f'violin_markers_batch{batch_idx // batch_size + 1}.pdf'),
                    bbox_inches='tight')
        plt.close(fig)

# ============================================================================
# 6. Dotplot of marker genes
# ============================================================================
print("Generating dotplots...")

if all_marker_genes and groupby_col:
    # Dotplot: all canonical markers
    fig, ax = plt.subplots(figsize=(max(12, 0.6 * len(all_marker_genes)),
                                     max(6, 0.5 * adata.obs[groupby_col].nunique())))
    sc.pl.dotplot(adata, var_names=all_marker_genes, groupby=groupby_col,
                  ax=ax, show=False, standard_scale='var')
    fig.savefig(os.path.join(outdir, 'dotplot_canonical_markers.pdf'), bbox_inches='tight')
    plt.close(fig)

    # Dotplot grouped by cell type category
    if marker_genes_present:
        try:
            dp = sc.pl.dotplot(adata, var_names=marker_genes_present, groupby=groupby_col,
                                show=False, standard_scale='var',
                                return_fig=True)
            dp.savefig(os.path.join(outdir, 'dotplot_markers_grouped.pdf'), bbox_inches='tight')
            plt.close()
        except Exception as e:
            print(f"  Grouped dotplot failed: {e}")

# ============================================================================
# 7. Heatmap of top marker genes (from ranking)
# ============================================================================
print("Generating marker gene heatmap...")

# Compute marker genes if rank_genes_groups not present
if 'rank_genes_groups' not in adata.uns:
    print("  Computing marker genes with rank_genes_groups...")
    if groupby_col:
        sc.tl.rank_genes_groups(adata, groupby=groupby_col, method='wilcoxon')

if 'rank_genes_groups' in adata.uns:
    # Top N genes heatmap
    try:
        fig, ax = plt.subplots(figsize=(12, max(8, 0.3 * adata.obs[groupby_col].nunique() * 5)))
        sc.pl.rank_genes_groups_heatmap(adata, n_genes=5, groupby=groupby_col,
                                         show=False, show_gene_labels=True,
                                         figsize=(12, max(8, adata.obs[groupby_col].nunique())))
        plt.savefig(os.path.join(outdir, 'heatmap_top_markers.pdf'), bbox_inches='tight')
        plt.close('all')
    except Exception as e:
        print(f"  Heatmap failed: {e}")

    # Dotplot of ranked genes
    try:
        sc.pl.rank_genes_groups_dotplot(adata, n_genes=5, groupby=groupby_col,
                                         show=False, save='_ranked_markers.pdf')
    except Exception as e:
        print(f"  Ranked dotplot failed: {e}")

    # Save marker gene table
    try:
        result = adata.uns['rank_genes_groups']
        groups = result['names'].dtype.names
        marker_df_list = []
        for grp in groups:
            grp_df = pd.DataFrame({
                'group': grp,
                'gene': result['names'][grp],
                'score': result['scores'][grp],
                'logfoldchange': result['logfoldchanges'][grp],
                'pval': result['pvals'][grp],
                'pval_adj': result['pvals_adj'][grp],
            })
            marker_df_list.append(grp_df)
        marker_df = pd.concat(marker_df_list, ignore_index=True)
        marker_df.to_csv(os.path.join(outdir, 'scanpy_rank_genes_groups.tsv'), sep='\t', index=False)
        print(f"  Saved {len(marker_df)} ranked genes")
    except Exception as e:
        print(f"  Marker table export failed: {e}")

# ============================================================================
# 8. Cell type composition plots
# ============================================================================
print("Generating cell type composition plots...")

# Stacked bar: cell type proportions per sample
if 'sample' in obs_cols and groupby_col:
    ct_counts = adata.obs.groupby(['sample', groupby_col]).size().reset_index(name='count')
    ct_proportions = ct_counts.pivot(index='sample', columns=groupby_col, values='count').fillna(0)
    ct_proportions_norm = ct_proportions.div(ct_proportions.sum(axis=1), axis=0)

    fig, ax = plt.subplots(figsize=(max(10, 0.8 * len(ct_proportions_norm)),
                                     max(6, 0.3 * ct_proportions_norm.shape[1])))
    ct_proportions_norm.plot(kind='bar', stacked=True, ax=ax, colormap='tab20')
    ax.set_title('Cell Type Proportions per Sample')
    ax.set_ylabel('Proportion')
    ax.set_xlabel('Sample')
    ax.legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=8)
    plt.xticks(rotation=45, ha='right')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'barplot_celltype_proportions_sample.pdf'), bbox_inches='tight')
    plt.close(fig)

    # Save proportions table
    ct_proportions_norm.to_csv(os.path.join(outdir, 'celltype_proportions_per_sample.tsv'), sep='\t')

# Stacked bar: cell type proportions per group
if 'group' in obs_cols and groupby_col:
    ct_counts_grp = adata.obs.groupby(['group', groupby_col]).size().reset_index(name='count')
    ct_prop_grp = ct_counts_grp.pivot(index='group', columns=groupby_col, values='count').fillna(0)
    ct_prop_grp_norm = ct_prop_grp.div(ct_prop_grp.sum(axis=1), axis=0)

    fig, ax = plt.subplots(figsize=(max(8, ct_prop_grp_norm.shape[0] * 2),
                                     max(6, 0.3 * ct_prop_grp_norm.shape[1])))
    ct_prop_grp_norm.plot(kind='bar', stacked=True, ax=ax, colormap='tab20')
    ax.set_title('Cell Type Proportions per Group')
    ax.set_ylabel('Proportion')
    ax.set_xlabel('Group')
    ax.legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=8)
    plt.xticks(rotation=0)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'barplot_celltype_proportions_group.pdf'), bbox_inches='tight')
    plt.close(fig)

# ============================================================================
# 9. UMAP split by group
# ============================================================================
print("Generating split UMAP plots...")

if 'group' in obs_cols:
    groups = sorted(adata.obs['group'].unique())
    fig, axes = plt.subplots(1, len(groups), figsize=(8 * len(groups), 7))
    if len(groups) == 1:
        axes = [axes]
    for i, grp in enumerate(groups):
        mask = adata.obs['group'] == grp
        sc.pl.umap(adata[mask], color=groupby_col, size=point_size * 50,
                   ax=axes[i], show=False, title=f'{grp} (n={mask.sum():,})',
                   frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'umap_split_by_group.pdf'), bbox_inches='tight')
    plt.close(fig)

# ============================================================================
# 10. UMAP split by sample
# ============================================================================
if 'sample' in obs_cols:
    samples = sorted(adata.obs['sample'].unique())
    n_samples = len(samples)
    n_cols_grid = min(4, n_samples)
    n_rows_grid = (n_samples + n_cols_grid - 1) // n_cols_grid

    fig, axes = plt.subplots(n_rows_grid, n_cols_grid,
                              figsize=(6 * n_cols_grid, 5 * n_rows_grid))
    axes_flat = axes.flatten() if isinstance(axes, np.ndarray) else [axes]

    for i, sid in enumerate(samples):
        mask = adata.obs['sample'] == sid
        sc.pl.umap(adata[mask], color=groupby_col, size=point_size * 40,
                   ax=axes_flat[i], show=False,
                   title=f'{sid} (n={mask.sum():,})', frameon=True)

    for j in range(n_samples, len(axes_flat)):
        axes_flat[j].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'umap_split_by_sample.pdf'), bbox_inches='tight')
    plt.close(fig)

# ============================================================================
# Summary
# ============================================================================
print(f"\nVisualization Summary:")
print(f"  Cells: {adata.n_obs:,}")
print(f"  Genes: {adata.n_vars:,}")
if cluster_col:
    print(f"  Clusters ({cluster_col}): {adata.obs[cluster_col].nunique()}")
if cell_type_col in obs_cols:
    print(f"  Cell types ({cell_type_col}): {adata.obs[cell_type_col].nunique()}")
if 'sample' in obs_cols:
    print(f"  Samples: {adata.obs['sample'].nunique()}")
if 'group' in obs_cols:
    print(f"  Groups: {adata.obs['group'].nunique()}")
print(f"  Output directory: {outdir}")

print("\n=== Scanpy Visualization Complete ===")
