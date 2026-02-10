#!/usr/bin/env python3
"""04_scanpy_qc.py — Scanpy QC and filtering"""

import sys
import os
import scanpy as sc
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'lib'))
from parse_config import parse_config

config_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), '..', 'config.sh')
cfg = parse_config(config_path)

print("=== Scanpy QC ===")
outdir = os.path.join(cfg['OUTPUT_DIR'], '04_scanpy_qc')
os.makedirs(outdir, exist_ok=True)

sc.settings.figdir = outdir
sc.settings.set_figure_params(dpi=150, frameon=False)

# Read sample list
with open(os.path.join(cfg['OUTPUT_DIR'], 'sample_list.txt')) as f:
    samples = [line.strip() for line in f if line.strip()]

import pandas as pd
metadata = pd.read_csv(cfg['SAMPLE_SHEET'], sep='\t', index_col='sample_id')

# Load all samples
adatas = []
for sid in samples:
    print(f"Loading {sid}...")
    data_dir = os.path.join(cfg['OUTPUT_DIR'], '01_cellranger', sid, 'outs', 'filtered_feature_bc_matrix')
    adata = sc.read_10x_mtx(data_dir, var_names='gene_symbols', cache=False)
    adata.obs['sample'] = sid
    adata.obs['group'] = metadata.loc[sid, 'group']
    adata.var_names_make_unique()
    adatas.append(adata)

# Concatenate
adata = sc.concat(adatas, label='sample', keys=samples, index_unique='-')
print(f"Before QC: {adata.n_obs} cells, {adata.n_vars} genes")

# QC metrics
adata.var['mt'] = adata.var_names.str.startswith(('MT-', 'mt-'))
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

# QC plots (pre-filter)
sc.pl.violin(adata, ['n_genes_by_counts', 'total_counts', 'pct_counts_mt'],
             groupby='sample', rotation=45, save='_prefilter.pdf')
sc.pl.scatter(adata, x='total_counts', y='n_genes_by_counts', color='sample', save='_counts_vs_genes_prefilter.pdf')
sc.pl.scatter(adata, x='total_counts', y='pct_counts_mt', color='sample', save='_counts_vs_mito_prefilter.pdf')

# Filter
min_features = cfg.get('SEURAT_MIN_FEATURES', 200)
max_features = cfg.get('SEURAT_MAX_FEATURES', 5000)
max_mito = cfg.get('SEURAT_MAX_MITO', 10)
min_counts = cfg.get('SEURAT_MIN_COUNTS', 500)

adata = adata[
    (adata.obs['n_genes_by_counts'] >= min_features) &
    (adata.obs['n_genes_by_counts'] <= max_features) &
    (adata.obs['pct_counts_mt'] < max_mito) &
    (adata.obs['total_counts'] >= min_counts)
].copy()

print(f"After QC: {adata.n_obs} cells, {adata.n_vars} genes")

# QC plots (post-filter)
sc.pl.violin(adata, ['n_genes_by_counts', 'total_counts', 'pct_counts_mt'],
             groupby='sample', rotation=45, save='_postfilter.pdf')

# Save
adata.write(os.path.join(outdir, 'scanpy_qc.h5ad'))

# Per-sample cell counts
cell_counts = adata.obs['sample'].value_counts()
cell_counts.to_csv(os.path.join(outdir, 'cell_counts_per_sample.tsv'), sep='\t', header=['n_cells'])

print("=== Scanpy QC Complete ===")
