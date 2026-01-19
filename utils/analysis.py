import scanpy as sc
import numpy as np

def calculate_qc_metrics(adata):
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, inplace=True)
    return adata

def filter_cells(adata, min_genes, max_genes, max_mito):
    adata = adata[adata.obs['n_genes_by_counts'] >= min_genes, :].copy()
    adata = adata[adata.obs['n_genes_by_counts'] <= max_genes, :].copy()
    adata = adata[adata.obs['pct_counts_mt'] <= max_mito, :].copy()
    return adata

def preprocess(adata, n_top_genes=2000):
    adata.raw = adata.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes)
    adata = adata[:, adata.var['highly_variable']].copy()
    sc.pp.scale(adata, max_value=10)
    return adata

def run_pca(adata, n_comps=50):
    sc.tl.pca(adata, n_comps=n_comps)
    return adata

def run_umap(adata, n_neighbors=15, min_dist=0.1):
    sc.pp.neighbors(adata, n_neighbors=n_neighbors)
    sc.tl.umap(adata, min_dist=min_dist)
    return adata

def run_clustering(adata, resolution=0.5):
    sc.tl.leiden(adata, resolution=resolution)
    return adata

def find_markers(adata, groupby='leiden', n_genes=10):
    sc.tl.rank_genes_groups(adata, groupby=groupby, method='wilcoxon')
    return adata