import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import numpy as np

def plot_histogram(adata, column, title):
    fig = px.histogram(adata.obs, x=column, nbins=50)
    fig.update_layout(title=title, showlegend=False)
    return fig

def plot_scatter_qc(adata):
    fig = px.scatter(
        adata.obs, 
        x='total_counts', 
        y='n_genes_by_counts',
        color='pct_counts_mt',
        color_continuous_scale='Viridis'
    )
    fig.update_layout(title='Counts vs Genes (colored by Mito %)')
    return fig

def plot_umap(adata, color_by='leiden'):
    df = pd.DataFrame({
        'UMAP1': adata.obsm['X_umap'][:, 0],
        'UMAP2': adata.obsm['X_umap'][:, 1],
        'color': adata.obs[color_by].astype(str) if color_by in adata.obs else adata.obs[color_by]
    })
    
    fig = px.scatter(
        df, x='UMAP1', y='UMAP2', color='color',
        title=f'UMAP colored by {color_by}'
    )
    fig.update_traces(marker=dict(size=4))
    fig.update_layout(legend_title=color_by)
    return fig

def plot_umap_gene(adata, gene):
    if gene not in adata.raw.var_names:
        return None
    
    expr = adata.raw[:, gene].X.toarray().flatten()
    
    df = pd.DataFrame({
        'UMAP1': adata.obsm['X_umap'][:, 0],
        'UMAP2': adata.obsm['X_umap'][:, 1],
        'expression': expr
    })
    
    fig = px.scatter(
        df, x='UMAP1', y='UMAP2', color='expression',
        color_continuous_scale='Viridis',
        title=f'{gene} expression'
    )
    fig.update_traces(marker=dict(size=4))
    return fig

def plot_violin(adata, gene, groupby='leiden'):
    if gene not in adata.raw.var_names:
        return None
    
    expr = adata.raw[:, gene].X.toarray().flatten()
    
    df = pd.DataFrame({
        'expression': expr,
        'group': adata.obs[groupby].astype(str)
    })
    
    fig = px.violin(df, x='group', y='expression', color='group', box=True)
    fig.update_layout(title=f'{gene} expression by {groupby}', showlegend=False)
    return fig

def get_marker_table(adata, n_genes=10):
    markers = adata.uns['rank_genes_groups']
    result = []
    
    for cluster in adata.obs['leiden'].cat.categories:
        for i in range(n_genes):
            result.append({
                'cluster': cluster,
                'gene': markers['names'][cluster][i],
                'score': markers['scores'][cluster][i],
                'pval_adj': markers['pvals_adj'][cluster][i],
                'log2fc': markers['logfoldchanges'][cluster][i]
            })
    
    return pd.DataFrame(result)