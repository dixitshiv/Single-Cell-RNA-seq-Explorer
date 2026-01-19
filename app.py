import streamlit as st
import scanpy as sc
import pandas as pd
from utils.data_io import load_h5ad, load_csv
from utils.analysis import (
    calculate_qc_metrics, filter_cells, preprocess,
    run_pca, run_umap, run_clustering, find_markers
)
from utils.plotting import (
    plot_histogram, plot_scatter_qc, plot_umap, 
    plot_umap_gene, plot_violin
)

st.set_page_config(page_title="Single-Cell Explorer", layout="wide")

st.markdown("""
    <h1 style='text-align: center;'>🧬 Single-Cell Explorer</h1>
    <p style='text-align: center; color: gray;'>Analyze single-cell RNA-seq data without writing code</p>
    <hr>
""", unsafe_allow_html=True)

if 'adata' not in st.session_state:
    st.session_state.adata = None
if 'processed' not in st.session_state:
    st.session_state.processed = False
if 'clustered' not in st.session_state:
    st.session_state.clustered = False

with st.sidebar:
    st.header("📁 Data")
    
    if st.button("Load Sample Data (PBMC 3K)", use_container_width=True):
        with st.spinner("Loading sample dataset..."):
            st.session_state.adata = sc.read_h5ad("data/pbmc3k.h5ad")
            st.session_state.processed = False
            st.session_state.clustered = False
            st.session_state.file_key = "sample_pbmc3k"
        st.success("Sample data loaded!")
        st.rerun()
    
    st.markdown("---")
    st.markdown("**Or upload your own:**")
    uploaded_file = st.file_uploader("Choose a file", type=['h5ad', 'csv'])
    
    if uploaded_file:
        file_key = uploaded_file.name + str(uploaded_file.size)
        if st.session_state.get('file_key') != file_key:
            with st.spinner("Loading data..."):
                if uploaded_file.name.endswith('.h5ad'):
                    st.session_state.adata = load_h5ad(uploaded_file)
                else:
                    st.session_state.adata = load_csv(uploaded_file)
                st.session_state.processed = False
                st.session_state.clustered = False
                st.session_state.file_key = file_key
            st.rerun()
    
    if st.session_state.adata is not None:
        st.markdown("---")
        st.markdown("**Current dataset:**")
        st.metric("Cells", f"{st.session_state.adata.n_obs:,}")
        st.metric("Genes", f"{st.session_state.adata.n_vars:,}")
        
        st.markdown("---")
        st.markdown("**Progress:**")
        st.write("✅ Data loaded" if st.session_state.adata is not None else "⬜ Data loaded")
        st.write("✅ Preprocessed" if st.session_state.processed else "⬜ Preprocessed")
        st.write("✅ Clustered" if st.session_state.clustered else "⬜ Clustered")

adata = st.session_state.adata

if adata is None:
    st.markdown("""
        <div style='text-align: center; padding: 50px;'>
            <h3>👈 Load sample data or upload your own file to get started</h3>
            <p style='color: gray;'>Supports .h5ad and .csv files</p>
        </div>
    """, unsafe_allow_html=True)
    st.stop()

tab1, tab2, tab3, tab4 = st.tabs(["🔬 QC", "⚙️ Preprocessing", "📊 Clustering", "🧬 Gene Expression"])

with tab1:
    st.header("Quality Control")
    st.markdown("Filter out low-quality cells based on gene counts and mitochondrial content.")
    
    if 'n_genes_by_counts' not in adata.obs:
        with st.spinner("Calculating QC metrics..."):
            adata = calculate_qc_metrics(adata)
            st.session_state.adata = adata
    
    col1, col2 = st.columns(2)
    with col1:
        st.plotly_chart(plot_histogram(adata, 'n_genes_by_counts', 'Genes per Cell'), use_container_width=True)
        st.plotly_chart(plot_histogram(adata, 'pct_counts_mt', 'Mitochondrial %'), use_container_width=True)
    with col2:
        st.plotly_chart(plot_histogram(adata, 'total_counts', 'Total Counts per Cell'), use_container_width=True)
        st.plotly_chart(plot_scatter_qc(adata), use_container_width=True)
    
    st.markdown("---")
    st.subheader("Filter Settings")
    
    col1, col2, col3 = st.columns(3)
    with col1:
        min_genes = st.slider("Min genes per cell", 0, 5000, 200)
    with col2:
        max_genes = st.slider("Max genes per cell", 1000, 10000, 5000)
    with col3:
        max_mito = st.slider("Max mitochondrial %", 0, 100, 20)
    
    filtered = filter_cells(adata.copy(), min_genes, max_genes, max_mito)
    remaining_pct = 100 * filtered.n_obs / adata.n_obs
    
    col1, col2, col3 = st.columns(3)
    with col1:
        st.metric("Cells Before", f"{adata.n_obs:,}")
    with col2:
        st.metric("Cells After", f"{filtered.n_obs:,}")
    with col3:
        st.metric("Retained", f"{remaining_pct:.1f}%")
    
    if st.button("Apply Filters", type="primary", use_container_width=True):
        st.session_state.adata = filtered
        st.session_state.processed = False
        st.session_state.clustered = False
        st.success("Filters applied!")
        st.rerun()

with tab2:
    st.header("Preprocessing")
    st.markdown("Normalize data, find highly variable genes, and scale for clustering.")
    
    if st.session_state.processed:
        st.success("✅ Preprocessing complete! Move to the Clustering tab.")
    else:
        n_top_genes = st.slider("Number of highly variable genes", 1000, 5000, 2000)
        
        st.info("This will normalize the data, find highly variable genes, and scale for dimensionality reduction.")
        
        if st.button("Run Preprocessing", type="primary", key="preprocess_btn", use_container_width=True):
            with st.spinner("Normalizing, finding HVGs, scaling..."):
                processed_adata = preprocess(st.session_state.adata.copy(), n_top_genes=n_top_genes)
                st.session_state.adata = processed_adata
                st.session_state.processed = True
                st.session_state.clustered = False
            st.success("Preprocessing complete!")
            st.rerun()

with tab3:
    st.header("Dimensionality Reduction & Clustering")
    st.markdown("Reduce dimensions with UMAP and identify cell clusters.")
    
    if not st.session_state.processed:
        st.warning("⚠️ Please run preprocessing first (previous tab)")
    else:
        col1, col2 = st.columns(2)
        with col1:
            n_neighbors = st.slider("Number of neighbors", 5, 50, 15, help="Higher = more global structure")
        with col2:
            resolution = st.slider("Clustering resolution", 0.1, 2.0, 0.5, help="Higher = more clusters")
        
        if st.button("Run UMAP & Clustering", type="primary", key="cluster_btn", use_container_width=True):
            progress = st.progress(0, text="Starting...")
            
            progress.progress(20, text="Computing PCA...")
            adata = run_pca(st.session_state.adata)
            
            progress.progress(50, text="Computing UMAP...")
            adata = run_umap(adata, n_neighbors=n_neighbors)
            
            progress.progress(75, text="Finding clusters...")
            adata = run_clustering(adata, resolution=resolution)
            
            progress.progress(90, text="Finding marker genes...")
            adata = find_markers(adata)
            
            st.session_state.adata = adata
            st.session_state.clustered = True
            progress.progress(100, text="Done!")
            st.rerun()
        
        if st.session_state.clustered:
            n_clusters = len(st.session_state.adata.obs['leiden'].cat.categories)
            st.success(f"Found {n_clusters} clusters")
            
            st.plotly_chart(plot_umap(st.session_state.adata, 'leiden'), use_container_width=True)
            
            st.subheader("Top Marker Genes per Cluster")
            st.markdown("These genes are most specific to each cluster - use them to identify cell types.")
            
            markers = st.session_state.adata.uns['rank_genes_groups']
            marker_df = {}
            for cluster in st.session_state.adata.obs['leiden'].cat.categories:
                marker_df[f"Cluster {cluster}"] = list(markers['names'][cluster][:10])
            
            st.dataframe(pd.DataFrame(marker_df), use_container_width=True)

            st.markdown("---")
            st.subheader("Download Results")
            
            from utils.plotting import get_marker_table
            
            col1, col2 = st.columns(2)
            with col1:
                marker_csv = get_marker_table(st.session_state.adata).to_csv(index=False)
                st.download_button(
                    label="📥 Download Marker Genes (CSV)",
                    data=marker_csv,
                    file_name="marker_genes.csv",
                    mime="text/csv",
                    use_container_width=True
                )
            with col2:
                cluster_csv = st.session_state.adata.obs[['leiden']].to_csv()
                st.download_button(
                    label="📥 Download Cluster Labels (CSV)",
                    data=cluster_csv,
                    file_name="cluster_labels.csv",
                    mime="text/csv",
                    use_container_width=True
                )

with tab4:
    st.header("Gene Expression")
    st.markdown("Visualize expression of specific genes across clusters.")
    
    if not st.session_state.clustered:
        st.warning("⚠️ Please run clustering first (previous tab)")
    else:
        gene = st.text_input("Enter gene name", placeholder="e.g., CD3D, MS4A1, CD14")
        
        st.markdown("**Try these marker genes:**")
        col1, col2, col3, col4 = st.columns(4)
        with col1:
            if st.button("CD3D", use_container_width=True):
                gene = "CD3D"
        with col2:
            if st.button("MS4A1", use_container_width=True):
                gene = "MS4A1"
        with col3:
            if st.button("CD14", use_container_width=True):
                gene = "CD14"
        with col4:
            if st.button("NKG7", use_container_width=True):
                gene = "NKG7"
        
        if gene:
            if gene in st.session_state.adata.raw.var_names:
                col1, col2 = st.columns(2)
                with col1:
                    st.markdown(f"**{gene} expression on UMAP**")
                    fig = plot_umap_gene(st.session_state.adata, gene)
                    if fig:
                        st.plotly_chart(fig, use_container_width=True)
                with col2:
                    st.markdown(f"**{gene} expression by cluster**")
                    fig = plot_violin(st.session_state.adata, gene)
                    if fig:
                        st.plotly_chart(fig, use_container_width=True)
            else:
                st.error(f"Gene '{gene}' not found")
                similar = [g for g in st.session_state.adata.raw.var_names if gene.upper() in g.upper()][:5]
                if similar:
                    st.write("Did you mean:", ", ".join(similar))