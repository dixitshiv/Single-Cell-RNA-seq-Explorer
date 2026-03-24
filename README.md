# Single-Cell RNA-seq Explorer

> A no-code Streamlit application that runs the complete scRNA-seq analysis pipeline — QC, normalization, UMAP, Leiden clustering, and marker gene identification — so biologists can go from raw counts to annotated cell populations without writing a line of code.

**Built with:** Scanpy, Streamlit, Plotly, AnnData, Leiden algorithm

---

## The Problem

Single-cell RNA sequencing produces high-dimensional count matrices that require a multi-step computational pipeline before any biological insight can be extracted. Running this pipeline currently demands Python or R expertise, knowledge of which parameters to tune at each step, and hours of scripting time — skills most experimental biologists don't have. The result is a bottleneck where wet-lab researchers depend entirely on a bioinformatician to answer basic questions like "which genes distinguish my cell clusters?"

---

## What I Built

A fully interactive, browser-based analysis environment that walks a user through the entire scRNA-seq workflow in four sequential tabs. Each tab exposes the relevant parameters as sliders and buttons, runs the underlying Scanpy computation, and renders interactive Plotly charts — no terminal required.

- **Data Ingestion** — accepts `.h5ad` or `.csv` uploads, or loads the bundled PBMC 3K dataset (2,700 peripheral blood mononuclear cells) as a working example
- **QC Module** — calculates per-cell gene counts, total UMI counts, and mitochondrial read percentage; renders histograms and scatter plots; interactive sliders filter cells in real time and display retention rate
- **Preprocessing Module** — normalizes to 10,000 counts per cell, applies log1p transformation, selects the top N highly variable genes (default 2,000), and scales to unit variance (max clipped at 10)
- **Clustering Module** — runs PCA (50 components), builds a KNN neighbor graph, computes UMAP, applies Leiden community detection, and runs Wilcoxon rank-sum tests to find marker genes per cluster; results are downloadable as CSV
- **Gene Expression Module** — overlays any gene's expression onto the UMAP and renders a per-cluster violin plot; includes nearest-match gene suggestions on failed lookups

---

## Key Technical Decisions

**Why Scanpy instead of Seurat (R)?**
The full stack is Python — Streamlit, Plotly, Pandas — so keeping the analysis layer in Scanpy eliminates a cross-language subprocess boundary. Scanpy's AnnData object serializes cleanly to `.h5ad`, making file-based state management trivial: the entire dataset, including computed embeddings and cluster labels, travels as a single object through Streamlit's session state without any custom serialization.

**Why Leiden clustering instead of Louvain?**
Leiden guarantees well-connected communities by construction; Louvain can produce internally disconnected clusters on sparse KNN graphs, which is a known failure mode on datasets with heterogeneous cell-type abundances. The resolution slider (0.1–2.0) gives users direct control over cluster granularity without exposing the graph construction internals.

**Why Plotly instead of Scanpy's built-in Matplotlib figures?**
Matplotlib figures are static PNGs inside Streamlit — no hover, no zoom, no pan. Plotly renders all UMAP and violin plots as interactive WebGL, so a biologist can hover over a cluster, inspect individual cell values, and zoom into dense regions. The QC scatter plot colors cells by mitochondrial percentage on a continuous Viridis scale, which is more informative than a static threshold line.

**Why Streamlit session state for the AnnData object?**
scRNA-seq computation is expensive: PCA on 2,700 cells × 2,000 genes, neighbor graph construction, and UMAP each take several seconds. Storing the AnnData object in `st.session_state` means each tab reads the already-computed result rather than rerunning the pipeline on every widget interaction. Three flags (`adata`, `processed`, `clustered`) enforce a linear dependency chain — downstream tabs are gated until upstream steps complete.

**Why Wilcoxon rank-sum instead of t-test for marker genes?**
scRNA-seq count distributions are zero-inflated and non-Gaussian after log normalization. The Wilcoxon test makes no distributional assumption, making it more robust than a t-test on data where most genes are zero in most cells. Scanpy's `rank_genes_groups` returns adjusted p-values and log2 fold changes per cluster, both surfaced in the downloadable marker table.

---

## Results & Metrics

- 2,700 cells × ~32,000 genes (PBMC 3K) processed end-to-end in under 30 seconds on a laptop CPU
- QC filtering exposes live retention rate — dropping cells below 200 genes or above 20% mitochondrial reads removes doublets and dying cells before any downstream computation
- Top 10 marker genes per Leiden cluster ranked by Wilcoxon score with adjusted p-values, replacing what would otherwise require a dedicated R/Bioconductor session
- Full marker gene table and cluster label assignments exportable as CSV with a single button click

---

## Architecture

```mermaid
flowchart TD
    A[User / Browser] -->|Upload .h5ad or .csv| B[Streamlit App\napp.py]
    A -->|Load PBMC 3K| C[data/pbmc3k.h5ad]
    C --> B
    B --> D[data_io.py\nFile Loading]
    D --> E[Session State\nAnnData Object]
    E --> F[analysis.py\nQC → Normalize → HVG]
    F --> G[analysis.py\nPCA → UMAP → Leiden]
    G --> H[analysis.py\nWilcoxon Marker Genes]
    H --> I[plotting.py\nPlotly Figures]
    I --> B
    B -->|CSV Download| A
```

---

## Stack

| Layer | Technology |
|---|---|
| Analysis Pipeline | Scanpy 1.10.4, AnnData 0.11.1 |
| Clustering | leidenalg 0.10.2, igraph 0.11.8 |
| Statistics | SciPy 1.14.1 (Wilcoxon via Scanpy) |
| Visualization | Plotly 5.24.1, Matplotlib 3.9.2, Seaborn 0.13.2 |
| Frontend / UI | Streamlit 1.40.0 |
| Data Layer | Pandas 2.2.3, NumPy 1.26.4 |
| Runtime | Python 3.13 |

---

## Setup

**Prerequisites:** Python 3.10+

```bash
git clone <repo-url>
cd single-cell-explorer
python -m venv venv
source venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

Open [http://localhost:8501](http://localhost:8501). Click **Load Sample Data (PBMC 3K)** to run the full pipeline immediately with no upload required.

---

## Where This Fits

Single-cell RNA sequencing sits at the discovery phase of drug development — mapping cell-type heterogeneity in disease tissue, identifying novel therapeutic targets, and characterizing immune responses at single-cell resolution.

```
Sample Collection → Sequencing → Raw Count Matrix → QC & Clustering → Cell-Type Annotation → Target ID → Drug Development
                                                           ↑
                                              Single-Cell Explorer
```

This tool handles the QC-through-annotation step that currently blocks wet-lab scientists from independently exploring their own sequencing data.

---

## Production Considerations

- **Data scale:** The in-memory AnnData approach works up to ~100K cells on a standard server; large tissue atlas datasets (1M+ cells) would require chunked processing or a Dask-backed AnnData workflow.
- **Batch correction:** Multi-sample datasets require batch correction (Harmony, scVI) before UMAP and clustering — not currently in scope, but the AnnData pipeline supports it as an insert after the preprocessing step.
- **Reproducibility:** Parameter choices (resolution, n_neighbors, HVG count) are not persisted between sessions; a production system would log all parameters alongside results and pin the UMAP random seed.
- **Cell-type annotation:** Leiden clusters are unlabeled numbers; a production deployment would integrate a reference atlas (CellTypist, Azimuth) to auto-annotate clusters with known cell-type labels.
- **Access control:** Deployments handling patient-derived sequencing data require authentication and audit logging to meet HIPAA and GxP requirements.
