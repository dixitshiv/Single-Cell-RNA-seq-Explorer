# Single-Cell Explorer

A web app that lets you analyze single-cell RNA-seq data without writing code.

Built this to make single-cell analysis accessible to biologists who don't want to learn Python or R. Upload your data, click through the steps, get results.


## What it does

- **QC filtering** - Remove dead cells and empty droplets based on gene counts and mitochondrial content
- **Preprocessing** - Normalize, log transform, find highly variable genes
- **Clustering** - UMAP dimensionality reduction + Leiden clustering
- **Marker detection** - Find genes that define each cluster
- **Gene exploration** - Visualize any gene's expression across clusters

## Quick start
```bash
# Clone and setup
git clone https://github.com/yourusername/single-cell-explorer.git
cd single-cell-explorer
python -m venv venv
source venv/bin/activate  # Windows: venv\Scripts\activate
pip install -r requirements.txt

# Run
streamlit run app.py
```

Opens at http://localhost:8501

## Try it out

The app comes with a sample PBMC dataset (2,700 blood cells). Click "Load Sample Data" to explore without uploading anything.

Or upload your own `.h5ad` or `.csv` file.

## Tech stack

- **Streamlit** - UI
- **Scanpy** - Single-cell analysis
- **Plotly** - Interactive plots

## The workflow

1. Upload data (or load sample)
2. Check QC plots, adjust filters, apply
3. Run preprocessing
4. Run UMAP & clustering
5. Explore marker genes
6. Check expression of specific genes
7. Download results

## File structure
```
single-cell-explorer/
├── app.py              # Main app
├── utils/
│   ├── analysis.py     # Scanpy wrapper functions
│   ├── plotting.py     # Plotly figures
│   └── data_io.py      # File loading
├── data/
│   └── pbmc3k.h5ad     # Sample dataset
└── requirements.txt
```

## Why I built this

Most single-cell tools require coding. But the biologists generating the data often don't code. This bridges that gap.

Built as a portfolio project to demonstrate:
- Single-cell RNA-seq analysis knowledge
- Full-stack data app development
- Making complex analysis accessible

## License

MIT