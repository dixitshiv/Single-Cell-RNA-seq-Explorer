import scanpy as sc
import anndata as ad
import tempfile
import os

def load_h5ad(uploaded_file):
    with tempfile.NamedTemporaryFile(delete=False, suffix='.h5ad') as tmp:
        tmp.write(uploaded_file.getvalue())
        tmp_path = tmp.name
    
    adata = sc.read_h5ad(tmp_path)
    os.unlink(tmp_path)
    return adata

def load_csv(uploaded_file):
    with tempfile.NamedTemporaryFile(delete=False, suffix='.csv') as tmp:
        tmp.write(uploaded_file.getvalue())
        tmp_path = tmp.name
    
    adata = sc.read_csv(tmp_path).T
    os.unlink(tmp_path)
    return adata