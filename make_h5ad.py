import anndata as ad
import pandas as pd
import scipy.io
import scipy.sparse
import numpy as np
import gzip
import os

data_dir = r'C:\Users\MM\Desktop\gene-tau coppling\data'

# ========== 1. Build Visium_SPG_AD h5ad from MTX ==========
print("=== 1. Building Visium_SPG_AD h5ad ===")
mtx_dir = os.path.join(data_dir, 'visium_spg_ad')

# Read MTX (genes x spots)
cnt = scipy.io.mmread(os.path.join(mtx_dir, 'counts.mtx'))
print(f"Counts shape from MTX: {cnt.shape}")

# Read barcodes and genes
barcodes = pd.read_csv(os.path.join(mtx_dir, 'barcodes.txt'), header=None)[0].tolist()
genes = pd.read_csv(os.path.join(mtx_dir, 'genes.txt'), header=None)[0].tolist()
print(f"Barcodes: {len(barcodes)}, Genes: {len(genes)}")

# Read metadata and coords
meta = pd.read_csv(os.path.join(mtx_dir, 'metadata.csv'))
coords = pd.read_csv(os.path.join(mtx_dir, 'spatial_coords.csv'))

# MTX is genes x spots, transpose to spots x genes
cnt = cnt.T.tocsr()
print(f"Counts (spots x genes): {cnt.shape}")

# Create AnnData
adata = ad.AnnData(
    X=cnt,
    obs=meta,
    var=pd.DataFrame(index=genes)
)
adata.obs_names = barcodes
# Add spatial coords to obsm
adata.obsm['spatial'] = coords.values

adata.obs_names_make_unique()
out_file = os.path.join(data_dir, 'Visium_SPG_AD_wholegenome.h5ad')
adata.write(out_file)
print(f"Written: {out_file}")
print(f"  Cells: {adata.n_obs}, Genes: {adata.n_vars}")
print(f"  X dtype: {adata.X.dtype}, nnz: {adata.X.nnz}")

# ========== 2. Build GSE233208 h5ad from MTX ==========
print("\n=== 2. Building GSE233208 h5ad ===")
mtx_dir2 = os.path.join(data_dir, 'gse233208')

cnt2 = scipy.io.mmread(os.path.join(mtx_dir2, 'counts.mtx'))
barcodes2 = pd.read_csv(os.path.join(mtx_dir2, 'barcodes.txt'), header=None)[0].tolist()
genes2 = pd.read_csv(os.path.join(mtx_dir2, 'genes.txt'), header=None)[0].tolist()
print(f"Counts shape: {cnt2.shape}, Barcodes: {len(barcodes2)}, Genes: {len(genes2)}")

meta2 = pd.read_csv(os.path.join(mtx_dir2, 'metadata.csv'), low_memory=False)
# Convert all object columns to string for h5py compatibility
for c in meta2.columns:
    if meta2[c].dtype == object:
        meta2[c] = meta2[c].astype(str)
print(f"Metadata columns: {len(meta2.columns)}")

cnt2 = cnt2.T.tocsr()
print(f"Counts (spots x genes): {cnt2.shape}")

adata2 = ad.AnnData(X=cnt2, obs=meta2, var=pd.DataFrame(index=genes2))
adata2.obs_names = barcodes2
adata2.obs_names_make_unique()

# Build spatial from row/col if available
coord_cols = [c for c in ['row', 'col'] if c in meta2.columns]
if len(coord_cols) == 2:
    adata2.obsm['spatial'] = meta2[coord_cols].values.astype(float)

out_file2 = os.path.join(data_dir, 'GSE233208_human_visium_ADDS.h5ad')
adata2.write(out_file2)
print(f"Written: {out_file2}")
print(f"  Cells: {adata2.n_obs}, Genes: {adata2.n_vars}")
print(f"  X dtype: {adata2.X.dtype}, nnz: {adata2.X.nnz}")

print("\n=== Done ===")
