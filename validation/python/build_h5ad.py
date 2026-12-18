"""Assemble the AnnData twin of the Seurat reference object from the R export.

Usage: python build_h5ad.py <export_dir> <output.h5ad>
"""

import json
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def read_sparse(group):
    shape = tuple(int(v) for v in group["dim"][:])
    return sparse.csc_matrix((group["x"][:], group["i"][:], group["p"][:]), shape=shape).T.tocsr()


def decode(values):
    return [v.decode() if isinstance(v, bytes) else str(v) for v in values]


def main(export_dir, out_path):
    with h5py.File(f"{export_dir}/pbmc3k_export.h5", "r") as h5:
        cells = decode(h5["cells"][:])
        features = decode(h5["features"][:])
        data = read_sparse(h5["data"])
        counts = read_sparse(h5["counts"])
        meta = pd.read_csv(f"{export_dir}/meta.csv", index_col=0).loc[cells]
        levels = json.load(open(f"{export_dir}/factor_levels.json"))
        for col, lv in levels.items():
            meta[col] = pd.Categorical(meta[col].astype(str), categories=[str(v) for v in lv])
        adata = ad.AnnData(X=data.astype(np.float64), obs=meta, var=pd.DataFrame(index=features))
        adata.layers["counts"] = counts
        for name in ("pca", "umap", "tsne"):
            emb = h5[f"emb_{name}"][:]
            adata.obsm[f"X_{name}"] = emb.T if emb.shape[0] != len(cells) else emb
        stdev = h5["pca_stdev"][:]
        adata.uns["pca"] = {"variance": stdev**2}
        scale = h5["scale_data"][:]
        scale_features = decode(h5["scale_features"][:])
        scale = scale if scale.shape[0] == len(scale_features) else scale.T
        adata.uns["scale_data_features"] = scale_features
        adata.obsm["scale_data"] = scale.T
    adata.write_h5ad(out_path)
    print(adata)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
