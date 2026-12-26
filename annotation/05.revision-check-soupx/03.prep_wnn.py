#!/usr/bin/env python

"""
on JupyterLab 418
conda activate scanpy
nohup python 03.prep_wnn.py > logs/03.prep_wnn.log &
"""

import sys
import warnings

import muon as mu
import pandas as pd
import scanpy as sc

warnings.filterwarnings(action="once")
warnings.simplefilter(action="once")

sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.logging.print_versions()


def build_mdata(rna=None, atac=None):
    # reorder rna (since atac is huge)
    rna = rna[atac.obs_names].copy()
    assert (rna.obs_names == atac.obs_names).all()
    # normalize RNA (for plotting purpose) --  h5ads were from seurat, adata.X is counts
    rna.layers["counts"] = rna.X.copy()
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    # mudata
    mdata = mu.MuData({"rna": rna, "atac": atac})
    return mdata


def run_wnn(mdata=None, rna_rep="X_harmony", atac_rep="X_harmony"):
    sc.pp.neighbors(mdata["rna"], use_rep=rna_rep)
    sc.pp.neighbors(mdata["atac"], use_rep=atac_rep)
    mu.pp.neighbors(mdata)
    return mdata


# variables
work_dir = "/work/DevM_analysis/07.mixture/soupx_wnn"
data_dir = f"{work_dir}/data"

# soupx rna
rna = sc.read_h5ad(f"{data_dir}/FL_rna_clustered.v00.h5ad")
print(rna, file=sys.stderr)

# original atac
atac = sc.read_h5ad(
    "/work/DevM_analysis/01.annotation/10.integration_joint_clean/data/FL_atac_snapatac2.v02.h5ad"
)
print(atac, file=sys.stderr)

# build
mdata = build_mdata(rna=rna, atac=atac)
mdata = run_wnn(mdata=mdata)
mu.tl.umap(mdata, random_state=10)

# save
mdata.write(f"{data_dir}/FL_wnn_clustered.v00.h5mu")

# umap wnn
umap_df = pd.DataFrame(
    mdata.obsm["X_umap"], index=mdata.obs_names, columns=["WNN_UMAP_1", "WNN_UMAP_2"]
)
umap_df = umap_df.rename_axis("barcode").reset_index()
umap_df.to_csv(f"{data_dir}/FL_wnn_umap.csv", index=False)
