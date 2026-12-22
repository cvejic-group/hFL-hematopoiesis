#!/usr/bin/env python

# conda activate muon
# nohup python 02.wnn.py > 02.wnn.log &

import muon as mu
import pandas as pd
import scanpy as sc

work_dir = "/work/DevM_analysis/01.annotation/12.integration_per_pcw_blood"
data_dir = f"{work_dir}/data"


def build_mdata(rna=None, atac=None):
    rna = rna[atac.obs_names].copy()
    assert (rna.obs_names == atac.obs_names).all()
    # h5ad from Seurat holds counts in X; normalized for plotting
    rna.layers["counts"] = rna.X.copy()
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    return mu.MuData({"rna": rna, "atac": atac})


def run_wnn(mdata=None, use_rep="X_harmony"):
    sc.pp.neighbors(mdata["rna"], use_rep=use_rep)
    sc.pp.neighbors(mdata["atac"], use_rep=use_rep)
    mu.pp.neighbors(mdata)
    return mdata


for pcw in ["5", "6", "7"]:
    print(pcw)
    rna = sc.read_h5ad(f"{data_dir}/PCW{pcw}_rna.h5ad")
    atac = sc.read_h5ad(f"{data_dir}/PCW{pcw}_atac.h5ad")

    mdata = build_mdata(rna=rna, atac=atac)
    mdata = run_wnn(mdata=mdata)
    mu.tl.umap(mdata, random_state=10)

    mdata.obs["libraryID"] = mdata["atac"].obs["libraryID"].copy()
    mdata.obs["donorID"] = mdata["atac"].obs["donorID"].copy()
    mdata.obs["sampleID"] = mdata["atac"].obs["sampleID"].copy()
    mdata.obs["Sex"] = mdata["rna"].obs["Sex"].copy()
    mdata.obs["PCW"] = mdata["atac"].obs["PCW"].copy()
    mdata.obs["Batch"] = mdata["atac"].obs["Batch"].copy()
    mdata.obs["anno_wnn_v51"] = mdata["atac"].obs["anno_wnn_v51"].copy()
    rna = mdata["rna"]
    for col in ["libraryID", "donorID", "sampleID", "PCW", "Batch", "anno_wnn_v51"]:
        rna.obs[col] = mdata.obs[col].copy()

    mdata.write(f"{data_dir}/PCW{pcw}_wnn.h5mu")
    umap_df = pd.DataFrame(
        mdata.obsm["X_umap"],
        index=mdata.obs_names,
        columns=["WNN_UMAP_1", "WNN_UMAP_2"],
    )
    umap_df.to_csv(f"{data_dir}/PCW{pcw}_wnn_umap.csv")
