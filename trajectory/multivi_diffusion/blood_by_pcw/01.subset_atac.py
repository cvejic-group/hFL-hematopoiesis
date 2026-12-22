#!/usr/bin/env python

# conda activate muon
# nohup python 01.subset_atac.py > 01.subset_atac.log &

import numpy as np
import scanpy as sc
import snapatac2 as snap
from harmony import harmonize

work_dir = "/work/DevM_analysis/01.annotation/12.integration_per_pcw_blood"
data_dir = f"{work_dir}/data"

adata = sc.read_h5ad(
    "/work/DevM_analysis/01.annotation/11.subclustering/blood/data/FL_atac_snapatac2.h5ad"
)

for pcw in ["5", "6", "7"]:
    print(pcw)
    atac = adata[adata.obs["PCW"] == pcw].copy()
    for col in ["anno_wnn_v51", "libraryID", "donorID", "sampleID", "PCW", "Batch"]:
        atac.obs[col] = atac.obs[col].cat.remove_unused_categories()
    atac.obsm = None

    snap.pp.select_features(atac, n_features=50000)
    snap.tl.spectral(atac)

    atac.obsm["X_harmony"] = harmonize(
        atac.obsm["X_spectral"][:, :], atac.obs, batch_key=["donorID", "libraryID"]
    )
    atac.obsm["X_harmony"] = np.float64(atac.obsm["X_harmony"])
    atac.write_h5ad(f"{data_dir}/PCW{pcw}_atac.h5ad")
