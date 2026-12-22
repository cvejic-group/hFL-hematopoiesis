#!/usr/bin/env python

# conda activate scvi-py312
# nohup python 03.multivi.py > 03.multivi.log &

import anndata as ad
import muon as mu
import scanpy as sc
import scvi
import torch

torch.set_float32_matmul_precision("high")

scvi.settings.seed = 0
print("scvi-tools version:", scvi.__version__)

work_dir = "/work/DevM_analysis/01.annotation/12.integration_per_pcw_blood"
data_dir = f"{work_dir}/data"

for pcw in range(5, 8):
    print(f"PCW{pcw}")
    mdata = mu.read(f"{data_dir}/PCW{pcw}_wnn.h5mu")
    rna = mdata["rna"][:, mdata["rna"].var["highly_variable"]].copy()
    atac = mdata["atac"][:, mdata["atac"].var["selected"]].copy()
    atac.layers["counts"] = atac.X.copy()
    adata_paired = ad.concat([rna.copy(), atac.copy()], axis="var")
    adata_paired.obs = adata_paired.obs.join(atac.obs[["donorID", "libraryID"]])
    adata_paired.obs["modality"] = "paired"

    adata_mvi = scvi.data.organize_multiome_anndatas(adata_paired)
    scvi.model.MULTIVI.setup_anndata(
        adata_mvi,
        batch_key="modality",
        categorical_covariate_keys=["libraryID"],
        layer="counts",
    )
    mvi = scvi.model.MULTIVI(
        adata_mvi,
        n_genes=len(rna.var_names),
        n_regions=len(atac.var_names),
    )
    mvi.view_anndata_setup()
    mvi.train()
    mvi.save(f"{data_dir}/PCW{pcw}_model_multiVI", overwrite=True, save_anndata=False)

    adata = mdata["rna"]
    adata.obsm["X_multiVI"] = mvi.get_latent_representation()
    sc.pp.neighbors(adata, use_rep="X_multiVI")
    sc.tl.umap(adata)
    adata.write_h5ad(f"{data_dir}/PCW{pcw}_multiVI.h5ad")
