#!/usr/bin/env python

# conda activate muon
# nohup python -X faulthandler 13a.get_mc_bySample.py > logs/13a.get_mc_bySample.log &

import muon as mu
from get_metacell_wnn import get_metacells_by_group

mdata = mu.read(
    "/work/DevM_analysis/01.annotation/11.subclustering/HSC/data/FL_wnn_clustered.v01.h5mu"
)

for clust in range(5):
    mdata_sub = mdata[mdata.obs["leiden_wnn_0.3"] == str(clust), :].copy()
    df_mc = get_metacells_by_group(mdata=mdata_sub, group_by="sampleID", skip_low=30)
    df_mc.to_csv(f"hsc-{clust}_mc_bySample.csv", index=False)
