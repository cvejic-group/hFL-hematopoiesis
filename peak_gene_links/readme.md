# Peak-gene links

- `get_metacell_wnn.py`: metacells from the WNN graph, similar to <https://github.com/Teichlab/skeletal_dev_atlas/blob/main/scenicplus/scanpy_helpers.py>
- `lmmPG.R`, `lmmPG_batch.R`: peak-gene link test with linear mixed models

## HSC

```sh
# metacells
python HSC.00.get_mc_bySample.py
# gene-peak pairs and model input
Rscript HSC.00b.pg_prep.R

# peak-gene links, and their change over development
sbatch HSC.01.getPG.sh
sbatch HSC.02.getDevDiffPG.sh
cell=HSC
awk 'FNR>1 || NR==1' $cell/PG/lmmPG_{1..500}.tsv > $cell.lmmPG.tsv
awk 'FNR>1 || NR==1' $cell/PG_DevDiff/lmmPG_{1..500}.tsv > $cell.lmmPG_DevDiff.tsv
```

- `HSC.02b.lmmPG.Rmd`: links at FDR 20% (positive only), annotated with developmental DE genes and DA peaks; bedpe
- `HSC.03.lmmPG_plot.Rmd`: plots

## Other cell types

```sh
python 00.get_mc_byCelltype.py
Rscript 01.prep_pg_data.R
for ct in GP Granulocyte MEMP-t MEMP MEP MEMP-Mast-Ery MEMP-Ery Early-Ery Late-Ery MEMP-MK MK MastP-t MastP Mast MDP Monocyte Kupffer cDC1 cDC2 pDC ASDC LMP LP Cycling-LP PreProB ProB-1 ProB-2 Large-PreB Small-PreB IM-B NK ILCP T
do
  sbatch --job-name=$ct --output=logs/${ct}_%A_%a.out 02.submit_pg.sh $ct
done
for cell in GP Granulocyte MEMP-t MEMP MEP MEMP-Mast-Ery MEMP-Ery Early-Ery Late-Ery MEMP-MK MK MastP-t MastP Mast MDP Monocyte Kupffer cDC1 cDC2 pDC ASDC LMP LP Cycling-LP PreProB ProB-1 ProB-2 Large-PreB Small-PreB IM-B NK ILCP T
do
  awk 'FNR>1 || NR==1' $cell/PG/lmmPG_{1..100}.tsv > $cell/$cell.lmmPG.tsv
done
Rscript 03.make_bedpe.R
```
