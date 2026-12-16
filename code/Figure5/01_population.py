#!/usr/bin/env python3
"""Lymphoid stroma cells of the pretreatment specimens (Fig. 4 niche Stroma_immune), excluding lymph-node specimens and the nonmalignant epithelial region.
input : work/Figure4/_data/niche_labels.parquet; inputs/shared/cells_with_regions.parquet; inputs/Figure4/pretreatment_samples.tsv; cells parquet
output: work/Figure5/_data/population/population.parquet
"""
import os, pandas as pd
M3 = os.environ["M3_ROOT"]; O = f'{M3}/work/Figure5/_data/population'; os.makedirs(O, exist_ok=True)
LYMPH_NODE = {'SXP_25030067_S_1', 'SXP_25040002_S_1', 'SXP_25050058_S_1'}
niche = pd.read_parquet(f'{M3}/work/Figure4/_data/niche_labels.parquet', columns=['cell_id', 'niche'])
niche = niche[niche.niche == 'Stroma_immune']
region = pd.read_parquet(f'{M3}/inputs/shared/cells_with_regions.parquet', columns=['cell_id', 'region', 'celltype2'])
pretreatment = set(pd.read_csv(f'{M3}/inputs/Figure4/pretreatment_samples.tsv', sep='\t').sample_id) - LYMPH_NODE
sample = pd.read_parquet(f'{M3}/data/object/cells/cells_final.parquet', columns=['cell_id', 'sample_id'])
d = niche.merge(region, on='cell_id', how='left').merge(sample, on='cell_id', how='left')
P = d[d.sample_id.isin(pretreatment) & (d.region != 'normal_tissue')][['sample_id', 'cell_id', 'celltype2']]
P.to_parquet(f'{O}/population.parquet', index=False)
