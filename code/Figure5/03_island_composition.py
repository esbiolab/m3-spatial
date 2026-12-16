#!/usr/bin/env python3
"""Proportion of each Level 2 cell type among the cells of each island (panel B).
input : work/Figure5/_data/islands/{islands.tsv, region.parquet}
output: work/Figure5/_data/core_vs_nocore/island_composition.parquet
"""
import os, numpy as np, pandas as pd
M3 = os.environ["M3_ROOT"]; T = f'{M3}/work/Figure5/_data'; O = f'{T}/core_vs_nocore'; os.makedirs(O, exist_ok=True)
K = ['sample_id', 'island']
I = pd.read_csv(f'{T}/islands/islands.tsv', sep='\t'); I['grp'] = np.where(I.has_core, 'core', 'no core')
R = pd.read_parquet(f'{T}/islands/region.parquet'); R['celltype2'] = R.celltype2.astype(str)
n = R.groupby(K).size().rename('n_region')
comp = R.groupby(K + ['celltype2']).size().rename('n').reset_index().merge(n.reset_index(), on=K); comp['share'] = comp.n / comp.n_region
W = comp.pivot_table(index=K, columns='celltype2', values='share', fill_value=0.0)
out = I.set_index(K)[['grp']].join(W.add_prefix('share:')).reset_index()
out.to_parquet(f'{O}/island_composition.parquet', index=False)
