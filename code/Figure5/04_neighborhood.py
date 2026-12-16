#!/usr/bin/env python3
"""Neighborhood enrichment (log2 O/E) of each non-B cell type among pairs of a B cell and a non-B cell within 20 um, per island (panel C).
input : work/Figure5/_data/islands/{islands.tsv, region.parquet}; cells parquet
output: work/Figure5/_data/core_vs_nocore/neighborhood.parquet
"""
import os, numpy as np, pandas as pd
from scipy.spatial import cKDTree
M3 = os.environ["M3_ROOT"]; T = f'{M3}/work/Figure5/_data'; O = f'{T}/core_vs_nocore'; os.makedirs(O, exist_ok=True)
K = ['sample_id', 'island']
CT = ['B_Plasma', 'CD4T_Naive', 'CD4T_IFNstim', 'CD4T_Reg', 'CD8T_Naive', 'CD8T_Memory', 'NK', 'Mph_FCN1', 'Mph_C1QC', 'cDC3_LAMP3', 'apCAF_CD74', 'Pericyte']
I = pd.read_csv(f'{T}/islands/islands.tsv', sep='\t'); I['grp'] = np.where(I.has_core, 'core', 'no core')
R = pd.read_parquet(f'{T}/islands/region.parquet').merge(I[K + ['grp']], on=K)
C = pd.read_parquet(f'{M3}/data/object/cells/cells_final.parquet', columns=['cell_id', 'x_coord', 'y_coord', 'celltype0'])
R = R.merge(C, on='cell_id'); R['celltype2'] = R.celltype2.astype(str)
R['lin'] = np.select([R.celltype2 == 'B_Plasma', R.celltype0 == 'B', R.celltype0 == 'CD4T', R.celltype0 == 'CD8T', R.celltype0 == 'Myeloid', R.celltype0 == 'Stromal', R.celltype0 == 'Endothelial'],
                     ['Plasma', 'B', 'CD4T', 'CD8T', 'Myeloid', 'Stromal', 'Endothelial'], 'Other')
rows = []
for (sid, isl), g in R[R.lin != 'Other'].groupby(K):
    if len(g) < 30: continue
    P = cKDTree(g[['x_coord', 'y_coord']].values).query_pairs(20.0, output_type='ndarray')
    lab = np.where(g.lin.values == 'B', 'B', g.celltype2.values); a = lab[P[:, 0]]; b = lab[P[:, 1]]
    one_B = (a == 'B') ^ (b == 'B'); partner = np.where(a == 'B', b, a)[one_B]; n_pairs = len(partner)
    if n_pairs < 20: continue
    n = pd.Series(lab).value_counts(); n_nonB = n.drop('B', errors='ignore').sum(); obs = pd.Series(partner).value_counts()
    rec = dict(sample_id=sid, island=isl, grp=g.grp.iloc[0])
    for x in CT:
        nx = n.get(x, 0); e = n_pairs * nx / n_nonB
        rec[x] = np.nan if (nx < 5 or e < 2) else np.log2((obs.get(x, 0) + 0.5) / (e + 0.5))
    rows.append(rec)
D = pd.DataFrame(rows); D.to_parquet(f'{O}/neighborhood.parquet', index=False)
