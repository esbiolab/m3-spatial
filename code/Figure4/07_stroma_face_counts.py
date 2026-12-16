#!/usr/bin/env python3
"""Immune cells 50-200 um beyond each margin type in pretreatment specimens, counted per specimen x margin x distance bin x cell state.
input : work/Figure4/_data/niche_labels.parquet; inputs/shared/cells_with_regions.parquet; inputs/Figure4/pretreatment_samples.tsv
output: work/Figure4/_data/stroma_face_counts.tsv
"""
import os
import sys, numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy.spatial import cKDTree
sys.path.insert(0, os.environ["M3_ROOT"] + '/code/_shared'); C = __import__('config_fig4')
OUT = os.environ["M3_ROOT"] + '/work/Figure4/_data'
pre = list(pd.read_csv(os.environ["M3_ROOT"] + '/inputs/Figure4/pretreatment_samples.tsv', sep='\t').iloc[:, 0])
L = pd.read_parquet(os.environ["M3_ROOT"] + '/work/Figure4/_data/niche_labels.parquet', columns=['cell_id', 'niche'], filters=[('sample_id', 'in', pre)])
T = ds.dataset(str(C.CELLS_PARQUET)).to_table(columns=['cell_id', 'sample_id', 'x_coord', 'y_coord', 'celltype1', 'celltype2', 'cancer_type'],
        filter=ds.field('sample_id').isin(pre)).to_pandas()
M = T.merge(L, on='cell_id', how='inner'); del T, L
FACE = {'Margin_immune': 'Immune', 'Margin_vascular': 'Vascular', 'Margin_iCAF': 'Inflammatory', 'Margin_myCAF': 'Desmoplastic'}
IMM = ['B', 'CD4T', 'CD8T', 'Myeloid']; STROMA = ['Stroma_immune', 'Stroma_myCAF', 'Stroma_SMC']
rows = []
for s, d in M.groupby('sample_id', sort=False):
    mar = d[d.niche.isin(list(FACE))]
    st = d[d.niche.isin(STROMA) & d.celltype1.isin(IMM)]
    if len(mar) < 50 or len(st) < 100: continue
    xy = st[['x_coord', 'y_coord']].values
    dm, im = cKDTree(mar[['x_coord', 'y_coord']].values).query(xy); face = mar.niche.map(FACE).values[im]
    epi = d.loc[d.celltype1.eq('Epi_Normal'), ['x_coord', 'y_coord']].values
    dn = cKDTree(epi).query(xy)[0] if len(epi) >= 20 else np.full(len(st), np.inf)
    ok = (dm >= 50) & (dm <= 200) & (dm < dn)
    t = pd.DataFrame({'face': face[ok], 'state': st.celltype2.values[ok], 'bin': np.where(dm[ok] < 100, '50-100', '100-200')})
    g = t.groupby(['face', 'bin', 'state']).size().rename('n').reset_index(); g['sample_id'] = s; g['cancer_type'] = d.cancer_type.iloc[0]; rows.append(g)
R = pd.concat(rows, ignore_index=True); R.to_csv(f'{OUT}/stroma_face_counts.tsv', sep='\t', index=False)
