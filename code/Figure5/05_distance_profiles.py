#!/usr/bin/env python3
"""Percentage of cells by signed distance from the B-cell core edge in 20-um bands, with specimen-bootstrap 95% CI for B-cell states (panel E).
input : work/Figure5/_data/{islands/islands.tsv, islands/members.parquet, markers/*.parquet}; cells parquet
output: work/Figure5/_data/distance/bands.tsv
"""
import os, numpy as np, pandas as pd, shapely
M3 = os.environ["M3_ROOT"]; T = f'{M3}/work/Figure5/_data'; O = f'{T}/distance'; os.makedirs(O, exist_ok=True)
K = ['sample_id', 'island']; rng = np.random.default_rng(2026); B_STATES = ['B_GCB', 'B_Naive', 'B_Memory', 'B_Plasma']; N_BOOT = 500
I = pd.read_csv(f'{T}/islands/islands.tsv', sep='\t'); I = I[I.has_core]; SP = sorted(set(I.sample_id))
M = pd.read_parquet(f'{T}/islands/members.parquet').merge(I[K], on=K)
xy = pd.read_parquet(f'{M3}/data/object/cells/cells_final.parquet', columns=['sample_id', 'cell_id', 'celltype1', 'celltype2', 'x_coord', 'y_coord'],
                     filters=[('sample_id', 'in', SP)])
M = M.merge(xy[['cell_id', 'x_coord', 'y_coord']], on='cell_id')
st = pd.read_parquet(f'{T}/markers/Stromal.parquet'); en = pd.read_parquet(f'{T}/markers/Endothelial.parquet'); cd4 = pd.read_parquet(f'{T}/markers/CD4T.parquet')
cr2 = set(st.cell_id[(st.CR2 >= 1) & ((st.MS4A1 + st.CD79A + st.CD19) == 0)]); enpp2 = set(en.cell_id[en.ENPP2 >= 1]); cxcl13 = set(cd4.cell_id[cd4.CXCL13 >= 1])
xy['c2'] = xy.celltype2.astype(str)
xy['cr2_stromal'] = xy.cell_id.isin(cr2); xy['enpp2_vein'] = xy.cell_id.isin(enpp2) & (xy.c2 == 'Endo_Vein'); xy['cxcl13_cd4'] = xy.cell_id.isin(cxcl13) & (xy.celltype1 == 'CD4T')
CORE = {k: shapely.MultiPoint(g[['x_coord', 'y_coord']].values).convex_hull for k, g in M[M.core > 0].groupby(K + ['core']) if len(g) >= 3}
out = []
for s, g in xy.groupby('sample_id'):
    keys = [k for k in CORE if k[0] == s]
    pts = shapely.points(g.x_coord.values, g.y_coord.values)
    D = np.vstack([shapely.distance(CORE[k].exterior, pts) * np.where(shapely.contains(CORE[k], pts), -1, 1) for k in keys])
    j = D.argmin(0); d = D[j, np.arange(D.shape[1])]; keep = d <= 200
    out.append(g[keep].assign(island=[keys[i][1] for i in j[keep]], sdist=d[keep]))
C = pd.concat(out); C['band'] = pd.cut(C.sdist, np.arange(-120, 201, 20), right=False)
C = C[C.band.notna()]
def boot(df, t):
    sp = df.groupby('sample_id'); keys = list(sp.groups); v = []
    for _ in range(N_BOOT):
        pick = pd.concat([sp.get_group(keys[i]) for i in rng.integers(0, len(keys), len(keys))]); v.append((pick.c2 == t).mean())
    return np.percentile(v, 2.5), np.percentile(v, 97.5)
rows = []
for b, g in C.groupby('band', observed=True):
    r = dict(band_lo=b.left, band_hi=b.right, cells=len(g), specimens=g.sample_id.nunique())
    for t in B_STATES:
        r[t] = (g.c2 == t).mean(); r[t + '_lo'], r[t + '_hi'] = boot(g, t)
    for f in ['cr2_stromal', 'enpp2_vein', 'cxcl13_cd4']: r[f] = g[f].mean()
    rows.append(r)
A = pd.DataFrame(rows); A.to_csv(f'{O}/bands.tsv', sep='\t', index=False)
