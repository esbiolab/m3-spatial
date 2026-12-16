#!/usr/bin/env python3
"""Figure 6 / 02: Fig 4 niche labels for validation CRC cohort B1 cells. HistGradientBoosting (300 iterations, learning rate 0.1, seed 42) trained on
up to 1,500 cells per atlas specimen with their Figure 4 niche labels; features = centered log-ratios of the 50-um composition and nonmalignant proportions.
inputs/Figure4_niche/02_neighbourhood/_data, work/Figure4/_data/niche_labels.parquet, validation/ -> work/Figure6/_data/validation_niche.parquet
"""
import os
import numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingClassifier
M3 = os.environ["M3_ROOT"]; NB = f'{M3}/inputs/Figure4_niche/02_neighbourhood/_data'
O = f'{M3}/work/Figure6/_data'
V0 = pd.read_csv(f'{NB}/vocabulary.tsv', sep='\t').label.tolist(); can = [i for i, v in enumerate(V0) if v.startswith('Cancer_')]; non = [i for i, v in enumerate(V0) if not v.startswith('Cancer_')]
TME = [V0[i] for i in non]
def feats(P47):
    T = P47[:, :-1] / np.maximum(P47[:, :-1].sum(1, keepdims=True), 1e-9); L = np.log(P47 + 1e-3); return np.hstack([L - L.mean(1, keepdims=True), T])
RAW = np.load(f'{NB}/nb_prop.npy', mmap_mode='r'); IDX = pd.read_parquet(f'{NB}/nb_index.parquet')
NL = pd.read_parquet(f'{M3}/work/Figure4/_data/niche_labels.parquet', columns=['cell_id', 'niche'])
assert (NL.cell_id.values[:1000] == IDX.cell_id.values[:1000]).all() and len(NL) == len(IDX)
rng = np.random.default_rng(42); sub = np.sort(np.concatenate([rng.choice(ii, min(1500, len(ii)), replace=False) for _, ii in IDX.groupby('sample_id').indices.items()]))
B = np.asarray(RAW[sub], np.float64); P47 = np.column_stack([B[:, non], B[:, can].sum(1)]); X = feats(P47); y = NL.niche.values[sub]
clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.1, random_state=42).fit(X, y)
VO = ds.dataset(f'{M3}/validation/celltype_annotation_all.parquet').to_table(columns=['sample_id', 'cell_id', 'celltype2', 'x_coord', 'y_coord'],
     filter=(ds.field('cancer_type') == 'CRC') & (ds.field('Cohort_detail') == 'B1')).to_pandas()
vid = {v: i for i, v in enumerate(TME)}; out = []
for s, t in VO.groupby('sample_id'):
    col = np.array([len(TME) if c == 'Cancer' else vid.get(c, -1) for c in t.celltype2]); xy = t[['x_coord', 'y_coord']].values; tree = cKDTree(xy)
    N = np.zeros((len(t), len(TME) + 1), np.float64)
    for a in range(0, len(t), 20000):
        for i, nb in enumerate(tree.query_ball_point(xy[a:min(a + 20000, len(t))], r=50.0)):
            cc = col[nb]; cc = cc[cc >= 0]; np.add.at(N[a + i], cc, 1.0)
    N = N / np.maximum(N.sum(1, keepdims=True), 1); out.append(pd.DataFrame(dict(sample_id=s, cell_id=t.cell_id.values, niche=clf.predict(feats(N)))))
pd.concat(out).to_parquet(f'{O}/validation_niche.parquet', index=False)
