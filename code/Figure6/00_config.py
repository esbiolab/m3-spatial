#!/usr/bin/env python3
"""Figure 6 shared configuration, imported by the numbered steps: paths, niche groups, example specimens, the cell loader
(celltype2, coordinates and Fig 4 niche per cell), Mann-Whitney helper and the cell proximity score (Giotto-style, Dries et al.,
Genome Biol 2021: unordered cell pairs within r um, observed a-b pairs vs the mean of n_perm label permutations, log2((O + 1) / (E + 1))).
"""
import os
import numpy as np, pandas as pd, pyarrow.dataset as ds
M3 = os.environ["M3_ROOT"]
IN = f'{M3}/inputs/Figure6'; D = f'{M3}/work/Figure6/_data'
CELLS_DISC = f'{M3}/data/object/cells/cells_final.parquet'
CELLS_VAL = f'{M3}/validation/celltype_annotation_all.parquet'
NICHE_DISC = f'{M3}/work/Figure4/_data/niche_labels.parquet'
NICHE_VAL = f'{D}/validation_niche.parquet'
MARGINS = ['Margin_immune', 'Margin_vascular', 'Margin_iCAF', 'Margin_myCAF']
STROMA = ['Stroma_immune', 'Stroma_myCAF', 'Stroma_SMC', 'Stroma_epithelium']
EXAMPLE = {'N0': 'SXP_25030057_S_1', 'N+': 'SXP_25050072_S_1'}

def specimens():
    return pd.read_csv(f'{D}/specimens.tsv', sep='\t')

def load_cells(coh, samples=None):
    S = specimens(); S = S[S.cohort == coh]; ss = list(S.sample_id if samples is None else samples)
    if coh == 'discovery':
        C = ds.dataset(CELLS_DISC).to_table(columns=['sample_id', 'cell_id', 'celltype2', 'x_coord', 'y_coord'], filter=ds.field('sample_id').isin(ss)).to_pandas()
        C['celltype2'] = C.celltype2.astype(str).replace({'CRC_Cancer': 'Cancer'}); C['cell'] = C.cell_id
        N = ds.dataset(NICHE_DISC).to_table(columns=['cell_id', 'niche'], filter=ds.field('sample_id').isin(ss)).to_pandas()
    else:
        C = ds.dataset(CELLS_VAL).to_table(columns=['sample_id', 'cell_id', 'cell_id_orig', 'celltype2', 'x_coord', 'y_coord'], filter=ds.field('sample_id').isin(ss)).to_pandas()
        C['celltype2'] = C.celltype2.astype(str); C = C.rename(columns={'cell_id_orig': 'cell'})
        N = pd.read_parquet(NICHE_VAL, columns=['cell_id', 'niche'])
    C = C.merge(N, on='cell_id', how='left'); C['niche'] = C.niche.fillna('unassigned').astype(str)
    return C

def batch_rank(d, col, by=('cohort',)):
    return d.groupby(list(by))[col].rank(pct=True)

def mw(x, y):
    from scipy import stats
    ok = pd.notna(x) & pd.notna(y); x, y = np.asarray(x)[ok], np.asarray(y)[ok]; a, b = x[y == 1], x[y == 0]
    u = stats.mannwhitneyu(a, b); return dict(n1=len(a), n0=len(b), AUC=u.statistic / len(a) / len(b), P=u.pvalue)


def cpscore(xy, ct, a='Cancer', b='myCAF_ACTA2', r=20, n_perm=1000, seed=0):
    from scipy.spatial import cKDTree
    code = np.where(ct == a, 1, np.where(ct == b, 2, 0)).astype(np.int8)
    pr = cKDTree(xy).query_pairs(r, output_type='ndarray'); i, j = pr[:, 0], pr[:, 1]
    obs = np.sum(code[i] * code[j] == 2); rng = np.random.default_rng(seed); ex = np.empty(n_perm)
    for k in range(n_perm):
        p = rng.permutation(code); ex[k] = np.sum(p[i] * p[j] == 2)
    return float(np.log2((obs + 1) / (ex.mean() + 1)))
