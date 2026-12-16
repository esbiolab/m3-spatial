#!/usr/bin/env python3
"""Margin balance vs core programs, core immune measures and whole-specimen macrophage-state ratios (Spearman on within-type percentiles).
input : work/Figure4/_data/{F_core_programs.tsv, G_core_immune.tsv}; inputs/shared/cells_with_regions.parquet
output: work/Figure4/_data/{G_specimen_ratios.tsv, G_balance_associations.tsv, F_ifn_by_type.tsv}
"""
import os
import sys, numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.environ["M3_ROOT"] + '/code/_shared'); C = __import__('config_fig4')
D = os.environ["M3_ROOT"] + '/work/Figure4/_data'
S = pd.read_csv(f'{D}/F_core_programs.tsv', sep='\t')
T = ds.dataset(str(C.CELLS_PARQUET)).to_table(columns=['sample_id', 'celltype1', 'celltype2'], filter=ds.field('sample_id').isin(list(S.sample_id))).to_pandas()
c2 = T.groupby(['sample_id', 'celltype2']).size().unstack(fill_value=0); c1 = T.groupby(['sample_id', 'celltype1']).size().unstack(fill_value=0)
ratios = {'CXCL10_SPP1': (c2['Mph_CXCL10'], c2['Mph_SPP1']), 'C1QC_SPP1': (c2['Mph_C1QC'], c2['Mph_SPP1'])}
R = pd.DataFrame({k: np.log2((a + 0.5) / (b + 0.5)) for k, (a, b) in ratios.items()}).rename_axis('sample_id').reset_index()
S = S.merge(pd.read_csv(f'{D}/G_core_immune.tsv', sep='\t'), on='sample_id', how='left').merge(R, on='sample_id', how='left'); S.to_csv(f'{D}/G_specimen_ratios.tsv', sep='\t', index=False)
def ci(r, n):
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3); return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
VARS = ['Interferon', 'Hypoxia', 'Cell_Cycle', 'MYC', 'EMT', 'antigen_presentation', 'CD274', 'IDO1', 'cd8_proportion', 'cytotoxicity', 'CXCL10_SPP1', 'C1QC_SPP1']
def pct(d, v):
    g = d.groupby('cancer_type')[v]; return (g.rank() - 0.5) / g.transform('size')
rows = []
for v in VARS:
    d = S.dropna(subset=[v]).copy(); r, p = stats.spearmanr(pct(d, 'axis'), pct(d, v))
    lo, hi = ci(r, len(d)); rows.append(dict(var=v, n=len(d), rho=r, lo=lo, hi=hi, P=p))
W = pd.DataFrame(rows); W['FDR'] = multipletests(W.P, method='fdr_bh')[1]; W.to_csv(f'{D}/G_balance_associations.tsv', sep='\t', index=False)
bt = []
for k, g in S.groupby('cancer_type'):
    r, p = stats.spearmanr(g.axis, g.Interferon); lo, hi = ci(r, len(g)); bt.append(dict(cancer_type=k, n=len(g), rho=r, lo=lo, hi=hi, P=p))
w0 = W[W['var'] == 'Interferon'].iloc[0]; bt.append(dict(cancer_type='Pooled', n=w0.n, rho=w0.rho, lo=w0.lo, hi=w0.hi, P=w0.P))
pd.DataFrame(bt).to_csv(f'{D}/F_ifn_by_type.tsv', sep='\t', index=False)
